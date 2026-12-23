//! Batch SMEM collection and sampled suffix-array location for BWA's packed index.
use std::{panic, ptr, slice};

#[cfg(target_arch = "x86_64")]
mod bwa_mate_sw;
mod bwa_pair_stage;
mod bwa_region_stage;

#[derive(Clone, Copy)]
struct Interval {
    start: usize,
    stop: usize,
    low: usize,
    high: usize,
}

impl Interval {
    fn key(self) -> (usize, usize) {
        (self.start, self.stop)
    }
    fn hits(self) -> usize {
        self.high - self.low
    }
}

const LOCATE_WIDTH: usize = 8;
// In the final seed pass only the interval after >19 bases can be
// emitted. Short prefixes are shared by many reads in the same batch.
const PREFIX_LEN: usize = 5;
const PREFIX_COUNT: usize = 1 << (2 * PREFIX_LEN);
type Prefix = (usize, usize, usize);

struct PackedIndex<'a> {
    words: &'a [u64],
    samples: &'a [u64],
    reference: &'a [u8],
    offsets: &'a [u64],
    first: &'a [usize; 4],
    totals: &'a [usize; 4],
    size: usize,
    primary: usize,
    stride: usize,
}

impl PackedIndex<'_> {
    #[inline]
    fn physical(&self, row: usize) -> usize {
        row - usize::from(row > self.primary)
    }

    #[inline]
    fn span(&self, block: usize, start: usize, stop: usize, base: usize) -> usize {
        let mask = 0x5555_5555_5555_5555u64;
        let pattern = (base as u64) * mask;
        let mut position = start;
        let mut count = 0;
        while position < stop {
            let group = position / 32;
            let end = stop.min((group + 1) * 32);
            let width = end - position;
            // A native 64-bit read sees the first packed BWT word in its low half.
            let packed = self.words[block * 8 + 4 + group].rotate_right(32);
            let delta = packed ^ pattern;
            let matches = !(delta | (delta >> 1)) & mask;
            let shifted = matches >> (2 * (32 - (end - group * 32)));
            let window = u64::MAX >> (64 - 2 * width);
            count += (shifted & window).count_ones() as usize;
            position = end;
        }
        count
    }

    #[inline]
    fn prefix_count(&self, block: usize, words_before: usize, tail: u64, bases: usize, base: usize) -> usize {
        let mask = 0x5555_5555_5555_5555u64;
        let pattern = (base as u64) * mask;
        let tail_delta = tail ^ pattern;
        let tail_matches = !(tail_delta | (tail_delta >> 1)) & mask;
        let mut count = (tail_matches >> (2 * (32 - bases))).count_ones();
        // Word rotation changes the prefix order but not a full word's population count.
        let first = block * 8 + 4;
        for &word in &self.words[first..first + words_before] {
            let delta = word ^ pattern;
            count += (!(delta | (delta >> 1)) & mask).count_ones();
        }
        count as usize
    }

    #[inline]
    fn rank(&self, physical: usize, base: usize) -> usize {
        if physical >= self.size {
            return self.totals[base];
        }
        let (block, within) = (physical / 128, physical % 128);
        let checkpoint = self.words[block * 8 + base] as usize;
        if within == 0 {
            return checkpoint;
        }
        let word = (within - 1) / 32;
        let tail = self.words[block * 8 + 4 + word].rotate_right(32);
        checkpoint + self.prefix_count(block, word, tail, (within - 1) % 32 + 1, base)
    }

    #[inline]
    fn extend(&self, low: usize, high: usize, code: usize) -> (usize, usize) {
        let physical = self.physical(low);
        let end = self.physical(high);
        let base = 1 + self.first[code];
        let next = base + self.rank(physical, code);
        if physical == end {
            (next, next)
        } else if end - physical <= 128 - physical % 128 {
            (next, next + self.span(physical / 128, physical % 128, end - physical / 128 * 128, code))
        } else {
            (next, base + self.rank(end, code))
        }
    }

    #[inline]
    fn count(&self, low: usize, high: usize, code: usize) -> usize {
        let start = self.physical(low);
        let end = self.physical(high);
        if start == end {
            0
        } else if end - start <= 128 - start % 128 {
            self.span(start / 128, start % 128, end - start / 128 * 128, code)
        } else {
            self.rank(end, code) - self.rank(start, code)
        }
    }

    #[inline]
    fn previous(&self, row: usize) -> usize {
        if row == self.primary {
            return 0;
        }
        let physical = self.physical(row);
        let (block, within) = (physical / 128, physical % 128);
        let packed = self.words[block * 8 + 4 + within / 32].rotate_right(32);
        let base = ((packed >> (62 - 2 * (within % 32))) & 3) as usize;
        let checkpoint = self.words[block * 8 + base] as usize;
        self.first[base] + checkpoint + self.prefix_count(block, within / 32, packed, within % 32 + 1, base)
    }

    fn position(&self, mut row: usize) -> usize {
        let mut walked = 0;
        while row & (self.stride - 1) != 0 {
            row = self.previous(row);
            walked += 1;
        }
        if row == 0 {
            return if walked == 0 { self.size } else { walked - 1 };
        }
        walked + self.samples[row / self.stride] as usize
    }

    #[cfg(target_arch = "x86_64")]
    #[inline]
    fn prefetch_row(&self, row: usize) {
        use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
        if row != self.primary {
            let block = self.physical(row) / 128;
            // A 40-byte file header puts the checkpoint and the packed
            // BWT symbols in two different cache lines on this platform.
            if let Some(chunk) = self.words.get(block * 8..block * 8 + 5) {
                unsafe {
                    _mm_prefetch(chunk.as_ptr().cast(), _MM_HINT_T0);
                    _mm_prefetch(chunk.as_ptr().add(4).cast(), _MM_HINT_T0);
                }
            }
        }
    }

    #[cfg(not(target_arch = "x86_64"))]
    #[inline]
    fn prefetch_row(&self, _row: usize) {}

    // Independent suffix rows make progress while the next BWT block for
    // another row is being loaded. Completed lanes keep their original order.
    fn sampled_positions(&self, points: &[(usize, usize, usize)], positions: &mut [usize; LOCATE_WIDTH],
                         resolved: u32) {
        let mut rows = [0usize; LOCATE_WIDTH];
        let mut walked = [0usize; LOCATE_WIDTH];
        let mut pending = 0u32;
        for (lane, &(_, _, row)) in points.iter().enumerate() {
            rows[lane] = row;
            if resolved & (1 << lane) != 0 {
                continue;
            }
            if row & (self.stride - 1) != 0 {
                pending |= 1 << lane;
                self.prefetch_row(row);
            }
        }
        while pending != 0 {
            let mut step = pending;
            while step != 0 {
                let lane = step.trailing_zeros() as usize;
                step &= step - 1;
                let row = self.previous(rows[lane]);
                rows[lane] = row;
                walked[lane] += 1;
                if row & (self.stride - 1) == 0 {
                    pending &= !(1 << lane);
                } else {
                    self.prefetch_row(row);
                }
            }
        }
        for lane in 0..points.len() {
            if resolved & (1 << lane) != 0 {
                continue;
            }
            let row = rows[lane];
            positions[lane] = if row == 0 {
                if walked[lane] == 0 { self.size } else { walked[lane] - 1 }
            } else {
                walked[lane] + self.samples[row / self.stride] as usize
            };
        }
    }

    fn extend_unique_match(&self, query: &[u8], anchor: usize, mut end: usize, position: usize) -> usize {
        let mut position = position + (end - anchor);
        let middle = self.size / 2;
        while end < query.len() && position < self.size && query[end] < 4 {
            let reverse = position >= middle;
            let coordinate = if reverse { self.size - 1 - position } else { position };
            let code = (self.reference[coordinate / 4] >> (2 * (3 - coordinate % 4))) & 3;
            if query[end] != if reverse { 3 - code } else { code } {
                break;
            }
            position += 1;
            end += 1;
        }
        end
    }

    #[inline]
    fn reverse_offset(&self, low: usize, high: usize, code: usize, count: usize) -> usize {
        let sentinel = usize::from(low <= self.primary && self.primary < high);
        match code {
            0 => high - low - count,
            1 => high - low - count - self.count(low, high, 0),
            2 => sentinel + self.count(low, high, 3),
            _ => sentinel,
        }
    }

    fn anchor(
        &self,
        query: &[u8],
        anchor: usize,
        width: usize,
        active: &mut Vec<Interval>,
        emitted: &mut Vec<Interval>,
        unique: &mut Option<(usize, usize, usize)>,
    ) -> usize {
        active.clear();
        emitted.clear();
        let code = query[anchor] as usize;
        let limit = self.size + 1;
        let (mut forward, _) = self.extend(0, limit, code);
        let (mut low, mut high) = self.extend(0, limit, 3 - code);
        let mut previous = high - low;
        let mut end = anchor + 1;
        while end < query.len() && query[end] < 4 {
            // A unique interval retains its suffix-array row until the first mismatch.
            if previous == 1 && width == 1 && query.len() - end >= 8 {
                let position = self.position(forward);
                // Preserve the exact row and the first length known to be unique.
                // Only the leftmost anchor shares its start with the final pass.
                if anchor == 0 {
                    *unique = Some((forward, position, end));
                }
                end = self.extend_unique_match(query, anchor, end, position);
                break;
            }
            let code = 3 - query[end] as usize;
            let (left, right) = self.extend(low, high, code);
            let count = right - left;
            if count != previous {
                active.push(Interval {start: anchor, stop: end, low: forward, high: forward + previous});
                if count < width {
                    break;
                }
                forward += self.reverse_offset(low, high, code, count);
            }
            (previous, low, high) = (count, left, right);
            end += 1;
        }
        if active.last().is_none_or(|item| item.stop != end) {
            active.push(Interval {start: anchor, stop: end, low: forward, high: forward + previous});
        }
        active.reverse();
        let mut active_count = active.len();
        for boundary in (0..=anchor).rev() {
            let base = boundary.checked_sub(1).map_or(4, |left| query[left]);
            let mut retained = 0;
            for slot in 0..active_count {
                let interval = active[slot];
                let (low, high) = if base < 4 {
                    self.extend(interval.low, interval.high, base as usize)
                } else {
                    (0, 0)
                };
                if high - low < width {
                    if retained == 0 && emitted.last().is_none_or(|item| interval.start < item.start) {
                        emitted.push(interval);
                    }
                } else if retained == 0 || active[retained - 1].hits() != high - low {
                    active[retained] = Interval {start: boundary - 1, stop: interval.stop, low, high};
                    retained += 1;
                }
            }
            if retained == 0 {
                break;
            }
            active_count = retained;
        }
        emitted.reverse();
        end
    }

    fn collect(&self, query: &[u8], minimum: usize, scratch: &mut Scratch) {
        let Scratch {intervals, active, emitted, prefixes, unique} = scratch;
        *unique = None;
        intervals.clear();
        let mut cursor = 0;
        while cursor < query.len() {
            if query[cursor] >= 4 {
                cursor += 1;
                continue;
            }
            cursor = self.anchor(query, cursor, 1, active, emitted, unique);
            intervals.extend(emitted.iter().copied().filter(|item| item.stop - item.start >= minimum));
        }
        let split_length = minimum + minimum / 2;
        for i in 0..intervals.len() {
            let interval = intervals[i];
            if interval.stop - interval.start >= split_length && interval.hits() <= 10 {
                self.anchor(query, (interval.start + interval.stop) / 2, interval.hits() + 1, active, emitted, unique);
                intervals.extend(emitted.iter().copied().filter(|item| item.stop - item.start >= minimum));
            }
        }
        let limit = self.size + 1;
        cursor = 0;
        // A confirmed unique prefix through minimum+1 produces this same
        // first interval in the final pass. Keep the duplicate and its order.
        if let Some((row, _, length)) = *unique {
            if length <= minimum + 1 && intervals.first().is_some_and(|hit|
                hit.start == 0 && hit.stop > minimum && hit.low == row && hit.hits() == 1)
            {
                cursor = minimum + 1;
                intervals.push(Interval {start: 0, stop: cursor, low: row, high: row + 1});
            }
        }
        while cursor + minimum < query.len() {
            let start = cursor;
            // An ambiguous base ends this interval. In the first minimum+1
            // bases it necessarily precedes any possible emission.
            if let Some(n) = query[start..=start + minimum].iter().position(|&b| b >= 4) {
                cursor += n + 1;
                continue;
            }
            let prefix = &query[start..start + PREFIX_LEN];
            let key = prefix.iter().fold(0usize, |v, &b| v * 4 + b as usize);
            let (mut forward, mut low, mut high) = *prefixes[key].get_or_insert_with(|| {
                let base = prefix[0] as usize;
                let (mut forward, _) = self.extend(0, limit, base);
                let (mut low, mut high) = self.extend(0, limit, 3 - base);
                for &b in &prefix[1..] {
                    let code = 3 - b as usize;
                    let (left, right) = self.extend(low, high, code);
                    let count = right - left;
                    if count < high - low && count != 0 {
                        forward += self.reverse_offset(low, high, code, count);
                    }
                    (low, high) = (left, right);
                }
                (forward, low, high)
            });
            cursor = start + PREFIX_LEN;
            while cursor < query.len() {
                let code = query[cursor];
                cursor += 1;
                if code >= 4 {
                    break;
                }
                let code = 3 - code as usize;
                let (left, right) = self.extend(low, high, code);
                let count = right - left;
                if count < high - low && count != 0 {
                    forward += self.reverse_offset(low, high, code, count);
                }
                (low, high) = (left, right);
                if cursor - start > minimum && count < 20 {
                    if count != 0 {
                        intervals.push(Interval {start, stop: cursor, low: forward, high: forward + count});
                    }
                    break;
                }
            }
        }
    }

    fn locate(&self, intervals: &[Interval], maximum_hits: usize, output: &mut Vec<u64>,
              unique: Option<(usize, usize, usize)>) {
        let header = output.len();
        output.extend_from_slice(&[0, 0]);
        let (mut repeat_start, mut repeat_stop, mut repeated) = (0, 0, 0);
        let limit = self.size / 2;
        let (mut contig, mut contig_start, mut contig_stop) = (0, 0, 0);
        let mut points = [(0, 0, 0); LOCATE_WIDTH];
        let mut positions = [0; LOCATE_WIDTH];
        // A known exact prefix proves an occurrence of every substring
        // inside it. Only reuse that coordinate for a single-hit interval.
        let prefix = unique.and_then(|(row, position, _)| {
            intervals.iter().take_while(|hit| hit.start == 0)
                .filter(|hit| hit.low == row && hit.hits() == 1)
                .map(|hit| (position, hit.stop)).max()
        });
        let mut resolved = 0u32;
        let mut resolve = |points: &[(usize, usize, usize)], positions: &mut [usize; LOCATE_WIDTH], resolved| {
            if points.len() == 1 {
                if resolved == 0 {
                    positions[0] = self.position(points[0].2);
                }
            } else {
                self.sampled_positions(points, positions, resolved);
            }
            for (&(start, stop, _), &position) in points.iter().zip(positions.iter()) {
                let length = stop - start;
                if (position < limit && limit < position + length) || position + length > self.size {
                    continue;
                }
                let forward = if position < limit { position } else { self.size - position - length };
                if forward < contig_start || forward + length > contig_stop {
                    let next = self.offsets.partition_point(|&offset| offset <= forward as u64);
                    let end = self.offsets.get(next).map_or(limit, |&offset| offset as usize);
                    if next == 0 || end < forward + length {
                        continue;
                    }
                    contig = next - 1;
                    contig_start = self.offsets[contig] as usize;
                    contig_stop = end;
                }
                output.extend_from_slice(&[start as u64, stop as u64, position as u64, contig as u64]);
            }
        };
        let mut used = 0;
        for &interval in intervals {
            let Interval {start, stop, low, high} = interval;
            if interval.hits() > maximum_hits {
                if start > repeat_stop {
                    repeated += repeat_stop - repeat_start;
                    repeat_start = start;
                }
                repeat_stop = repeat_stop.max(stop);
            }
            let step = (interval.hits() / maximum_hits).max(1);
            for row in (low..high.min(low + maximum_hits * step)).step_by(step) {
                if let Some((_, position, _)) = unique.filter(|x| x.0 == row) {
                    positions[used] = position;
                    resolved |= 1 << used;
                } else if let Some((position, _)) = prefix.filter(|&(_, end)| interval.hits() == 1 && stop <= end) {
                    positions[used] = position + start;
                    resolved |= 1 << used;
                }
                points[used] = (start, stop, row);
                used += 1;
                if used == LOCATE_WIDTH {
                    resolve(&points, &mut positions, resolved);
                    resolved = 0;
                    used = 0;
                }
            }
        }
        if used != 0 {
            resolve(&points[..used], &mut positions, resolved);
        }
        output[header] = ((output.len() - header - 2) / 4) as u64;
        output[header + 1] = (repeated + repeat_stop - repeat_start) as u64;
    }
}

struct Scratch {
    intervals: Vec<Interval>,
    active: Vec<Interval>,
    emitted: Vec<Interval>,
    prefixes: Vec<Option<Prefix>>,
    unique: Option<(usize, usize, usize)>,
}

impl Default for Scratch {
    fn default() -> Self {
        Self {
            intervals: Vec::new(), active: Vec::new(), emitted: Vec::new(),
            prefixes: vec![None; PREFIX_COUNT], unique: None,
        }
    }
}

fn partition(items: &mut [Interval], start: usize, stop: usize, depth: u32) {
    if start >= stop {
        return;
    }
    if depth <= 1 {
        let mut gap = stop - start + 1;
        loop {
            if gap > 2 {
                gap = (gap as f64 / 1.2473309501039787) as usize;
                if gap == 9 || gap == 10 {
                    gap = 11;
                }
            }
            let mut changed = false;
            for left in start..stop + 1 - gap {
                if items[left + gap].key() < items[left].key() {
                    items.swap(left, left + gap);
                    changed = true;
                }
            }
            if !changed && gap <= 2 {
                return;
            }
        }
    }
    let mut middle = start + (stop - start) / 2 + 1;
    if items[middle].key() < items[start].key() {
        if items[middle].key() < items[stop].key() {
            middle = stop;
        }
    } else {
        middle = if items[stop].key() < items[start].key() { start } else { stop };
    }
    let pivot = items[middle].key();
    items.swap(middle, stop);
    let (mut left, mut right) = (start, stop);
    loop {
        left += 1;
        while items[left].key() < pivot {
            left += 1;
        }
        right -= 1;
        while left <= right && pivot < items[right].key() {
            right -= 1;
        }
        if right <= left {
            break;
        }
        items.swap(left, right);
    }
    items.swap(left, stop);
    if stop - left > 16 {
        partition(items, left + 1, stop, depth - 1);
    }
    if left - start > 16 {
        partition(items, start, left - 1, depth - 1);
    }
}

fn order_intervals(items: &mut [Interval]) {
    if items.len() > 2 {
        let stop = items.len() - 1;
        partition(items, 0, stop, 2 * (stop.ilog2() + 1).max(2));
    }
    for i in 1..items.len() {
        let item = items[i];
        let mut slot = i;
        while slot > 0 && items[slot - 1].key() > item.key() {
            items[slot] = items[slot - 1];
            slot -= 1;
        }
        items[slot] = item;
    }
}

pub struct Batch(Vec<u64>);

// Inputs are borrowed only during this call. The caller must own the returned Batch.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn seed_batch(
    raw_words: *const u64, word_count: usize, raw_samples: *const u64, sample_count: usize,
    raw_reference: *const u8, reference_bytes: usize, size: usize, primary: usize, stride: usize,
    first: *const [usize; 4], totals: *const [usize; 4],
    offsets: *const u64, contigs: usize, codes: *const u8, base_count: usize,
    queries: *const usize, query_count: usize,
) -> *mut Batch {
    if size == 0 || size % 2 != 0 || primary > size || !stride.is_power_of_two()
        || reference_bytes < (size / 2).div_ceil(4) || raw_reference.is_null()
        || sample_count <= size / stride || contigs == 0 || query_count == 0
        || query_count > base_count || raw_words.is_null() || raw_samples.is_null()
        || offsets.is_null() || first.is_null() || totals.is_null() || codes.is_null() || queries.is_null()
    {
        return ptr::null_mut();
    }
    let last = size - 1;
    if word_count <= (last / 128) * 8 + 4 + (last % 128) / 32 {
        return ptr::null_mut();
    }
    let index = unsafe { PackedIndex {
        words: slice::from_raw_parts(raw_words, word_count),
        samples: slice::from_raw_parts(raw_samples, sample_count),
        reference: slice::from_raw_parts(raw_reference, reference_bytes),
        offsets: slice::from_raw_parts(offsets, contigs),
        first: &*first,
        totals: &*totals,
        size, primary, stride,
    } };
    let bases = unsafe { slice::from_raw_parts(codes, base_count) };
    let boundaries = unsafe { slice::from_raw_parts(queries, query_count + 1) };
    if boundaries[0] != 0 || boundaries[query_count] != base_count {
        return ptr::null_mut();
    }
    panic::catch_unwind(|| {
        let mut output = Vec::with_capacity(query_count * 14);
        let mut scratch = Scratch::default();
        for interval in boundaries.windows(2) {
            let query = &bases[interval[0]..interval[1]];
            if query.len() < 19 {
                output.extend_from_slice(&[0, 0]);
                continue;
            }
            index.collect(query, 19, &mut scratch);
            order_intervals(&mut scratch.intervals);
            index.locate(&scratch.intervals, 500, &mut output, scratch.unique);
        }
        Box::into_raw(Box::new(Batch(output)))
    }).unwrap_or(ptr::null_mut())
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn seed_batch_data(batch: *const Batch) -> *const u64 {
    unsafe { (*batch).0.as_ptr() }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn seed_batch_len(batch: *const Batch) -> usize {
    unsafe { (*batch).0.len() }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn seed_batch_free(batch: *mut Batch) {
    unsafe { drop(Box::from_raw(batch)); }
}
