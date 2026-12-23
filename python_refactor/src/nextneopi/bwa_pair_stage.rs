//! Primary-assembly ranking and mate selection over the worker's packed regions.
use std::cmp::Reverse;
use std::slice;

pub(super) const REGION_BYTES: usize = 69;
const HEADER_VALUES: usize = 6;
const RANK_VALUES: usize = 5;

#[link(name = "m")]
extern "C" {
    fn erfc(x: f64) -> f64;
    fn pow(x: f64, y: f64) -> f64;
}

#[derive(Clone, Copy)]
#[repr(C)]
pub struct InsertModel {
    lower: i64,
    upper: i64,
    mean: f64,
    deviation: f64,
    usable: i64,
}

impl InsertModel {
    fn contains(self, distance: i64) -> bool {
        self.usable != 0 && self.lower <= distance && distance <= self.upper
    }

    fn score(self, sum: i32, distance: i64) -> i32 {
        if self.deviation == 0.0 {
            return 0;
        }
        let tail = unsafe { erfc(((distance as f64 - self.mean) / self.deviation).abs() * 0.5f64.sqrt()) };
        if tail == 0.0 {
            return 0;
        }
        (sum as f64 + 0.721 * (2.0 * tail).ln() + 0.499).max(0.0) as i32
    }
}

#[derive(Clone, Copy)]
struct Region {
    q0: i32,
    q1: i32,
    r0: i64,
    r1: i64,
    score: i32,
    tandem: i32,
    repetitive: f64,
    close: i32,
    contig: i32,
}

impl Region {
    fn unpack(row: &[u8]) -> Self {
        let i32_at = |start| i32::from_le_bytes(row[start..start + 4].try_into().unwrap());
        let i64_at = |start| i64::from_le_bytes(row[start..start + 8].try_into().unwrap());
        Self { q0: i32_at(0), q1: i32_at(4), r0: i64_at(8), r1: i64_at(16), score: i32_at(24),
               tandem: i32_at(28), repetitive: f64::from_bits(i64_at(32) as u64), close: i32_at(40),
               contig: i32_at(44) }
    }

    fn mapq(self, suboptimal: i32, close: i32) -> i32 {
        let competitor = if suboptimal == 0 { 19 } else { suboptimal }.max(self.tandem);
        if competitor >= self.score {
            return 0;
        }
        let length = i64::from(self.q1 - self.q0).max(self.r1 - self.r0) as f64;
        let identity = 1.0 - (length - f64::from(self.score)) / 5.0 / length;
        let scale = if length < 50.0 { 1.0 } else { 3.0 / length.ln() };
        let strength = unsafe { pow(scale * identity * identity, 2.0) };
        let mut quality = (6.02 * f64::from(self.score - competitor) * strength + 0.499) as i32;
        if close != 0 {
            quality -= (4.343 * (f64::from(close) + 1.0).ln() + 0.499) as i32;
        }
        (f64::from(quality.clamp(0, 60)) * (1.0 - self.repetitive) + 0.499) as i32
    }
}

fn alignment_hash(mut value: u64) -> u64 {
    value = value.wrapping_add(!(value << 32));
    value ^= value >> 22;
    value = value.wrapping_add(!(value << 13));
    value ^= value >> 8;
    value = value.wrapping_add(value << 3);
    value ^= value >> 15;
    value = value.wrapping_add(!(value << 27));
    value ^ (value >> 31)
}

struct Rank {
    region: Region,
    input: usize,
    hash: u64,
    parent: Option<usize>,
    suboptimal: i32,
    close: i32,
    mapq: i32,
}

fn rank_end(data: &[u8], read_number: u64, ordered: &mut Vec<Rank>) {
    ordered.clear();
    for (input, row) in data.chunks_exact(REGION_BYTES).enumerate() {
        let region = Region::unpack(row);
        ordered.push(Rank { region, input, hash: alignment_hash(read_number.wrapping_add(input as u64)),
                            parent: None, suboptimal: 0, close: region.close, mapq: 0 });
    }
    ordered.sort_unstable_by_key(|rank| (Reverse(rank.region.score), rank.hash, rank.input));
    for i in 0..ordered.len() {
        let child = ordered[i].region;
        for j in 0..i {
            let parent = &mut ordered[j];
            if parent.parent.is_some() {
                continue;
            }
            let region = parent.region;
            let overlap = region.q1.min(child.q1) - region.q0.max(child.q0);
            let span = (region.q1 - region.q0).min(child.q1 - child.q0);
            if overlap > 0 && 2 * overlap >= span {
                if parent.suboptimal == 0 {
                    parent.suboptimal = child.score;
                }
                if region.score - child.score <= 7 {
                    parent.close += 1;
                }
                ordered[i].parent = Some(j);
                break;
            }
        }
    }
    for rank in ordered.iter_mut().filter(|rank| rank.parent.is_none()) {
        rank.mapq = rank.region.mapq(rank.suboptimal, rank.close);
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Hit {
    contig: i32,
    coordinate: i64,
    score: i32,
    rank: usize,
    reverse: bool,
    read: usize,
}

type Pair = (i32, u32, usize, usize);

fn score_pairs(
    ends: &[Vec<Rank>; 2], length: i64, models: &[InsertModel; 4], pair_number: u64,
    hits: &mut Vec<Hit>, pairs: &mut Vec<Pair>,
) -> Option<([usize; 2], i32, i32, usize)> {
    if ends.iter().any(Vec::is_empty) {
        return None;
    }
    hits.clear();
    pairs.clear();
    for (read, end) in ends.iter().enumerate() {
        for (rank, item) in end.iter().enumerate() {
            let region = item.region;
            let reverse = region.r0 >= length;
            let coordinate = if reverse { 2 * length - 1 - region.r0 } else { region.r0 };
            hits.push(Hit { contig: region.contig, coordinate, score: region.score, rank, reverse, read });
        }
    }
    hits.sort_unstable();
    let maximum = models.iter().filter(|m| m.usable != 0).map(|m| m.upper).max()?;
    let tie_seed = ((pair_number << 8) as i32) as u64;
    let mut best = None;
    let mut runner_up = None;
    for (j, &right) in hits.iter().enumerate() {
        for i in (0..j).rev() {
            let left = hits[i];
            let distance = right.coordinate - left.coordinate;
            if left.contig != right.contig || distance > maximum {
                break;
            }
            let model = models[2 * usize::from(left.reverse) + usize::from(right.reverse)];
            if left.read == right.read || !model.contains(distance) {
                continue;
            }
            let score = model.score(left.score + right.score, distance);
            let tie = alignment_hash((((i as u64) << 32) | j as u64) ^ tie_seed) as u32;
            let pair = (score, tie, i, j);
            pairs.push(pair);
            if best.map_or(true, |current| current < pair) {
                runner_up = best;
                best = Some(pair);
            } else if runner_up.map_or(true, |current| current < pair) {
                runner_up = Some(pair);
            }
        }
    }
    let (score, _, i, j) = best?;
    let left = hits[i];
    let right = hits[j];
    let mut indices = [0, 0];
    indices[left.read] = left.rank;
    indices[right.read] = right.rank;
    let second = runner_up.map_or(0, |pair| pair.0);
    let close = pairs.iter().filter(|pair| Some(**pair) != best && second - pair.0 <= 7).count();
    Some((indices, score, second, close))
}

fn fallback_proper(left: &Rank, right: &Rank, length: i64, models: &[InsertModel; 4]) -> bool {
    if left.region.contig != right.region.contig {
        return false;
    }
    let a = left.region.r0;
    let b = right.region.r0;
    let opposite = (a >= length) != (b >= length);
    let projected = if opposite { 2 * length - 1 - b } else { b };
    let orientation = usize::from(opposite) ^ if projected <= a { 3 } else { 0 };
    models[orientation].contains((projected - a).abs())
}

#[derive(Default)]
struct Scratch {
    ends: [Vec<Rank>; 2],
    hits: Vec<Hit>,
    pairs: Vec<Pair>,
}

thread_local! {
    static SCRATCH: std::cell::RefCell<Scratch> = std::cell::RefCell::default();
}

fn decide(
    left: &[u8], right: &[u8], length: i64, number: u64, models: &[InsertModel; 4],
    output: &mut [i64], scratch: &mut Scratch,
) {
    let ends = &mut scratch.ends;
    rank_end(left, 2 * number, &mut ends[0]);
    rank_end(right, 2 * number + 1, &mut ends[1]);
    let mut decision = [-1, -1, 0, 0, 0, 0];
    for (read, end) in ends.iter().enumerate() {
        if let Some(rank) = end.first().filter(|rank| rank.region.score >= 30) {
            decision[read] = rank.input as i64;
            decision[2 + read] = i64::from(rank.mapq);
        }
    }
    if decision[0] >= 0 && decision[1] >= 0 {
        decision[4] = i64::from(fallback_proper(&ends[0][0], &ends[1][0], length, models));
    }
    // A second sufficiently strong primary forces the non-paired output path.
    let pairable = ends.iter().all(|end| !end.is_empty() &&
        !end[1..].iter().any(|rank| rank.parent.is_none() && rank.region.score >= 30));
    if pairable {
        if let Some((picks, score, second, close)) =
            score_pairs(ends, length, models, number, &mut scratch.hits, &mut scratch.pairs)
        {
            if score > 0 {
                let solo = ends[0][0].region.score + ends[1][0].region.score - 17;
                if score > solo {
                    let mut quality = (6.02 * f64::from(score - second.max(solo)) + 0.499) as i32;
                    if close != 0 {
                        quality -= (4.343 * ((close + 1) as f64).ln() + 0.499) as i32;
                    }
                    let repeats = 0.5 * (ends[0][0].region.repetitive + ends[1][0].region.repetitive);
                    quality = (f64::from(quality.clamp(0, 60)) * (1.0 - repeats) + 0.499) as i32;
                    for read in 0..2 {
                        let end = &ends[read];
                        let rank = &end[picks[read]];
                        let competitor = rank.parent.map_or(rank.suboptimal, |i| end[i].region.score);
                        let single = rank.region.mapq(competitor, rank.close);
                        let cap = (6.02 * f64::from(rank.region.score - rank.region.tandem) + 0.499) as i32;
                        let mapq = single.max(quality.min(single + 40)).min(cap);
                        decision[read] = rank.input as i64;
                        decision[2 + read] = i64::from(mapq);
                    }
                    decision[4] = 1;
                } else {
                    for read in 0..2 {
                        decision[read] = ends[read][0].input as i64;
                        decision[2 + read] = i64::from(ends[read][0].mapq);
                    }
                    decision[4] = 0;
                }
                decision[5] = 1;
            }
        }
    }
    output[..HEADER_VALUES].copy_from_slice(&decision);
    for (values, rank) in output[HEADER_VALUES..].chunks_exact_mut(RANK_VALUES).zip(ends.iter().flatten()) {
        values.copy_from_slice(&[rank.input as i64, rank.parent.map_or(-1, |i| i as i64),
                                 i64::from(rank.suboptimal), i64::from(rank.close), i64::from(rank.mapq)]);
    }
}

/// Consume the native worker's two encoded region lists. Alternate-assembly
/// cases return zero and are handled by the existing general implementation.
#[no_mangle]
pub unsafe extern "C" fn pair_decision(
    left: *const u8, left_bytes: usize, right: *const u8, right_bytes: usize,
    length: i64, number: u64, models: *const [InsertModel; 4], output: *mut i64,
) -> i32 {
    if left.is_null() || right.is_null() || models.is_null() || output.is_null()
        || left_bytes % REGION_BYTES != 0 || right_bytes % REGION_BYTES != 0
        || (left_bytes == REGION_BYTES && right_bytes == REGION_BYTES)
    {
        return 0;
    }
    let left = slice::from_raw_parts(left, left_bytes);
    let right = slice::from_raw_parts(right, right_bytes);
    if left.chunks_exact(REGION_BYTES).chain(right.chunks_exact(REGION_BYTES)).any(|row| row[REGION_BYTES - 1] != 0) {
        return 0;
    }
    let size = HEADER_VALUES + (left_bytes + right_bytes) / REGION_BYTES * RANK_VALUES;
    SCRATCH.with(|scratch| {
        decide(left, right, length, number, &*models, slice::from_raw_parts_mut(output, size), &mut scratch.borrow_mut());
    });
    1
}


// For the standard opposite-strand model, prove that each eligible
// anchor already has a mate in its rescue window. The first uncovered
// window must go through the Python implementation, even for a failed
// rescue: that path may run a region reduction on its own.
fn covered(anchors: &[u8], mates: &[u8], length: i64, model: InsertModel) -> bool {
    let floor = Region::unpack(anchors).score - 17;
    for row in anchors.chunks_exact(REGION_BYTES).take(50) {
        let anchor = Region::unpack(row);
        if anchor.score < floor {
            break;
        }
        let target = 2 * length - 1 - anchor.r0;
        let low = target - model.upper;
        let high = target - model.lower.max(1);
        if !mates.chunks_exact(REGION_BYTES).any(|mate| {
            let r = Region::unpack(mate).r0;
            (r >= length) != (anchor.r0 >= length) && low <= r && r <= high
        }) {
            return false;
        }
    }
    true
}

fn primary_only(
    left: &[u8], right: &[u8], length: i64, number: u64,
    models: &[InsertModel; 4], scratch: &mut Scratch, result: &mut [i32],
) {
    if left.is_empty() || right.is_empty()
        || left.len() + right.len() == 2 * REGION_BYTES
        || left.len().max(right.len()) > 32 * REGION_BYTES
        || left.chunks_exact(REGION_BYTES).chain(right.chunks_exact(REGION_BYTES))
            .any(|row| row[REGION_BYTES - 1] != 0)
        || !covered(left, right, length, models[1]) || !covered(right, left, length, models[1])
    {
        return;
    }
    let mut header = [0; HEADER_VALUES];
    decide(left, right, length, number, models, &mut header, scratch);
    if header[5] == 0 {
        return;
    }
    for (read, end) in scratch.ends.iter().enumerate() {
        let top = &end[0];
        // A non-leading pick changes secondary links. An XA entry requires
        // its own traceback. Leave both to the existing record writer.
        if top.input as i64 != header[read] || end[1..].iter().any(|r|
            r.parent == Some(0) &&
            f64::from(r.region.score) >= f64::from(0.8_f32) * f64::from(top.region.score))
        {
            return;
        }
        result[5 + read] = top.suboptimal;
    }
    for i in 0..5 {
        result[i] = header[i] as i32;
    }
}

/// Encoded ends in alternating R1/R2 order. Each result has seven i32
/// slots (two indexes, two MAPQs, proper, two XS scores). -1 in the
/// first slot selects the original path for this pair.
#[no_mangle]
pub unsafe extern "C" fn primary_pairs(
    data: *const u8, size: usize, sizes: *const u32, count: usize,
    length: i64, start: u64, models: *const [InsertModel; 4], output: *mut i32,
) -> i32 {
    if count == 0 || count > 4096 || data.is_null() || sizes.is_null()
        || output.is_null() || models.is_null() || length <= 0 {
        return 0;
    }
    let models = &*models;
    if models[1].usable == 0 || [0, 2, 3].iter().any(|&i| models[i].usable != 0) {
        return 0;
    }
    let sizes = slice::from_raw_parts(sizes, 2 * count);
    if sizes.iter().any(|&v| v as usize % REGION_BYTES != 0)
        || sizes.iter().map(|&v| v as usize).sum::<usize>() != size {
        return 0;
    }
    let data = slice::from_raw_parts(data, size);
    let result = slice::from_raw_parts_mut(output, 7 * count);
    SCRATCH.with(|scratch| {
        let mut work = scratch.borrow_mut();
        let mut offset = 0;
        for (i, output) in result.chunks_exact_mut(7).enumerate() {
            output[0] = -1;
            let mid = offset + sizes[2 * i] as usize;
            let end = mid + sizes[2 * i + 1] as usize;
            primary_only(&data[offset..mid], &data[mid..end], length, start + i as u64,
                         models, &mut work, output);
            offset = end;
        }
    });
    1
}
