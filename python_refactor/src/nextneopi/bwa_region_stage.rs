//! Extend BWA-MEM chains directly from their packed numeric rows.
use std::cmp::Reverse;
use std::slice;
use super::Batch;
use super::bwa_pair_stage::REGION_BYTES;

const BAND: i64 = 100;
const OUTPUT_FIELDS: usize = 10;
const REDUCED: u64 = 1;
const MERGE_SPLITS: u64 = 2;
type Seed = [i64; 3];
type Slot = [i64; 3];
type Candidate = [i64; OUTPUT_FIELDS];

const NODE_KEYS: usize = 9;
const NO_INDEX: usize = usize::MAX;

struct Node {
    count: usize,
    entries: [usize; NODE_KEYS],
    children: [usize; NODE_KEYS + 1],
}

impl Default for Node {
    fn default() -> Self {
        Self { count: 0, entries: [NO_INDEX; NODE_KEYS], children: [NO_INDEX; NODE_KEYS + 1] }
    }
}

#[derive(Default)]
struct Chains {
    nodes: Vec<Node>,
    last: Vec<usize>,
    next: Vec<usize>,
    walk: Vec<(usize, usize)>,
    slots: Vec<Slot>,
    seeds: Vec<Seed>,
}

impl Chains {
    fn split_child(&mut self, node: usize, slot: usize) {
        let middle = NODE_KEYS / 2;
        let child = self.nodes[node].children[slot];
        let entry = self.nodes[child].entries[middle];
        let mut sibling = Node { count: middle, ..Node::default() };
        sibling.entries[..middle].copy_from_slice(&self.nodes[child].entries[middle + 1..]);
        sibling.children[..=middle].copy_from_slice(&self.nodes[child].children[middle + 1..]);
        self.nodes[child].count = middle;
        let sibling_id = self.nodes.len();
        self.nodes.push(sibling);
        let parent = &mut self.nodes[node];
        parent.entries.copy_within(slot..parent.count, slot + 1);
        parent.children.copy_within(slot + 1..parent.count + 1, slot + 2);
        parent.entries[slot] = entry;
        parent.children[slot + 1] = sibling_id;
        parent.count += 1;
    }

    fn assemble(&mut self, hits: &[[u64; 4]], length: i64) {
        self.nodes.clear();
        self.nodes.push(Node::default());
        self.last.clear();
        self.last.extend(0..hits.len());
        self.next.clear();
        self.next.resize(hits.len(), NO_INDEX);
        self.slots.clear();
        self.seeds.clear();
        let mut root = 0;
        for (hit, &[q, end, position, rid]) in hits.iter().enumerate() {
            let slot_for = |node: &Node| {
                node.entries[..node.count].partition_point(|&i| hits[i][2] < position)
            };
            let length_of = end - q;
            let mut node = root;
            let mut previous = NO_INDEX;
            while node != NO_INDEX {
                let current = &self.nodes[node];
                let slot = slot_for(current);
                if slot < current.count && hits[current.entries[slot]][2] == position {
                    previous = current.entries[slot];
                    break;
                }
                if slot != 0 {
                    previous = current.entries[slot - 1];
                }
                node = current.children[slot];
            }
            if previous != NO_INDEX && hits[previous][3] == rid {
                let [first_q, _, first_position, _] = hits[previous];
                let last = self.last[previous];
                let [last_q, last_end, last_position, _] = hits[last];
                if first_q <= q && end <= last_end && first_position <= position
                    && position + length_of <= last_position + last_end - last_q {
                    continue;
                }
                let q_gap = q as i64 - last_q as i64;
                let r_gap = position as i64 - last_position as i64;
                if (last_position < length as u64) == (position < length as u64) && r_gap >= 0
                    && (q_gap - r_gap).abs() <= BAND && q_gap.max(r_gap) - ((last_end - last_q) as i64) < 10_000 {
                    self.next[last] = hit;
                    self.last[previous] = hit;
                    continue;
                }
            }
            if self.nodes[root].count == NODE_KEYS {
                let mut parent = Node::default();
                parent.children[0] = root;
                root = self.nodes.len();
                self.nodes.push(parent);
                self.split_child(root, 0);
            }
            node = root;
            loop {
                let current = &self.nodes[node];
                let mut slot = slot_for(current);
                if slot < current.count && hits[current.entries[slot]][2] == position {
                    slot += 1;
                }
                let child = current.children[slot];
                if child == NO_INDEX {
                    let current = &mut self.nodes[node];
                    current.entries.copy_within(slot..current.count, slot + 1);
                    current.entries[slot] = hit;
                    current.count += 1;
                    break;
                }
                if self.nodes[child].count == NODE_KEYS {
                    self.split_child(node, slot);
                    if position > hits[self.nodes[node].entries[slot]][2] {
                        slot += 1;
                    }
                }
                node = self.nodes[node].children[slot];
            }
        }
        self.walk.clear();
        self.walk.push((root, 0));
        while let Some((node, step)) = self.walk.pop() {
            let current = &self.nodes[node];
            if step > 2 * current.count {
                continue;
            }
            self.walk.push((node, step + 1));
            if step % 2 == 0 {
                let child = current.children[step / 2];
                if child != NO_INDEX {
                    self.walk.push((child, 0));
                }
                continue;
            }
            let mut hit = current.entries[step / 2];
            let begin = self.seeds.len();
            let rid = hits[hit][3] as i64;
            while hit != NO_INDEX {
                let [start, stop, position, _] = hits[hit];
                self.seeds.push([start as i64, position as i64, (stop - start) as i64]);
                hit = self.next[hit];
            }
            self.slots.push([rid, begin as i64, self.seeds.len() as i64]);
        }
    }
}

#[derive(Clone, Copy)]
struct WeightedChain {
    slot: Slot,
    q0: i64,
    q1: i64,
    weight: i64,
    alternate: bool,
}

fn chain_weight(seeds: &[Seed]) -> i64 {
    let (mut q_end, mut r_end, mut q_weight, mut r_weight) = (0, 0, 0, 0);
    for &[q, r, span] in seeds {
        q_weight += (q + span - q.max(q_end)).max(0);
        r_weight += (r + span - r.max(r_end)).max(0);
        q_end = q_end.max(q + span);
        r_end = r_end.max(r + span);
    }
    q_weight.min(r_weight).min((1 << 30) - 1)
}

// Preserve BWA's equal-key order before the stable final pass.
fn partition<T, K: Ord + Copy>(items: &mut [T], key: impl Fn(&T) -> K + Copy, begin: usize, end: usize, depth: u32) {
    if depth <= 1 {
        let mut gap = end - begin + 1;
        loop {
            if gap > 2 {
                gap = (gap as f64 / 1.2473309501039787) as usize;
                if gap == 9 || gap == 10 {
                    gap = 11;
                }
            }
            let mut changed = false;
            for i in begin..=end - gap {
                if key(&items[i + gap]) < key(&items[i]) {
                    items.swap(i, i + gap);
                    changed = true;
                }
            }
            if !changed && gap <= 2 {
                break;
            }
        }
        return;
    }
    let mut middle = begin + (end - begin) / 2 + 1;
    if key(&items[middle]) < key(&items[begin]) {
        if key(&items[middle]) < key(&items[end]) {
            middle = end;
        }
    } else {
        middle = if key(&items[end]) < key(&items[begin]) { begin } else { end };
    }
    let pivot = key(&items[middle]);
    items.swap(middle, end);
    let (mut left, mut right) = (begin, end);
    loop {
        left += 1;
        while key(&items[left]) < pivot {
            left += 1;
        }
        right -= 1;
        while left <= right && pivot < key(&items[right]) {
            right -= 1;
        }
        if right <= left {
            break;
        }
        items.swap(left, right);
    }
    items.swap(left, end);
    if left - begin > 16 {
        partition(items, key, begin, left - 1, depth - 1);
    }
    if end - left > 16 {
        partition(items, key, left + 1, end, depth - 1);
    }
}

fn sort_bwa<T, K: Ord + Copy>(items: &mut [T], key: impl Fn(&T) -> K + Copy) {
    if items.len() > 2 {
        let end = items.len() - 1;
        let depth = (usize::BITS - end.leading_zeros()).max(2);
        partition(items, key, 0, end, 2 * depth);
    }
    items.sort_by_key(key);
}

#[derive(Default)]
struct Workspace {
    chains: Vec<WeightedChain>,
    kept: Vec<bool>,
    shadow: Vec<usize>,
    representatives: Vec<usize>,
    seed_order: Vec<usize>,
    accepted: Vec<usize>,
    target: Vec<u8>,
    rows: [Vec<i32>; 2],
}

impl Workspace {
    fn filter(&mut self, slots: &[Slot], seeds: &[Seed], alternate: &[u8]) {
        self.chains.clear();
        self.kept.clear();
        self.kept.resize(slots.len(), false);
        self.shadow.clear();
        self.shadow.resize(slots.len(), usize::MAX);
        self.representatives.clear();
        for &[rid, begin, end] in slots {
            let chain = &seeds[begin as usize..end as usize];
            let last = chain[chain.len() - 1];
            self.chains.push(WeightedChain { slot: [rid, begin, end], q0: chain[0][0], q1: last[0] + last[2],
                                             weight: chain_weight(chain), alternate: alternate[rid as usize] != 0 });
        }
        sort_bwa(&mut self.chains, |chain| Reverse(chain.weight));
        'candidate: for (i, chain) in self.chains.iter().enumerate() {
            for &j in &self.representatives {
                let other = self.chains[j];
                let shared = chain.q1.min(other.q1) - chain.q0.max(other.q0);
                let span = (chain.q1 - chain.q0).min(other.q1 - other.q0);
                if shared <= 0 || (other.alternate && !chain.alternate) || 2 * shared < span || span >= 10_000 {
                    continue;
                }
                if self.shadow[j] == usize::MAX {
                    self.shadow[j] = i;
                }
                if 2 * chain.weight < other.weight && other.weight - chain.weight >= 38 {
                    continue 'candidate;
                }
            }
            self.representatives.push(i);
            self.kept[i] = true;
        }
        for &i in &self.shadow {
            if i != usize::MAX {
                self.kept[i] = true;
            }
        }
    }
}

#[inline]
fn maximum_gap(length: i64) -> i64 {
    (length - 5).clamp(1, 2 * BAND)
}

fn fill_target(pac: &[u8], length: i64, begin: i64, end: i64, target: &mut Vec<u8>) {
    let reverse = begin >= length;
    target.clear();
    for position in begin..end {
        let forward = if reverse { 2 * length - 1 - position } else { position } as usize;
        let code = (pac[forward / 4] >> (2 * (3 - forward % 4))) & 3;
        target.push(if reverse { 3 - code } else { code });
    }
}

#[inline]
fn gap_extension(
    query: &[u8], target: &[u8], reverse: bool, initial: i32, band: i32, rows: &mut [Vec<i32>; 2],
) -> (i32, i64, i64, i64, i32, i32) {
    let width = query.len() as i32;
    let band = band.min(width);
    let [diagonal, deletion] = rows;
    diagonal.clear();
    diagonal.extend((0..=width).map(|i| if i == 0 { initial } else { (initial - 6 - i).max(0) }));
    deletion.clear();
    deletion.resize(width as usize + 1, 0);
    let (mut best, mut best_col, mut best_row, mut full_row, mut full_score, mut max_offset) =
        (initial, -1, -1, -1, -1, 0);
    let (mut begin, mut end) = (0, width);
    for y in 0..target.len() as i32 {
        let t = target[if reverse { target.len() - 1 - y as usize } else { y as usize }];
        begin = begin.max(y - band);
        end = end.min(y + band + 1);
        if begin > end {
            break;
        }
        let mut left = if begin == 0 { (initial - 7 - y).max(0) } else { 0 };
        let (mut insertion, mut row_best, mut row_col) = (0, 0, -1);
        for x in begin..end {
            let col = x as usize;
            let q = query[if reverse { query.len() - 1 - col } else { col }];
            let delta = if q == 4 { -1 } else if q == t { 1 } else { -4 };
            let matched = if diagonal[col] != 0 { diagonal[col] + delta } else { 0 };
            let score = matched.max(deletion[col]).max(insertion);
            diagonal[col] = left;
            left = score;
            deletion[col] = (matched - 7).max(deletion[col] - 1).max(0);
            insertion = (matched - 7).max(insertion - 1).max(0);
            if score >= row_best {
                row_best = score;
                row_col = x;
            }
        }
        diagonal[end as usize] = left;
        deletion[end as usize] = 0;
        if end == width && left >= full_score {
            full_score = left;
            full_row = y;
        }
        if row_best == 0 {
            break;
        }
        if row_best > best {
            best = row_best;
            best_row = y;
            best_col = row_col;
            max_offset = max_offset.max((row_col - y).abs());
        } else if best - row_best - ((y - best_row) - (row_col - best_col)).abs() > 100 {
            break;
        }
        while begin < end && diagonal[begin as usize] == 0 && deletion[begin as usize] == 0 {
            begin += 1;
        }
        while end >= begin && diagonal[end as usize] == 0 && deletion[end as usize] == 0 {
            end -= 1;
        }
        end = (end + 2).min(width);
    }
    (best, i64::from(best_col + 1), i64::from(best_row + 1), i64::from(full_row + 1), full_score, max_offset)
}

fn extend(query: &[u8], target: &[u8], reverse: bool, initial: i64, rows: &mut [Vec<i32>; 2])
    -> (i64, i64, i64, i64, i64)
{
    let exact = if reverse { target.ends_with(query) } else { target.starts_with(query) };
    if exact && !query.contains(&4) {
        let span = query.len() as i64;
        return (initial + span, span, span, initial + span, BAND);
    }
    let width = BAND as i32;
    let mut band = width;
    let mut result = gap_extension(query, target, reverse, initial as i32, band, rows);
    if result.5 >= (width >> 1) + (width >> 2) {
        band *= 2;
        result = gap_extension(query, target, reverse, initial as i32, band, rows);
    }
    let (best, q, r, full_r, full_score, _) = result;
    if full_score > 0 && full_score > best - 5 {
        (i64::from(best), query.len() as i64, full_r, i64::from(full_score), i64::from(band))
    } else {
        (i64::from(best), q, r, i64::from(best), i64::from(band))
    }
}

fn redundant(seed: Seed, previous: &[Candidate], rid: i64, reverse: bool, query_len: i64, length: i64) -> bool {
    let [q, r, span] = seed;
    for &[q0, q1, r0, r1, _, contig, _, band, size, _] in previous {
        if contig != rid || (r0 >= length) != reverse || q0 > q || q + span > q1
            || r0 > r || r + span > r1 || (span - size) as f64 > 0.1 * query_len as f64 {
            continue;
        }
        let (left_q, left_r) = (q - q0, r - r0);
        let (right_q, right_r) = (q1 - q - span, r1 - r - span);
        if (left_q - left_r).abs() < band.min(maximum_gap(left_q.min(left_r)))
            || (right_q - right_r).abs() < band.min(maximum_gap(right_q.min(right_r))) {
            return true;
        }
    }
    false
}

fn candidates(
    query: &[u8], pac: &[u8], length: i64, offsets: &[i64], alternate: &[u8], slots: &[Slot], seeds: &[Seed],
    output: &mut [Candidate], work: &mut Workspace,
) -> usize {
    let query_len = query.len() as i64;
    if let [single] = slots {
        let [rid, begin, end] = *single;
        let chain = &seeds[begin as usize..end as usize];
        let start = chain[0][1] - chain[0][0];
        if chain.iter().any(|s| s[2] == query_len) && chain.iter().all(|&[q, r, _]| r == start + q) {
            output[0] = [0, query_len, start, start + query_len, query_len, rid, query_len, BAND,
                         query_len, chain.iter().map(|s| s[2]).sum()];
            return 1;
        }
    }
    work.filter(slots, seeds, alternate);
    let mut count = 0;
    for (choice, &kept) in work.chains.iter().zip(&work.kept) {
        if !kept {
            continue;
        }
        let [rid, begin, end] = choice.slot;
        let chain = &seeds[begin as usize..end as usize];
        let reverse = chain[0][1] >= length;
        let (mut low, mut high) = (offsets[rid as usize], offsets.get(rid as usize + 1).copied().unwrap_or(length));
        if reverse {
            (low, high) = (2 * length - high, 2 * length - low);
        }
        work.seed_order.clear();
        work.seed_order.extend(0..chain.len());
        work.seed_order.sort_unstable_by_key(|&i| Reverse((chain[i][2], i)));
        work.accepted.clear();
        let mut fetch = None;
        for &i in &work.seed_order {
            let seed @ [q, r, span] = chain[i];
            if redundant(seed, &output[..count], rid, reverse, query_len, length)
                && !work.accepted.iter().any(|&j| {
                    let [oq, or, ol] = chain[j];
                    let shared = (q + span).min(oq + ol) - q.max(oq);
                    (ol as f64) >= 0.95 * span as f64 && shared >= span >> 2 && q - oq != r - or
                })
            {
                continue;
            }
            work.accepted.push(i);
            let (mut q0, mut q1, mut r0, mut r1) = (q, q + span, r, r + span);
            let (mut score, mut true_score, mut band) = (span, span, BAND);
            if q0 != 0 || q1 != query_len {
                let start = *fetch.get_or_insert_with(|| {
                    let begin = chain.iter().map(|&[q, r, _]| r - q - maximum_gap(q)).min().unwrap().max(low);
                    let end = chain.iter().map(|&[q, r, span]| r - q + query_len + maximum_gap(query_len - q - span))
                        .max().unwrap().min(high);
                    fill_target(pac, length, begin, end, &mut work.target);
                    begin
                });
                if q0 != 0 {
                    let (best, dq, dr, exact, width) = extend(&query[..q0 as usize], &work.target[..(r0 - start) as usize],
                                                              true, score, &mut work.rows);
                    q0 -= dq;
                    r0 -= dr;
                    score = best;
                    true_score = exact;
                    band = width;
                }
                if q1 < query_len {
                    let (best, dq, dr, exact, width) = extend(&query[q1 as usize..], &work.target[(r1 - start) as usize..],
                                                              false, score, &mut work.rows);
                    q1 += dq;
                    r1 += dr;
                    true_score += exact - score;
                    score = best;
                    band = band.max(width);
                }
            }
            let coverage = chain.iter().filter(|&&[q, r, span]| q0 <= q && q + span <= q1 && r0 <= r && r + span <= r1)
                .map(|s| s[2]).sum();
            output[count] = [q0, q1, r0, r1, score, rid, true_score, band, span, coverage];
            count += 1;
        }
    }
    count
}

thread_local! {
    static WORKSPACE: std::cell::RefCell<Workspace> = std::cell::RefCell::default();
}

#[derive(Default)]
struct Reduction {
    ordered: Vec<Candidate>,
    removed: Vec<bool>,
}

fn may_join(left: &Candidate, right: &Candidate, reference_length: i64) -> bool {
    let [aq0, aq1, ar0, ar1, ..] = *left;
    let [bq0, bq1, br0, br1, ..] = *right;
    if !(ar0 < br0 && br0 < br1 && ar1 < br1 && aq0 < bq0 && bq0 < bq1 && aq1 < bq1)
        || (ar0 >= reference_length) != (br0 >= reference_length) {
        return false;
    }
    let query_overlap = aq1 - bq0;
    let reference_overlap = ar1 - br0;
    let overlap = query_overlap.min(reference_overlap) >= 0;
    let required = (query_overlap - reference_overlap).abs();
    let relative = (reference_overlap as f64 / (br1 - ar0) as f64
        - query_overlap as f64 / (bq1 - aq0) as f64).abs();
    required <= (if overlap { 4 } else { 2 }) * BAND
        && relative < if overlap { 0.1 } else { 0.05 }
}

fn alignment_key(region: &Candidate) -> (Reverse<i64>, i64, i64) {
    (Reverse(region[4]), region[2], region[0])
}

impl Reduction {
    fn reduce<'a>(&'a mut self, regions: &[Candidate], reference_length: Option<i64>) -> Option<&'a [Candidate]> {
        self.ordered.clear();
        self.ordered.extend_from_slice(regions);
        sort_bwa(&mut self.ordered, |region| region[3]);
        self.removed.clear();
        self.removed.resize(regions.len(), false);
        for i in 1..self.ordered.len() {
            let right = &self.ordered[i];
            let [bq0, bq1, br0, br1, b_score, b_contig, ..] = *right;
            for j in (0..i).rev() {
                let left = &self.ordered[j];
                let [aq0, aq1, ar0, ar1, a_score, a_contig, ..] = *left;
                if a_contig != b_contig || br0 >= ar1 + 10_000 {
                    break;
                }
                if self.removed[j] {
                    continue;
                }
                let query_overlap = if aq0 < bq0 { aq1 - bq0 } else { bq1 - aq0 };
                let reference_overlap = ar1 - br0;
                if query_overlap as f64 > 0.95 * (aq1 - aq0).min(bq1 - bq0) as f64
                    && reference_overlap as f64 > 0.95 * (ar1 - ar0).min(br1 - br0) as f64 {
                    if b_score < a_score {
                        self.removed[i] = true;
                        break;
                    }
                    self.removed[j] = true;
                } else if reference_length.is_some_and(|len| may_join(left, right, len)) {
                    // The exact split-alignment traceback can also change the
                    // later comparisons. Hand it all original rows in order.
                    return None;
                }
            }
        }
        let mut removed = self.removed.iter();
        self.ordered.retain(|_| !removed.next().unwrap());
        sort_bwa(&mut self.ordered, alignment_key);
        self.ordered.dedup_by_key(|region| alignment_key(region));
        Some(&self.ordered)
    }
}

fn summarize(regions: &[Candidate]) -> [u64; 4] {
    let Some(&[q0, q1, r0, _, score, contig, ..]) = regions.first() else {
        return [u64::MAX, 0, 0, 0];
    };
    let suboptimal = regions[1..].iter().find(|region| {
        let overlap = q1.min(region[1]) - q0.max(region[0]);
        overlap > 0 && 2 * overlap >= (q1 - q0).min(region[1] - region[0])
    }).map_or(19, |region| region[4]);
    [contig as u64, r0 as u64, score as u64, suboptimal as u64]
}

fn pack_regions(
    output: &mut Vec<u64>, regions: &[Candidate], repeated: u64, query_length: usize, components: i32, alternate: &[u8],
) {
    let bytes = regions.len() * REGION_BYTES;
    let start = output.len();
    output.resize(start + bytes.div_ceil(8), 0);
    let packed = unsafe { slice::from_raw_parts_mut(output[start..].as_mut_ptr().cast::<u8>(), bytes) };
    let fraction = (repeated as f64 / query_length as f64) as f32 as f64;
    for (row, &[q0, q1, r0, r1, score, rid, true_score, bandwidth, seed_length, coverage]) in
        packed.chunks_exact_mut(REGION_BYTES).zip(regions)
    {
        // Wire format shared with _REGION_RECORD in bwa_native.py.
        row[0..4].copy_from_slice(&(q0 as i32).to_le_bytes());
        row[4..8].copy_from_slice(&(q1 as i32).to_le_bytes());
        row[8..16].copy_from_slice(&r0.to_le_bytes());
        row[16..24].copy_from_slice(&r1.to_le_bytes());
        row[24..28].copy_from_slice(&(score as i32).to_le_bytes());
        row[32..40].copy_from_slice(&fraction.to_le_bytes());
        for (field, value) in [rid, true_score, bandwidth, seed_length, coverage, i64::from(components)]
            .into_iter().enumerate()
        {
            let begin = 44 + 4 * field;
            row[begin..begin + 4].copy_from_slice(&(value as i32).to_le_bytes());
        }
        row[68] = alternate[rid as usize];
    }
}

/// Reuse one native chain and extension workspace for all reads in a seed batch.
#[no_mangle]
pub unsafe extern "C" fn extend_region_batch(
    raw: *const Batch, queries: *const u8, query_bytes: usize, ends: *const usize, query_count: usize,
    pac: *const u8, pac_len: usize, reference_length: i64, offsets: *const i64,
    alternate: *const u8, contigs: usize, packed_output: bool,
) -> *mut Batch {
    if raw.is_null() || queries.is_null() || ends.is_null() || pac.is_null() || offsets.is_null()
        || alternate.is_null() || query_count == 0 || contigs == 0 {
        return std::ptr::null_mut();
    }
    let queries = slice::from_raw_parts(queries, query_bytes);
    let ends = slice::from_raw_parts(ends, query_count + 1);
    let pac = slice::from_raw_parts(pac, pac_len);
    let offsets = slice::from_raw_parts(offsets, contigs);
    let alternate = slice::from_raw_parts(alternate, contigs);
    std::panic::catch_unwind(|| WORKSPACE.with(|workspace| {
        let mut workspace = workspace.borrow_mut();
        let mut chains = Chains::default();
        let mut extended = Vec::new();
        let mut reduction = Reduction::default();
        let mut output = Vec::with_capacity(query_count * 24);
        let mut cursor = 0;
        for bounds in ends.windows(2) {
            let rows = &(*raw).0;
            let count = rows[cursor] as usize;
            let repeated = rows[cursor + 1];
            let block = &rows[cursor + 2..cursor + 2 + count * 4];
            let hits = slice::from_raw_parts(block.as_ptr().cast::<[u64; 4]>(), count);
            cursor += 2 + count * 4;
            if hits.is_empty() {
                output.extend_from_slice(&[0, repeated, 0]);
                if packed_output {
                    output.extend_from_slice(&summarize(&[]));
                }
                continue;
            }
            chains.assemble(hits, reference_length);
            extended.resize(chains.seeds.len(), [0; OUTPUT_FIELDS]);
            let query = &queries[bounds[0]..bounds[1]];
            let count = candidates(query, pac, reference_length, offsets, alternate,
                                   &chains.slots, &chains.seeds, &mut extended, &mut workspace);
            let original = &extended[..count];
            let (regions, state) = if count < 2 {
                (original, 0)
            } else if let Some(reduced) = reduction.reduce(original, Some(reference_length)) {
                (reduced, REDUCED)
            } else {
                (original, MERGE_SPLITS)
            };
            output.extend_from_slice(&[regions.len() as u64, repeated, state]);
            if packed_output && state != MERGE_SPLITS {
                output.extend_from_slice(&summarize(regions));
                pack_regions(&mut output, regions, repeated, query.len(), i32::from(state == REDUCED), alternate);
            } else {
                output.extend(regions.iter().flatten().map(|&value| value as u64));
            }
        }
        assert_eq!(cursor, (*raw).0.len());
        Box::into_raw(Box::new(Batch(output)))
    })).unwrap_or(std::ptr::null_mut())
}


/// The rescue stage removes overlaps without joining split alignments.
/// Carry the input index through the same two sorts, so Python can reuse
/// the original objects, including all fields not needed for filtering.
#[no_mangle]
pub unsafe extern "C" fn rescue_indices(
    data: *const u8, bytes: usize, output: *mut u32, capacity: usize,
) -> usize {
    const WIDTH: usize = 32;
    if data.is_null() || output.is_null() || bytes % WIDTH != 0 || bytes == 0
        || bytes / WIDTH > capacity || bytes / WIDTH > u32::MAX as usize {
        return 0;
    }
    let rows = slice::from_raw_parts(data, bytes);
    let result = slice::from_raw_parts_mut(output, bytes / WIDTH);
    let mut candidates = Vec::with_capacity(result.len());
    for (index, row) in rows.chunks_exact(WIDTH).enumerate() {
        let short = |at| i64::from(i32::from_le_bytes(row[at..at+4].try_into().unwrap()));
        let long = |at| i64::from_le_bytes(row[at..at+8].try_into().unwrap());
        candidates.push([short(0), short(4), long(8), long(16), short(24), short(28),
                         index as i64, 0, 0, 0]);
    }
    let mut reducer = Reduction::default();
    let Some(hits) = reducer.reduce(&candidates, None) else { return 0; };
    for (slot, hit) in result.iter_mut().zip(hits) {
        *slot = hit[6] as u32;
    }
    hits.len()
}
