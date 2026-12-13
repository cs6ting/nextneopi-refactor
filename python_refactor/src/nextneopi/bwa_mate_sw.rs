//! Striped local affine-gap alignment for short mate-rescue reads.
use std::arch::x86_64::*;
use std::slice;

const LANES: usize = 16;
const STEPS: usize = 16;
const MAX_QUERY: usize = 249;

#[inline]
fn base_index(base: u8) -> usize {
    match base {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

#[inline]
unsafe fn horizontal_max(mut value: __m128i) -> u8 {
    value = _mm_max_epu8(value, _mm_srli_si128::<8>(value));
    value = _mm_max_epu8(value, _mm_srli_si128::<4>(value));
    value = _mm_max_epu8(value, _mm_srli_si128::<2>(value));
    value = _mm_max_epu8(value, _mm_srli_si128::<1>(value));
    _mm_cvtsi128_si32(value) as u8
}

#[derive(Default)]
struct End {
    score: u8,
    query: usize,
    target: usize,
}

unsafe fn scan(
    query: &[u8],
    target: impl Iterator<Item = u8>,
    cutoff: u8,
    threshold: u8,
    peaks: &mut Vec<(usize, u8)>,
) -> End {
    let steps = query.len().div_ceil(LANES);
    let zero = _mm_setzero_si128();
    let one = _mm_set1_epi8(1);
    let gap = _mm_set1_epi8(7);
    let bias = _mm_set1_epi8(4);
    // Adding the bias lets unsigned saturating lanes represent negative deltas.
    // The query length also bounds the maximum score below saturation.
    let mut profiles = [[bias; STEPS]; 5];
    let mut query_codes = [4u8; MAX_QUERY];
    for (code, &base) in query_codes.iter_mut().zip(query) {
        *code = base_index(base) as u8;
    }
    for (base, profile) in profiles.iter_mut().enumerate() {
        for (step, vector) in profile[..steps].iter_mut().enumerate() {
            let mut columns = [4u8; LANES];
            for (lane, value) in columns.iter_mut().enumerate() {
                let column = lane * steps + step;
                if column < query.len() {
                    let code = query_codes[column] as usize;
                    *value = if code == 4 || base == 4 { 3 } else if code == base { 5 } else { 0 };
                }
            }
            *vector = _mm_loadu_si128(columns.as_ptr().cast());
        }
    }
    let mut previous = [zero; STEPS];
    let mut current = [zero; STEPS];
    let mut deletions = [zero; STEPS];
    let mut best = End::default();
    for (offset, base) in target.enumerate() {
        let row = offset + 1;
        let profile = &profiles[base_index(base)];
        let mut diagonal = _mm_slli_si128::<1>(previous[steps - 1]);
        let mut insertion = zero;
        let mut maxima = zero;
        for step in 0..steps {
            let substitution = _mm_subs_epu8(_mm_adds_epu8(diagonal, profile[step]), bias);
            let deletion = deletions[step];
            let score = _mm_max_epu8(substitution, _mm_max_epu8(deletion, insertion));
            current[step] = score;
            maxima = _mm_max_epu8(maxima, score);
            let opening = _mm_subs_epu8(score, gap);
            deletions[step] = _mm_max_epu8(_mm_subs_epu8(deletion, one), opening);
            insertion = _mm_max_epu8(_mm_subs_epu8(insertion, one), opening);
            diagonal = previous[step];
        }
        let row_score = horizontal_max(maxima);
        // The deferred insertions update the row without reopening deletions.
        // The row maximum above must be measured before this propagation.
        for _ in 0..LANES {
            insertion = _mm_slli_si128::<1>(insertion);
            let mut active = false;
            for score in &mut current[..steps] {
                *score = _mm_max_epu8(*score, insertion);
                insertion = _mm_subs_epu8(insertion, one);
                let excess = _mm_subs_epu8(insertion, _mm_subs_epu8(*score, gap));
                active = _mm_movemask_epi8(_mm_cmpeq_epi8(excess, zero)) != 0xffff;
                if !active {
                    break;
                }
            }
            if !active {
                break;
            }
        }
        if row_score >= threshold {
            match peaks.last_mut() {
                Some(last) if last.0 == offset => {
                    if row_score > last.1 {
                        *last = (row, row_score);
                    }
                }
                _ => peaks.push((row, row_score)),
            }
        }
        if row_score > best.score {
            let wanted = _mm_set1_epi8(row_score as i8);
            let mut best_column = usize::MAX;
            for (step, &scores) in current[..steps].iter().enumerate() {
                let matches = _mm_movemask_epi8(_mm_cmpeq_epi8(scores, wanted)) as u32;
                if matches != 0 {
                    best_column = best_column.min(matches.trailing_zeros() as usize * steps + step);
                }
            }
            best = End { score: row_score, query: best_column + 1, target: row };
            if row_score >= cutoff {
                break;
            }
        }
        std::mem::swap(&mut previous, &mut current);
    }
    best
}

/// Write the score, query bounds, target bounds and separated peak in that order.
/// Return one on success, zero for no hit and minus one for unsupported inputs.
#[no_mangle]
pub unsafe extern "C" fn mate_local_match(
    query: *const u8,
    query_len: usize,
    target: *const u8,
    target_len: usize,
    minimum: i32,
    result: *mut i32,
) -> i32 {
    if query_len == 0 || query_len > MAX_QUERY || !(1..=MAX_QUERY as i32).contains(&minimum)
        || target_len > i32::MAX as usize || query.is_null() || target.is_null() || result.is_null()
    {
        return -1;
    }
    let query = slice::from_raw_parts(query, query_len);
    let target = slice::from_raw_parts(target, target_len);
    let mut peaks = Vec::new();
    let best = scan(query, target.iter().copied(), u8::MAX, minimum as u8, &mut peaks);
    if i32::from(best.score) < minimum {
        return 0;
    }
    // Padded lanes can participate in the tie-break. Python slicing caps the
    // reversed query prefix at the real read length while preserving its end.
    let mut reverse = [0u8; MAX_QUERY];
    let prefix = &query[..best.query.min(query.len())];
    for (base, &letter) in reverse.iter_mut().zip(prefix.iter().rev()) {
        *base = letter;
    }
    let reverse_end = scan(
        &reverse[..prefix.len()],
        target[..best.target].iter().rev().chain(&target[best.target..]).copied(),
        best.score, u8::MAX, &mut peaks,
    );
    if reverse_end.score != best.score {
        return 0;
    }
    let second = peaks.iter()
        .filter(|(row, _)| row.abs_diff(best.target) > usize::from(best.score))
        .map(|&(_, score)| i32::from(score))
        .max()
        .unwrap_or(-1);
    let output = [
        i32::from(best.score), best.query as i32 - reverse_end.query as i32, best.query as i32,
        best.target as i32 - reverse_end.target as i32, best.target as i32, second,
    ];
    result.copy_from_nonoverlapping(output.as_ptr(), output.len());
    1
}
