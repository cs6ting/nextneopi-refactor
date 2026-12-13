from numba import cuda, int64, uint32

MAX_QUERY = 160
MAX_INTERVALS = 48


@cuda.jit(device=True, inline=True)
def word_count(word, base, start, width):
    delta = uint32(word ^ (uint32(base) * uint32(0x55555555)))
    matches = ~(delta | (delta >> 1)) & uint32(0x55555555)
    mask = uint32(0xffffffff) >> (32 - 2 * width)
    return cuda.popc(uint32((matches >> (32 - 2 * (start + width))) & mask))


@cuda.jit(device=True, inline=True)
def rank(words, size, primary, totals, prefix, base):
    physical = prefix - (prefix > primary)
    if physical >= size:
        return totals[base]
    block = physical >> 7
    width = physical & 127
    offset = block << 4
    result = int64(words[offset + 2 * base]) | (int64(words[offset + 2 * base + 1]) << 32)
    for step in range(0, width, 16):
        result += word_count(words[offset + 8 + (step >> 4)], base, 0, (16 if step + 16 <= width else width - step))
    return result


@cuda.jit(device=True, inline=True)
def extend(words, size, primary, totals, first, low, high, base):
    base_offset = 1 + first[base]
    if low == 0 and high == size + 1:
        return base_offset, base_offset + totals[base]
    left = base_offset + rank(words, size, primary, totals, low, base)
    physical = low - (low > primary)
    width = high - (high > primary) - physical
    if width == 0:
        return left, left
    offset = physical & 127
    if offset + width <= 128:
        word = ((physical >> 7) << 4) + 8 + (offset >> 4)
        within = offset & 15
        count = word_count(words[word], base, within, (16 - within if 16 - within <= width else width))
        for step in range(16 - within, width, 16):
            word += 1
            count += word_count(words[word], base, 0, (16 if step + 16 <= width else width - step))
        return left, left + count
    return left, base_offset + rank(words, size, primary, totals, high, base)


@cuda.jit(device=True, inline=True)
def suffix_position(words, samples, size, primary, first, stride, row):
    walked = 0
    while row & (stride - 1):
        if row == primary:
            row = 0
        else:
            physical = row - (row > primary)
            within = physical & 127
            offset, word_index = (physical >> 7) << 4, within >> 4
            word = words[offset + 8 + word_index]
            base = (word >> (30 - 2 * (within & 15))) & 3
            checkpoint = int64(words[offset + 2 * base]) | (int64(words[offset + 2 * base + 1]) << 32)
            for prior in range(word_index):
                checkpoint += word_count(words[offset + 8 + prior], base, 0, 16)
            row = first[base] + checkpoint + word_count(word, base, 0, (within & 15) + 1)
        walked += 1
    if row == 0:
        return walked - 1 if walked else size
    return walked + int64(samples[row // stride])


@cuda.jit(device=True)
def anchor_smems(words, size, primary, totals, first, query, length, anchor, width,
                 active, output, output_count, minimum):
    code = query[anchor]
    fwd_low, _ = extend(words, size, primary, totals, first, 0, size + 1, code)
    rev_low, rev_high = extend(words, size, primary, totals, first, 0, size + 1, 3 - code)
    previous_count = rev_high - rev_low
    count = 0
    end = anchor + 1
    while end < length and query[end] < 4:
        code = 3 - query[end]
        low, high = extend(words, size, primary, totals, first, rev_low, rev_high, code)
        hits = high - low
        if hits != previous_count:
            active[count, 0], active[count, 1] = anchor, end
            active[count, 2], active[count, 3] = fwd_low, fwd_low + previous_count
            count += 1
            if hits < width:
                break
            sentinel = 1 if rev_low <= primary < rev_high else 0
            fwd_low += sentinel
            siblings = 0
            for larger in range(code + 1, 4):
                larger_lo, larger_hi = extend(words, size, primary, totals, first, rev_low, rev_high, larger)
                siblings += larger_hi - larger_lo
            fwd_low += siblings
        previous_count, rev_low, rev_high = hits, low, high
        end += 1
    if count == 0 or active[count - 1, 1] != end:
        active[count, 0], active[count, 1] = anchor, end
        active[count, 2], active[count, 3] = fwd_low, fwd_low + previous_count
        count += 1
    for i in range(count // 2):
        for j in range(4):
            active[i, j], active[count - i - 1, j] = active[count - i - 1, j], active[i, j]
    first_output, previous_start = output_count, length + 1
    for left in range(anchor - 1, -2, -1):
        base = query[left] if left >= 0 else 4
        retained = 0
        for slot in range(count):
            start, stop = active[slot, 0], active[slot, 1]
            low, high = active[slot, 2], active[slot, 3]
            low2, high2 = extend(words, size, primary, totals, first, low, high, base) if base < 4 else (0, 0)
            hits = high2 - low2
            if hits < width:
                if retained == 0 and start < previous_start:
                    previous_start = start
                    if stop - start >= minimum:
                        if output_count >= output.shape[0]:
                            return end, -1
                        output[output_count, 0], output[output_count, 1] = start, stop
                        output[output_count, 2], output[output_count, 3] = low, high
                        output_count += 1
            elif retained == 0 or active[retained - 1, 3] - active[retained - 1, 2] != hits:
                active[retained, 0], active[retained, 1] = left, stop
                active[retained, 2], active[retained, 3] = low2, high2
                retained += 1
        if retained == 0:
            break
        count = retained
    for i in range((output_count - first_output) // 2):
        for j in range(4):
            a, b = first_output + i, output_count - i - 1
            output[a, j], output[b, j] = output[b, j], output[a, j]
    return end, output_count


@cuda.jit
def seeds(words, size, primary, totals, first, queries, lengths, intervals, counts):
    read = cuda.grid(1)
    if read >= counts.shape[0]:
        return
    query, length, output = queries[read], lengths[read], intervals[read]
    active = cuda.local.array((MAX_QUERY, 4), dtype=int64)
    count = cursor = 0
    minimum = 19
    while cursor < length:
        if query[cursor] >= 4:
            cursor += 1
            continue
        cursor, count = anchor_smems(words, size, primary, totals, first, query, length, cursor, 1,
                                     active, output, count, minimum)
        if count < 0:
            counts[read] = -1
            return
    main_count = count
    for i in range(main_count):
        start, stop, low, high = output[i, 0], output[i, 1], output[i, 2], output[i, 3]
        if stop - start >= 28 and high - low <= 10:
            _, count = anchor_smems(words, size, primary, totals, first, query, length, (start + stop) // 2,
                                    high - low + 1, active, output, count, minimum)
            if count < 0:
                counts[read] = -1
                return
    cursor = 0
    while cursor < length:
        start = cursor
        cursor += 1
        if query[start] >= 4:
            continue
        low, high = extend(words, size, primary, totals, first, 0, size + 1, 3 - query[start])
        while cursor < length:
            base = query[cursor]
            cursor += 1
            if base >= 4:
                break
            low, high = extend(words, size, primary, totals, first, low, high, 3 - base)
            hits = high - low
            if cursor - start > minimum and hits < 20:
                if hits:
                    if count >= output.shape[0]:
                        counts[read] = -1
                        return
                    lo, hi = 0, size + 1
                    for j in range(cursor - 1, start - 1, -1):
                        lo, hi = extend(words, size, primary, totals, first, lo, hi, query[j])
                    output[count, 0], output[count, 1] = start, cursor
                    output[count, 2], output[count, 3] = lo, hi
                    count += 1
                break
    counts[read] = count


@cuda.jit
def positions(words, samples, size, primary, first, stride, rows, output):
    i = cuda.grid(1)
    if i < rows.shape[0]:
        output[i] = suffix_position(words, samples, size, primary, first, stride, rows[i])
