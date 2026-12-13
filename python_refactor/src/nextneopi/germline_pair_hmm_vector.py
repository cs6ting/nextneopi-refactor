"""Compute independent PairHMM antidiagonal cells in SIMD-sized groups."""

import numpy as np
from llvmlite import binding, ir
from numba import njit
from numba.core import cgutils, types
from numba.extending import intrinsic

from .pair_hmm import germline_log10


_LANES = 16 if binding.get_host_cpu_features().get("avx512f", False) else 8
_MINIMUM_NORMAL = np.float32(np.finfo(np.float32).tiny)


def _fused(builder, left, right, addend):
    value_type = left.type
    suffix = f"v{value_type.count}f32" if isinstance(value_type, ir.VectorType) else "f32"
    signature = ir.FunctionType(value_type, (value_type,) * 3)
    operation = builder.module.declare_intrinsic(f"llvm.fma.{suffix}", (), signature)
    return builder.call(operation, (left, right, addend))


@intrinsic
def fused_multiply_add(typing_context, left, right, addend):
    signature = types.float32(left, right, addend)

    def generate(context, builder, signature, values):
        return _fused(builder, *values)

    return signature, generate


@njit(inline="always")
def add_product(left, right, total, fused):
    return fused_multiply_add(left, right, total) if fused else total + left * right


@intrinsic
def _update_cells(typing_context, transitions, states, haplotype, diagonal, current, previous, previous_two, cell,
                  fused_mode):
    signature = types.void(transitions, states, haplotype, diagonal, current, previous, previous_two, cell,
                           fused_mode)

    def generate(context, builder, signature, values):
        transitions, states, haplotype, diagonal, current, previous, previous_two, cell, fused_mode = values
        weights = cgutils.create_struct_proxy(signature.args[0])(context, builder, value=transitions)
        buffers = cgutils.create_struct_proxy(signature.args[1])(context, builder, value=states)
        bases = cgutils.create_struct_proxy(signature.args[2])(context, builder, value=haplotype)
        height = builder.extract_value(weights.shape, 1)
        stride = builder.extract_value(buffers.shape, 1)
        floats = ir.VectorType(ir.FloatType(), _LANES)
        bytes_ = ir.VectorType(ir.IntType(8), _LANES)

        def integer(value):
            return ir.Constant(cell.type, value)

        def lane_pointer(array, row, stride, column):
            index = builder.add(builder.mul(row, stride), column)
            return builder.bitcast(builder.gep(array.data, (index,)), floats.as_pointer())

        previous_cell = builder.sub(cell, integer(1))

        def transition(row):
            return builder.load(lane_pointer(weights, integer(row), height, previous_cell), align=4)

        def state(row, column):
            return builder.load(lane_pointer(buffers, row, stride, column), align=4)

        # Read positions increase along a diagonal while haplotype positions decrease.
        first_base = builder.sub(builder.sub(diagonal, cell), integer(_LANES))
        raw_bases = builder.load(builder.bitcast(builder.gep(bases.data, (first_base,)), bytes_.as_pointer()), align=1)
        reverse_lanes = ir.Constant(ir.VectorType(ir.IntType(32), _LANES), list(reversed(range(_LANES))))
        hap_bases = builder.uitofp(builder.shuffle_vector(raw_bases, raw_bases, reverse_lanes), floats)
        read_bases = transition(0)
        unknown = ir.Constant(floats, [78.0] * _LANES)
        same = builder.or_(builder.fcmp_ordered("==", read_bases, hap_bases),
                           builder.fcmp_ordered("==", read_bases, unknown))
        same = builder.or_(same, builder.fcmp_ordered("==", hap_bases, unknown))
        emission = builder.select(same, transition(1), transition(2))
        stay, ins, dele, extend, close = tuple(transition(row) for row in range(3, 8))

        def accumulate(left, right, total):
            separate = builder.fadd(total, builder.fmul(left, right))
            return builder.select(fused_mode, _fused(builder, left, right, total), separate)

        match = builder.fmul(state(previous_two, previous_cell), stay)
        match_or_insert = accumulate(state(builder.add(previous_two, integer(1)), previous_cell), close, match)
        matched = builder.fmul(
            accumulate(state(builder.add(previous_two, integer(2)), previous_cell), close, match_or_insert),
            emission,
        )
        inserted = accumulate(state(builder.add(previous, integer(1)), previous_cell), extend,
                              builder.fmul(state(previous, previous_cell), ins))
        deleted = accumulate(state(builder.add(previous, integer(2)), cell), extend,
                             builder.fmul(state(previous, cell), dele))
        minimum = ir.Constant(floats, [float(_MINIMUM_NORMAL)] * _LANES)
        zero = ir.Constant(floats, [0.] * _LANES)
        for offset, value in enumerate((matched, inserted, deleted)):
            value = builder.select(builder.fcmp_ordered(">=", value, minimum), value, zero)
            row = builder.add(current, integer(offset))
            builder.store(value, lane_pointer(buffers, row, stride, cell), align=4)
        return context.get_dummy_value()

    return signature, generate


@njit(inline="always")
def _advance_diagonal(transitions, states, haplotype, diagonal, current, previous, previous_two, first, stop,
                      fused):
    bases, correct, error, stay, ins, dele, extend, close = transitions
    m, x, d = states[current], states[current + 1], states[current + 2]
    pm, px, pd = states[previous], states[previous + 1], states[previous + 2]
    ppm, ppx, ppd = states[previous_two], states[previous_two + 1], states[previous_two + 2]
    full_lanes = stop - (stop - first) % _LANES
    for cell in range(first, full_lanes, _LANES):
        _update_cells(transitions, states, haplotype, diagonal, current, previous, previous_two, cell, fused)
    zero = np.float32(0)
    for cell in range(full_lanes, stop):
        index = cell - 1
        read_base, hap_base = bases[index], haplotype[diagonal - cell - 1]
        same = read_base == hap_base or read_base == 78 or hap_base == 78
        emission = correct[index] if same else error[index]
        match_or_insert = add_product(ppx[index], close[index], ppm[index] * stay[index], fused)
        matched = add_product(ppd[index], close[index], match_or_insert, fused) * emission
        inserted = add_product(px[index], extend[index], pm[index] * ins[index], fused)
        deleted = add_product(pd[cell], extend[index], pm[cell] * dele[index], fused)
        m[cell] = matched if matched >= _MINIMUM_NORMAL else zero
        x[cell] = inserted if inserted >= _MINIMUM_NORMAL else zero
        d[cell] = deleted if deleted >= _MINIMUM_NORMAL else zero


@njit(inline="always")
def _vector_likelihood(transitions, haplotype, scale, minimum_result, fused):
    """Forward likelihood for a single haplotype, keeping the last three diagonals."""
    width, height = len(haplotype), transitions.shape[1]
    states = np.zeros((9, height + 1), dtype=np.float32)
    zero = np.float32(0)
    states[2::3, 0] = scale / np.float32(width)
    sum_match = sum_insert = zero
    for diagonal in range(2, height + width + 1):
        current, previous, previous_two = diagonal % 3 * 3, (diagonal - 1) % 3 * 3, (diagonal - 2) % 3 * 3
        if diagonal <= height:
            states[current, diagonal] = states[current + 1, diagonal] = states[current + 2, diagonal] = zero
        first = max(1, diagonal - width)
        stop = min(height + 1, diagonal)
        _advance_diagonal(transitions, states, haplotype, diagonal, current, previous, previous_two, first, stop,
                          fused)
        if diagonal > height:
            sum_match += states[current, height]
            sum_insert += states[current + 1, height]
    probability = sum_match + sum_insert
    if probability < minimum_result:
        return np.nan
    if fused:
        return germline_log10(probability) - germline_log10(scale)
    return np.log10(probability) - np.log10(scale)


@njit(inline="always")
def _vector_prefix_likelihoods(transitions, haplotypes, prefixes, scale, minimum_result, fused):
    """Recompute only the suffix of each equal-length haplotype after its shared prefix."""
    height, width = transitions.shape[1], haplotypes.shape[1]
    states = np.zeros(((height + width + 1) * 3, height + 1), dtype=np.float32)
    states[2::3, 0] = scale / np.float32(width)
    match_sums = np.zeros(width + 1, dtype=np.float32)
    insert_sums = np.zeros(width + 1, dtype=np.float32)
    result = np.empty(len(haplotypes))
    log_prior = germline_log10(scale) if fused else np.log10(scale)
    for index in range(len(haplotypes)):
        haplotype = haplotypes[index]
        prefix = prefixes[index]
        sum_match, sum_insert = match_sums[prefix], insert_sums[prefix]
        for diagonal in range(prefix + 2, height + width + 1):
            current = diagonal * 3
            first = max(1, diagonal - width)
            stop = min(height + 1, diagonal - prefix)
            _advance_diagonal(transitions, states, haplotype, diagonal, current, current - 3, current - 6, first, stop,
                              fused)
            # Resume each terminal sum at the preceding haplotype's prefix, preserving addition order.
            if diagonal > height + prefix:
                sum_match += states[current, height]
                sum_insert += states[current + 1, height]
                match_sums[diagonal - height] = sum_match
                insert_sums[diagonal - height] = sum_insert
        probability = sum_match + sum_insert
        if probability >= minimum_result:
            result[index] = (germline_log10(probability) if fused else np.log10(probability)) - log_prior
        else:
            result[index] = np.nan
    return result


@njit(cache=True, nogil=True)
def vector_likelihood(transitions, haplotype, scale, minimum_result):
    return _vector_likelihood(transitions, haplotype, scale, minimum_result, False)


@njit(cache=True, nogil=True)
def fused_vector_likelihood(transitions, haplotype, scale, minimum_result):
    return _vector_likelihood(transitions, haplotype, scale, minimum_result, True)


@njit(cache=True, nogil=True)
def vector_prefix_likelihoods(transitions, haplotypes, prefixes, scale, minimum_result):
    return _vector_prefix_likelihoods(transitions, haplotypes, prefixes, scale, minimum_result, False)


@njit(cache=True, nogil=True)
def fused_vector_prefix_likelihoods(transitions, haplotypes, prefixes, scale, minimum_result):
    return _vector_prefix_likelihoods(transitions, haplotypes, prefixes, scale, minimum_result, True)
