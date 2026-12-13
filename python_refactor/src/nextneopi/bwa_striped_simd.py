"""Vector operations for the striped local affine-gap alignment."""

from llvmlite import ir
from numba import types
from numba.extending import intrinsic


def _stripe_primitives(lanes):
    lane_type = ir.IntType(32)
    vector_type = ir.VectorType(lane_type, lanes)
    zeros = ir.Constant(vector_type, [0] * lanes)
    ones = ir.Constant(vector_type, [1] * lanes)
    gaps = ir.Constant(vector_type, [7] * lanes)
    shift = ir.Constant(ir.VectorType(lane_type, lanes), [lanes, *range(lanes - 1)])

    def pointer(context, builder, kind, value):
        return context.make_array(kind)(context, builder, value).data

    def at(builder, pointer, index):
        if index is not None:
            pointer = builder.gep(pointer, [index])
        return builder.bitcast(pointer, vector_type.as_pointer())

    def maximum(builder, left, right):
        return builder.select(builder.icmp_signed('>', left, right), left, right)

    @intrinsic
    def update_stripe(typing_context, previous, current, deletions, insertions, substitutions, row_max, start, size):
        signature = types.void(previous, current, deletions, insertions, substitutions, row_max, start, size)

        def codegen(context, builder, sig, args):
            prev, curr, delete, insert, substitute, maxima = [pointer(context, builder, argtype, value)
                for argtype, value in zip(sig.args[:-2], args[:-2])]
            begin, extent = args[-2:]
            width = ir.Constant(begin.type, lanes)
            first = builder.icmp_signed('==', begin, ir.Constant(begin.type, 0))
            with builder.if_else(first) as (early, later):
                with early:
                    last = builder.load(at(builder, prev, builder.sub(extent, width)), align=4)
                    head = builder.shuffle_vector(last, zeros, shift)
                    early_block = builder.block
                with later:
                    tail = builder.load(at(builder, prev, builder.sub(begin, width)), align=4)
                    later_block = builder.block
            diag = builder.phi(vector_type)
            diag.add_incoming(head, early_block)
            diag.add_incoming(tail, later_block)
            delete_at = at(builder, delete, begin)
            insert_at = at(builder, insert, None)
            d = builder.load(delete_at, align=4)
            i = builder.load(insert_at, align=4)
            subst = builder.load(at(builder, substitute, begin), align=4)
            score = maximum(builder, maximum(builder, builder.add(diag, subst), d), maximum(builder, i, zeros))
            builder.store(score, at(builder, curr, begin), align=4)
            gap = maximum(builder, builder.sub(score, gaps), zeros)
            builder.store(maximum(builder, builder.sub(d, ones), gap), delete_at, align=4)
            builder.store(maximum(builder, builder.sub(i, ones), gap), insert_at, align=4)
            max_at = at(builder, maxima, None)
            builder.store(maximum(builder, builder.load(max_at, align=4), score), max_at, align=4)
            return context.get_dummy_value()

        return signature, codegen

    @intrinsic
    def propagate_stripe(typing_context, current, insertions, start):
        signature = types.boolean(current, insertions, start)

        def codegen(context, builder, sig, args):
            curr, insert = [pointer(context, builder, argtype, value)
                            for argtype, value in zip(sig.args[:-1], args[:-1])]
            curr_at = at(builder, curr, args[-1])
            insert_at = at(builder, insert, None)
            gap = builder.load(insert_at, align=4)
            scores = maximum(builder, builder.load(curr_at, align=4), gap)
            builder.store(scores, curr_at, align=4)
            remaining = maximum(builder, builder.sub(gap, ones), zeros)
            builder.store(remaining, insert_at, align=4)
            active = builder.icmp_signed('>', remaining, maximum(builder, builder.sub(scores, gaps), zeros))
            bits = builder.bitcast(active, ir.IntType(lanes))
            return builder.icmp_unsigned('!=', bits, ir.Constant(bits.type, 0))

        return signature, codegen

    return update_stripe, propagate_stripe


update_16, propagate_16 = _stripe_primitives(16)
update_8, propagate_8 = _stripe_primitives(8)
