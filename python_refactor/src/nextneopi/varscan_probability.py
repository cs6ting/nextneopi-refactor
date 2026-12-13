"""Render VarScan probabilities in the original scientific notation."""

from math import floor, frexp
from sys import float_info


_SUBNORMAL_UNITS = 1 << 1076


def _short_subnormal(value: float) -> str | None:
    # OpenJDK 17 starts its decimal conversion at this estimated exponent.
    # Using the exact floor of log10 would change the first digits at some
    # decimal boundaries, including the second positive binary64 value.
    fraction, binary_exponent = frexp(value)
    exponent = floor(
        (2 * fraction - 1.5) * 0.289529654 + 0.176091259
        + (binary_exponent - 1) * 0.301029995663981
    )
    scale = 10 ** -exponent
    numerator, denominator = value.as_integer_ratio()
    amount = numerator * (_SUBNORMAL_UNITS // denominator) * scale
    # One unit is a quarter of the subnormal spacing. Java uses the
    # narrower stopping interval when the significand is a power of two.
    margin = scale if numerator == 1 else 2 * scale
    coefficient = 0
    for offset in range(6):
        digit, remainder = divmod(amount, _SUBNORMAL_UNITS)
        coefficient = 10 * coefficient + digit
        lower = remainder < margin
        upper = remainder + margin >= _SUBNORMAL_UNITS
        if offset and (lower or upper):
            midpoint = 2 * remainder - _SUBNORMAL_UNITS
            if upper and (not lower or midpoint > 0 or (midpoint == 0 and coefficient % 2)):
                coefficient += 1
            digits = str(coefficient)
            exponent += len(digits) - offset - 1
            digits = digits.rstrip("0")
            mantissa = digits[0] + ("." + digits[1:] if len(digits) > 1 else "")
            return f"{mantissa}E{exponent}"
        if coefficient >= 10000:
            # DecimalFormat retains at most five significant digits.
            break
        amount = 10 * remainder
        margin *= 10
    return None


def format_probability(value: float) -> str:
    """Match VarScan's DecimalFormat("0.####E0") on nonnegative probabilities."""
    if 0.0 < value < float_info.min:
        short = _short_subnormal(value)
        if short is not None:
            return short
    mantissa, exponent = f"{value:.4E}".split("E")
    return f"{mantissa.rstrip('0').rstrip('.')}E{int(exponent)}"
