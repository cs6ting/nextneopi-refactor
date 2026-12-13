"""Random-number stream used by the GATK algorithms ported from Java."""

from math import log, sqrt


DEFAULT_RANDOM_SEED = 47382911
_MASK = (1 << 48) - 1
_MULTIPLIER = 0x5DEECE66D


class JavaRandom:
    def __init__(self, seed: int = DEFAULT_RANDOM_SEED):
        self.state = (seed ^ _MULTIPLIER) & _MASK
        self._next_gaussian = None

    def _bits(self, size: int) -> int:
        self.state = (self.state * _MULTIPLIER + 11) & _MASK
        return self.state >> (48 - size)

    def integer(self, bound: int) -> int:
        if not 0 < bound < 1 << 31:
            raise ValueError("Java random bound must be in [1, 2^31)")
        if bound & (bound - 1) == 0:
            return (bound * self._bits(31)) >> 31
        while True:
            bits = self._bits(31)
            remainder = bits % bound
            if bits - remainder + bound - 1 < 1 << 31:
                return remainder

    def uniform(self) -> float:
        return ((self._bits(26) << 27) + self._bits(27)) / (1 << 53)

    def gaussian(self) -> float:
        value = self._next_gaussian
        if value is not None:
            self._next_gaussian = None
            return value
        while True:
            first, second = 2 * self.uniform() - 1, 2 * self.uniform() - 1
            radius = first * first + second * second
            if 0 < radius < 1:
                scale = sqrt(-2 * log(radius) / radius)
                self._next_gaussian = second * scale
                return first * scale
