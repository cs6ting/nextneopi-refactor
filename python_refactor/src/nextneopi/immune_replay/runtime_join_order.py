"""Traverse the partial-assembly seed table in its native bucket order.

Slots use double hashing with an odd prime capacity and a half-full growth
threshold. A resize reinserts occupied slots from high to low. Empty *lists*
still occupy a slot because the seed key itself is never deleted.
"""

from math import isqrt

code = {"A": 0, "C": 2, "G": 1, "T": 3}


def _capacity(current):
    size = 2 * current + 1
    while any(size % p == 0 for p in range(3, isqrt(size) + 1, 2)):
        size += 2
    return size


def _insert(slots, key):
    size = len(slots)
    hashed = (key ^ (key >> 32)) & 0x7FFF_FFFF
    slot = hashed % size
    if slots[slot] is not None:
        stride = 1 + hashed % (size - 2)
        while slots[slot] is not None:
            slot = (slot - stride) % size
    slots[slot] = key


def order(keys):
    """Yield unique encoded seeds, including zero, in descending slot order."""
    slots = [None] * 23
    for count, key in enumerate(keys, start=1):
        _insert(slots, key)
        if count > len(slots) // 2:
            previous = slots
            slots = [None] * _capacity(len(previous))
            for item in reversed(previous):
                if item is not None:
                    _insert(slots, item)
    return (key for key in reversed(slots) if key is not None)
