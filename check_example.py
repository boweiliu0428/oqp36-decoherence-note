"""Check the two-binary-experiment example with exact integer arithmetic."""

from fractions import Fraction
from itertools import product
from typing import NamedTuple


class Gaussian(NamedTuple):
    real: int
    imag: int = 0

    def times(self, other):
        return Gaussian(self.real * other.real - self.imag * other.imag,
                        self.real * other.imag + self.imag * other.real)


# Entries of 4D. Histories 00, 01, 10, 11 are indexed by 0, 1, 2, 3.
one, zero, pos, neg = Gaussian(1), Gaussian(0), Gaussian(0, 2), Gaussian(0, -2)
matrix = ((one, pos, zero, zero), (neg, one, zero, zero),
          (zero, zero, one, neg), (zero, zero, pos, one))
histories = range(4)


def tensor_entry(s, t):
    """Entry of (4D)^{tensor k} between two words of length k."""
    value = one
    for i, j in zip(s, t, strict=True):
        value = value.times(matrix[i][j])
    return value


def event_weight(words):
    entries = [tensor_entry(s, t) for s in words for t in words]
    assert sum(z.imag for z in entries) == 0
    return Fraction(sum(z.real for z in entries), 4 ** len(words[0]))


def check_one_copy():
    for i, j in product(histories, repeat=2):
        z, w = matrix[i][j], matrix[j][i]
        assert (z.real, z.imag) == (w.real, -w.imag)
    for mask in range(1, 16):
        event = [(i,) for i in histories if mask & (1 << i)]
        assert event_weight(event) == Fraction(len(event), 4)
    for bit in (0, 1):
        e0 = [i for i in histories if (i >> bit) & 1 == 0]
        e1 = [i for i in histories if (i >> bit) & 1 == 1]
        cross = [matrix[i][j] for i in e0 for j in e1]
        assert sum(z.real for z in cross) == sum(z.imag for z in cross) == 0
        assert event_weight([(i,) for i in e0]) == Fraction(1, 2)


def check_two_copies():
    words = list(product(histories, repeat=2))
    real = [[tensor_entry(s, t).real for t in words] for s in words]
    weights = [0] * (1 << len(words))
    for mask in range(1, len(weights)):
        previous = mask & (mask - 1)
        i = (mask ^ previous).bit_length() - 1
        # Adding i contributes its diagonal and both ordered cross terms.
        cross = sum(real[i][j] for j in range(len(words)) if previous & (1 << j))
        weights[mask] = weights[previous] + real[i][i] + 2 * cross
    minimum = Fraction(min(weights), 16)
    witness = [(x, y) for x, y in words if (x.bit_count() + y.bit_count()) % 2 == 0]
    assert len(witness) == 8
    assert minimum == event_weight(witness) == Fraction(-3, 2)
    return minimum


if __name__ == "__main__":
    check_one_copy()
    minimum = check_two_copies()
    four = event_weight([(0, 0, 0, 1), (1, 1, 1, 0)])
    assert four == Fraction(-15, 128)
    print("One copy: normalized, weakly positive, both outcome partitions decohere.")
    print(f"Two copies: minimum {minimum} over all 65,536 events.")
    print(f"Four copies: constructive witness {four}.")
