"""Select parameter boxes using the conductor estimate and enumerate reduced fractions inside them."""

from functools import lru_cache
import math
import sys

import numpy as np
from sage.all import ComplexField


HEIGHT = (1 << 26) - 1
LOG_CAP = 415
MIN_BOX_SHARE = 0.001


def _blocks(first, last, step):
    if first <= last:
        for grid in range(first // step * step, last + 1, step):
            yield grid, range(max(first, grid), min(last + 1, grid + step))


def boxes(height, numerators, denominators):
    """Partition the requested rectangle by height shell and grid box."""
    a_first, a_last = numerators
    b_first, b_last = denominators
    for k in range(1, height.bit_length() + 1):
        low = 1 << (k - 1)
        high = min(height, (1 << k) - 1)
        step = 1 << max(0, k - 9)
        bands = (
            (-high, high, low, high),
            (-high, -low, 1, low - 1),
            (low, high, 1, low - 1),
        )
        for a0, a1, b0, b1 in bands:
            for y, bs in _blocks(max(b0, b_first), min(b1, b_last), step):
                for x, aa in _blocks(max(a0, a_first), min(a1, a_last), step):
                    yield x, y, step, aa, bs


class BoxAdmission:
    """Predict the share of a box below the target from the savings tables."""

    bins_per_unit = 32
    bins = 400 * bins_per_unit + 1
    fft_size = 1 << (2 * bins - 1).bit_length()

    def __init__(self, estimate, target, minimum_share):
        self.estimate = estimate
        self.target = target
        self.minimum_share = minimum_share
        self.tail = None

    def __call__(self, log_geometry):
        needed = log_geometry - self.target
        if not self.minimum_share or needed <= 0:
            return True
        if self.tail is None:
            total = np.zeros(self.bins)
            total[0] = 1
            for values, count in self.estimate.savings_distributions():
                indices = np.minimum(np.rint(np.asarray(values)*self.bins_per_unit).astype(int), self.bins-1)
                distribution = np.bincount(indices, minlength=self.bins).astype(float)
                distribution[0] += count - len(values)
                distribution /= count
                total = np.fft.irfft(np.fft.rfft(total, self.fft_size)
                                     * np.fft.rfft(distribution, self.fft_size), self.fft_size)[:self.bins]
                total[-1] += max(0.0, 1.0 - total.sum())
                total = np.maximum(total, 0.0)
            self.tail = np.cumsum(total[::-1])[::-1]
        index = min(self.bins - 1, math.ceil(needed * self.bins_per_unit))
        return self.tail[index] >= self.minimum_share


def parameters(height, numerators, denominators, geometry, admitted):
    for x, y, step, aa, bs in boxes(height, numerators, denominators):
        if admitted(geometry.box(x, y, step)):
            for b in bs:
                for a in aa:
                    if math.gcd(a, b) == 1:
                        yield a, b, None


class BoxGeometry:
    """Bound the homogeneous discriminant on a box of the 512 division grid."""

    def __init__(self, family):
        delta = -16 * (4 * family.A**3 + 27 * family.B**2)
        self.leading = math.log(abs(int(delta.leading_coefficient())))
        self.infinity_power = 24 - delta.degree()
        field = ComplexField(192)
        self.roots = [
            (float(root.real()), float(root.imag()), int(power * multiplicity))
            for factor, power in delta.factor()
            for root, multiplicity in factor.roots(field)
        ]
        self.box = lru_cache(maxsize=4096)(self._box)

    def __call__(self, a, b):
        step = 1 << max(0, max(abs(a), b).bit_length() - 9)
        return self.box(a // step * step, b // step * step, step)

    def _box(self, a, b, step):
        corners = [(x, y) for x in (a, a + step - 1)
                   for y in (max(1, b), b + step - 1)]
        return self.leading + self.infinity_power * math.log(b + step - 1) + sum(
            multiplicity * math.log(max(1e-300, *(math.hypot(x - real*y, imag*y)
                                                  for x, y in corners)))
            for real, imag, multiplicity in self.roots
        )


if __name__ == "__main__":
    from .__main__ import main

    main(["boxes", *sys.argv[1:]])
