"""Write interval_bins.npz, the partition of [2, 256 * 10^9] used by directed_weights.py.

Run with sage -python make_bins.py. Each bin [left, left + width) has
width 1 below 4096 and at most left/4096 above, so that log(p) can be
expanded around the left end of its bin.
"""

from pathlib import Path

import numpy as np

LIMIT = 256000000001

left = []
width = []
for k in range(1, LIMIT.bit_length()):
    h = max(1, 2**max(0, k - 12))
    for a in range(2**k, min(2**(k + 1), LIMIT), h):
        left.append(a)
        width.append(h)
assert left[-1] + width[-1] > LIMIT - 1
np.savez(Path(__file__).resolve().parent / "interval_bins.npz",
         left=np.array(left, np.int64), width=np.array(width, np.int64))
