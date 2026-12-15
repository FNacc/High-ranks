from pathlib import Path
import json
import numpy as np
from sage.all import RealBallField


def require(condition):
    """A check of the certificate; unlike assert, it also runs under python -O."""
    if not condition:
        raise ArithmeticError("Certificate check failed")


R = RealBallField(160)
SCALE = 2**56
LOG_SCALE = 2**48
DOWN, UP = -np.inf, np.inf

def down(x):
    return np.nextafter(x, DOWN)

def up(x):
    return np.nextafter(x, UP)

class Weights:
    def __init__(self, source_bins, output):
        with np.load(source_bins) as z:
            self.left = z['left'].copy()
            self.width = z['width'].copy()
        lows, highs = [], []
        for anchor in self.left:
            x = R(int(anchor)).log() * LOG_SCALE
            lo, hi = int(x.lower().floor()), int(x.upper().ceil())
            require(0 <= lo <= hi < 2**53)
            lows.append(lo)
            highs.append(hi)
        self.loglo = np.array(lows, np.float64) / LOG_SCALE
        self.loghi = np.array(highs, np.float64) / LOG_SCALE
        np.savez(output, left=self.left, width=self.width,
                 log_lower_numerator=np.array(lows, np.int64),
                 log_upper_numerator=np.array(highs, np.int64))

    def intervals(self, primes):
        p = np.asarray(primes, dtype=np.int64)
        require(len(p) and np.all((p >= 2) & (p <= 256000000000)))
        i = np.searchsorted(self.left, p, side='right') - 1
        anchor = self.left[i]
        delta = p - anchor
        require(np.all((delta >= 0) & (delta < self.width[i])))
        require(np.all(delta * 4096 <= anchor))
        # Integer operands are below 2**53, so these conversions are exact.
        x = delta.astype(np.float64) / anchor.astype(np.float64)
        xl, xh = np.maximum(0., down(x)), up(x)
        l2, h2 = np.maximum(0., down(xl*xl)), up(xh*xh)
        l3, h3 = np.maximum(0., down(l2*xl)), up(h2*xh)
        l4, h4 = np.maximum(0., down(l3*xl)), up(h3*xh)
        h5 = up(h4*xh)
        # Alternating series: S4(x) <= log(1+x) <= S5(x), 0 <= x <= 1/4096.
        low = down(down(down(xl-up(h2/2.)) + down(l3/3.)) - up(h4/4.))
        high = up(up(up(up(xh-down(l2/2.)) + up(h3/3.)) - down(l4/4.)) + up(h5/5.))
        ll, lh = down(self.loglo[i]+low), up(self.loghi[i]+high)
        require(np.all((ll > 0) & (lh >= ll)))
        pf = p.astype(np.float64)
        return (down(ll/pf), up(lh/pf), down(down(ll*ll)/pf), up(up(lh*lh)/pf))

    def sums(self, p, ap):
        weights = self.intervals(p)
        a = np.asarray(ap, dtype=np.float64)
        result = []
        for j in range(4):
            w = np.where(a >= 0, weights[j], weights[j ^ 1])
            prod = up(a*w) if j % 2 else down(a*w)
            prod = np.where(a == 0, 0., prod)
            scaled = prod * SCALE  # Exact power-of-two scaling.
            require(np.all(np.isfinite(scaled)) and np.max(np.abs(scaled)) < 2**62)
            v = (np.ceil(scaled) if j % 2 else np.floor(scaled)).astype(np.int64)
            maximum = max(abs(int(v.min())), abs(int(v.max())), 1)
            safe = (2**63-1)//maximum
            block = min(2048, 1 << (safe.bit_length()-1))
            require(block*maximum < 2**63)
            n = len(v)//block*block
            parts = v[:n].reshape(-1, block).sum(axis=1, dtype=np.int64)
            total = sum(map(int, parts)) + int(v[n:].sum(dtype=np.int64))
            result.append(total)
        require(result[0] <= result[1] and result[2] <= result[3])
        return result

    def validate(self):
        rng = np.random.default_rng(580125)
        ids = np.unique(np.r_[np.arange(min(4096, len(self.left))),
                                 rng.integers(0, len(self.left), 1200),
                                 np.arange(len(self.left)-64, len(self.left))])
        p = np.unique(np.concatenate([self.left[ids],
                                     self.left[ids]+self.width[ids]//2,
                                     self.left[ids]+self.width[ids]-1,
                                     np.array([2, 3, 2**32-1, 2**32, 2**32+1,
                                               16000000000, 32000000000, 64000000000, 2**36-1, 2**36, 2**36+1, 128000000000, 2**37-1, 2**37, 2**37+1, 255999999989])]))
        p = p[(p >= 2) & (p <= 256000000000)]
        w = self.intervals(p)
        for k, q in enumerate(p):
            lp = R(int(q)).log()
            for j in range(2):
                true = lp**(j+1)/int(q)
                require(R(float(w[2*j][k])).upper() <= true.lower())
                require(R(float(w[2*j+1][k])).lower() >= true.upper())
        # Check product signs, conversion to fixed point and accumulation against Arb.
        p = p[::max(1, len(p)//900)]
        a = np.array([int(rng.integers(-int(np.sqrt(4*q)), int(np.sqrt(4*q))+1))
                      for q in p], dtype=np.int32)
        got = self.sums(p, a)
        for j in range(2):
            true = sum(R(int(v))*R(int(q)).log()**(j+1)/int(q) for q, v in zip(p, a))
            require((R(got[2*j])/SCALE).upper() <= true.lower())
            require((R(got[2*j+1])/SCALE).lower() >= true.upper())
        return dict(passed=True, weight_checks=2*len(w[0]),
                    signed_sum_terms=len(p), arb_precision=160,
                    integer_scale=SCALE, log_anchor_scale=LOG_SCALE)
