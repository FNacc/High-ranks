"""Explicit formula upper bound on the analytic rank of an elliptic curve under GRH.

bound() takes the prime moments computed by directed_weights.Weights, the traces
of the small primes and a proved conductor cap, and returns the certified upper
bound on the sum over zeros. README.md describes the method.
"""

from fractions import Fraction
import hashlib
from pathlib import Path

import numpy as np
from sage.all import RealBallField, ZZ

from directed_weights import SCALE

R = RealBallField(128)
BASIS = tuple(Fraction(i, 20) for i in range(2, 21))
RATIOS = sorted(({(a + b)/2 for a in BASIS for b in BASIS}
                 | {abs(a - b)/2 for a in BASIS for b in BASIS}) - {Fraction(0)})


def ball_fraction(q):
    return R(q.numerator) / q.denominator


def cuts(cutoff):
    """For each ratio r, the largest integer below cutoff^r, computed exactly."""
    out = {}
    for r in RATIOS:
        root, exact = ZZ(cutoff**r.numerator).nth_root(r.denominator, truncate_mode=True)
        out[r] = int(root) - int(exact)
    return out


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1048576), b""):
            digest.update(chunk)
    return digest.hexdigest()


def bound(cutoff, sums, small, bad_primes, conductor_cap):
    """Certify an upper bound on the analytic rank under GRH.

    sums[r] holds the integer endpoints [lower, upper] of SCALE times the sums of
    a_p log(p)/p and of a_p log(p)^2/p over the primes p <= cuts(cutoff)[r], in
    the order lower 1, upper 1, lower 2, upper 2. small lists (p, a_p) for every
    prime with p^2 < cutoff, and bad_primes contains every bad prime among them.
    """
    bad = set(bad_primes)
    limits = cuts(cutoff)
    L = R(cutoff).log()
    H = {Fraction(0): R(0)}
    log_cap = R(ZZ(conductor_cap)).log()
    for ratio in RATIOS:
        cut = limits[ratio]
        l1, h1, l2, h2 = sums[ratio]
        m1 = (R(int(l1))/SCALE).union(R(int(h1))/SCALE)
        m2 = (R(int(l2))/SCALE).union(R(int(h2))/SCALE)
        # Prime powers p^k <= cut for k >= 2.
        for p, a in small:
            if p*p > cut:
                break
            lp = R(p).log()
            pk, previous, current, k = p, 2, a, 1
            while pk <= cut//p:
                pk *= p
                k += 1
                previous, current = current, current*a if p in bad else a*current - p*previous
                v = lp*current/pk
                m1 += v
                m2 += v*lp*k
        t = ball_fraction(ratio)*L
        H[ratio] = (t*(log_cap - 2*R.euler_constant() - 2*(2*R.pi()).log())
                    + R.pi()**2/3 - 2*(-t).exp().polylog(2) - 2*t*m1 + 2*m2)
    standard = H[Fraction(1)]/(L*L)

    # Optimize the coefficients of the test function, then evaluate rigorously.
    Q = np.array([[float((H[(a + b)/2] - H[abs(a - b)/2]).mid()) for b in BASIS] for a in BASIS])
    f = np.array(list(map(float, BASIS)))
    coefficients = [Fraction(0)]*(len(BASIS) - 1) + [Fraction(1)]
    if np.linalg.eigvalsh(Q)[0] > 0 and np.linalg.cond(Q) < 1e12:
        cf = np.linalg.solve(Q, f)
        cf /= cf @ f
        rounded = [Fraction(round(float(x)*10**7), 10**7) for x in cf]
        norm = sum(x*y for x, y in zip(rounded, BASIS))
        if norm:
            coefficients = [x/norm for x in rounded]
    if sum(x*y for x, y in zip(coefficients, BASIS)) != 1:
        raise ArithmeticError("The test function is not normalized")
    weights = {q: Fraction(0) for q in H}
    for i, a in enumerate(BASIS):
        for j, b in enumerate(BASIS):
            v = coefficients[i]*coefficients[j]
            weights[(a + b)/2] += v
            weights[abs(a - b)/2] -= v
    Z = sum(ball_fraction(w)*H[q] for q, w in weights.items())/(L*L)
    if Z.upper() > standard.upper():
        Z = standard
        coefficients = [Fraction(0)]*(len(BASIS) - 1) + [Fraction(1)]
    return dict(
        cutoff=cutoff,
        analytic_rank_upper_under_GRH=int(Z.upper().floor()),
        zero_sum_lower_exact=str(Z.lower().exact_rational()),
        zero_sum_upper_exact=str(Z.upper().exact_rational()),
        zero_sum_upper=float(Z.upper()),
        standard_upper=float(standard.upper()),
        conductor_cap=str(conductor_cap),
        basis=list(map(str, BASIS)),
        rational_coefficients=list(map(str, coefficients)),
        assumptions="GRH for the L-function of the curve; a bound on the algebraic rank also uses the rank part of BSD.",
    )
