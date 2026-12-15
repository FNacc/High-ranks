"""Upper bounds on the analytic rank of an elliptic curve over Q under GRH.

usage: sage -python grh_bound.py CURVE CUTOFF [CUTOFF ...] [--output FILE] [--workers N]

CURVE is a JSON file with the Weierstrass coefficients under
"Weierstrass_coefficients", such as ../unusual_traces/curve_1/curve.json.
Each CUTOFF is a prime bound B: the bound for B uses every prime below B.
See README.md for the method and for building the trace program.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import json
import math
import multiprocessing
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from sage.all import pari, prime_pi, prime_range

from directed_weights import Weights
from kernel import bound, cuts, sha256

HERE = Path(__file__).resolve().parent
TRACES = HERE / "traces"
BINS = HERE / "interval_bins.npz"
ANCHORS = HERE / "log_anchors.npz"
MAX_CUTOFF = 256000000000
BLOCK = 5000000
CHUNK = 262144
TRACE = np.dtype([("a", "<i4"), ("bad", "u1")])

# Set in main and inherited by the worker processes.
WEIGHTS = None
MODEL = None
SMALL_LIMIT = None


def minimal_model(coefficients):
    E = pari.ellinit([int(a) for a in coefficients]).ellminimalmodel()
    if E[0].type() == "t_VEC":
        E = E[0]
    return E


def conductor_cap(E):
    """A proved upper bound on the conductor of the minimal model E.

    The discriminant is factored by trial division to 20000. The exponent is
    exact at 2 and 3, 1 at multiplicative primes, 2 at other primes below
    4 * 10^8, and at most min(e, 2) for a remaining factor q^e, all of whose
    prime factors exceed 20000.
    """
    c4 = int(E[9])
    D = abs(int(E.disc()))
    factorization = pari.factor(D, 20000)
    cap = 1
    factors = []
    for j in range(factorization.nrows()):
        q, e = int(factorization[j, 0]), int(factorization[j, 1])
        if q <= 3:
            f = int(E.elllocalred(q)[0])
        elif q < 400000000:
            f = 1 if c4 % q else 2
        else:
            f = 1 if math.gcd(q, c4) == 1 else min(e, 2)
        if not 0 < f <= e:
            raise ArithmeticError(f"Unexpected conductor exponent at {q}")
        cap *= q**f
        factors.append([str(q), e, f])
    rest = D
    while rest > 1:
        common = math.gcd(rest, cap)
        if common == 1:
            raise ArithmeticError("The conductor cap misses a prime of bad reduction")
        rest //= common
    return cap, factors


def block(task):
    """Return the sums over the primes in [lo, hi) between consecutive points, and the data the kernel needs."""
    lo, hi, points = task
    if lo == 2:
        p = np.array([2, 3], np.int64)
        D = int(MODEL.disc())
        a = np.array([int(MODEL.ellap(q)) for q in (2, 3)], np.int32)
        bad = np.array([D % q == 0 for q in (2, 3)])
    else:
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "traces.bin"
            model = "[" + ",".join(str(int(MODEL[i])) for i in range(5)) + "]"
            subprocess.run([str(TRACES), str(lo), str(hi), model, str(path)], check=True)
            values = np.fromfile(path, dtype=TRACE)
        p = np.array(prime_range(lo, hi), dtype=np.int64)
        if len(values) != len(p):
            raise ValueError(f"Expected {len(p)} traces in [{lo}, {hi}), found {len(values)}")
        a = values["a"]
        bad = values["bad"].astype(bool)
    if not (np.all(a.astype(np.int64)**2 <= 4*p) and np.all(np.abs(a[bad]) <= 1)):
        raise ValueError(f"Impossible traces in [{lo}, {hi})")
    segments = []
    pos = 0
    for point in points:
        stop = int(np.searchsorted(p, point, side="right"))
        total = [0]*4
        for begin in range(pos, stop, CHUNK):
            end = min(begin + CHUNK, stop)
            total = [x + y for x, y in zip(total, WEIGHTS.sums(p[begin:end], a[begin:end]))]
        segments.append((point, stop - pos, total))
        pos = stop
    if pos != len(p):
        raise ValueError("A block did not end at its last point")
    keep = p <= SMALL_LIMIT
    small = [(int(q), int(x)) for q, x in zip(p[keep], a[keep])]
    return segments, list(map(int, p[bad])), small


def decimal_upper(value):
    """The rational value rounded up to nine decimals, as a string."""
    q = Fraction(value)
    k = -(-(q.numerator * 10**9) // q.denominator)
    return f"{k // 10**9}.{k % 10**9:09d}"


def main():
    global WEIGHTS, MODEL, SMALL_LIMIT
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("curve", type=Path)
    parser.add_argument("cutoffs", type=int, nargs="+")
    parser.add_argument("--output", type=Path, help="write the certificates to this JSON file")
    parser.add_argument("--workers", type=int, default=1, help="processes computing traces")
    args = parser.parse_args()
    cutoffs = sorted(set(args.cutoffs))
    if cutoffs[0] < 1000 or cutoffs[-1] > MAX_CUTOFF:
        parser.error(f"cutoffs must lie between 1000 and {MAX_CUTOFF}")
    if not TRACES.exists():
        parser.error(f"build the trace program {TRACES} first (see README.md)")
    if not BINS.exists():
        parser.error(f"run sage -python {HERE / 'make_bins.py'} first")

    curve = json.loads(args.curve.read_text())
    MODEL = minimal_model(curve["Weierstrass_coefficients"])
    cap, factors = conductor_cap(MODEL)
    log_cap = math.log(cap)
    if "log_conductor_cap" in curve and abs(log_cap - curve["log_conductor_cap"]) > 1e-9:
        raise SystemExit(f"The conductor cap {log_cap} differs from the recorded {curve['log_conductor_cap']}")
    print("log conductor cap", log_cap, flush=True)

    WEIGHTS = Weights(BINS, ANCHORS)
    WEIGHTS.validate()
    SMALL_LIMIT = math.isqrt(cutoffs[-1])
    plans = {B: cuts(B) for B in cutoffs}
    points = sorted({c for plan in plans.values() for c in plan.values()} | {B - 1 for B in cutoffs})
    last = points[-1]
    edges = [2, 5] + list(range(5 + BLOCK, last + 1, BLOCK)) + [last + 1]
    edges = sorted(set(edges))
    tasks = []
    for lo, hi in zip(edges, edges[1:]):
        inside = [c for c in points if lo <= c < hi]
        tasks.append((lo, hi, sorted(set(inside) | {hi - 1})))

    snapshots = {c: (0, [0]*4) for c in points if c < 2}
    totals = [0]*4
    count = 0
    bad_primes = []
    small = []
    if args.workers > 1:
        pool = ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("fork"))
        results = pool.map(block, tasks)
    else:
        pool = None
        results = map(block, tasks)
    for segments, bad, block_small in results:
        bad_primes.extend(bad)
        small.extend(block_small)
        for point, n, values in segments:
            totals = [x + y for x, y in zip(totals, values)]
            count += n
            snapshots[point] = (count, totals.copy())
    if pool is not None:
        pool.shutdown()

    certificates = []
    for B in cutoffs:
        if snapshots[B - 1][0] != int(prime_pi(B - 1)):
            raise ArithmeticError(f"Missing primes below {B}")
        sums = {r: snapshots[c][1] for r, c in plans[B].items()}
        result = bound(B, sums, [x for x in small if x[0]**2 < B], bad_primes, cap)
        result["grh_upper_bound"] = decimal_upper(result["zero_sum_upper_exact"])
        result["prime_count"] = snapshots[B - 1][0]
        certificates.append(result)
        print("cutoff", B, "GRH upper bound", result["grh_upper_bound"],
              "analytic rank at most", result["analytic_rank_upper_under_GRH"], flush=True)
    if args.output:
        args.output.write_text(json.dumps({
            "minimal_model": [str(int(MODEL[i])) for i in range(5)],
            "conductor_cap": str(cap),
            "log_conductor_cap": log_cap,
            "conductor_cap_factors": factors,
            "anchors_sha256": sha256(ANCHORS),
            "certificates": certificates,
        }, indent=2) + "\n")


if __name__ == "__main__":
    main()
