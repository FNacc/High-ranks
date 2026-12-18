"""Verify rational points and their independence on each curve.

Run python3 -m extra.check_points from the repository root, optionally
followed by paths to JSON files containing one curve or a list of curves.

For good primes p where ell divides #E(F_p) exactly once, multiplication
by #E(F_p)/ell gives a map to a cyclic group of order ell. Each such map
gives a row of constraints on any integral relation among the points.
Full column rank modulo ell forces every coefficient to be divisible by
ell. A good prime p distinct from ell with group order coprime to ell
excludes rational torsion of order ell. We can therefore divide the
relation by ell repeatedly, so all its coefficients vanish.
"""

import json
import sys
from fractions import Fraction
from math import isqrt, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


PRIMES = tuple(p for p in range(5, 5000) if prime(p))


def order(a, b, p):
    require(p > 3 and prime(p), f"Invalid reduction prime {p}")
    require((4 * a**3 + 27 * b**2) % p, f"Bad reduction at {p}")
    squares = {y * y % p for y in range(1, p)}
    values = [(x**3 + a * x + b) % p for x in range(p)]
    return 1 + values.count(0) + 2 * sum(v in squares for v in values)


def add(point, other, a, p):
    if point is None:
        return other
    if other is None:
        return point
    x, y = point
    u, v = other
    if x == u:
        if (y + v) % p == 0:
            return None
        m = (3 * x * x + a) * pow(2 * y, -1, p) % p
    else:
        m = (v - y) * pow(u - x, -1, p) % p
    r = (m * m - x - u) % p
    return r, (m * (x - r) - y) % p


def multiple(n, point, a, p):
    total = None
    while n:
        if n % 2:
            total = add(total, point, a, p)
        point = add(point, point, a, p)
        n //= 2
    return total


def reduction_row(a, b, sections, ell, p):
    a, b = a % p, b % p
    n = order(a, b, p)
    require(n % ell == 0 and n % (ell * ell), f"Unexpected group order at {p}")
    images = []
    for x, y, z in sections:
        inv = pow(z, -1, p)
        point = x * inv**2 % p, y * inv**3 % p
        require((point[1]**2 - point[0]**3 - a * point[0] - b) % p == 0,
                f"Invalid point at {p}")
        images.append(multiple(n // ell, point, a, p))
    generator = next((point for point in images if point is not None), None)
    if generator is None:
        return [0] * len(sections)
    logs = {multiple(i, generator, a, p): i for i in range(ell)}
    require(len(logs) == ell and multiple(ell, generator, a, p) is None,
            f"Invalid subgroup generator at {p}")
    return [logs[point] for point in images]


def row_rank(rows, ell):
    pivots = {}
    for row in rows:
        for j in range(len(row)):
            coefficient = row[j]
            if not coefficient:
                continue
            if j not in pivots:
                inverse = pow(coefficient, -1, ell)
                pivots[j] = [x * inverse % ell for x in row]
                break
            row = [(x - coefficient * y) % ell for x, y in zip(row, pivots[j])]
    return len(pivots)


def short_model(record):
    """Change to y^2 = x^3 + a*x + b and write each point as (X/Z^2, Y/Z^3)."""
    a1, a2, a3, a4, a6 = (int(str(c)) for c in record["Weierstrass_coefficients"])
    b2 = a1*a1 + 4*a2
    b4 = a1*a3 + 2*a4
    b6 = a3*a3 + 4*a6
    a = -27*(b2*b2 - 24*b4)
    b = -54*(-b2**3 + 36*b2*b4 - 216*b6)
    if 4*a**3 + 27*b**2 == 0:
        raise ValueError("Singular curve")

    points = []
    for i, pair in enumerate(record["points"], 1):
        x, y = map(Fraction, pair)
        u = 36*x + 3*b2
        v = 108*(2*y + a1*x + a3)
        if v*v != u**3 + a*u + b:
            raise ValueError(f"Point {i} is not on the curve")
        z = isqrt(u.denominator)
        if u.denominator != z**2 or v.denominator != z**3:
            raise ValueError(f"Unexpected denominators at point {i}")
        points.append((u.numerator, v.numerator, z))
    return a, b, points


def verify(record, expected=None):
    """Return the number of points once their independence is proved."""
    a, b, points = short_model(record)
    count = len(points)
    if not count:
        raise ValueError("Empty point list")
    for required in (expected, record.get("independent_points")):
        if required is not None and count != required:
            raise ValueError(f"Expected {required} points, found {count}")

    # Use only smooth reductions with all points in the affine chart.
    excluded = (4*a**3 + 27*b**2) * prod(z for x, y, z in points)
    for ell in (3, 5, 7, 2):
        rows = []
        torsion_excluded = False
        full_rank = False
        for p in PRIMES:
            if p == ell or excluded % p == 0:
                continue
            n = order(a % p, b % p, p)
            if n % ell:
                torsion_excluded = True
            elif n % (ell*ell) and not full_rank:
                rows.append(reduction_row(a, b, points, ell, p))
                if len(rows) >= count:
                    full_rank = row_rank(rows, ell) == count
                # Independent points can still satisfy a relation modulo this ell.
                if not full_rank and len(rows) >= count + 10:
                    break
            if torsion_excluded and full_rank:
                return count
    raise ValueError("The reductions tried did not establish independence")


def check_file(path):
    data = json.loads(path.read_text())
    records = data if isinstance(data, list) else [data]
    if not records:
        raise ValueError(f"{path}: empty curve list")

    expected = {"rank31": 31, "rank32": 32}.get(path.stem.split("_")[0])
    if path.name == "curve.json" and path.parent.parent.name == "unusual_traces":
        expected = 30
    total = 0
    for i, record in enumerate(records, 1):
        try:
            total += verify(record, expected)
        except (KeyError, TypeError, ValueError, ZeroDivisionError) as error:
            raise ValueError(f"{path}, curve {i}: {error}") from error
    return len(records), total


def collection():
    for pattern in ("statistics/rank31_*.json", "statistics/rank32_*.json",
                    "extra/unusual_traces/curve_*/curve.json"):
        paths = sorted(ROOT.glob(pattern))
        if not paths:
            raise ValueError(f"No files matching {pattern}")
        yield from paths


def main(paths):
    curves = points = 0
    for path in paths or collection():
        n, m = check_file(path)
        curves += n
        points += m
    if curves == 1:
        print(f"Verified {points} independent rational points on one curve.")
    else:
        print(f"Verified {points} rational points on {curves} curves and independence on each curve.")


if __name__ == "__main__":
    try:
        main([Path(arg) for arg in sys.argv[1:]])
    except (OSError, ValueError) as error:
        sys.exit(str(error))
