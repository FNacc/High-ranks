"""Check the families of 19_over_Q_t.json.

Each section is given by (X, Z), with x = X/Z^2; X^3 + A X Z^4 + B Z^6 must be the
square of a polynomial Y, and y = Y/Z^3 up to sign. The sections are
independent if, at t = certificate["t"], the maps E(Q) -> E(F_p)/ell E(F_p) = Z/ell
for the primes p of the certificate give a matrix of full rank over F_ell, and
E(Q) has no ell-torsion (shown by reduction at certificate["torsion_prime"]).
"""

import argparse
import json
from math import isqrt
from pathlib import Path

DATA = Path(__file__).with_name("19_over_Q_t.json")


def read_families(path=DATA):
    return json.loads(Path(path).read_text())


def read_model(family):
    def polynomial(coefficients):
        return [int(str(c)) for c in coefficients]

    a, b = (polynomial(family[name]) for name in ("A", "B"))
    sections = []
    for index, (x, z) in enumerate(family["sections"], 1):
        x, z = polynomial(x), polynomial(z)
        z2 = product(z, z)
        z4 = product(z2, z2)
        terms = (product(product(x, x), x), product(product(a, x), z4), product(b, product(z4, z2)))
        square = [sum(term[j] for term in terms if j < len(term)) for j in range(max(map(len, terms)))]
        y = polynomial_sqrt(square)
        require(y is not None, f"Section {index}: X^3 + A X Z^4 + B Z^6 is not a square")
        sections.append((x, y, z))
    return a, b, sections


def polynomial_sqrt(f):
    """The polynomial g with positive leading coefficient and g^2 = f, or None."""
    f = list(f)
    while f and not f[-1]:
        f.pop()
    if not f or (len(f) - 1) % 2 or f[-1] <= 0 or isqrt(f[-1])**2 != f[-1]:
        return None
    d = (len(f) - 1) // 2
    g = [0] * (d + 1)
    g[d] = isqrt(f[-1])
    for k in range(d - 1, -1, -1):
        rest = f[d + k] - sum(g[i] * g[d + k - i] for i in range(k + 1, d))
        if rest % (2 * g[d]):
            return None
        g[k] = rest // (2 * g[d])
    return g if product(g, g) == f else None


def require(condition, message):
    if not condition:
        raise ValueError(message)


def product(f, g):
    out = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        if a:
            for j, b in enumerate(g):
                out[i + j] += a * b
    return out


def value(poly, t):
    out = 0
    for coefficient in reversed(poly):
        out = out * t + coefficient
    return out


def check_sections(a, b, sections):
    for index, (x, y, z) in enumerate(sections, 1):
        require(any(z), f"Section {index} has a zero denominator")
        z2 = product(z, z)
        z4 = product(z2, z2)
        terms = (product(product(x, x), x), product(product(a, x), z4),
                 product(b, product(z4, z2)), [-c for c in product(y, y)])
        residual = [0] * max(map(len, terms))
        for term in terms:
            for j, coefficient in enumerate(term):
                residual[j] += coefficient
        require(not any(residual), f"Section {index} fails its polynomial identity")


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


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


def verify(family):
    a, b, sections = read_model(family)
    require(len(sections) == 19, f"Expected 19 sections, found {len(sections)}")
    check_sections(a, b, sections)
    certificate = family["certificate"]
    t, ell = certificate["t"], certificate["ell"]
    require(prime(ell), "The matrix modulus must be prime")
    a, b = value(a, t), value(b, t)
    require(4 * a**3 + 27 * b**2, "Singular specialization")
    points = [tuple(value(poly, t) for poly in point) for point in sections]
    require(all(z for _, _, z in points), "A section has a pole at the test parameter")

    # This good reduction excludes rational torsion of order ell.
    torsion_prime = certificate["torsion_prime"]
    require(torsion_prime != ell and order(a % torsion_prime, b % torsion_prime, torsion_prime) % ell,
            "The torsion test failed")
    rows = [reduction_row(a, b, points, ell, p) for p in certificate["primes"]]
    rank = row_rank(rows, ell)
    # Full rank forces the coefficients of a relation to be divisible by ell.
    require(rank == len(sections), f"Reduction rank {rank} for {len(sections)} sections")
    return rank


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, nargs="?", default=DATA)
    args = parser.parse_args()
    families = read_families(args.file)
    require(families, "No families supplied")
    for family in families:
        rank = verify(family)
        print(f"Degree {family['j_degree']}: {rank} independent sections over Q(t)")


if __name__ == "__main__":
    main()
