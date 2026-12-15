"""Check that the K3 surface of each fibration has the transcendental lattice T of its quadratic-point file.

The zero section, a fibre and the 17 sections of the fibration file (16 over Q(t),
one over K(t) with K = Q(sqrt(radicand))) span a sublattice L of the Neron-Severi
lattice. All singular fibres are irreducible, so L = U + M(-1), where U is the
hyperbolic plane and M is the height pairing of the sections. The script checks
that M is even and positive definite with the discriminant form of T, that L is
primitive in H^2(X, Z), and that T is the only lattice in its genus. Then L is the
Neron-Severi lattice and its orthogonal complement is isometric to T
(Nikulin 1979, Proposition 1.6.1 and Corollary 1.9.4).
"""

import argparse
import json
import re
from pathlib import Path

from sage.all import (EllipticCurve, GF, Genus, IntegralLattice, PolynomialRing, QQ, QuadraticField, ZZ,
                      kronecker, matrix, prime_range, sage_eval, vector)

from .verify import irreducible_fibres, read_fibration, section_coordinates, section_height


def heights(sections):
    """Height pairing of the given sections, in order."""
    values = [section_height(point) for point in sections]
    gram = matrix(QQ, len(sections))
    for i, point in enumerate(sections):
        gram[i, i] = values[i]
        for j in range(i):
            gram[i, j] = gram[j, i] = (values[i] + values[j] - section_height(point - sections[j])) / 2
    return gram


def extra_section(curve, record, root, variable):
    """The section over K(t), with r = sqrt(radicand) in its coordinates."""
    coordinates = []
    for key in ("x", "y"):
        text = record[key]
        if not re.fullmatch(r"[0-9tr()+*/^ \t-]+", text):
            raise ValueError(f"Expected a coordinate in t and r, not {text[:40]}")
        coordinates.append(curve.base_ring()(sage_eval(text, locals={"t": variable, "r": root})))
    return curve(*coordinates)


def reduce_value(value, field, root):
    """Reduce an element of K to the prime field, with r sent to root."""
    a, b = (list(value) + [0, 0])[:2]
    return field(QQ(a)) + field(QQ(b)) * root


def specialize(point, field, root, t0):
    """The section at t = t0 modulo the chosen prime, or None if a coordinate has a pole there."""
    coordinates = []
    for value in point.xy():
        numerator, denominator = (sum(reduce_value(c, field, root) * t0**i for i, c in enumerate(poly.list()))
                                  for poly in (value.numerator(), value.denominator()))
        if denominator == 0:
            return None
        coordinates.append(numerator / denominator)
    return coordinates


def not_divisible(sections, combination, prime_l, radicand, A, B):
    """Find a prime p split in K and t0 with a smooth fibre where the combination is not divisible by l."""
    for p in prime_range(50, 5000):
        if kronecker(radicand, p) != 1:
            continue
        field = GF(p)
        try:
            a_coeffs = [field(QQ(c)) for c in A.change_ring(QQ).list()]
            b_coeffs = [field(QQ(c)) for c in B.change_ring(QQ).list()]
        except ZeroDivisionError:
            continue
        root = field(radicand).sqrt()
        for t0 in field:
            a = sum(c * t0**i for i, c in enumerate(a_coeffs))
            b = sum(c * t0**i for i, c in enumerate(b_coeffs))
            if 4*a**3 + 27*b**2 == 0:
                continue
            fibre = EllipticCurve(field, [a, b])
            points = []
            for point in sections:
                try:
                    xy = specialize(point, field, root, t0)
                except ZeroDivisionError:
                    xy = None
                if xy is None:
                    break
                points.append(fibre(xy))
            if len(points) < len(sections):
                continue
            value = sum((ZZ(c) * P for c, P in zip(combination, points)), fibre(0))
            if not value.division_points(prime_l):
                return int(p), int(t0)
    return None


def check(points_path):
    points_path = Path(points_path)
    claim = json.loads(points_path.read_text())
    T = matrix(ZZ, claim["Shimura_curve"]["transcendental_lattice"])
    fibration_path = (points_path.parent / claim["fibration"]).resolve()
    data = read_fibration(fibration_path)

    record = data["section_over_quadratic_field"]
    radicand = ZZ(record["radicand"])
    if radicand == 1 or not radicand.is_squarefree():
        raise ValueError("Expected a squarefree radicand other than 1")
    K = QuadraticField(radicand, "r")
    ring = PolynomialRing(K, "t")
    t = ring.gen()
    A, B = (ring(list(map(QQ, data[key]))) for key in ("A", "B"))
    irreducible_fibres(A.change_ring(QQ), B.change_ring(QQ))
    curve = EllipticCurve(ring.fraction_field(), [A, B])
    sections = [curve(*map(curve.base_ring(), section_coordinates(point))) for point in data["sections"]]
    sections.append(extra_section(curve, record, K.gen(), t))

    M = heights(sections)
    if M.denominator() != 1 or any(M[i, i] % 2 for i in range(M.nrows())):
        raise ValueError("The height pairing is not even and integral")
    if not M.is_positive_definite():
        raise ValueError("The sections are dependent")
    M = M.change_ring(ZZ)

    form = IntegralLattice(M).discriminant_group()
    if form.normal_form().gram_matrix_quadratic() != IntegralLattice(T).discriminant_group().normal_form().gram_matrix_quadratic():
        raise ValueError("The discriminant form differs from that of T")
    witnesses = []
    seen = set()
    for x in form:
        order = x.order()
        if not x or x.q() != 0 or not ZZ(order).is_prime():
            continue
        span = frozenset(tuple(k*x) for k in range(1, order))
        if span in seen:
            continue
        seen.add(span)
        combination = vector(QQ, x.lift()) * order
        if combination.denominator() != 1:
            raise ArithmeticError("Expected an integral combination of the sections")
        witness = not_divisible(sections, combination, order, radicand, A, B)
        if witness is None:
            raise ValueError(f"Could not show that a combination of the sections is not divisible by {order}")
        witnesses.append({"divisor": int(order), "prime": int(witness[0]), "t": int(witness[1])})
    if len(Genus(T).representatives()) != 1:
        raise ValueError("T is not the only lattice in its genus")

    result = {
        "fibration": str(fibration_path.relative_to(points_path.parent.parent.resolve())),
        "sections": M.nrows(),
        "extra_section_field": f"Q(sqrt({radicand}))",
        "height_determinant": int(M.det()),
        "isotropic_checks": witnesses,
    }
    print(f"{points_path}: {json.dumps(result)}", flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("files", nargs="+", type=Path, help="quadratic-point files")
    for path in parser.parse_args().files:
        check(path)


if __name__ == "__main__":
    main()
