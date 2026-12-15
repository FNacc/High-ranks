"""Build the 2-neighbor fibration attached to one class of height 12."""

from dataclasses import dataclass
import json
from pathlib import Path

from sage.all import (EllipticCurve, PolynomialRing, QQ, ZZ, gcd, lcm, matrix, primes,
                      sage_eval, vector)

R = PolynomialRing(QQ, "t")
t = R.gen()
K = R.fraction_field()


@dataclass
class Source:
    """A rank 16 fibration read from FOLDER/source.json."""

    folder: Path
    data: dict
    A: object
    B: object
    curve: object
    sections: list
    gram: object


def load_source(path):
    path = Path(path)
    data = json.loads(path.read_text())
    A, B = (R(list(map(QQ, data[key]))) for key in ("A", "B"))
    curve = EllipticCurve(K, [A, B])
    sections = [curve(K(sage_eval(point["x"], locals={"t": t})),
                      K(sage_eval(point["y"], locals={"t": t})))
                for point in data["sections"]]
    gram = matrix(ZZ, data["height_pairing"])
    if len(sections) != 16 or gram.dimensions() != (16, 16) or not gram.is_positive_definite():
        raise ValueError("The input must give sixteen sections and their positive definite height pairing")
    return Source(path.parent, data, A, B, curve, sections, gram)


def section_sum(zero, sections, gram, coefficients):
    """Add the sections with the given coefficients, keeping the partial sums of small height."""
    terms = [(i, 1 if c > 0 else -1) for i, c in enumerate(coefficients) for _ in range(abs(c))]
    current = vector(ZZ, len(sections))
    total = zero
    while terms:
        i, sign = min(terms, key=lambda term: gram[term[0], term[0]] + 2*term[1]*(current*gram)[term[0]])
        terms.remove((i, sign))
        current[i] += sign
        total += sign * sections[i]
    return total


def gcd_basis(a, b):
    """Split |a| and |b| into coprime factors f, each with the exponents (i, j) of f in a and b."""
    factors = [factor for factor in [(abs(a), 1, 0), (abs(b), 0, 1)] if factor[0] > 1]
    while True:
        found = False
        for i in range(len(factors)):
            for j in range(i):
                g = gcd(factors[i][0], factors[j][0])
                if g == 1:
                    continue
                x, xa, xb = factors[i]
                y, ya, yb = factors[j]
                factors = [factor for k, factor in enumerate(factors) if k not in (i, j)]
                factors.extend(factor for factor in [(x // g, xa, xb), (y // g, ya, yb), (g, xa + ya, xb + yb)]
                               if factor[0] > 1)
                found = True
                break
            if found:
                break
        if not found:
            return factors


def normalize(A, B):
    """Scale to integral coefficients A/u^4, B/u^6 with u as large as possible; return them and u."""
    den = lcm([c.denominator() for c in A.list() + B.list()])
    AA = R(A * den**4)
    BB = R(B * den**6)
    scale = ZZ(1)
    for f, a, b in gcd_basis(gcd(AA.list()), gcd(BB.list())):
        for p in primes(1000):
            e = f.valuation(p)
            if e:
                f //= p**e
                scale *= p**min(a*e // 4, b*e // 6)
        if f == 1:
            continue
        for e in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]:
            while True:
                root, exact = ZZ(f).nth_root(e, truncate_mode=True)
                if not exact:
                    break
                f = root
                a *= e
                b *= e
        scale *= f**min(a // 4, b // 6)
    u = QQ(scale) / den
    AA = R(A / u**4)
    BB = R(B / u**6)
    if not all(c in ZZ for c in AA.list() + BB.list()):
        raise ArithmeticError("Normalization left nonintegral coefficients")
    return AA, BB, u


def build(source, row):
    """Write raw/<coset>.json for the neighbor of the class row['v'].

    Returns (coset, status) with status 'built', 'cached', 'parent' when the
    class gives back the old fibration, or 'reducible' when the new fibration
    has a reducible fibre.
    """
    key = row["coset"]
    path = source.folder / "raw" / f"{key}.json"
    if path.exists():
        return key, "cached"
    G = source.gram
    v = vector(ZZ, row["v"])
    if v * G * v != 12:
        raise ValueError(f"Class {key} does not have height 12")
    P = section_sum(source.curve(0), source.sections, G, v)
    px, py = P[0], P[1]
    A, B = source.A, source.B
    d = px.denominator().sqrt()
    at = None
    if d.degree() != 4:
        at = next((ZZ(c) for c in [0, 1, -1, 2, -2, 3] if px.denominator()(c) != 0), None)
        if at is None:
            raise ArithmeticError("No chart found for the section")
        old_t = at + 1/t
        px = t**4 * px(old_t)
        py = t**6 * py(old_t)
        A = R(t**8 * source.A(old_t))
        B = R(t**12 * source.B(old_t))
        d = px.denominator().sqrt()
    X = R(px * d**2)
    Y = R(py * d**3)
    if d.degree() != 4:
        raise ArithmeticError("Expected a section denominator of degree 4")
    b0 = (Y * X.inverse_mod(d**2)) % (d**2)
    b1 = (t * Y * X.inverse_mod(d**2)) % (d**2)
    c = (b1 - t*b0) // d**2
    if not c:
        mid, rem = (b0**2 - X).quo_rem(2 * d**2)
        if rem or mid.degree() > 4:
            raise ArithmeticError("Unexpected residual line sections")
        value, rem = (b0**4 - 6*X*b0**2 + 8*Y*b0 - 3*X**2 - 4*A*d**4).quo_rem(d**6)
        if rem or value.degree() != 0 or not value:
            raise ArithmeticError("Unexpected residual line discriminant")
        # The residual line sections have x = mid +/- d*sqrt(value)/2.
        # Their sum has degree two and subtracting them recovers the old fibre.
        out = dict(A=source.data["A"], B=source.data["B"], parent=source.folder.name, v=row["v"],
                   alias_of_parent=True, line_discriminant=str(value[0]))
        path.write_text(json.dumps(out))
        return key, "parent"
    if c.degree() != 0:
        raise ArithmeticError("Expected a constant slope correction")

    U = PolynomialRing(QQ, "z")
    z = U.gen()
    V = PolynomialRing(U, "T")
    T = V.gen()

    def lift(f):
        return V(f.list())

    dd, xx, yy, bb0, bb1 = map(lift, [d, X, Y, b0, b1])
    k = z - T
    n = bb1 - z*bb0
    f = n**4 - 6*xx*n**2*k**2 - 8*yy*n*k**3 - (3*xx**2 + 4*lift(A)*dd**4)*k**4
    q, rem = f.quo_rem(dd**6)
    if rem != 0 or q.degree() != 4:
        raise ArithmeticError("The quartic of the new fibre did not reduce")
    if q(z) != c[0]**4 * U(d.list())**2:
        raise ArithmeticError("The quartic of the new fibre has the wrong leading term")
    qa, qb, qc, qd, qe = [q[i] for i in [4, 3, 2, 1, 0]]
    I = 12*qa*qe - 3*qb*qd + qc**2
    J = 72*qa*qc*qe + 9*qb*qc*qd - 27*qa*qd**2 - 27*qb**2*qe - 2*qc**3
    aa, bb, scale = normalize(R((-27*I).list()), R((-27*J).list()))
    delta = 4*aa**3 + 27*bb**2
    bad = gcd(delta, delta.derivative())
    for factor, multiplicity in bad.factor():
        if (multiplicity != 1 or not factor.divides(aa) or not factor.divides(bb)
                or (factor**2).divides(bb)):
            return key, "reducible"
    infinity = 24 - delta.degree()
    if infinity >= 2 and not (infinity == 2 and aa.degree() < 8 and bb.degree() == 11):
        return key, "reducible"
    out = {
        "id": f"{source.folder.name}_{key}",
        "parent": source.folder.name,
        "chart_at": None if at is None else int(at),
        "v": row["v"],
        "A": [str(aa[i]) for i in range(9)],
        "B": [str(bb[i]) for i in range(13)],
        "scale": str(scale),
        "rank_lower_bound": 16,
        "discriminant_degree": int(delta.degree()),
        "discriminant_squarefree": bool(bad.degree() == 0 and infinity <= 1),
        "section_x_numerator": [str(x) for x in X],
        "section_y_numerator": [str(x) for x in Y],
        "section_denominator": [str(x) for x in d],
        "b0": [str(x) for x in b0],
        "b1": [str(x) for x in b1],
    }
    path.write_text(json.dumps(out))
    return key, "built"
