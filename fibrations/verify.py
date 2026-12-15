"""Check elliptic K3 fibrations y^2 = x^3 + A(t)x + B(t) given in JSON files.

For each file: every singular fibre is irreducible; the sections lie on the curve;
their height pairing is positive definite and equals `height_pairing` when given;
its determinant equals `Neron_Severi_determinant` when given; and point counts
modulo a prime bound the Mordell-Weil rank by the number of sections.
"""

import argparse
import json
import re
from pathlib import Path

from sage.all import EllipticCurve, GF, PolynomialRing, QQ, ZZ, matrix, prime_range, sage_eval

R = PolynomialRing(QQ, "t")
t = R.gen()
K = R.fraction_field()

WEIERSTRASS_EQUATION = "y^2 = x^3 + A(t)*x + B(t)"


def read_fibration(path):
    """Read JSON with optional full-line comments."""
    lines = Path(path).read_text().splitlines(keepends=True)
    return json.loads("".join(line for line in lines if not line.lstrip().startswith("//")))


def compact(text):
    """Put every JSON array of numbers or strings on one line."""
    def string_end(i):
        i += 1
        while text[i] != '"':
            i += 2 if text[i] == "\\" else 1
        return i + 1

    def flat_array_end(i):
        i += 1
        while text[i] != "]":
            if text[i] in "[{/":
                return None
            i = string_end(i) if text[i] == '"' else i + 1
        return i + 1

    out, i = [], 0
    while i < len(text):
        end = string_end(i) if text[i] == '"' else flat_array_end(i) if text[i] == "[" else None
        if end is None:
            out.append(text[i])
            i += 1
        else:
            piece = text[i:end]
            out.append(json.dumps(json.loads(piece), ensure_ascii=False) if piece[0] == "[" else piece)
            i = end
    return "".join(out)


def format_fibration(data):
    text = compact(json.dumps(data, indent=2, ensure_ascii=False))
    for key, note in (
        ("A", "Coefficients in ascending order of powers of t."),
        ("section_over_quadratic_field", "One more section, defined over Q(r)(t) with r = sqrt(radicand). Checked by shimura_check.py."),
    ):
        field = f'\n  "{key}":'
        text = text.replace(field, f"\n  // {note}" + field, 1)
    return text + "\n"


def section_coordinate(value):
    if isinstance(value, list):
        return K(R(list(map(QQ, value))))
    if not isinstance(value, str) or not re.fullmatch(r"[0-9t()+*/^ \t-]+", value):
        raise ValueError("Expected a rational section coordinate in t")
    return K(sage_eval(value, locals={"t": t}))



def section_coordinates(point):
    if isinstance(point, dict):
        return section_coordinate(point["x"]), section_coordinate(point["y"])
    vector = r"\[([^\[\]]*)\](?:\s*/\s*\[([^\[\]]*)\])?"
    match = re.fullmatch(rf"\(\s*{vector}\s*,\s*{vector}\s*\)", point)
    if match is None:
        raise ValueError("Expected a section as a parenthesized pair of coefficient vectors")

    def polynomial(coefficients):
        return R([QQ(c.strip()) for c in coefficients.split(",")] if coefficients.strip() else [])

    x, xden, y, yden = match.groups()
    return tuple(
        K(polynomial(num)) / (polynomial(den) if den is not None else 1)
        for num, den in ((x, xden), (y, yden))
    )


def format_section(point):
    def vector(polynomial):
        return "[" + ", ".join(map(str, polynomial.list())) + "]"

    def coordinate(value):
        result = vector(value.numerator())
        if value.denominator() != 1:
            result += " / " + vector(value.denominator())
        return result

    x, y = section_coordinates(point)
    return f"({coordinate(x)}, {coordinate(y)})"


def irreducible_fibres(A, B):
    discriminant = 4*A**3 + 27*B**2
    if not discriminant:
        raise ValueError("The generic Weierstrass equation is singular")
    at_infinity = 24 - discriminant.degree()
    if at_infinity > 1 and not (at_infinity == 2 and A.degree() < 8 and B.degree() == 11):
        raise ValueError("Expected an irreducible fibre at infinity")
    for factor, multiplicity in discriminant.gcd(discriminant.derivative()).factor():
        if multiplicity != 1 or not factor.divides(A) or (factor**2).divides(B):
            raise ValueError("Expected irreducible fibres")
    return discriminant


def section_height(point):
    if not point:
        return QQ.zero()
    x = point[0]
    poles = x.denominator().degree()
    return 4 + poles + max(0, x.numerator().degree() - poles - 4)


def rank_bound(A, B, prime):
    prime = ZZ(prime)
    if prime < 5 or not prime.is_prime():
        raise ValueError("Expected a prime at least 5 for the rank bound")
    field = GF(prime)
    ring = PolynomialRing(field, "t")
    A, B = map(ring, (A, B))
    discriminant = 4*A**3 + 27*B**2
    if discriminant.degree() != 24 or not discriminant.is_squarefree():
        raise ValueError(f"The reduction at {prime} lacks 24 simple singular fibres")
    squares = {int(x*x) for x in field}
    characters = [0] + [1 if x in squares else -1 for x in range(1, prime)]
    coefficients = [(int(A(u)), int(B(u))) for u in field]
    coefficients.append((int(A[8]), int(B[12])))
    trace = 2*prime + sum(
        characters[(x**3 + a*x + b) % prime]
        for a, b in coefficients for x in range(prime)
    )
    # With r rational sections there are at least r+2 rational divisor classes.
    upper_bound = (trace + 18*prime) // (2*prime)
    return {"prime": int(prime), "trace": int(trace), "upper_bound": int(upper_bound)}


def sharp_rank_bound(A, B, rank, limit=400):
    """The rank bound at the first prime below limit where it equals rank, else the smallest bound found."""
    best = None
    for prime in prime_range(5, limit):
        try:
            bound = rank_bound(A, B, prime)
        except ValueError:
            continue
        if best is None or bound["upper_bound"] < best["upper_bound"]:
            best = bound
        if bound["upper_bound"] <= rank:
            break
    return best


def height_pairing(sections):
    heights = [section_height(point) for point in sections]
    gram = matrix(QQ, len(sections))
    for i, point in enumerate(sections):
        gram[i, i] = heights[i]
        for j in range(i):
            gram[i, j] = gram[j, i] = (heights[i] + heights[j] - section_height(point - sections[j])) / 2
    return gram


def check(data, determinant_expected=None):
    A, B = (R(list(map(QQ, data[key]))) for key in ("A", "B"))
    if A.degree() > 8 or B.degree() > 12:
        raise ValueError("Expected deg A <= 8 and deg B <= 12")
    discriminant = irreducible_fibres(A, B)
    curve = EllipticCurve(K, [A, B])
    sections = [
        curve(*section_coordinates(point))
        for point in data["sections"]
    ]
    rank = len(sections)
    if not rank:
        raise ValueError("Expected at least one section")

    computed = height_pairing(sections)
    if "height_pairing" in data:
        gram = matrix(QQ, data["height_pairing"])
        if gram.dimensions() != (rank, rank) or not gram.is_symmetric():
            raise ValueError(f"Expected a symmetric height pairing for {rank} sections")
        for i in range(rank):
            if gram[i, i] != computed[i, i]:
                raise ValueError(f"Incorrect height for section {i + 1}")
            for j in range(i):
                if gram[i, j] != computed[i, j]:
                    raise ValueError(f"Incorrect height pairing for sections {i + 1} and {j + 1}")
    if not computed.is_positive_definite():
        raise ValueError("The sections are dependent: the height pairing is not positive definite")

    determinant = ZZ(computed.det())
    if determinant_expected is not None and determinant != determinant_expected:
        raise ValueError("The height determinant differs from the recorded determinant")
    result = {
        "sections": rank,
        "height_determinant": int(determinant),
        "discriminant_degree": int(discriminant.degree()),
        "discriminant_squarefree": bool(discriminant.is_squarefree()),
    }
    bound = sharp_rank_bound(A, B, rank)
    if bound is None:
        raise ValueError("No prime below 400 gives a rank bound")
    result["rank_bound"] = bound
    if bound["upper_bound"] < rank:
        raise ValueError("The rank bound contradicts the verified sections")
    if bound["upper_bound"] > rank:
        raise ValueError(f"The {rank} sections do not reach the rank bound {bound['upper_bound']}")
    return result


def verify(path):
    data = read_fibration(path)
    fibration = data
    if "A" not in data and isinstance(data.get("fibration"), dict):
        fibration = data["fibration"]
    result = check(fibration, data.get("Neron_Severi_determinant"))
    print(f"{path}: {json.dumps(result)}", flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fibrations", nargs="+", type=Path)
    for path in parser.parse_args().fibrations:
        verify(path)


if __name__ == "__main__":
    main()
