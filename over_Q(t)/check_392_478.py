"""Verify the two graphs on the second K3 fibration. Run with sage -python check_392_478.py."""

from pathlib import Path
from sage.all import QQ, ZZ, PolynomialRing, matrix, vector
from bisections import require, K, R, t, bisection, relation, residual, add
import json
import families

ROOT = Path(__file__).resolve().parent
data = json.loads((ROOT / "fibration_2.json").read_text())
gram = matrix(ZZ, data["gram"])


def poly(q):
    return R(list(map(QQ, q)))


def fibration():
    H = PolynomialRing(K, "z")
    L = H.fraction_field()
    fs = [H([poly(u)/poly(v) for u, v in f]) for f in data["model"]]
    A, B = fs[:2]
    P = [(L(x), L(y)) for x, y in zip(fs[2::2], fs[3::2])]
    require(all(y**2 == x**3+A*x+B for x, y in P))
    return A, B, P


def scale(degree):
    h = t**2-6*t+1
    if degree == 392:
        f = (t**2-QQ(1)/5)*(t**2+3)*(t**3-3*t**2+7*t+3)*(t**3+3*t**2+7*t-3)
        return 2025*f**2/(64*t*(t+1)*h**2)
    f = ((t-1)*(t**2+6*t+1)*(t**4+14*t**2+1) *
         (3*t**4-8*t**3-6*t**2-8*t+3)*(3*t**4-4*t**3+18*t**2-4*t+3))
    return 243*f**2/(64*t*(t+1)*h**2)


def verify(model, degree):
    ex = data["examples"][str(degree)]
    A, B, P = model
    u, v = map(poly, ex["graph"])
    z, h = K(u/v), K(scale(degree))
    a, b, raw = families.family(degree)
    require(A(z)*h**4 == R(a) and B(z)*h**6 == R(b))
    pts = [(R(X)/R(Z)**2/h**2, R(Y)/R(Z)**3/h**3) for X, Y, Z in raw]
    require([x(z) for x, y in P] == [x for x, y in pts[:15]])   # sections up to sign
    vs = [None] + [vector(ZZ, row) for row in ex["traces"]]
    forms = {}
    for i in range(1, len(vs)):
        f = forms[i] = bisection(model, i, vs, gram)
        U, T, X = residual(f, z)
        require(U[1]**2 == U[0]**3 + A(z)*U[0] + B(z))
        require(add(add(U, U, A(z)), T, A(z))[0] == X)
        if i in ex["chosen"]:
            V = pts[15+ex["chosen"].index(i)]
            require(any(W == U or add(U, W, A(z)) == (T[0], -T[1]) for W in (V, (V[0], -V[1]))))
    for triple in ex["triples"]:
        require(not relation(A, B, forms, triple)(z))
    print(f"Degree {degree} has {len(forms)} split bisections and {len(ex['triples'])} relations.", flush=True)
    families.certify(degree)


if __name__ == "__main__":
    model = fibration()
    for degree in (392, 478):
        verify(model, degree)
