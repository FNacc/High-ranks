"""Recover the family from a varying K3 fibration. Run with sage -python construct_288.py."""

import json
from pathlib import Path
from sage.all import QQ, ZZ, PolynomialRing, gcd, matrix, vector
from bisections import require, R, t, K, add, combination, bisection, relation, residual


ROOT = Path(__file__).resolve().parent
data = json.loads((ROOT / "fibration_1.json").read_text())
rel = json.loads((ROOT / "relations_288.json").read_text())
G = matrix(ZZ, data["gram"])
traces = [None] + [vector(ZZ, v) for v in rel["traces"]]


def fibration(at=None):
    H = PolynomialRing(K if at is None else QQ, "z")
    L = H.fraction_field()

    def coefficient(p):
        return K(R(p)) if at is None else R(p)(at)

    def read(f):
        return H([coefficient(p) for p in f])

    A, B = read(data["A"]), read(data["B"])
    P = []
    for X, Y, Z in data["points"]:
        d = coefficient(Z)
        x, y = L(read(X)) / d**2, L(read(Y)) / d**3
        require(y**2 == x**3 + A*x + B)
        P.append((x, y))
    return A, B, P


def find_graph():
    """At each sampled value of t, two relations have a single common root z. Interpolating
    these roots gives z = f(t), of degree at most 12.
    """
    pair = [[6, 8, 16], [6, 10, 12]]
    ids = sorted(set(sum(pair, [])))
    values = []
    for u in [2] + list(range(4, 16)):
        model = fibration(ZZ(u))
        A, B, _ = model
        forms = {i: bisection(model, i, traces, G) for i in ids}
        g = gcd([relation(A, B, forms, v) for v in pair])
        require(g.degree() == 1)
        values.append((ZZ(u), -g[0]/g[1]))
    return R.lagrange_polynomial(values)


def construct():
    graph = find_graph()
    print("Recovered z =", graph, flush=True)
    z = K(graph)
    model = fibration()
    A, B, P = model
    a, b = R(A(z)), R(B(z))
    core = [(x(z), y(z)) for x, y in P]
    points, forms, centers = {}, {}, {}
    for i in range(1, len(traces)):
        forms[i] = bisection(model, i, traces, G)
        U, T, X = residual(forms[i], z)
        x, y = U
        require(y**2 == x**3+a*x+b)
        points[i] = U
        D = add(add(U, U, a), T, a)
        require(D is not None and D[0] == X)
        centers[i] = D
    print("All 16 bisections split over Q(t).", flush=True)
    M = []
    for i, j, k in rel["triples"]:
        require((traces[i]+traces[j]+traces[k]) % 2 == vector(ZZ, 15))
        require(not relation(A, B, forms, [i, j, k])(z))
        x, y = centers[j]
        for sign in [1, -1]:
            Q = add(centers[i], (x, sign*y), a)
            if Q is not None and Q[0] == centers[k][0]:
                row = vector(ZZ, 16)
                row[i-1], row[j-1] = 1, sign
                row[k-1] = -1 if Q[1] == centers[k][1] else 1
                M.append(row)
                break
        else:
            raise ValueError("missing relation")
    print("Rank of the 20 signed relations:", matrix(ZZ, M).rank(), flush=True)
    # One more combination is already a section of the fibration.
    v = vector(ZZ, [1,-1,-2,2,-1,-1,3,-1,-3,-1,2,1,1,0,0])
    x, y = combination(A, P, v, G)
    C = x(z), y(z)
    for i in [-1, 1]:
        for j in [-1, 1]:
            X, Y = centers[2]
            U, V = centers[4]
            if add((X, i*Y), (U, j*V), a) == C:
                row = vector(ZZ, 16)
                row[1], row[3] = i, j
                M.append(row)
    require(matrix(ZZ, M).rank() == 12)
    print("After including the old section the 16 differences give at most four new directions.")
    return a, b, core + [points[i] for i in rel["chosen"]], forms, z


if __name__ == "__main__":
    a, b, P, forms, z = construct()
    import families
    A, B, raw = families.family(288)
    require((a, b) == (R(A), R(B)))
    require(len(raw) == 19)
    for i, (X, Y, Z) in enumerate(raw):
        Q = (R(X)/R(Z)**2, R(Y)/R(Z)**3)
        # The file gives each section up to sign.
        if Q[0] == P[i][0]:
            continue
        require(i >= 15)
        # The other choice of square root exchanges the two residual points.
        _, T, _ = residual(forms[rel["chosen"][i-15]], z)
        require(any(add(W, P[i], a) == (T[0], -T[1]) for W in (Q, (Q[0], -Q[1]))))
    print("The equation and sections match the independent certificate.")
    families.certify(288)
