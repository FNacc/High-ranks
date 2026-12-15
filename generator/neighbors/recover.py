"""Recover the sections and saturated height pairing of a 2-neighbor fibration.

Run as python -m generator.neighbors.recover RAW NAME OUTPUT from the root of the
repository. RAW is a file raw/<class>.json written by build_neighbors.build, in a
folder whose source.json holds the old fibration. Writes
OUTPUT/models/NAME/source.json with the new model, its sections and their height
pairing.

Old sections and bisections give 16 independent sections of the new fibration;
halving then saturates the lattice they span.
"""

import json
from pathlib import Path
import sys
import time
from types import SimpleNamespace

from sage.all import (EllipticCurve, GF, PolynomialRing, QQ, ZZ, block_diagonal_matrix,
                      identity_matrix, matrix, pari, vector)

from .build_neighbors import K, R, load_source, normalize, section_sum, t
from .halving import halve
from .reduce_chart import best_chart


def progress(*items):
    print(*items, file=sys.stderr, flush=True)


def candidate_classes(G, v, short):
    """Old sections and bisections that are sections of the new fibration, their images
    in the new Mordell–Weil lattice, and a reduced basis of the lattice they span:
    the rows of T give the basis in the images, and Hg is its height pairing.
    """
    # Write an old section as its coefficient vector q in the old basis, G for the old
    # height pairing and v for the vector of the new fibre. The old section meets a
    # fibre of the new fibration with multiplicity 1 + G(q, q) − G(v, q). It is a
    # section of the new fibration exactly when G(v, q) = G(q, q), and the absolute
    # value also catches its inverse −q.
    section_vectors = []
    for q in short:
        height = q*G*q
        dot = v*G*q
        if abs(dot) == height:
            section_vectors.append(q if dot > 0 else -q)
    # The Néron–Severi lattice is the hyperbolic plane plus G with its sign changed,
    # with basis the zero section, the old fibre and the images of the old sections
    # under Shioda's map. N is its intersection form in this basis, F the class of the
    # new fibre and O the zero section, which is also a section of the new fibration.
    N = block_diagonal_matrix(matrix(ZZ, [[-2, 1], [1, 0]]), -G)
    F = vector(ZZ, [2, 5] + list(v))
    O = vector(ZZ, [1, 0] + [0]*16)

    def frame(C):
        """Shioda's map: the class C of a section goes to C − O − (C·O + 2)F in the
        Mordell–Weil lattice of the new fibration, where C·O is the intersection number
        of C with O.
        """
        return C - O - (C*N*O + 2)*F

    frames = [frame(vector(ZZ, [1, int(q*G*q // 2)] + list(q))) for q in section_vectors]
    # If these sections span rank less than 16, also use old bisections that meet each
    # fibre of the new fibration once; they are sections of the new fibration. Classes
    # congruent modulo 2 to a vector of height 6 are excluded: they are pairs of old
    # sections, not irreducible bisections.
    bisection_vectors = []
    if matrix(ZZ, frames).rank() < 16:
        section_pairs = {tuple(int(a) % 2 for a in q) for q in short if q*G*q == 6}
        for q in short:
            if q*G*q != 4 or abs(v*G*q) != 3:
                continue
            q = q if v*G*q == 3 else -q
            tau = v - q
            if tuple(int(a) % 2 for a in tau) in section_pairs:
                continue
            f = frame(vector(ZZ, [2, 4] + list(tau)))
            if matrix(ZZ, frames + [f]).rank() > matrix(ZZ, frames).rank():
                frames.append(f)
                bisection_vectors.append(tau)
                if matrix(ZZ, frames).rank() == 16:
                    break
    M = matrix(ZZ, frames)
    H, T = M.hermite_form(transformation=True)
    if H != T*M or H.rank() != 16:
        raise ArithmeticError("The recovered sections do not span rank 16")
    H = H[:16]
    T = T[:16]
    Hg = -H*N*H.transpose()
    V = matrix(ZZ, pari(Hg).qflllgram()).transpose()
    T = V*T
    H = V*H
    Hg = -H*N*H.transpose()
    return section_vectors, bisection_vectors, frames, N, T, Hg


def quartic_and_model(raw, section, old_A):
    """The quartic of the new fibre, its Weierstrass model Ec and the isomorphism from
    Ec to the model E of the raw file.
    """
    d, X, Y, b0, b1 = section.d, section.X, section.Y, section.b0, section.b1
    # The new fibre is the quartic w^2 = f(s), with the base point at s = z.
    U = PolynomialRing(QQ, "z")
    z = U.gen()
    L = U.fraction_field()
    S = PolynomialRing(U, "s")
    s = S.gen()

    def lift(f):
        return S(f.list())

    dd, xx, yy, c0, c1 = map(lift, [d, X, Y, b0, b1])
    k = z - s
    n = c1 - z*c0
    f, rem = (n**4 - 6*xx*n*n*k*k - 8*yy*n*k**3 - (3*xx*xx + 4*lift(old_A)*dd**4)*k**4).quo_rem(dd**6)
    if rem or f.degree() != 4:
        raise ArithmeticError("The quartic of the new fibre did not reduce")
    c = R((b1 - t*b0) / d**2)[0]
    q0 = c*c*U(d.list())
    if f(z) != q0*q0:
        raise ArithmeticError("The quartic of the new fibre has the wrong value at the base point")
    ff = f(s + z)
    a, b, c2, d1 = ff[4], ff[3], ff[2], ff[1]
    Ec = EllipticCurve(L, [0, c2, 0, b*d1 - 4*a*q0*q0, b*b*q0*q0 + a*d1*d1 - 4*a*c2*q0*q0])
    A = U(list(map(QQ, raw["A"])))
    B = U(list(map(QQ, raw["B"])))
    E = EllipticCurve(L, [A, B])
    return SimpleNamespace(U=U, z=z, L=L, f=f, q0=q0, a=a, b=b, c2=c2, d1=d1,
                           Ec=Ec, A=A, B=B, E=E, to_model=Ec.isomorphism_to(E))


def bisection_point(tau, old, short, section, fibre):
    """Return (s, w) on the new fibre for the bisection of class tau."""
    G, old_A, old_B = old.gram, old.A, old.B
    px, py, d, b0, b1 = section.px, section.py, section.d, section.b0, section.b1
    L, z = fibre.L, fibre.z
    Pt = old.point(tau)
    xt, yt = Pt[0], Pt[1]
    dt = xt.denominator().sqrt()
    if dt.degree() != 3:
        raise ArithmeticError("Expected a bisection denominator of degree 3")
    Xt = R(xt * dt**2)
    Yt = R(yt * dt**3)
    bt = (Yt * Xt.inverse_mod(dt**2)) % (dt**2)
    qt, rem = (bt**4 - 6*Xt*bt**2 + 8*Yt*bt - 3*Xt**2 - 4*old_A*dt**4).quo_rem(dt**6)
    if rem or qt.degree() > 2:
        raise ArithmeticError("Unexpected bisection quartic")
    chosen = None
    search = ([vector(ZZ, [int(k == i) for k in range(16)]) for i in range(16)]
              + [q for q in short if q*G*q == 4])
    for q in search:
        if abs(tau*G*q) != 3:
            continue
        q = q if tau*G*q == 3 else -q
        P = old.point(q)
        line = K(dt*(P[1] + yt) / (P[0] - xt) + bt)
        for tv, _ in line.numerator().roots():
            if not dt(tv) or not P[0].denominator()(tv):
                continue
            wv = QQ((2*P[0] + xt - (bt/dt)**2)(tv) / dt(tv))
            if wv*wv == qt(tv):
                chosen = (tv, wv)
                break
        if chosen:
            break
    if chosen is None:
        raise ArithmeticError("No rational point found on the bisection")
    tv, wv = chosen
    tc = K(tv - (2*wv*t - qt.derivative()(tv)) / (t*t - qt[2]))
    wc = K(wv + t*(tc - tv))
    xc = K((((bt/dt)**2 - xt)(tc) + dt(tc)*wc) / 2)
    yc = K((-bt/dt)(tc)*(xc - xt(tc)) - yt(tc))
    if yc*yc != xc**3 + old_A(tc)*xc + old_B(tc):
        raise ArithmeticError("The bisection point is not on the curve")
    slope = K((yc + py(tc)) / (xc - px(tc)))
    zz = K((b1(tc) + tc*d(tc)*slope) / (b0(tc) + d(tc)*slope))
    nu, de = zz.numerator(), zz.denominator()
    if max(nu.degree(), de.degree()) != 1:
        raise ArithmeticError("Expected a fractional linear new parameter")
    par = L((nu[0] - z*de[0]) / (z*de[1] - nu[1]))
    tr = L(tc(par))
    wr = L(((2*xc + px(tc) - slope*slope) * (zz - tc)**2 / d(tc))(par))
    return tr, wr


def map_points(needed, section_vectors, bisection_vectors, old, short, section, fibre):
    """Map the needed old sections and bisections to points of the new model, and
    record the changes of parameter that the old sections give.
    """
    px, py, d, b0, b1 = section.px, section.py, section.d, section.b0, section.b1
    L, z, f, q0 = fibre.L, fibre.z, fibre.f, fibre.q0
    a, b, c2, d1 = fibre.a, fibre.b, fibre.c2, fibre.d1
    points = {}
    charts = [identity_matrix(ZZ, 2)]
    for index in needed:
        if index < len(section_vectors):
            P = old.point(section_vectors[index])
            slope = K((P[1] + py) / (P[0] - px))
            zz = K((b1 + t*d*slope) / (b0 + d*slope))
            nu, de = zz.numerator(), zz.denominator()
            if max(nu.degree(), de.degree()) != 1:
                raise ArithmeticError("Expected a fractional linear new parameter")
            charts.append(matrix(QQ, [[nu[1], nu[0]], [de[1], de[0]]]))
            tr = L((nu[0] - z*de[0]) / (z*de[1] - nu[1]))
            wr = L(((2*P[0] + px - slope*slope) * (zz - t)**2 / d)(tr))
        else:
            tr, wr = bisection_point(bisection_vectors[index - len(section_vectors)], old, short, section, fibre)
        if wr*wr != f(tr):
            raise ArithmeticError("The mapped point is not on the new fibre")
        sr = tr - z
        if not sr:
            if wr != -q0:
                raise ArithmeticError("Unexpected point at the base point")
            xc = L(d1*d1 / (4*q0*q0) - c2)
            yc = L(-d1*xc / (2*q0) - b*q0)
        else:
            xc = L((2*q0*(wr + q0) + d1*sr) / (sr*sr))
            yc = L(((xc*xc - 4*a*q0*q0)*sr - d1*xc - 2*b*q0*q0) / (2*q0))
        points[index] = fibre.to_model(fibre.Ec(xc, yc))
    return points, charts


def assemble_basis(T, frames, needed, N, points, E):
    """Write the reduced basis in the mapped points, reusing shared partial sums."""
    cache = {tuple([0]*18): E(0)}
    pairings = {k: frames[k]*N for k in needed}
    heights = {k: -frames[k]*N*frames[k] for k in needed}
    sections = []
    for i in range(16):
        terms = [(k, 1 if T[i, k] > 0 else -1) for k in needed for _ in range(abs(T[i, k]))]
        current = vector(ZZ, [0]*18)
        P = E(0)
        while terms:
            k, sign = min(terms, key=lambda term: heights[term[0]] - 2*term[1]*(current*pairings[term[0]]))
            terms.remove((k, sign))
            current += sign*frames[k]
            key = tuple(current)
            if key in cache:
                P = cache[key]
            else:
                P += sign*points[k]
                cache[key] = P
        sections.append(P)
    return sections


def saturate(E, sections, Hg, G, report):
    """Halve sums of sections whose class is divisible by 2."""
    # Both fibrations have Néron–Severi lattice the hyperbolic plane plus the
    # Mordell–Weil lattice with its sign changed. The new lattice is saturated when its
    # determinant equals that of G.
    while Hg.det() != G.det():
        candidates = []
        for w in matrix(GF(2), Hg).right_kernel():
            q = vector(ZZ, list(map(int, w)))
            norm = q*Hg*q
            if norm and norm % 8 == 0:
                candidates.append((norm, q))
        found = False
        for norm, q in sorted(candidates, key=lambda item: item[0]):
            terms = [i for i in range(16) if q[i]]
            current = vector(ZZ, [0]*16)
            P = E(0)
            while terms:
                i = min(terms, key=lambda i: Hg[i, i] + 2*(current*Hg)[i])
                terms.remove(i)
                current[i] += 1
                P += sections[i]
            halves = halve(E, P, norm // 4)
            if halves:
                index = next(i for i in range(16) if q[i])
                C = identity_matrix(QQ, 16)
                C[index] = q / 2
                sections[index] = halves[0]
                Hg = matrix(ZZ, C*Hg*C.transpose())
                found = True
                report(Hg)
                break
        if not found:
            raise RuntimeError("no saturation")
    return sections, Hg


def reduce_model(fibre, sections, Hg, charts):
    """Move to the chart with the smallest coefficients and return the model with its sections."""
    U, z, L = fibre.U, fibre.z, fibre.L
    A0, B0 = R(fibre.A.list()), R(fibre.B.list())
    ar, br, base_matrix, h = best_chart(A0, B0, charts, normalize)
    g0, g1, g2, g3 = base_matrix.list()
    param = L((g0*z + g1) / (g2*z + g3))
    A = U(ar.list())
    B = U(br.list())
    scaled = EllipticCurve(L, [A, B])
    sections = [scaled(L((g2*z + g3)**4 * P[0](param) / h**2), L((g2*z + g3)**6 * P[1](param) / h**3))
                for P in sections]
    return {
        "base_matrix": list(map(str, base_matrix.list())),
        "scale": str(h),
        "A": [str(A[i]) for i in range(9)],
        "B": [str(B[i]) for i in range(13)],
        "sections": [{"x": str(P[0]).replace("z", "t"), "y": str(P[1]).replace("z", "t")} for P in sections],
        "height_pairing": [list(map(int, row)) for row in Hg],
        "saturated": True,
    }


def recover(raw_path, name, output):
    start = time.time()
    raw_path = Path(raw_path).resolve()
    source = load_source(raw_path.parents[1] / "source.json")
    G = source.gram
    raw = json.loads(raw_path.read_text())
    v = vector(ZZ, raw["v"])
    d, X, Y, b0, b1 = [R(list(map(QQ, raw[key]))) for key in
                       ["section_denominator", "section_x_numerator", "section_y_numerator", "b0", "b1"]]
    section = SimpleNamespace(d=d, X=X, Y=Y, b0=b0, b1=b1, px=K(X / d**2), py=K(Y / d**3))

    # Work in the chart of the old fibration in which build_neighbors wrote the section.
    old_A, old_B, old_curve, old_sections = source.A, source.B, source.curve, source.sections
    if raw.get("chart_at") is not None:
        base = K(raw["chart_at"] + 1/t)
        old_A = R(t**8 * source.A(base))
        old_B = R(t**12 * source.B(base))
        old_curve = EllipticCurve(K, [old_A, old_B])
        old_sections = [old_curve(t**4 * P[0](base), t**6 * P[1](base)) for P in source.sections]
    old = SimpleNamespace(A=old_A, B=old_B, gram=G,
                          point=lambda q: section_sum(old_curve(0), old_sections, G, q))

    pari.allocatemem(128000000, silent=True)
    short = [vector(ZZ, c) for c in pari(G).qfminim(6)[2]]
    section_vectors, bisection_vectors, frames, N, T, Hg = candidate_classes(G, v, short)
    progress(name, "candidate sections", len(section_vectors), "extra bisections", len(bisection_vectors),
             "basis determinant", Hg.det(), "seconds", time.time() - start)

    fibre = quartic_and_model(raw, section, old_A)
    needed = [i for i in range(len(frames)) if any(T[row, i] for row in range(16))]
    points, charts = map_points(needed, section_vectors, bisection_vectors, old, short, section, fibre)
    progress(name, "mapped", len(points), "seconds", time.time() - start)

    sections = assemble_basis(T, frames, needed, N, points, fibre.E)
    progress(name, "basis assembled", "det", Hg.det(), "seconds", time.time() - start)

    sections, Hg = saturate(fibre.E, sections, Hg, G,
                            lambda Hg: progress(name, "saturated", Hg.det(), "seconds", time.time() - start))

    model = reduce_model(fibre, sections, Hg, charts)
    folder = Path(output).resolve() / "models" / name
    folder.mkdir(exist_ok=True, parents=True)
    (folder / "source.json").write_text(json.dumps(model))
    return model


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 3:
        raise SystemExit("usage: python -m generator.neighbors.recover RAW NAME OUTPUT")
    recover(*argv)


if __name__ == "__main__":
    main()
