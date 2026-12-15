"""Decide whether two Weierstrass models over Q(t) give the same fibration, and fingerprint them."""

import itertools

from sage.all import GF, PolynomialRing, QQ, ZZ, lcm, matrix

R = PolynomialRing(QQ, "t")
t = R.gen()


def transform(F, M, n):
    a, b, c, d = M
    return R(sum(F[i] * (a*t + b)**i * (c*t + d)**(n - i) for i in range(n + 1)))


def iso(A, B, C, D):
    """Find a change of parameter and scaling taking (C, D) to (A, B), or return None."""
    if not A or not B:
        raise ValueError("Expected A and B nonzero")
    choices = []
    xs = []
    # Three parameters where A and B do not vanish; there are finitely many zeros.
    for x in itertools.chain([0, 1, -1, 2, 3, 4, 5], itertools.count(6)):
        if not A(x) * B(x):
            continue
        f = R(A(x)**3 * D**2 - B(x)**2 * C**3)
        roots = list(f.roots(QQ, multiplicities=False))
        if f.degree() < 24:
            roots.append(None)
        if not roots:
            return None
        xs.append(QQ(x))
        choices.append(roots)
        if len(xs) == 3:
            break
    for ys in itertools.product(*choices):
        if len(set(ys)) < 3:
            continue
        H = matrix(QQ, [[x, 1, -y*x, -y] if y is not None else [0, 0, x, 1] for x, y in zip(xs, ys)])
        kernel = H.right_kernel().basis()
        if len(kernel) != 1:
            continue
        M = kernel[0]
        M *= lcm(z.denominator() for z in M)
        a, b, c, d = M
        if a*d == b*c:
            continue
        X, Y = transform(C, M, 8), transform(D, M, 12)
        q4 = X[A.degree()] / A.leading_coefficient()
        q6 = Y[B.degree()] / B.leading_coefficient()
        if not q4 or X != q4*A or Y != q6*B:
            continue
        z = q6 / q4
        if z**2 == q4 and z**3 == q6 and z.is_square():
            return {"published_T_as_function_of_local_t": str((a*t + b) / (c*t + d)),
                    "matrix": list(map(str, M)), "scale": str(z.sqrt()),
                    "coefficient_identity_verified": True}
    return None


def fp(A, B, p=1009):
    """Invariants of the pair of binary forms (A, B) modulo p, equal for isomorphic fibrations."""
    try:
        S = PolynomialRing(GF(p), "z")
        z = S.gen()
        a = S(A)
        b = S(B)
        for h in range(1, 8):
            aa = sum(a[i] * z**i * (z + h)**(8 - i) for i in range(9))
            bb = sum(b[i] * z**i * (z + h)**(12 - i) for i in range(13))
            rr = aa.resultant(bb)
            if aa.degree() == 8 and bb.degree() == 12 and rr:
                return (int(aa.discriminant()**12 / rr**7), int(bb.discriminant()**8 / rr**11))
    except (ArithmeticError, ValueError):
        pass
    # Cancel p-adic factors before reduction when a presentation degenerates modulo p.
    for h in range(1, 8):
        aa = sum(A[i] * t**i * (t + h)**(8 - i) for i in range(9))
        bb = sum(B[i] * t**i * (t + h)**(12 - i) for i in range(13))
        if aa.degree() != 8 or bb.degree() != 12:
            continue
        rr = aa.resultant(bb)
        if not rr:
            return ("common_root",)
        da, db = aa.discriminant(), bb.discriminant()

        def residue(x, n, y, m):
            if not x:
                return 0
            vx, vy = x.valuation(p), y.valuation(p)
            v = n*vx - m*vy
            if v > 0:
                return 0
            if v < 0:
                return "pole"
            return int(GF(p)(x / ZZ(p)**vx)**n / GF(p)(y / ZZ(p)**vy)**m)

        return (residue(da, 12, rr, 7), residue(db, 8, rr, 11))
    return None
