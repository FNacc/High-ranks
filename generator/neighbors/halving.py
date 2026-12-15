"""Halve a section of an elliptic surface over Q(t)."""

from sage.all import EllipticCurve, PowerSeriesRing, QQ, matrix, vector


def halve(E, P, height):
    """Return the sections Q with 2Q = P, or [] if there are none.

    A specialization gives the candidate halves over Q. Each is lifted to a power
    series in t and recognized as a rational function by a Pade approximation
    of the degree that the height allows.
    """
    K = E.base_ring()
    R = K.ring()
    t = R.gen()
    h = int(height)
    if h < 4:
        return []
    for a in [0, 1, -1, 2, -2, 3]:
        try:
            special = EllipticCurve(QQ, [QQ(E.a4()(a)), QQ(E.a6()(a))])
            roots = special(P[0](a), P[1](a)).division_points(2)
        except (ZeroDivisionError, ValueError):
            continue
        if not roots:
            return []
        precision = 2*h - 3
        S = PowerSeriesRing(QQ, "z", default_prec=precision)
        z = S.gen()

        def expand(f):
            f = K(f)
            return S(f.numerator()(z + a)) / S(f.denominator()(z + a))

        A = expand(E.a4())
        B = expand(E.a6())
        px = expand(P[0])

        def quartic(x):
            return x**4 - 4*px*x**3 - 2*A*x*x - (8*B + 4*A*px)*x + A*A - 4*B*px

        out = []
        for root in roots:
            c = QQ(root[0])
            derivative = 4*c**3 - 12*px[0]*c*c - 4*A[0]*c - 8*B[0] - 4*A[0]*px[0]
            if not derivative:
                continue
            x = S(c)
            for j in range(1, precision):
                x -= quartic(x)[j] / derivative * z**j
            m = h
            n = h - 4
            if n:
                system = matrix(QQ, [[x[j - i] for i in range(1, n + 1)] for j in range(m + 1, m + n + 1)])
                rhs = vector(QQ, [-x[j] for j in range(m + 1, m + n + 1)])
                try:
                    denominator = [QQ(1)] + list(system.solve_right(rhs))
                except ValueError:
                    continue
            else:
                denominator = [QQ(1)]
            den = R(denominator)
            num = R([sum(denominator[i] * x[j - i] for i in range(min(j, len(denominator) - 1) + 1))
                     for j in range(m + 1)])
            xx = K(num(t - a) / den(t - a))
            yy = K(((3*xx*xx + E.a4())*(xx - P[0]) - 2*(xx**3 + E.a4()*xx + E.a6())) / (2*P[1]))
            if yy*yy == xx**3 + E.a4()*xx + E.a6():
                Q = E(xx, yy)
                if 2*Q == P:
                    out.append(Q)
        return out
    raise ValueError("No usable specialization for halving")
