"""Remove local factors from a Weierstrass model over Q(t) by integral changes of parameter."""

import sys

from sage.all import QQ, ZZ, gcd, matrix


def gcd_basis(numbers):
    """Coprime numbers whose products give the absolute values of the input, without perfect powers."""
    pool = set(ZZ(abs(z)) for z in numbers if abs(z) > 1)
    out = []
    while pool:
        a = pool.pop()
        for b in list(pool):
            g = a.gcd(b)
            if g == 1:
                continue
            pool.remove(b)
            pool.update(v for v in [g, a // g, b // g] if v != 1)
            break
        else:
            base, _ = a.perfect_power()
            out.append(base)
    return out


def valuation(n, p):
    count = 0
    while n % p == 0:
        n //= p
        count += 1
    return count


def diag(A, B):
    """Rescale t -> s*t and A, B by h^4, h^6 to minimize the discriminant at each prime."""
    values = [(k, n, v) for n, f in [(4, A), (6, B)] for k, v in enumerate(f) if v]
    # Primes absent from all denominators matter only if they divide all constant coefficients.
    numbers = [v.denominator() for k, n, v in values] + [gcd([v.numerator() for k, n, v in values])]
    h = s = QQ(1)
    for p in gcd_basis(numbers):
        z = [(k, n, valuation(v.numerator(), p) - valuation(v.denominator(), p)) for k, n, v in values]

        # Scaling binary forms has weight half their base degree.
        def cost(j):
            m = min((v + k*j) // n for k, n, v in z)
            return j - m, abs(j), j, m

        bound = max(abs(v) for k, n, v in z) + 6
        _, _, j, m = min(cost(j) for j in range(-2*bound, 2*bound + 1))
        s *= QQ(p)**j
        h *= QQ(p)**m
    u = A.parent().gen()
    P = A(s*u) / h**4
    Q = B(s*u) / h**6
    if not all(v.denominator() == 1 for v in list(P) + list(Q)):
        raise ArithmeticError("Local scaling left nonintegral coefficients")
    return s, h, P, Q


def change(f, n, N):
    t = f.parent().gen()
    a, b, c, d = N.list()
    return sum(f[k] * (a*t + b)**k * (c*t + d)**(n - k) for k in range(n + 1))


def size(A, B):
    return int(max(abs(q).numerator().nbits() for q in list(A) + list(B)))


def project(A, B, H, M):
    """Move a cluster of roots to a lattice point and divide out the common prime powers.

    A and B are integral, and M sends their parameter back to the original parameter.
    """
    for step in range(10):
        found = False
        for pivot in [A, B, A.reverse(8), B.reverse(12)]:
            reverse = pivot == A.reverse(8) or pivot == B.reverse(12)
            F, G = (A.reverse(8), B.reverse(12)) if reverse else (A, B)
            k = pivot.degree()
            if k < 2:
                continue
            r = -pivot[k - 1] / (k * pivot[k])
            a, b = r.numerator(), r.denominator()
            J = matrix(ZZ, [[b, a], [0, b]])
            P = change(F, 8, J)
            Q = change(G, 12, J)
            coefficients = [(i, n, abs(z.numerator())) for n, f in [(4, P), (6, Q)] for i, z in enumerate(f) if z]
            core = ZZ(abs(P[0])).gcd(ZZ(abs(Q[0])))
            if not core:
                continue
            while True:
                g = core.gcd(b)
                if g == 1:
                    break
                core //= g
            if core == 1:
                continue
            basis = gcd_basis([core] + [z.gcd(core) for i, n, z in coefficients])
            h = s = ZZ.one()
            for p in basis:
                orders = [(i, n, valuation(z, p)) for i, n, z in coefficients]
                top = max(v for i, n, v in orders) + 1
                gain, minus_e, multiplier = max(
                    (min((v + e*i) // n for i, n, v in orders) - e, -e, min((v + e*i) // n for i, n, v in orders))
                    for e in range(top + 1))
                if gain > 0:
                    s *= p**(-minus_e)
                    h *= p**multiplier
            if h <= s:
                continue
            r0 = (a * b.inverse_mod(s)) % s
            S = matrix(ZZ, [[s, r0], [0, 1]])
            if reverse:
                S = matrix(ZZ, [[0, 1], [1, 0]]) * S
            S = S.T.LLL().T
            M = M * S
            H *= h
            A = change(A, 8, S) / h**4
            B = change(B, 12, S) / h**6
            if not all(z.denominator() == 1 for z in list(A) + list(B)):
                raise ArithmeticError("Projection left nonintegral coefficients")
            print("step", step, "volume gain", (QQ(h) / s).height().nbits(), "size", size(A, B),
                  file=sys.stderr, flush=True)
            found = True
            break
        if not found:
            break
    return A, B, H, M
