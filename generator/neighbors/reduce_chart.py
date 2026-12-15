"""Choose a parameter on the base in which a Weierstrass model over Q(t) has small coefficients."""

from sage.all import (ComplexField, QQ, RealField, ZZ, diagonal_matrix, gcd, identity_matrix, lcm,
                      matrix)

from .reduce_local import diag, project


def change(f, n, M):
    t = f.parent().gen()
    a, b, c, d = M.list()
    return f.parent()(sum(f[i] * (a*t + b)**i * (c*t + d)**(n - i) for i in range(n + 1)))


def size(a, b):
    return max(max(abs(x) for x in a)**3, max(abs(y) for y in b)**2)


def best_chart(A, B, charts, normalize):
    """Return the reduced model a, b, the change of parameter V and the scale h."""
    best = (size(A, B), A, B, identity_matrix(ZZ, 2), QQ.one())
    for C in charts:
        V = matrix(ZZ, C * lcm(i.denominator() for i in C.list()))
        V = matrix(ZZ, V / gcd(V.list()))
        a, b, h = normalize(change(A, 8, V), change(B, 12, V))
        if size(a, b) < best[0]:
            best = (size(a, b), a, b, V, h)
    _, a, b, V, h = best
    s, h0, a, b = diag(a, b)
    V = V * diagonal_matrix(QQ, [s, 1])
    h *= h0
    a, b, h, V = project(a, b, h, V)
    # Reduce the binary form a by its roots off the real line, as for a quadratic form.
    field = ComplexField(256)
    roots = [x for x in a.roots(field, multiplicities=False) if abs(x.imag()) > field(2).real()**-200]
    if roots:
        H = matrix(RealField(256), [
            [sum(1 / abs(x.imag()) for x in roots), sum(-x.real() / abs(x.imag()) for x in roots)],
            [sum(-x.real() / abs(x.imag()) for x in roots), sum(abs(x)**2 / abs(x.imag()) for x in roots)],
        ])
        C = identity_matrix(ZZ, 2)
        for _ in range(150):
            if H[0, 0] > H[1, 1]:
                N = matrix(ZZ, [[0, 1], [1, 0]])
            else:
                k = ZZ((H[0, 1] / H[0, 0]).round())
                if not k:
                    break
                N = matrix(ZZ, [[1, -k], [0, 1]])
            C = C * N
            H = N.T * H * N
        aa, bb = change(a, 8, C), change(b, 12, C)
        if size(aa, bb) < size(a, b):
            a, b, V = aa, bb, V * C
    if change(A, 8, V) != a * h**4 or change(B, 12, V) != b * h**6:
        raise ArithmeticError("The reduced chart does not reproduce the model")
    return a, b, V, h
