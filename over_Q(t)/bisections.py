"""Arithmetic shared by construct_288.py, check_392_478.py and search.py: the group law,
sums of sections, bisections and the relations between them."""

from sage.all import QQ, ZZ, PolynomialRing, vector


def require(condition):
    """A check of the certificate; unlike assert, it also runs under python -O."""
    if not condition:
        raise ArithmeticError("Certificate check failed")


R = PolynomialRing(QQ, "t")
t = R.gen()
K = R.fraction_field()


def add(U, V, A):
    if U is None:
        return V
    if V is None:
        return U
    x, y = U
    u, v = V
    if x == u:
        if y == -v:
            return None
        m = (3*x*x + A)/(2*y)
    else:
        m = (y-v)/(x-u)
    r = m*m-x-u
    return r, m*(u-r)-v


def combination(A, P, v, gram):
    current, Q = vector(ZZ, len(v)), None
    while current != v:
        r = v-current
        w = current*gram
        j = min(r.nonzero_positions(), key=lambda i: 2*r[i].sign()*w[i]+gram[i,i])
        sign = r[j].sign()
        current[j] += sign
        x, y = P[j]
        Q = add(Q, (x, sign*y), A)
    return Q


def bisection(model, i, vectors, gram):
    """The line through the section with vector v and slope h/d meets the curve in two more
    points, where h and d are the polynomials computed below. The two points are defined
    over the field of the square root of a quadratic polynomial q(z), and they become
    sections once a substitution z = f(t) makes q a square.
    """
    A, _, P = model
    H = A.parent()
    v = vectors[i]
    height = v*gram*v
    X, Y = combination(A, P, v, gram)
    d = X.denominator().sqrt().monic()
    require(d.degree() == 2 and height in (22, 24))
    x, y = H(X*d**2), H(Y*d**3)
    r = H(P[0][0])[4]
    if height == 24:
        c = y[12]/(x[8]-r)
    elif not r:
        c = 0
    else:
        c = y[11]/(x[7]-2*d[1]*r+A[7]/(6*r))
    h = (y*x.inverse_mod(d*d)) % (d*d) + c*d**2
    q, rem = (h**4-6*x*h**2+8*y*h-3*x**2-4*A*d**4).quo_rem(d**6)
    require(not rem and q.degree() == 2)
    W, rem = ((h**3-3*h*x+2*y)**2-q*d**6*(h**2-x)).quo_rem(d**8)
    require(not rem and W.degree() <= 6)
    return q, W, d, h, x, y


def relation(A, B, forms, indices):
    """Each bisection gives two points on a fibre, and the x-coordinate of their difference
    does not depend on their order. This polynomial vanishes when signs can be chosen so
    that three such differences sum to zero, which means the three signed points lie on
    a line; the slope and intercept of the line are eliminated.
    """
    (l, x), (m, y), (n, z) = [forms[i][:2] for i in indices]
    return ((x*y*n+x*z*m+y*z*l-A*l*m*n)**2
            - 4*(x*m*n+y*l*n+z*l*m)*(x*y*z+B*l*m*n))


def residual(f, z):
    q, W, d, h, x, y = [g(z) for g in f]
    require(d and q and q.is_square())
    root = q.sqrt()
    U = (h**2-x+d**3*root)/(2*d**2)
    V = y/d**3+h/d*(U-x/d**2)
    return (U, V), (x/d**2, y/d**3), W/q
