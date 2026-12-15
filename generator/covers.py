"""Construct quadratic covers with an extra section and sample rational parameters on them."""

import math
import random

import numpy as np
from cypari2 import Pari
from sage.all import EllipticCurve, QQ, ZZ, lcm, matrix, pari, prime_range

from fibrations.verify import K, R, t


gp = Pari()


def reserve_pari_stack():
    """Give PARI enough stack for the conic computations, once, when first needed."""
    if gp.stacksize() < 120000000:
        gp.allocatemem(120000000, silent=True)


def common_roots(N, D, first_only=False):
    """Find common roots of the binary forms in both projective charts."""
    n, b, a = N
    d, e, f = D
    r = abs((a * d - n * f) ** 2 - (a * e - b * f) * (b * d - n * e))

    def lift_pair(c, d, p, q, x):
        digit = None
        for f in (c, d):
            a, b, k = f
            rhs = -((a + b * x + k * x * x) // q) % p
            der = (b + 2 * k * x) % p
            if der:
                candidate = rhs * pow(der, -1, p) % p
                if digit is not None and digit != candidate:
                    return []
                digit = candidate
            elif rhs:
                return []
        if digit is None:
            raise ArithmeticError('nonminimal map has unrestricted lifts')
        return [x + q * digit]

    out = []
    for p, e in gp.factorint(r).python():
        p, e = int(p), int(e)
        for c, d, inf in [(N, D, False), (N[::-1], D[::-1], True)]:
            a, b, k = c
            A, B, K = d
            L = (K * b - k * B) % p
            C = (K * a - k * A) % p
            if inf:
                roots = [0] if a % p == A % p == 0 else []
            elif L:
                roots = [-C * pow(L, -1, p) % p]
            elif C:
                roots = []
            elif k % p or K % p:
                a1, b1, k1 = c if k % p else d
                if p == 2:
                    roots = [0, 1]
                else:
                    disc = gp.Mod(b1 * b1 - 4 * a1 * k1, p)
                    if disc.issquare():
                        z = int(disc.sqrt().lift())
                        inverse = pow(2 * k1, -1, p)
                        roots = [(-b1 + root) * inverse % p for root in (z, -z)]
                    else:
                        roots = []
            elif b % p or B % p:
                a1, b1 = (a, b) if b % p else (A, B)
                roots = [-a1 * pow(b1, -1, p) % p]
            elif a % p or A % p:
                roots = []
            else:
                raise ValueError(p)
            q = p
            for j in range(1, e + 1):
                roots = list({
                    x for x in roots
                    if (a + b * x + k * x * x) % q == (A + B * x + K * x * x) % q == 0
                })
                if not roots:
                    break
                out.extend((p, q, int(inf), x) for x in roots)
                if first_only:
                    break
                if j < e:
                    roots = [z for x in roots for z in lift_pair(c, d, p, q, x)]
                    q *= p
    return out


def metric(n, d):
    """The reduction covariant of Stoll and Cremona for the quartic n·d, with n and d the
    numerator and the denominator of the map: a positive definite binary quadratic form,
    used to choose bases with small coefficients.
    """
    roots = np.concatenate([np.roots(np.asarray(f[::-1], dtype=float)) for f in [n, d]])
    if len(roots) != 4 or min((abs(x - y) for i, x in enumerate(roots) for y in roots[i + 1:])) < 1e-12:
        return (1, 0, 1)
    w = np.array([1 / abs(np.prod([x - y for j, y in enumerate(roots) if j != i])) for i, x in enumerate(roots)])
    A = w.sum()
    B = -sum(w * roots.real)
    D = sum(w * abs(roots) ** 2)
    m = max(A, abs(B), D)
    k = 1 << 48
    a = max(1, round(A / m * k))
    b = round(B / m * k)
    c = max(1, round(D / m * k))
    return (a, b, c) if a * c > b * b else (1, 0, 1)


def chart(n, d, G, choices):
    """Where n and d vanish modulo the same prime p, their values x and y are both
    divisible by p, so the base parameter x/y has smaller height. A chart is the lattice
    of parameters in a chosen set of these residue classes, with a basis reduced for the
    covariant.
    """
    M = N = 1
    A = B = 0
    for _, q, inf, r in choices:
        if inf:
            B += N * ((r - B) * pow(N, -1, q) % q)
            N *= q
        else:
            A += M * ((r - A) * pow(M, -1, q) % q)
            M *= q
    c = B * M * pow(1 - B * A, -1, N) % N if N > 1 else 0
    i, j = (M + A * c, c)
    k, l = (A * N, N)
    a, b, z = G

    def dot(x, y, X, Y):
        return a * x * X + b * (x * Y + y * X) + z * y * Y
    for _ in range(150):
        x = dot(i, j, i, j)
        y = dot(k, l, k, l)
        if y < x:
            i, j, k, l = (k, l, i, j)
            x = y
        m = (2 * dot(i, j, k, l) + x) // (2 * x)
        if not m:
            break
        k -= m * i
        l -= m * j
    else:
        raise ValueError('basis')
    g = M * N

    def trans(f):
        s, t, u = f
        v = (
            s * l * l + t * k * l + u * k * k,
            2 * s * j * l + t * (i * l + j * k) + 2 * u * i * k,
            s * j * j + t * i * j + u * i * i,
        )
        assert all(b % g == 0 for b in v)
        return [a // g for a in v]
    X, Y = (trans(n), trans(d))
    gg = math.gcd(*X, *Y)
    return [a // gg for a in X], [b // gg for b in Y]


def make_map(item):
    """Parametrize the conic and reduce the two forms giving its map to the base."""
    c, b, a = item
    gm = gp.matrix(3, 3, [2 * a, b, 0, b, 2 * c, 0, 0, 0, -2])
    pt = gm.qfsolve()
    if pt.type() != 't_COL':
        return None
    n, d, _ = gm.qfparam(pt, 3).python()
    n, d = list(map(int, n)), list(map(int, d))

    def trim(n, d):
        z = math.gcd(*n, *d)
        return ([c // z for c in n], [c // z for c in d])
    n, d = trim(n, d)
    for _ in range(100):
        rs = common_roots(n, d, first_only=True)
        changed = False
        for p, _, inf, r in rs:
            def subst(f):
                a, b, c = f
                return [a * p * p, b * p, c] if inf else [a + b * r + c * r * r, p * (b + 2 * c * r), p * p * c]
            N, D = (subst(n), subst(d))
            if math.gcd(*N, *D) % (p * p) == 0:
                n, d = trim(N, D)
                changed = True
                break
        if not changed:
            break
    else:
        raise RuntimeError('quadratic reduction did not finish')
    n, d = chart(n, d, metric(n, d), ())
    return n, d, common_roots(n, d)


def section_classes(family):
    """Each bisection is recorded by a section: up to sign, the sum of the two points where
    it meets a fibre. Translating the bisection by a section Q adds 2Q to that sum and
    keeps the map to the base, so one class modulo 2 suffices. A smooth rational bisection
    has self-intersection −2. For a vector of height h this self-intersection is
    4a − 8 − h, with a the fibre coefficient, which forces h ≡ 2 mod 4. A class containing
    a vector of height 6 gives a divisor made of the zero section and another section, so
    there is no quadratic cover.
    """
    points = family.section_points()
    gram = np.array(family.gram, dtype=np.int64)
    count = len(points)
    powers = 1 << np.arange(count, dtype=np.int64)

    def vectors(bound):
        return np.array(pari(family.gram).qfminim(bound)[2].python(), dtype=np.int64).T

    short = vectors(6)
    norms = ((short @ gram) * short).sum(axis=1)

    def shell(norm):
        v = short[norms == norm]
        v = np.concatenate((v, -v))
        return v[np.argsort(np.abs(v).sum(axis=1), kind="stable")]

    fours, sixes = shell(4), shell(6)
    section_pair_classes = set((sixes % 2) @ powers)
    residues = (np.arange(1 << count)[:, None] >> np.arange(count)) & 1
    odd = ((residues @ gram * residues).sum(axis=1) // 2) % 2
    bisection_classes = set(map(int, np.flatnonzero(odd))) - section_pair_classes
    pairs = {}
    six_ids = (sixes % 2) @ powers
    for vec, cls in zip(fours, (fours % 2) @ powers):
        for j in np.flatnonzero(sixes @ (gram @ vec) == 0):
            key = int(cls ^ six_ids[j])
            if key in bisection_classes and key not in pairs:
                pairs[key] = (vec, sixes[j])

    missing = bisection_classes - pairs.keys()
    if missing:
        for vec in vectors(10):
            if vec @ gram @ vec == 10:
                key = int((vec % 2) @ powers)
                if key in missing:
                    pairs.setdefault(key, (vec,))

    curve = points[0].curve()
    cache = {}

    def point(vector):
        key = tuple(int(v) for v in vector)
        if key not in cache:
            current = np.zeros(count, dtype=np.int64)
            left = vector.copy()
            total = curve(0)
            while np.any(left):
                choices = np.flatnonzero(left)
                i = choices[np.argmin(np.diag(gram)[choices] + 2*(current @ gram)[choices]*np.sign(left[choices]))]
                sign = int(np.sign(left[i]))
                current[i] += sign
                left[i] -= sign
                total += sign * points[i]
            cache[key] = total
        return cache[key]

    ordered = sorted(bisection_classes)
    random.Random(691733).shuffle(ordered)
    for key in ordered:
        terms = pairs.get(key)
        if terms is None:
            w = residues[key]
            best = w
            gw = gram @ w
            bound = int(w @ gw)
            lift = np.empty((count+1, count+1), dtype=np.int64)
            lift[:-1, :-1] = 4*gram
            lift[-1, :-1] = lift[:-1, -1] = 2*gw
            lift[-1, -1] = bound + 1
            for column in pari(matrix(ZZ, lift)).qfminim(bound+1)[2]:
                vec = np.asarray(column.python(), dtype=np.int64)
                if abs(vec[-1]) == 1:
                    candidate = 2*vec[:-1] + vec[-1]*w
                    cost = int(candidate @ gram @ candidate)
                    if cost <= bound:
                        best, bound = candidate, cost
            terms = (best,)
        vector = sum(terms)
        yield key, sum(map(point, terms), curve(0)), int(vector @ gram @ vector)


def quadratic_form(family, point, norm):
    """On the curve y² = x³ + Ax + B, the line through the section P with slope m meets the
    curve in two more points. Their x-coordinates x₁ and x₂ satisfy x₁ + x₂ = m² − x(P)
    and (x₁ − x₂)² = m⁴ − 6x(P)m² + 8y(P)m − 3x(P)² − 4A, where x(P) and y(P) are the
    coordinates of P. The slope is chosen so that this is a polynomial q(t) of degree at
    most 2 times a square.
    """
    x, y, a = point[0], point[1], family.A
    extra = (norm - 10) // 4
    expected_degree = 3 + 2*extra
    d = x.denominator().sqrt()
    shift = None
    if d.degree() != expected_degree:
        shift = next(i for i in range(d.degree()+1) if d(i))
        change = K(shift + 1/K(t))
        x, y, a = K(t**4*x(change)), K(t**6*y(change)), R(t**8*a(change))
        d = x.denominator().sqrt()
    if d.degree() != expected_degree:
        raise ValueError("Section height and denominator degree disagree")

    X, Y = R(x*d**2), R(y*d**3)
    b = Y*X.inverse_mod(d**2) % (d**2)
    h = R.one()
    if extra:
        residues = [(b*t**i) % (d**2) for i in range(extra+1)]
        kernel = matrix(QQ, [[r[j] for r in residues]
                             for j in range(expected_degree+extra+3, 2*expected_degree)]).right_kernel()
        if kernel.dimension() != 1:
            raise ValueError("The quartic slope is ambiguous")
        h = R(list(kernel.basis()[0]))
        b = h*b % (d**2)

    q, rest = (b**4 - 6*X*b*b*h**2 + 8*Y*b*h**3
               - (3*X*X + 4*a*d**4)*h**4).quo_rem(d**6)
    if rest or q.degree() > 2:
        raise ValueError("Quartic did not reduce to a quadratic")
    slope = K(b / (d*h))
    if shift is not None:
        change = 1/(K(t)-shift)
        q = R(sum(q[i] * (t-shift)**(2-i) for i in range(3)))
        slope = slope(change) * (t-shift)**2
    if not q or q[1]**2 == 4*q[0]*q[2]:
        return None
    denominator = lcm(c.denominator() for c in q)
    integral = q * denominator
    content = math.gcd(*(int(c) for c in integral))
    multiplier = content * int(denominator)
    for p in prime_range(2, 108):
        while multiplier % (p*p) == 0:
            multiplier //= p*p
    if math.isqrt(multiplier)**2 == multiplier:
        multiplier = 1
    q = integral * (QQ(multiplier) / content)
    x, y = point[0], point[1]
    discriminant = slope**4 - 6*x*slope**2 + 8*y*slope - 3*x**2 - 4*family.A
    square = K(discriminant / q)
    if not square.is_square():
        raise ValueError("Quadratic discriminant identity failed")
    return q, slope, square.sqrt()


def infinite_order_witness(curve, point):
    if not point:
        raise ValueError("The two sections coincide")
    for i in range(12):
        try:
            a, b = [QQ(value(i)) for value in curve.a_invariants()[3:]]
            x, y = [QQ(value(i)) for value in point[:2]]
        except (ZeroDivisionError, ValueError):
            continue
        discriminant = -16 * (4*a**3 + 27*b**2)
        if not discriminant:
            continue
        model = EllipticCurve([a, b])
        exact_point = model(x, y)
        order_bound, primes = 0, []
        for p in prime_range(5, 100):
            if any(value.denominator() % p == 0 for value in (a, b)) or discriminant.numerator() % p == 0:
                continue
            order_bound = math.gcd(order_bound, int(p + 1 - model.ap(p)))
            primes.append(int(p))
            if order_bound == 1 or len(primes) == 6:
                break
        if order_bound and order_bound * exact_point:
            return {"parameter": i, "primes": primes, "torsion_bound": order_bound}
    raise ValueError("Could not certify a point of infinite order")


def quadratic_maps(family):
    """Yield degree two maps with an infinite order witness for the extra section.

    A degree two map t = n(s)/d(s), in a new parameter s, that parametrizes the conic w²
    = q(t) makes q a square. The two points then become sections, and their difference
    is the extra section.
    """
    reserve_pari_stack()
    for key, section, norm in section_classes(family):
        result = quadratic_form(family, section, norm)
        if result is None:
            continue
        q, slope, scale = result
        cover = make_map([int(q[i]) for i in range(3)])
        if cover is None:
            continue
        numerator, denominator, roots = cover
        n, d = R(numerator), R(denominator)
        if n.gcd(d) != 1 or max(n.degree(), d.degree()) != 2:
            raise ValueError("Expected a degree two map")
        square = (q[0]*d*d + q[1]*n*d + q[2]*n*n)
        if not square.is_square() or not square:
            raise ValueError("The map does not solve the conic exactly")
        pulled = K(n/d)
        px, py = (coordinate(pulled) for coordinate in section[:2])
        m = slope(pulled)
        delta = scale(pulled)*square.sqrt()/d
        x1, x2 = (m*m-px+delta)/2, (m*m-px-delta)/2
        y1, y2 = py+m*(x1-px), py+m*(x2-px)
        curve = EllipticCurve(K, [family.A(pulled), family.B(pulled)])
        difference = curve(x1, y1) - curve(x2, y2)
        witness = infinite_order_witness(curve, difference)
        yield {"id":key, "numerator":numerator, "denominator":denominator,
               "roots":roots, "witness":witness, "extra_section":[str(c) for c in difference[:2]]}


def parameters(cover, recipe, rng):
    n, d = cover["numerator"], cover["denominator"]
    groups = {}
    for root in cover["roots"]:
        groups.setdefault(root[0], []).append(root)
    geometry = metric(n, d)
    seen_charts = set()
    for draw in range(recipe["chart_draws"]):
        selected = () if draw == 0 else tuple(
            tuple(choice) for group in groups.values()
            if (choice := rng.choice([None, *group])) is not None
        )
        if selected in seen_charts:
            continue
        seen_charts.add(selected)
        a, b = chart(n, d, geometry, selected)
        largest = max(map(abs, a + b))
        height = min(recipe["chart_height"], math.isqrt(recipe["chart_coefficient_bound"] // largest))
        for v in range(1, height+1):
            for u in range(-height, height+1):
                if math.gcd(u, v) != 1:
                    continue
                x, y = (f[0]*v*v+f[1]*u*v+f[2]*u*u for f in (a, b))
                if y:
                    gcd = math.gcd(x, y) * (1 if y > 0 else -1)
                    x, y = x//gcd, y//gcd
                    if max(abs(x), y) <= recipe["height"]:
                        yield x, y
