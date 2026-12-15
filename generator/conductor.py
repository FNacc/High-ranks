from functools import lru_cache
import math

from sage.all import GF, ZZ, pari, prime_range


DENSE_POWERS = (
    (2, 1024), (3, 729), (5, 125), (7, 343), (11, 121), (13, 169),
    (17, 289), (19, 361), (23, 529), (29, 841), (31, 961),
) + tuple((p, p) for p in (37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97))


class ConductorEstimate:
    """Discriminant geometry minus the savings from the arithmetic tables."""

    def __init__(self, family, geometry=None):
        self.family = family
        self.geometry = geometry
        self.forms = tuple(
            tuple(int(poly[i]) for i in range(degree + 1))
            for poly, degree in ((family.A, 8), (family.B, 12))
        )
        delta = self.delta = -16 * (4 * family.A**3 + 27 * family.B**2)
        content = math.gcd(*(int(c) for c in delta))
        primitive = delta / content
        # The leading coefficient covers a fibre at infinity when deg delta < 24.
        bad = int(content * delta.leading_coefficient() * primitive.discriminant())
        self.special = tuple(int(p) for p in prime_range(101, 1022) if bad % p == 0)
        self.dense = lru_cache(None)(self._dense)
        self.special_table = lru_cache(None)(self._special)

    def __call__(self, a, b, discriminant):
        geometry = math.log(abs(discriminant)) if self.geometry is None else self.geometry(a, b)
        estimate = geometry
        for p, q in DENSE_POWERS:
            if b % p:
                index = a * pow(b, -1, q) % q
            else:
                index = q + (b * pow(a, -1, q) % q) // p
            estimate -= self.dense(p, q, index)
        for p in self.special:
            if discriminant % p == 0:
                root = a * pow(b, -1, p) % p if b % p else p
                estimate -= self.special_table(p, root)
        return estimate

    def savings_distributions(self):
        """Savings and class counts for box admission."""
        for p, q in DENSE_POWERS:
            count = q + q//p
            yield [self.dense(p, q, i) for i in range(count)], count
        for p in self.special:
            reduced = self.delta.change_ring(GF(p))
            roots = list(range(p)) if not reduced else list(map(int, reduced.roots(multiplicities=False)))
            if int(self.delta[24]) % p == 0:
                roots.append(p)
            yield [self.special_table(p, r) for r in roots], p + 1

    def specialization(self, a, b):
        A, B = self.family.specialized(a, b)
        return A, B, -16*(4*A**3 + 27*B**2)

    def _saving(self, p, x, reciprocal):
        a, b = (sum(c*x**i for i, c in enumerate(form[::-1] if reciprocal else form))
                for form in self.forms)
        disc = -16 * (4*a**3 + 27*b**2)
        if not disc:
            return None
        valuation = int(ZZ(disc).valuation(p))
        if not valuation:
            return 0
        if p in (2, 3):
            exponent = int(pari([a, b]).ellinit().elllocalred(p)[0])
        else:
            va = int(ZZ(a).valuation(p)) if a else valuation
            vb = int(ZZ(b).valuation(p)) if b else valuation
            scale = min(va//4, vb//6)
            exponent = 0 if valuation == 12*scale else (1 if va == 4*scale else 2)
        return valuation - exponent

    def _average(self, p, q, representative, reciprocal):
        values = []
        for k in range(6):
            value = self._saving(p, representative + q*(1+17*k), reciprocal)
            if value is not None:
                values.append(value)
                if len(values) == 3:
                    return sum(values) * math.log(p) / 3
        raise ValueError("Unable to sample three nonsingular lifts")

    def _dense(self, p, q, index):
        reciprocal = index >= q
        return self._average(p, q, p*(index-q) if reciprocal else index, reciprocal)

    def _special(self, p, root):
        reciprocal = root == p
        return math.fsum(
            self._average(p, p*p, (0 if reciprocal else root) + p*i, reciprocal)
            for i in range(p)
        ) / p


def minimal_model(a, b):
    return pari([a, b]).ellinit().ellminimalmodel()[0]


def conductor_cap(curve):
    c4, disc = int(curve[9]), abs(int(curve[11]))
    upper = 1
    for p, valuation in ZZ(disc).factor(limit=20000):
        p, valuation = int(p), int(valuation)
        if p <= 3:
            exponent = int(curve.elllocalred(p)[0])
        elif math.gcd(p, c4) == 1:
            exponent = 1
        elif p < 400000000:
            exponent = 2
        else:
            exponent = min(valuation, 2)
        upper *= p**exponent
    return upper, math.nextafter(math.log(upper), math.inf)
