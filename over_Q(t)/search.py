"""Find repeated triples modulo 30011 among the supplied trace vectors."""

from collections import defaultdict
from itertools import product
from sage.all import GF, PolynomialRing, ZZ, vector
from bisections import bisection, relation
from construct_288 import fibration, G, traces
import check_392_478 as second


def triples(vectors):
    labels = [None] + [tuple(int(u) % 2 for u in v) for v in vectors[1:]]
    lookup = {v: i for i, v in enumerate(labels)}
    for i in range(1, len(vectors)):
        for j in range(i+1, len(vectors)):
            k = lookup.get(tuple(a ^ b for a, b in zip(labels[i], labels[j])), 0)
            if k > j:
                yield i, j, k


def specialize(model, t):
    A, B, P = model
    F = GF(30011)
    H = PolynomialRing(F, "z")
    L = H.fraction_field()

    def reduce(f):
        return H([F(q(t)) for q in A.parent()(f)])

    return reduce(A), reduce(B), [(L(reduce(x)), L(reduce(y))) for x, y in P]


def search(model, vectors, gram):
    candidates = {u: [] for u in triples(vectors)}
    for t in (2, 4, 5):
        m = specialize(model, t)
        A, B, _ = m
        forms = {i: bisection(m, i, vectors, gram) for i in range(1, len(vectors))}
        for u, choices in candidates.items():
            f = relation(A, B, forms, u)
            roots = f.roots(multiplicities=False) if f else []
            choices.append([int(z) for z in roots if 4*A(z)**3+27*B(z)**2
                            and all(forms[i][0](z) and forms[i][0](z).is_square() for i in u)])
    groups = defaultdict(list)
    for u, choices in candidates.items():
        for key in product(*choices):
            groups[key].append(u)
    return sorted([(len(v), k, v) for k, v in groups.items() if len(v) > 1], reverse=True)


if __name__ == "__main__":
    for n, key, group in search(fibration(), traces, G):
        print("First fibration", n, key, group, flush=True)
    v = sorted({tuple(v) for ex in second.data["examples"].values() for v in ex["traces"]})
    vectors = [None] + [vector(ZZ, row) for row in v]
    for n, key, group in search(second.fibration(), vectors, second.gram):
        print("Second fibration", n, key, group, flush=True)
