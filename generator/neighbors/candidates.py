"""List the classes of height 12 whose 2-neighbor fibrations are to be built.

Run as python -m generator.neighbors.candidates FOLDER from the root of the
repository, where FOLDER holds source.json. Writes FOLDER/candidates.json.
"""

import json
from pathlib import Path
import sys

import numpy as np
from sage.all import ZZ, matrix, pari


def candidates(gram):
    """Return one short vector of height 12 for each wanted class modulo 2, and the number missing."""
    m = np.array(gram, dtype="i8")
    short = np.asarray(pari(gram).qfminim(8)[2].python(), dtype="i8").T
    bits = 1 << np.arange(16)
    banned = set((short % 2) @ bits) | {0}
    pairs = {}
    six = short[(short @ m * short).sum(1) == 6]
    signed = np.concatenate([six, -six])
    codes = (signed % 2) @ bits
    costs = np.abs(signed).sum(1)
    for i, v in enumerate(six):
        for j in np.flatnonzero(signed @ (m @ v) == 0):
            tag = int(codes[i] ^ codes[j])
            cost = int(costs[i] + costs[j])
            if tag not in banned and (tag not in pairs or cost < pairs[tag][0]):
                pairs[tag] = (cost, (v + signed[j]).tolist())
    classes = np.arange(1 << 16)
    w = (classes[:, None] >> np.arange(16)) % 2
    wanted = set(classes[(w @ m * w).sum(1) % 4 == 0]) - banned
    if wanted - set(pairs):
        vectors = pari(gram).qfminim(12)[2]
        for i in range(vectors.ncols()):
            v = np.asarray(vectors[i].python(), dtype="i8")
            tag = int((v % 2) @ bits)
            if tag in wanted and tag not in pairs and v @ m @ v == 12:
                pairs[tag] = (int(abs(v).sum()), v.tolist())
    rows = [dict(coset=k, v=v) for k, (cost, v) in sorted(pairs.items(), key=lambda item: (item[1][0], item[0]))]
    return rows, len(wanted - pairs.keys())


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        raise SystemExit("usage: python -m generator.neighbors.candidates FOLDER")
    folder = Path(argv[0])
    gram = matrix(ZZ, json.loads((folder / "source.json").read_text())["height_pairing"])
    pari.allocatemem(500000000, silent=True)
    rows, missing = candidates(gram)
    (folder / "candidates.json").write_text(json.dumps(rows))
    print(len(rows), "candidates", missing, "without representative", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
