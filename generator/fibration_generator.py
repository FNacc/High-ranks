"""Generate other rank 16 elliptic fibrations on the K3 of a supplied fibration.

The modules in neighbors/ carry out the 2-neighbor construction and recover the
sections. Candidate listing and section recovery run in their own processes, so
the large PARI stacks they need are freed after each step.
"""

import argparse
from collections import defaultdict, deque
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from .neighbors import build_neighbors
from .neighbors.isomorphism import R, fp, iso
from .family import Family
from fibrations.verify import WEIERSTRASS_EQUATION, format_fibration, format_section, read_fibration


ROOT = Path(__file__).resolve().parents[1]


def save(path, record):
    with path.open("x") as handle:
        if path.suffix == ".jsonc":
            handle.write(format_fibration(record))
        else:
            json.dump(record, handle, indent=2)
            handle.write("\n")


def worker(module, *args):
    subprocess.run([sys.executable, "-m", f"generator.neighbors.{module}", *map(str, args)],
                   check=True, cwd=ROOT)


def coordinates(family):
    return {
        "A": [str(c) for c in family.A.list()],
        "B": [str(c) for c in family.B.list()],
        "sections": [{"x": str(point[0]), "y": str(point[1])}
                     for point in family.section_points()],
        "height_pairing": [list(map(int, row)) for row in family.gram],
    }


def signature(a, b):
    return tuple(fp(a, b, prime) for prime in (1009, 1013, 1019))


def enumerate_fibrations(seed_path, output, limit):
    family = Family.load(seed_path)
    seed = read_fibration(seed_path)
    if len(family.sections) != 16:
        raise ValueError("The fibration generator requires a rank 16 seed")
    pending = deque([("root", coordinates(family))])
    seen = defaultdict(list)
    seen[signature(family.A, family.B)].append((family.A, family.B))
    output.mkdir(parents=True)
    save(output / "root.jsonc", seed)
    n = 0
    with TemporaryDirectory(prefix="fibrations-") as work:
        work = Path(work)
        while pending and (limit is None or n < limit):
            parent, source = pending.popleft()
            folder = work / parent
            (folder / "raw").mkdir(parents=True)
            save(folder / "source.json", source)
            worker("candidates", folder)
            old = build_neighbors.load_source(folder / "source.json")
            candidates = json.loads((folder / "candidates.json").read_text())
            for candidate in candidates:
                coset, status = build_neighbors.build(old, candidate)
                if status in ("reducible", "parent"):
                    continue
                raw_path = folder / "raw" / f"{coset}.json"
                raw = json.loads(raw_path.read_text())
                a, b = (R(raw[key]) for key in ("A", "B"))
                key = signature(a, b)
                if any(iso(a, b, c, d) for c, d in seen[key]):
                    continue

                name = f"fibration_{n + 1}"
                worker("recover", raw_path, name, work)
                model = json.loads((work / "models" / name / "source.json").read_text())
                c, d = (R(model[field]) for field in ("A", "B"))
                if not iso(a, b, c, d):
                    raise ValueError(f"Section recovery changed the fibration for {name}")

                save(output / f"{name}.jsonc", {
                    "name": name,
                    "parent": parent,
                    "section_class": candidate["v"],
                    "Weierstrass_equation": WEIERSTRASS_EQUATION,
                    "A": model["A"],
                    "B": model["B"],
                    "sections": [format_section(point) for point in model["sections"]],
                    "height_pairing": model["height_pairing"],
                })
                seen[key].append((c, d))
                pending.append((name, model))
                n += 1
                if limit is not None and n >= limit:
                    return n
    return n


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--limit", type=int, help="maximum number of new fibrations")
    args = parser.parse_args()
    if args.limit is not None and args.limit < 1:
        parser.error("--limit must be positive")
    try:
        n = enumerate_fibrations(args.seed, args.output, args.limit)
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"{exc}\n")
    print(f"Wrote the root and {n} further fibrations to {args.output}")


if __name__ == "__main__":
    main()
