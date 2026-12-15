import argparse
from contextlib import nullcontext
import json
import math
from pathlib import Path
import sys

from fibrations.verify import read_fibration

from . import boxes, quadratic

from .conductor import ConductorEstimate, conductor_cap, minimal_model
from .family import Family


def curve_record(family, a, b, A, B, log_estimate, kind, with_cap=True):
    """kind is "box" for the estimate from the box geometry and "point" for the one at the parameter."""
    record = {
        "family": family.name,
        "parameter": f"{a}/{b}",
        "A": str(A),
        "B": str(B),
        f"{kind}_estimated_log_conductor_cap": log_estimate,
    }
    if with_cap:
        cap, log_cap = conductor_cap(minimal_model(A, B))
        record.update(log_conductor_cap=log_cap, conductor_cap=str(cap))
    return record


def specializations(estimate, source, max_log_cap, with_cap):
    for a, b, cover in source:
        A, B, disc = estimate.specialization(a, b)
        if not disc:
            continue
        value = estimate(a, b, disc)
        if value <= max_log_cap:
            kind = "point" if estimate.geometry is None else "box"
            record = curve_record(estimate.family, a, b, A, B, value, kind, with_cap)
            if cover is not None:
                record["cover"] = cover
            yield record


def family_paths(inputs):
    for path in inputs:
        if path.is_dir():
            for candidate in sorted(path.iterdir()):
                if not candidate.is_file() or candidate.suffix not in (".json", ".jsonc"):
                    continue
                data = read_fibration(candidate)
                if not {"A", "B"} <= data.keys():
                    continue
                yield candidate
        else:
            yield path


def generate(args, parser):
    direct = args.command == "boxes"
    defaults = {"height": boxes.HEIGHT, "log_cap": boxes.LOG_CAP} if direct else quadratic.DEFAULTS
    height = args.height if args.height is not None else defaults["height"]
    log_cap = args.log_cap if args.log_cap is not None else defaults["log_cap"]
    if height < 1 or not math.isfinite(log_cap):
        parser.error("Use a positive height and a finite estimated log conductor cap")

    if direct:
        numerators = args.numerators or (-height, height)
        denominators = args.denominators or (1, height)
        if not -height <= numerators[0] <= numerators[1] <= height:
            parser.error("Numerator range must lie within the height bound")
        if not 1 <= denominators[0] <= denominators[1] <= height:
            parser.error("Denominator range must lie within the positive height bound")
        target = args.box_target if args.box_target is not None else log_cap
        if not math.isfinite(target) or not 0 <= args.min_box_share <= 1:
            parser.error("Use a finite box target and a box share between 0 and 1")
    else:
        recipe = defaults | {"height": height, "log_cap": log_cap}
        for key in ("chart_height", "chart_draws"):
            value = getattr(args, key)
            if value is not None:
                recipe[key] = value
        if min(recipe["chart_height"], recipe["chart_draws"]) < 1 or (args.maps is not None and args.maps < 1):
            parser.error("Map and chart limits must be positive")

    families = [Family.load(path) for path in family_paths(args.family)]
    if not families:
        parser.error("No family JSON files found")
    output = args.output.open("x") if args.output else nullcontext(sys.stdout)
    with output as handle:
        for family in families:
            geometry = boxes.BoxGeometry(family) if direct else None
            estimate = ConductorEstimate(family, geometry)
            if direct:
                admitted = boxes.BoxAdmission(estimate, target, args.min_box_share)
                source = boxes.parameters(height, numerators, denominators, geometry, admitted)
            else:
                source = quadratic.parameters(family, recipe, args.maps)
            for record in specializations(estimate, source, log_cap, not args.estimate_only):
                print(json.dumps(record), file=handle)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="generator")
    commands = parser.add_subparsers(dest="command", required=True)
    direct = commands.add_parser("boxes", help="generate specializations in parameter boxes")
    covers = commands.add_parser("quadratic", help="generate specializations on quadratic base changes")
    for command in (direct, covers):
        command.add_argument("family", type=Path, nargs="+")
        command.add_argument("--height", type=int)
        command.add_argument("--log_cap", type=float, help="maximum estimated log conductor cap")
        command.add_argument("--estimate_only", action="store_true", help="skip the computed cap")
        command.add_argument("--output", type=Path, help="write one JSON record per line")
    for option in ("numerators", "denominators"):
        direct.add_argument(f"--{option}", type=int, nargs=2, metavar=("FIRST", "LAST"))
    direct.add_argument("--box_target", type=float, help="log conductor target for box share estimates")
    direct.add_argument("--min_box_share", type=float, default=boxes.MIN_BOX_SHARE,
                        help="minimum predicted share of a box under the target, or 0 for every box")
    covers.add_argument("--maps", type=int)
    covers.add_argument("--chart_height", type=int)
    covers.add_argument("--chart_draws", type=int)

    cap = commands.add_parser("log_cap", help="calculate both conductor bounds for one specialization")
    cap.add_argument("family", type=Path)
    cap.add_argument("numerator", type=int)
    cap.add_argument("denominator", type=int)
    cap.add_argument("--geometry", choices=("point", "box"), default="point")
    args = parser.parse_args(argv)

    try:
        if args.command == "log_cap":
            a, b = args.numerator, args.denominator
            if b <= 0 or math.gcd(a, b) != 1:
                parser.error("Use a reduced fraction with positive denominator")
            family = Family.load(args.family)
            geometry = boxes.BoxGeometry(family) if args.geometry == "box" else None
            estimate = ConductorEstimate(family, geometry)
            A, B, disc = estimate.specialization(a, b)
            if not disc:
                parser.error("Singular specialization")
            print(json.dumps(curve_record(family, a, b, A, B, estimate(a, b, disc), args.geometry), indent=2))
        else:
            generate(args, parser)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
