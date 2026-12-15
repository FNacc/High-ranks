"""Sample specialization parameters on quadratic covers and discard duplicates.

On each cover the generator draws a fixed number of charts (chart_draws, 280 by default).
"""

from itertools import islice
from random import Random
import sys

from .covers import parameters as chart_parameters, quadratic_maps


DEFAULTS = {
    "height": (1 << 31) - 1,
    "log_cap": 430,
    "chart_draws": 280,
    "chart_height": 320,
    "chart_coefficient_bound": 10**10,
}


def parameters(family, recipe, maps):
    """Yield (a, b, cover id), without repeats within a cover."""
    rng = Random(491729)
    width = recipe["height"] + 1
    for cover in islice(quadratic_maps(family), maps):
        seen = set()
        for a, b in chart_parameters(cover, recipe, rng):
            key = a * width + b
            if key not in seen:
                seen.add(key)
                yield a, b, cover["id"]


if __name__ == "__main__":
    from .__main__ import main

    main(["quadratic", *sys.argv[1:]])
