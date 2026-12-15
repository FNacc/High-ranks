# Generator

[`fibration_generator.py`](fibration_generator.py) takes a rank 16 fibration and generates other rank 16 fibrations on the same K3 surface by 2-neighbor construction, discarding those isomorphic to one already found. The modules in [`neighbors/`](neighbors/) build the neighbor fibrations and recover their sections and height pairings. The outputs can be passed to the [verifier](../fibrations/verify.py) or used as new inputs.

[The conductor code](conductor.py) provides two quantities.

- `box_estimated_log_conductor_cap` and `point_estimated_log_conductor_cap` are the estimates used to select parameters. Each subtracts the residue class estimates of conductor savings from a log discriminant bound: the box generator takes the bound from the geometry of the parameter box, the quadratic generator the log discriminant at the parameter itself. `log_cap` takes either with `--geometry box` or `--geometry point` (the default).
- `log_conductor_cap` is the logarithm of the computed conductor cap `conductor_cap`. It uses the minimal model, exact local conductor exponents at 2 and 3, and bounds on the exponents at the remaining factors of the minimal discriminant.

[`boxes.py`](boxes.py) generates rational specializations in parameter boxes. The box generator subdivides each height shell on a grid with up to 512 divisions per axis. It uses the linear factors of the discriminant at the corners and the prime power savings of the conductor to estimate the share of parameters below the box conductor target. The target defaults to `--log_cap` and can be set separately with `--box_target`. The default minimum share is 0.001. Use `--min_box_share 0` to visit every box in the requested rectangle.

[`quadratic.py`](quadratic.py) generates specializations on quadratic base changes that add an independent section. [The cover code](covers.py) constructs the extra section, parametrizes the cover, and generates parameters in residue classes. The quadratic generator samples: on each cover it draws a fixed number of charts (280 by default, `--chart_draws`).

The defaults are height $2^{26}-1$ and estimated log conductor cap 415 for the box generator, and height $2^{31}-1$ and estimated log conductor cap 430 for the quadratic generator. Either generator accepts model files or directories and writes one JSON record per specialization. Run the examples from the root of the repository.

```sh
sage -python -m generator.boxes fibrations/2820.jsonc --height 10
sage -python -m generator.quadratic fibrations/2820.jsonc --maps 1 --chart_height 4
sage -python -m generator log_cap fibrations/2820.jsonc 907 121 --geometry box
sage -python -m generator.fibration_generator fibrations/2820.jsonc new_fibrations --limit 2
```
