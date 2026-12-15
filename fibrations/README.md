# Rank 16 fibrations

Each file gives a rank 16 elliptic fibration y^2 = x^3 + A(t)x + B(t) on the K3 surface of the [quadratic-point file](../quadratic_points/README.md) with the same name: 16 sections over Q(t), their height pairing, and one more section over Q(sqrt(radicand))(t) `section_over_quadratic_field`.

- [`verify.py`](verify.py) checks the sections and their height pairing, and bounds the rank by reduction modulo a prime.
- [`shimura_check.py`](shimura_check.py) checks that the K3 surface corresponds to a point of the Shimura curve indicated in its quadratic-point file.

Both run from [`check.sh`](../check.sh).
