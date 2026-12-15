# Rank 16 fibrations

Each file gives a rank 16 elliptic fibration $y^2=x^3+A(t)x+B(t)$ on the K3 surface described in the corresponding [quadratic point file](../quadratic_points/README.md), together with 16 independent sections over $\mathbb{Q}(t)$, their height pairing, and a seventeenth independent section over $\mathbb{Q}(\sqrt{d})(t)$, where $d$ is specified in `section_over_quadratic_field`.

- [`verify.py`](verify.py) checks the sections and their height pairing, and bounds the rank by reduction modulo a prime.
- [`shimura_check.py`](shimura_check.py) checks that the K3 surface corresponds to a point of the Shimura curve indicated in its quadratic-point file.

Both run from [`check.sh`](../check.sh).
