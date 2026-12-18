#!/bin/sh
# Run every check in the repository from its root: sh check.sh
# Needs SageMath, with sage on the PATH.
set -e
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1

python3 -m extra.check_points

echo "Rank 16 fibrations and the rank 17 fibration of 1032: sections, height pairings, rank bounds"
sage -python -m fibrations.verify fibrations/*.jsonc extra/1032.jsonc

echo "K3 surfaces of the rank 16 fibrations: Neron-Severi lattice against the Shimura curves of quadratic_points/"
sage -python -m fibrations.shimura_check quadratic_points/*.json

echo "Checking the sections of the rank 19 and rank 20 curves over Q(t)"
cd 'over_Q(t)'
sage -python 19_over_Q_t.py
sage -python 20_over_Q_t.py
echo "Rank 19: construction of the family of degree 288 from the first fibration"
sage -python construct_288.py
echo "Rank 19: families of degrees 392 and 478 on the second fibration"
sage -python check_392_478.py
cd ..

echo "Verifying 21 independent sections and infinitely many specializations of rank at least 21"
cd rank_21
sage -python rank21.py
cd ..

echo "All checks passed."
