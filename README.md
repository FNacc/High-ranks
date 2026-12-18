This repository collects the most relevant constructions and algorithms arising from my search for high rank elliptic curves as specializations of elliptic fibrations of K3 surfaces.

The directory [`quadratic_points/`](quadratic_points/README.md) lists some K3 surfaces corresponding to quadratic points on Shimura moduli curves. [`fibrations/`](fibrations/) gives equations and sections for a rank 16 fibration on each, together with one more section over a quadratic field. [`generator/`](generator/README.md) takes any rank 16 fibration of a K3 surface and generates other nonisomorphic rank 16 fibrations and their specializations.

In [over_Q(t)] I give an elliptic curve over Q(t) with 20 independent rational sections. I also list three elliptic surfaces of rank 19 over Q(t), which I obtained after one such surface was discovered [Dujella] by an anonymous contributor on 14/12/2026.

In [Rank 21] I give an elliptic curve over the function field of a genus one curve of positive rank over Q, together with 21 independent rational sections and a verification script.

[statistics] lists the curves of rank at least 31 which I have found and some related statistics. I will update it soon with an analysis and discussion of what these seem to suggest in terms of the distribution of curves with extremely high rank.

In [Extra] I list some other potentially relevant data, such as curves whose Mestre–Nagao sums suggest unusually high ranks to very large prime depth.

Run `sh check.sh` from the root of the repository for the full suite. It needs SageMath (tested with version 10.1) and Python 3 and takes about two minutes.

To check only the rational points in [statistics] and [Unusual traces](extra/unusual_traces/README.md), run `python3 -m extra.check_points`. The [verifier](extra/check_points.py) checks the curve equations and proves independence on each curve by reduction modulo primes. It also accepts individual JSON files.

[over_Q(t)]: over_Q%28t%29/
[Rank 21]: rank_21/
[statistics]: statistics/README.md
[Extra]: extra/README.md
[Dujella]: https://dujella.github.io/tors/generic.html
