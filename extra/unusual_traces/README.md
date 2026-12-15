# Unusual Frobenius traces

These six curves have 30 known independent rational points, given in each `curve.json`. Curves 2 to 5 have root number 1. Their early scores resembled those of curves with rank 31 or even 32. The curves are numbered by log conductor cap.

| Curve | Log conductor cap | GRH bounds up to |
| --- | ---: | --- |
| [Curve 1](curve_1/curve.json) | 388.783 | 256B |
| [Curve 2](curve_2/curve.json) | 398.395 | 32B |
| [Curve 3](curve_3/curve.json) | 401.501 | 128B |
| [Curve 4](curve_4/curve.json) | 406.087 | 64B |
| [Curve 5](curve_5/curve.json) | 424.384 | 128B |
| [Curve 6](curve_6/curve.json) | 425.195 | 64B |

[`grh_bounds.json`](grh_bounds.json) gives the Weierstrass coefficients of each curve and its GRH upper bounds on analytic rank at the prime cutoffs `cutoffs`, computed with [the GRH code](../grh_bound/README.md).

Scores of Curves 1 to 6 against some leaderboard curves, for prime cutoffs up to 64B: [100M](plots/mestre_nagao_100M.png), [1B](plots/mestre_nagao_1B.png), [2B](plots/mestre_nagao_2B.png), [4B](plots/mestre_nagao_4B.png), [8B](plots/mestre_nagao_8B.png), [16B](plots/mestre_nagao_16B.png), [32B](plots/mestre_nagao_32B.png), [64B](plots/mestre_nagao_64B.png).

GRH upper bounds of [Curve 3 and leaderboard curve #3587 through 128B](plots/grh_curve3_3587_128B.png), and of [Curves 1 to 6 against rank 31 leaderboard curves](plots/grh_rank31_leaderboard.png).
