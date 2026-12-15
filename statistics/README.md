# Statistics

The curve files contain 99 curves with 31 independent points and 6 curves with 32 independent points, which I found by running Mestre–Nagao-based searches on elliptic fibrations of various K3 surfaces. These include X2820, as well as K3 surfaces discovered by others, such as X1152.
- Rank 31 from [X2820](rank31_2820.json), [X1152](rank31_1152.json), and [other K3 surfaces](rank31_other.json).
- [Six curves of rank at least 32 from X2820](rank32_2820.json).

In `minimum_margin` I give for each curve the smallest margin by which it passed the gates on the Mestre–Nagao metric I adopt for my scans. The field `cutoff_of_minimum_margin` gives the prime cutoff where that margin occurs. The [margin plot](minimum_gate_margin.png) shows how this minimum stays relatively far from 0 even for large log conductor, suggesting that virtually all high rank specializations survive the gates, unless some strong dichotomy in the Mestre–Nagao sums occurs. On the other hand, the conductor distributions of the available rank 31 and especially rank 32 curves show an abrupt decay above log conductor 390. The [density plot](density_of_curves.png) suggests that specializations of a given high rank survive with certain nontrivial frequencies over the log conductor range they distribute in. I cannot currently rule out this being a selection artifact, but the only way I can conceive it arising as such is through an interplay with some murmuration-type phenomenon in the traces, strong enough to make most curves in the troughs of the density fail a Mestre–Nagao gate. The small number of curves could then explain the lack of survivors which only barely make one of the cuts. 

[Plot of the smallest margins](minimum_gate_margin.png)

[Density of curves](density_of_curves.png)

| Below log conductor cap | 390 | 400 | 410 | 420 |
| --- | ---: | ---: | ---: | ---: |
| Share of X2820 curves scanned | 100.0% | 99.8% | 99.0% | 89% |

Estimated from 30 random fibrations of X2820, by modelling how many curves lie below each cap and how many of them the first full scan covered.

This, together with the [margin](minimum_gate_margin.png) and [density](density_of_curves.png) plots, suggests that the number of specializations of a fixed high rank per log conductor interval peaks and then decreases.
