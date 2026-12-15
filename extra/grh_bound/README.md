# GRH bounds

[`grh_bound.py`](grh_bound.py) computes an upper bound, under GRH, for the analytic rank of an elliptic curve over Q, using the traces $a_p$ for primes below a cutoff $B$. It applies the explicit formula [Mestre] to

$$K(\gamma) = \Big(\sum_{i=2}^{20} c_i \frac{\sin(a_i L\gamma/2)}{L\gamma/2}\Big)^2, \qquad a_i = \frac{i}{20},\quad L = \log B,\quad \sum_i a_i c_i = 1,$$

so $K \geq 0$, $K(0) = 1$ and the sum of $K$ over the zeros bounds the analytic rank, as in Bober, *Conditionally bounding analytic ranks of elliptic curves*, ANTS X (2013). The $c_i$ are optimized for each curve and cutoff. The conductor is replaced by the conductor cap of the [generator](../../generator/README.md). Prime sums are computed with directed rounding and the final sum with Arb balls, and the bound is rounded up to nine decimals.

- [`grh_bound.py`](grh_bound.py): conductor cap, traces, prime sums, one bound per cutoff.
- [`kernel.py`](kernel.py): the explicit formula for $K$ and the choice of the $c_i$.
- [`directed_weights.py`](directed_weights.py): prime sums with directed rounding.
- [`make_bins.py`](make_bins.py): writes `interval_bins.npz`, used by `directed_weights.py`.
- [`traces.c`](traces.c): $a_p$ for all primes in a range, with PARI.

Build the bins and the trace program once, from this folder (PARI comes with SageMath):

```sh
sage -python make_bins.py
SAGE_LOCAL=$(sage -c "import os; print(os.environ['SAGE_LOCAL'])")
gcc -O3 -I"$SAGE_LOCAL/include" traces.c -L"$SAGE_LOCAL/lib" -Wl,-rpath,"$SAGE_LOCAL/lib" -lpari -o traces
```

Then give a file with `Weierstrass_coefficients` and cutoffs up to $256 \cdot 10^9$. This gives the first bound of Curve 2 in [`grh_bounds.json`](../unusual_traces/grh_bounds.json), `34.976131030`, in about ten minutes on one core:

```sh
sage -python grh_bound.py ../unusual_traces/curve_2/curve.json 250000000
```

`--output FILE` saves the coefficients and the exact endpoints of each bound; `--workers N` computes the traces in $N$ processes.

[Mestre]: https://www.numdam.org/item/CM_1986__58_2_209_0/
