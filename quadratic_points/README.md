# Quadratic points on Shimura curves

Each file is named by the Néron–Severi determinant of its K3 and gives:

- `Shimura_curve`: the transcendental lattice $T$ of the K3 [Dolgachev, §3], [Alexeev and Engel, §4], generators of the discriminant group, equations and the curve as an Atkin–Lehner quotient [Elkies, §2] when possible.
- `quotient`: the quotient by an involution, the corresponding rational point on it, and the map from the Shimura curve.

Each involution is induced by an isometry of the Picard lattice attached to the Shimura curve. In the [corresponding elliptic fibration](../fibrations/README.md), this isometry fixes 18 of the 19 generators individually, namely the classes of a fibre, the zero section and the 16 sections defined over $\mathbb{Q}(t)$. It sends the class of the seventeenth section to the class of its Galois conjugate.

[Dolgachev, §3]: https://arxiv.org/pdf/alg-geom/9502005#page=9
[Alexeev and Engel, §4]: https://arxiv.org/html/2505.22557v2#S4
[Elkies, §2]: https://arxiv.org/pdf/0802.1301#page=7
