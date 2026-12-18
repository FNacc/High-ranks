This directory gives equations and sections for some elliptic curves of rank 19 and 20 over Q(t).

## Rank 19

The first known rank 19 elliptic curve over Q(t) was communicated to Andrej Dujella by an anonymous contributor, with no details on its origin [Dujella]. It turns out to arise from an elliptic fibration on a one parameter family $X_t$ of K3 surfaces of determinant 552. The same holds for those I list here (for different fibrations). More precisely, the three examples arise from two elliptic fibrations $y^2=x^3+A(t,z)x+B(t,z)$ of $X_t$, each with 15 sections, where $z$ is the coordinate on the base. The [first fibration](fibration_1.json), with a fibre of type $I_3$, gives one example, and the [second](fibration_2.json), with a fibre of type $IV$, gives the other two. Setting $z=f(t)$ for a rational function $f$ gives an elliptic curve over $\mathbf{Q}(t)$ with these 15 sections. For the three substitutions in [families.py](families.py), some bisections of the fibration also split into pairs of sections, which give four more independent sections. The three surfaces are named by the degree of their $j$-invariant in $t$: 288 from the first fibration, 392 and 478 from the second.

[19_over_Q_t.py](19_over_Q_t.py) gives three equations $y^2=x^3+A(t)x+B(t)$ and 19 sections for each. Run `sage 19_over_Q_t.py` to check the sections and their independence.

## Rank 20

[20_over_Q_t.py](20_over_Q_t.py) gives an elliptic curve $y^2=x^3+A(t)x+B(t)$ with 20 independent rational sections. Run `sage 20_over_Q_t.py` to check the sections and their independence.

[Dujella]: https://dujella.github.io/tors/generic.html
