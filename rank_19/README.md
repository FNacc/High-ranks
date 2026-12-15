# Elliptic surfaces of rank 19

[19_over_Q_t.json](19_over_Q_t.json) gives three equations $y^2=x^3+A(t)x+B(t)$ and 19 sections for each. Coefficients are in ascending order of powers of $t$. Each section is listed by its $x$-coordinate $X/Z^2$, as the pair $(X,Z)$; its $y$-coordinate $Y/Z^3$ is determined up to sign by $Y^2=X^3+AXZ^4+BZ^6$. Run `python3 verify.py` from this directory to check the sections and their independence.

The first known rank 19 elliptic curve over Q(t) was communicated to Andrej Dujella by an anonymous contributor, with no details on its origin [Dujella]. It turns out to arise from an elliptic fibration on a one parameter family $X_t$ of K3 surfaces of determinant 552. The same holds for those I list here (for different fibrations). More precisely, the three examples arise from two elliptic fibrations $y^2=x^3+A(t,z)x+B(t,z)$ of $X_t$, each with 15 sections, where $z$ is the coordinate on the base. The [first fibration](fibration_1.json), with a fibre of type $I_3$, gives one example, and the [second](fibration_2.json), with a fibre of type $IV$, gives the other two. Substituting a rational function $z=f(t)$ for the fibre gives an elliptic curve over $\mathbf{Q}(t)$ with these 15 sections. For the three substitutions in [families.py](families.py), some bisections of the fibration also split into pairs of sections, which give four more independent sections. The three surfaces are named by the degree of their $j$-invariant in $t$: 288 from the first fibration, 392 and 478 from the second.

[families.py](families.py) also loads the three surfaces and their sections in Sage. From this directory:

- `sage -python construct_288.py` recovers the substitution for $j$ degree 288 from the relations in [relations_288.json](relations_288.json) and checks the resulting family.
- `sage -python check_392_478.py` checks the substitutions for $j$ degrees 392 and 478 on the second fibration.
- `sage -python search.py` repeats the modular search for the substitutions on the selected bisections.

[Dujella]: https://dujella.github.io/tors/generic.html
