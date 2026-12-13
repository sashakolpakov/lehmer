# How the degree enters the binary width of an ideal generator

Let $1<\beta<\sqrt2$ be a Salem number of degree $d=2+2s$, with minimal polynomial $P$, and put $O=\mathbb Z[\beta]$, $K=\mathbb Q(\beta)$, $H=\log\beta$. For a nonzero integral invertible ideal $I$ of index $D$, one can choose $z\in I$ of the least possible norm among nonmonomial ordinary binary sums whose positive powers are all ordinary. Write $N_\beta$ for the threshold in the interval representation theorem with normalized real targets in $[\beta^{-1},1]$ and all neutral absolute values at most one. The minimizing norm $M$ and the ordinary width $n$ of one such minimizer satisfy, with absolute implied constants,
```math
    \log(M/D)\le \tfrac12 d\log d+O(d),\qquad
    n\le \frac{\log D}{H}+O(N_\beta)+\exp(O(d\log(2d))).
```
The order may be nonmaximal. At degree $d\le\sqrt{\log m}$ the last term is $m^{o(1)}$. The digit-representation threshold $N_\beta$ still depends on the source. [Exact minimum for the prescribed ideal](which-ordinary-salem-sums-have-ordinary-binary-powers.md#realizing-prescribed-ideals-with-the-least-extra-norm)

## The narrow ideal class

The exact minimum is $D m([I]^{-1})$, where $m(c)$ is the smallest integral invertible ideal norm in the narrow ideal class $c$. In the Minkowski embedding, $I$ has covolume $D2^{-s}\sqrt{|\Delta|}$ with $`\Delta=\mathop{\mathrm{disc}}(P)`$. The usual symmetric convex body with the sum of the two real absolute values and twice the sum of the complex moduli bounded gives a nonzero $x\in I$ with
```math
       |N x|/D\le (4/\pi)^s(d!/d^d)\sqrt{|\Delta|}.
```
The proof uses only this lattice covolume and the arithmetic-geometric mean inequality for the norm. Multiply $x$ as needed by $-1$ and $\beta-1$. Their real sign vectors generate all four sign patterns. The multiplier stays in $O$ and has absolute norm at most $|P(1)|$, a positive integer. This produces totally positive $x'\in I$. Then $(x')I^{-1}$ is integral, is in the inverse narrow class and has norm $|N x'|/D$. The Salem conjugates give $|P(1)|\le2^{d-2}(\beta-1)^2/\beta$. Mahler's discriminant bound gives $|\Delta|\le d^d\beta^{2d-2}$. These estimates prove the first inequality and also $1/H\le\exp(O(d))$. [Minkowski's bound and convex body proof](https://www.math.ucla.edu/~sharifi/notes/algnum-ch04.html) · [Mahler's discriminant inequality](https://ems.press/books/dms/252/4993)

## Simultaneous balancing by totally positive units

Use one log absolute value at each real place and complex pair with weights $w_j=1$ or $2$, respectively. In their weighted sum-zero hyperplane $V$, the logarithms of totally positive units of $O$ have covering radius
```math
                        R\le \exp(O(d\log(2d)))
```
in the maximum-coordinate norm. Here is a direct geometry-of-numbers bound.

First use the maximal order $\mathcal O$. For every $v\in V$, Minkowski's convex-body theorem applied to the product of intervals and discs of radii $A e^{v_j}$ supplies $0\ne x\in\mathcal O$. We may choose a common $A\ge2$ with $A^d=X\le\exp(O(d\log(2d)))$ because the covolume of $\mathcal O$ is at most $2^{-s}\sqrt{|\Delta|}$. The upper bounds give $|Nx|\le X$, and $|Nx|\ge1$ bounds every $\log|\sigma_j x|-v_j$ in absolute value by $E=d\log A$. The possible principal ideals $(x)$ number at most $Q=\lceil X^2\zeta(2)^d\rceil$, by summing $X^2/(N\mathfrak a)^2$ over integral ideals of $\mathcal O$ and using the Euler products.

Use the coordinates other than the expanding place as free coordinates in $V$; the expanding coordinate is determined by their weighted negative sum. On each of these free-coordinate axes sample the integer multiples $0,1,\ldots,Q$ of a step $L=8d(E+1)$. Two sampled elements have the same maximal-order ideal. Their quotient is a unit whose vector in the free coordinates is $kL e_i+e$ for some $1\le k\le Q$ and $`\|e\|_\infty\le 2E`$, ordering the indices so that $k$ is positive. The columns so obtained are linearly independent by strict diagonal dominance. Their full-coordinate maximum norms are at most $d(QL+2E)$, so their span over the integers has a fundamental parallelepiped of maximum radius at most $d^2(QL+2E)$.

Write $J=[\mathcal O:O]$ and $\mathfrak f$ for the conductor. If $J=1$ the unit groups coincide. Otherwise reduction gives an injection from $\mathcal O^\times/O^\times$ into $(\mathcal O/\mathfrak f)^\times/(O/\mathfrak f)^\times$. Indeed a maximal-order unit whose residue and inverse residue are represented in $O$ belongs to $O^\times$. The quotient of the cardinalities of the two rings is $J$. The proportion of units in the finite commutative ring $O/\mathfrak f$ is the product of $1-1/|k|$ over its residue fields $k$, by the Chinese remainder theorem for finite local rings. Over each rational prime $p$ there are at most $d$ such fields since $O/pO$ has dimension $d$ over $\mathbb F_p$. Only primes dividing $J$ occur because $J\mathcal O\subseteq\mathfrak f$. Consequently
```math
    [\mathcal O^\times:O^\times]
       \le J\prod_{p\mid J}(1-1/p)^{-d}
       \le J(1+\log_2 J)^d\le\exp(O(d\log(2d))).
```
In the middle bound the $`i`$th distinct prime is at least $i+1$, and $J^2\le|\Delta|$. Raise the independent maximal-order units to this index and square to get totally positive order units. Their parallelepiped proves the claimed covering radius even at primes dividing the conductor.

Apply the radius bound to a totally positive generator of the minimizing ideal, of norm $M$. Move its log readings to within $R$ of internal target $-B$ at every internal place and expanding target $\log M+(d-1)B$, with
```math
                  B=R+2+H(N_\beta+3)/(d-2).
```
For the resulting generator $z$ each internal absolute value is less than one. The product of its two real readings has logarithm at least $\log M+(d-2)(B-R)$ by the norm identity. Thus $z$ and every positive power clear the interval criterion in the cited construction. The top exponent for $z$ is at most $\lceil (\log M+(d-1)B+R)/H\rceil$. Insert the class and radius bounds and $1/H\le\exp(O(d))$ to get the claimed ordinary width.
