# What near-translations of the ordinary prime clusters force

Let $n=\lfloor\log_2p\rfloor$, $a_i=y^i$ in $\mathbb F_p^\times$, and $A=S_n(y)$. Suppose $p>4n$ and no difference in $A-A$ has circle distance strictly between $n$ and $T$, with $T>2n$. Endpoints at distance at most $n$ form equivalence classes, each contained in an integer arc of length at most $n$; distinct classes are at distance at least $T$. These facts follow from the triangle inequality. All classes below are restrictions of this one relation. [The first-gap criterion](the-first-integer-gap-between-ordinary-subset-sums-in-the-prime-circle.md)

Fix any set $J$ of original sites and let $S$ be its binary sums. Write $m$ for its number of occupied classes. For each class intersected with $S$ take the smallest positively oriented integer arc containing the intersection, with span $R_C\le n$ and left endpoint $a_C$. Define $V(S)=\sum_C(R_C+1)$.

## The graph of one unused step

For an unused site of value $t$, let $m'$ count the classes of $S'=S\cup(S+t)$ and put $b=m'-m$. Translation by $t$ sends each old class into one class of $S'$, and two different old classes have different translated images. Draw $C\to D$ on the $m$ old classes if $C+t$ enters the old class $D$. Every vertex has indegree and outdegree at most one. The number of edges is $2m-m'$, so there are exactly $b$ directed paths (counting isolated vertices), together with any cycles.

For every cycle of length $l$, its contribution to $V(S')-V(S)$ is at least $|lt|_p$. These lower bounds add over disjoint cycles. Indeed, on an edge $C\to D$ write $s_C$ for the signed displacement of $a_C+t$ from $a_D$ in their common short arc. The hull of the two old intervals in that arc has span

```math
R_D+(-s_C)_++(s_C+R_C-R_D)_+.
```

On a cycle, if $D_0=\sum_C s_C$, the sum of the two positive-part terms is at least $(-D_0)_++(D_0)_+=|D_0|$. The old spans telescope and $D_0\equiv lt\pmod p$. The remaining old classes each survive inside their own new class; newly occupied classes cost positive span plus one.

If $m'=m$, the graph is a permutation. In fact it is a cyclic rotation in the circular order of the classes, because translation preserves the order of their shifted points and each translated point lies in its distinct matched class. Summing the preceding bound over cycles gives

```math
|mt|_p\le V(S')-V(S).
```

Consequently a run of $L\ge2$ successive added powers $t_j=y^{k+j}$ with constant cluster count $m$ has signed integer residues $u_j=[m t_j]_p\ne0$ satisfying $\sum_{j<L}|u_j|\le nm$. If $2(nm)^2<p$, the congruences $u_j u_{j+2}\equiv u_{j+1}^2\pmod p$ are equalities in $\mathbb Z$. Writing the reduced rational ratio $a/b=u_1/u_0$ with $b>0$ then gives

```math
y\equiv a/b\pmod p,\qquad
u_j=c a^j b^{L-1-j},\qquad
\max(|a|,b)^{L-1}\le nm.
```

The integer $c\ne0$ exists by coprimality of $a,b$. In particular if $y\ne\pm1$ this gives $L\le1+\log_2(nm)$. The same conclusions apply when other sites were included before the run.

## Several steps on the same original sites

For $r$ different unused sites of values $t_1,\ldots,t_r$, draw the partial translation graph of each on the same $m$ vertices. Write $b_j$ for its path count. If $T>nm$ and

```math
\prod_{j=1}^r b_j < m^{r-1},
```

then the combined graph contains a cycle of length at most $m$ with a nonzero signed generator-count vector $h\in\mathbb Z^r$. A cycle may traverse a directed edge backwards. In particular

```math
0<\|h\|_1\le m,\qquad \left|\sum_j h_j t_j\right|_p\le nm.                 \tag{1}
```

To prove this, assume that every simple cycle has total generator-count vector zero, including loops and length-two cycles using different edges. In each connected component give a vertex address in $\mathbb Z^r$ by summing signed coordinate steps from a fixed root; this is independent of the path. Distinct vertices have distinct addresses in a component. Indeed a simple connecting path of length at most $m-1$ between vertices with the same address has endpoint displacement at most $n(m-1)$, by summing the edge errors. This contradicts their separation. Translate the address sets of the components to make them disjoint. Each color-$`j`$ path lies on one line parallel to the $`j`$th coordinate, so the number of values of the projection deleting coordinate $j$ is at most $b_j$. For a uniform address $X$ the entropy chain rule gives $\sum_j H(X_{-j})\ge(r-1)H(X)$: expand each subtuple in a fixed order and observe that conditioning on fewer earlier coordinates increases each term. This proves $\prod_j b_j\ge m^{r-1}$. In the contrary case a simple cycle with nonzero count exists and telescoping its edge errors proves (1).

A second bound controls each coefficient separately even when $T\le nm$. Fix nonnegative integers $L_j$ with $\sum_j L_j b_j<m$ and write $\theta=1-\sum_j L_j b_j/m$. If

```math
\theta\prod_j(2L_j+1)>m,
```

then the graph gives $h\ne0$ with $|h_j|\le2L_j$ and $|\sum_jh_j t_j|_p\le 2n\sum_jL_j$. For each vector in this box use the walk which traverses its coordinates in increasing order. A uniform starting vertex fails at any prescribed step on at most $b_j$ of the original $m$ starts, since each preceding partial map is injective and at most $b_j$ vertices miss the next edge in either orientation. With probability at least $\theta$ the walk succeeds. Some start has more than $m$ successful vectors; two end at the same vertex. Subtract their vectors and telescope the edge errors.

## The integer coefficients also inherit an annular gap

Write $s_j=V(S\cup(S+t_j))-V(S)-b_j$. For any integer vector $h$ define

```math
B=\sum_j |h_j|b_j,\qquad D=\sum_jh_jt_j,\qquad
E=\min\left(n\lVert h\rVert_1,\frac{\sum_j |h_j|s_j}{m-B}\right).
```

Whenever $B<m$, then

```math
                         |D|_p\le E \quad\hbox{or}\quad |D|_p\ge T-E.   \tag{2}
```

In particular the same gap test constrains integer multiples of the selected original powers well beyond one use per site if their path counts and span increments are small.

Take midpoints of the short cluster arcs, allowing half-integer positions in the circle of length $p$. On a matched edge $C\to D'$ let $e$ be the signed displacement of the translated midpoint of $C$ from the midpoint of $D'$. Both intervals fit in the same arc of length at most $n$. Their union has span at least $(R_C+R_{D'})/2+|e|$ by taking the right endpoint from the rightmost center and the left endpoint from the other center. The same bound after adding one holds with $R+1$ in place of $R$. Count both the unshifted and shifted copies of the old classes with weight $(R_C+1)/2$ apiece. Each matched pair is paid for with an additional $|e|$. The $2b_j$ unmatched copies each supply at least another $1/2$ from their individual full span plus one. Consequently $s_j\ge \sum_{\rm matched}|e|\ge0$.

Fix an order for a walk realizing $h$ in $\lVert h\rVert_1$ signed steps. At least $m-B$ starting classes survive every edge. At each step their current classes are distinct, so total absolute drift at that step is at most the corresponding $s_j$, also when traversed backwards. Some successful path therefore has total absolute drift at most $\sum_j|h_j|s_j/(m-B)$. It is also at most $n\lVert h\rVert_1$ on every successful path. Its endpoint displacement differs from $D$ on the circle by at most $E$. If the path closes, the displacement is zero. Otherwise it is at least $T$: the occupied short arcs are disjoint, and in either direction the gap from the endpoint of one arc to the beginning of the next is at least $T$, since these endpoints are original sums. This proves (2).

Completing the partial injections arbitrarily to permutations on the $m$ classes changes at most $B$ trajectories for this word. In particular, two words with the same generator-count vector, combined lengths $L$ and combined missing-edge budget $B'$, give the same permutation value on at least $m-B'$ starts whenever $nL<T$. At every start where both paths are genuine their endpoint displacement is at most $nL$. This proves the claim by separation. Thus the finite permutations approximately commute with an explicit error on the actual original cluster set.

On the density-one slow sequences for which the clusters are exactly native values modulo $\mathbb Z$ at a marked nontorsion unit $\alpha$, every graph cycle gives the stronger exact statement $\sum_j h_j\alpha^{i_j}\in\mathbb Z$. Indeed each edge congruence holds in the additive group $\mathbb Z[\alpha]/\mathbb Z$; it telescopes there without a length condition. A cycle in a single color $i_j>0$ is impossible, since it would make $\alpha^{i_j}$ a rational algebraic unit and hence $\pm1$. The simultaneous path-count inequality thus applies to all rationally independent directions modulo the rationals, with no size condition on $m$ in that native model. The integer congruences (1) have bounded integer coefficients; a signed hit at the required radius for every eligible multiplier remains open.

Under the same native hypothesis, (2) detects integer relations by a test at the single actual prime. Whenever $B<m$ and $\lVert h\rVert_1+E<T$,

```math
\sum_j h_j\alpha^{i_j}\in\mathbb Z
\quad\Longleftrightarrow\quad
\left|\sum_j h_j y^{i_j}\right|_p\lt T-E .
```

Indeed a modular displacement strictly below $T-E$ forces the low-drift genuine path in the proof of (2) to close. Conversely, a native integer value $u$ satisfies $|u|\le\lVert h\rVert_1$ by taking a conjugate of $\alpha$ of modulus at most one, which exists because it is a unit. Reduction gives the claimed strict inequality. Thus coefficients may exceed one while the small-value branch has cutoff $\lVert h\rVert_1$ and the separating width is supplied by the original binary clusters.
