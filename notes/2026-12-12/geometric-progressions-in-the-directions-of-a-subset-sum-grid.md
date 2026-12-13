# Geometric progressions in the directions of a subset-sum grid

Take a prime $p$, put $m=\lfloor(\log_2p)/2\rfloor$ and let $B=2\lceil e^{m^{3/4}}/2\rceil$. For $y\in\mathbb F_p^\times$ of odd order greater than $p^{1/3}$, form the following sets and retain the indicated size window.

```math
 S=\left\{\sum_{i=0}^{m-1}a_i y^i: 0\le a_i\le B,\ a_i\in\mathbb Z\right\},
 \qquad V=\log|S|\in[0.18m,0.20m],\qquad D=S-S,\qquad
 R=\{a/b:a,b\in D,\ ab\ne0\}.
```

These are the nonzero finite slopes between pairs of points of the grid $S\times S$. A slope $r$ is missing precisely when every element of $S+rS$ has a unique representation, for $r\ne0$.

**Finite-field criterion.** Lehmer's conjecture is equivalent to the existence of an absolute $C$ and a density-one set of primes on which every such $R$ has the following property. Every geometric progression of **distinct** elements contained in $R$, with any initial element and any common ratio, has at most $C\log p$ terms. If Lehmer fails, then for every fixed $C$, a positive fraction of primes in each sufficiently large dyadic interval has a violating grid. The fraction may depend on $C$.

There is also a graph on $R$ with the prescribed step $y$. Join a slope $r$ to $yr$ whenever both belong to $R$. Let $M_y$ be the number of vertices in its longest component and let $T_y$ be the first positive $j$ for which $y^j$ is missing. Outside $O(X^{0.81})$ primes in each sufficiently large dyad $[X,2X)$ with $X$ a power of two, the same algebraic unit $u$ that models $S$ satisfies

```math
 T_y H=V+O(E),\qquad M_y H=2V+O(E),\qquad
 H=\log M(u)>0,\qquad E=(d+1)^2\log(2m),\quad d=[\mathbb Q(u):\mathbb Q].
```

Here $M(u)$ denotes Mahler measure. The error is $O(m^{1/2}\log(2m))$ uniformly. In particular the component containing 1 attains the leading term of the longest length. The hypotheses use only the cardinality of the digit block and the order of $y$.

## Small differences and their ratios

Use the exact reduction and volume estimates for this cap. They give a nontorsion algebraic unit $u$, a ring map from $\mathbb Z[u]$ sending $u$ to $y$, and a bijection by reduction from the native digit block $S_u$ onto $S$. They give $d=O(m^{1/4})$ and $V=d\log B+mH+O(E)$, in particular $H=O(1)$. [Native reduction and volume estimates](a-fixed-power-expansion-test-on-macroscopic-subset-sums.md#the-loss-and-the-degree-at-an-individual-prime)

For each embedding $\sigma$ put $Q_\sigma=Bm\max(1,|\sigma u|)^{m-1}$. Every element of $D_u=S_u-S_u$ has modulus at most $Q_\sigma$ there. Set

```math
 L=\sum_\sigma\log Q_\sigma=d\log(Bm)+(m-1)H=V+O(E).
```

Each $r\in R$ lifts to a ratio $a/b$ of nonzero native differences with nonzero reductions. Write $H_K(t)=[K:\mathbb Q]h(t)$ for relative logarithmic Weil height in $K=\mathbb Q(u)$. The projective height formula gives $H_K(a/b)\le L$. Indeed the archimedean contribution to the height of $(a:b)$ is at most $L$ and the finite-place contributions are nonpositive since $a,b$ are integral. In particular $H_K(u)=H$. We use $H_K(vw)\le H_K(v)+H_K(w)$, invariance under inversion and $H_K(v^k)=|k|H_K(v)$.

The ratio lift is unique. A nonzero algebraic integer that reduces to zero has absolute norm divisible by $p$, by the annihilating characteristic polynomial of multiplication. A cross difference $ab'-a'b$ has norm of absolute value at most $2^d e^{2L}<p$. This also proves that adjacent slopes $r,yr$ lift to $t,ut$, since the cross difference with the extra factor $u$ has norm at most $2^d e^{2L+H}<p$.

More generally, whenever four slopes satisfy $r_1r_2=r_3r_4$, cross multiplication compares products of four native differences. Their difference has absolute norm at most $2^d e^{4L}<p$, because $4V\le0.80m$ whereas $\log p\ge 2m\log 2$. The product identity therefore holds for their lifts. All these conclusions hold simultaneously for all slopes at a retained mark.

## The first missing power and the longest path

For $j\ge0$ the native set $S_u+u^j S_u$ lies in the embedding box with radii $2Q_\sigma\max(1,|\sigma u|^j)$. Partition each real or imaginary coordinate into intervals of length $1/4$. A cell contains at most one native value, because the norm of any nonzero integral difference is a nonzero integer. Counting cells, with each complex place contributing two real dimensions, yields

```math
 \log|S_u+u^jS_u|\le L+jH+C_0d
```

for an absolute $C_0$. If the right side is less than $2V$, the $|S|^2$ ordered pairs have a repeated sum. The bijection on the first block preserves the distinction between the two pairs after reduction. Hence $y^j\in R$. Inversion gives the corresponding negative exponents.

For an upper bound, the graph cannot contain a cycle. Its unique lifted slopes would satisfy $t=u^k t$ after traversing a positive number of edges, contrary to nontorsion. Any directed path of $k$ edges has lifts $t,ut,\ldots,u^kt$. Its endpoints have heights at most $L$, so $kH\le2L$. The path that starts at 1 also satisfies $kH\le L$, since its final lift is $u^k$. Thus $T_y$ exists and

```math
 2V-L-C_0d\le T_yH\le L+H.
```

The $2T_y-1$ exponents between $-(T_y-1)$ and $T_y-1$ give distinct vertices of one component. A repetition would give a cycle in the occupied interval. Using $M_y\le1+2L/H$ proves both estimates.

For the killed nearest-neighbor walk on these slopes the Dirichlet Laplacian is $I-A/2$, where $A$ is the adjacency matrix. On a path of $k$ vertices its bottom eigenvalue is $1-\cos(\pi/(k+1))$, from the sine eigenvectors with zero values at the two exterior neighbors. Thus the graph has

```math
 \lambda_1=1-\cos\frac{\pi}{M_y+1}
 =\frac{\pi^2H^2}{8V^2}\left(1+O(E/m)\right).
```

A uniform lower bound $\lambda_1\ge c/(\log p)^2$ on a density-one set of primes is another equivalent criterion, by the realization argument below.

## Arbitrary common ratios

Let $r_0,\ldots,r_k$ be distinct terms of a geometric progression in $R$, with $k\ge1$. The identities $r_{i-1}r_{i+1}=r_i^2$ lift by the four-factor estimate. Hence the native ratios are $t,tw,\ldots,tw^k$ with $w\in K^\times$. Comparing endpoints gives $kH_K(w)\le 2L$.

If $w$ is a root of unity of order $q$, then $q\le2d^2$ because $\varphi(q)\le d$ and $\varphi(q)^2\ge q/2$ by the prime-power formula. Distinctness gives $k+1\le q$. Otherwise $`H_K(w)\ge H_*`$, where $`H_*`$ is the infimum of log Mahler measures of nontorsion algebraic units. For a nonunit the primitive minimal polynomial has leading or constant coefficient of absolute value at least two, so its Mahler measure is at least two. For comparison $`H_*\le\log((1+\sqrt5)/2)<\log2`$ by the golden ratio. This proves the claimed upper bound for every common ratio if $`H_*>0`$.

Unconditionally, applying Dobrowolski's estimate to a nontorsion integral unit $w$ gives, for all sufficiently large retained primes,

```math
 k+1\ll (\log p)\left(\frac{\log\log p}{\log\log\log p}\right)^3 .
```

Indeed the degree of $w$ is at most $d=O(m^{1/4})$, and its relative height dominates the log Mahler measure of its minimal polynomial. Degrees below an absolute constant are covered by bounded-degree finiteness. The torsion and nonunit bounds above fit within the same estimate. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

For the converse, the macroscopic digit-block construction gives, for every $\epsilon>0$, marks of the indicated size and order with $`H\le H_*+\epsilon`$ on a positive fraction of the primes in every sufficiently large dyad. Here one may use its adjacent-block upper bound and its individual native volume formula on the retained primes. Removing the exceptional $O(X^{0.81})$ primes preserves a positive fraction. The progression through 1 from the preceding section has $(2V+O(E))/H$ terms. If $`H_*=0`$, choosing $\epsilon$ small gives more than $C\log p$ terms for any fixed $C$. [Realization in every dyad](a-fixed-power-expansion-test-on-macroscopic-subset-sums.md#realizing-a-prescribed-interior-size)

In the rational example $`S=\{0,\ldots,256\}`$ at $p=1000003$, the nonzero slope set has 79,790 elements. For step 2 the first missing exponent is 9 and the longest component has 17 vertices, from $2^{-8}$ through $2^8$. These counts follow by enumeration. The length also follows because consecutive slopes lift to rational numbers with numerator and denominator of absolute value at most 256, and each step increases the 2-adic valuation by one. This example checks the path convention independently of the digit-block hypotheses.

The unresolved combinatorial estimate is an absolute logarithmic upper bound for the length of a progression in these specific grids of directions. The path and height estimates above determine that length for the distinguished step in terms of its individual $H$.
