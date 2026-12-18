# The winning-degree partition coefficient at the square of a winning width

Let $P$ range over minimal polynomials of nontorsion algebraic units. Write $P^{[m]}$ for the monic polynomial whose roots are the $`m`$th powers of the roots of $P$, counted with multiplicity. At width $m$, minimize $`2^{\deg P}\|P^{[m]}\|_1`$, where the norm sums the absolute coefficients. Denote the minimum by $G_m$ and the least winning degree by $d_m$. Define

```math
B_N=[q^N]\prod_{m\ge1}(1-q^m)^{-d_m}.
```

**Square-index bound.** If any winner at width $M$ has degree $d$, then for all sufficiently large $d$, with an absolute constant,

```math
\ln B_{M^2}\ \ge\ M\big(\ln d-2\ln\ln d-O(1)\big).                 \tag{1}
```

Thus a large winning degree forces a large coefficient at an index determined by the width alone. Under persistence of the degree-ten benchmark, $\ln B_{M^2}/M\to A$, where $A=2\pi\sqrt{10/6}$. A high-degree winner produces a separation from the same eta comparison even before the square, as quantified below. [Earlier partition coefficient bounds and the benchmark asymptotic](../2026-12-16/the-growth-order-of-the-winning-degree-partition-coefficients.md)

## Winning degrees just beyond the given width

Fix a winner $P$ at $M$. Put $H=\ln\mathcal M(P)$ for its log Mahler measure, $c=\ln2$, and $`E_m=\ln\|P^{[m]}\|_1-mH`$. The score of a degree-$`e`$ candidate with log measure $J$ lies between $\exp(mJ+ce)$ and $\exp(mJ+2ce)$. The degree-ten benchmark of measure $\tau$ therefore gives $MH+cd\le M\ln\tau+20c$. In particular $M\gg d$ and $H\le\ln\tau<\ln2$ for large $d$.

At $m>M$, take a least-degree winner of degree $D=d_m$ and log measure $J$. Testing it at $M$ gives $MH+cd\le MJ+2cD$. Testing $P$ at $m$ gives $mJ+cD\le mH+cd+E_m$. Eliminating $J-H$ gives

```math
(2m/M-1)cD\ \ge\ (m/M-1)cd-E_m.                                    \tag{2}
```

Set $z=1/\ln d$. Use the interval of integers $(1+2z)M\le m\le(1+3z)M$, whose length in sites is $W=zM+O(1)$. For $L=\ln(2d)$ the uniform interval estimate at stride one gives

```math
\left(\frac1W\sum_m(E_m/d)^2\right)^{1/2}
   \ll (L/d)^{1/3}+L/\sqrt W=o(z).
```

The last estimate is uniform because $M\gg d$. It follows that at least $W/2$ sites have $E_m\le czd$ for all sufficiently large $d$. At each such site (2) gives $d_m\ge zd/(1+6z)$. [Uniform mean-square estimate, equation (3)](the-cusp-profile-of-the-original-first-drop-product.md#mean-square-of-powers-of-the-conjugates-on-an-arbitrary-interval)

Reserve the first $d_{20,m}$ colors at each size, where $d_{20,m}$ is the least winning degree with the candidates restricted to degree at most 20. This is possible at every size. If an unrestricted least-degree winner has degree at most 20 it also realizes the restricted minimum, and otherwise $d_m>20\ge d_{20,m}$. Each of the selected interval sites now has at least a constant times $zd$ extra colors. Altogether there are $T\gg z^2Md$ distinct extra colored parts, each of weight at most $(1+3z)M$.

Choose any $K=\lfloor M/(1+3z)\rfloor$ distinct parts from these $T$ and fill to $M^2$ using ones of one reserved color. The set of extra colored parts recovers the choice. Hence $B_{M^2}\ge\binom TK\ge(T/K)^K$. Here $T/K\gg d/(\ln d)^2$. Replacing $K$ by $M$ in the resulting logarithmic lower bound costs $O(M)$, which proves (1).

## Separation from the eta comparison before the square

Write $B_N^{(20)}$ for the partition coefficient formed from the reserved colors alone. The restricted degrees equal ten from width 4096 onward. The corresponding product is the ten-color partition product times a fixed finite rational factor. Its coefficients satisfy $\ln B_N^{(20)}=(A+o(1))\sqrt N$, and equal the unrestricted coefficients under benchmark persistence. [Restricted degrees and the finite correction](../2026-12-17/the-exact-modular-approximation-error-for-the-winning-degree-partition-product.md) · [Square-root coefficient asymptotic](../2026-12-16/the-growth-order-of-the-winning-degree-partition-coefficients.md#the-exact-square-root-constant)

Fix $v>0$ and put $N=\lfloor vM^2/(\ln d)^2\rfloor$. Uniformly along any sequence of winners with $d\to\infty$,

```math
\liminf\frac{\ln B_N}{\sqrt N}
  \ \ge\ \max_{0\le u\le1}\{A\sqrt{1-u}+u\sqrt v\}
  =\begin{cases}
     A,& v\le A^2/4,
     \\ \sqrt v+A^2/(4\sqrt v),&v>A^2/4.
    \end{cases}                                                       \tag{3}
```

To prove (3), fix $0<u\le1$ and choose $K=\lfloor uN/((1+3z)M)\rfloor$ extra parts, all distinct. Their total weight is at most $uN$. Each choice leaves room for every reserved-color partition of $\lfloor(1-u)N\rfloor$, padded to the required weight with a reserved color of ones. After recovering the extra parts, the padding count is determined by their total weight. This gives $B_N\ge\binom TK B_{\lfloor(1-u)N\rfloor}^{(20)}$, with $B_0^{(20)}=1$. Now $K\sim uvM/(\ln d)^2$ tends to infinity and $T/K\gg_{u,v}d$. Thus $K\ln(T/K)\ge(u\sqrt v-o(1))\sqrt N$. The reserved partitions contribute $(A\sqrt{1-u}+o(1))\sqrt N$ to the log bound. At $u=0$ keep only the reserved partitions. Maximizing the resulting lower bound gives (3).

In particular, for each fixed $v>5\pi^2/3$, at this $N$ the unrestricted coefficient exceeds its degree-20 comparison by a factor at least $\exp(c_v\sqrt N)$ for some $c_v>0$ once $d$ is sufficiently large. The first scale at which this separation occurs may be smaller.

At a first omitted width one can use the degree of any winner there in (1) and (3). More generally, an independent bound $\ln B_{M^2}=O(M)$ along any unbounded sequence of widths would force bounded winning degrees on that sequence by (1). Since $\ln G_M/M$ tends to the infimum of the log measures, finite choice of nontorsion unit polynomials at bounded degree and bounded measure would then give an attaining unit and a positive gap. The required upper estimate, and the existence of a first drop, remain open.
