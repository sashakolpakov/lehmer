# Short prefixes with large digits and arbitrary dilations

## Where the full binary count is reached

Let $p>2^{N-1}$ be an odd prime and $x$ of order at least $N$ modulo $p$. Put

~~~math
 N=tm,\quad L=\ln(2t),\quad Z=(t/L)^{1/4},\quad X=mZL,\quad P=\ln p,
       \qquad A_v=\sum_{i=0}^{v-1}\{0,x^i\}.
~~~

Take integers $m\ge2$ and $t$ sufficiently large. Suppose the first $m$ powers have distinct readings for digits $0,\ldots,m^4$, and suppose

~~~math
                          \ln|A_N|\le K X                            \tag{1}
~~~

for fixed $K\ge1$. This is within a constant factor of the [single-length lower bound](a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width). Existence of such inputs for unbounded $t$ is open. All constants below can depend on $K$.

Let $S_v(h)=\ln |hA_v|$ for integer $h\ge1$, with $1\le v\le N$, and write $u=\ln(h+1)$. We prove

~~~math
 \boxed{\begin{aligned}
    S_v(h)&\gg_K\min\{v u,\ mZ\sqrt{L u}\}
                                  &&(1\le h\le t),
    \\ S_v(h)&\asymp_K\min\{X+m u,\ P\}
                                  &&(h\ge t,\ m Z\le v\le N).
 \end{aligned}}                                                       \tag{2}
~~~

For $h=t$ this gives $S_v(t)\asymp_K\min(v L,X)$ at **every** length. The first length where $S_v(t)$ reaches a sufficiently small fixed fraction of the full binary log count is thus comparable to $mZ$. The full list has length $m Z^4 L$.

In both lines the lower bound also holds for

~~~math
                     \ln |y_1 A_v+\cdots+y_h A_v|
~~~

with arbitrary nonzero $y_i\in\mathbb F_p$, even with repetitions. In particular taking the minimum over all dilations gives the same order as the digit count. At $h=t$ and $v\le mZ$ this guarantees $\exp(c_K v\ln t)$ sums. The proof of this transfer works for any list of binary weights.

## The lattice minimum at a large price

At width $w$ write $\Lambda_w$ for the ordinary prime relation lattice on the powers and use

~~~math
       B_w(a)=\min_{M\subseteq\Lambda_w}
             \{\ln\det M+a(w-\mathrm{rank}\,M)\}
~~~

with Euclidean covolume in the span. Take greatest rank in ties and write $r_w(a)$ for the minimizing codimension. We need the following estimate with no rate assumption, for $a=\ln(h/40)$ larger than an absolute positive constant,

~~~math
                            B_w(a)\le 2 S_w(h).                        \tag{3}
~~~

Indeed for a minimizer $M$ let $E$ have orthonormal rows spanning its orthogonal complement, $r=r_w(a)$, $J=E\Lambda_w$. The [torus fiber argument for (5)](adding-arbitrary-dilates-of-the-same-power-list.md#the-cost-of-the-array-at-the-desired-digit-cap), using just one row, gives

~~~math
             S_w(h)\ge\ln\det M+\ln\mathrm{vol}(E[-h/4,h/4]^w\bmod J).
~~~

For $r=0$ this suffices. Otherwise the columns $e_i$ of $E$ have norm at most one. The zonotope $`E\prod_i[-e^a\|e_i\|,e^a\|e_i\|]`$ lies in the projected cube and in the ball of radius $e^a\sqrt r$. Its volume is at least $(2e^a)^r$ by Hadamard and Cauchy–Binet on the maximal minors of $E$. The Gaussian of scale $e^a$ integrates over it to at least $(2e^a)^r e^{-\pi r}$. The Gaussian sum on any translate of $J$ is at most $\exp(O(r))$ since $e^{-a}J$ is weakly stable by minimality, using [the stable lattice Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). Periodizing gives log volume at least $ar-O(r)$. Since $B_w(a)\ge ar$, taking $a$ sufficiently large proves (3).

## Equal codimensions at the two widths

Throughout this section $h\le t$. For bounded $h$ the [binary bound (5)](two-separated-lengths-cannot-both-have-small-binary-counts.md#binary-subsets-in-short-intervals) gives the first line of (2). Otherwise use (3) with $a\asymp u$, $a\ge\ln\sqrt2$ and $u\le L+1$.

Write $G_N$ for the [common lift at binary price](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree). By (1) and the matching lower bound, $\ln(N/S_N(1))\asymp L$. We have

~~~math
               \deg G_N\ll_K X/L,\qquad t_{2N}(G_N)\ll_K X,
~~~

where $t_w$ denotes log volume of fitting shifts. Thus $B_w(a)\ll_K X=o(P)$ for $N\le w\le2N$ by testing those shifts. By [the minimizing span properties](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), these codimensions are positive, nonincreasing and $o(N)$. At some consecutive equality $W,W+1$ the optimizer at $W$ consists of the fitting multiples of a primitive polynomial $G$ with nonzero constant term. Here all optimizers of cost below $P$ are saturated in the ambient integer lattice by primitivity in the prime kernel and its prime index.

By nesting in both price and width, $G\mid G_N$ and $G(x)=0\bmod p$. Choose its monic sign. Its endpoints are units. The number $f$ of nontorsion roots of $G$ with multiplicities satisfies

~~~math
                         f\asymp_K m .                               \tag{4}
~~~

Indeed it contains a marked factor of $G_N$ of degree $\gg m$ by the [digit-box argument](a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width). The reverse bound is [the total nontorsion estimate (1)](a-three-sevenths-bound-for-binary-prefixes.md#two-consequences-for-subset-sums) for $G_N$ since $X(X/N)^{1/3}/L=m$.

Suppose the first line of (2) fails along a sequence with $t\to\infty$. Write $S=S_v(h)$, so

~~~math
                      S=o(v u),\qquad S=o(m Z\sqrt{L u}).
~~~

In particular $v\to\infty$ since $S\ge u$ for $h\le t<p$. By (3) and monotonicity in width, $B_w(a)\le2S=o(P)$ throughout $[v/2,v]$. As before the positive codimensions are nonincreasing and at most $2S/a=o(v)$. At some consecutive equality in this range we have the primitive polynomial $F$ with nonzero endpoints, at the first width $w$ of the pair. Then

~~~math
    G\mid F,\qquad D=\deg F\le2S/a=o(v),\qquad
    t_w(F)\le2S,\qquad T_F=\sum_{F(z)=0}\mathrm{mult}_z(F)^2\ll S .
~~~

The divisibility follows from padding into the long optimizer at the **same** price. The last bound follows from [the quadratic multiplicity inequality (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots). There is no need for $F$ to be monic.

Apply [the two-width bound (1)](a-two-width-bound-from-all-the-nontorsion-roots.md#the-inequality) at widths $w,W$ with budgets $2S,C_K X$. The logarithm of the inverse long rate is comparable to $L$, and $2S=o(w L)$. The parameter $U$ there is comparable to $Z$ by (4). We obtain

~~~math
                  \min\{Z,Z^2m/D\}\ll_K\sqrt{S/m}+S/(mL).
~~~

The left side is $\gg_K Z\sqrt{u/L}$ since $D\ll S/u=o(mZ\sqrt{L/u})$. The right side is $o(Z\sqrt{u/L})$, using $Z/L^2\to\infty$ and $u\gg1$. This contradiction proves the first line of (2).

## Digit caps above the number of blocks

The [full-width upper bound and lattice trial (5)–(6)](the-digit-count-at-every-scale-after-a-small-consecutive-block-count.md#the-upper-bound-for-the-whole-range) give

~~~math
          S_v(h)\le S_N(h)\ll_K X+m u,\qquad B_N(b)\ll_K X+m b
                        \quad(b>0).
~~~

The bounds $`S_v(h)\le\min\{v u,P\}`$ are immediate. For a small enough $c_K>0$ and all $0<b\le c_K P/m$ we have $B_N(b)\le P/2$. Hence $r_N(b)\gg m$ by [the rank implication (4)](a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#when-the-lattice-rank-can-change) and the marked degree bound. At fixed price, once the minimizing span is nonzero, the codimension cannot increase with width. Thus $r_v(b)\ge\min(v,r_N(b))\gg m$ for $v\ge m$. The minimum has right derivative $r_v(b)$ in price. Integrate and use monotonicity beyond this price to get $`B_v(a)\gg_K\min\{ma,P\}`$.

For $h\ge t$, (3) now gives $S_v(h)\gg_K\min(m u,P)$, and the first line of (2) at $h=t$ gives $S_v(h)\gg_K\min(v L,X)$. For $v\ge mZ$ these bounds prove the second line. For $m\le v<mZ$ we retain both lower bounds, which do not determine the precise growth for $u\gg L$.

## Arbitrary multipliers

For any list of weights in $\mathbb F_p$ write $A$ for its binary subset sums and $\mu$ for its fair-bit distribution. Parseval and Hölder on the characters give, for nonzero $y_1,\ldots,y_h$,

~~~math
   \Pr(Y=Y')=\frac1p\sum_{\xi}\prod_{j=1}^h|\widehat\mu(y_j\xi)|^2
            \le\frac1p\sum_\xi|\widehat\mu(\xi)|^{2h},
~~~

where $Y$ has the sum distribution of the independent scaled readings and $Y'$ is an independent copy. The last quantity is the collision probability of the sum of $h$ independent unscaled readings. Its largest atom is at most $|hA|^{-1/96}$ by [the binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) on the repeated list. The collision probability is at most that largest atom. By Cauchy–Schwarz on the support we get

~~~math
                     |y_1 A+\cdots+y_h A|\ge |hA|^{1/96}.
~~~

Taking all $y_i=1$ gives the reverse bound for the minimum over multipliers, with exponent one. The largest atom in the arbitrary sum is also at most $|hA|^{-1/192}$ by the square root of the collision bound.
