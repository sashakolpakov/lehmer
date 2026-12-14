# The first passing doubling at every prime and on prime dyads

Put $n=\lceil\log_2p\rceil$ at a prime $p$, and let $Y_m(x)$ count binary subset sums of the first $m$ powers of $x\in\mathbb F_p^\times$. Fix $1<q<2$. Let $j_q(p,x)$ be the first $j\ge0$ such that at $m=2^j n$ one has $Y_{2m}(x)\le Y_m(x)^q$. Uniformly at every sufficiently large prime and **every** nonzero multiplier,

```math
 j_q(p,x)\le
 \max\left\{\frac{\ln\ln n}{\ln q},
   \frac{3}{\ln2}\big(\ln\ln n-\ln\ln\ln n\big)\right\}+O_q(1).
                                                               \tag{1}
```

On a relative-density-one set of primes, still simultaneously for all $x$,

```math
 j_q(p,x)\le \frac{3}{\ln2}\big(\ln\ln n-\ln\ln\ln n\big)+O_q(1).
                                                               \tag{2}
```

For $q=3/2$, (1) replaces the earlier all-prime coefficient $3/\ln(3/2)$ by $3/\ln2$. The proof compares actual binary endpoints with a characteristic-zero source only up to a length whose signed norms fit below the prime. The comparison at the next dyadic width then uses monotonicity. [Previous index bound and fixed-doubling question](how-much-the-number-of-subset-sums-must-drop-on-joining-consecutive-blocks.md#how-many-comparisons-suffice-unconditionally)

## Dilating a finite box in an abelian group

For any fixed list $v_1,\ldots,v_b$ in an abelian group write $`A_s=\sum_{i=1}^b\{0,v_i,\ldots,sv_i\}`$. For all integers $1\le s\le t$,

```math
              |A_t|\le |A_s|^{\gamma},\qquad
              \gamma=\frac{\ln(t+1)}{\ln(s+1)}.                       \tag{3}
```

The ordinary coordinate basis gives equality. To prove the estimate, keep the lexicographically first representative for each image in each box, and denote their set at scale $s$ by $F$. For a retained representative $v$ at scale $t$, every word of the product $\prod_i I(v_i)$ belongs to $F$, where $I(u)=[0,s]\cap[u-(t-s),u]$ denotes an integer interval. Otherwise replacing its word $w$ by an earlier word $w'$ with the same image would replace $v=w+(v-w)$ by the earlier word $w'+(v-w)$ inside the $t$-box.

For any $F\subseteq[0,s]^b$ the number of $v\in[0,t]^b$ with $\prod_i I(v_i)\subseteq F$ is at most $|F|^\gamma$. To see this, slice at the final coordinate, and write $a_i$ for the sizes of the $s+1$ slices. Induction bounds the count by $\sum_{u=0}^t\min_{i\in I(u)} a_i^\gamma$. For a proper $B\subset[0,s]$ at most $|B|$ of the intervals $I(u)$ lie in $B$, since the complement of those eligible $u$ is $B^c+[0,t-s]$ and has size at least $|B^c|+t-s$. For $B=[0,s]$ all $t+1$ intervals lie in $B$. Integrating this count over the superlevel sets of $a_i^\gamma$ bounds the last sum by

```math
       \sum_i a_i^\gamma+(t-s)\min_i a_i^\gamma
                    \le \Big(\sum_i a_i\Big)^\gamma.
```

For the last inequality the difference $(\sum a_i)^\gamma-\sum a_i^\gamma$ is nondecreasing in each argument, and setting every argument to their common minimum gives equality. The zero-dimensional starting case is immediate. This proves (3) and extends the binary-face argument to arbitrary lower and upper digit ranges. [Binary-face estimate](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md)

In particular let $r$ be the least positive integer with $`x^r\in\{1,-1\}`$. On each residue class modulo $r$, signs of repeated copies only translate the integer digit interval. For $L=\lfloor m/r\rfloor\ge1$, comparison with the lower and upper uniform boxes at the $r$ sites and (3) give

```math
           \frac{\ln Y_{2m}(x)}{\ln Y_m(x)}
                   \le\frac{\ln(2L+3)}{\ln(L+1)}.                    \tag{4}
```

Thus every width $m\ge C_qr$ passes. For $q=3/2$ one can take $C_q=4$, since $(2L+3)^2\le(L+1)^3$ for integers $L\ge4$. This also applies when the ordinary order is twice the signed period.

## The all-prime bound

If $j$ tests in a row have failed starting at $n$, then $q^j\ln Y_n\le\ln p$. In particular $\ln Y_n\gg_q n/\ln n$ suffices for the first entry in (1). Choose $\eta>0$ so small that $(1-\eta)^2>1/q$. Set $u=\lfloor c n/\ln n\rfloor$ for a sufficiently small constant $c=c(q)>0$. If the first $u$ powers have distinct binary subset sums, then $\ln Y_n\ge u\ln2$.

Otherwise normalize a nonzero signed collision polynomial of degree less than $u$ to have unit leading and constant coefficients. Take an irreducible monic factor $f$ vanishing at $x$ modulo $p$, with degree $d<u$. Its logarithmic Mahler measure $H$ satisfies $H\le(\ln u)/2$ by the circle mean-square bound. If $f=\Phi_h$, then $\varphi(h)=d$, $h\le2d^2$, and $h/\varphi(h)\ll\ln\ln(3h)$. In particular $h\ll u\ln\ln n=o(n)$. The order of $x$ divides $h$, so (4) gives a pass already at the original width for all sufficiently large $p$. [Rosser and Schoenfeld, Theorem 15](https://doi.org/10.1215/ijm/1255631807)

Suppose now $H>0$ and take any complex root $z$ of $f$. Every signed polynomial $D$ of degree less than $m$ with $D(z)\ne0$ has nonzero integer resultant of absolute value at most $m^d e^{mH}$. Consequently $Y_m(x)=Y_m(z)$ whenever $d\ln m+mH<\ln p$. For every $m$, the native lower bound is $\ln Y_m(z)\ge m I(H)$, with $I$ increasing and $I(H)/H\to1$ as $H\downarrow0$. Also

```math
  H\gg (\ln\ln n/\ln n)^3
```

uniformly for nontorsion units of degree at most $n$. This follows from Dobrowolski's degree bound for large degree and the fixed positive minimum in bounded degree. [Native atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md) · [Dobrowolski's bound](https://www.mathnet.ru/eng/mzm1729)

Fix $h_0>0$ with $I(H)\ge(1-\eta)H$ on $0<H\le h_0$. In this range choose $m=\lfloor(1-\eta)\ln p/H\rfloor$. Then $m\ll n(\ln n/\ln\ln n)^3$, so $\ln m\le(1+o(1))\ln n$. Choose $c$ small enough that $d\ln m\le(\eta/2)\ln p$. Exact transfer gives

```math
   \ln Y_m(x)\ge (1-\eta)^2\ln p-O_q(1)>\frac{\ln p}{q}.
```

The first tested width at least $m$ therefore passes by $Y_{2m'}\le p$ at that tested width $m'$. Its index is at most the second entry of (1) plus a constant.

If $H>h_0$, use $`m=\min\{n,\lfloor(1-\eta)\ln p/H\rfloor\}`$. Exact transfer still holds, $I(H)\ge I(h_0)>0$, and $m\gg_q n/\ln n$ because $H\le(\ln u)/2$. This gives the first entry of (1).

## The transition at all reductions of a small-measure source

Let $p\to\infty$, and for each prime take any reducing scalar root $x$ of a monic irreducible nontorsion unit polynomial, with degree $d$ and logarithmic measure $H$. If $H\to0$ and $d\ln(n/H)=o(n)$, then on every fixed compact subinterval of $0<t<\infty$, uniformly in $t$,

```math
       \frac{\ln Y_{\lfloor t\ln p/H\rfloor}(x)}{\ln p}
                     =\min(t,1)+o(1).                                 \tag{5}
```

Indeed write $M=\ln p/H$ and choose $\eta\to0$ slowly enough that $d\ln(2M)<\eta\ln p$. At all widths $k\le(1-2\eta)M$ exact transfer gives $\ln Y_k(x)\ge kI(H)$. At larger widths retain that prefix. The native conjugate-box count gives $\ln Y_k(x)\le kH+d\ln(6k)$, and the prime field caps the count at $p$. Together with $I(H)/H\to1$ these bounds give (5) without excluding any primes. [Conjugate-box count](../../research/lehmer-mahler-measure/the-mean-small-binary-support-count-at-boyds-limit-point.md#a-uniform-binary-bound-and-its-prime-mean)

For a fixed source with native binary support rate equal to $H$, the same comparison gives the stronger additive estimate

```math
       \ln Y_k(x)=\min(kH,\ln p)+O_{z,C}(\ln\ln p)
                     \qquad(1\le k\le C\ln p)
```

at every scalar reduction. In this case $\ln Y_k(z)\ge kH$ at every width by subadditivity. The signed norms transfer the prefix of length $\lfloor(\ln p-2d\ln\ln p)/H\rfloor$, and the same box count gives the upper bound. A Salem number $1<z\le2$ has this rate: the two inverse branches of the binary expansion cover an interval at its real expanding conjugate, which gives $Y_k(z)\ge z^k$, and the box count gives the other rate inequality.

## A density-one bound for every exponent

On the dyad $X<p\le2X$ let $n_0=\lceil\log_2 X\rceil$ and $u=\lfloor\epsilon n_0\rfloor$, with $\epsilon=\epsilon(q)>0$ small. At any mark where the first $u$ sites have distinct sums, $\ln Y_n\ge u\ln2$, so a bounded number of comparisons suffices. Otherwise some factor of one of at most $3^u$ signed words of width $u$ vanishes at the mark. List all their normalized monic irreducible factors, omitting monomials and the zero word. The list has at most $u3^u=X^{\gamma+o(1)}$ entries where $\gamma=\epsilon\log_2 3<1-1/q$. A cyclotomic entry has order $O(n\ln\ln n)$ by the previous argument; (4) gives a pass by that scale times a constant depending on $q$.

For the other entries take $M=\lceil K n_0(\ln n_0/\ln\ln n_0)^3\rceil$ with $K$ a large absolute constant. The degree bound and monotonicity of $I$ give $\ln Y_M(z)>2\ln(2X)$ at every such entry. For each entry choose one binary word for each distinct native sum and give those representatives equal weights. Different endpoints collide at a reducing root only at primes dividing a nonzero norm of absolute value at most $M^u e^{M(\ln u)/2}$. Thus the number of affected primes in the dyad per ordered pair is at most a power of $\ln X$, uniformly in the list. Summing its weight over the at most $u$ scalar roots per prime and then over all distinct ordered pairs gives total extra collision probability at most a power of $\ln X$ for each entry.

Take $B$ with $1/q<B<1-\gamma$. Markov's inequality discards at most $X^{B+\gamma+o(1)}$ primes in the dyad so that at every remaining prime, every listed entry and every reducing root have extra collision probability at most $X^{-B}$. At such a mark Cauchy–Schwarz gives

```math
            Y_M(x)\ge [Y_M(z)^{-1}+X^{-B}]^{-1}>p^{1/q}.
```

The list and the width were fixed before taking the prime average. On dyads $X=2^k$ these omissions together have relative density zero. The first tested width reaching $M$ has the index asserted in (2). This proves the result while leaving open a bound independent of $p$.
