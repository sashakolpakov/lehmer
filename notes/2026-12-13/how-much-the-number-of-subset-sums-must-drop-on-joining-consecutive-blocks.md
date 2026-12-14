# How much the number of subset sums must drop on joining consecutive blocks

For $x\ne0$ modulo a prime $p$, write $Y_j(x)$ for the number of subset sums of $1,x,\ldots,x^{j-1}$, including zero. Put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$. For $C>0$ fixed take $k=\lfloor C\ln p/a\rfloor$. The ratio
```math
          R_{p,x}(C)=\frac{\ln Y_{ka}(x)}{k\ln Y_a(x)}
```
is at most one. The denominator is the log of the number of ways to choose one subtotal in each of $k$ consecutive blocks. Multiplying the successive subtotals by $1,x^a,\ldots,x^{(k-1)a}$ and adding gives the numerator's endpoint set.

**Finite problem.** Prove that there is an absolute $C$ such that at every sufficiently large prime and every $x$ of order at least $n$, one has $Y_{ka}(x)\le Y_a(x)^{k/2}$. This is equivalent to a uniform positive exponential rate at the original width $a$. One may replace $1/2$ by any fixed number strictly between zero and one. One may even allow an exceptional set of primes of relative density zero. The fixed fraction of the logarithm is essential here.

## The exact extremal ratio

For each nontorsion algebraic unit $z$ put $b(z)=\lim_j j^{-1}\ln Y_j(z)$, using equality of sums at the complex number. This limit is the infimum by concatenation, and $b(z)>0$: some conjugate has modulus greater than one and a fixed stride gives dissociated powers at that conjugate. Put $`b_{\rm supp}=\inf_z b(z)`$. For every fixed $C>0$,
```math
  \limsup_{p\to\infty}\ \max_{\mathop{\mathrm{ord}}_p x\ge n} R_{p,x}(C)
       =\min\{1,(C b_{\rm supp})^{-1}\}.                                      \tag{1}
```
At $`b_{\rm supp}=0`$ use the value one. For every strictly smaller target, a positive proportion of primes in **each sufficiently large dyad** has a multiplier exceeding that target. These witnesses can have order greater than $p^{1/3}$.

For the upper bound, if an eligible input has a short collision, its entire binary partition at width $a$ agrees with that at one nontorsion unit. With no collision $Y_a=2^a$. In both cases $`\ln Y_a\ge ab_{\rm supp}`$. The cap $Y_{ka}\le p$ and submultiplicativity prove the upper bound. At this width $`b_{\rm supp}>0`$ is equivalent to the uniform exponential bound, and also to a positive retained fraction for the weighted problem. [Exact short-width transfer and the weighted equivalence](a-prime-average-using-only-cardinalities-of-subset-sums.md#why-boundedness-is-sufficient)

For sharpness fix a unit $z$ of degree $d$, logarithmic measure $H$, and rate $b=b(z)$. On the primes splitting completely in its splitting field the short support at any scalar root agrees exactly with the native support eventually: each nonzero signed difference has norm at most $a^d e^{aH}<p$. At the longer width, for almost all primes in each dyad simultaneously at all reducing roots,
```math
        \ln Y_m(x)=\min\{\ln p,\ln Y_m(z)\}+O_z(\ln\ln X)
                 \qquad(m\le C\ln(2X)+1).                              \tag{2}
```
The implicit constant may depend on $C$. To see this, give equal weight to the distinct native endpoints and fix one binary representative for each. A pair of different endpoints can merge at at most $O_{z,C}(1)$ primes between $X$ and $2X$, since their difference has nonzero norm at most $m^d e^{mH}$. Each prime has at most $d$ possible roots. Averaging these extra coincidences over all distinct ordered pairs with the indicated weights, their total collision probability summed over all prime-root pairs is $O_{z,C}(1)$. Markov's inequality, followed by a union bound over $O_C(\ln X)$ lengths, makes the extra probability at most $(\ln X)^4/X$ outside $O_{z,C}(X/(\ln X)^3)$ primes. The original probability was $1/Y_m(z)$. Its reciprocal after reduction bounds $Y_m(x)$ from below by Cauchy–Schwarz. The upper bound is immediate. [Simultaneous support estimate, including power preimages](../../research/lehmer-mahler-measure/binary-sums-at-power-preimages-of-a-fixed-unit.md#exact-equalities-and-support-size-after-reduction)

The split primes have fixed positive density in every sufficiently large dyad. Among them, reductions of order $\le p^{1/3}$ cost only $o(X/\ln X)$ primes by multiplying the nonzero norms of $z^j-1$ through $(2X)^{1/3}$. Thus there are positive lower dyadic proportions at which $\ln Y_a/a\to b$ and $\ln Y_{ka}/\ln p\to\min(Cb,1)$. Their ratio tends to $\min(1,(Cb)^{-1})$. Taking $b$ arbitrarily close to $`b_{\rm supp}`$ proves (1) and its positive-proportion assertion. The same proof realizes the profile at all $C$ in any fixed compact subinterval of $(0,\infty)$ simultaneously, since (2) covers every relevant integer length.

## A test involving only a fixed number of ordinary sumsets

There is another formulation that uses just the two sets $A$ and $x^m A$ at each comparison. For primes outside a relative-density-zero set take $x$ of order at least $(\log_2p)^2$. It suffices, and is necessary, that there exist a fixed integer $J\ge1$ such that **at least one** of the widths $m=n,2n,\ldots,2^{J-1}n$ satisfies
```math
                  |A+x^m A|\le |A|^{3/2},\qquad A=S_m(x).
                                                                    \tag{3}
```
Here $S_m(x)$ is the set counted by $Y_m(x)$ and $A+x^mA=S_{2m}(x)$. If the uniform growth assertion holds, the published finite-field equivalence gives $Y_n(x)\ge p^\delta$ for some $\delta>0$ at these orders outside a density-zero set. At every odd prime its degree bound $\lfloor\log_2p\rfloor$ gives exactly $n$ sites. If (3) failed at every level, then $Y_{2^Jn}>p^{\delta(3/2)^J}$, impossible once $\delta(3/2)^J>1$. [Finite-field formulation, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

In the other direction take $`b_{\rm supp}=0`$. For each fixed $J$, choose a nontorsion unit with $0<b<(\ln2)/2^{J+1}$. At the positive proportions of primes from (2), all the indicated widths have native logarithmic growth rate $b+o(1)$, since even the longest tested width is below saturation. Thus $\ln Y_{2m}/\ln Y_m\to2$ simultaneously at every level. This violates (3). The same reasoning applies with any fixed exponent in $(1,2)$.

More quantitatively, success with a specified $J$ and exponent $q\in(1,2)$ forces $`b_{\rm supp}\ge (\ln2)/(q2^{J-1})`$. Indeed, at a fixed unit of rate $b$, put $v=2^j b/\ln 2$. Formula (2) gives the limiting log ratio $\min(2v,1)/\min(v,1)$. This exceeds $q$ exactly when $v<1/q$. Thus a source below the claimed bound fails at all $J$ levels on a positive proportion of primes in each sufficiently large dyad. At $q=3/2$, success at $J=3$ would force every nontorsion unit to have measure at least $2^{1/6}$, since $b(z)\le\ln M(z)$ by counting native sums in the embedding lattice.

For the positive real root $\lambda=1.176280818\ldots$ of $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$, the native rate is $b=\ln\lambda$ and $b/\ln2=0.2342325\ldots$. Thus at its good reducing primes the first three ratios tend respectively to $2$, $2$, and $1/(4\log_2\lambda)=1.0673\ldots$. In particular the first two comparisons can both fail for every fixed exponent below two. [Native rate at the degree-ten example](../../research/lehmer-mahler-measure/counting-multipliers-in-one-interval-of-binary-subset-sum-sizes.md#interpolating-between-native-support-sizes)

For a direct finite example, $p=100019$ and $x=73392$ give $n=17$, order $100018$, and $(Y_{17},Y_{34},Y_{68})=(2094,100019,100019)$. The first comparison fails since $100019^2>2094^3$; the second passes. To reproduce the counts start with $`S_0=\{0\}`$ and set $S_{j+1}=S_j\cup(S_j+x^j)$. The prime factors of $100018$ are $2,43,1163$. Each power $x^{100018/r}$ at these three primes $r$ differs from one.

## How many comparisons suffice unconditionally?

At **every** sufficiently large prime and every multiplier of order at least $n$, the first passing index $j\ge0$ for exponent $q\in(1,2)$ satisfies
```math
 j\ \le\ \frac{3}{\ln q}\big(\ln\ln n-\ln\ln\ln n\big)+O_q(1).        \tag{4}
```
Indeed, the unconditional finite dissociation estimate gives $\ln Y_n(x)\ge c n(\ln\ln n/\ln n)^3$ uniformly at this width and order. If the first $j$ comparisons all fail, then $q^j\ln Y_n(x)\le\ln p$ by iteration. Taking logarithms proves (4), including for the first passing index, which exists by this same argument. The bound still grows with $p$. [Finite dissociation bound at logarithmic width](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

One can alternatively fix $J$ and count the multipliers that fail at every level. Write $N_J(p)$ for their number among those of order at least $(\log_2 p)^2$. Fix $q\in(1,2)$ and put $\delta=q^{-J}$. Each such input has $Y_n(x)<p^\delta$, so some residue has fair binary probability greater than $p^{-\delta}$. The polynomial count for large binary atoms, with $p\to\infty$ first, gives for all sufficiently large fixed $J$
```math
 \limsup_{p\to\infty}\frac{\ln(1+N_J(p))\,\ln\ln p}{\ln p}
       \ll_q q^{-2J}\sqrt{\frac{\ln J}{J}}.                            \tag{5}
```
Omitting the final site to use the floor convention in that count can only increase the largest atom. This bounds the number of failures at each prime. It leaves open an $O(\ln p)$ bound for even one fixed $J$ outside a relative-density-zero set of primes. [Prime-by-prime count of large binary atoms, equation (2)](../../research/lehmer-mahler-measure/counting-polynomials-of-small-log-mahler-measure.md#consequence-for-the-number-of-slow-multipliers)

In particular an argument showing only that the addition map $A\times A\to A+x^mA$ has collisions cannot prove (3). The required saving in its image is a fixed power of $|A|$. Whether such a saving must occur at a bounded number of doublings remains open.
