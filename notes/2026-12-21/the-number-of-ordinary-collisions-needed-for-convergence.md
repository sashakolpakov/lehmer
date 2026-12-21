# The number of ordinary collisions needed for convergence

## A series of rational coefficients

Fix integers $k\ge2$ and $r\ge1$. For every $j\ge1$ put $n=kj$. Take the set $\mathcal P_n$ of $n$-bit primes and sum over the nonzero residues $x$ with

~~~math
                       \sqrt p<\mathop{\mathrm{ord}}_p(x)\le (p-1)/2 .
~~~

Compute two probabilities with independent fair bits, including identical pairs. In each experiment $f,g$ are independent binary polynomials of the stated length, with positions starting at zero.

~~~math
     \begin{aligned}
        U&=\Pr\{f(x)=g(x)\text{ at length }j\},
        \\ W&=\Pr\{(T-x)^k\mid f-g\bmod p\text{ at length }kj\}.
     \end{aligned}
~~~

Define

~~~math
       a_{k,r}(j)=\frac1{|\mathcal P_{kj}|}
                          \sum_{p\in\mathcal P_{kj}}\ \sum_x\frac{U^r}{W},
       \qquad
       F_{k,r}(z)=\sum_{j\ge1}a_{k,r}(j)z^j .                          \tag{1}
~~~

The inner sum is unnormalized. Each coefficient uses only finite counts. The ratio is also the expected number of trials through the first long collision if the trial sequence starts only upon observing $r$ independent ordinary short collisions and otherwise costs zero.

**Theorem.** For all sufficiently large $k$ let $\eta_k=(1+\ln\ln\ln k)/\ln k$.

* Unconditionally, when $r\ge k^2(1+C\eta_k)$ for a sufficiently large absolute $C$, the series and every derivative converge absolutely at one.
* Under uniform exponential growth, for some $C_1$ depending on the growth constant, the radius is greater than one whenever $k$ is sufficiently large and $r\ge C_1 k$.
* Under failure, for **each fixed** $k\ge2$ and each $1\le r<k^2$ the coefficients grow at least exponentially at every sufficiently large $j$. In particular the radius is strictly less than one.

Thus the positive gap is equivalent to

~~~math
       \boxed{\displaystyle
             \exists k\ge2:\quad
                      F_{k,k^2-1}\text{ has radius at least one}.}     \tag{2}
~~~

Even $\liminf_{j\to\infty} a_{k,k^2-1}(j)^{1/j}\le1$ for one fixed $k$ suffices. One can use just powers of two for both indices $k,j$. The test (2) is open. The unconditional upper estimate has a relative error tending to zero in the required number of collisions. Its additive error still grows.

## The upper estimate for the sum

Put $a=-\ln U$, $w=-\ln W$ and $t=a/j$. Identical pairs give $w\le n\ln2$. If $t>2/k$ and $r\ge k^2$, even summing over $2^n$ possible multipliers for a prime costs at most

~~~math
                      \exp\big(-(2-2\ln 2)n\big).
~~~

For $t\le2/k$ the [shorter width comparison (3)](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#localizing-a-strict-collision-deficit) and the ordinary estimate there give

~~~math
                         w\le k^2(1+C_2\eta_k)a .                     \tag{3}
~~~

Indeed for the polynomial supplied at length $j$, with log measure $H=O(t)$ and excess $X$, we have $jH+X\le(1+O(\eta_k))a$ and degree $O(X/\ln(1/t))$. The long width $kj$ is exactly the allowed endpoint. Choose $C>C_2+1$ so each ratio in this range is at most $\exp(-k^2\eta_k a)$.

Let $V$ be the ordinary collision probability at length $n$. We have $V\ge U^k$ by splitting into consecutive blocks, and the largest atom is at least $V$. Sort the multipliers by $s/2<t\le s$, starting with $s=2/k$ and halving. For any such class the [count of slow multipliers (1)](../2026-12-18/counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md) bounds the sum of the ratios by

~~~math
     \exp\big(C_3 n s^{9/4}(\ln(1/s))^{1/4}-k\eta_k n s/2\big)
                    \le \exp(-k\eta_k n s/4)
~~~

for large $k$, uniformly in $s$. The [prime cycle bound (2)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#statements-for-a-prime-cycle) and [degree estimate (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) give $t\gg(\ln\ln j/\ln j)^3$ at large $j$, since the short collision probability is at most the short peak. For fixed $k$ only $O(\ln\ln j)$ classes occur and the sum decays faster than any negative power of $j$, uniformly over the primes. This proves the unconditional assertion.

Under growth the full log support is at least $c n$ for some fixed $c>0$ and every sufficiently large admissible input. The product of $k$ short support sizes bounds the full count from above, so the [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $a\ge cj/96$. Thus the entire sum per prime is at most $\exp(2n\ln2-rcj/96)$, giving the second assertion for $C_1>192(\ln2)/c$.

## Why one fewer collision would suffice

Assume growth fails. Fix **any** $k\ge2$ and $r<k^2$. Use the [one-block formula (5)](zeros-of-the-generating-polynomial-for-binary-collisions.md#collision-counts-across-gaps) at depth $k$ on a block of length $k^2 l$, and at depth one on its prefix of length $kl$, with $l$ denoting the prefix scale called $r$ there. The first block meets the depth-$`k`$ length condition at equality. The second meets the depth-one condition, which can be applied separately on the same sequence. By the [simultaneous lift](the-cost-of-each-gap-in-colored-binary-sums-and-their-derivatives.md#all-the-derivative-equalities-lift-at-the-selected-prime), in characteristic zero at the same irreducible nontorsion unit polynomial $P$ the corresponding probabilities $U_0,W_0$ satisfy

~~~math
                -\ln U_0=(k+1+o(1))Z,\qquad
                -\ln W_0=(k^3+k^2+o(1))Z,\qquad Z\to\infty .
~~~

The log measure of $P$ tends to zero. Choose just one such table with measure logarithm less than $1/2$ and $U_0^r/W_0>1$. Write $m=k^2 l$ for its fixed long length.

Use the [repetition and weighted probability comparison](recovering-the-collision-radius-at-the-full-prime-width.md#repeating-an-integer-table-before-reduction) at every sufficiently large $n=kj$. At a positive fraction of $n$-bit primes there is at least one multiplier in the stated interval with

~~~math
                   \frac1n\ln\frac{U^r}{W}
                         =\frac1m\ln\frac{U_0^r}{W_0}+o(1).
~~~

The right side has a positive limit. The fraction may depend on the chosen table and stays positive as $j$ tends to infinity. Keeping only one summand for each of those primes proves the third assertion.

## The first exponent giving radius at least one

For each $k$ denote by $r_k$ the least positive integer $r$ giving radius at least one. This minimum exists also at small $k$. Indeed $U\le1/2$ from the first fair bit, and for sufficiently small $t=a/j$ the proof of (3) gives $w\le2k^2a$ for all $k\ge2$ by using the error at $t$ itself. For $t$ below this fixed threshold, choose $r$ large enough to absorb the same dyadic count as above. On the complementary range $t\ge t_0>0$ the bound $\exp(2n\ln2-rt_0 j)$ suffices.

It follows that the limit of $r_k/k^2$ exists and is zero under growth and one under failure. An upper bound strictly below one along any unbounded sequence of $k$ would prove growth. The estimates above permit both limits.

## The linear alternative and the rounding error

Write $B_a(m;P)=-\ln\Pr(P^a\mid f-g)$ at length $m$ over the integers and set

~~~math
         \beta=\inf_P\inf_{m\ge1} B_1(m;P)/m ,
~~~

with $P$ ranging over monic irreducible unit polynomials with nontorsion roots. Uniform growth implies $\beta>0$ by transferring every fixed table to the prime field and applying the short word bound above. Under failure the ordinary counts in the preceding construction have rate tending to zero, so $\beta=0$.

Suppose $\beta>0$. For all sufficiently large $k$,

~~~math
        \boxed{\displaystyle
           \frac{k}{\beta}\big(\ln2-C e^{-c\exp(2k\beta)}\big)
                \le r_k\le \left\lceil\frac{k\ln2}{\beta}\right\rceil .}       \tag{4}
~~~

The constants $c,C>0$ are absolute.

For every fixed $P$ of log measure $H_P$, the [embedding and entropy bounds](the-entropy-of-the-intermediate-sum-in-a-binary-collision.md#how-large-a-defect-can-persist-at-long-lengths) give $\beta\le H_P$. In particular $\beta<(\ln2)/2$ because the cubic $T^3-T-1$ is irreducible and has just one real root, in $(1,\sqrt2)$, and its other two roots have modulus less than one.

For the lower bound in (4), use the [Gaussian estimate on the lattice of multiples](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#the-endpoint-derivative) **before** passing to the support. For every $P$ and length $m$ it gives

~~~math
           B_k(m;P)\ge m\big(\ln2-C e^{-c\exp(2kH_P)}\big).
~~~

Indeed a difference vector $v$ has mass $`2^{-m}2^{-\|v\|^2}`$ when ternary. Sum over all lattice points for an upper bound, using the minimum log covolume per rank at least $kH_P$ in the cited estimate. This last lower bound follows by taking an echelon basis with distinct leading positions and applying Jensen to the monic normalizations of its Gram–Schmidt residuals.

Choose $l,P$ with $B_1(l;P)/l$ arbitrarily close to $\beta$. We can require $H_P<1/2$ since $B_1(l;P)/l\ge\Phi_{\pi^2}(H_P)$ and $\Phi_{\pi^2}(1/2)$ [by the Gaussian tail bound](recovering-the-collision-radius-at-the-full-prime-width.md#the-lower-bound-for-the-radius) exceeds $(\ln2)/2$. If $r$ is below the left side of (4), a sufficiently close choice gives $r B_1(l;P)<B_k(kl;P)$. Transfer this strict inequality by the same repetition argument as before. It forces radius less than one.

For the upper bound put $r=\lceil k\ln2/\beta\rceil>2k$. By [the exact average (6)](recovering-the-collision-radius-at-the-full-prime-width.md#an-ordinary-average-over-all-the-primes-and-multipliers), for every fixed $r\ge2k$,

~~~math
      \lim_{j\to\infty}\frac{\ln(1+a_{k,r}(j))}{kj}
            =\sup_P\sup_{l\ge1}
               \left(\frac{B_k(kl;P)-rB_1(l;P)}{kl}\right)_+ .
~~~

But $B_k(kl;P)\le kl\ln2$ and $B_1(l;P)\ge l\beta$. Hence the displayed rate is zero for the chosen $r$, proving (4). The formula also shows why a single finite table with a strict violation would rule out radius at least one.

Thus $r_k$ equals $\lceil k\ln2/\beta\rceil$ or the integer just below it for all sufficiently large $k$. The second possibility requires $k\ln2/\beta$ to exceed its floor by at most $(Ck/\beta)\exp(-c\exp(2k\beta))$ and to be nonintegral.

In particular $r_k/k$ tends to $(\ln2)/\beta$ under growth. Under failure the proved asymptotic is $r_k/k^2\to1$. Determining which regime occurs is the unresolved step.
