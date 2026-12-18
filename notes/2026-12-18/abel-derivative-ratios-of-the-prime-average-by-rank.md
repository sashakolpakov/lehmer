# Abel derivative ratios of the prime average by rank

This test uses one finite polynomial with rational coefficients per prime interval. Its normalized consecutive derivatives have an exact limit even at the boundary. The prime interval may grow arbitrarily fast.

For each $n\ge2$ use the primes $2^{n-1}<p\le2^n$. For each such prime and $1\le h\le n/2$ define
~~~math
       a_h(p)=\min\left(\{2^h\}\cup
                 \{\det(AA^{\mathsf T}):A\text{ admissible}\}\right).
~~~
An admissible matrix has $h$ independent integer rows of length $n$ and, for some $x\in\mathbb F_p^\times$ with $`\varphi(\mathop{\mathrm{ord}}_p x)\ge n`$, satisfies
~~~math
                   A(1,x,\ldots,x^{n-1})^{\mathsf T}=0\bmod p .
~~~
This is a finite search. For any improvement on $2^h$, put $h$ independent columns in triangular Hermite form by unimodular row operations. The absolute pivot product and all maximal minors are at most $2^{h/2}$ by Cauchy–Binet. Each triangular entry is bounded by the pivot product and the coordinates of any column in this column basis have magnitude at most $2^{h/2}$ divided by the pivot product, by Cramer's rule. Thus entries bounded by $h2^{h/2}$ suffice.

Form the polynomial and the normalized derivatives
~~~math
       F_n(z)=\sum_{h=1}^{\lfloor n/2\rfloor} c_{n,h}z^h,\qquad
       c_{n,h}=\mathop{\rm mean}_{2^{n-1}\lt p\le2^n} a_h(p)^{-1},
       \qquad U_{n,k}(z)=\frac{F_n^{(k)}(z)}{k!}.
~~~
The mean is over primes. Define
~~~math
           H_*=\inf_\alpha\ln M(\alpha),\qquad R=\exp(2H_*),
~~~
over nontorsion algebraic units. We have $1\le R<2$, as is seen from $T^3-T-1$. Its only real root lies between $1$ and $\sqrt2$, and the two complex roots have modulus less than one by the product formula for the roots.

**Theorem.** For $k\to\infty$ the following limits hold.

* At the Abel endpoint, for **any** choice $n/k\to\infty$,
~~~math
               \frac{U_{n,k+1}(1)}{U_{n,k}(1)}
                    \longrightarrow\frac1{R-1}.                       \tag{1}
~~~
  The right-hand side means $+\infty$ if $R=1$. In particular, bounded ratios along even one subsequence imply a positive gap.
* At a fixed interior point we can take $n=4k$ exactly,
~~~math
             \frac{U_{4k,k+1}(1/2)}{U_{4k,k}(1/2)}
                    \longrightarrow\frac1{R-1/2}.                     \tag{2}
~~~
  A positive gap is equivalent to a fixed saving below $2$ for infinitely many $k$.
* In (1), for any fixed $B>1/2$, discarding every rank above $Bk^2$ in both derivatives incurs an absolute error in the ratio of at most $\exp(-c_B k\ln k)$ for all sufficiently large $k$, uniformly in $n\ge4k$.

By the [matrix threshold and its ordinary subset-sum interpretation](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md), a positive gap here is equivalent to uniform exponential growth of the ordinary binary sums of the first $n$ powers at all orders at least $n$. The theorem does not establish the saving in (2).

## The uniform exponential rate of the coefficients

For every $\epsilon>0$, for all sufficiently large $h$ and **all** $n\ge2h$,
~~~math
                  (R e^\epsilon)^{-h}\le c_{n,h}\le R^{-h}.           \tag{3}
~~~
The upper bound follows from the [rank inequality (8)](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md#a-version-without-any-minimization) for every $1<\theta<\sqrt R$ and by the trivial bound when $R=1$.

For the lower bound fix a nontorsion unit with minimal polynomial $P$ of degree $d$ such that $2\ln M(P)<\ln R+\epsilon/2$. A positive proportion depending on $P$ of every sufficiently large prime interval has a root $x$ of $P$ with $`\varphi(\mathop{\mathrm{ord}}_p x)\ge n`$. Indeed the [fixed-field prime ideal argument](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-uniform-sum-over-the-degrees) gives mean root count tending to one and each prime contributes at most $d$. To exclude all orders $r<2n^2$, use the product of the norms of $\alpha^j-1$ through $2n^2$. Its logarithm is $O_P(n^4)$ and it is nonzero, so this removes a negligible proportion. For the remaining orders $\varphi(r)\ge\sqrt{r/2}\ge n$, by multiplying the prime-power estimates.

For $h\ge d$, the first $h$ shifts of $P$ fit in the $n$ columns. Their squared volume has logarithm $2h\ln M(P)+O_P(\ln(2h))$ by the [Gram estimate (1)](../2026-12-16/a-uniform-mahler-estimate-for-the-gram-determinants-of-sparse-relations.md). The fixed positive proportion costs only a constant factor in the mean. This proves (3).

## Locating the mass

Put weights $w_h=\binom hk c_{n,h}z^{h-k}$ on $k\le h\le n/2$, normalized to a probability by their sum. At $0<z\le1$ we have exactly
~~~math
         \frac{U_{n,k+1}(z)}{U_{n,k}(z)}
               =\frac{\mathbb E(h-k)}{z(k+1)} .                       \tag{4}
~~~
For $s=h/k$ in any fixed compact subinterval of $[1,\infty)$, (3) and Stirling's estimate give uniformly
~~~math
      k^{-1}\ln w_h = f_z(s)+o(1),\qquad
      f_z(s)=s\ln s-(s-1)\ln(s-1)-s\ln R+(s-1)\ln z ,
~~~
where $0\ln0=0$. When $z<R$ the unique maximum occurs at
~~~math
                  s_*=\frac R{R-z}.
~~~
Indeed $f_z'(s)=\ln(sz/((s-1)R))$ for $s>1$. For $z=1/2$ we have $`1<s_*\le2`$, so at $n=4k$ the normalized weights concentrate at this point, including the case of a maximum at the right endpoint. Outside any fixed neighborhood the exponential rate is strictly smaller than at the nearest allowed integer to $`k s_*`$. Equation (4) gives (2).

For $z=1<R$, the same reasoning applies on every sufficiently large compact interval. To justify convergence of the mean uniformly in the upper cutoff, use
~~~math
            w_h\le (eh/k)^k R^{-h}\le R^{-h/2}
                         \quad (h\ge C_R k)
~~~
with $C_R$ sufficiently large. Increase it until even the sum of $h w_h$ on this tail is exponentially small compared with $w_k\ge 2^{-k}$. This proves (1) in this case. When $z=R=1$, the function $f_1$ is strictly increasing. For every fixed $L>1$, a single term at $h=\lceil(L+1)k\rceil$ outweighs the whole interval $k\le h\le Lk$ by an exponential factor for large $k$. Hence $\mathbb E(h/k)\to\infty$, as required.

## Uniform control at the endpoint

The [arbitrary rank estimate (1)](the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md) gives, for each $\gamma<1/\sqrt2$ with $\gamma>0$,
~~~math
                     c_{n,h}\le\exp(-\gamma\sqrt h\ln h)              \tag{5}
~~~
for all large $h$ uniformly in $n$. This bound also holds for the contribution of the fallback $2^h$ in the minimum. In particular the Abel endpoint sums for every fixed derivative order are bounded independently of the prime interval, even if $R=1$.

For $B>1/2$ choose $\gamma$ as above with $2\gamma\sqrt B>1$. At real $y\ge Bk^2$ the derivative of
~~~math
             k\ln(ey/k)-\gamma\sqrt y\ln y
~~~
is $k/y-\gamma(\ln y+2)/(2\sqrt y)<0$ for large $k$. At $Bk^2$ the displayed expression is $(1-2\gamma\sqrt B)k\ln k+O_B(k)$. The same conclusions hold with $k+1$ in the first term, keeping the same cutoff. Reserve a sufficiently small fixed part of $\gamma$ so that the remaining part still satisfies the strict inequality. Summing the reserved factor $\exp(-\gamma'\sqrt h\ln h)$ over all positive integers costs a constant. Thus using $\binom hk\le(eh/k)^k$, the two discarded sums are each at most $\exp(-c k\ln k)$.

At $n\ge4k$ the retained denominator is at least $2^{-k}$ from $h=k$. The retained ratio is $O_B(k)$ by (4). Subtracting ratios now gives the claimed absolute error after reducing $c$.

The passage from the coefficient rate to the derivatives is Abelian. Positivity gives the converse test for a gap. Smooth bounded boundary derivatives at each **fixed** order already follow from (5). What is unknown is the required control as the order goes to infinity.

## An unconditional saving at every order

The coefficients $c_{n,h}$ decrease weakly in $h$. Indeed, on a lattice of rank $h+1$ impose vanishing of one used coordinate. The kernel has rank $h$, and its determinant is no larger because the rank-one orthogonal quotient has length at least one, by integrality of this coordinate. The fallback values $2^h$ are also increasing. Hence $a_h(p)\le a_{h+1}(p)$ before taking reciprocals.

This yields the exact comparison
~~~math
    2-\frac{U_{4k,k+1}(1/2)}{U_{4k,k}(1/2)}
      \ \ge\ 2\frac{2k+1}{k+1}\frac{\binom{2k}{k}}{4^k}
      \ \sim\ \frac4{\sqrt{\pi k}}.                                    \tag{6}
~~~
Indeed (4) increases if the decreasing coefficient weights are replaced by a constant, since the covariance of an increasing and a decreasing function is nonpositive. For flat coefficients the denominator is $\sum_{h=k}^{2k}\binom hk 2^{k-h}=2^k$. After division by $2^{k+1}$ the sum is the probability that $k+1$ heads have occurred by toss $2k+1$ of a fair coin, which is $1/2$.

For an exact expression with the original coefficients let $c_h=c_{4k,h}$ and $c_{2k+1}=0$. Then
~~~math
   2-\frac{U_{4k,k+1}(1/2)}{U_{4k,k}(1/2)}
    =2\frac{\displaystyle
            \sum_{h=k}^{2k}\binom hk 2^{k-h}
                   \frac{h+1}{k+1}(c_h-c_{h+1})}
            {\displaystyle\sum_{h=k}^{2k}\binom hk 2^{k-h}c_h}.         \tag{7}
~~~
To verify this, the sum with $c_h$ in the numerator before subtraction is $U_{4k,k}(1/2)+U_{4k,k+1}(1/2)/2$, by (4). The shifted sum is $U_{4k,k+1}(1/2)$ by the binomial identity. In the flat case only the last term survives, giving (6).

Thus the unknown estimate is a positive lower bound on a weighted sum of **nonnegative first differences** relative to the weighted mass in (7), along an unbounded sequence of orders. The comparison with flat coefficients gives a saving tending to zero.
