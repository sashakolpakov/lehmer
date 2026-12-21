# The first nonzero coefficient and the tail at one

Use the [series of finite maxima](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#when-the-series-of-finite-maxima-is-a-polynomial). Fix an integer $L\ge68$. At index $q\ge2$ take the maximum over primes of bit length **exactly** $q$ and multipliers $x$ of order at least $m=Lq$. Write $A$ for the distinct binary sums on the first $m$ powers of $x$. Put

~~~math
                c_L(q)=\max_{p,x:\,qA\ne\mathbb F_p}
                                  \frac{|A|}{|qA|},\qquad
                C_L(z)=\sum_{q\ge2}c_L(q)z^q ,
~~~

using zero on an empty maximum. Each coefficient is a finite calculation. We estimate both the onset of nonzero coefficients and the contribution of the infinite tail to derivatives at one.

## Two scales

Let $P$ run over monic irreducible nontorsion unit polynomials. Write $d(P)=\deg P$ and $h(P)=\ln M(P)$. Use the following two minima over $Lh(P)<\ln2$, taking both infinite for an empty class.

~~~math
               d_L=\min_P d(P),\qquad
               R_L=\min_P\frac{d(P)}{\ln2-Lh(P)} .
~~~

These are attained in the nonempty case by finiteness at bounded degree and measure. Let $Q_L$ be the first index with $c_L(q)>0$, with infinity for an identically zero series.

**Theorem.** For all sufficiently large $L$, if $d_L=\infty$ then $C_L$ is identically zero. Otherwise, uniformly as $L$ increases through values with $d_L<\infty$,

~~~math
                      Q_L\ge(1-o(1))R_L\ln R_L .                       \tag{1}
~~~

For any fixed $\delta>0$ and every integer $0\le k\le (1/2-\delta)d_L$,

~~~math
       \boxed{\displaystyle
            \sum_{q\ge2} q^k c_L(q)
                      \le \exp\big(-(d_L-k-o(d_L))\ln d_L\big).}      \tag{2}
~~~

There is an unconditional version with no unknown degree in the bound. For each fixed $\epsilon>0$ there is a $\rho>0$ such that for all sufficiently large integers $k$ and every integer $L$ satisfying

~~~math
             L\ge\left(\frac{4\ln2}{9}+\epsilon\right)
                      \left(\frac{\ln k}{\ln\ln k}\right)^3,
            \qquad
             \boxed{\displaystyle \sum_{q\ge2} q^k c_L(q)
                                   \le e^{-k^{1+\rho}} .}             \tag{3}
~~~

In particular (3) bounds the full derivative $C_L^{(k)}(1)$ from the left. It depends on using the prescribed bit length. The [all-prime moment](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#a-bound-on-the-full-moments-for-increasing-orders) allows unrestricted bit lengths at every index.

## A first degree estimate from the size of a nonzero coefficient

Suppose $qA$ is proper at a tested input. Then $2^q>p>m=Lq$, so $q\to\infty$ uniformly as $L\to\infty$. Moreover $|A|/|qA|>2^{-q}$. We first claim that a polynomial at the multiplier has $h<(\ln2)/L$ and degree $O(q/\ln q)$.

To see this take $\eta=10/\sqrt q$ and $\lambda=-\ln\eta$, so $\lambda\ge2(\ln p)/m$ for large $q$. If all rank-$`r`$ sublattices of the dual relation lattice have determinant at least $\eta^r$, the [Gaussian expansion proof of (5)](gaussian-expansion-from-one-binary-set-in-every-prime-cycle.md#entirety-of-the-series-over-all-prime-sizes) gives

~~~math
        |A|/|qA|\le\exp(-\pi\eta^2(q-2)^2/(16\mathrm e))<2^{-q}
~~~

for large $q$, impossible. Thus the [determinant criterion (2)](gaussian-expansion-from-one-binary-set-in-every-prime-cycle.md#a-determinant-criterion-at-all-ranks) proves the claim. In particular if $d_L=\infty$ there are no such inputs once $L$ is sufficiently large.

In the remaining case $d_L\le O(q/\ln q)$. By finiteness at bounded degree and measure, $d_L\to\infty$ as $L\to\infty$ through these values. The [Dobrowolski bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2) on log measure gives

~~~math
                L\ll (\ln d_L)^3\ll(\ln q)^3 .
~~~

This restriction comes from a nonzero coefficient. We did not assume any upper bound on $L$ relative to the index.

## A bound on the ratio from the last equal pair

Now $m=Lq$ and $q\ge256\ln(8m)$ for large $L$ at any such input. Use the [last pair of equal codimensions](an-exact-finite-list-for-adding-positions-instead-of-repeating-the-set.md#full-coverage-with-a-logarithmic-number-of-copies) with alphabet size $q+1$ at

~~~math
                     \lambda=\ln\frac{q+1}{128\ln(8m)}
                              =\ln q-O(\ln\ln q).
~~~

It gives a polynomial $F$ of degree $D$, a width $w$ with $m-w\le D$, and a marked irreducible nontorsion factor $P$ of degree $d$ and log measure $h<(\ln2)/L$. If $T(j)$ is the log covolume of the first $j$ shifts of $F$, then

~~~math
               (m-2D)h+D\lambda
                       \le T(w-D)+D\lambda\le\ln |qA|\lt q\ln2 .
~~~

As $\lambda>2h$ and $D\ge d$ this implies

~~~math
           q>\frac{d(\lambda-2h)}{\ln2-Lh}
                 \ge R_L(\ln q-O(\ln\ln q)).
~~~

In particular $q>R_L$ eventually, proving (1). The first coefficient is finite in the nonempty case since a fixed unit strictly below the threshold gives positive coefficients at every sufficiently large bit length by [norm transfer](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#finishing-the-proof-of-the-two-rates). No uniform starting length for those reductions is used.

The [binary zonotope bound](an-exact-finite-list-for-adding-positions-instead-of-repeating-the-set.md#charging-the-degree-at-every-extension-up-to-the-original-width) at length $m$ gives

~~~math
         \ln|A|\le T(m-D)+D\ln2+\tfrac12D\ln(\mathrm e m/D).
~~~

The increments of $T$ are nonincreasing by orthogonalization. Since $D\le q\ln2/\lambda$,

~~~math
             T(m-D)-T(w-D)
                      \le \frac{D}{m-2D} T(w-D)\ll D/L .
~~~

Subtracting and using $L\ll(\ln q)^3$ yields the uniform estimate

~~~math
          \ln\frac{|qA|}{|A|}
                 \ge D\left(\tfrac12\ln q+\tfrac12\ln D
                                          -C\ln\ln q\right).           \tag{4}
~~~

This keeps the contribution of the degree inside the binomial term.

## Summing over all indices

Write $d_0=d_L<\infty$. Since $D\ge d_0$ and $q\ge d_0$ eventually at every nonzero coefficient, (4) gives

~~~math
              c_L(q)\le d_0^{-d_0/2}
                   q^{-(1/2-\tau)d_0},\qquad
              \tau=C\frac{\ln\ln d_0}{\ln d_0}=o(1),
~~~

and the earlier coefficients vanish. If $k\le(1/2-\delta)d_0$ then $(1/2-\tau)d_0-k\ge2$ for large $d_0$. Summing from $d_0$ by integral comparison gives an upper bound of $2d_0^{-(1-\tau)d_0+k+1}$. This proves (2).

Finally choose $\rho>0$ with $(4\ln2/9)(1+2\rho)^3<4\ln2/9+\epsilon$. Under the hypothesis of (3) the degree-dependent measure bound excludes every degree through $k^{1+2\rho}$ for large $k$. Hence (2) with $\delta=1/4$ implies (3), including the empty case by the zero-series assertion.

The remaining gap is in the order of the limits. Estimate (3) allows $L$ to grow. A fixed $L$ with finite moments of arbitrarily high orders would prove the uniform gap, by the [first singular derivative test](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#when-the-series-of-finite-maxima-is-a-polynomial).
