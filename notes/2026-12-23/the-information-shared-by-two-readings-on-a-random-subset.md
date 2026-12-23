# The information shared by two readings on a random subset

Use either the [ordinary count transition](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#a-test-using-only-ordinary-subset-sums) or the [fair Shannon transition](a-change-of-minimizer-for-the-shannon-entropy-of-one-binary-word.md#the-finite-experiment). At the change the two readings share very little information on the whole word. On a random subset they can each determine almost all of the same bits. We give the growth and subsequent decline of the shared information. One can measure the two parameters of the formula just by counting ordinary sums.

## A test in the same prime

Take the pairs constructed there under failure of uniform growth, at widths $m\to\infty$ and primes of $m^3$ bits. Write $S$ for the minimum log count or the minimum fair entropy respectively, $s=S/m$, and $r=\ln(1/s)$. We have $s\to0$. Take any length $n$ with

~~~math
      m\le n\le m^3,\qquad
             m s^{1/3}\ln m=o(nr).                                    \tag{1}
~~~

In particular $n=\lceil m\ln m\rceil$ works. One may also take $n=m$ without (1) when the new line has log measure asymptotic to $s$, in particular for changes at $m=l^{1+o(1)}$ from an initial minimizing length $l$ in the constructions.

Put $`B_z=\ln |A_n(z)|`$ for each of the two multipliers $z=x,y$, using all binary sums on $1,z,\ldots,z^{n-1}$. Write $`B_1\le B_2`$ for these two numbers in increasing order. For a uniform permutation of the $n$ positions let $`J_k`$ be its first $k$ positions. At a fixed mask $J$ let $`Y_z`$ be the sum on $J$ with independent fair bits. Both readings use the **same** bits. Let $I(J)$ denote their mutual information, computed with the mask fixed. Write $c=\ln 2$.

**Theorem.** In probability over the permutation, uniformly for $0\le k\le n$,

~~~math
       \boxed{\displaystyle
       I(J_k)=\min\{kc,B_1,(B_1+B_2-kc)_+\}+o(B_2).}               \tag{2}
~~~

For the two individual readings and their pair the Shannon entropies, collision entropies and log support sizes all equal

~~~math
                      \min\{kc,B\}+o(B_2),                             \tag{3}
~~~

using $`B_x,B_y,B_x+B_y`$ respectively. For collision entropy the formula also holds for any fixed common bias $t\in(0,1)$ on independent bits, replacing $c$ by $-\ln(t^2+(1-t)^2)$.

There is a relative statement even when the two measured sizes are far apart. If $m\le n\le m^3$ and

~~~math
                m s^{4/3}\ln m=o(nr\,b_m),\qquad
                     b_m=(\ln\ln m/\ln m)^3,                          \tag{4}
~~~

then at $`k=\lfloor B_1/c\rfloor`$ both fair readings determine the sampled word up to conditional entropy $`o(B_1)`$ in probability. In particular

~~~math
       I(J_k)=(1+o(1))B_1,\qquad
       \max_{0\le j\le n} I(J_j)=(1+o(1))B_1.                        \tag{5}
~~~

For example (4) holds at $n=\lceil m(\ln m)^4\rceil$. Below we also give a guarantee of common information at $n=m$ without any extra assumption.

## One collision calculation for a pair

Let $P$ be the product of one or two **distinct** minimal polynomials of nontorsion algebraic units. Write $H=\ln M(P)\to0$, $d=\deg P$. Remainders modulo $P$ are equivalent to the simultaneous readings at those units, since vanishing separately is divisibility by the product. Let $`C_P(J)`$ be the collision probability at fixed common bias $t$, and $\lambda=-\ln a$ for $a=t^2+(1-t)^2$. We claim that whenever $nH\to\infty$, in probability simultaneously over $k$,

~~~math
            -\ln C_P(J_k)\ge \min(k\lambda,nH)-o(nH).                 \tag{6}
~~~

There is no degree condition here. We spell out the extension of the [single unit argument](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#what-needs-to-be-proved) since taking two separate lower bounds on the same sample would give only the larger one.

First use an auxiliary width $w$ with $d\ln w=o(wH)$. In the short description inequality (3) of that argument use the additive group $\mathbb Z[T]/(P)$, the sites $T^i$, and the union of all the contracting roots of the factors. The following are the inputs to that proof.

* The additive group is free of rank $d$ and multiplication by $T$ is an automorphism. For its Haar character $\chi$ we have $`C_P(J)=\mathbb E_\chi\prod_{i\in J}(a+(1-a)\Re\chi(T^i))`$. The factors and their Fourier coefficients are nonnegative. Integrating a character of a signed sum enforces one return in this group, including in the presence of the auxiliary integer labels.
* The contracting roots are distinct, closed under conjugation, and have total negative log modulus $H$ by the unit constant terms. The [extraction and simultaneous step selection](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#selecting-all-the-parts) use only this list. For a conjugation-stable part of log mass $g$, the left shift on its real space of power sequences has determinant of modulus $e^{-g}$ by Vandermonde independence. Its dimension is at most $d$. This gives the same frame and determinant inputs to the [moving matrices](../2026-12-19/a-moving-projection-for-distant-differences.md#the-moving-matrices).
* Each return, with ordinary and auxiliary digits combined, evaluates to zero at **every** root on the list. After earlier digits are fixed, an equation for the remaining sites can be shifted down by dividing by the corresponding power of each root. Thus the [grid observations in a common order](../2026-12-19/charging-several-grids-on-the-same-random-subset.md#a-single-order-for-all-the-information-terms) and the [projection cost](../2026-12-19/a-moving-projection-for-distant-differences.md#the-probe-contribution) apply to this one conditioned return. Neither calculation requires elements of the quotient ring to be invertible other than powers of $T$. In particular the projection is taken on the joint list of remaining roots, with no orthogonality assumption between the factors.

Consequently the same inequality holds with weight budget $wH$ and ordinary cost $\lambda$. For the matching support estimate in that argument, on every interval of $u\le w$ positions multiply the individual [embedding box bounds](../2026-12-19/the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit) to get log support at most $uH+d\ln(6w)$. This avoids applying any field norm to a zero divisor. The [generating function calculation](../2026-12-19/fractional-collision-moments-from-a-short-description-of-site-weights.md#from-the-generating-function-to-its-coefficients) therefore gives, for fixed $\rho>0$ and independent retention at $q=\rho H/(1-a^\rho)$,

~~~math
                  \ln\mathbb E_q C_P(J)^\rho=-\rho wH+o(wH).
~~~

Choose $w$ to be an arbitrarily large multiple of $n$. A separate collision on every block of length $n$ implies a collision on their union. By independence between blocks and invariance under shifts, at length $n$ the log moment is at most $-\rho nH+o(nH)$. By Markov's inequality, for every fixed $\epsilon>0$ the cost $`-\ln C_P(J)`$ is at least $(1-\epsilon)nH$ with probability tending to one. Couple $J$ to the first $`|J|`$ positions of a uniform permutation by drawing its binomial size independently. Its size divided by $nH$ converges in probability to $\rho/(1-a^\rho)$, which tends to $1/\lambda$ as $\rho\downarrow0$. Each insertion increases cost by between zero and $\lambda$, by convolution and the event of equal new bits. Taking $\rho$ sufficiently small gives the lower bound at $\lfloor nH/\lambda\rfloor$ with arbitrarily small relative error, hence (6) by the same increment bounds.

## Applying the bound at the transition

Call the old and new polynomials $U,V$, with degrees $`d_U,d_V`$ and log measures $`H_U,H_V`$. The [ordinary comparison](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-first-different-line) and [Shannon comparison](a-change-of-minimizer-for-the-shannon-entropy-of-one-binary-word.md#a-degree-bound-throughout-a-long-wait) give

~~~math
         H_U\sim s,\qquad b_m\ll H_V\le(1+o(1))s,\qquad
                     S_U(m),S_V(m)=O(S),                             \tag{7}
~~~

where $`S_P(j)`$ is the log support of ordinary binary remainders at length $j$. For Shannon use the [entropy and height bounds](a-change-of-minimizer-for-the-shannon-entropy-of-one-binary-word.md#entropy-and-the-height-at-the-initial-minimum) including $`S_P(m)\le96 h_P(m)`$ and (2) there. The lower measure bounds use degrees below $m$ and the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). The initial comparisons at $l$ in both constructions give $`H_V\ge(1-o(1))H_U(\ln l/\ln m)^3`$, proving the assertion about $m=l^{1+o(1)}$. The partitions agree with the prime readings throughout $n\le m^3$, since a nonzero value of a ternary word difference at either unit has log absolute norm at most $`d_P\ln(2m^3)+m^3H_P=o(m^3)`$.

For $P=U,V$ we have $`d_P\ln2\le S_P(m)`$ by independence of the first $`d_P`$ powers, so $`d_P\ll ms`$. The [fourth root peak bound (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives

~~~math
   S\gg d_P^{3/4}m^{1/4}(\ln(m/d_P))^{3/4},\qquad
                       d_P\ll m s^{4/3}/r .
~~~

Under (1) the individual log supports satisfy

~~~math
           S_P(n)\le nH_P+d_P\ln(6n)=nH_P+o(ns).                     \tag{8}
~~~

If $`H_V\sim s`$ then (8) holds at every $m\le n\le m^3$ as well. Indeed $`S_P(m)=mH_P+o(S)`$ by the ordinary comparison, or by the peak bound (2) in the Shannon comparison since $`h_P(m)\sim mH_P`$. To propagate the estimate, the [excess comparison (1) and (2)](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#a-comparison-with-absolute-constants) supplies a multiple $G$ with

~~~math
       m(H_G-H_P)+d_G+J_G(m)=o(S)
~~~

where $`J_G(v)`$ is the log covolume of the first $v$ coefficient shifts less $`vH_G`$. Concavity from zero gives $`J_G(n)\le(n/m)J_G(m)`$, by the decreasing distances of successive shifts from preceding spans. Use the same multiple in (1) there at length $n$ to obtain (8).

Apply (6) simultaneously with $P=U,V,UV$. There are only three events. For upper bounds use (8), submultiplicativity of support under pairing, and the digit cost $k\lambda$. We obtain $`B_x,B_y`$ equal to the corresponding $`nH_P+o(ns)`$ by taking $k=n$ with fair bits. In particular $`B_2\sim ns`$. The collision formula in (3) follows, and for fair bits the Shannon and log support formulas follow by squeezing. Adding the individual Shannon entropies and subtracting the joint one gives (2).

## Small masks at every length

Take fair bits and any $m\le n\le m^3$, without (1). Write $`H_*=\min(H_U,H_V)`$. At any deterministic $`1\le k\le(1+o(1))nH_*/c`$,

~~~math
                 I(J_k)=kc-o_{\mathbb P}(k).                          \tag{9}
~~~

Indeed for each reading $P=U,V$ let $`f_P(j)`$ be the expected Shannon entropy at $`J_j`$. Its successive increments decrease. On a fixed mask the gain from adding a site is the mutual information between the added bit and the augmented sum. Enlarging the original mask adds independent noise and can only decrease this gain. Average over the ordering, exchanging the roles of the two next positions to compare successive gains. Hence $`f_P(j)/j`$ decreases. By (6) at $`j_P=\lfloor nH_P/c\rfloor`$, $`f_P(j_P)/j_P\to c`$, since entropy per bit is bounded by $c$. For $`k\le j_P`$ the same follows by monotonicity of this ratio, and for $`j_P<k\le(1+o(1))j_P`$ by monotonicity of $`f_P`$. Markov's inequality for the nonnegative conditional entropy $`kc-\mathsf H(Y_P\mid J_k=J)`$ as a function of the realized mask $J$ gives loss $`o_{\mathbb P}(k)`$ for both readings. Their joint entropy is at most $kc$, proving (9).

Under (4) the error $`d_P\ln(6n)`$ in (8) is $`o(nH_P)`$ for each reading by (7), so $`B_1\sim nH_*`$ and (9) proves (5) since mutual information never exceeds $`B_1`$. At $n=m$ even without (1), (9) gives a mask with at least $`(1-o(1))mH_*`$ shared nats in probability, whereas the full pair has only $o(S)$ shared nats by the transition theorems. When $`H_*/s\to0`$ the latter error may exceed $`mH_*`$. The full profile at the original width in that regime and a contradiction from the profile remain open.
