# The leading triple count in an integer interval

## A main term from partitions into triples

Let $p$ be an $n$-bit prime and $x$ have order at least $n$ modulo $p$. Write

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad B=A\setminus\{0\},\qquad
 N=|B|,\quad S=\ln |A|,\quad g=(\ln p)/S .
~~~

For $t\ne0$ in the prime field use the wider interval

~~~math
       D=\{a\in\mathbb Z:p/9\lt a\lt p/3,\quad t/a\in B\bmod p\}.
~~~

Write $Q$ for the number of ordered triples of distinct members of $D$ with $a+b=c$. Let $`R_h`$ count ordered tuples of $2h$ distinct members with $`a_1+\cdots+a_h=a_{h+1}+\cdots+a_{2h}`$. Both equalities are in the integers. Put

~~~math
                    P_m=\frac{(3m)!^2}{2^{2m}(m!)^2}.
~~~

**Theorem.** At the [retained inputs of vanishing rate](three-factors-inside-the-ordinary-binary-sums.md#a-fourier-bound-at-every-retained-input), uniformly for every nonzero $t$ and each fixed positive integer $m$,

~~~math
       \boxed{\displaystyle
         Q=N^{1+o(1)},\qquad
         R_{3m}=P_m Q^{2m}\left(1+O(N^{-\delta})\right)}             \tag{1}
~~~

with an absolute $\delta>0$. This holds even after deleting any $N^{1-\epsilon}$ elements of $D$ for fixed $\epsilon>0$, using the new counts on both sides. In particular $`R_3`$ has main term $9Q^2$.

For clarity, at $n=2^j$ let $`s_j`$ be the minimum of $S/n$ over the indicated primes and multipliers. The assumptions are $`s_j\to0`$, $`i^3s_i\ge j^3s_j`$ for $`j<i\le 2j`$, and $`S/n\le(1+C/j)s_j`$ for fixed $C\ge0$. There is a lift $\alpha$ of degree $d$ and log Mahler measure $H$ with

~~~math
           T=nH+d\ln n\sim S,\qquad d\ln n=o(S),\qquad
                     g\to\infty,\quad g=O((\ln n)^3).
~~~

In fact (1) holds simultaneously over the following ranges.

* At every retained input take $1\le m\le(\ln p)/(6T)$.
* For any fixed $`0<\rho<1`$ take $1\le m\le(1-\rho)g/4$ outside an exceptional set of primes negligible even among those admitting an exact minimizer.

The first range follows by lifting all relations. In the second, the nonlifting relations can be counted separately.

## A relative excess test

Choose one exact minimizing input at each dyadic bit length and choose $t$ maximizing $`|D|`$, breaking ties arbitrarily. Use the entire interval set. **Uniform exponential binary growth is equivalent to a one-percent excess** at some fixed positive integer $m$ for every sufficiently late length,

~~~math
                       R_{3m}>1.01\,P_m Q^{2m}.                       \tag{2}
~~~

Any fixed factor greater than one works. It even suffices to have $`R_{3m}>0`$ and relative excess at least $N^{-\delta'}$ for any sufficiently small fixed $\delta'>0$, specifically $`0<\delta'<\delta`$. One can also replace $`P_m Q^{2m}`$ in these tests by

~~~math
                    \frac{(3m)!^2}{36^m(m!)^2}\,R_3^m .             \tag{3}
~~~

Thus the reference value can be computed from sums of just three terms on each side.

Indeed under uniform exponential growth $N\ge p^\gamma$ eventually for some $\gamma>0$. Averaging over $t$ gives $`|D|\ge (2/9+o(1))N`$. Choose $m$ fixed with $m\gamma>1$. The [integer moment argument for distinct entries](equal-integer-sums-in-every-reciprocal-interval.md#balanced-tuples) gives

~~~math
                     R_{3m}\ge (1-o(1))\frac{|D|^{6m}}{3mp}.
~~~

Its repetition estimate applies since $`|D|^{3m}/p\to\infty`$. Both reference values are $`O_m(|D|^{5m})`$ by $`Q\le |D|^2`$ and $`R_3\le |D|^5`$. The ratio to either therefore tends to infinity whenever the denominator is positive.

Conversely, [failure of uniform growth gives arbitrarily late retained minima of vanishing rate](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). There (1) precludes all the stated excesses, using also (1) with $m=1$ for (3). The test can equally allow the choice of any nonzero $t$ at each length. The excess in (2) remains open. Formula (1) matches the exponent and the leading coefficient in its reference value.

## Many triples for each multiplier

We give the lower bound for $Q$ first. Use the polynomials

~~~math
 \begin{aligned}
      L_1&=2+X+X^2+X^3+X^4,\qquad
      L_2=1+2X+X^2+X^3+X^4,\qquad L_3=L_1+L_2,
      \\ L&=L_1L_2L_3,\qquad F_i=L/L_i .
 \end{aligned}
~~~

All $`F_i`$ have degree eight with positive coefficients in all positions. Their masses at one are $72,72,36$. We need the [three-factor Fourier bound (1)](three-factors-inside-the-ordinary-binary-sums.md#a-fourier-bound-at-every-retained-input) for these unequal masses. We explain the modification to its [construction of binary representatives](three-factors-inside-the-ordinary-binary-sums.md#simultaneous-binary-representatives).

In the first block of length $(n-8)/4$ use a coefficient vector equal to $1/144$ except on one interval of length $`b_*+8`$ where it is $(1-\tau/4)/72$. Here $`b_*=o(n)`$ is the rounding interval length and $\tau=1/100$. Leave another disjoint interval of length $`b_*+8`$ at the original value. Subtract a cell representative as in the construction. The product of the three factors has a real representative repeating the modified first block four times, up to a uniform coefficient error $o(1)$.

After multiplying by any $`F_i`$ every coefficient lies between $1/144-o(1)$ and $1-\tau/4+o(1)$, including at the ends, by positivity and the mass bound. On the last $`b_*`$ sites of the interval of original value the main coefficient for $`F_1,F_2`$ is $72/144=1/2$. On the last $`b_*`$ sites of the modified interval the main coefficient for $`F_3`$ is $(1-\tau/4)/2$. Thus the rounding condition with tolerance $\tau$ holds separately for each output. The embedding bounds and sizes of the three factors are unchanged, since the new first block still has bounded coefficients and the same injective perturbations. All the subsequent estimates of the three-factor proof apply. This gives a random nonzero $z$ with

~~~math
 F_i(x)z\in B\quad(1\le i\le3),\qquad
 \max_b\Pr(z=b)\le N^{-1+o(1)},\qquad
 \max_{v\ne0}|\mathbb E\,e_p(v/z)|=o(1),
~~~

where $`e_p(a)=\exp(2\pi\mathrm i a/p)`$.

Use $\lambda=t/(zL(x))$ and $`u_j=[\lambda x^j]_p`$ for $0\le j\le4$, where the representative is in $[0,p)$. As in the [torus argument for fixed patterns](equal-integer-sums-in-every-reciprocal-interval.md#placing-a-fixed-pattern-with-no-wrap), $`(u_j/p)_j`$ converges to Haar measure uniformly over $t\ne0$. Each fixed nonzero frequency vector gives a nonzero polynomial of bounded degree evaluated at $x$, nonvanishing eventually by the degree and norm of the lift.

At the vector with all coordinates $1/40$, the linear forms with coefficient rows $`L_1,L_2,L_3`$ take the values $0.15,0.15,0.30$. A small perturbation makes the three values distinct and keeps them in $(1/9,1/3)$. On a fixed open box around this perturbation the same holds. With probability bounded below, the three linear forms evaluated on the integers $`u_j`$ therefore give distinct entries in $D$, since their residues are $`\lambda L_i(x)=t/(zF_i(x))`$. The third is the sum of the first two in the integers.

The atom bound gives $N^{1-o(1)}$ successful scalars. Each member of $D$ occurs for at most three of them by the congruence, so a greedy selection gives $N^{1-o(1)}$ pairwise disjoint triples. The erasures in the theorem preserve this bound.

For the upper bound, any fixed member in any one triple position has at most $N^{o(1)}$ completions. In fact division by $t$ gives an equation $\pm1/y\pm1/y'=v$ for two entries in $B$ with $v\ne0$ fixed, so the [fixed coefficient bound (4)](poisson-counts-of-products-at-the-transition.md#two-estimates-on-a-new-entry) applies. This proves $Q=N^{1+o(1)}$.

## Counting the fully partitioned solutions

Fix the $3m$ positive and $3m$ negative positions. No signed pair of distinct elements of $D$ can sum to zero modulo $p$. A signed triple summing to zero modulo $p$ must have mixed signs. Indeed three positive entries have sum strictly between zero and $p$. A mixed-sign sum belongs to $(-p,p)$, so any such vanishing triple gives exactly the integer relation $a+b=c$.

A partition entirely into vanishing triples therefore has $m$ blocks of type $(+,+,-)$ and $m$ of type $(-,-,+)$. The number of partitions of the positions with these types is $`P_m`$. To count them, permute the positive and negative positions separately into slots for labeled blocks, divide by two for each same-sign pair, and divide by $m!$ for the labeling of each type. Within each resulting block order the two same-sign positions by their original indices. This gives exactly $Q$ assignments per block.

For a given partition, $Q^{2m}$ assignments are available before imposing distinctness between blocks. For a coincidence between two blocks, assigning one fixes an entry of the other. By the fixed-entry bound the total loss is at most $O(m^2)Q^{2m-1}N^{o(1)}$.

For a distinct assignment admitting a second partition, one of the new triples differs from every original block. It cannot share two entries with any one block, since these two signed entries would force the third signed entry to be identical, contrary to distinctness. Thus it uses three different original blocks. After fixing the first two blocks it specifies one entry of the third, allowing at most $N^{o(1)}$ completions there. Over all choices of this triple, at most $O(m^3)Q^{2m-1}N^{o(1)}$ assignments to the original partition have this problem. These estimates apply uniformly for $m=O(g)$. Consequently the number of distinct solutions admitting such a partition is

~~~math
                   P_m Q^{2m}(1+O(N^{-1+o(1)})).                    \tag{4}
~~~

## The solutions left over

First count tuples whose signed reciprocal relation after division by $t$ is exact in the lift field. This includes all tuples if $6mT\le\ln p$, since the cleared log norm bound $(6m-1)T+d\ln(6m)$ is then less than $\ln p$.

In any tuple without a full partition, remove vanishing triples modulo $p$ successively. Each is exact upstairs because $`2T+d\ln 3<\ln p`$. Suppose $k>0$ positions remain. The relation there is exact upstairs and has no vanishing pair or triple. Remove any vanishing four-term blocks upstairs. Each costs at most $N^{1+o(1)}$ assignments by the [four-entry bound](constructing-reciprocal-relations-in-the-binary-set.md#counting-four-entries-in-varying-fields), absorbing the prescribed signs into the entries. A nonempty remainder satisfies the [uniform saving without short subsum zeros](a-uniform-saving-for-reciprocal-relations-without-short-subsum-zeros.md#an-exponent-strictly-below-one-third) in the number field. Thus the total cost on those $k$ positions is at most $N^{(1/3-c)k}$ for some absolute $c>0$, decreasing it to absorb the four-term costs.

The choices of all blocks and positions cost at most $\exp(O(m\ln(2m)))=N^{o(1)}$, since $m=O(g)$ and $g=O((\ln n)^3)$. For each choice the ratio to $Q^{2m}$ is at most

~~~math
            Q^{-k/3}N^{(1/3-c)k}=N^{-(c-o(1))k}.
~~~

This gives the required power saving over (4), including when $m$ grows. It proves the first range in (1).

## The larger range at typical primes

Use the [prime averaging argument](covering-the-prime-cycle-by-reciprocals-alone.md#averaging-at-the-original-prime-size). Put $`P_0=n\ln2`$ and $`S_*=ns_j`$. There are $`\exp(o(S_*))`$ possible lift polynomials and at least $`\exp(P_0-o(S_*))`$ primes in the bit interval realizing an exact minimizer. For a fixed lift polynomial take all tuples of $6m$ nonzero binary readings upstairs whose balanced reciprocal sums differ. Each tuple can become a solution at some root over at most $O(1)$ primes of this bit length. Indeed the cleared nonzero norm has log size at most $`(6m-1)T+d\ln(6m)=O(P_0)`$ for $m=O(g)$.

Thus the fractions of tuples becoming such solutions at any root, summed over primes, are $O(1)$ for each polynomial and $m$. Take $`E=o(S_*)`$ tending to infinity sufficiently rapidly to dominate both log losses above and $\ln n$. Discard primes at which any such fraction exceeds $e^E/p$. There are at most $`\exp(P_0-E+o(E))`$ discarded primes, accounting also for the $O((\ln n)^3)$ choices of $m$. This is negligible even among primes admitting a minimizer.

For every remaining input and $t$ the total number of solutions that fail to lift is at most $e^E N^{6m}/p$, since each tuple of denominators determines at most one integer tuple. For $m\le(1-\rho)g/4$,

~~~math
              \ln\left(\frac{e^E N^{6m}}{p Q^{2m}}\right)
                   \le (4m+o(m))S-\ln p+E
                   \le -(\rho+o(1))\ln p .
~~~

The ratio therefore decays faster than any fixed negative power of $N$, since $g\to\infty$. Combining it with the count upstairs proves the second range.
