# When a prime-field subset sum is fixed by Frobenius before reduction

Let $`m=\ell^a`$ be a prime power, $`p\ne\ell`$ prime, $`f=\mathrm{ord}_m(p)`$ and $`J=\varphi(m)/f`$. Choose a subset of the $`m`$th roots of unity in $`\overline{\mathbb F}_p`$ whose sum belongs to $`\mathbb F_p`$. Delete every full fiber of the $`\ell`$th power map. This preserves the sum and gives the canonical subset $`E_0`$. Fix $`0<\delta<2\sqrt e`$ and suppose

~~~math
                 m^2/\varphi(m)\le(2\sqrt e-\delta)p^{2/J}.            \tag{1}
~~~

For prime $`m`$ one can use $`m`$ on the left. There exists $`c_\delta>0`$ such that **$`E_0`$ is itself Frobenius invariant** whenever $`J<c_\delta\sqrt{\log p}`$. In particular this applies for each fixed index at every sufficiently large prime. For prime conductors it also applies whenever $`\log m>C_\delta\sqrt{\log p}`$. Here and below all logarithms are natural.

## Using the ramified prime together with the reduction prime

Choose a primitive complex $`m`$th root $`\zeta`$ lifting the chosen residue root, write $`w`$ for the sum of the lifted members of $`E_0`$, and take $`\sigma(\zeta)=\zeta^p`$. In $`K=\mathbb Q(\zeta)`$ let $`K_0`$ be the fixed field of $`\langle\sigma\rangle`$. Then $`[K_0:\mathbb Q]=J`$. Write $`w_1,\ldots,w_u`$ for the distinct $`\sigma`$-conjugates of $`w`$. The bounded-orbit theorem gives $`u\le U_\delta`$ under (1), and the same orbit length for $`E_0`$. The $`w_i`$ all reduce to the same element at a chosen place of $`K`$ above $`p`$. [Bounded orbits, variance and canonical representatives](frobenius-orbits-of-subsets-with-a-prime-field-sum.md)

Assume $`u>1`$ and set $`z_i=u w_i-\sum_jw_j`$. Some elementary symmetric function $`s_k`$ of the $`z_i`$ is nonzero, since otherwise the polynomial having them as roots would be $`T^u`$. It is an algebraic integer in $`K_0`$, with $`2\le k\le u`$ because $`\sum_i z_i=0`$. At the chosen $`p`$-prime all $`z_i`$ vanish modulo the prime ideal. Thus $`s_k`$ has valuation at least $`k`$ there, which remains at least $`k`$ in $`K_0`$ since $`p`$ is unramified. At the unique prime above $`\ell`$ each $`m`$th root reduces to one, so every $`w_i`$ reduces to the same integer $`|E_0|`$. Consequently $`s_k`$ vanishes there as well. In particular, for its nonzero absolute norm from $`K_0`$,

~~~math
                             \ell p^k\le |N(s_k)|.                      \tag{2}
~~~

For an embedding $`\tau`$ of $`K_0`$, extend it to $`K`$ and let $`V_\tau`$ be the variance of the $`u`$ numbers $`\tau w_i`$, meaning their average squared distance from their mean. This is independent of the extension because $`\langle\sigma\rangle`$ permutes the orbit. The mean of $`V_\tau`$ over the embeddings is at most $`m^2/(4\varphi(m))`$, or $`m/4`$ at prime conductor. Indeed subtracting the mean on each orbit minimizes squared distances, and the cited Fourier bound gives the stated bound with a common center. Bounding the elementary symmetric function by the one on the absolute values and applying Maclaurin's inequality followed by the quadratic mean inequality gives

~~~math
         |\tau s_k|\le \binom uk u^k V_\tau^{k/2}.
~~~

Apply the arithmetic mean bound to the product of the $`V_\tau`$, then (1). Comparing with (2) gives $`\ell\le C_\delta^J`$, since $`u\le U_\delta`$. For prime conductor $`\ell=m`$, (1) implies $`J\log(m/(2\sqrt e))\le2\log p`$, proving the large-conductor assertion.

For arbitrary prime powers, the canonical layer argument gives a further reduction. Put $`i=Ju`$, the index of $`\langle p^u\rangle`$ in the units modulo $`m`$. All selected roots have order dividing $`\ell^b`$, where $`b`$ is the lowest level at or above $`h_0`$ through which membership in this subgroup factors. Here $`h_0=1`$ at odd $`\ell`$ and $`h_0=\min(2,a)`$ at two. The cyclic principal kernel at level $`h_0`$ has intersection with the subgroup equal to the principal kernel at level $`b`$, so $`\ell^{b-h_0}\le i`$. It follows that $`\ell^b\le 4\ell Ju`$. Each conjugate of $`w`$ has modulus at most this number. Thus $`|N(s_k)|\le(C_\delta\ell J)^{Jk}`$ by the triangle inequality. Combining with (2) and $`\ell\le C_\delta^J`$ gives $`\log p=O_\delta(J^2)`$ whenever $`u>1`$, as claimed. [Layer calculation](frobenius-orbits-of-subsets-with-a-prime-field-sum.md#recovering-a-subset-from-its-complex-sum)

## All scalar values at index two

Let $`J=2`$ and $`\ell`$ be odd. At all sufficiently large $`p`$ satisfying (1), the possible scalar sums are exactly

~~~math
                0,\quad \pm1,\quad \pm y,\quad \pm(y+1),
       \qquad  y=\frac{-1+\sqrt{\ell^*}}2,\qquad
                \ell^*=(-1)^{(\ell-1)/2}\ell.                          \tag{3}
~~~

The square root is taken in $`\mathbb F_p`$ and either choice gives the same set. Indeed $`E_0`$ is invariant under the index-two subgroup. This subgroup contains the full principal kernel at level one, since that kernel has odd prime-power order. The layer argument puts every member of $`E_0`$ among the $`\ell`$th roots. There the subgroup fixes the root one and has two further orbits, on the nonzero square and nonsquare exponents. Their sums $`\eta_+,\eta_-`$ add to $`-1`$. Their difference $`g`$ has $`g^2=\ell^*`$ already in characteristic zero. To see this, write $`\chi`$ for the quadratic character and $`g=\sum_{j\ne0}\chi(j)\zeta_\ell^j`$. Then $`\bar g=\chi(-1)g`$. Expanding $`g\bar g`$ and writing its two nonzero indices as $`t v,v`$ gives $`\ell-1`$ at $`t=1`$ and a total of $`1`$ at all remaining $`t`$, by summing over $`v`$ and using $`\sum_{t\ne0}\chi(t)=0`$. Thus $`g\bar g=\ell`$. Reduction gives the two periods in (3). All displayed values occur by using the corresponding orbits and optionally the root one, with a full group giving the same value as the empty subset.

## Square-root growth for at least half of the eligible scalars

Put $`n=\lceil\log_2p\rceil`$ and $`T_p=\sqrt p/(\sqrt{\log p}\log\log p)`$. For a residue $`z`$, let $`K_p(z)`$ be the reciprocal collision probability for two independent fair binary sums on $`1,z,\ldots,z^{n-1}`$. Cauchy–Schwarz bounds the ordinary support size from below by $`K_p(z)`$. On a single set of primes of relative density one, for every sufficiently large $`p`$ and **every** $`z`$ of order at least $`n`$ with $`K_p(z)\le T_p`$,

~~~math
                       K_p(z+1)\ge (1-o(1))\,2^n/T_p.                  \tag{4}
~~~

The error is uniform. The same proof with the native translate of opposite sign gives the bound at $`z-1`$. Complementing the odd-position bits also preserves each support size and collision probability on changing the sign of a multiplier.

To prove (4) use the square-root inverse. Every such $`z`$ lifts to an integral nontorsion unit $`\alpha`$ from a common list of $`\exp(O(n/\log n))`$ minimal polynomials on the dyad $`2^{n-1}<p<2^n`$, each of degree less than $`n`$ and absolutely bounded Mahler measure. [Inverse and collision probability transfer](../2026-12-16/an-abelian-height-bound-for-sums-from-small-multiplicative-subgroups.md#no-abelian-power-at-a-small-binary-count)

Write $`K_n`$ for the characteristic-zero reciprocal collision probability. For both $`\beta=\alpha,\alpha+1`$ one has

~~~math
      0\le K_p(\bar\beta)^{-1}-K_n(\beta)^{-1}\le p^{-1+o(1)}            \tag{5}
~~~

simultaneously on a density-one set of primes, where $`\bar\beta`$ denotes reduction at the chosen place. In fact both lists have $`\exp(O(n/\log n))`$ members including all conjugates. For a random binary word difference $`D`$ of length $`n`$, every nonzero $`D(\beta)`$ has absolute norm with logarithm at most $`n\log n+n\log M(\beta)=O(n^2)`$: the translate satisfies $`M(\alpha+1)\le 2^{\deg\alpha}M(\alpha)`$. For all residues at primes in the dyad a new collision must divide this norm. Sum the indicator over primes and then average over words and sum over the list. Markov's inequality outside $`O(2^n/n^3)`$ primes gives the bound $`2^{-n}\exp(O(n/\log n))`$ uniformly for the new-collision probabilities, proving (5).

The native inequality $`K_n(\alpha)K_n(\alpha+1)\ge2^n`$ applies since $`\alpha`$ is a nontorsion unit, excluding zero inputs and the torsion exception $`\alpha^2+\alpha+1=0`$. The first comparison in (5) gives $`K_n(\alpha)\le(1+o(1))T_p`$. The second gives $`K_p(z+1)^{-1}\le (1+o(1))T_p/2^n+p^{-1+o(1)}=(1+o(1))T_p/2^n`$. This proves (4). [Native consecutive-input inequality](../2026-12-15/the-product-of-two-full-width-binary-counts-at-a-rational-difference.md#a-native-collision-estimate-in-both-inputs)

Call a scalar eligible if its multiplicative order is at least $`n`$. In (3) nonzero scalars come in sign pairs. If both pairs $`\{\pm y\}`$ and $`\{\pm(y+1)\}`$ are eligible, (4) forces at least one entire pair above $`T_p`$. The same assertion for eligible members alone holds when only some signs are eligible, as follows. The orders of $`z`$ and $`-z`$ can differ by a factor of two. If **any** of the four scalars is ineligible and nonzero, its order is less than $`n`$. This scalar lifts to a root of unity of order less than $`n`$. Each of the four then lifts to that root of unity, its negative, or a translate of either by $`1`$ or $`-1`$. The catalogue of all these abelian integers has $`O(n^2)`$ elements and bounded absolute logarithmic heights, so the abelian catalogue estimate gives $`K_p>T_p`$ for each eligible member. This estimate uses the inverse collision count itself: at $`K_p\le T_p`$ the inverse theorem excludes a native source with an abelian power, and the same resultant count rules out a common reduction of any member of this small catalogue. If a scalar in (3) is zero, all four have order at most two whenever nonzero. For sufficiently large $`p`$ with $`p\ne\ell`$, the two sign pairs, when eligible, are disjoint since $`2y+1\ne0`$. Hence **at least half the eligible distinct scalars have support larger than $`T_p`$**, without a conductor cap. This conclusion allows one sign pair to be slow. [Abelian catalogue count](ordinary-subset-growth-for-iterated-sums-products-and-radicals-in-a-prime-field.md#when-the-multiplier-is-itself-an-ordinary-subset-sum)

## The loss at a neighbor in terms of the observed collision count

The bound (4) sharpens uniformly to

~~~math
                 K_p(z)K_p(z+1)\ge(1-o(1))2^n                          \tag{6}
~~~

under its same hypotheses. For a sufficiently small absolute $`c>0`$ there is also the following bound when $`B=\log K_p(z)\le cn`$. Set $`D=B/\log(2+n/B)`$. Then

~~~math
          \log\frac{p}{K_p(z+1)}
              \ll \log n+\frac{D}{\log(2+D)}.                           \tag{7}
~~~

In particular the loss in the neighbor's logarithmic count is $`o(B)`$ uniformly in this range. Both statements allow $`z-1`$ in place of $`z+1`$ by working directly with the translate $`\alpha-1`$ and the native product inequality at that sign.

To see the improvement, take $`B\le cn`$. The negative log of the largest atom of the fair binary word is at most $`B`$, because the collision probability is the mean atom size under the word distribution. The inverse theorem at the observed atom gives a nontorsion integral unit source $`\alpha`$ of degree $`O(D)`$ with $`\log M(\alpha)=O(B/n)`$, after choosing $`c`$ sufficiently small. Its cyclotomic alternative forces negative log atom $`\gg n`$ at order at least $`n`$. Also $`B\gg n/(\log(2n))^3`$ uniformly, by the Dobrowolski bound at degree at most $`n`$ and $`\log M(\alpha)\ll B/n`$; bounded degrees are covered by the bounded-measure coefficient bound and Kronecker's theorem. [Observed-atom inverse and cyclotomic alternative](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

Split $`B`$ into dyadic ranges using their upper endpoints. The bounded-measure census at degree $`O(D)`$ now costs $`\exp(O(D/\log(2+D)))`$ per range, since replacing $`B`$ by its next dyadic endpoint changes $`D`$ by at most an absolute factor. In the norm argument for (5), apply Markov separately on each range, discarding at most $`O(2^n/n^4)`$ primes per range. All polynomial factors in $`n`$, including the degree and the number of conjugates, can be included as an additive $`O(\log n)`$ in the exponential. The simultaneous additive error in the collision probabilities at all reductions of all these sources and their two translates is at most

~~~math
             p^{-1}\exp\!\left(O\left(\log n+D/\log(2+D)\right)\right)
                       =p^{-1}\exp(o(B)).                              \tag{8}
~~~

There are only $`O(\log n)`$ ranges. All polynomials below the deterministic degree and measure caps on a range enter the prime sieve before any multiplier or source is selected. [Bounded-measure polynomial census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For sufficiently small $`c`$, neither $`\alpha+1`$ nor $`\alpha-1`$ can be a root of a nonzero signed binary difference after discarding initial zero coefficients. Otherwise there would be a sequence of nontorsion units with log measure tending to zero and one of the two signed shifts a signed-word root. Their degrees tend to infinity by bounded-degree finiteness, and their absolute heights tend to zero. Bilu equidistribution gives conjugates approaching $`1`$ and $`-1`$. The shifted root would therefore have a conjugate of absolute value below $`1/2`$, contradicting geometric domination in the reciprocal signed polynomial with leading and constant coefficients of modulus one. Thus $`K_n(\alpha\pm1)=2^n`$, and (8) proves (7). [Shift exclusion and Bilu's theorem](../2026-12-16/the-original-binary-rates-after-testing-every-short-rational-translate.md)

In the range $`B\le cn`$, (7) gives $`K_p(z)K_p(z+1)\ge p\exp(B-o(B))`$. In the remaining range $`B>cn`$, the error $`p^{-1+o(1)}`$ in (5) is already $`o(K_p(z)/2^n)`$. It is also $`o(1/K_p(z))`$ since $`K_p(z)\le T_p`$. Thus $`K_n(\alpha)\le(1+o(1))K_p(z)`$ and the native product bound gives (6). This proof applies equally to $`\alpha-1`$ and yields both signs, independently of the orders of the translated residues.
