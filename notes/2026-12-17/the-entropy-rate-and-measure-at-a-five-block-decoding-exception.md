# The entropy rate and measure at a five-block decoding exception

Let $`n=\lceil\log_2p\rceil`$ and $`L=\ln p`$. For $`x\in\mathbb F_p^\times`$ of order at least $`n`$, let $`X=\sum_{j=0}^{n-1}B_j x^j`$ for independent fair bits. Write $`H_x`$ for its Shannon entropy in nats, $`\kappa_x`$ for its collision probability and $`Y`$ for the number of its distinct values. For $`k`$ independent copies, the receiver observes the single ordinary sum $`W=\sum_{i=0}^{k-1}x^{in}X_i`$ and tries to guess the whole tuple. Write $`s_k`$ for the best success probability. The finite group question asks whether one fixed $`k`$ makes this probability at most $`1/\lceil\exp((\ln(2n))^2)\rceil`$ uniformly on a density-one set of primes. Five is the first possible value. [Ordinary block criterion and its arithmetic consequences](the-decoding-threshold-for-separated-ordinary-subset-sums.md#one-guess-from-an-unbroken-ordinary-word)

**Five-block bound.** Take $`\eta=10^{-8}`$ and $`u=11486997/10^7`$. On a set of primes of relative natural density one, at every sufficiently large prime and every eligible multiplier, both

~~~math
                 Y\ge p^{1/5+\eta},\qquad s_5\le p^{-\eta}
~~~

hold outside the roots of an explicit class of catalogue polynomials. They are monic irreducible reciprocal unit polynomials of bounded log Mahler measure and obey the following degree and measure restrictions.

~~~math
      56\le d\lt n/13,\qquad M\lt 1.1486997,\qquad
      M\ge 2^{1/5}\ \Longrightarrow\ d\lt n/600000 .
~~~

There are $`\exp(O(L/\ln L))`$ candidate roots on the dyad per prime, including the degree factor. The assertion is an alternative. It assigns no violation to a polynomial merely because its degree and measure lie in this range. In particular, if all nontorsion units have measure at least $`1.1486997`$, the uniform five-block condition holds. If the degree-ten benchmark is optimal, the least successful number of blocks is exactly five.

## What a small Shannon entropy transfers to characteristic zero

For a nontorsion algebraic unit $`\alpha`$, write $`H_n(\alpha)`$ for its fair entropy at width $`n`$ and $`a(\alpha)=\inf_n H_n(\alpha)/n`$ for its entropy rate. Set $`a_*=\inf_\alpha a(\alpha)`$. On a density-one set, with absolute constants $`c,C>0`$, each eligible $`x`$ with $`H_x\le L/3`$ admits a nontorsion catalogue source, and at **every** such marking source,

~~~math
                    0\le H_n(\alpha)-H_x\le C e^{-c n}.                 \tag{1}
~~~

Thus even a sparse set of heavily weighted endpoints may be transferred, without a cutoff on the size of the full support. In particular, uniformly on these primes,

~~~math
                         H_x\ge n a_*-C e^{-c n}.                         \tag{2}
~~~

For the proof use the inverse theorem at width $`n-1`$. The reciprocal collision probability there is at most $`\exp(H_x)`$, below its square-root threshold whenever $`H_x\le L/3`$. The dyadic catalogue has $`\exp(O(L/\ln L))`$ sources, each of degree below $`n`$ and bounded log measure. At the eligible marks the torsion sources can be excluded on a density-one set. For every marking map $`\alpha\mapsto x`$, the difference $`\kappa_x-\kappa_\alpha`$ counts unequal native endpoints reducing to the same residue in two independent fair words. Uniformly over the catalogue it is at most $`\exp(-L+O(L/\ln L))`$ outside a further density-zero set. Indeed for each fixed pair of unequal endpoints its difference has log absolute norm at most $`d\ln n+n\ln M(\alpha)`$. Average the prime-divisor bound over the original bit strings, sum over the catalogue and apply Markov on the dyad. [Square-root inverse and catalogue](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve) · [Weighted one-block comparison](the-decoding-threshold-for-separated-ordinary-subset-sums.md#how-many-multipliers-remain-for-five-blocks)

The same sieve gives a transfer estimate at **every catalogue marking** of an eligible multiplier. For a native endpoint $`A`$ of law $`\mu`$, let $`I=-\ln\mu(A)`$. For a map $`f`$ let $`\nu`$ be the image law of $`X=f(A)`$ and put $`D(A)=\nu(f(A))-\mu(A)`$. Then $`D(A)\ge0`$ and $`\mathbb E D(A)=\kappa_x-\kappa_\alpha`$. For every real $`\lambda`$,

~~~math
 H_x\ge \mathbb E\min(I,\lambda)
          -\ln\!\big(1+e^\lambda(\kappa_x-\kappa_\alpha)\big).          \tag{3}
~~~

Indeed $`\mu(A)+D(A)\le\max(\mu(A),e^{-\lambda})(1+e^\lambda D(A))`$. Taking negative logarithms, averaging and using Jensen's inequality proves (3).

Write $`h=H_n(\alpha)`$ for the fair native endpoint. It has $`h\le n\ln2<L+\ln2`$ and $`\mathop{\mathrm{Var}}I\le2h`$. Since clipping at $`\lambda`$ is $`1`$-Lipschitz, $`\mathbb E\min(I,\lambda)\ge\min(h,\lambda)-\sqrt{2h}`$. Take $`\lambda=L-C_0L/\ln L`$ with $`C_0`$ above the constant in the uniform sieve bound. Equation (3) yields $`H_x\ge h-O(L/\ln L)`$ on the whole catalogue, even when $`h/L`$ tends to one. For a single fixed source the weighted norm argument instead gives $`\kappa_x-\kappa_\alpha\le p^{-1}(\ln p)^{O(1)}`$ on a density-one set, at every reduction there. Taking $`\lambda=L-C_\alpha\ln L`$ gives $`H_x\ge h-O_\alpha(\sqrt L)`$. [Fixed-source sieve](the-decoding-threshold-for-separated-ordinary-subset-sums.md#one-guess-from-an-unbroken-ordinary-word) · [Information variance and exponential tails](shannon-scale-exponential-tails-for-a-fair-binary-sum.md)

More sharply, fix $`0<\epsilon<1`$. Whenever $`H_x\le(1-\epsilon)L`$ at a catalogue marking, the preceding global bound gives $`h\le(1-\epsilon/2)L`$ for sufficiently large $`p`$. Take $`\lambda=(1-\epsilon/4)L`$. The upper information tail makes $`\Pr(I>\lambda)\le\exp(-c_\epsilon L)`$ and $`I\le n\ln2`$, since each positive atom has mass at least $`2^{-n}`$. Thus $`h-\mathbb E\min(I,\lambda)\le n\ln2\,e^{-c_\epsilon L}`$. The logarithmic loss in (3) is also exponentially small by the sieve. This proves (1), with constants depending on $`\epsilon`$, at every catalogue marking throughout this larger range. In particular the inverse theorem itself guarantees a marking for every $`H_x\le(1/2-\epsilon)L`$ with $`0<\epsilon<1/2`$, since the shorter-width inverse collision probability is at most $`e^{H_x}`$. This proves the original $`L/3`$ statement as a special case.

For any fixed nontorsion unit $`\alpha`$ the loss in fact satisfies $`H_n(\alpha)-H_x=O_\alpha(\ln L)`$ on a density-one set, at every reduction there. If two distinct binary words of some common length $`m`$ give the same native endpoint, then $`H_m(\alpha)<m\ln2`$. By subadditivity $`H_n(\alpha)\le \lfloor n/m\rfloor H_m(\alpha)+(m-1)\ln2\le(1-\epsilon_\alpha)L`$ eventually. The preceding clipped estimate, using the fixed-source sieve, then gives exponentially small loss. If every native word has a different endpoint at every width, $`I=n\ln2`$ is deterministic. Taking $`\lambda=L-C_\alpha\ln L`$ in (3) proves the stated logarithmic bound directly. In the latter case this also gives $`Y\ge p/(\ln p)^{O_\alpha(1)}`$ at every such reduction.

Since $`H_n(\alpha)\ge n a(\alpha)`$ by subadditivity, (1) proves (2) at these marks. At the other marks $`H_x>L/3`$ already suffices for large $`p`$, since the degree-ten Salem unit $`\tau`$ gives $`a_*\le\ln\tau<(\ln2)/3`$ by the algebraic endpoint bound. Conversely, given any $`\epsilon>0`$ choose a fixed unit with $`a(\alpha)<a_*+\epsilon/2`$. At completely split primes the fair modular entropy is at most the native $`H_n(\alpha)=n(a(\alpha)+o(1))`$. Completely split primes have positive relative density, and discarding those where the reduction has order below $`n`$ costs density zero by taking norms of the first $`n`$ powers minus one. This gives a positive-density family with $`H_x/n<a_*+\epsilon`$. Thus (2) has the optimal leading rate even after discarding any density-zero set. [Algebraic endpoint bound and split-prime argument](https://arxiv.org/pdf/1810.13363#page=4)

For the unbroken $`k`$-block experiment, the entropy inequality gives at **every** prime and every multiplier

~~~math
 s_k\le\exp\!\left(-\frac{(kH_x-L)_+^2}{4kH_x}\right).
~~~

Together with (2) this resolves the strict supercritical side for the original contiguous blocks. If $`k a_*>\ln2`$, then $`s_k\le p^{-c_k}`$ uniformly at all eligible marks on a density-one set, for some $`c_k>0`$. If $`k a_*<\ln2`$, choose a fixed unit with $`k a(\alpha)<\ln2`$. At a positive-density family of split primes the unbroken-word carry bound gives success at least an inverse power of $`n`$, violating the target. A fixed unit with $`k a(\alpha)=\ln2`$ also violates the test by the critical estimate below. Thus if any unit attains $`a_*`$, the test holds exactly for $`k a_*>\ln2`$. When $`k a_*=\ln2`$ and no unit attains the infimum, these arguments leave the uniform test open. The same comparison shows that every five-block violation on the density-one set has

~~~math
                 5 H_n(\alpha)\le L+O(\sqrt n\ln n)
~~~

for each of its marking sources, by the all-prime entropy upper bound on a violation and (1). [Five-block information threshold](shannon-scale-exponential-tails-for-a-fair-binary-sum.md#the-probability-of-recovering-independent-endpoints) · [Polynomial carry bound at a fixed source](the-decoding-threshold-for-separated-ordinary-subset-sums.md#one-guess-from-an-unbroken-ordinary-word)

## A fixed source exactly at the entropy threshold

Fix a nontorsion algebraic unit $`\alpha`$ with log measure $`H`$, entropy rate $`a`$ and $`s`$ conjugates on the unit circle. Suppose $`ka=\ln2`$ for a fixed integer $`k\ge2`$. Put $`c=sa/(2H)`$ and $`b=s(k-1)/2`$. On a positive-relative-density set of primes splitting completely in the normal closure, every reduction $`x`$ of $`\alpha`$ is eligible and satisfies

~~~math
 s_k(p,x)\gg_{\alpha,k}
 \frac{1}{n^{1+c+b}(\ln(2n))^{1+b}}.
~~~

In particular the superpolynomial one-guess test forces $`ka(\alpha)>\ln2`$ for each fixed nontorsion unit. This estimate supplies an exponent for a critical source. Optimality of the exponent is open.

Let $`A`$ be the native full endpoint of the $`kn`$ fair sites and $`\mu`$ its law. The carry entropy estimate gives $`H_{kn}(\alpha)\le kna+c\ln(kn)+O_\alpha(1)`$. Choose a constant $`K`$ depending on $`\alpha,k`$ such that $`\lambda=n\ln2+c\ln n+K\ge H_{kn}(\alpha)+1`$ for all sufficiently large $`n`$. Let $`T`$ consist of atoms of mass at least $`e^{-\lambda}`$ and put $`m=\Pr(A\in T)`$. Since the information is nonnegative, Markov gives $`m\ge1-H_{kn}(\alpha)/\lambda\ge1/\lambda\gg1/n`$. All of these data are fixed on a dyad $`2^{n-1}<p<2^n`$. [Finite-width entropy and the neutral dimension](the-neutral-dimension-in-the-fair-entropy-cost-of-a-carry.md#peeling-the-last-block)

Apply the fixed-source sieve to two independent draws from the **conditional law on $`T`$**. For distinct native endpoints the difference is represented by a signed word of length $`kn`$, whose absolute norm has logarithm at most $`d\ln(kn)+(kn-1)H=O_{\alpha,k}(n)`$, with $`d=\deg\alpha`$. Thus summing over primes the prime weight $`\ln p`$ times the maximum probability of an unequal native pair coinciding at any one reduction costs $`O_{\alpha,k}(n)`$ on the dyad. Indeed prime divisibility of the norm controls the union over reductions before averaging over the pair. Markov discards $`O_{\alpha,k}(2^n/(n\ln(2n)))`$ primes. At every remaining reduction the conditional off-diagonal collision probability $`\delta_T`$ is at most $`n\ln(2n)/p`$.

For a received residue with a nonempty $`T`$-fiber, choose a native endpoint uniformly from that fiber. Under the conditional law every atom has mass at least $`e^{-\lambda}/m`$. The number of other $`T`$-atoms at the same residue as a sampled atom is at most $`m e^\lambda`$ times their total conditional probability. Its expectation is at most $`m e^\lambda\delta_T`$. Jensen's inequality for the reciprocal of the fiber size therefore gives unconditional success in identifying the true native endpoint of at least

~~~math
 \frac{m}{1+m e^\lambda\delta_T}
    =\frac{1}{m^{-1}+e^\lambda\delta_T}
    \gg_{\alpha,k}\frac{1}{n^{1+c}\ln(2n)} .
~~~

Here $`2^n<2p`$. Using the conditional law in the sieve keeps $`m^{-1}`$ additive in the last denominator.

For each of the $`k`$ native block endpoints keep the values whose centered unit-circle coordinates have modulus at most $`U=\sqrt{(c+4)n\ln(2n)}`$. The probability that any coordinate is omitted is $`O_{\alpha,k}(n^{-c-4})`$. Indeed each real or imaginary part is a sum of $`n`$ centered fair two-point variables with individual spacings at most one. The inequality $`\cosh v\le e^{v^2/2}`$ bounds its moment generating function at $`t`$ by $`e^{nt^2/8}`$. Applying exponential Markov to both tails at $`U/\sqrt2`$ bounds the complex tail by $`4e^{-U^2/n}`$. Thus the probability of guessing the native full endpoint correctly with all block coordinates retained is still $`\gg_{\alpha,k} n^{-1-c}/\ln(2n)`$.

Given this native full endpoint, peel the last block repeatedly. At every cut its possible retained values have diameter at most $`2U`$ at each neutral conjugate. At the remaining conjugates the diameter is bounded in terms of $`\alpha`$ alone, by using the lower blocks at expanding places and the last block at contracting places. The integer norm packing bound gives $`O_\alpha(\max(1,U^s))`$ choices per cut. The first block is determined after $`k-1`$ cuts. Reducing the resulting list and picking one tuple uniformly loses a factor of at most $`O_{\alpha,k}((n\ln(2n))^b)`$. The optimal decoder does at least as well. Removing reductions of order below $`n`$ costs density zero by the short-power norm estimate. This proves the assertion. [Embedding diameters and packing proof](the-neutral-dimension-in-the-fair-entropy-cost-of-a-carry.md#peeling-the-last-block) · [Split primes and the ordinary-block criterion](the-decoding-threshold-for-separated-ordinary-subset-sums.md#almost-consecutive-blocks-suffice-for-the-conjecture)

## Four groups of power progressions

For the numerical measure exclusion use the Gaussian bound on *pairs* of ordinary fair words. Put $`\Theta(s)=\sum_{j\in\mathbb Z}e^{-sj^2}`$. Whenever $`n\ge4d`$, the native collision probability satisfies

~~~math
 -\frac{\ln\kappa_\alpha}{n}\ge F(M)+\frac dn\ln\Theta(M^8/4),\qquad
 F(M)=\frac14\ln\frac{\Theta(1/4)}{\Theta(M^8/4)} .                    \tag{4}
~~~

Here $`M=M(\alpha)`$. To specialize the power-progression bound, choose $`e=[\mathbb Q(\alpha):\mathbb Q(\alpha^{4e})]`$ by iterating this index starting from one. The iterates form a divisibility chain bounded by $`d`$. With $`\beta=\alpha^{4e}`$ the product formula for Mahler measure gives $`M(\beta)=M^4`$. Divide the sites into four groups, each consisting of $`e`$ adjacent residue classes modulo $`4e`$. Hölder with four equal exponents on the native character torus replaces the one-bit squared Fourier factors by $`\cos^8(t/2)`$ inside each group. The $`e`$ progressions within a group have independent Haar characters since $`1,\ldots,\alpha^{e-1}`$ are independent over $`\mathbb Q(\beta)`$. On each progression, $`\cos^8(t/2)\le e^{-t^2}`$ for $`|t|\le\pi`$. The normalized discrete Gaussian characteristic function of parameter $`1/4`$ bounds this last function from above by Poisson summation. The triangular Gaussian bound on a length-$`l`$ progression is then

~~~math
                  \frac{\Theta(M^8/4)^{l-d/e}}{\Theta(1/4)^l}.
~~~

Indeed $`l\ge d/e`$ since $`n\ge4d`$. In coefficient space a vanishing polynomial is a multiple of the minimal polynomial of $`\beta`$. Reflect its roots inside the unit disk to give constant coefficient of absolute value $`M(\beta)`$ while preserving its modulus on the circle. Parseval then preserves the squared norm of each multiple, and successive summation over the $`l-d/e`$ free cofactor coefficients costs at most $`\Theta(M(\beta)^2/4)`$ per coefficient. Multiplying over the $`4e`$ progressions and taking fourth roots gives (4). [General finite Gaussian inequality and proof](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Write $`\lambda=(\ln2)/5`$. Since $`\Theta`$ decreases strictly, $`F`$ increases. For $`1\le M\le u`$, Poisson summation gives

~~~math
 F(M)=\ln M+\frac14\ln\frac{\Theta(4\pi^2)}{\Theta(4\pi^2/M^8)}
              >\ln M-\frac1{879998}.
~~~

Indeed $`u^8<3033/1000`$, $`\pi>3.14`$ and $`e^{13}>440000`$ give $`\exp(-4\pi^2/u^8)<1/440000`$. Bounding the positive theta tail by a geometric series gives the claimed correction. Integer powers give $`860000(u^5-2)>5u^5`$, which yields $`\ln u-\lambda>1/860000`$ by the elementary lower bound for the logarithm. Therefore $`F(u)>\lambda+1/860000-1/879998`$. If instead $`2^{1/5}\le M<u`$ and $`d\ge n/600000`$, the rank term in (4) is at least $`(\ln2)/600000`$, since $`\Theta(M^8/4)\ge\sqrt{4\pi/M^8}>2`$. This gives a margin over $`\lambda`$ of at least $`(\ln2)/600000-1/879998`$. Both margins exceed $`2\eta\ln2`$. The four-group measure cutoff was previously obtained for an injective map on all tuples under a short-prefix hypothesis. Here the collision margin bounds the optimal guess for the fair word, including on fibers with many representations, and retains an explicit degree term. [Earlier injective-map estimate](../2026-12-16/the-expanding-conjugates-and-height-of-an-injective-five-block-map.md#a-height-ceiling-for-all-signatures)

## Applying the bounds to the actual residue

If the reciprocal collision probability at width $`n-1`$ exceeds the inverse theorem's threshold $`\sqrt p/(\sqrt L\,\ln L)`$, the width-$`n`$ word already has $`\kappa_x\le \sqrt L\,\ln L/\sqrt p`$ by convolution. Otherwise use a marking source and the exponentially small additive error on $`\kappa_x-\kappa_\alpha`$ above.

To treat $`d\ge n/13`$, use the integral over consecutive power bases of size $`d`$. For $`v=d/n\le1/4`$ it gives

~~~math
 -n^{-1}\ln\kappa_\alpha\ge(v/2)\ln(3/v-2).
~~~

The right side is increasing on $`0\lt v\le1/4`$ and at $`1/13`$ equals $`(\ln37)/26>\lambda+2\eta\ln2`$. For $`d\ge n/4`$, the first $`d`$ independent powers give $`-n^{-1}\ln\kappa_\alpha\ge(\ln2)/4`$ at the catalogue degrees $`d<n`$. [Consecutive-basis integral and monotonicity](the-decoding-threshold-for-separated-ordinary-subset-sums.md#how-many-multipliers-remain-for-five-blocks)

For $`d<n/13`$ the four-group bound applies. When both of the exclusions in (4) fail we must have $`M<u`$ and, if $`M\ge2^{1/5}`$, also $`d<n/600000`$. Units of measure below $`u`$ are reciprocal by Smyth's theorem and have degree at least 56 by the published low-degree bound, since $`u<\tau`$. These are the necessary restrictions in the theorem. [Nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169) · [Mossinghoff, Rhin and Wu, low-degree bound](https://doi.org/10.1080/10586458.2008.10128872)

In all the other cases $`\kappa_\alpha\le p^{-1/5-2\eta}`$, since $`n\ln2\ge L`$. Adding the sieve error still gives $`\kappa_x\le p^{-1/5-\eta}`$ for sufficiently large $`p`$. Cauchy–Schwarz gives $`Y\ge1/\kappa_x`$ and $`s_5\le\sqrt{p\kappa_x^5}`$, proving both conclusions. Extending the bound to the remaining reciprocal low-measure sources, or establishing uniform decay for some larger fixed number of blocks, is open.
