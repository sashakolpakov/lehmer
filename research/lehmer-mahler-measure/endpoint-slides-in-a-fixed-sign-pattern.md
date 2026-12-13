# Endpoint slides in a fixed sign pattern

Fix a list of $`u`$ signs $`\sigma_1,\ldots,\sigma_u\in\{-1,1\}`$. Choose $`i_1\lt\cdots\lt i_u`$ uniformly from the $`u`$-subsets of $`[0,p)`$. In the additive group $`G=\mathbb Z[\zeta_p]/(P(\zeta_p))`$, write $`g_i=\zeta_p^i`$ and form

```math
                    Y_\sigma=\sum_{j=1}^u \sigma_j g_{i_j}.
```

For a Dyck word this keeps the entire noncrossing matching fixed and randomizes only its endpoint positions. For Salem inputs approaching one, every such pattern, and indeed every ordered sign list of the same length, occupies at least $`|G|^{1-o(1)}`$ distinct residues at the good test primes. Its largest point probability is $`|G|^{-1+o(1)}`$, uniformly over the list. The elementary finite bound below also applies to other signatures. [Noncrossing matching and cube collision](one-balanced-subset-sum-count-for-the-cube-collision.md#a-noncrossing-matching-on-the-full-cycle).

## Adaptive selection of adjacent slides

Let $`P`$ be the monic minimal polynomial of a nontorsion algebraic unit, $`d=\deg P`$, $`R=|G|`$, and $`H=\log M(P)`$. Choose a root $`\beta`$ with $`h=\log|\beta|>0`$. Take a prefix length $`1\le n\le p`$ satisfying

```math
                    p^d e^{(n-1)H}\lt R .
```

Set $`L=\lceil \log 2/(2h)\rceil`$, $`N=\lfloor n/2\rfloor`$. Let $`\gamma_L>0`$ be the unique solution of $`2e^{\gamma_L}+e^{L\gamma_L}=4`$. Then for every $`x\in G`$,

```math
             \Pr(Y_\sigma=x)
             \le \frac{e^{-N\gamma_L}}{2^{-p}\binom pu}.
```

First choose all positions independently with probability one half. Conditional on selecting exactly $`u`$, the support is uniform. Expose the number selected in every pair $`(0,1),(2,3),\ldots,(2N-2,2N-1)`$, together with all sites outside the pairs. Call a pair active if exactly one site was selected. Before conditioning on total size, its activation indicators are independent fair bits. The exposed counts determine the rank of each active site's sign in the ordered list whenever the total is $`u`$.

Scan pairs from the left. At an active pair reserve its fair left-or-right choice and skip the next $`L-1`$ pairs. At an inactive pair advance one place. Reveal the choices at unreserved pairs. The starting indices in the reserved set $`I`$ differ by at least $`2L`$. Their switch differences $`g_i-g_{i+1}`$ have distinct binary subset sums. Indeed a signed dependency would give the polynomial

```math
                  F(X)=(1-X)\sum_{i\in I}\epsilon_i X^i,
                  \qquad \epsilon_i\in\{-1,0,1\}.
```

At $`\beta`$ the largest nonzero power strictly dominates all preceding powers in modulus, since consecutive moduli grow by a factor at least two. Thus $`F(\beta)\ne0`$ for any nonempty relation. Its absolute norm is at most $`p^d e^{(n-1)H}`$ by the degree bound and the sum of its absolute coefficients. Vanishing in $`G`$ would make $`F(\beta)`$ divisible by $`\Phi_p(\beta)`$ in $`\mathbb Z[\beta]`$, of absolute norm $`R`$. This contradicts the prefix inequality. Multiplying any reserved switch by its assigned sign preserves distinctness.

If $`K`$ pairs were reserved, at most one of their $`2^K`$ equally probable placements can hit $`x`$. The joint probability of hitting $`x`$ and choosing $`u`$ positions is therefore at most $`\mathbb E 2^{-K}`$ under the original independent occupancies. Let $`a_j`$ denote this expectation for a scan of $`j`$ pairs. Conditioning on the first activity bit gives

```math
                  a_j=\tfrac12a_{j-1}+\tfrac14a_{j-L}
                  \quad(j\ge1),\qquad a_j=1\quad(j\le0).
```

The sequence $`e^{-j\gamma_L}`$ satisfies the same recurrence and dominates the initial values. This proves the finite bound.

## The exponent at a good Salem prime

Take $`P`$ to be a Salem minimal polynomial with root $`\lambda>1`$, so $`h=H=\log\lambda`$. Set $`u=2\lfloor p/4\rfloor`$. Along any hypothetical sequence $`H\to0`$, at the good test primes one has $`\log R=(1+o(1))pH`$ and $`d\log p=o(pH)`$. One may use $`n=\min(p,\lfloor(\log R-d\log p)/H\rfloor)`$, which is $`(1-o(1))p`$ and satisfies the strict prefix inequality. The conditioning cost is $`O(\log p)`$ on the logarithmic scale. [Test-prime window and norm estimate](counting-integer-cube-pairs-in-a-prime-period-ideal.md#passing-to-the-finite-prime-period-quotient).

The defining equation gives $`0<\gamma_L\le \log(2)/L`$ and $`L\gamma_L=\log(4-2e^{\gamma_L})=\log 2-\gamma_L+O(\gamma_L^2)`$ as $`L\to\infty`$. Consequently $`\gamma_L/2=H+O(H^2)`$. With absolute implied constants for small $`H`$ the finite result yields

```math
       nH-O(nH^2+\log p)
       \le -\log\max_{x\in G}\Pr(Y_\sigma=x)
       \le \log R .
```

The upper bound follows because the probabilities of the $`R`$ residues sum to one. This proves the claimed exponent for each prescribed pattern, and the support-size assertion follows by summing its point probabilities. It gives an upper bound for the probability of hitting zero. A lower bound for that particular atom does not follow from counting residues. The exponent obtained here still scales with $`H`$.

## A bound using all expanding embeddings

A second bound applies when the house is small compared with $`M(P)`$. For any $`k`$ disjoint adjacent pairs whose differences have distinct binary subset sums in $`G`$, reserve the slide in every active pair of this fixed family. Conditional on all pair counts and outside sites the same argument gives

```math
   \Pr(Y_\sigma=x)\le
   \frac{[z^u](1+z+z^2)^k(1+z)^{p-2k}}{\binom pu}
   \le \frac{(3/4)^k}{2^{-p}\binom pu}.
```

A pair with zero or two sites selected has one placement. A pair with one selected site has two placements and supplies a factor $`1/2`$ in the conditional bound, giving the middle coefficient one.

In a prefix of length $`n-1`$ the powers of an ordinary root of $`P`$ contain a set with distinct binary subset sums of size at least $`(n-1)\min(1,H/(2\log64))/10`$. Keep a larger parity class of its starting indices to obtain disjoint adjacent pairs. Signed relations among their differences lift from $`G`$ by the same norm bound as above, and $`1-\beta\ne0`$ transfers distinctness from the powers to their differences. Hence at the good primes on any sequence $`H\to0`$ the exponent for each fixed sign list of length $`2\lfloor p/4\rfloor`$ is at least $`(\log(4/3)/(40\log64)-o(1))pH`$, in every signature. [Dissociated-power density and its finite-prefix bound](periodic-dissociated-powers-and-the-mahler-gap.md).

## Counting the matching patterns that admit a zero placement

Take a Salem input at the good primes $`p\asymp d\log^{10}(3d)`$ above. Suppose $`H`$ tends to zero. Write $`t=\lfloor p/4\rfloor`$ and let $`\mathcal Z_p`$ consist of the Dyck words of length $`2t`$ for which at least one placement gives zero in $`G`$. With absolute implied constants one has

```math
           \frac{|\mathcal Z_p|}{{\rm Cat}_t}\ge e^{-O(pH^2)} .
```

Indeed $`nH=pH-O(pH^3)`$ at these primes. For each ordered sign word $`\sigma`$, the endpoint bound above gives $`\Pr(Y_\sigma=0)\le \exp(-pH+O(pH^2))`$. Its average over all Dyck words is the noncrossing collision probability $`E_p\ge\exp(-pH-O(pH^2))`$ by the exact-composition theorem. Dividing the average by the common upper bound gives the stated fraction. In particular an upper bound $`|\mathcal Z_p|/{\rm Cat}_t\le e^{-c pH}`$ for some absolute $`c>0`$ at an appropriate good prime for each sufficiently small candidate would prove a Salem gap. This criterion counts each feasible pattern once regardless of its number of placements. [Lower bound for the average at exact composition](the-leading-collision-exponent-at-exactly-balanced-composition.md).

There is also a local statement about the *order* of the signs. Sample uniformly from the disjoint balanced pairs that give zero. Choose one of the occupied sites uniformly as the first sign and read the $`2t`$ signs clockwise. At every prescribed set of $`k`$ sign ranks the resulting law is within $`O(\sqrt{k}\,H)`$ in total variation of $`k`$ independent fair signs. This includes ranks far apart on the circle.

To prove this, first read the signs from the usual cut at zero. Before conditioning on success their order is uniform on balanced words. Its probability density after conditioning is $`\Pr(Y_\sigma=0)/D_p`$ relative to that uniform law. The same uniform upper bound applies to its numerator, and the exact-composition theorem gives $`D_p\ge\exp(-pH-O(pH^2))`$. Randomly rotating the rank word preserves the reference law and its upper density bound. Relative to $`2t`$ independent fair signs, enforcing balance costs another factor $`O(\sqrt p)`$. Thus the relative entropy of the rotated word is $`O(pH^2+\log p)=O(pH^2)`$. Its law is invariant under rotations of the ranks. The cyclic-cover entropy inequality and Pinsker's inequality give the claimed bound. [Entropy inequality on prescribed sites](a-power-law-for-the-fixed-balanced-cube-collision.md#what-prescribed-sites-see-in-a-successful-relation).

## A test by ordinary polynomial division at any sufficiently large length

There is a stronger arithmetic requirement one can put on a feasible pattern. Let $`N`$ be any length with $`d\log(2N)\le NH^3`$, and here set $`t=\lfloor N/4\rfloor`$. Call a balanced sign word *realizable* if inserting zeros produces a polynomial of degree less than $`N`$ divisible by the Salem polynomial $`P`$, with precisely those ordered nonzero coefficients. With absolute constants for sufficiently small $`H`$,

```math
 \frac{\#\{\text{realizable balanced words}\}}{\binom{2t}{t}}
 \ge e^{-O(NH^2)} .
```

Indeed the upper bound from adaptive slides applies to ordinary evaluation at $`\lambda`$ on all $`N`$ sites. The dominance argument already gives distinct ordinary sums on the reserved pairs, so the norm condition is unnecessary. The probability of hitting ordinary zero for each fixed word is at most $`\exp(-NH+O(NH^2+\log N))`$. Averaging over all balanced words gives $`D_N^{\rm ord}\ge\exp(-NH-O(NH^2))`$ by the exact-composition theorem. Their quotient gives the stated bound. This applies at composite lengths as well.

Equivalently one can test noncrossing patterns by allowing a cyclic cut in their sign lists before inserting zeros and dividing by $`P`$. Cutting each realizable word just after a minimum of its partial sums gives a Dyck word having a realizable rotation. At most $`2t`$ words map to any one Dyck word. Since $`\binom{2t}{t}=(t+1){\rm Cat}_t`$, the fraction of Dyck words passing this stronger test is at least $`(t+1)/(2t)`$ times the realizable fraction. The rotation is necessary for ordinary division at the positive real root, where an unrotated Dyck word always has strictly negative evaluation.

On the larger prime window $`[d^2 e^{4/H},2d^2e^{4/H}]`$, at all but at most $`d/2`$ primes the bound for $`|\mathcal Z_p|/{\rm Cat}_t`$ improves to $`\exp[-O(pH e^{-\pi^2/(64H)})]`$. Divide the average lower bound with error $`O(pH e^{-1/(6H)})`$ by the uniform ordered-word upper bound with error $`O(pH e^{-\pi^2/(64H)})`$. The second error dominates since $`\pi^2/64<1/6`$. The same bound holds for the fraction of balanced sign lists admitting ordinary division at these primes, using the ordinary lower bound and the fact that an ordinary zero also vanishes in the quotient. [Uniform estimate for each ordered word](a-single-binary-layer-at-exponential-accuracy-in-prime-period-quotients.md#every-prescribed-ordered-sign-sequence). [Precise exact-composition estimate](the-leading-collision-exponent-at-exactly-balanced-composition.md#a-bounded-number-of-contracting-roots).

In particular there is a **single ordinary multiple** whose nonzero coefficients display every sign pattern of a specified length. Precisely, fix $`0<b<\pi^2/(64\log 2)`$ and put $`k=\lfloor b/H\rfloor`$. For every sufficiently small Salem input, at each of these good primes there is a nonzero $`F\in P\mathbb Z[X]`$ of degree less than $`p`$, with exactly $`t`$ coefficients of each sign and the others zero, such that its ordered list of nonzero coefficients contains all $`2^k`$ words of length $`k`$ as consecutive subwords. Consecutive here refers to sign ranks, so zero coefficients may lie between the signs in the polynomial.

Indeed in $`2t`$ fair independent signs a given word is absent with probability at most $`(1-2^{-k})^{\lfloor 2t/k\rfloor}`$ by testing disjoint blocks. Conditioning on balance costs $`O(\sqrt p)`$, and a union bound costs a factor of $`2^k`$. Since $`b\log 2<\pi^2/64`$, the rate $`2^{-k}/k`$ dominates $`H e^{-\pi^2/(64H)}`$ as $`H\to0`$. In this prime window $`p\ge e^{4/H}`$, so $`k+\log p=o(p\,2^{-k}/k)`$. The fraction omitting any word is therefore strictly smaller than the lower bound for the fraction realizable by ordinary division. This proves simultaneous occurrence in one polynomial. A proof that every such multiple omits even one subword at this scale would exclude a sequence of Salem numbers approaching one.
