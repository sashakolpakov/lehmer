# Recovering the algebraic edit threshold with one cyclic rotation

For a non-root-of-unity algebraic unit $\alpha$, let $d(\alpha)$ be the limiting expected fraction of edits needed to change a fair sign word into a ternary polynomial vanishing at $\alpha$. Set $`d_*=\inf_\alpha d(\alpha)`$. The positive lower bound $`d_*>0`$ is equivalent to Lehmer's conjecture. Here the infimum may be zero. An edit changes one coefficient to either of its other values in $`\{-1,0,1\}`$. Whenever two input words are drawn they are independent. All prime draws are independent of one another and of the inputs. A prime reading succeeds if the two repaired polynomials vanish at a common nonzero scalar of multiplicative order greater than $m^{4/3}$ modulo that prime. [Definition and gap equivalence](how-many-coefficients-of-two-random-sign-words-must-change-at-one-prime.md#exact-finite-cyclic-model-for-the-least-mean-distance)

There is a one-word version using a cyclic shift. Draw one full sign word of width $m$ and one $m$-bit prime. Allow a single budget of $\lfloor\eta m\rfloor$ edits. Require the repaired word and its cyclic rotation by $\lfloor m/2\rfloor$ positions to vanish at the same eligible multiplier. Its critical edit fraction is exactly $`d_*`$. The proof is below.

Each of the following two-word experiments also has critical edit fraction exactly $`d_*`$. The fraction is applied separately to each word. An $n$-bit prime is sampled uniformly from $[2^{n-1},2^n)$.

* Use two words of width $m$ and two $m$-bit primes. **The same two repaired words must work at both primes.** The scalar can be chosen separately at each prime.
* Use one word of width $\lfloor4m/5\rfloor$ and one of width $m$, and one $m$-bit prime.
* Use two words of width $m$ and one prime of $\lceil111m/100\rceil$ bits.

For every fixed $`0\le\eta<d_*`$ the success probability is exponentially small in $m$. For every fixed $`\eta>d_*`$ its liminf is positive. These statements give no boundary value at $`d_*`$. The first experiment isolates exact integral relations while retaining the two full input words. The last two need just one prime. In the third experiment the word lengths, edit budgets and order condition are exactly those of the original test.

There is also a bound for the original experiment with two full words and a single prime. Put $h(u)=-u\log u-(1-u)\log(1-u)$ with the usual endpoint values, $g(u)=h(u)+u\log2$, and let $\rho$ be the solution of $2g(\rho)=\log2$ in $(0,1/2)$. Let $\tau$ be the infimum of the positive tolerances at which this original experiment has positive liminf success probability. Then

```math
 \min\{d_*,\rho\}\le\tau\le d_*\le0.09653,\qquad
 \rho=0.08397325\ldots .
```

In particular the original threshold agrees with $`d_*`$ if $`d_*\le\rho`$, and in every case $`\tau\ge0.8699\,d_*`$. The upper bound uses the plastic number. [Certified upper bound](a-certified-sign-repair-bound-at-the-plastic-number.md)

## Common algebraic factors

Assume $`\eta<d_*`$, so in particular $\eta<0.09653$. An admissible repair gives a nonzero polynomial. After removing a monomial its leading and constant coefficients are units. Every noncyclotomic irreducible factor can thus be normalized to a monic polynomial $F$ of a nontorsion unit.

Fix $K\ge2$ for the moment. There are $\exp(o_K(m))$ monic irreducible candidates of degree at most $m$ and Mahler measure at most $K$, where the little-oh denotes a quantity sublinear as $m$ tends to infinity with $K$ fixed. For each such nontorsion factor the expected distance of a width-$`m`$ word from its ternary multiples is at least $`m d_*`$. Indeed, subadditivity makes the limit the infimum of the width-normalized means. By bounded differences, the chance the long word admits a repair at this factor is at most $`\exp[-2m(d_*-\eta)^2]`$. Sum over the candidates. [Bounded-measure count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

For $M(F)>K$ we need a different estimate. The number of width-$`m`$ ternary polynomials divisible by $F$ is at most $\exp[\epsilon_K m]$, with $\epsilon_K\to0$ as $K\to\infty$. To see this, choose a real polynomial $F^\sharp$ of the same modulus as $F$ on the unit circle and with constant coefficient of modulus $M(F)$. In the monic factorization replace $T-z$ by $1-\bar zT$ for $|z|<1$, leaving the outside roots as they are. If $V=FQ$ is ternary then the squared coefficient norm of $F^\sharp Q$ equals that of $V$ by Parseval and is at most $m$. Sum the Gaussian weight with this norm over all integral $Q$ with degree less than $m-\deg F$. Keeping the first $m-\deg F$ output coordinates, the map on the coefficients of $Q$ is triangular with diagonal of modulus $M(F)$. Summing the last coefficient first and using that a translated one-dimensional Gaussian lattice sum is maximal at an integer gives

```math
 \#\{V\}\le \exp[m/(2\sigma^2)]\!
 \left(\sum_{j\in\mathbb Z}\exp[-j^2M(F)^2/(2\sigma^2)]\right)^{m-\deg F}.
```

The bound on the translated sum follows from Poisson summation since all Fourier coefficients are nonnegative. Taking $\sigma=M(F)/(2\sqrt{\log M(F)})$ gives $\epsilon_K=O(\log K/K^2)$ uniformly. This also counts the zero polynomial.

For equal widths, condition on the first word and group repairs by the fractions $a_1,a_2$ of erased coordinates in the respective words. Exposing a first repair costs at most $\exp[mA(a_1)]$ possibilities to exponential order, where

```math
 A(a)=h(a)+(1-a)h((\eta-a)/(1-a)).
```

Each such repair has at most $m$ irreducible factors. For a chosen large-measure factor there are at most $\exp(\epsilon_Km)$ second ternary multiples. A fixed ternary word with $am$ zeros is within distance $\eta m$ of at most $\exp[mC(a)]$ full sign words up to polynomial factors, where

```math
 C(a)=a\log2+(1-a)h((\eta-a)/(1-a)).
```

The erased positions allow either input sign. Elsewhere at most $(\eta-a)m$ signs differ. Dividing by $2^m$ gives the probability cost for the second input. Interchange the two input words and use the smaller estimate, bounded by the mean of the two log estimates. Maximizing over both fractions and summing the polynomially many count pairs bounds the large-measure common-factor probability by

```math
 \exp\{m[\epsilon_K+\sup_{0\le a\le\eta}(A(a)+C(a))-\log2]+O(\log m)\}.
```

For $0<t<1$ the supremum is bounded by $\log(1+2t+3t^2)-2\eta\log t$. Indeed, enumerate a single set of $am$ erased positions with weight $2t^2$ per erased position, and two independent flip sets in the complement with weight $t$ per flip. Summing at all degrees gives $(2t^2+(1+t)^2)^m$. Every allowed triple has total cost at most $2\eta m$, so the unweighted count is bounded by this generating function times $t^{-2\eta m}$. Conversely the binomial counts at the maximal admissible flip layers attain the indicated entropy to exponential order. With $t=1/10$ and $\eta\le0.09653$ the upper bound is below $0.652<\log2$. Taking $K$ sufficiently large proves exponential decay.

For widths $\lfloor4m/5\rfloor$ and $m$, expose the shorter word. Its number of allowed edit patterns is at most $\exp[(4m/5)g(\eta)+O(\log m)]$. For a fixed ternary output the possible full inputs lie in the ordinary binary Hamming ball of radius $\eta m$ about any full completion of that output. This ball has size at most $\exp[mh(\eta)+O(\log m)]$. The large-factor estimate now has exponent at most $(4/5)g(\eta)+h(\eta)+\epsilon_K-\log2$, strictly negative at $\eta\le0.09653$ and sufficiently large $K$.

## Accidental roots and the upper side of the threshold

Fix the input words and any pair of repairs with no common nontorsion algebraic factor. An eligible root at a sampled prime must come from a monic noncyclotomic factor $F$ of the first repair, for all sufficiently large $m$. A supported cyclotomic factor has index $j$ with $\varphi(j)<m$, hence $j<m^{4/3}$ for large $m$ by the standard totient lower bound, and all its scalar roots have order dividing $j$. The mark is nonzero, so a monomial contributes no eligible roots. For a candidate $F$ the resultant with the second repaired word $V$ is a nonzero integer. Its logarithmic absolute value is bounded by $\deg(F)\log m +m\log M(F)=O(m\log m)$ since the first ternary word has Mahler measure at most $\sqrt m$. There are at most $m$ factors $F$. The prime number theorem therefore bounds the fraction of exceptional $m$-bit primes by $m^{O(1)}2^{-m}$ for this pair of repairs. [Resultant and order estimates](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)

Independent prime sampling squares that fraction when both readings must work for the **same** pair of repairs. The union over pairs costs at most $\exp[2mg(\eta)+O(\log m)]$. Since $g(0.09653)<\log2$, the two-prime error is exponentially small. For one prime with the shorter input the union costs at most $\exp[(9/5)mg(\eta)+O(\log m)]$. Here $(9/5)g(0.09653)<\log2$. For example use $g(u)\le\log(1+2/19)+u\log19$, which gives an upper bound of $0.69176$ for the left side. For two full inputs and a single $\lceil111m/100\rceil$-bit prime, the accidental exponent is $2g(\eta)-(111/100)\log2$. This is negative throughout the required range, since the same $1/19$ estimate gives $2g(0.09653)/\log2<1.109$. For a single $m$-bit prime with two full inputs the same proof works whenever $2g(\eta)<\log2$. These estimates prove the subcritical assertions.

If $`\eta>d_*`$, choose a fixed nontorsion unit $\alpha$ with $d(\alpha)<\eta$. At either growing width the actual distance concentrates about its mean, so both words have exact repairs at $\alpha$ with probability tending to one exponentially. A positive limiting fraction of the dyadic primes admit a scalar reduction of $\alpha$ of eligible order. The same repairs work at every such prime. Independent prime draws give a positive lower bound even when two readings are required. This proves the supercritical assertions and the bounds for $\tau$. None gives the uniform positive lower bound on $`d_*`$ required for Lehmer's conjecture. [Prime density and scale of the order bound](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)


## A single cyclic rotation and a shared edit budget

Write the repaired polynomial $P=A+T^nB$, with $n=\lfloor m/2\rfloor$ and widths $n$ and $m-n$. Moving the first $n$ coefficients to the end gives $P_{\rm rot}=B+T^{m-n}A$. If $P(x)=P_{\rm rot}(x)=0$, elimination gives $(1-x^m)A(x)=0$. Eligibility implies $x^m\ne1$, so both blocks vanish at $x$. Conversely any such pair of vanishing blocks satisfies both readings. The two underlying sign blocks are independent and the edits can be allocated between them after seeing the entire input.

Suppose $`\eta<d_*`$. For any nontorsion factor of bounded measure, the sum of the two native minimum distances has mean at least $`md_*`$. This sum is 1-Lipschitz at each of the $m$ input signs, so concentration still pays for the subexponential catalogue. For a large-measure common factor, group the two block repairs by their edit counts $e_i$ and erasure counts. Write $n_i$ for the two widths and $\eta_i=e_i/n_i$, so $\sum_i n_i\eta_i\le m\eta$. Each $\eta_i<1/2$ for large $m$ since $\eta<0.09653$. Expose each block first in turn, use the same large-factor count as before, and average the log estimates. The two entropy contributions from block $i$ are bounded by $n_i[\log(1+2t+3t^2)-2\eta_i\log t]/2$ for each $0<t<1$. The average normalization from the unexposed full signs is $-(m/2)\log2$. Thus the exponent is at most
```math
 \frac m2\left[\epsilon_K+\log(1+2t+3t^2)-2\eta\log t-\log2\right]+O(\log m).
```
The previous $t=1/10$ bound makes it strictly negative. The number of choices of counts contributes only a polynomial factor. If there is no common nontorsion factor, charge accidental primes for a specified pair of blocks as above. The number of repair patterns on the **one input word** is at most $\exp[mg(\eta)+O(\log m)]$. Against an $m$-bit prime this suffices. Zero blocks are excluded for large $m$ at these tolerances.

For $`\eta>d_*`$ choose a fixed $\alpha$ with $d(\alpha)<\eta$. Concatenate optimal native repairs of the two blocks. Their total cost concentrates below $\eta m$ and the pair works at every eligible reduction of $\alpha$. This gives positive liminf for the rotated-word experiment. Thus the two strict regimes meet at the same threshold for one word, one prime, and one edit budget.
