# A single rational target for the Mahler gap

In the additive group of $`\mathbb F_p`$ at an odd prime, let $`s_n(p,x)`$ be the least number of signed steps from $`1,x,\ldots,x^{n-1}`$ that sum to $`1/2=(p+1)/2\bmod p`$. Repetition is allowed. A path of cost $`R`$ gives an integral polynomial $`F`$ of degree below $`n`$ with $`\|F\|_1\le R`$ and $`2F(x)=1`$. Call $`x`$ eligible if its multiplicative order is at least $`(\log_2p)^2`$. Unsubscripted logarithms are natural.

**Lehmer's conjecture is equivalent to the existence of a fixed $`C>0`$ for which $`s_{\lceil C\log p\rceil}(p,x)\le p^{o(1)}`$ uniformly over eligible $`x`$ on a density-one set of primes.** In other words, on that set the maximum cost is eventually below $`p^\epsilon`$ for each fixed $`\epsilon>0`$. The elementary implication from this single target to the gap uses only integrality, a norm, and the existence of enough splitting primes.

Indeed, fix any nontorsion algebraic unit $`\alpha`$ of degree $`d`$ with multiplicative Mahler measure $`M`$. It has eligible reductions at a positive-density set of primes. To see this, take completely split primes of the fixed splitting field and remove the primes dividing a norm of $`\alpha^j-1`$ for $`1\le j\le(\log_2 p)^2`$. On $`[X,2X]`$ the log product of the norms up to the larger cutoff is $`O_\alpha((\log X)^4)`$, so the discarded set has density zero. For a reduction $`x`$ at any remaining prime, $`2F(\alpha)-1`$ is a nonzero algebraic integer: equality would make $`1/2`$ an algebraic integer. Its norm is divisible by $`p`$ and satisfies

```math
             p\ \le\ |N(2F(\alpha)-1)|\ \le\ (2R+1)^d M^{n-1}.             \tag{1}
```

Use primes also belonging to the proposed density-one set. With $`n=\lceil C\log p\rceil`$ and $`\log(2R+1)=o(\log p)`$, (1) gives $`\log M\ge1/C`$ for **every** such unit. In the opposite direction the full coverage implication of Breuillard and Varjú under Lehmer supplies even positive words of polylogarithmic cost on a density-one set, after increasing the fixed width constant to include the last power. This proves the equivalence independently of the lattice estimates below. The local diameter theorem also gives linear signed cost at every sufficiently large prime at width coefficient $`1/h_{\mathrm M}`$ when the infimum $`h_{\mathrm M}`$ is positive. [Breuillard and Varjú, Theorem 3](https://arxiv.org/pdf/1810.13363#page=2) · [All-prime diameter bound](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md)

## A parity test using only distinct subset sums

For an integer $`m\ge1`$ define the symmetric coefficient box

```math
 B=\left\{\sum_{j=0}^{n-1}a_jx^j:\ a_j\in\mathbb Z,\ |a_j|\le m\right\},
 \qquad U=B\cup(1+B).
```

Then **$`|U|`$ is odd if and only if $`1/2\in B`$**. The involution $`t\mapsto1-t`$ preserves $`U`$ and has the unique fixed point $`1/2`$. If that point is in $`1+B`$ then $`-1/2\in B`$, so symmetry gives $`1/2\in B`$ as well. Up to a translation $`U`$ is the set of distinct subset sums from $`2m`$ copies of each of the $`n`$ powers and one additional copy of $`1`$. The statistic counts distinct residues, with each counted once regardless of how many subsets yield it. Since the boxes increase with either the digit bound or the width, once the cardinality becomes odd it stays odd under any further increase of either parameter.

For instance fix $`m=\lceil(\log p)^3\rceil`$ at every prime. Lehmer's conjecture is equivalent to the existence of a fixed $`C`$ such that $`|U|`$ is odd for every eligible multiplier at a density-one set of primes, with $`n=\lceil C\log p\rceil`$. Oddness supplies a word of cost at most $`nm`$ for (1). Conversely, under a positive gap the elementary Fourier and integer-determinant argument gives full coverage at $`C h_{\mathrm M}\ge1`$ with nonnegative digits bounded by $`O_C(n^2)`$, which fit in this box for large $`p`$. This direction holds at every sufficiently large prime. The signed covering estimate in the maximum norm even permits $`m=\lceil\log\log p\rceil`$, since it gives digits bounded by $`O_C(\sqrt{\log(2n)})`$. [Elementary digit-box argument](testing-short-relations-at-one-root-in-characteristic-two.md#an-elementary-proof-of-the-upper-bound) · [Maximum-norm covering estimate](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold)

At $`x=2`$ the multiset's integer subset sums are the whole interval from zero to $`2m(2^n-1)+1`$, by appending one position at a time. Thus $`|U|=\min(p,\,2m(2^n-1)+2)`$. It stays even up to the exact point at which the interval covers the prime cycle. Unconditionally, for $`m=\lceil(\log p)^3\rceil`$ the count is odd for every eligible $`x`$ at every sufficiently large prime once $`n=\lceil D\log p\,(\log\log p/\log\log\log p)^3\rceil`$ for a sufficiently large absolute $`D`$. Indeed the diameter bound at this width is $`O(n)`$, which fits in the coefficient box. The conjectural step is to force oddness uniformly at $`n=\lceil C\log p\rceil`$ with fixed $`C`$. [Unconditional width from Dobrowolski's bound](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold)

## The worst cost exponent at a prescribed width

Fix $`C>0`$ and $`n=\lceil C\log p\rceil`$. Let $`D_n(p,x)`$ be the signed diameter for the same steps. The two worst exponents coincide and have the following formula:

```math
\limsup_{p\to\infty}\ \max_{x\ \mathrm{eligible}}\frac{\log s_n(p,x)}{\log p}
=\limsup_{p\to\infty}\ \max_{x\ \mathrm{eligible}}\frac{\log D_n(p,x)}{\log p}
= E(C),\qquad
E(C)=\sup_P \frac{(1-C\log M(P))_+}{\deg P}.                           \tag{2}
```

Here $`P`$ ranges over primitive irreducible noncyclotomic integral polynomials of positive degree with nonzero constant. Maxima over eligible multipliers are nonempty at large primes. Removing any density-zero prime set preserves both limits superior. At any positive value the supremum on the right is achieved: a positive lower cutoff for the displayed ratio bounds both degree and Mahler measure, hence all coefficients.

For the lower bound choose either $`P`$ or its reciprocal $`Q`$ so that the reduction of $`Q`$ modulo two has positive degree. This is always possible: a primitive polynomial reducing to a nonzero constant has reciprocal reducing to a monomial of its full degree. In particular $`Q`$ cannot divide $`2F-1`$ over the rationals, by Gauss's lemma and reduction modulo two. At primes with $`Q(x)=0`$ and a path to one half,

```math
       p\ \le\ |\mathrm{Res}(Q,2F-1)|\ \le\ (2R+1)^{\deg Q}M(Q)^{n-1}.
```

The upper estimate includes the leading coefficient through the product formula for the resultant. There is a positive density of eligible root primes also for nonmonic $`Q`$: exclude the finite set of primes dividing its extreme coefficients, and use the nonzero integers $`\mathrm{Res}(Q,T^j-1)`$ in the same order sieve as above. Their logarithms are bounded by $`j\log M(Q)+(\deg Q)\log2`$. Since taking the reciprocal preserves degree and measure, the lower bound in (2) follows. For units (1) already works in both orientations.

For the upper bound fix $`\delta>E(C)`$ and set $`w=\delta\log p`$. If $`D_n>n^{3/2}e^w`$, the last equal pair in the lattice filtration gives a noncyclotomic primitive irreducible factor $`Q`$ marked at $`x`$, and an integer $`1\le k\le1/\delta`$ with $`d=\deg Q\le k`$ and

```math
                  \log p>(n-2k)\log M(Q)+wk .
```

Indeed $`w>2\log p/n`$ at large primes. If a low space had full rank at width $`t\le n`$, each projected quotient of rank $`j`$ of that lattice would have determinant at most $`e^{wj}`$, by the slope bound. In each successive orthogonal quotient, Minkowski's first theorem applied to a Euclidean-coordinate cube gives a shortest primitive vector of length at most $`\sqrt j\,e^w`$. Lifting these choices produces a basis with Gram–Schmidt lengths at most $`\sqrt t\,e^w`$. Rounding the basis coordinates in reverse order leaves a Euclidean remainder of norm at most $`te^w/2`$ and a coefficient one-norm at most $`t^{3/2}e^w/2`$, contradicting the proposed diameter. Thus the last-equal-pair determinant argument applies at this $`w`$. The order hypothesis excludes cyclotomic factors since $`\varphi(\mathop{\mathrm{ord}}_p x)\ge n/2`$ for large $`p`$. In particular $`\log M(Q)`$ is bounded in terms of $`C,\delta`$. Dividing by $`\log p`$ yields $`1\ge C\log M(Q)+\delta k-O_{C,\delta}(1/\log p)`$. By definition of $`E(C)`$, one has $`C\log M(Q)+E(C)d\ge1`$. The fixed positive difference $`\delta-E(C)`$ gives a contradiction. This proves the upper bound in (2), since $`s_n\le D_n`$. [The last equal pair and its determinant bound](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

For example, $`E(C)=1-C\log 2`$ for $`0<C\le1/(2\log 2)`$. The linear polynomial $`T-2`$ attains this value; every term of degree at least two is at most one half, and every linear polynomial in the supremum has Mahler measure at least two. At $`C\ge1/\log2`$ a positive exponent can only come from a unit. Whether $`E(C)`$ vanishes at some finite $`C`$ is exactly the missing uniform gap. [Parity relations for the one-half target](parity-relations-and-the-distance-to-one-half-in-a-prime-cycle.md)

A related test allows a different parity relation for each fixed nonzero root in characteristic two. Its width constant must be common to all roots. [The characteristic-two criterion](testing-short-relations-at-one-root-in-characteristic-two.md)
