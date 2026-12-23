# Matching with a small binary space of allowed changes

## One probability at a prescribed dimension

Let $p$ be an odd prime, $`N=\lceil\log_2 p\rceil`$, and $x$ a nonzero residue of order at least $N$. Write $m$ for the largest size of a set of positions in $[0,N)$ whose subsets all have distinct sums of powers of $x$. Reserve any position $i$ and put $n=N-1$. Choose $`0<\delta\le1/16`$ and $`0<\lambda\le\delta^2`$.

Draw $J$ uniformly among the $b$-sets of other positions, $1\le b\le n$. Identify its subsets with $`\mathbb F_2^b`$ using increasing order. For $u$ in this space write

~~~math
                          S(u)=\sum_{j\in J}u_j x^j\pmod p .
~~~

Independently choose a uniform binary linear space $`C\subseteq\mathbb F_2^b`$ of dimension $t=\lfloor\lambda b\rfloor$. Test both of the following requirements.

* Every nonzero word in $C$ has Hamming weight in $[(1/2-\delta)b,(1/2+\delta)b]$.
* For **every** coset $D$ of $C$ one can match at least $(1-\delta)2^b$ words $u$ injectively to words $v$ so that

~~~math
                   S(u)-S(v)=x^i,\qquad u+v\in D .                    \tag{1}
~~~

The addition in $u+v$ is binary, so this word records exactly the changed positions. Each coset has its own matching. Let $`P_b`$ be the probability of passing both requirements. For a weaker test let $`Q_b`$ be the probability over $J$ alone that a matching of at least half the words exists using at most $2^t$ distinct sets of changed positions, each changing at least $b/3$ positions. These sets can be chosen after seeing $J$ and need have no algebraic structure.

**Theorem.** With absolute constants $`c,C_0>0`$ and constants depending only on the displayed parameters,

~~~math
 \boxed{\begin{aligned}
      &P_b\le Q_b\le (C_0 b/m)^{c b},
      \\ &P_b\ge 1-C_{\delta,\lambda}\exp(-c_{\delta,\lambda}b/m),
      \\ &1+n\sum_{b=2}^n\frac{P_b}{b(b-1)}
        \ \asymp_{\delta,\lambda}
       \ 1+n\sum_{b=2}^n\frac{Q_b}{b(b-1)}
        \ \asymp_{\delta,\lambda}\ \frac Nm .
 \end{aligned}}                                                       \tag{2}
~~~

The first inequality uses just the coset $C$ itself, since the zero change cannot give the target. This is a restriction of the [positive finite sum test](how-often-a-sparse-sample-contains-a-minimal-half-matching.md#a-finite-sum-of-positive-counts) in which both the changed fraction and the logarithm of the number of allowed supports are controlled. We explain at the end how to retain the exclusion of short changes as well.

## A large deviation bound inside a random sample

Use entropy in bits. Call a set of sites dissociated if all its subset sums are distinct. Given a fixed prefix of $j$ sites, let $Y$ be its fair binary sum and put

~~~math
       d_a=1+\mathsf H(Y)-\mathsf H(Y+B x^a)
~~~

for each possible next site $a$, with an independent fair bit $B$. The deficit lies in $[0,1]$. On any dissociated set $A$ of positions we have

~~~math
                          \sum_{a\in A} d_a\le\mathsf H(Y)\le j .
~~~

Indeed add independent fair bits at all those positions, even if one repeats an old site. The final entropy is at least $`|A|`$. Each increase is at most the individual increase at $Y$, since revealing the other new bits can only increase the information about the bit being added.

Translate a dissociated $m$-set by every integer from $1-N$ through $N-1$ and intersect with the population of sites still available. These sets are dissociated since translation scales by a nonzero power of $x$. Each available site is covered exactly $m$ times. Thus, conditionally on **every** prefix, the next deficit in a uniform permutation has mean at most

~~~math
                        \frac{(2N-1)j}{m(n-j)} .
~~~

For $l\le n/2$ this is at most $8l/m$ throughout the first $l$ draws. The deficits add to $`l-\mathsf H(Y_l)`$, where the entropy is computed for the realized list of $l$ sites. The chord bound $`\exp(t d_a)\le 1+(\exp t-1)d_a`$ and successive conditioning give, for $`0<\eta\le1`$,

~~~math
           \Pr\{\mathsf H(Y_l)\le(1-\eta)l\}
                     \le\left(\frac{8\mathrm e l}{\eta m}\right)^{\eta l}.
                                                                         \tag{3}
~~~

Use $\exp t=\eta m/(8l)$ when this is greater than one and the trivial bound otherwise.

Now fix a set of changes $A$ in a matching. The source words using it must satisfy

~~~math
            2\sum_{j\in A}u_jx^j=x^i+\sum_{j\in A}x^j .
~~~

If $A$ contains $r$ dissociated sites, these words have density at most $2^{-r}$ by conditioning on all other bits, since doubling is invertible. Thus a matching counted by $`Q_b`$ must have a support $A$ with dissociated dimension at most $t+1$. Every subset of $A$ has the same upper bound on its dimension.

Suppose $b\ge 96$ and take $l=\lfloor b/3\rfloor$. Then $t+1\le l/10$, since $\lambda\le1/256$. Some $l$-set of the sample has entropy at most $l/2$ by the [binary Sauer bound](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#the-late-tail) and the binary entropy of $1/10$. There are at most $2^b$ choices of indices in the random order. If $b\le m/100$ we can use (3) on each choice and get

~~~math
             Q_b\le 2^b(16\mathrm e l/m)^{l/2}
                                \le(C_0 b/m)^{b/8} .
~~~

For $b>m/100$ increase $`C_0`$. For small $b$ a single allowed support could conceivably pair half the words, so we treat this range separately. If $`b<96`$ then $t=0$. A support pairing half gives dissociated dimension at most one, hence has at most two sites, since all powers are nonzero and distinct and only opposite pairs can fail to be dissociated. Thus $`Q_b=0`$ for $`7\le b<96`$. For $b\le6$ a support giving the target is either a singleton at the opposite position, or a pair of opposite sites. In the latter case at most one of four patterns on that pair gives a prescribed nonzero change, so a half matching is impossible. The singleton can be used only at $b\le3$ under the minimum size condition. Its inclusion has probability at most $b/n\le 2b/m$. This proves the first line of (2) with $c=1/8$ and also gives the stronger linear bound needed at those first few sizes.

## A single random space works for all cosets

Fix the sample $J$ temporarily. Write $\mu$ for its sum law and $Y$ for the number of distinct sums. With $U$ a uniform word, let $\nu$ be the joint law of $S(U)$ and $U+C$ in the quotient of size $L=2^{b-t}$. Write $`\lambda_L`$ for uniform measure on that quotient. A direct second-moment argument gives

~~~math
         \mathbb E_C\|\nu-\mu\otimes\lambda_L\|_{\mathrm{TV}}
                              \le\tfrac12\sqrt{Y\,2^{-t}}.           \tag{4}
~~~

Indeed two distinct words agree in the quotient with probability $(2^t-1)/(2^b-1)\le1/L$. In each fiber of size $M$ the expected sum of squared deviations of the conditional quotient masses from $1/L$ is at most $1/M$, by counting pairs. Cauchy–Schwarz bounds the mean conditional total variation by $\sqrt{L/M}/2$. Weight by $M/2^b$ and sum, using $\sum M=2^b$ and Cauchy–Schwarz again.

For a fixed coset $D$ the maximum fraction in (1) is one minus the total variation between $\nu$ and its translate by $(x^i,D)$. Indeed group the two copies of the words by their two readings and pair up to the smaller multiplicity. Thus the loss for **every** $D$ is at most

~~~math
          \|\mu-\tau_{x^i}\mu\|_{\mathrm{TV}}
                    +2\|\nu-\mu\otimes\lambda_L\|_{\mathrm{TV}} .      \tag{5}
~~~

The same comparison works for all the exponentially many cosets without summing errors over them. When $`b\ge C_\lambda m`$ the Sauer bound gives $`\log_2 Y\le m\log_2(\mathrm e b/m)\le \lambda b/2`$. By (4) the second term in (5) exceeds $\delta/2$ with probability at most $`C_\delta 2^{-\lambda b/4}`$. The probability that the weight restriction fails is at most

~~~math
                      2^{t+1}\cdot 2\exp(-2\delta^2 b)
~~~

by the binomial tail bound for a uniform nonzero binary vector and a union bound over the nonzero members of a random basis and their nonzero combinations. This decays exponentially in $b$.

## Driving the unmatched fraction below a prescribed constant

It remains to bound the first term in (5). The [stopping time bound (1)](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#a-stopping-time-in-the-prime-cycle) says that a uniform block of $l$ sites off $i$ has overlap with its translate by $x^i$ below $1/2$ with probability at most $`4\exp(-c_1 l/m)`$.

For fixed $k$ split the $b$ positions of a uniform order into $k$ blocks of size $\lfloor b/k\rfloor$, ignoring the remainder. Each block is uniform, so except with probability at most $`4k\exp(-c_1\lfloor b/k\rfloor/m)`$ all have overlap at least $1/2$. We need no independence between the blocks for this statement.

For such a block with law $\xi$, use mass $\min(\xi(z),\xi(z+x^i))$ on the uniform pair $z,z+x^i$ for each $z$. This uses at most $\xi(y)$ at every $y$ and total mass at least $1/2$. Scale the allocation to total mass $1/2$, using the residual distribution otherwise. Conditional on the blocks, use these decompositions independently. The sum law is a mixture of translates of a binomial walk in direction $x^i$ with $Z$ steps, where $Z$ has law $\mathrm{Bin}(k,1/2)$. Total variation under one step is bounded by the largest atom of $\mathrm{Bin}(Z,1/2)$, first on the integers by unimodality and then by mapping to the prime cycle. It is at most $C/\sqrt{1+Z}$ by the central binomial bound. The expectation is $O(1/\sqrt k)$ since $\mathbb E[1/(1+Z)]\le 2/(k+1)$. Extra sites only decrease total variation.

Take $k$ large enough depending on $\delta$ alone that the last bound is at most $\delta/2$. This proves the second line of (2) for $b$ sufficiently large compared to $m$, and the other sizes follow by increasing the constant.

## The positive sum and the short changes

For the upper bound in the last line of (2), sum the linear bound for $b\le 3$ and the zero bound up to $95$. For $`96\le b\le m/(2C_0)`$ the first line gives at most $`(C_0b/m)^2`$. The larger sizes cost $O(n/m)$ by summing $1/(b(b-1))$. For the lower bound take a sufficiently large constant $A=A(\delta,\lambda)$. If $2\lceil Am\rceil\le n$, the terms for $\lceil Am\rceil\le b\le 2\lceil Am\rceil$ already cost $`\gg_{\delta,\lambda} n/m`$ since $`P_b\ge3/4`$. Otherwise the added one suffices.

We can impose **one further condition on both tests** with the same comparison in the last line of (2). Forbid any two subsets of $J$ with sums differing by $x^i$ that differ in at most $(n/b)^{1/1024}$ positions, whether used by a matching or not. Indeed the [short-change probability (16)](how-often-a-sparse-sample-contains-a-minimal-half-matching.md#an-absolute-bound-for-matchings-with-short-changes) bounds the loss at each size by $b/n+O((b/n)^2)$ since the original tests require success. On the indicated interval this costs at most $1/4$ in probability if $m/n$ is sufficiently small, and the remaining case is again covered by the added one.

Thus at the middle position, bounding the positive sum in (2) for even the stronger experiment at any fixed $\delta,\lambda$ is equivalent to uniform exponential growth. Under failure, $`P_b`$ tends to one on a sequence with $m/N\to0$ at **every fixed sampling fraction**, before the extra exclusion. The [growing exclusion construction](../2026-12-22/a-single-power-removes-all-short-signed-relations.md#a-growing-exclusion-in-the-prime-cycle) gives a sequence with the same conclusion after the exclusion as well. Finding a uniform obstruction in this regime is open.

## Two matchings with very different numbers of supports

Passing the strong test has a further deterministic consequence for sufficiently large $b$ at fixed $\delta,\lambda$. On the same sample there are both

* a matching of fraction at least $1-\delta$ using at most $2^t$ supports, and
* a matching of fraction at least $1-4\delta$ in which each support is used at most $16(2^t+b)$ times.

In both matchings all supports have size within $\delta b$ of $b/2$. In the second matching their affine dimension over $`\mathbb F_2`$ is at least $b-t-O(1)$ as $b\to\infty$, so the signed changes also have at least this rank over the reals. Indeed the number of different supports gives the binary dimension bound, and a nonzero minor modulo two stays nonzero over the reals. The first matching is the one for $D=C$.

For the second, partition the two copies of the words by sums $y$ on the left and $y-x^i$ on the right. Write $`m_y,n_y`$ for the sizes within such a pair of fibers. In the matching for a random coset, the expected number matched within this pair is at most $`m_y n_y/L`$, since each possible edge is permitted by exactly one coset. If $`n_y<L/2`$ this leaves at least $`m_y/2`$ expected unmatched sources. The total of $`m_y`$ on these exceptional pairs is at most $`2\delta\,2^b`$. Discard them. At most $2^{t+1}$ pairs remain, since their right fibers are disjoint and have size at least $L/2$. Matching up to the smaller size on each of these pairs gives total fraction at least $1-3\delta$.

Independently in each retained pair take a uniform injection from its smaller side to its larger side. For a fixed support $A$, the possible edges with that support are disjoint. In one pair the number $`X_y`$ of selected edges with that support has

~~~math
              \mathbb E\binom{X_y}{j}
                    \le\frac{\binom{\min(m_y,n_y)}j}
                              {(\max(m_y,n_y))_j}\le\frac1{j!}
~~~

for feasible $j$, and zero otherwise, using falling factorials. Multiplying the generating polynomials gives

~~~math
       \Pr\left(\sum X_y\ge u\right)
                    \le\frac{(2^{t+1})^u}{u!}
                    \le (2^{t+1}\mathrm e/u)^u .
~~~

At $u=16(2^t+b)$ the union bound over all $2^b$ supports is below one. In the resulting matching, discarding all supports outside the required band costs a fraction at most $2u\exp(-2\delta^2 b)=o(1)$ by the binomial bound and $\lambda\le\delta^2$. This proves the claim.

## Many strides on the original prime

The conclusions above can be required simultaneously at many powers without changing the prime. In this paragraph let

~~~math
       s=N^{-1}S_N(x),\qquad
       S_N(x)=\ln\#\left\{\sum_{j\in A}x^j:A\subseteq[0,N)\right\}.
~~~

Fix $\delta,\lambda$ as above. For all sufficiently small $s$ use $y=x^e$ from the [same-prime normalization](large-prime-strides-at-the-original-multiplier.md#the-same-prime-and-the-same-length). Set

~~~math
           k=\lfloor s^{-1/4}\rfloor,\quad M=\lfloor s^{-1/2}\rfloor,
       \qquad b=\left\lceil N\sqrt s\,\ln^2(1/s)\right\rceil .
~~~

For any reserved position choose **one** sample and **one** random space as before. Except with probability at most $`\exp(-c_{\delta,\lambda}\ln^2(1/s))`$, for every $1\le a\le M$ and every coset $D$ there is a matching of fraction at least $1-\delta$ using changes in $D$ and satisfying

~~~math
          \sum_{j\in J}(u_j-v_j)y^{lj}=y^{li}
                      \qquad(l=1,\ldots,k\text{ and }l=a)              \tag{6}
~~~

on every pair. The matching can depend on $a,D$, and the space satisfies the original weight condition.

For every prime $`M/2<a\le M`$, even the **single** reading at $l=a$ on the full $N$ sites has no nonzero integer relation of cost up to

~~~math
                    \left\lfloor c s^{-1/6}
                           (\ln(1/s))^{-1/3}\right\rfloor              \tag{7}
~~~

for an absolute $c>0$. This follows from the [prime-stride exclusion](large-prime-strides-at-the-original-multiplier.md#a-constraint-on-all-short-relations-in-one-prime-cycle) since $Q(r)\le M/2$ for $r$ from (7) with $c$ small. Every nonempty zero subsum within a change at that reading must itself exceed this cost. On the joint list any target representation requires at least $k$ changed sites, since any at most $k$ columns on the first $k$ readings are linearly independent over $`\mathbb F_p`$ by Vandermonde and the order of $y$.

To see (6), replace each weight by the vector of the indicated readings. The log count of the full list is at most

~~~math
        \left(k(k+1)/2+a\right)S_N(y)\ll N\sqrt s ,
~~~

by concatenating intervals and (2) of the same-prime normalization. The maximum dissociated size $`m_a`$ of this vector list is thus at most $C N\sqrt s$. In particular $`b/m_a\gg\ln^2(1/s)`$. Here $b\le n$ for sufficiently small $s$, since $N\to\infty$ by $sN\ge\ln2$.

The lower bound on $`P_b`$ applies to this list with $`m_a`$ in place of $m$. Indeed consecutive shifts act by one invertible diagonal matrix. That is all the [late stopping argument](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#the-late-tail) requires of a geometric progression. Its entropy and overlap estimates, the Sauer bound, and (4)–(5) above apply unchanged to the vector sums. The same proof works for the two matchings above with differences of vector sums. Summing the failure probabilities over $a\le M$ gives the claimed estimate, since $\ln M=O(\ln(1/s))$.
