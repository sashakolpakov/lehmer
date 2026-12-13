# Recovering random binary words from an algebraic unit

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$, put $`H=\log M(\alpha)`$, and fix $`R\ge1`$. Record a length-$`N`$ binary word by its value at $`\alpha`$, where $`N\le Rd`$. If its bits are independent with common probability $`\theta`$ of being one, there is a decoder with

```math
  \Pr(\text{decoded word differs from the original})
       \le \min\{1,C_R N\min(\theta,1-\theta)H^2\}.                    \qquad (1)
```

Thus along any sequence with $`H\to0`$, the error tends to zero if the expected number of minority bits is $`o(H^{-2})`$. The decoder selects a word of highest prior probability in the observed fiber. The fiber may also contain words of lower probability. For fair bits a separate estimate below controls the probability of having *any* competitor when the width is close to $`d`$.

Complementing all digits reduces to $`\theta\le1/2`$. Write $`a=N\theta`$. A word of minimum weight in its fiber is then an optimal decoder, with an arbitrary fixed rule for ties. The first $`d`$ powers are linearly independent, so assume $`N>d`$. For small $`H`$ put $`Q=1/(RH)`$ and consider the $`m`$ primes $`q`$ in $`[Q,2Q]`$. The dyadic prime estimate gives $`m\gg Q/\log Q`$. Put $`K=\mathbb Q(\alpha)`$ and $`r_q=[K:\mathbb Q(\alpha^q)]`$.

## Frobenius and conditional variance

Given the observed value $`Y=W(\alpha)`$ of the random word polynomial $`W`$, draw a conditionally independent word $`W'`$ from the same posterior distribution and let $`F=W-W'`$. Optimal decoding has error at most $`\Pr(F\ne0)`$, since the largest posterior mass dominates the sum of the squared masses in each fiber.

We have $`F(\alpha)=0`$, hence $`F(\alpha^q)`$ belongs to $`q`$ times the ring of integers of $`K`$ by Frobenius. If nonzero, its absolute norm is at least $`q^d`$. For each embedding $`\sigma`$ set $`z=(\sigma\alpha)^q`$ and $`L_\sigma=\max(1,|z|^N)`$. The geometric mean of the $`L_\sigma`$ is $`\exp(qNH/d)`$. The arithmetic-geometric mean inequality gives

```math
 q^2 e^{-2qNH/d}\mathbf{1}_{F(\alpha^q)\ne0}
     \le \frac1d\sum_\sigma\frac{|F(z)|^2}{L_\sigma^2}.
```

The expectation of $`|F(z)|^2`$ is twice the expected conditional variance of $`W(z)`$ given $`Y`$. It is at most twice the unconditional variance, which is $`\theta(1-\theta)\sum_{0\le j<N}|z|^{2j}`$. Dividing by $`L_\sigma^2`$ bounds each summand in expectation by $`2a`$. Consequently $`\Pr(F(\alpha^q)\ne0)\le2a e^{2qRH}/q^2`$.

Distinct positive powers of $`\alpha`$ have distinct positive absolute logarithmic heights, so their minimal polynomials are pairwise coprime. Any nonzero $`F`$ has degree less than $`N`$ and therefore $`\sum_{q:F(\alpha^q)=0}1/r_q\le N/d\le R`$. If $`\sum_q1/r_q\ge2R`$, at least half the total weight $`1/r_q`$ detects a nonzero $`F`$. Averaging the probability bounds with these weights gives $`\Pr(F\ne0)\le4e^4a/Q^2`$.

## When many powers lose degree

Suppose $`\sum_q1/r_q<2R`$. At least half the primes have $`r_q\ge m/(4R)`$. For $`Q`$ sufficiently large depending on $`R`$, choose eighteen such primes all having $`r_q=q`$ or all having $`r_q<q`$. Write $`B`$ for their product. For each chosen prime let $`A_q`$ be the residues $`b`$ for which $`\alpha\zeta_q^b`$ is conjugate to $`\alpha`$ over $`\mathbb Q(\alpha^q)`$, where $`\zeta_q`$ is a primitive $`q`$th root of unity. Then $`0\in A_q`$ and $`|A_q|=r_q`$. All the numbers

```math
             \alpha\prod_{q\mid B}\zeta_q^{b_q},
                     \qquad (b_q)\in\prod_{q\mid B}A_q,               \qquad (2)
```

are conjugate to $`\alpha`$ over $`\mathbb Q(\alpha^B)`$. In the full-degree case $`[K:\mathbb Q(\alpha^B)]`$ is divisible by each $`q`$ by the tower law, and is at most $`B`$, so it equals $`B`$. In the other case the splitting group of $`X^B-\alpha^B`$ acts on the indices in $`\mathbb Z/B\mathbb Z`$ by affine maps. A nontrivial translation subgroup would contain a translation of prime order $`q`$, forcing $`r_q=q`$. Thus the group embeds in the abelian multiplier group. Conjugations giving a phase at a single prime extend to this splitting field and commute. Commuting two such maps on $`\alpha`$ shows that each fixes the other's phase, since the two possible corrections have coprime orders. Composing them gives (2). This also proves $`d\ge\prod_{q\mid B}r_q`$. [Joint conjugates at distinct prime powers](how-many-signs-a-relation-of-bounded-relative-width-must-use.md).

Partition the eighteen primes into three groups of six. For a group $`I`$, set $`b_I=\prod_{q\in I}q`$, $`D_I=\prod_{q\in I}r_q`$, and let $`v_I(j)`$ have entries $`\prod_{q\in I}\zeta_q^{b_qj}`$ indexed by $`(b_q)\in\prod_{q\in I}A_q`$. Its zero-phase entry equals one. Over a full period of $`b_I`$ values of $`j`$ these rows are distinct orthogonal characters. It follows that a complex subspace of dimension $`u`$ contains at most $`u b_I/D_I`$ of the columns, counted with multiplicity. Indeed the sum of squared column lengths after orthogonal projection is $`ub_I`$, and a column in the subspace contributes $`D_I`$.

Conditional on weight $`k`$, the occupied positions form a uniform $`k`$-subset of the $`N`$ positions. Give them a random order. We have $`b_I\le(2Q)^6`$ and $`N>d\ge(m/(4R))^{18}\ge b_I`$ for sufficiently large $`Q`$. Each residue occurs at most $`2N/b_I`$ times. For $`k\le N/2`$, after $`u`$ selected positions the chance the next column belongs to their span is at most $`4u/D_I`$. A union bound shows that the columns at the occupied positions are linearly independent in each of the three lists, with failure probability at most $`Ck(k-1)/\min_I D_I`$. This bound also holds for $`k>N/2`$, when its right side already exceeds one.

Write the three columns at position $`j`$ as $`U_j,V_j,Z_j`$. Since (2) consists of conjugates, the observation determines the tensor

```math
                  \sum_{j:\, W_j=1}\alpha^j U_j\otimes V_j\otimes Z_j .
```

When the three column lists are independent, this tensor certifies the unique word of weight at most $`k`$. Indeed, contracting the third factor with all linear functionals gives the span of the $`k`$ matrices $`U_jV_j^{\mathsf T}`$. A combination with exactly $`l`$ nonzero coefficients has rank $`l`$, by independence of the first two lists. Its only rank-one lines are therefore the displayed individual lines. Any competing word of weight at most $`k`$ must supply $`k`$ rank-one matrices spanning this same space, so it uses exactly those lines. Their common zero-phase normalization identifies the matrices themselves. The corresponding third-factor coefficients are now determined, including their zero-phase values $`\alpha^j`$. These values are distinct because $`\alpha`$ is nontorsion. The empty word is already the unique weight-zero word.

Taking expectations uses $`\mathbb E[k(k-1)]\le a^2`$, so in this case the decoding error is $`O_R(a^2(\log Q)^6/Q^6)`$. For $`a\le Q^2`$ this is $`O_R(a/Q^2)`$, and for $`a>Q^2`$ the probability bound one suffices. This proves (1) at small $`H`$. For $`H`$ bounded below in terms of $`R`$, the decoder that always guesses the zero word has error at most $`a`$, which gives (1) after increasing $`C_R`$.

## Fair words just beyond the degree

Let $`N=d+s\le2d`$ with $`s\ge0`$. Write $`D`$ for the least weight of a nonzero signed polynomial of degree less than $`N`$ vanishing at $`\alpha`$, taking $`D=\infty`$ if there is none. For a uniformly random word,

```math
  \Pr(\text{some other binary word has the same value})
                \le \min\{1,(2^s-1)2^{1-D}\}.                        \qquad (3)
```

The set $`S`$ of positions flipped by a competitor is the support of a nonzero binary polynomial divisible modulo two by the monic minimal polynomial of $`\alpha`$. There are at most $`2^s-1`$ possible supports, since the binary quotient has degree less than $`s`$. For a fixed support of size $`k`$, the flip preserves the value precisely when its $`k`$ independent fair signs sum to zero against the powers indexed by $`S`$. If $`k<D`$ this is impossible. For $`D\le k<2D`$, there are at most two successful sign assignments: two that are neither identical nor opposite give disjoint nonempty signed relations on the coordinates where they agree and where they differ, by adding and subtracting. Each would require at least $`D`$ positions. Thus the probability is at most $`2^{1-k}`$ here. If $`k\ge2D`$, divide the positions at $`d`$ into two consecutive blocks of length at most $`d`$, each linearly independent. At least $`k/2`$ of the positions in $`S`$ lie in one block. Conditional on the other signs, at most one assignment on that block succeeds, giving probability at most $`2^{-D}`$. Summing proves (3).

At these widths the signed-relation bound gives $`D\ge c/H`$ with an absolute $`c>0`$. Hence for any fixed $`\varepsilon>0`$, if $`s\le(1-\varepsilon)c/H`$, the proportion of fair words with a competitor tends to zero as $`H\to0`$. The minimum-distance bound by itself identifies every minimum-weight word of weight less than $`D/2`$ uniquely among words of no greater weight. Formula (1) gives a probabilistic guarantee at the larger sparsity scale; (3) counts actual competitors for dense words in the stated window. [Signed-relation weight at bounded relative width](how-many-signs-a-relation-of-bounded-relative-width-must-use.md).
