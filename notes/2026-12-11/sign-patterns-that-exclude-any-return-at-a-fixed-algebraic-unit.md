# Sign patterns that exclude any return at a fixed algebraic unit

Let $`\alpha`$ be a nontorsion algebraic unit and let $`P`$ be its minimal polynomial. Write $`H=\ln M(\alpha)>0`$ and let $`u`$ count the conjugates on the unit circle, with their complex multiplicities. A ternary word is a polynomial $`W(T)=\sum_i w_iT^i`$ with letters $`w_i\in\{-1,0,1\}`$ on an interval. It returns if $`W(\alpha)=0`$.

* A full word of width $`n`$ with $`R`$ constant-sign runs can return only if $`n=O_\alpha(R(1+\ln R))`$. The bound improves to $`O_\alpha(R)`$ if $`u=0`$.
* If $`|P(1)|>1`$ or $`\alpha`$ has a positive real conjugate, the same bounds hold for the number of occupied sites of every ternary return, where $`R`$ now counts constant-symbol runs including the zero runs.
* A periodic sign pattern with only two changes per period gives a corresponding obstruction at **every** fixed source, including when $`|P(1)|=1`$. The period may tend slowly to infinity on a single schedule fixed independently of the source.

In each excluded case the primitive partition count is zero. The tests apply to the entire word with its prescribed mask, and holes in a word change its run count. The fixed-source constants matter for the [varying-radical construction](one-prescribed-test-word-and-one-multiplier-at-each-prime.md).

## A gap between two groups of terms

Let $`D`$ have $`s`$ nonzero integer coefficients of magnitude at most two, with $`D(\alpha)=0`$. Split its terms at a gap. Suppose the left terms have exponents at most $`a`$, and the right terms have exponents at least $`a+g`$. If the left value is nonzero, then

```math
 H g\le \ln C_\alpha+u\ln(2s),\qquad
 C_\alpha=
 \prod_{|\sigma\alpha|>1}\frac{2}{1-|\sigma\alpha|^{-1}}\,
 \prod_{|\sigma\alpha|<1}\frac{2}{1-|\sigma\alpha|}.
```

Indeed, divide the left value by $`\alpha^{a+g}`$. The result is a nonzero algebraic integer because $`\alpha`$ is a unit. At an expanding conjugate of modulus $`\rho`$, the left series bounds its absolute value by $`2\rho^{-g}/(1-\rho^{-1})`$. At a contracting conjugate the negative of the right series bounds it by $`2/(1-\rho)`$. At the remaining conjugates use $`2s`$. Multiplying the bounds controls the absolute integral norm, which is at least one. In particular a primitive zero sum of these coefficient terms spans at most $`(s-1)(\ln C_\alpha+u\ln(2s))/H`$ exponents in the sense of the difference between largest and smallest.

## Two endpoints that cannot separate

Translate a full word to $`[0,n-1]`$. Its difference polynomial $`D=(1-T)W`$ has two odd endpoint coefficients at exponents zero and $`n`$. Its remaining nonzero coefficients are $`\pm2`$ at run boundaries, so $`s=R+1`$. Split the nonzero coefficient terms of $`D(\alpha)`$ into minimal vanishing groups, treating a coefficient of magnitude two as one term. No group can contain just one of the two odd coefficients, since its reduction in $`\mathbb Z[\alpha]/2\mathbb Z[\alpha]`$ would be a single unit. Hence one primitive group contains both endpoints. The preceding span bound proves the first assertion.

For a ternary word, $`D=(1-T)W`$ still has at most $`R+1`$ nonzero terms. A nonzero plateau $`w_i=c`$ on a maximal interval $`[\ell,r]`$ gives a derivative gap of length $`r-\ell+1`$. The terms of $`D`$ at exponents at most $`\ell`$ form a polynomial $`A`$ satisfying $`A(1)=c=\pm1`$ by telescoping. If $`A(\alpha)=0`$ then the monic $`P`$ divides $`A`$ integrally, so $`P(1)`$ divides $`c`$. Thus $`|P(1)|>1`$ forces $`A(\alpha)\ne0`$. There is a separate reason for the same nonvanishing whenever $`\alpha`$ has a positive real conjugate $`\beta>1`$. At the cut $`j=\ell`$, direct expansion gives $`A(\beta)=(1-\beta)\sum_{i\le j}w_i\beta^i+w_j\beta^{j+1}`$. Because the prefix is finite and $`|w_i|\le1`$, the first term has absolute value strictly less than $`\beta^{j+1}`$. This proves $`A(\beta)\ne0`$ and hence $`A(\alpha)\ne0`$. If the positive conjugate is less than one, reverse the polynomial and use the inverse unit. In particular every Salem number satisfies the ternary conclusion, regardless of $`P(1)`$. The gap bound limits the length of every occupied plateau. Summing over the at most $`R`$ such plateaus proves the second assertion. If $`u=0`$, the logarithmic factor disappears in both arguments.

## An all-positive word with ten holes and exponentially many partitions

Take $`\alpha`$ to be minus Lehmer's Salem number. It has no positive real conjugate. Its reciprocal minimal polynomial is

```math
 P(T)=T^{10}-T^9+T^7-T^6+T^5-T^4+T^3-T+1.
```

Here $`P(1)=1`$ and $`Q=(P-1)/(T-1)=T+T^2+T^4+T^6+T^9`$. In particular $`Q(\alpha)=1/(1-\alpha)`$ and $`Q(\alpha^{-1})=1-Q(\alpha)`$ by reciprocity. This gives the following positive return for every $`n>18`$.

```math
 W_n(T)=\sum_{i=0}^n T^i-Q(T)-T^nQ(T^{-1}).
```

It occupies every site in $`[0,n]`$ except $`1,2,4,6,9`$ and their reflections about $`n/2`$. The occupied signs have no changes and the ternary symbols have a bounded number of changes. [The degree-ten source and its fixed-source prime transfer](../2026-12-09/disjoint-nonzero-binary-representations-at-minus-lehmers-number.md)

On a block of 19 sites the same positive word has two different primitive partitions.

```math
 \begin{array}{ll}
 \{0,3,7,11,14\}, & \{5,6,10,13,17,18\},
 \\ \{3,6,10,14,17\},& \{0,5,7,11,13,18\}.
 \end{array}
```

Here is a reproducible integer check for each displayed part. Store the coefficients of $`P`$ in increasing order in $`p`$. For a mask $`a`$ form the coefficient list $`v`$ of $`\sum_{i\in a}T^i`$, including trailing zero positions through exponent 18. For $`j=18,\ldots,10`$, store $`z=v_j`$ and subtract $`zp_l`$ from $`v_{j-10+l}`$ for $`0\le l\le10`$. Count the subsets of each part whose first ten remaining coefficients all vanish. Including the empty set and the full part the counts are $`2,2,2,2`$. For the full parts the quotient polynomials, in the displayed order, are

```math
 \sum_{i=0}^4 T^i,\quad T^5+2T^6+2T^7+T^8,\quad
 T^3\sum_{i=0}^4 T^i,\quad 1+T+T^2+T^6+T^7+T^8.
```

Use independent copies inside the fully occupied central interval $`[10,n-10]`$. Their removal leaves a positive zero word, of which we fix any one primitive partition. For all $`n\ge20`$ this proves $`Z(W_n)\ge2^{\lfloor(n-19)/19\rfloor}`$. The example exhibits exponential primitive multiplicity on a single positive run at a fixed sign-twisted source. Its fixed Mahler measure gives no sequence tending to one.

## One sparse change to a periodic sign pattern

Let $`t_\alpha`$ be the multiplicative order of the image of $`\alpha`$ in the finite unit group of $`\mathbb Z[\alpha]/3\mathbb Z[\alpha]`$. Choose any multiple $`k`$ of $`3t_\alpha`$. Consider the periodic carrier having $`c_i=-1`$ at $`i=0\bmod k`$ and $`c_i=1`$ elsewhere. Take any ternary amplitude $`a_i`$ that is constant on $`R`$ intervals and put $`w_i=a_i c_i`$. If the resulting word returns at $`\alpha`$, its number of occupied sites satisfies

```math
 m\le R\left(k+\frac{\ln C_\alpha+
                    u\ln(2k(R+1))}{H}\right).
```

Use $`D=(1-T^k)W`$. It has at most $`k(R+1)`$ nonzero coefficients, each of magnitude at most two. Each coefficient is zero unless its position or one of the preceding $`k-1`$ positions is an amplitude boundary, including the two external boundaries. On an occupied amplitude interval $`[\ell,r]`$ of length greater than $`k`$, the derivative vanishes at positions $`\ell+k,\ldots,r`$. At the cut $`j=\ell+k-1`$ the left chunk $`A`$ satisfies, modulo $`3\mathbb Z[\alpha]`$,

```math
 A(\alpha)\equiv \sum_{i=j-k+1}^{j} w_i\alpha^i
       \equiv -2a_\ell \alpha^{i_0},
```

where $`i_0`$ is the unique multiple of $`k`$ in that interval of $`k`$ sites. The first equality follows from $`\alpha^k\equiv1`$. For the second one, the sum of a full period of unsigned powers vanishes modulo three, since it consists of a multiple of three repetitions of a complete period of $`\alpha`$. The resulting single term is a unit modulo three. Thus $`A(\alpha)\ne0`$ and the gap between it and the right chunk is at least $`r+1-j`$. The displayed bound follows, including for amplitude intervals of length at most $`k`$.

Take, for example, $`k(n)=j(n)!`$ for any integer sequence $`j(n)\to\infty`$. Eventually $`3t_\alpha`$ divides $`k(n)`$ for each fixed source $`\alpha`$. The same prescribed carrier thus excludes returns whenever $`R(k(n)+\ln(2+k(n)R))=o(m)`$. Its sign-change density tends to zero. The numerator $`-2`$ can be replaced by $`-1`$ by omitting the exceptional site in each period instead of reversing its sign.

## What full-degree radicals retain

If $`\theta^b=\alpha`$ and $`[\mathbb Q(\theta):\mathbb Q(\alpha)]=b`$, the powers $`1,\theta,\ldots,\theta^{b-1}`$ are linearly independent over $`\mathbb Q(\alpha)`$. Every primitive part lies in one residue class of exponents modulo $`b`$. On that class its polynomial reads $`T^j V(T^b)`$. At the $`b`$ embeddings above a fixed embedding $`\sigma`$ of the source, its values are $`(\zeta_b^l\theta_\sigma)^j V(\sigma\alpha)`$, where $`\theta_\sigma^b=\sigma\alpha`$. The phase factors are nonzero, so these conjugates give the same vanishing condition on a primitive part. For odd $`b`$ there is one positive real lift of each positive real source conjugate. Its logarithmic radius is divided by $`b`$.

For the periodic test, assume also that $`b`$ is coprime to $`k`$. On each of the $`b`$ native lanes the exceptional sign again occupies one residue class modulo $`k`$, possibly shifted. The amplitude has at most $`R`$ runs on that lane. Applying the preceding bound on all lanes shows that a returning stretched word must satisfy

```math
 m\le bR\left(k+\frac{\ln C_\alpha+
                    u\ln(2k(R+1))}{H}\right).
```

For example, at a fixed source and fixed admissible $`k`$, $`bR(1+\ln(2+R))=o(m)`$ forces zero primitive partitions. The prescribed-word construction uses enough amplitude changes per native lane to evade this bound. At primes the conclusions hold whenever the equality partition of binary power sums agrees with that of the source or radical throughout the width in question. Under that hypothesis a ternary return at the prime lifts to a native one before applying the difference polynomial, so width growth by $`k`$ in the proof requires no additional prime faithfulness.
