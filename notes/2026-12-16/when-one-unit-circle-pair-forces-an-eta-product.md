# When one unit-circle pair forces an eta product

For the monic minimal polynomial $`P`$ of a nontorsion algebraic unit, put $`M(P)=\prod_{P(\alpha)=0}\max(1,|\alpha|)`$. Write $`P^{[n]}(T)=\prod_{P(\alpha)=0}(T-\alpha^n)`$, retaining multiplicities, and give $`P`$ score $`2^{\deg P}\|P^{[n]}\|_1`$ at width $`n`$, where the norm sums the absolute coefficients. Let $`d_n`$ be the least degree among score minimizers. The associated partition product is $`\Pi(q)=\prod_{n\ge1}(1-q^n)^{-d_n}`$.

**Theorem.** Suppose the infimum $`\mu`$ of $`M(P)`$ is attained. Take an attaining polynomial $`P`$ of least attaining degree $`D`$, and let $`s`$ count its roots on the unit circle. For all sufficiently large $`n`$,

~~~math
 D\le d_n\le D+\max(0,s-2).
~~~

In particular, if $`s=0`$ or $`s=2`$, every sufficiently late winning degree equals $`D`$. For some integer $`N`$ and $`q=e^{2\pi iz}`$ the original product then satisfies

~~~math
 \Pi(q)=q^{D/24}\eta(z)^{-D}
             \prod_{1\le n\lt N}(1-q^n)^{D-d_n}.
~~~

The possible finite factor records exactly the degrees at the early widths. This conclusion follows from the conjugates of a single attaining polynomial and allows other polynomials to attain the same measure. [Definition of the product and the degree-ten case](the-partition-product-of-the-least-winning-degrees.md)

## A strict upper bound from one conjugate pair

First fix **any** eligible $`P`$ of degree $`D`$ with $`s`$ roots on the unit circle. Define $`C_n(T)`$ as the product of the $`T-\alpha^n`$ over these $`s`$ roots, with empty product one. By submultiplicativity of the coefficient norm,

~~~math
 \frac{\|P^{[n]}\|_1}{M(P)^n}
 \le \|C_n\|_1
   \prod_{|\alpha|<1}(1+|\alpha|^n)
   \prod_{|\alpha|>1}(1+|\alpha|^{-n})
 =\|C_n\|_1(1+O_P(e^{-c_P n}))
~~~

for some $`c_P>0`$. For $`s=0`$ the ratio tends to one since the Mahler measure bounds the norm from below. In particular it is eventually less than two.

For $`s>0`$ there is a nonreal pair $`u,\bar u`$ on the circle. Write $`u=e^{i\theta}`$. Its quadratic factor has norm $`2+2|\cos(n\theta)|`$, and each remaining circle root contributes at most two. Moreover,

~~~math
 4-(2+2|\cos(n\theta)|)
   =\frac{2\sin^2(n\theta)}{1+|\cos(n\theta)|}
   \ge\frac14|1-u^{2n}|^2 .
~~~

The algebraic number $`u`$ is nontorsion, so Gelʹfond's estimate gives $`\log|1-u^{2n}|=o_P(n)`$. This squared distance eventually dominates the exponentially small off-circle error. Consequently $`\|P^{[n]}\|_1/M(P)^n<2^s`$ for every sufficiently large $`n`$. In particular, without assuming attainment, $`P`$ eventually beats every candidate of measure at least $`M(P)`$ and degree at least $`D+s`$ when $`s>0`$, or at least $`D+1`$ when $`s=0`$. Indeed such a candidate of degree $`e`$ scores at least $`2^e M(P)^n`$. [Algebraic circle roots and Gelʹfond’s estimate, Lemmas 1.10–1.11](https://durham-repository.worktribe.com/OutputFile/1124607#page=10)

## Why every late winning degree is even

Return to an attaining $`P`$ of least attaining degree $`D`$. Its score is at most $`4^D\mu^n`$, by bounding the norm of each root factor separately. A winner $`Q`$ of degree $`e`$ therefore satisfies $`2^eM(Q)^n\le 4^D\mu^n`$. Thus $`e\le2D`$, and $`M(Q)\le4^D\mu`$ for every width. This bounds all coefficients of $`Q`$, by the elementary symmetric function formula. Only finitely many candidates can win. Each of those with $`M(Q)>\mu`$ eventually loses to $`P`$. All late winners therefore attain $`\mu`$ and have degree at least $`D`$.

The known degree-ten example gives $`\mu\le1.176281`$. Smyth's bound for nonreciprocal algebraic integers exceeds $`1.3247`$. Hence each attaining polynomial is reciprocal. Its roots form pairs $`\alpha,\alpha^{-1}`$ with no fixed point since $`\pm1`$ are ineligible. Every late winner thus has even degree, as does $`P`$. Its circle roots come in nonreal conjugate pairs, so $`s`$ is even. The strict comparison above gives $`d_n<D+s`$ for $`s>0`$ and $`d_n\le D`$ for $`s=0`$. Rounding down to the largest eligible even degree proves the theorem. The formula for $`\Pi`$ now follows from $`\eta(z)=q^{1/24}\prod_{n\ge1}(1-q^n)`$. [Smyth's nonreciprocal bound, equation (15)](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7)

A first drop asks whether some unit has measure strictly below the degree-ten example. This theorem determines the partition product if a least-measure unit of the indicated signature exists. That existence, and the first-drop question for the unrestricted minimum, remain open.
