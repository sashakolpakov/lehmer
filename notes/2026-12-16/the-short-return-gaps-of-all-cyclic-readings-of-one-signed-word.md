# The short return gaps of all cyclic readings of one signed word

For a prime $`p`$ and $`x\in\mathbb F_p^\times`$, let $`n=\lceil\log_2 p\rceil`$, assume $`r=\mathop{\mathrm{ord}}_p(x)\ge n`$, and write $`g=n^{-1}\ln Y_n(x)`$ for the ordinary binary subset-sum growth rate. Let $`L`$ be any positive integer with $`2L<r`$ such that no nonzero integer polynomial of degree below $`2L`$ with coefficients in $`[-4,4]`$ vanishes at $`x`$ modulo $`p`$. At every sequence of such primes and multipliers with $`g\to0`$ one can take

~~~math
       \ln L\ge (12^{-1/3}-o(1))g^{-1/3}\ln(1/g).                       \tag{1}
~~~

Let $`c_0,\ldots,c_{m-1}\in\{-1,0,1\}`$ be arranged cyclically, with $`x^m\ne1`$. Read the list starting at each cut $`b\in\mathbb Z/m\mathbb Z`$ in the original geometric progression, obtaining the residues

~~~math
                       V_b=\sum_{j=0}^{m-1}c_{b+j}x^j.
~~~

**For every residue $`y`$, all gaps of length at most $`L`$ between consecutive visits $`V_b=y`$ have precisely the same length and the same signed string.** The length $`m`$, number of nonzero digits and target $`y`$ are arbitrary. The assertion uses neither a random signing nor a lift of the length-$`m`$ word.

There is a consequence for any prescribed nonempty proper support $`S\subset\mathbb F_m`$ when $`m`$ is prime. Let $`\rho=|S|/m`$. For each $`a\in\mathbb F_m^\times`$ in turn, place the support $`aS`$ on the cyclic list, using the representatives $`0,\ldots,m-1`$. Let $`A(a)`$ be the greatest fraction of the $`m`$ readings sharing a single residue, maximizing over the target **and all choices of a signing of the entire support**. Different slopes may use unrelated signs and different targets. If $`\epsilon m>1`$, then

~~~math
 \Pr_a\big(A(a)\ge\epsilon\big)
      \le \frac{16}{\rho(1-\rho)\epsilon^3 L}.                          \tag{2}
~~~

In particular the mean over slopes is at most $`m^{-1}+O((\rho(1-\rho)L)^{-1/3})`$. For a positive proportion of slopes to admit an atom of fixed positive size exceeding the single-cut mass, at densities bounded away from zero and one, the original word must have a uniform positive growth rate. Even the span $`m`$ of the test may exceed $`p`$. Earlier cyclic-cut results allow the signing to change at each cut and study zero readings at dyadic widths. Here one signing may be optimized over the whole list and all targets are tested. [Earlier occupied-cut test](which-support-exchanges-and-cyclic-cuts-can-both-return.md)

## A uniform interval without a bounded-coefficient relation

At $`g\to0`$ the marked all-prime inverse estimate gives a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$, of degree $`d\ll ng/\ln(1/g)`$ and logarithmic Mahler measure $`H\le g+O(e^{-c/g})`$. Bounded-degree finiteness forces $`d\to\infty`$ and the Dobrowolski–Louboutin bound gives

~~~math
             \ln d\ge(12^{-1/3}-o(1))g^{-1/3}\ln(1/g).
~~~

Indeed $`v=\ln d`$ obeys $`v\ge ((9/4)^{1/3}-o(1))g^{-1/3}\ln v`$, so $`\ln v\ge(1/3)\ln(1/g)-O(1)`$ and substitution gives the claim. Choose $`L=\lfloor\min(d/2,\exp(12^{-1/3}g^{-1/3}\ln(1/g)))\rfloor`$. Then (1) holds and $`2L\le d=o(n)`$ ensures $`2L<r`$. For any nonzero test polynomial $`F`$ of degree below $`2L`$ and coefficient magnitudes at most four, $`F(\alpha)\ne0`$ by degree. Its nonzero integer norm has logarithmic absolute value at most $`d\ln(8L)+2LH=o(n)<\ln p`$. Hence $`F(x)\ne0`$. This uses the size of the short test alone. [All-prime inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Louboutin's constant as stated by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

## Recovering the short gaps as ordinary strings

For $`1\le s\le m`$ let $`E_{b,s}(T)=\sum_{j=0}^{s-1}c_{b+j}T^j`$. Cutting the cyclic word at two places gives the identity

~~~math
                  V_b-x^s V_{b+s}=(1-x^m)E_{b,s}(x).                    \tag{3}
~~~

If two gaps between consecutive visits to $`y`$ start at $`b,b'`$ and have lengths $`s,t\le L`$, respectively, (3) gives

~~~math
        (1-x^t)E_{b,s}(x)=(1-x^s)E_{b',t}(x).
~~~

This equality lifts to an identity in $`\mathbb Z[T]`$ solely by the defining property of $`L`$. Its difference has degree below $`s+t\le2L`$ and coefficient magnitudes at most four. Dividing by $`(1-T^s)(1-T^t)`$ in formal power series shows that the infinite periodic repetitions of the two signed strings are equal. Their common least period $`d_0`$ divides both $`s`$ and $`t`$. For example extend the common sequence periodically to $`\mathbb Z`$ and use that its periods form a subgroup of $`\mathbb Z`$.

If $`s>d_0`$, its polynomial is $`E_{b,d_0}(T)(1-T^s)/(1-T^{d_0})`$. Since $`s<r`$, substituting this factorization into (3) and canceling gives $`(1-x^m)E_{b,d_0}(x)=(1-x^{d_0})y`$. A second use of (3) then gives $`V_{b+d_0}=y`$, before the next visit. Therefore $`s=d_0`$ and likewise $`t=d_0`$. The two strings agree digit for digit. At $`y=0`$ the only possible short first-return string is a single zero digit, since (3) would otherwise supply a nonzero short polynomial vanishing at $`x`$ or an earlier visit.

## Counting slopes with a repeated reading

If $`m\le L`$, all cyclic shifts of any signing of $`aS`$ have different readings. Their supports are different since $`m`$ is prime and $`S`$ is nonempty and proper. The difference of two shifts is then a nonzero polynomial of width at most $`m`$ and coefficient magnitudes at most two. Thus $`A(a)=1/m`$ in this case. Suppose $`m>L`$, $`0<\epsilon\le1`$ and $`\epsilon L\ge8`$. The complementary range in (2) follows from the trivial probability bound one.

At an exceptional slope choose a maximizing signing and target. There are $`R\ge\epsilon m`$ visits and at most $`m/L`$ gaps longer than $`L`$ because the gaps have total length $`m`$. All remaining gaps have one length $`d_0`$ and one signed string. Their number is at least $`R-m/L`$, so $`d_0\le m/(R-m/L)\le2/\epsilon`$. Set $`K=\lfloor\epsilon L/2\rfloor\ge3\epsilon L/8`$. At most $`Km/L`$ starting visits have a long gap among their next $`K`$ gaps. Thus at least $`\epsilon m/2`$ choices of the starting cut $`b`$ have $`K`$ successive copies of the same short gap. In particular membership in $`aS`$ is constant on

~~~math
                      b,\ b+d_0,\ \ldots,\ b+(K-1)d_0.                  \tag{4}
~~~

Take $`a,b`$ uniformly and independently. For any fixed integer $`1\le d_0\le2/\epsilon<m`$ the $`K<m`$ tested indices, after division by $`a`$, are pairwise uniform distinct elements of $`\mathbb F_m`$. Indeed $`(a^{-1}b,a^{-1}d_0)`$ is uniform on the starting point and the nonzero step. The number of tested sites in $`S`$ has mean $`K\rho`$ and variance $`K\rho(1-\rho)(m-K)/(m-1)`$. Chebyshev's inequality gives the probability of all zeros or all ones as at most $`1/(K\rho(1-\rho))`$. Summing over at most $`2/\epsilon`$ candidate periods and using the fraction $`\epsilon/2`$ of cuts at every exceptional slope proves (2). Integrating the minimum of (2) and one above $`1/m`$ gives the stated mean.

For the target zero the same proof needs neither the union over $`d_0`$ nor the case of all occupied sites. Write $`A_0(a)`$ for the analogous maximum over signings at that target only. At $`\epsilon L\ge8`$ one has

~~~math
             \Pr_a(A_0(a)\ge\epsilon)
                   \le\frac{6(1-\rho)}{\rho\epsilon^2 L}.              \tag{5}
~~~

The right side is obtained from the all-zero Chebyshev bound $`(1-\rho)/(K\rho)`$ and the same $`\epsilon/2`$ proportion. The zero-target conclusion also holds for a full support $`\rho=1`$, since no short gap can occur there. For a uniformly shuffled support of a given cardinality instead of one of its affine images, the bound in (2) improves for $`m>L`$ and $`\epsilon L\ge8`$ to

~~~math
       8\epsilon^{-2}\exp[-(3/8)\min(\rho,1-\rho)\epsilon L].           \tag{6}
~~~

For a fixed step and start, sampling the $`K`$ distinct sites without replacement makes the probability of membership constant at most $`\rho^K+(1-\rho)^K`$. The same union bound proves (6) uniformly over all choices of signs after seeing this shuffled support.

More quantitatively suppose $`\epsilon m>1`$ and at least a fraction $`\delta>0`$ of slopes pass the atom test. Put $`W=1/[\delta\rho(1-\rho)\epsilon^3]`$, allowing all parameters to vary. Then for $`W\to\infty`$ one has

~~~math
               \liminf g\left(\frac{\ln W}{\ln\ln W}\right)^3
                     \ge\frac94.                                      \tag{7}
~~~

In fact (2) gives $`L\le16W`$. On any subsequence with bounded scaled $`g`$ one has $`g\to0`$. Monotonicity of $`u/\ln u`$ for large $`u`$ applied to (1), with $`u=\ln L`$, gives $`\ln(16W)/\ln\ln(16W)\ge((9/4)^{1/3}-o(1))g^{-1/3}`$, which proves (7). The unrestricted finite cyclic growth problem still allows each affine family to have only small cut atoms.

## A single prescribed mask on the original positions

Set $`m=n-1`$ and occupy position $`j`$ when the number of ones in the ordinary base-two expansion of $`j`$ is odd. This is a prefix of the Thue–Morse word, with $`\lfloor m/2\rfloor`$ or $`\lceil m/2\rceil`$ occupied positions. For **every** choice of signs on this one mask and every residue $`y`$,

~~~math
        \#\{0\le b\lt m:V_b=y\}\le 3\left\lfloor\frac m{L+1}\right\rfloor+2. \tag{8}
~~~

Here $`x^m\ne1`$ holds automatically because $`r\ge n`$. Every test uses only the original positions and no averaging over slopes or assumption about the factorization of $`n-1`$ is needed.

The same inequality holds at any $`m`$ with $`x^m\ne1`$ if the linear support indicator is overlap-free. This means it has no substring of period $`d\ge1`$ and length $`2d+1`$. Thue's overlap-freeness theorem applies to every prefix used here. Consecutive pairs of its bits at positions $`2i,2i+1`$ are complementary, giving the density assertion. [Thue's theorem in Shallit's account](https://assets.cambridge.org/97811087/45246/excerpt/9781108745246_excerpt.pdf#page=4)

To prove (8), let $`B`$ count the return gaps longer than $`L`$, so $`B\le\lfloor m/(L+1)\rfloor`$. If there are no visits, the claim holds. If every gap is short, the whole cyclic signed word repeats one block of length $`d_0`$, and $`d_0`$ divides $`m`$. Three or more such repetitions would violate overlap-freeness in the original linear support word, so there are at most two visits. If $`B>0`$, the short gaps form at most $`B`$ runs between long gaps. If at least one short gap exists, each run consists of copies of the same signed block of length $`d_0`$. Any run contained in the original linear word has length at most $`2d_0`$ by overlap-freeness of its support. At most one run crosses the fixed cut between the end and beginning of that linear word. Both of its pieces have period $`d_0`$, so each has length at most $`2d_0`$. There are consequently at most $`2B+2`$ short gaps and $`3B+2`$ visits, proving (8). If there are only long gaps the same count holds directly.

Along $`g\to0`$, the largest fraction in (8) is at most $`(3+o(1))/L`$ with $`L`$ from (1), since that choice gives $`L=o(n)`$. Thus for a single signing to have a fixed positive fraction of all its rotations meet at even one target already forces a positive ordinary growth rate. For a fraction $`\epsilon\to0`$ attained along $`\epsilon m\to\infty`$, (8) yields $`L\le(3+o(1))/\epsilon`$. The inversion used in (7) gives the same coefficient $`9/4`$ with $`1/\epsilon`$ in place of $`W`$.
