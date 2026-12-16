# Two signed returns with one missing position at nearby even widths

Let $`m\ge2`$ be even. A signed word of width $`m`$ with a hole at $`a`$ is a polynomial $`F(T)=\sum_{0\le j<m} f_jT^j`$ with $`f_a=0`$ and all other coefficients in $`\{-1,1\}`$. The signs are unrestricted. Two such words of widths $`m`$ and $`m+4`$ have **no common irreducible reciprocal noncyclotomic factor over the integers**, for every choice of signs and hole positions. The offset four is relevant because the reciprocal masks at those widths have at most two common roots in characteristic two.

Consequently, let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ of order at least $`n`$. Suppose both words vanish at $`x`$, $`m+4\le4n`$, and each word has at most $`16{,}384`$ sign changes when its hole is erased. Then the first $`n`$ powers of $`x`$ have **more than $`\exp(n/55)`$ distinct binary subset sums**. An interior-width version below allows more than six billion sign changes.

## The exact reciprocal gcd of a mask

Work in $`\mathbb F_2[T]`$. Put $`S_m=1+T+\cdots+T^{m-1}`$ and $`B_{m,a}=S_m+T^a`$. Its reversal with respect to the full width is $`B^*_{m,a}=T^{m-1}B_{m,a}(T^{-1})=S_m+T^{m-1-a}`$. Define $`D_j=(T^j-1)/(T-1)`$ for $`j\ge1`$, in particular $`D_1=1`$. Then

~~~math
\gcd(B_{m,a},B^*_{m,a})=D_{u}D_{v},\qquad
u=\gcd(m-1,a),\qquad v=\gcd(m+1,a+1).
~~~

Indeed, $`0`$ and $`1`$ are excluded as common roots, including for end holes. Any other common root $`z`$ satisfies $`z^{2a}=z^{m-1}`$ and $`z^m+1=(z+1)z^a`$. Squaring the second equation and using the first gives

~~~math
                  (z^{m-1}+1)(z^{m+1}+1)=0.
~~~

If $`z^{m-1}=1`$, the original equation gives $`z^a=1`$. If $`z^{m+1}=1`$, it gives $`z^{a+1}=1`$. Conversely either pair makes $`z`$ a common root. The odd integers $`m-1`$ and $`m+1`$ are coprime, so the two root sets are disjoint. All common roots are simple in the gcd since $`B_{m,a}+B^*_{m,a}=T^a+T^{m-1-a}`$ and the exponent difference is odd. This proves the formula. For example, one hole at $`a=1`$ already gives gcd one at every even width.

Let $`b`$ be the hole at width $`m+4`$. A common root of the two reciprocal gcds has odd order greater than one dividing one of $`m-1,m+1`$ and one of $`m+3,m+5`$. Their differences are $`2,4,6`$, so the order must be three and the only possible pair is $`m-1,m+5`$. The exact monic gcd of all four masks is therefore

~~~math
\gcd(B_{m,a},B^*_{m,a},B_{m+4,b},B^*_{m+4,b})=
\begin{cases}
 T^2+T+1,&m\equiv1,\ a\equiv0,\ b\equiv2\pmod3,\\
 1,&\text{otherwise}.
\end{cases}
~~~

If a monic irreducible reciprocal polynomial $`P`$ divides both signed words in characteristic zero, it divides their padded reversals as well. Its reduction remains monic of the same degree and divides all four masks. Hence its degree is at most two. A reciprocal irreducible nontorsion quadratic has the form $`T^2-tT+1`$, with $`t\in\mathbb Z`$ and $`|t|\ge3`$. Its larger root in modulus is at least $`(3+\sqrt5)/2>2`$. Every signed word has all roots of modulus less than two because at $`|z|\ge2`$ its leading monomial strictly dominates the sum of the absolute values of all lower monomials. Reciprocal linear factors are cyclotomic. This proves the characteristic-zero assertion, including the exceptional mod-three class.

## Vanishing at the same prime multiplier

Write $`Y`$ for the ordinary binary subset-sum count at width $`n`$. If $`\ln Y\le n/55`$, the fixed-scale inverse bound gives $`n\ge256`$ and a common monic irreducible nontorsion unit polynomial $`P`$ with $`P(x)=0\bmod p`$, $`d=\deg P\le(\ln p)/12`$ and $`H=\ln M(P)<3/160`$. In particular $`P`$ is reciprocal by Smyth's nonreciprocal measure bound. [Fixed-scale inverse and degree estimate](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

If a word $`F`$ has $`s`$ sign changes after erasing its hole, its nonzero positions are a union of at most $`s+2`$ intervals on each of which the sign is constant. Thus $`W=(T-1)F`$ has $`\|W\|_1\le2s+4`$. It vanishes at $`x`$ and has degree at most the width. If $`P`$ does not divide $`W`$, their nonzero integral resultant is divisible by $`p`$. Bounding $`W`$ on every conjugate root of $`P`$ then gives

~~~math
                  \ln p\le d\ln\|W\|_1+(\deg W)H.
~~~

When $`s\le16{,}384`$ and the width is at most $`4n`$, the right-hand side is strictly less than $`(7/8)\ln p+3n/40<\ln p`$. Here $`\ln(32772)<10.5`$ and $`\ln p/n>(1-1/n)\ln2>3/5`$. Hence $`P`$ divides $`W`$, and irreducibility and nontorsion imply $`P\mid F`$. Applying this to both words contradicts the characteristic-zero assertion. This proves the stated all-prime bound.

When $`m+4<n`$, there is a second sufficient condition, $`4s+4\le e^{24}`$ for each word. Indeed $`\|W\|_2^2\le4s+4`$ since each sign change between adjacent nonzero positions contributes four, and there are at most four transitions between zero and a nonzero coefficient, counting both outer boundaries. The fixed-scale inverse forces the same $`P`$ to divide every returning $`W`$ of degree below $`n`$ and Euclidean norm at most $`e^{12}`$. The same contradiction follows. Both bounds are conditional on the existence of the two specified modular returns. [Simultaneous divisibility at the original width](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations)
