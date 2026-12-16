# Counting multipliers whose entire power window stays in one arc

Let $`p`$ be an odd prime, $`n=\lceil\log_2 p\rceil`$ and $`0<\eta<1/2`$. Write $`B_\eta(x,n)`$ for the residues $`\xi`$ with $`\|\xi x^j/p\|\le\eta`$ for every $`0\le j<n`$, where $`\|\cdot\|`$ is distance to the nearest integer. At every prime, for any $`H\to\infty`$ and $`H=o(n)`$,

~~~math
 \#\{x\in\mathbb F_p^\times:\ |B_\eta(x,n)|\ge p e^{-H}\}
                       \le \exp\big((1+o_\eta(1))H\big).                \tag{1}
~~~

For fixed sufficiently small $`s>0`$, the number with $`|B_\eta(x,n)|\ge p^{1-s}`$ is at most $`p^{s(1+O_\eta(1/\ln(1/s)))+o(1)}`$. No order restriction is needed. The estimate counts the possible multipliers even if $`H`$ grows too slowly for a factor of $`n`$ to be absorbed into $`e^{o(H)}`$. The [pointwise Bohr inequality](simultaneous-approximation-of-every-binary-generator-from-its-subset-sums.md) explains why the size of this set of frequencies detects ordinary binary growth.

## Sampling positions from the power window

Fix $`m\le n`$ and let $`A_x(\xi)=m^{-1}\sum_{j<m}e^{2\pi i\xi x^j/p}`$. There is a constant $`0<c_\eta<1`$ such that for any positive integer $`h`$ and all sufficiently large $`p`$,

~~~math
        \mathbb E_\xi |A_x(\xi)|^{2h}
                     \ge c_\eta^{2h}|B_\eta(x,n)|/p .                  \tag{2}
~~~

For $`\eta<1/4`$ use $`c_\eta=\cos(2\pi\eta)`$ and take real parts on $`B_\eta(x,n)`$. For general $`\eta`$ choose $`M=\lceil2/\cos^2(\pi\eta)\rceil`$, $`p>M`$, and form $`f(t)=1-F_M(t-1/2)`$ with $`F_M(t)=M^{-1}|\sum_{j<M}e^{2\pi ijt}|^2`$. Then $`f\ge1/2`$ when $`\|t\|\le\eta`$. Its cosine coefficients $`a_l`$, $`1\le l<M`$, have total absolute value $`M-1`$ and its constant coefficient is zero. For each $`\xi\in B_\eta(x,n)`$ one has $`\sum_l a_l\Re A_x(l\xi)\ge1/2`$. Convexity with weights $`|a_l|/(M-1)`$ gives $`\sum_l |a_l|\,|A_x(l\xi)|^{2h}/(M-1)\ge [2(M-1)]^{-2h}`$. Sum over this Bohr set and extend the nonnegative terms to all characters. Each dilation $`\xi\mapsto l\xi`$ is a permutation, giving (2) with $`c_\eta=1/[2(M-1)]`$.

Draw two independent ordered lists of $`h`$ positions uniformly with replacement from $`0,\ldots,m-1`$. Character orthogonality identifies the left side of (2) with the probability $`C_h(x)`$ that their sums of powers agree. If their position multisets agree, the collision occurs at every $`x`$. Denote this probability by $`D`$. A list with a prescribed multiset has at most $`h!`$ orderings, so $`D\le h!/m^h`$. If $`h<p`$, all other pairs give a nonzero polynomial modulo $`p`$, of degree at most $`m-1`$. Consequently

~~~math
      \sum_{x\in\mathbb F_p^\times}(C_h(x)-D)\le (m-1)(1-D).
~~~

Put $`A=\ln(1/c_\eta)`$. If $`h[\ln(m/h)-2A]\ge H+\ln2`$, then $`D\le e^{-H-2Ah}/2`$. Each multiplier counted in (1) contributes at least $`e^{-H-2Ah}/2`$ to the last sum. Its count is at most $`2(m-1)e^{H+2Ah}`$. In particular, when $`L=\ln(m/(H+1))\ge\max(2,2\ln3+4A)`$, take $`h=\lceil 2(H+\ln2)/L\rceil`$. Indeed $`h\le3(H+1)`$, so $`\ln(m/h)-2A\ge L/2`$. These choices have $`h<p`$ at the natural width.

For fixed $`s`$ in the stated range take $`m=n`$ and $`H=s\ln p`$. Then $`L=\ln(1/s)+O(1)`$ and $`\ln n=o(\ln p)`$. For (1) take $`m=\min(n,\lfloor e^{\sqrt H}\rfloor)`$. Now $`m/(H+1)\to\infty`$, $`h=o(H)`$ and $`\ln m=o(H)`$. This proves both assertions.

## Equal-weight collisions in the original binary word

At $`0<\eta<1/4`$, the positions can also be chosen without replacement. Put $`c_\eta=\cos(2\pi\eta)`$, take $`1\le h\le m`$, and let $`C_h^{\rm set}(x)`$ be the collision probability for the sums on two independent uniform $`h`$-subsets of the first $`m`$ sites. Then

~~~math
 C_h^{\rm set}(x)\ge c_\eta^{2h}|B_\eta(x,n)|/p,\qquad
 \sum_x\left(C_h^{\rm set}(x)-\binom mh^{-1}\right)
                \le(m-1)\left(1-\binom mh^{-1}\right),
~~~

where the sum is over $`x\in\mathbb F_p^\times`$. For the first inequality fix $`\xi\in B_\eta`$ and set $`z_j=e^{2\pi i\xi x^j/p}`$. The transform of the uniform subset sum is the elementary symmetric polynomial $`e_h(z_0,\ldots,z_{m-1})/\binom mh`$. Every root of $`P(T)=\prod_{j<m}(T-z_j)`$ has real part at least $`c_\eta`$. Differentiation preserves this half-plane property: at every point to its left the real part of $`P'/P=\sum_j(T-z_j)^{-1}`$ is strictly negative. Iterating shows all $`h`$ roots of $`P^{(m-h)}`$ have modulus at least $`c_\eta`$. Their product equals the stated transform, by taking the constant and leading coefficients, so its modulus is at least $`c_\eta^h`$. Integrating its squared modulus proves the bound. For the second inequality, identical subsets have probability $`1/\binom mh`$, and each pair of distinct subsets defines a nonzero signed polynomial of degree less than $`m`$.

In particular, at $`|B_\eta(x,n)|\ge p e^{-H}`$, if $`\binom mh\ge2e^{H}c_\eta^{-2h}`$, at least a fraction $`e^{-H}c_\eta^{2h}/2`$ of ordered pairs of $`h`$-subsets are distinct collisions. Removing their common positions gives disjoint nonempty sets of equal size at most $`h`$ with the same power sum. For $`H\to\infty`$, $`H=o(n)`$ one may take $`m=n`$ and $`h=(1+o_\eta(1))H/\ln(n/H)`$ whenever $`H/\ln(n/H)\to\infty`$. Indeed $`\binom nh\ge(n/h)^h`$, and taking $`h=\lceil H/\ln(n/H)\rceil`$ already leaves the excess $`h(\ln\ln(n/H)-2\ln(1/c_\eta)-o(1))`$ beyond the required exponent. The exact binomial criterion also covers bounded $`h`$.

## Arcs at moving roots of two

Suppose $`x^a=\pm2`$ or $`x^{-a}=\pm2`$ for an integer $`1\le a\le n`$. These estimates also work at arbitrary widths $`n\ge a`$. Reversing the list preserves the Bohr count by relabeling frequencies, so assume $`x^a=\pm2`$. Group the positions into $`a`$ lanes of indices congruent modulo $`a`$. At $`0<\eta\le1/3`$ and $`p>3`$, if two successive phases in a lane have absolute centered representatives at most $`\eta`$, these representatives are related by ordinary signed doubling. Wrapping would require $`3\eta\ge1`$; equality would require denominator three. Thus on $`B_\eta(x,n)`$ the total squared distance to zero of all $`n`$ phases is at most $`4a\eta^2/3`$, by geometric summation backwards from the last site of each lane. Since $`-\ln\cos^2(\pi t)\ll t^2`$ on $`|t|\le1/3`$, the fair binary collision Fourier product is at least $`e^{-O(a)}`$ on this set. The moving-root min-entropy estimate bounds the largest fair endpoint probability, hence also the fair collision probability, by $`e^{O(a)}\max(1/p,2^{-n})`$. It follows that

~~~math
                |B_\eta(x,n)|\le e^{O(a)}\max(1,p2^{-n})
                     \qquad (0<\eta\le1/3).                              \tag{3}
~~~

At the natural width and $`a=o(n)`$ this bounds the number of simultaneous frequencies by $`p^{o(1)}`$. [Moving-root min-entropy bound, equation (1)](../../research/lehmer-mahler-measure/binary-growth-at-moving-roots-of-two-in-a-prime-cycle.md)

There is a bound at every $`0<\eta<1/2`$ in terms of one real doubling map. Let $`W_m(\eta)`$ count the binary words of length $`m`$ which begin the binary expansion of some $`t\in[0,1)`$ satisfying $`\|2^j t\|\le\eta`$ for $`0\le j<m`$. Use the terminating expansion at dyadic points. Splitting a word shows $`W_{m+l}\le W_m W_l`$. Thus $`h_\eta=\lim_{m\to\infty}m^{-1}\ln W_m`$ exists. A dyadic interval with closure inside $`(\eta,1-\eta)`$ excludes at least one whole initial word of its length, so $`h_\eta<\ln2`$.

Write $`m_j`$ for the lengths of the $`a`$ lanes. The initial phase of each lane begins with one of these $`W_{m_j}(\eta)`$ words, since signed doubling has the same absolute distances as doubling. Split each allowed word interval into four more intervals by adding two binary places. Two frequencies in the same refined intervals on every lane have initial differences of absolute value at most $`2^{-m_j-2}`$. Their differences after every subsequent doubling have distance at most $`1/8`$. Each cell therefore contains at most $`|B_{1/8}(x,n)|`$ frequencies, by subtraction of a fixed member. Hence

~~~math
   |B_\eta(x,n)|\le e^{O(a)}\max(1,p2^{-n})\prod_{j< a} W_{m_j}(\eta).
~~~

In particular, at the natural width and $`a=o(n)`$ one gets $`|B_\eta(x,n)|\le\exp((h_\eta+o(1))n)`$. At $`\eta=3/8`$ there is an explicit improvement. A nonzero rational phase with odd prime denominator avoids all dyadic endpoints. Every three-bit block of its allowed initial word avoids both $`011`$ and $`100`$ since these lie in the gap $`(3/8,5/8)`$ up to endpoints. After its first change the bits must alternate, giving at most $`2m+2`$ possible length-$`m`$ words including the zero phase. The cell bound then gives

~~~math
   |B_{3/8}(x,n)|\le e^{O(a)}(1+n/a)^a\max(1,p2^{-n}).                 \tag{4}
~~~

Thus the $`p^{o(1)}`$ conclusion extends to $`3/8`$ on the same moving-root family.

## Complete exclusion for larger integer bases

Let $`b\ge3`$, $`0<\eta\le1/(b+1)`$ and $`p>b+1`$. Suppose $`x^a=\sigma b`$ for a sign $`\sigma`$ and $`1\le a\le n`$, and that $`T^a-\sigma b`$ is irreducible over $`\mathbb Q`$. This holds, for example, at every $`a`$ when $`b`$ is prime by Eisenstein. Then

~~~math
 b^n>p b^{-1}(\eta b^2\sqrt a)^a
          \quad\Longrightarrow\quad B_\eta(x,n)=\{0\}.                 \tag{5}
~~~

Again $`x^{-a}=\sigma b`$ gives the same result. To prove (5) suppose $`\xi\ne0`$ lies in the Bohr set. The centered integers $`z_j\equiv\xi x^j\pmod p`$ at the start of each lane evolve by ordinary multiplication by $`\sigma b`$. Indeed wrapping between two allowed readings would require $`(b+1)\eta\ge1`$, with equality requiring a denominator dividing $`b+1`$. Consequently $`|z_j|\le\eta p b^{1-m_j}`$ and $`m_j+j/a\ge n/a`$ for $`0\le j<a`$.

Set $`Z(T)=\sum_{j<a}z_jT^{a-1-j}`$. In $`\mathbb F_p[T]/(T^a-\sigma b)`$ one has $`(T-x)Z=0`$, and the annihilator of $`T-x`$ in this quotient has dimension one. Thus multiplication by $`Z`$ has rank at most one there. Its integral determinant in $`\mathbb Z[T]/(T^a-\sigma b)`$ is divisible by $`p^{a-1}`$ and is nonzero by irreducibility and $`\deg Z<a`$. At the $`a`$ complex roots on the circle of radius $`b^{1/a}`$, Parseval for the finite Fourier matrix and the arithmetic–geometric mean bound give

~~~math
 p^{a-1}\le |\mathrm{Res}(T^a-\sigma b,Z)|
 \le b^{a-1}\left(\sum_{j< a}|z_j|^2 b^{-2j/a}\right)^{a/2}
 \le b^{-1}(\eta p b^2\sqrt a)^a b^{-n}.
~~~

This contradicts (5). At the natural width, for every fixed prime $`b\ge3`$ and fixed $`\epsilon>0`$, (5) applies at all sufficiently large primes whenever $`a\le(2\ln(b/2)-\epsilon)n/\ln n`$. There are then no nonzero frequencies with every power in the prescribed arc. [Reversed-polynomial determinant at roots of two](../../research/lehmer-mahler-measure/binary-growth-at-moving-roots-of-two-in-a-prime-cycle.md#an-elementary-lower-bound-for-the-spectral-gap)
