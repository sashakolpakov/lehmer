# When an ordinary sparse subset sum has a second short representation

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Choose any $`m`$ sites $`D\subseteq\{0,\ldots,n-1\}`$. A uniform $`k`$-element subset $`S`$ of $`D`$ is **ambiguous** if some other subset of $`D`$ of size at most $`k`$ has the same ordinary sum of powers of $`x`$. Write $`q_{D,k}`$ for its probability. The mask and multiplier may vary arbitrarily with the prime.

There are absolute constants $`c,C>0`$ such that, for all sufficiently large $`m`$ and

~~~math
 1\le k\le c\left(\frac{\ln m}{\ln\ln m}\right)^{1/4},
 \qquad q_{D,k}\le C\frac{k^2}{m}.
~~~

Moreover, **if $`q_{D,k}>Ck^3/m^2`$ then the first $`n`$ ordinary powers have more than $`e^{n/55}`$ distinct subset sums**. The same test works on a mask anywhere in an exponent interval of span at most $`32n`$, including a mask with repeated power values. In the original window the values are always distinct. The bound on $`q_{D,k}`$ also holds for any $`m`$ distinct integer exponents at any complex nonzero $`x`$ of infinite multiplicative order.

The event tests each ordinary word against *every* competing word of equal or smaller weight. The source, the whole ambient window and the two weights may all vary. Related results count collisions of two flips about a shared random tape or establish near uniqueness for fixed-size multisets at selected multipliers on longer windows. [Two flips about one tape](../2026-12-09/when-distinct-fixed-weight-flips-first-collide-at-a-native-algebraic-unit.md) · [Long windows and selected multipliers](../2026-12-15/near-unique-sums-and-products-on-long-prime-power-windows.md)

## Counting one minimal subsum

Call a signed zero sum primitive if every nonempty proper subsum with its inherited signs is nonzero. Fix one term in a primitive relation with $`a`$ positive and $`b\le a`$ negative sites. Each possible choice of the other $`j=a+b-1`$ terms solves a prescribed nonzero target equation, and no nonempty part of those $`j`$ terms vanishes. For $`a\ge2`$, the number of such relations on $`D`$ with the specified positive site, summed over $`0\le b\le a`$, is at most

~~~math
 B_a=\exp(Aa^5\ln(2a))
~~~

for an absolute $`A`$. In the prime field, the completion estimate for $`j`$ labeled unknown exponents in respective intervals of lengths $`n_i\le\mathop{\mathrm{ord}}_p(x)`$ is $`\exp(A_0j^5\ln(2j))\prod_i(1+n_i/\ln p)`$ for each sign choice. Here length counts integer positions, so $`n_i=n`$ works even when the order equals $`n`$. Since $`n\le(2/\ln 2)\ln p`$, the extra product, the signs and the choices of $`b`$ are absorbed in $`B_a`$. In a window of span $`32n`$, split it into at most $`33`$ intervals of length at most $`n`$ and allow each unknown its own interval. Over the complex numbers, the unknown power tuples belong to a multiplicative group of rank at most $`j`$, and the characteristic-zero unit-equation bound applies on all integer exponents. [Prime-field completion lemma, equations (1) and (4) and proof](../../research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers) · [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

Assume the powers on $`D`$ are distinct. Cancel common sites in two representations and partition the nonempty signed difference into primitive subsums. One block has at least as many positive as negative terms, since the original word has at least the weight of its competitor. In this block $`a\ge2`$ since all power values are nonzero and distinct. Its positive sites all belong to $`S`$. Any prescribed $`a`$ distinct sites belong to $`S`$ with probability $`(k)_a/(m)_a\le(k/m)^a`$, where the subscripts denote falling factorials. Anchoring one positive site among the $`m`$ possibilities gives the union bound $`m B_a(k/m)^a`$ at each size $`a`$.

The contribution from all $`a\ge3`$ is $`O(k^3/m^2)`$. Indeed the $`a=3`$ term has this size with absolute constant $`B_3`$. Choose $`c`$ small enough that $`A k^4\ln(2k)\le(\ln m)/16`$. For $`4\le a\le k`$ this gives $`B_a\le m^{a/16}`$. The geometric sum starting at $`a=4`$ is $`O(k^4m^{-11/4})`$, which is $`O(k^3/m^2)`$ in the stated range. The $`a=2`$ term contributes $`O(k^2/m)`$.

## The first coefficient and the exponential-growth test

Make a graph on $`D`$ by joining two sites when the sum of their powers has a different representation of weight at most two. Let $`e_D`$ denote its edge count. A replacement uses disjoint sites since values on $`D`$ are distinct and nonzero. If the pair sums to zero, use the empty replacement. Otherwise a relation to a replacement of size one or two is primitive. Indeed a zero subsum of size two would require an equal power on opposite sides or a zero sum of one whole pair, and a complementary singleton cannot vanish. The completion bound at $`a=2`$ gives maximum degree at most $`B_2`$, so $`e_D=O(m)`$.

For $`k\ge2`$ let $`E`$ be the event that $`S`$ contains an edge. Its expected number of contained edges is $`e_D(k)_2/(m)_2`$. Among pairs of distinct edges there are $`O(m)`$ meeting pairs and $`O(m^2)`$ disjoint pairs. The first two Bonferroni inequalities therefore give

~~~math
 \Pr(E)=e_D\frac{(k)_2}{(m)_2}+O\left(\frac{k^4}{m^2}\right).
~~~

Fix one replacement for each edge. If $`E`$ occurs and $`S`$ avoids the replacement sites of any contained edge, that substitution gives an actual competitor. The probability of containing an edge together with at least one of its designated replacement sites is $`O(e_D(k/m)^3)=O(k^3/m^2)`$. Conversely, if ambiguity occurs without $`E`$, the primitive block in the preceding argument must have $`a\ge3`$. Thus

~~~math
 q_{D,k}=e_D\frac{(k)_2}{(m)_2}+O\left(\frac{k^4}{m^2}\right),
 \qquad e_D=0\ \Longrightarrow\ q_{D,k}=O\left(\frac{k^3}{m^2}\right).
~~~

Consequently an ambiguity proportion larger than the second bound forces an edge. Its signed difference is a nonzero integer polynomial after shifting the smallest exponent to zero, of coefficient one-norm at most four and span at most $`32n`$. If power values on the extended mask repeat, the two corresponding sites already give a polynomial of coefficient one-norm two. In either case the all-prime short-relation theorem gives the claimed $`e^{n/55}`$ bound for the original $`n`$ sites. [Four-term test through span 32 times the prime width](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

## Sharpness and the support of an arbitrary mask

Take $`\phi=(1+\sqrt5)/2`$ and $`D=\{0,\ldots,m-1\}`$. The $`m-2`$ relations $`\phi^i+\phi^{i+1}=\phi^{i+2}`$ give distinct edges. Hence $`q_{D,k}\asymp k(k-1)/m`$ throughout the stated range for $`k\ge2`$. This order occurs in the prime fields as well. There are infinitely many primes with a root $`x`$ of $`T^2-T-1`$, for example by the prime divisors of its nonzero integer values. If $`r`$ is the order of such a root, $`p`$ divides the nonzero integer norm of $`\phi^r-1`$, whose absolute value is at most $`4\phi^r`$. Because $`\phi<2`$, every such root has $`r\ge n`$ for all sufficiently large such primes. The same edges persist modulo $`p`$, with $`m=n`$.

On any original mask the unambiguous $`k`$-words give distinct endpoints. With $`k`$ the integer part of the upper allowed weight, there is an absolute $`c_1>0`$ such that the ordinary subset-sum set $`A_D(x)`$ satisfies

~~~math
 |A_D(x)|\ge (1-Ck^2/m)\binom{m}{k},\qquad
 \ln |A_D(x)|\ge c_1\frac{(\ln m)^{5/4}}{(\ln\ln m)^{1/4}}.
~~~

The second estimate uses $`\binom{m}{k}\ge(m/k)^k`$. Counting every word up to this weight can contribute only $`\exp(o(m))`$ endpoints. A uniform positive exponential rate on the original word remains open in the case of ambiguity at most $`Ck^3/m^2`$ on every tested mask and weight.
