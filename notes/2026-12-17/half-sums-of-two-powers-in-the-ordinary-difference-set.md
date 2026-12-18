# Half-sums of two powers in the ordinary difference set

At an odd prime $`p`$, take $`n=\lceil\log_2 p\rceil`$ and $`x\in\mathbb F_p^\times`$ of order at least $`n`$. Write $`S`$ for the set of subset sums of $`1,x,\ldots,x^{n-1}`$, and $`Y=|S|`$. For a nonempty arithmetic progression $`A`$ of sites in $`[0,n)`$, let $`U_A(x)=\sum_{a\in A}x^a`$. Define two sets of positive displacements $`j-i`$, with $`0\le i<j<n`$, by the following tests. Either sign is allowed independently at each witness.

* For the first set require $`(x^i\pm x^j)/2=U_A(x)-U_B(x)`$ for some two progressions of sites. Their lengths and strides can differ, and they may overlap.
* For the second set require $`(x^i\pm x^j)/2\in S-S`$. The two binary words witnessing membership can use arbitrary sites.

For the first set the following implication holds at every prime. For the second set it holds simultaneously for every eligible $`x`$ outside $`X^{2/(55\ln2)+o(1)}`$ primes in each dyadic interval $`[X,2X)`$. Let $`G`$ be the gcd of any **nonempty** collection of the displacements from the relevant set. Each of the following conditions gives $`Y>e^{n/55}`$.

* $`G\le21800`$, or the odd part of $`G`$ is at most nine.
* $`G=2^a3^b`$ for $`0\le a\le3`$ and arbitrary $`b\ge0`$.

In particular, one dyadic displacement suffices, as does one displacement of length $`3^b`$. The tests use sums at their original multiplier. The period bound underlying them was established for exchanges of two separately returning signed supports and for overlapping signed windows. Here a single membership in a doubled difference set supplies each displacement. [Support exchanges](../2026-12-16/which-support-exchanges-and-cyclic-cuts-can-both-return.md) · [Common odd-part bound](../2026-12-16/ordinary-binary-growth-from-signed-windows-with-large-dyadic-periods.md)

## Lifting the difference

Assume $`Y\le e^{n/55}`$. The all-prime inverse estimate supplies a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$, with monic minimal polynomial $`P`$, degree $`d>1180`$, $`d\le(\ln p)/12`$, and $`H=\ln M(P)<3/160`$. For any integer polynomial $`F`$ vanishing at $`x`$, if $`F(\alpha)\ne0`$ its absolute norm is divisible by $`p`$ and its logarithm is at most $`d\ln\|F\|_1+(\deg F)H`$. [All-prime estimates at the stated exponent](nine-points-on-a-conic-force-exponential-ordinary-subset-growth.md#a-determinant-that-survives-coordinate-inversion)

For progression witnesses, write $`U_A(T)=T^c(1-T^{hs})/(1-T^s)`$ for a progression of $`h`$ sites and positive stride $`s<n`$, using stride one for a singleton. Clear the two denominators in the asserted equality after multiplication by two. The resulting polynomial has degree below $`3n`$ and coefficient one-norm at most $`24`$. Its logarithmic norm bound is less than $`(\ln24)(\ln p)/12+9n/160<\ln p`$ for $`n\ge3`$. The smaller widths already have $`Y>e^{n/55}`$. It therefore vanishes at $`\alpha`$. Both denominators are nonzero at the nontorsion unit, so the original equality lifts.

For unrestricted words fix a dyad and put $`N=\lceil\log_2(2X)\rceil`$, $`B=e^{N/55}`$. There are $`X^{o(1)}`$ possible source polynomials of degree at most $`N`$ and measure at most $`e`$. For each source choose one complex root and stop at the first width through $`N`$ with more than $`B`$ native endpoints, or at $`N`$ if none exceeds $`B`$. There are at most $`2B`$ native endpoints at this width. Exclude the primes in the dyad dividing any nonzero norm of an endpoint difference, and any nonzero norm of

~~~math
              \alpha^i\pm\alpha^j-2(u-v),\qquad 0\le i\lt j\lt N ,
~~~

where $`u,v`$ range over the stopped endpoints. Each logarithmic norm is $`O(N\ln(2N))`$, so it costs $`O(\ln(2N))`$ dyadic primes. The total is $`X^{o(1)}O(N^2 B^2\ln(2N))=X^{2/(55\ln2)+o(1)}`$. Outside these primes the stopped endpoints stay distinct modulo the mark. An input with $`Y\le e^{n/55}\le B`$ cannot have passed a native crossing by width $`n`$. Zero padding includes all its native width-$`n`$ endpoints among the stopped ones. Every witnessed difference equality now lifts by the second norm exclusion. [Endpoint sieve and bounded-measure census](../2026-12-16/which-support-exchanges-and-cyclic-cuts-can-both-return.md#exact-transfer-for-all-supports-at-a-slow-multiplier)

## The common period

Reducing a lifted equality in $`\mathbb Z[\alpha]/2\mathbb Z[\alpha]`$ gives $`\alpha^{j-i}=1`$ there. Thus every displacement is a multiple of the order $`D`$ of $`T`$ in $`(\mathbb F_2[T]/\bar P)^\times`$, where $`\bar P=P\bmod 2`$. Since $`\alpha^{2D}-1\in4\mathbb Z[\alpha]`$ and is nonzero, taking its norm gives

~~~math
                    4^d\le2^d e^{2DH},\qquad
                    D\ge d\ln2/(2H)>21800 .
~~~

If $`t`$ is the odd part of $`G`$, every root of $`\bar P`$ has order dividing $`t`$. Its multiplicity is at most $`d`$. Consequently $`D\le t\,2^{\lceil\log_2d\rceil}<2td`$, giving $`H>\ln2/(4t)`$. This exceeds $`3/160`$ when $`t\le9`$.

Finally suppose $`G=2^a3^b`$ with $`a\le3`$. Write $`D=2^v3^u`$ with $`v\le3`$, $`u\le b`$. When $`u>0`$, some root of $`\bar P`$ has order exactly $`3^u`$, because the odd part of $`D`$ is the least common multiple of the individual root orders. This root has degree $`\mathop{\mathrm{ord}}_{3^u}(2)=2\cdot3^{u-1}`$ over $`\mathbb F_2`$. The order formula follows from $`v_3(4^{3^j}-1)=1+j`$ by induction. Hence $`d/D\ge1/12`$. When $`u=0`$, $`D\le8`$ already. The norm bound in the former case gives $`H\ge\ln2/24>3/160`$. The bounds above leave open a uniform positive exponent for the remaining multipliers. [Prime-power order argument for missing-site masks](../2026-12-15/what-the-missing-positions-in-three-binary-collisions-determine.md)

At a fixed prime $`p>3`$ the progression witnesses occur at only $`O(n^9)`$ multipliers in total. There are $`O(n^3)`$ progressions, $`O(n^2)`$ choices of the two distinguished sites, and two signs. The uncleared polynomial has degree below $`n`$ and an odd coefficient of magnitude one or three at each distinguished site, so it has fewer than $`n`$ roots modulo $`p`$. The larger test with $`S-S`$ allows exponentially many words.
