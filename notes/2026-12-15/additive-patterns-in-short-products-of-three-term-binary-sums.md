# Additive patterns in short products of three-term binary sums

For an odd prime $`p`$, put $`n=\lceil\log_2p\rceil`$. Write $`Y_p(x)`$ for the number of distinct subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. At a multiplier of order at least $`n`$ consider the three-term endpoints

~~~math
                         b_j=1+x^j+x^{3j},\qquad 1\le 3j\lt n.
~~~

Fix $`0<\delta<1/2`$, an integer $`r\ge2`$, and any $`\epsilon>0`$. There is a fixed $`J=J(\delta,r,\epsilon)`$ such that the following holds on a set of primes of relative density one. Allow products of at most $`\lfloor p^\epsilon\rfloor`$ nonzero factors from $`b_1,\ldots,b_J`$, with repetition and including the empty product. If this set of products misses **every translate of even one** $`r`$-element subset of the prime field, then

~~~math
                              Y_p(x)>p^\delta .
~~~

This concerns growth of the ordinary binary word at the original multiplier. The product length and the number of available generators are both part of the hypothesis. For example, when $`r=2`$ a single missing difference suffices. All statements about fixed indices refer to sufficiently large primes, so that $`3J<n`$.

## The finite-field estimate

For a nonempty $`Q\subset\mathbb F_p^\times`$ and $`u\ne0`$ use the weight

~~~math
       w(z)=|Q|^{-1}\#\{(a,b)\in Q^2:z=u a/b\},\qquad w(0)=0 .
~~~

It takes values between zero and one and has sum $`|Q|`$. Expand in multiplicative characters with the convention $`\chi(0)=0`$ for every character including the principal one. With Fourier coefficients normalized by $`p-1`$,

~~~math
 |\widehat w(\chi)|=
 \frac{|\sum_{a\in Q}\chi(a)|^2}{(p-1)|Q|},\qquad
 \sum_\chi|\widehat w(\chi)|=1.
~~~

The last identity is orthogonality. Take distinct shifts $`h_1,\ldots,h_s`$, and weights $`w_i`$ arising from arbitrary $`Q_i,u_i`$ as above. Then uniformly in the shifts and in the sets,

~~~math
 \left|\sum_{z\in\mathbb F_p}\prod_{i=1}^s w_i(z+h_i)
       -(p-s)\prod_{i=1}^s\frac{|Q_i|}{p-1}\right|
       \le (s-1)\sqrt p+s .
~~~

Indeed the principal-character term contributes the displayed main term. In each other term use a generator of the multiplicative character group and express its character sum using a polynomial $`\prod_i(T+h_i)^{e_i}`$ with $`0\le e_i<p-1`$, some $`e_i>0`$. Since the shifts are distinct this polynomial is not a $`(p-1)`$st power. The Weil bound uses at most $`s`$ distinct roots. Omitting the points associated with principal characters changes the sum by at most $`s`$. Fourier expansion costs at most the product of the sums of the absolute coefficients, which is one. Because each weight is at most one, a positive main term exceeding the error gives actual translates in the supports and a lower bound on their number. [Multiplicative Weil bound, Theorem 5](https://page.mi.fu-berlin.de/szabo/PDF/SubgraphsPNG.pdf#page=35)

## Applying the estimate at a slow multiplier

Fix $`a`$ strictly between $`1-1/(2r)`$ and $`1`$. Choose an integer $`m`$ large enough that $`a<m/(m+1)`$ and $`a/m<\epsilon`$. The independence theorem for three-term endpoints supplies $`J`$ with the following property. Outside a density-zero set of primes, every eligible $`x`$ with $`Y_p(x)\le p^\delta`$ has $`m`$ indices up to $`J`$ for which all products with exponent vectors in $`[0,T-1]^m`$ are distinct, where $`T=\lfloor p^{a/m}\rfloor`$. In applying the dyadic estimate choose its exponent strictly between $`a/m`$ and $`1/(m+1)`$ to absorb rounding and dyadic endpoints. [Full-width catalogue and injectivity of the product box](multiplicative-independence-of-three-term-ordinary-subset-sums.md#returning-to-one-prime-and-the-original-binary-width)

Take $`Q`$ to be this box, of size $`T^m=(1+o(1))p^a`$, and $`u`$ the product of its $`m`$ generators each to power $`T-1`$. Every element of $`uQ/Q`$ is a product of at most $`2m(T-1)\le p^\epsilon`$ of the specified three-term endpoints, all with nonnegative exponents. Use this same weight at the $`r`$ shifts. The main term is $`(1+o(1))p^{1-r(1-a)}`$, which exceeds the square-root error by a fixed power of $`p`$. Thus each $`r`$-point pattern has at least $`(1-o(1))p^{1-r(1-a)}`$ translates in those products. This proves the first assertion.

For a concrete choice, at $`r=2`$ take $`m=4`$ and $`a=19/25`$. At a slow multiplier, four labels from a bounded prefix suffice. Products of these four labels with each exponent between zero and $`2\lfloor p^{19/100}\rfloor`$ realize every nonzero difference in at least $`(1-o(1))p^{13/25}`$ ordered pairs of distinct values.

## Translates starting at powers of the same multiplier

There is a version at the square-root order cutoff used in the finite-group formulation. Fix $`r,\delta`$ as above and prescribe any $`L(p)\to\infty`$. There exist functions $`J(p)\le\min(L(p),(n-1)/3)`$, $`D(p)=p^{o(1)}`$ and $`W(p)=p^{1/2+o(1)}`$, and a density-one set of primes, with the following simultaneous property. At every slow $`x`$ with $`\mathop{\mathrm{ord}}_p(x)>\sqrt p`$, every window of $`W(p)`$ consecutive powers of $`x`$ contains a $`z`$ such that

~~~math
             z+h_1,\ldots,z+h_r
~~~

are all products of at most $`D(p)`$ factors from the nonzero $`b_j`$ with $`j\le J(p)`$. Here the $`h_i`$ may be any distinct nonzero field elements, chosen after the prime, the multiplier and the window. Every window used is shorter than the order. [Square-root order reduction and shifted-prime divisor bound](ordinary-subset-sum-growth-through-orders-above-the-square-root.md#removing-the-remaining-narrow-interval-of-divisors)

To handle the varying quantities, take successive fixed integers $`k>2r+4`$, $`a_k=1-1/k`$, and $`m_k=2k`$. On sufficiently large dyads for that fixed choice, the product box above has at least $`p^{1-2/k}`$ elements and the shifted quotient uses at most $`p^{2/k}`$ factors. Choose increasing dyadic thresholds so that on the dyads assigned to $`k`$ the exceptional proportion is at most $`1/k`$, the required indices fit inside $`L(p)`$ and the word, and $`p^{1/k}\ge k`$. Increase the starting $`k`$ so that $`1/2+(2r+2)/k<1`$. This supplies a piecewise constant $`k=k(p)\to\infty`$ and the corresponding $`J(p)`$ and $`D(p)=\lceil p^{2/k}\rceil`$. The deletions have relative density zero by summation over dyads.

Set $`A=\lceil p^{1/2+(2r+1)/k}\rceil`$ and $`W=2A-1`$. Outside another set of relative density zero every divisor of $`p-1`$ greater than $`\sqrt p`$ exceeds $`W`$: the smaller complementary divisor in the discarded interval lies between $`X^{1/2-o(1)}`$ and $`\sqrt{2X}`$ on a dyad $`X<p<2X`$. This is the narrow-divisor estimate in the linked square-root reduction. For a window starting at $`x^b`$, apply the finite-field estimate at $`s=r+1`$ shifts, adding shift zero with $`Q_0=\{1,x,\ldots,x^{A-1}\}`$ and $`u_0=x^{b+A-1}`$. This weight is supported in the window and has sum $`A`$. Its main term with the other $`r`$ weights is at least $`(1-o(1))\sqrt p\,p^{1/k}`$, which exceeds the error. This proves the version on the original multiplicative orbit.

The anchored window has length $`p^{1/2+o(1)}`$. The binary word whose cardinality is at issue has only $`\lceil\log_2p\rceil`$ positions. It remains open whether some required pattern must fail at every possible slow multiplier.
