# A quadratic identity between ordinary interval sums that forces exponential growth

For prime $`p`$, take $`x\in\mathbb F_p^\times`$ of order at least $`n=\lceil\log_2p\rceil`$. Write $`Y_n`$ for the number of distinct binary subset sums of $`1,x,\ldots,x^{n-1}`$ and $`[j]_T=1+T+\cdots+T^{j-1}`$ for $`j\ge1`$.

**Theorem.** Take any finite list of integer vectors of length $`m\ge1`$, each supported on one parity of sites. The parity may differ between vectors. Let $`C`$ be the sum of their outer products and put $`S=\sum_{i,j}|C_{ij}|`$. If $`1\le b\le8`$, $`b(m+3)\le32n`$, $`S\le127^2`$, and $`y=x^b`$ satisfies the following equation in the prime field, then $`Y_n>\exp(n/55)`$.

~~~math
 (1+y)[m+1]_y=
 \sum_{i,j}C_{ij}y^{1+|i-j|/2}
       [\min(i,j)]_y[m+1-\max(i,j)]_y.                                    \tag{1}
~~~

Use ordered pairs with $`C_{ij}\ne0`$ in the sum. Every bracket is a sum of consecutive powers. With one occupied site $`i`$ of weight $`a`$, for example, the test reads $`(1+y)[m+1]_y=a^2 y[i]_y[m+1-i]_y`$. The bound applies to any rank of the integer Gram matrix $`C`$. It allows the lengths of the intervals to grow with $`p`$.

## Interlacing and the individual factors

Multiply the left side minus the right side of (1), with indeterminate $`T`$, by $`(T-1)^2`$. This gives the monic polynomial

~~~math
 Q(T)=(T^2-1)(T^{m+1}-1)
 -\sum_{i,j} C_{ij} T^{1+|i-j|/2}
       (T^{\min(i,j)}-1)(T^{m+1-\max(i,j)}-1).
~~~

It has degree $`m+3`$, constant coefficient one and $`\|Q\|_1\le4(1+S)`$. Reversing every term around degree $`m+3`$ proves reciprocity.

Take one copy of the $`m`$-vertex path for each of the $`r`$ vectors (use a zero vector if the list is empty). Attach one extra vertex to these paths, using the specified vectors as signed integer edge weights. The symmetric integer adjacency matrix $`A`$ is bipartite because the attachments on each component have one parity. Its principal submatrix after deletion of the extra vertex has all eigenvalues strictly between $`-2`$ and $`2`$. Interlacing leaves at most one eigenvalue above $`2`$, while symmetry of the spectrum supplies its negative as the only possible one below $`-2`$.

Put $`\lambda=z+z^{-1}`$ and $`T=z^2`$. The path characteristic polynomial on $`j`$ vertices is $`U_j=z^{-j}[j+1]_T`$ by the path recurrence, with $`U_0=1`$. The $`(i,j)`$ adjugate entry of the path for $`i\le j`$ is $`U_{i-1}U_{m-j}`$ by expansion along the segment joining the sites. The bordered determinant is $`\lambda U_m^r-U_m^{r-1}\sum_{i,j}C_{ij}U_{\min(i,j)-1}U_{m-\max(i,j)}`$. Consequently

~~~math
 z^{rm+1}\det\big((z+z^{-1})I-A\big)
       =[m+1]_{z^2}^{\,r-1}\frac{Q(z^2)}{(z^2-1)^2}.                      \tag{2}
~~~

This polynomial identity includes zeros of the path denominator. If the matrix has spectral radius above two, the outside roots of (2) in $`z`$ are a simple pair $`z_0,-z_0`$ with $`z_0>1`$. In $`T`$ there is just one outside root $`\beta=z_0^2`$. The Mahler measure of the polynomial in (2) is $`\beta`$, so the theorem for integer symmetric matrices gives $`\beta\ge\tau`$, where $`\tau=1.1762808\ldots`$ is the degree-ten benchmark. By Kronecker's theorem, any noncyclotomic irreducible factor of the monic unit polynomial $`Q`$ must contain an outside root. Thus **every** such factor has measure at least $`\tau`$. If the matrix has spectral radius at most two, all factors are cyclotomic. [McKee and Smyth, Corollary 2 and their definition of matrix Mahler measure](https://arxiv.org/pdf/0907.0371#page=3)

## From a factor bound to ordinary sums at the original prime

For $`n\le255`$, adding a nonzero direction gains at least one point until saturation, so $`Y_n\ge\min(n+1,p)>e^{n/55}`$. Suppose $`n\ge256`$ and $`g=(\log Y_n)/n\le1/55`$. The fixed-scale inverse estimate gives a monic irreducible nontorsion unit polynomial $`P`$ with $`P(x)=0\bmod p`$, $`d=\deg P\le(\log p)/12`$ and $`H=\log M(P)<3/160`$. Smyth's bound makes $`P`$ reciprocal. [Fixed-scale inverse, with the constants](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

For a root $`\alpha`$ of $`P`$, the log measure of $`\alpha^b`$ is at most $`bH`$ by powering the conjugates with multiplicity. Here $`bH<3/20<\log\tau`$, using $`\tau>7/6`$. The factor bound excludes $`Q(\alpha^b)=0`$. However $`P`$ and $`Q(T^b)`$ vanish at both $`x`$ and $`x^{-1}`$ modulo $`p`$, which are distinct by the order assumption. Multiplication by $`Q(T^b)`$ on $`\mathbb Z[T]/P`$ has nullity at least two modulo $`p`$ by the polynomial gcd formula. Its nonzero integer determinant is therefore divisible by $`p^2`$. Evaluation on the conjugates of $`\alpha`$ gives

~~~math
              2\log p\le d\log(4(1+S))+b(m+3)H.                           \tag{3}
~~~

Under the stated bounds $`4(1+S)<2^{16}<e^{12}`$, so the first term is below $`\log p`$. The second is below $`32n(3/160)=3n/5<\log p`$. This proves the theorem.

There is also a quantitative restriction with varying weights. Along any eligible sequence with $`g\to0`$, uniformly for all representations (1) at each fixed positive stride $`b`$,

~~~math
 g\max\left\{\frac{b(m+3)}n,
        \frac{\log(4(1+S))}{\log(1/g)}\right\}\ge 2\log2-o(1).              \tag{4}
~~~

Indeed the simultaneous inverse bound gives a marked $`P`$ satisfying $`H+(d/n)(v-\log v-C_0)\le g+O(g^3)`$ for $`v=\log(1/g)`$. For fixed $`b`$ its measure eventually excludes all factors of $`Q(T^b)`$ as above. Divide (3) by $`n`$ and bound the right side by the product of $`g+O(g^3)`$ and the maximum in (4) with $`v-\log v-C_0`$ as the second denominator. This proves (4). [Simultaneous degree and measure bound, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

For example, at $`b(m+3)=O(n)`$ and $`S\le n^a`$ for fixed $`a>0`$, any such sequence satisfies $`g\ge((2\log2)/a-o(1))\log\log n/\log n`$, by inverting $`g/\log(1/g)\ge((2\log2)/a-o(1))/\log n`$. With bounded $`S`$ at linear width the rate is bounded away from zero. The remaining question for this method is whether the slow multipliers can always be covered by such identities or excluded by another argument.

## A condition on closed walks formed from the powers themselves

At stride one use the steps $`v_i=(x^i,x^{-i})`$ in $`\mathbb F_p^2`$. Take any finite collection of integer words $`u`$ on $`0,\ldots,h`$ such that $`\sum_i u_iv_i=0`$ for each word. When $`x\ne x^{-1}`$ define its normalized doubled oriented area by

~~~math
 D_x(u)=\frac{\sum_{i\lt j}u_i u_j\det(v_i,v_j)}{x-x^{-1}}.
~~~

The determinant sum is the usual doubled area of a closed polygonal walk, interpreted over the prime field. If the sum of these areas is one in $`\mathbb F_p`$, $`2h+4\le32n`$ and $`\sum_u\|u\|_1^2\le127^2`$, then $`Y_n>e^{n/55}`$. This gives a sufficient test using only the positions, signs and areas of actual reciprocal relations. At the same widths, any fixed number of closed walks with $`u_i\in\{-1,0,1\}`$ and area sum one gives $`g\ge(\log2-o(1))\log\log n/\log n`$ along sequences with $`g\to0`$, even when the walks use a positive fraction of all positions.

To see this take $`m=2h+1`$ and place each word on the odd path sites $`1+2i`$. Write $`A_u(X)=\sum_{i,j}u_i u_j X^{|i-j|}`$ and $`U(X)=\sum_i u_i X^i`$. Closure gives $`U(x)=U(x^{-1})=0`$. Consequently $`A_u(x)+A_u(x^{-1})=2U(x)U(x^{-1})=0`$ and $`A_u(x)=-(x-x^{-1})D_x(u)`$. Expanding the two binomials of the quadratic term in $`Q`$ gives, for this word,

~~~math
 x^{m+2} A_u(x^{-1})+x A_u(x)-x^2U(x)^2-x^{m+1}U(x^{-1})^2
 =x(1-x^{m+1})A_u(x).
~~~

Thus the combined polynomial at $`x`$ is $`(x^{m+1}-1)(x^2-1+x\sum_u A_u(x))`$, which vanishes for total normalized area one. Also $`S\le\sum_u\|u\|_1^2`$. Apply the theorem, or (4) with $`S=O(n^2)`$ for the dense signed walks. For small $`g`$ this excludes an area value even among simultaneous collections of many signed returns. Showing that the required area occurs in the unrestricted problem remains open.
