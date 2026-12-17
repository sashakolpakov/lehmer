# Iterating ternary-independent power positions through field degree drops

For a multiplier $`z`$ write $`D_3(n,z)`$ for the greatest size of a subset of positions among $`1,z,\ldots,z^{n-1}`$ on which all sums with digits $`0,1,2`$ are distinct. Such a mask of size $`b`$ also supplies $`2^b`$ distinct ordinary binary sums.

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$, with minimal polynomial $`P`$. Choose a positive $`t`$ such that $`z^t=1`$ at every root $`z`$ of $`P\bmod 3`$ in $`\overline{\mathbb F}_3`$. There is always such a $`t<3^d`$. Take the least common multiple of the multiplicative orders from the distinct irreducible factors. The order for a factor of degree $`a`$ divides $`3^a-1`$. For $`j\ge0`$ put $`d_j=[\mathbb Q(\alpha^{t3^j}):\mathbb Q]`$. For every $`J\ge0`$ the following holds:

~~~math
 \left\lfloor\frac{n}{t3^J}\right\rfloor>d_J^2,\qquad
 \left\lfloor\frac{n}{t3^j}\right\rfloor\ge d_j\quad(0\le j\lt J)
 \quad\Longrightarrow\quad
 D_3(n,\alpha)\ge
 d+\frac{d}{d_J}+
 \sum_{\substack{0\le j\lt J\\d_{j+1}=d_j}}
 \frac{d}{d_j}\left(d_j-\left\lceil d_j/3\right\rceil\right).          \tag{1}
~~~

In particular $`n\ge t3^J(d^2+1)`$ suffices. At most $`\lfloor\log_2(d_0/d_J)\rfloor`$ of the $`J`$ steps decrease the degree. Since every $`d_j\ge2`$, each other step contributes at least $`d/2`$ positions. A bounded residue order $`t`$ therefore permits repeated gains at geometrically spaced widths once the terminal width exceeds the square of its degree. The dependence of this onset on $`t`$ matters when the degree varies.

For a reciprocal polynomial of even degree one can always take $`t\le3^{d/2}+1`$. Each pair of distinct reciprocal irreducible factors of degree $`a`$ contributes a common order dividing $`3^a-1`$. For a self-reciprocal factor other than $`T\pm1`$, inversion acts on the Frobenius orbit as its unique nonidentity involution. Its degree is therefore $`2a`$ and the order divides $`3^a+1`$. The sum of the $`a`$ over these pairs and self-reciprocal factors is at most $`d/2`$. The covering integers $`3^a\pm1`$ are even, and the least common multiple of two even numbers is at most half their product. Since $`(u+1)(v+1)/2\le uv+1`$ for $`u,v\ge1`$, induction gives the asserted bound. The linear factors contribute only orders one and two.

## The terminal mask from a dyadic matroid

Consider a finite list of integral vectors in a lattice, of rational rank $`r`$, giving distinct nonzero points in rational projective space. Use as ambient lattice $`L`$ the integer span of the list. If its maximum ternary-independent size is $`r`$, adjoining any outside vector $`v`$ to any rational basis $`B`$ gives a nonzero relation with coefficients in $`[-2,2]`$. Its coefficient on $`v`$ is necessarily $`\pm1`$ or $`\pm2`$, so $`2L\subseteq\mathbb Z B`$. Consequently every full-rank basis determinant in coordinates of $`L`$ has absolute value a power of two, including one. Reduction preserves the set of bases over every field of odd prime characteristic. In particular the simple rational matroid is representable over both $`\mathbb F_3`$ and $`\mathbb F_5`$, so it is dyadic. A simple rank-$`r`$ dyadic matroid has at most $`r^2`$ elements. Thus more than $`r^2`$ projective points force a ternary-independent mask of size $`r+1`$. [Oxley, Theorem 14.7.1 and Proposition 14.10.22(i)](https://www.math.ens.psl.eu/~benoist/refs/Oxley.pdf#page=592)

For a nontorsion unit, its distinct powers are pairwise nonproportional over $`\mathbb Q`$. Their ratio, if rational, would be a rational algebraic unit and hence $`\pm1`$. The terminal width in (1) therefore contains at least $`d_J+1`$ ternary-independent powers of $`\alpha^{t3^J}`$.

## The masks on each level

For any unit $`\beta`$ and positive stride $`s`$, put $`e=[\mathbb Q(\beta):\mathbb Q(\beta^s)]\le s`$. Every mask on the first $`\lfloor w/s\rfloor`$ positions of $`\beta^s`$ has $`e`$ disjoint copies on the first $`w`$ positions of $`\beta`$. Use the sites $`si+a`$ for $`0\le a<e`$ and selected $`i`$. Every relation among the copies splits into separate relations since $`1,\ldots,\beta^{e-1}`$ are linearly independent over $`\mathbb Q(\beta^s)`$. In particular

~~~math
 D_3(w,\beta)\ge eD_3(\lfloor w/s\rfloor,\beta^s).
~~~

Apply this first with $`s=t`$ and at every subsequent degree-decreasing cubing. At the other cubings put $`\beta=\alpha^{t3^j}`$, $`r=d_j`$ and $`O=\mathbb Z[\beta]`$. Its minimal polynomial reduces to $`(T-1)^r`$ modulo three. Indeed the characteristic polynomial of $`\beta`$ on $`\mathbb Q(\alpha)`$ raises the roots of $`P`$ to their $`t3^j`$th powers with multiplicity, and is the $`(d/r)`$th power of the minimal polynomial. Modulo three every resulting root is one. Thus $`O/3O`$ is $`\mathbb F_3[v]/v^r`$ with $`\beta=1+v`$. The image of $`\mathbb Z[\beta^3]`$ in this algebra is $`\mathbb F_3[v^3]`$, of dimension $`\lceil r/3\rceil`$. As the first $`r`$ powers span, choose $`r-\lceil r/3\rceil`$ of them forming a basis of the additive quotient by this image. Each chosen index lies outside the multiples of three. Its ternary digit is determined by the quotient value regardless of digits on the divisible sites. Hence

~~~math
 D_3(w,\beta)\ge r-\lceil r/3\rceil+D_3(\lfloor w/3\rfloor,\beta^3)
 \qquad(w\ge r).
~~~

At level $`j`$ there are $`d/d_j`$ independent copies as a result of the earlier branchings. The last level contributes $`(d/d_J)(d_J+1)`$. Summation gives (1). The earlier [Frobenius estimate on individual power sites](../../research/lehmer-mahler-measure/frobenius-reserves-on-the-original-binary-power-sites.md) passes to the divisible lane at every step. Branching when the field shrinks keeps all the available copies of the terminal matroid gain.

## Reading the selected sites at prime multipliers

Let $`P(x)=0\bmod p`$, $`x\in\mathbb F_p^\times`$, $`n=\lceil\log_2 p\rceil`$, and $`H=\ln M(P)`$. If (1) supplies $`B`$ positions, then for every integer $`1\le b\le B`$ one has

~~~math
 d\ln(2b)+(n-1)H<\ln p
 \quad\Longrightarrow\quad D_3(n,x)\ge b,\qquad |S_n(x)|\ge2^b.    \tag{2}
~~~

Indeed any nonzero ternary difference on the retained $`b`$ sites gives a nonzero $`C(\alpha)`$ with $`\deg C<n`$ and coefficient one-norm at most $`2b`$. Its integral norm has absolute value at most $`(2b)^d e^{(n-1)H}`$. A modular collision at $`x`$ would force $`p`$ to divide that norm. For each fixed $`P`$ with $`H<\ln2`$, condition (2) eventually holds even at $`b=n`$.

There is also a transfer without the norm inequality in (2). For each fixed $`0<\eta<1`$, outside $`O_\eta(X^\eta)`$ primes up to $`X`$, every sufficiently large prime and every multiplier of order at least $`n`$ with $`n^{-1}\ln |S_n(x)|\le s(\eta)`$ have a marked unit for which reduction is injective on $`S_n(\alpha)+S_n(\alpha)`$. These are exactly the native ternary endpoints. Formula (1) therefore applies with its entire native bound to $`D_3(n,x)`$ for that mark. Here $`S_n`$ denotes the ordinary binary support. [Two-fold sumset transfer and exceptional-prime count](expansion-of-two-dense-blocks-of-binary-sums-at-almost-every-slow-prime.md#one-exceptional-set-for-all-choices-at-the-prime)
