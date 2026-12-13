# Additive Sidon and affine spacing for small binary-support multipliers

Fix $`C>0`$, $`0<\delta<1/2`$ and $`n=\lceil C\log p\rceil`$. Let $`B_p`$ consist of the multipliers $`x\in\mathbb F_p^\times`$ of order at least $`(\log_2 p)^2`$ for which the binary subset sums of $`1,x,\ldots,x^{n-1}`$ take at most $`p^\delta`$ values. For $`u=\delta/C`$ sufficiently small, the following hold at a density-one set of primes.

- **Every nonzero pair sum in $`B_p`$ determines its unordered pair, including multiplicity.** In particular, choosing at most one of $`x,-x`$ gives an additive Sidon set.
- **Any two distinct elements of $`B_p`$ have circular distance greater than $`p^\theta`$**, for any fixed $`0<\theta<1-2\rho`$. Here $`\rho`$ is the native polynomial counting exponent specified below.
- More generally, prescribe on each dyadic interval $`X<p\le2X`$ at most $`X^{\theta+o(1)}`$ rational affine lines, each given by an integer equation $`aX_1+bX_2+c=0`$ with $`ab\ne0`$ and coefficients bounded by a fixed power of $`X`$. The only prescribed lines meeting $`B_p\times B_p`$ are the two rational lines $`X_2=\pm X_1`$. For example, the exclusion holds simultaneously for every such line of primitive coefficient height at most $`p^\eta`$ when $`3\eta+2\rho<1`$.

The dyadic number of exceptional primes for these conclusions is at most

```math
 X^{\max(2\delta,\,4\rho,\,2\rho+\theta)+o(1)}.
```

The affine and spacing conclusions alone omit the $`4\rho`$ term. There is no hypothesis on the doubling of the individual binary supports. These conclusions constrain the arrangement of multipliers. They allow more than logarithmically many multipliers at a prime.

## Lifting the stated equalities

We use the preliminary native labels in the fixed-exponent inverse theorem. Outside $`X^{2\delta+o(1)}`$ exceptional pairs $`(p,x)`$, each $`x\in B_p`$ is a root modulo $`p`$ of a monic irreducible unit polynomial $`P`$ with degree at most $`n`$ and native binary support size at most $`2p^\delta`$. Cyclotomic candidates cannot supply eligible roots, since a cyclotomic polynomial of degree at most $`n`$ has order $`O(n^{3/2})`$. The polynomials on the dyad lie on a common list of size $`X^{\rho+o(1)}`$, allowing the bounded number of possible lengths. One can use $`\rho=\delta`$ whenever the displayed exceptional exponents permit it. For small $`u`$ one can take the sharper exponent $`\rho=\Gamma_C(\delta)\sim\delta u/(2\log(1/u))`$ of the inverse theorem. The same native bounds give $`H(P)=\log M(P)\le u+O(u^3)+o(1)`$. Choose $`u`$ small enough that $`4\rho<1`$ for the sharper exponent and all these logarithmic measures are strictly below $`h_0=\tfrac12\log((1+\sqrt5)/2)`$, with a fixed margin. [Native label selection, degree and height estimates](counting-small-binary-supports-at-a-fixed-positive-exponent.md#bounding-the-degree-and-counting-its-polynomials)

Every candidate is reciprocal by Smyth's theorem, since $`h_0`$ is below the logarithm of the plastic number. Its degree $`d`$ is at least four. An odd-degree irreducible reciprocal polynomial has a root at $`1`$ or $`-1`$, and a reciprocal quadratic nontorsion unit has integral trace of absolute value at least three. Each root therefore has absolute logarithmic Weil height $`h(\alpha)=H(P)/d<h_0/4`$. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

For an ordered tuple of candidate polynomials and one specified integral affine form $`F`$, form the product of the **nonzero** values $`F(\alpha_1,\ldots,\alpha_j)`$ over all ordered choices of one complex root per polynomial. Use the empty product one. This is a nonzero rational integer, since the terms are algebraic integers and the selected multiset is Galois invariant. There are at most $`n^j`$ terms, each of modulus at most a fixed power of $`X`$ for the forms here, since each individual conjugate has modulus at most $`e^{h_0}`$. Consequently the product has only $`O(n^j)`$ prime divisors on the dyad. Use the four-term form $`X_1+X_2-X_3-X_4`$ on all ordered quadruples, and the prescribed affine forms on all ordered pairs. Removing the prime divisors of these products gives the claimed exceptional count.

To lift an actual congruence, fix a prime over $`p`$ in the common splitting field of the polynomials in its tuple. Each prescribed residue root comes from a complex root at that same prime by reducing the complete monic factorization. A nonzero form value could vanish there only if its rational integer product were divisible by $`p`$. Thus the lifted values satisfy the given equality exactly. Omitting the zero factors permits this test even when the same polynomials already have genuine relations at other root tuples.

## Unique nonzero sums

Beukers and Zagier prove that, for any nonzero algebraic numbers $`w_1,\ldots,w_j`$ summing to a rational integer $`N`$, either $`\sum_i w_i^{-1}=N`$ or $`\sum_i h(w_i)\ge h_0`$. The statement includes $`N=0`$, signs and repeated terms. [Beukers and Zagier, Corollary 2.1](https://webspace.science.uu.nl/~beuke106/heights.pdf#page=3)

For $`x+y=z+w`$, lift this equality and apply the bound to the two roots on the left and the negatives of the two on the right. Their total height is strictly below $`h_0`$. Reducing the reciprocal equality gives $`x^{-1}+y^{-1}=z^{-1}+w^{-1}`$. If the common sum is nonzero, division gives $`xy=zw`$. Equality of sum and product determines the unordered pair.

For any $`A\subseteq B_p`$ with $`m=|A|`$ and $`k=|A\cap(-A)|`$, the number of ordered solutions in $`A^4`$ is exactly

```math
                         2m^2-m-2k+k^2.
```

There are $`k`$ ordered representations of zero. Among the other ordered pairs, the $`m`$ diagonal pairs each have one match and each of the remaining pairs has two. In particular every sign transversal of size $`m`$ has exactly $`m(m+1)/2`$ pair sums.

## Excluding rational affine pairs

Suppose two lifted roots satisfy $`\beta=(a/b)\alpha+t`$ with nonzero relatively prime integers $`a,b`$ and $`t\in\mathbb Q`$. They generate the same degree-$`d`$ field. For any two embeddings, $`b(\beta_i-\beta_j)=a(\alpha_i-\alpha_j)`$. Bézout's identity shows that $`(\alpha_i-\alpha_j)/b`$ and $`(\beta_i-\beta_j)/a`$ are algebraic integers. Multiplying all the ordered differences for each polynomial shows that $`b^{d(d-1)}`$ divides its corresponding nonzero discriminant, and likewise for $`a`$ at the other polynomial. Hadamard's inequality on the native Vandermonde matrix, after factoring $`\max(1,|\alpha_i|)^{d-1}`$ out of each row, gives the bound $`d^d M(P)^{2(d-1)}`$ for the absolute discriminant. Consequently

```math
                 |a|,|b|\le d^{1/(d-1)}e^{2h_0/d}<2
                 \qquad(d\ge 4).
```

Thus $`\beta=s\alpha+t`$ with $`s=\pm1`$ and $`t\in\mathbb Z`$, since $`\beta-s\alpha`$ is an algebraic integer. Apply Beukers and Zagier to $`\beta,-s\alpha`$, whose sum is $`t`$. Their reciprocal sum is also $`t`$. If $`t\ne0`$, substitution gives $`\alpha\beta=-s`$, making $`\alpha`$ quadratic at most. This contradicts $`d\ge4`$, so $`t=0`$. Applied to all nonzero integer differences through $`(2X)^\theta`$, this proves the circular spacing bound as well as the general affine exclusion.

As an exact check on root multiplicities, take Lehmer's polynomial $`P(X)=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1`$ and put $`F(X)=P(X)P(-X)`$. The ordered-pair-sum resultant $`\mathop{\mathrm{Res}}_X(F(X),F(Y-X))`$ factors as $`Y^{20}\,2^{20}F(Y/2)U(Y)^2`$, with $`U`$ squarefree of degree 180 and coprime to $`Y F(Y/2)`$. Integer polynomial division, a square test and two polynomial gcds verify the 20 diagonal values, 180 nonzero off-diagonal values and the 20 representations of zero. The same root set meets exactly the two stated lines among the 242 primitive triples with $`1\le a\le4`$, $`1\le |b|\le4`$ and $`|c|\le4`$, as checked by the resultants with $`b^{20}F((-aX-c)/b)`$.
