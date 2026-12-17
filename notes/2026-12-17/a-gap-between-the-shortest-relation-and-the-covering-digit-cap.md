# A gap between the shortest relation and the covering digit cap

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$. Write $`S_n`$ for the ordinary binary subset sums of $`1,x,\ldots,x^{n-1}`$ and $`b`$ for the least positive integer such that $`bS_n=\mathbb F_p`$. The latter allows independent digits from zero through $`b`$. For $`J\ge1`$ define

~~~math
 \sigma_J=\min\{\,\|F\|_1:0\ne F\in\mathbb Z[T],
                       \deg F\le J,\ F(x)=0\bmod p\,\}.
~~~

Here $`\|F\|_1`$ sums absolute coefficients. Fix $`J`$ and assume $`\mathop{\mathrm{ord}}_p x\ge n`$. There are $`\eta_J,c_J>0`$ such that at every sufficiently large prime precisely one of the following alternatives holds:

1. $`b/\sigma_J\le4J+1`$.
2. $`b/\sigma_J\ge p^{\eta_J}`$ and $`|S_n|\ge e^{c_J n}`$.

In the second case $`x`$ is the reduction of a root of one of finitely many monic irreducible nontorsion unit polynomials of degree at most $`J`$ and Mahler measure less than two. Conversely every eligible reduction of a polynomial of this type belongs to the second case for all sufficiently large primes. Both $`b`$ and $`\sigma_J`$ are defined without an algebraic source. The theorem leaves open a positive exponential rate uniform over the first case.

## A factor common to short relations

Suppose $`n\ge2J+2`$, $`F(x)=0\bmod p`$, $`0\ne F\in\mathbb Z[T]`$ has degree at most $`J`$, and $`B=\|F\|_1`$. If $`b>(4J+1)B`$, there is a monic irreducible $`P`$ with

~~~math
 P(x)=0\bmod p,\qquad \deg P\le J,\qquad M(P)\lt p^{1/n}<2.
 \tag{1}
~~~

It divides every integral relation at $`x`$ of degree less than $`n-J`$ and coefficient Euclidean norm at most $`4B`$. The marked factor is a unit polynomial. It is noncyclotomic whenever $`\varphi(\mathop{\mathrm{ord}}_p x)>J`$.

Take $`w=\ln(4B)`$. At length $`u`$ let $`\Lambda_u`$ be the lattice of integral relations of degree less than $`u`$, of index $`p`$ in $`\mathbb Z^u`$. Its canonical low space $`V_u`$ is the initial part of the Euclidean stable filtration through slopes at most $`w`$. Write $`k_u=u-\dim V_u`$. The low lattice has maximal slope at most $`w`$ and the orthogonal high quotient has determinant greater than $`e^{wr}`$ on every positive-rank sublattice of rank $`r`$. Padding and multiplication by $`T`$ take low spaces into the next low space. [Filtration, projection and padding proof](reading-the-infimum-from-two-covering-caps-with-one-prime-size-threshold.md#a-failed-digit-cap-in-one-and-two-dimensions)

For $`J+1\le u\le n`$ let $`U`$ be the real span of the $`u-\deg F`$ shifts of $`F`$, and let $`\pi`$ project to $`U^\perp`$. If $`k_u=0`$, every nonzero vector of $`\Lambda_u^*`$ has length at least $`e^{-w}`$ by duality. The projected lattice $`\Gamma=\pi\Lambda_u`$ is a full lattice in the $`\deg F`$ dimensional complement since $`U`$ is rational. Its dual is $`\Lambda_u^*\cap U^\perp`$. Euclidean transference therefore gives covering radius at most $`J e^w/2`$ there. For an integral representative $`z`$ of any residue, first subtract $`v\in\Lambda_u`$ with $`\|\pi(z-v)\|_2\le J e^w/2`$. The component of $`z-v`$ in $`U`$ is $`AF`$ for a real cofactor of degree less than $`u-\deg F`$. Rounding its coefficients to nearest integers gives $`A_0F\in\Lambda_u`$ and $`\|(A-A_0)F\|_\infty\le B/2`$, regardless of $`u`$. Thus every residue has an integral representative of maximum norm at most $`(Je^w+B)/2`$. Translating to nonnegative digits and padding to length $`n`$ gives $`b\le Je^w+B=(4J+1)B`$, a contradiction. A constant relation has $`B\ge p`$ and cannot satisfy the hypothesis. [Banaszczyk's Euclidean transference theorem](https://doi.org/10.1007/BF01445125)

Consequently $`k_u\ge1`$. Every available shift of $`F`$ lies in $`V_u`$ since its length is at most $`e^w`$ and every nonzero high vector is longer than $`e^w`$. Thus $`k_u\le\deg F\le J`$. The low space is nonzero, and its span with its shift increases dimension by at least one by considering largest degree. Hence $`k_u`$ is nonincreasing. Since $`n\ge2J+2`$ there is an adjacent equal pair. At the last equal pair $`k_u=k_{u+1}=k`$, later strict decreases imply $`u\ge n-k`$. The equal-pair argument gives a primitive polynomial $`G`$ of degree at most $`k`$ with $`V_u=G\,\mathbb R[T]_{<u-k}`$ and $`V_u\cap\mathbb Z^u=G\,\mathbb Z[T]_{<u-k}`$. Indeed a polynomial subspace whose span with its shift increases dimension by only one consists of consecutive multiples of one polynomial, by induction on dimension. Saturation is Gauss's lemma.

If evaluation at $`x`$ were nonzero on this saturated lattice, the low relation lattice would have index $`p`$ in it and determinant at least $`p`$. The high quotient has determinant strictly greater than one, contradicting their product $`p`$. Thus $`G(x)=0`$, and the low relation lattice equals its saturation. Its determinant is at least $`M(G)^{u-k}`$ by the Gram bound on consecutive multiples. Multiplying by the high determinant yields

~~~math
 \ln p>(n-2k)\ln M(G)+wk .
~~~

Because $`w\ge\ln4>2\ln(p)/n`$ and $`n-2k>0`$, this forces $`M(G)<p^{1/n}`$. Some primitive irreducible factor $`P`$ of $`G`$ vanishes at $`x`$. Its leading and constant coefficients have modulus one since $`M(P)<2`$ and the factor $`T`$ does not vanish at $`x`$. A marked cyclotomic factor $`\Phi_r`$ would have $`\mathop{\mathrm{ord}}_p x\mid r`$, hence $`\varphi(r)\ge\varphi(\mathop{\mathrm{ord}}_p x)`$. Finally each relation of the indicated degree and Euclidean norm fits in $`\Lambda_u`$ and projects to zero in the high quotient, so is divisible by $`G`$. [Equal pair and Mahler determinant estimate](reading-the-infimum-from-two-covering-caps-with-one-prime-size-threshold.md#a-failed-digit-cap-in-one-and-two-dimensions)

## A bound using the Euclidean coefficient norm

There is an absolute $`C`$ such that one can replace the cap condition by

~~~math
 b>C\|F\|_2\sqrt{\ln(2J)} .
 \tag{2}
~~~

Under (2) the common-factor conclusion holds for all relations of degree less than $`n-J`$ and Euclidean norm at most $`R=\max(4,\|F\|_2)`$. Take $`e^w=R`$. If $`k_u=0`$, every sublattice of $`R\Lambda_u^*`$ has determinant at least one in its span, and this property passes to $`R\Gamma^*`$. Apply the weak-dual-stability covering theorem in $`U^\perp`$ with the section of the ambient unit cube as its unit ball. The covering radius in maximum norm is at most an absolute constant times $`R\,\mathbb E\|Z\|_\infty`$, where $`Z`$ is a standard Gaussian in $`U^\perp`$. Its coordinate variances $`v_i`$ satisfy $`0\le v_i\le1`$ and $`\sum_i v_i=\deg F\le J`$. For $`s\ge\sqrt2`$, the union bound gives $`\Pr(\|Z\|_\infty>s)\le 2J e^{-s^2/2}`$ since $`e^{-s^2/(2v)}\le v e^{-s^2/2}`$ for $`0<v\le1`$. Integration gives $`\mathbb E\|Z\|_\infty\ll\sqrt{\ln(2J)}`$. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

For the real cofactor $`A`$, round its coefficients independently to adjacent integers preserving their means. At any output position the resulting coefficient error has mean zero and exceeds $`t`$ in absolute value with probability at most $`2e^{-2t^2/\|F\|_2^2}`$ by Hoeffding's inequality. Its event shares rounding variables only with positions at distance at most $`J`$. The symmetric Lovász local lemma with at most $`2J`$ neighbors thus allows all errors simultaneously at most $`\|F\|_2\sqrt{\ln(2e(2J+1))/2}`$. This and the projected covering bound contradict (2) if $`C`$ is sufficiently large. The rest of the low-space argument works with $`e^w=R`$ since all shifts of $`F`$ have length at most $`R`$ and $`w\ge\ln4`$. [Local-lemma cofactor rounding](../2026-12-09/the-time-for-repeated-binary-subset-sums-to-cover-the-prime-cycle.md)

## The fixed-degree dichotomy and an explicit binary exponent

Choose $`F`$ attaining $`\sigma_J`$. With $`J`$ fixed and $`\mathop{\mathrm{ord}}_p x\ge n\to\infty`$, a cyclotomic factor of degree at most $`J`$ eventually cannot be marked since $`\varphi(r)\to\infty`$ with $`r`$. The nontorsion polynomials in (1) form a finite list because monic degree and measure bound all coefficients. For each such polynomial put $`d=\deg P`$, $`H=\ln M(P)`$. All its eligible reductions satisfy $`\sigma_J\le\|P\|_1`$. Native packing at width $`n`$ gives $`\ln p\le(n-1)H+d\ln(1+2nb)`$. Since $`H<\ln2`$, this gives $`b/\sigma_J\ge p^{\eta_J}`$ for some positive $`\eta_J`$ uniform over the finite list at all sufficiently large primes. For example choose any positive number less than $`\min_P (1-H/\ln2)/d`$ when the list is nonempty.

Every binary difference of width $`n`$ coprime to $`P`$ has resultant of absolute value at most $`n^d e^{(n-1)H}<p`$ eventually, also uniformly over the list. The binary partition at a reduction therefore agrees with the native one. The native atom inequality gives $`\ln |S_n|/n\ge(1-e^{-2H})/2`$. All $`H`$ on this finite list are positive. If the list is empty the second case never occurs. Taking the prime large enough that $`p^{\eta_J}>4J+1`$ proves disjointness and the converse. [Native atom estimate](../2026-12-15/an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision) · [Native packing](reading-the-infimum-from-two-covering-caps-with-one-prime-size-threshold.md#identifying-all-native-factors-seen-at-these-caps)

For instance at $`J=54`$ there is the unconditional implication

~~~math
 b>217\,\sigma_{54}
     \quad\Longrightarrow\quad
 |S_n|\ge \exp\left(\frac{1-\tau^{-2}}{2}\,n\right),
~~~

for all sufficiently large eligible primes and multipliers. Here $`\tau=1.1762808\ldots`$ is the measure of the degree-ten Lehmer polynomial. This uses the known lower bound $`M(P)\ge\tau`$ in degrees through 54. [Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth's nonreciprocal lower bound](https://doi.org/10.1112/blms/3.2.169)

In particular along any eligible sequence with $`\ln|S_n|/n\to0`$, for each fixed $`J`$ eventually the digit cube on the first $`J+1`$ positions is injective whenever its integer height $`t`$ satisfies $`C t\sqrt{(J+1)\ln(2J)}<b`$, with an absolute $`C`$. Otherwise a difference of two inputs is a relation of norm at most $`t\sqrt{J+1}`$, and (2) puts the sequence on a finite positive-rate list at that prime.

Finally consider fixed positive $`J,D`$ and $`0<\delta<1`$. Suppose $`U,V`$ are integral polynomials of degree at most $`J`$ and coefficient one-norm at most $`D`$, with $`V(x)\ne0`$, and $`U(x)/V(x)=a/q`$ in the field for coprime integers of height $`M=\max(|a|,|q|)\le b^{1-\delta}`$ and $`p\nmid q`$. Require $`qU-aV`$ to be a nonzero polynomial. Then $`|S_n|\ge e^{c_{J,D,\delta}n}`$ at every sufficiently large eligible prime. Indeed the relation has one-norm at most $`2DM`$. Either $`b\le [2D(4J+1)]^{1/\delta}`$, in which case $`p=|bS_n|\le |S_n|^b`$ gives the claim, or (1) applies and the finite list gives it. All words and rational values may depend on the observed prime and multiplier. For the special case of a power, a direct digit argument gives an explicit exponent. [Rational power and the binary rate](shrinking-a-digit-cover-with-products-of-short-words.md)

## Exponential growth from several sparse collisions at arbitrary positions

There is also a direct digit argument with no bounded-degree assumption. Suppose nonzero integral relations $`F_1,\ldots,F_s`$ at $`x`$ have degrees at most $`J\ge1`$, let $`G`$ be their primitive rational gcd, and suppose $`G(x)\ne0`$ in the prime field. Put $`B=\sum_i\|F_i\|_1`$. Then at **every** prime

~~~math
 K_{2J}\le B,\qquad
 |S_n|\ \ge\ p^{\,\ln2/(\lceil2J/n\rceil\ln(1+B))}.
 \tag{3}
~~~

Thus for a bounded total coefficient one-norm and $`J\le A n`$ with fixed $`A`$, the ordinary sums have a fixed exponential growth rate. For example, two four-term signed relations of degrees at most $`n/2`$ with $`G(x)\ne0`$ imply $`|S_n|\ge p^{\ln2/\ln9}`$: one can use all the exponents in half the word without a prime exception.

To prove the cover, for each residue choose an integer $`a`$ so that $`aG(x)`$ equals that residue. The real polynomial $`aG`$ is in the real span of the shifts of the $`F_i`$ fitting in width $`2J`$. Indeed choose $`F_1`$ of maximal degree and set $`A_1=F_1/G`$. If $`A_1`$ is constant this is immediate. Otherwise the quotients $`F_i/G`$ generate the unit ideal over the rationals. Represent $`a`$ modulo $`A_1`$ by a sum of their multiples, taking the cofactors of degree less than $`\deg A_1`$ by division. After multiplying by $`G`$ all the terms have degree at most $`2J-1`$. The remainder needed to reach $`aG`$ is a multiple of $`F_1`$ of degree less than $`2J`$ as well. Round all the cofactor coefficients to nearest integers. Subtracting this integral combination from $`aG`$ preserves the residue and leaves every coefficient of absolute value at most $`B/2`$. A common translation to nonnegative digits proves $`K_{2J}\le B`$. The alphabet comparison gives $`|S_{2J}|\ge p^{\ln2/\ln(1+B)}`$, and splitting a word into consecutive blocks gives $`|S_{2J}|\le |S_n|^{\lceil 2J/n\rceil}`$. [Digit-alphabet comparison](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md)

This extends to a family of arbitrarily many relations of *individual* one-norm at most $`B`$. Suppose $`J<p`$ and $`B<p`$. Among the family choose one polynomial $`F_0`$ with $`s_0`$ nonzero terms. It has at most $`s_0-1`$ distinct rational irreducible factors whose primitive reductions vanish at $`x`$. Indeed if its nonzero terms are $`c_iT^{e_i}`$, the first $`s_0`$ values $`((T\,d/dT)^kF_0)(x)`$ cannot all be zero modulo $`p`$. They are a Vandermonde matrix on the distinct $`e_i\bmod p`$ times the nonzero vector with entries $`c_i x^{e_i}`$. Thus $`\bar F_0`$ has root multiplicity at $`x`$ at most $`s_0-1`$, which bounds the number of marked factors by integral factorization. If the full family has no common marked factor, for each such factor of $`F_0`$ retain one relation omitting it. Together with $`F_0`$ this gives a subfamily of at most $`s_0`$ relations whose gcd is unmarked. In (3) we can therefore replace the total budget by $`s_0 B\le B^2`$, independently of the original number of relations.

It follows that on any hypothetical sequence with $`\ln|S_n|/n\to0`$, for each fixed $`A,B`$ and all sufficiently large primes **all** nonzero modular relations with exponent span at most $`A n`$ and individual one-norm at most $`B`$ share a single irreducible rational factor vanishing at $`x`$, whenever any such relation exists. Strip initial powers of $`T`$ before applying the theorem, since $`x\ne0`$. The conclusion also applies to a measured budget at one input: as long as $`J,B<p`$ and $`|S_n|<p^{\ln2/(\lceil2J/n\rceil\ln(1+B^2))}`$, the same common factor is forced. A uniform positive rate in the common-factor case remains open.

## A direct lift of the entire binary partition

Take $`n\ge3`$ and $`\mathop{\mathrm{ord}}_p x\ge n`$. At every sufficiently large prime the following single count suffices to lift *all* binary equalities at the original width,

~~~math
 |S_n|\lt p^{\,\ln2/(2\ln(1+n^2))}.
 \tag{4}
~~~

Indeed take all nonzero ternary relations in width $`n`$ as the family, with $`J=n-1`$ and $`B=n`$. At least one exists by (4) and pigeonhole. The preceding family argument supplies a common marked factor $`P`$. It divides a nonzero difference among the first $`j+1`$ positions where $`j=\lfloor\log_2|S_n|\rfloor`$: those positions give more words than the whole support has values. Trim the lowest power of $`T`$, which cannot be the marked factor. The resulting signed polynomial has unit endpoints, so $`P`$ can be taken monic with unit constant term and degree $`d\le j`$. Conversely every multiple of $`P`$ vanishes at $`x`$. At any complex root $`\alpha`$ of $`P`$, the equivalence of word equalities at $`\alpha`$ and $`x`$ is therefore exact in both directions.

The root $`\alpha`$ is nontorsion. A cyclotomic factor would have degree at least $`\varphi(r)`$ for $`r=\mathop{\mathrm{ord}}_p x\ge n`$. The elementary bound $`\varphi(r)\ge r/(1+\log_2 r)`$ follows by multiplying $`q/(q-1)`$ over its distinct primes in increasing order. The right side is increasing for $`r\ge2`$ and at $`r=n`$ eventually exceeds $`\ln(p)/(2\ln(1+n^2))`$, whereas (4) gives $`d`$ strictly below this last expression.

As an application, one recovers the unconditional asymptotic bound

~~~math
 \liminf_{p\to\infty}\ \min_{\mathop{\mathrm{ord}}_p x\ge n}
 \frac{\ln |S_n|}{n}\left(\frac{\ln n}{\ln\ln n}\right)^3
 \ \ge\ \frac94 .
~~~

Outside (4) the normalized expression tends to infinity. Inside (4) the native atom inequality gives $`\ln|S_n|/n\ge(1-e^{-2H})/2`$ for $`H=\ln M(P)`$. If the normalized expression stays bounded on a subsequence then $`H\to0`$, and the degrees tend to infinity by bounded-degree finiteness. Louboutin's bound gives $`H\ge(9/4-o(1))(\ln\ln d/\ln d)^3`$. The logarithmic ratio decreases eventually and $`d\le n`$, so the displayed lower bound follows. This proof transfers the binary partition by cofactor rounding and a multiplicity bound at a single residue. The rate on the right after undoing the normalization still tends to zero. [Earlier all-prime growth and curvature estimates](../2026-12-16/one-bit-growth-in-terms-of-the-measured-curvature-of-ordinary-subset-sums.md) · [Louboutin's bound in Smyth's survey, §4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)
