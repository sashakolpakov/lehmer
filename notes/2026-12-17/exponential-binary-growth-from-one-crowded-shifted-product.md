# Exponential binary growth from one crowded shifted product

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Let $`Y`$ count the distinct subset sums of $`1,x,\ldots,x^{n-1}`$. Write $`\Sigma_k(x)`$ for the sums of at most $`k`$ signed terms from that list, allowing repetitions, and put $`\Sigma_0(x)=\{0\}`$.

**Theorem.** Fix $`k\ge1`$ and $`h\ge2`$. There are constants $`C_{k,h}`$ and $`\eta_{k,h}>0`$ with the following property at every sufficiently large prime. Take any $`A\subseteq\Sigma_k(x)`$, any $`c\notin\Sigma_{k-1}(x)`$, and any $`t\in\mathbb F_p^\times`$. If more than $`C_{k,h}`$ distinct unordered multisets of $`h`$ members of $`A`$ satisfy

~~~math
                 \prod_{i=1}^h(a_i-c)=t,
~~~

then $`Y>\exp(\eta_{k,h}n)`$. On a set of primes of relative natural density one, uniformly over the same choices, this observation gives the stronger bound

~~~math
       Y\ge K_{n-1}(x)>\frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p}.
~~~

Here $`K_{n-1}(x)`$ is the reciprocal probability that two independent fair binary sums of the first $`n-1`$ powers agree. The first inequality is Cauchy–Schwarz. For $`k=1`$ and $`h=2,3`$ the all-prime exponent can be taken to be $`1/55`$. For ordinary unsigned powers this permits every nonzero shift. All counts use distinct multisets of residues, including repetitions within a multiset.

In particular a slow multiplier must give at least $`\binom{m+h-1}{h}/C_{k,h}`$ different nonzero products, where $`m=|A\setminus\{c\}|`$. The general theorem uses a single product value and allows the shift to be chosen after seeing all the residues. A uniform reason that one of these product fibers must be crowded at each remaining multiplier is open. [Earlier pair-product test at one shift](../2026-12-16/at-most-one-repeated-product-after-translating-a-short-power-list.md) · [Fixed product bound for unshifted sparse sums](../2026-12-16/how-many-products-of-ordinary-sparse-sums-can-reach-one-residue.md)

## Lifting every representation at one center

Consider a nontorsion marked algebraic unit $`\alpha`$ of degree $`d`$ and log Mahler measure $`H`$, reducing to $`x`$ at a chosen prime place over $`p`$. Write $`h_W`$ for absolute logarithmic Weil height, so $`h_W(\alpha)=H/d`$. For each residue used, fix one shortest signed presentation and use that presentation to lift it to $`s\in\mathbb Q(\alpha)`$. Pick one anchor multiset. For each further multiset form its difference from the anchor,

~~~math
      f_i(Z)=\prod_{j=1}^h(Z-s_{ij})-\prod_{j=1}^h(Z-s_{*j}).
~~~

Each reduction is a nonzero polynomial since the residue multisets are different. It has degree at most $`h-1`$ and vanishes at $`c`$. One root $`\beta`$ of $`f_1`$ reduces to $`c`$ at an extension of the chosen place. Indeed $`f_1`$ has integral coefficients and a unit coefficient at that place. On factoring it in the algebraic closure of the completion, normalize each linear factor with a nonintegral root $`\xi`$ to $`1-Z/\xi`$. All the linear factors then have Gauss norm one and the remaining scalar is a unit. Reducing the factorization gives the claimed integral root. In particular $`\beta\ne0`$.

Let $`L=\mathbb Q(\alpha,\beta)`$. Expansion at each place and the height bound for polynomial roots give

~~~math
 [L:\mathbb Q]\le(h-1)d,\qquad
 h_W(\beta),\ h_W(f_i(\beta))\ll_{k,h}1+n h_W(\alpha).
~~~

Indeed all coefficients of the $`f_i`$ are integral and their archimedean one-norm at an embedding is $`O_{k,h}(\max(1,|\alpha|)^{h(n-1)})`$. The product formula and the local Mahler measures bound the sum of the absolute heights of all roots by the normalized log of these local bounds. Evaluation gives the second estimate. If $`f_i(\beta)\ne0`$ reduces to zero, its positive valuation above $`p`$ forces $`\ln p\le[L:\mathbb Q]h_W(f_i(\beta))`$, by the product formula applied to its inverse. This argument allows denominators away from the chosen place. [Root specialization and heights](which-multiplicative-cosets-contain-many-translated-sparse-subset-sums.md#the-algebraic-sources-and-their-possible-centers)

If the exponential conclusion fails for arbitrarily small positive exponents at unbounded primes, choose such a sequence with $`(\ln Y)/n\to0`$. The all-prime inverse supplies a mark there with $`d=o(n)`$ and $`H=o(1)`$. Then $`[L:\mathbb Q]h_W(f_i(\beta))\ll_{k,h}d+nH=o(\ln p)`$ for every further multiset. Thus all the $`f_i`$ vanish at the same $`\beta`$. [All-prime inverse with simultaneous degree and measure control](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)

For the density-one bound use the dyads $`X=2^{n-1}<p<2X`$. Outside $`o(X/\ln X)`$ primes, every eligible multiplier at or below the stated collision threshold has a mark on a common list of $`X^{o(1)}`$ unit polynomials, with $`d\le n`$ and $`H=O(1)`$. Per source there are $`O_k(n^k)`$ possible signed presentations, polynomially many choices of anchor and first comparison, at most $`h-1`$ roots for each choice, and polynomially many further comparisons. For each nonzero evaluation the sum of $`\ln p`$ over all rational primes where it reduces to zero at some place is at most $`[L:\mathbb Q]h_W(f_i(\beta))=O_{k,h}(n)`$. Deleting those primes from the dyad costs total log weight $`X^{o(1)}`$. Conjugate choices of $`\alpha`$ have the same bad rational primes. This gives simultaneous lifting for all the choices, and summing dyads preserves relative prime density one. [Square-root catalogue and order exclusion](../2026-12-16/long-dilations-of-differences-of-symmetric-binary-blocks.md#source-and-size-of-a-difference-set)

## Counting a native nonzero fiber

The lifted products $`\prod_i(s_i-\beta)`$ all have one value, which reduces to $`t\ne0`$. Within each factor, any nonempty subsum of the power terms alone is nonzero since a vanishing reduction would shorten the chosen presentation. A proper subsum containing $`-\beta`$ uses at most $`k-1`$ power terms and cannot vanish since $`c\notin\Sigma_{k-1}(x)`$. A complete factor has nonzero reduction as well.

Divide each factor by $`-\beta`$. After fixing the finite choices of lengths and signs, each is a constant one plus at most $`k`$ nonzero scalar multiples of powers of $`\alpha`$. An empty presentation contributes the constant one. The weighted native product theorem bounds the ordered solutions to this fixed nonzero product in the rank-one group $`\langle\alpha\rangle`$ by a constant depending only on $`k,h`$. Its proof partitions the expansion into minimal vanishing subsums and applies the unit equation theorem to each block. The nonvanishing of subsums within each factor ensures that the monomial ratios so obtained determine all exponents, by the Laurent polynomial unit argument. Use the native theorem with monomial prefactor fixed at one, discarding constant factors. Distinct residue multisets yield distinct lifted presentations. Summing the bounds for the finite patterns gives $`C_{k,h}`$ and the two claimed implications. [Weighted native product theorem and proof](../2026-12-16/how-many-products-of-ordinary-sparse-sums-can-reach-one-residue.md#the-native-multiplicative-bound) · [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

## Explicit rate for pairs and triples

For $`k=1`$ the presentations are zero or single signed powers. If $`Y\le e^{n/55}`$, the fixed-scale inverse gives $`d\le(\ln p)/12`$ and $`H<3/160`$. The elementary bound at smaller widths excludes $`n<256`$ in this case. For pairs the center comes from a linear equation $`T\beta=R`$, where $`T`$ is the difference of the two pair sums and $`R`$ the difference of their products. Both are nonzero on reduction since $`c\ne0`$ and the residue pairs are distinct. For any further comparison the integer polynomial $`R_1T_i-R_iT_1`$ in the base has coefficient one-norm at most $`16`$ and degree at most $`3(n-1)`$. Its nonzero value at the mark would have log norm at most $`d\ln16+3(n-1)H<\ln p`$ and be divisible by $`p`$. This lifts all pairs at their common center. [Fixed-scale inverse](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Pair pencil](../2026-12-16/at-most-one-repeated-product-after-translating-a-short-power-list.md#recovering-the-shift-from-one-collision)

For triples every difference $`f_i`$ has coefficients at $`Z^2,Z,1`$ bounded in modulus by $`6B,6B^2,2B^3`$ at an embedding, for $`B=\max(1,|\alpha|)^{n-1}`$. If $`\beta\in\mathbb Q(\alpha)`$, its absolute height is at most $`\ln14+3(n-1)h_W(\alpha)`$. Evaluating another quadratic costs at most this same bound plus $`2h_W(\beta)`$. Therefore any nonzero value reducing to zero would require

~~~math
 \ln p\le3d\ln14+9(n-1)H<\ln p,
~~~

since $`3\ln(14)/12+27/(160\ln2)<0.904`$ and $`(n-1)\ln2<\ln p`$.

Otherwise $`f_1`$ is an irreducible quadratic over $`\mathbb Q(\alpha)`$. Form the integral resultant of $`f_1,f_i`$ using the quadratic Sylvester matrix, padding a lower-degree $`f_i`$ with leading zero coefficients. Its reduction vanishes since $`c`$ is a common root. At each embedding, substitute $`Z\mapsto BZ`$ and divide each quadratic by $`B^3`$. Each Sylvester row then has Euclidean norm at most $`\sqrt{76}`$. Hadamard's inequality bounds the original resultant by $`5776B^8`$, since undoing the two rescalings costs $`B^8`$ by homogeneity. Its absolute log norm, if nonzero, would be at most

~~~math
                  d\ln5776+8(n-1)H<\ln p,
~~~

using $`\ln(5776)/12+24/(160\ln2)<0.939`$. Thus the resultant vanishes in characteristic zero. Since $`f_1`$ has degree two, the padded determinant differs from the ordinary resultant by a power of its nonzero leading coefficient for each nonzero $`f_i`$ of smaller degree. Irreducibility now gives $`f_i(\beta)=0`$ in all cases. The native count yields the explicit exponential rate.
