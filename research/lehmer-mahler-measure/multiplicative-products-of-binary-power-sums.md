# Multiplicative products of binary power sums

Let $`S_n(x)`$ consist of sums of subsets of $`1,x,\ldots,x^{n-1}`$. Write $`s_n(x)=|S_n(x)|`$ and $`S_n(x)^{(k)}`$ for the set of products of $`k`$ elements, including zero. For a fixed nontorsion algebraic unit $`\alpha`$ put $`h(\alpha)=\lim_n n^{-1}\log s_n(\alpha)`$ and $`H=\log M(\alpha)`$. For each fixed positive integer $`k`$,
```math
 \log |S_n(\alpha)^{(k)}|
       =k\log s_n(\alpha)+O_{\alpha,k}\!\left(\frac{n}{\log(2n)}\right).       \tag{1}
```
At width $`n=\lceil C\log p\rceil`$, for fixed $`C>0`$, every degree-one reduction $`x`$ of $`\alpha`$ on a density-one set of primes satisfies
```math
 \frac{\log |S_n(x)^{(k)}|}{\log p}
       =\min\{1,kC h(\alpha)\}+o_{\alpha,k,C}(1).                            \tag{2}
```
If $`kCH<1`$, every sufficiently large reduction has exactly the native product partition. This includes the case where the additive binary growth rate is small. The multiplicative expansion in (1) thus remains compatible with arbitrarily small positive binary rates if Lehmer's conjecture fails. The product of $`k`$ binary words has width at most $`k(n-1)+1`$ and coefficients at most $`n^{k-1}`$.

## Counting native factorizations

Let $`K=\mathbb Q(\alpha)`$, $`d=[K:\mathbb Q]`$. At every embedding $`\sigma`$ a word value $`a`$ satisfies $`|\sigma a|\le n\max(1,|\sigma\alpha|^{n-1})`$. For a nonzero product $`v`$ this gives
```math
 \log |N_{K/\mathbb Q}(v)|\le k[d\log n+(n-1)H].
```
Each principal ideal of a factor divides $`(v)`$. At most $`d`$ prime ideals lie over each rational prime, and their individual valuations in $`(v)`$ do not exceed the corresponding rational valuation of $`|N(v)|`$. Thus the number of ordered choices of the $`k`$ factor ideals is at most $`\tau(|N(v)|)^{dk}`$, where $`\tau`$ is the ordinary divisor function. Its logarithm is $`O_{\alpha,k}(n/\log(2n))`$ by the divisor bound. For an elementary estimate, rational primes below $`\sqrt n`$ contribute $`O(\sqrt n\log(2n))`$ to the logarithm, and the sum of the valuations at all larger primes is $`O_{\alpha,k}(n/\log(2n))`$.

In any one of the factor ideals, two generators that occur as word values differ by a unit. For a nonzero word value the lower bound $`|N(a)|\ge1`$ and the upper bounds on the other embeddings give $`|\log|\sigma a||=O_\alpha(n)`$. The log vectors of the possible unit ratios lie in a box of side $`O_\alpha(n)`$ in the fixed logarithmic unit lattice. Dirichlet's unit theorem, including its finite torsion kernel, bounds their number by $`O_\alpha((1+n)^d)`$. This bounds the number of representations of each nonzero product. Summing over the $`(s_n(\alpha)-1)^k`$ nonzero tuples proves (1). Counting ideal divisors and unit ratios is also the factorization method in Chang's work on generalized arithmetic progressions. [Chang, *Factorization in generalized arithmetic progressions*](https://math.ucr.edu/~mcc/paper/110%20Factor.pdf)

## When a product still has bounded digits

Fix $`k\ge2`$ and the natural product width $`N=k(n-1)+1`$. There is a dichotomy for containing the entire product set in one translate of the evaluations of an integer digit box at this width.

If $`\alpha`$ has no conjugate of modulus one, every product has a signed representative with digit bound depending only on $`\alpha,k`$. Use the $`d`$ embedding coordinates of $`K`$, respecting complex conjugation. At a contracting conjugate $`\lambda`$ the product is bounded by $`(1-|\lambda|)^{-k}`$. At an expanding one it is bounded by $`|\lambda|^{kn}(|\lambda|-1)^{-k}`$. For $`N\ge d`$ interpolate the contracting coordinates by the first $`d`$ coefficients of a real polynomial and prescribe zero at the expanding conjugates. Separately interpolate the expanding coordinates divided by $`\lambda^{N-d}`$, prescribing zero at the contracting conjugates. Shift this second polynomial by $`Y^{N-d}`$. Both interpolations use the same fixed invertible Vandermonde matrix and bounded right sides. Their sum $`B`$ has bounded coefficients and agrees with the integer product polynomial $`F`$ at all conjugates. Writing $`B-F=PQ`$ for the minimal polynomial $`P`$ and rounding the coefficients of $`Q`$ to the nearest integers gives the representative $`F+P\,\mathrm{round}(Q)`$ of width at most $`N`$ and digit bound $`\|B\|_\infty+\|P\|_1/2`$. Enlarge the constant for the finitely many $`N<d`$. A common translation turns these signed digits into nonnegative digits.

If $`|\sigma\alpha|=1`$ for some embedding, and the products fit into a translate of width $`W`$ with digits $`0,\ldots,L`$, then
```math
                         WL\ge(n/\pi)^k .
```
The average over directions of the sum of the positive projections of $`1,\sigma\alpha,\ldots,(\sigma\alpha)^{n-1}`$ is $`n/\pi`$. Taking the terms with positive projection in a maximizing direction gives a binary value $`u`$ with $`|\sigma u|\ge n/\pi`$. Subtract the representations of $`u^k`$ and zero. The result has modulus at most $`WL`$ at this embedding for any common translation. Hence at linear width the elementary digit bound $`n^{k-1}`$ has the correct order for these sources.

The same lower bound applies at a degree-one reduction whenever
```math
        (n^k+WL)^d\exp((\max(W,N)-1)H)\lt p .
```
If the difference of the two representations failed natively, its nonzero norm would be divisible by $`p`$ and bounded by the displayed expression. In particular, at $`W=N`$ and $`kCH<1`$ every large reduction needs digit range $`\gg_k n^{k-1}`$ even when the common translation can depend on the reduction. The bounded representations for a source without unit-circle conjugates specialize at every prime.

## Transferring product values to a prime

At a root $`x`$ of the minimal polynomial of $`\alpha`$ modulo $`p`$, evaluation gives a homomorphism $`\mathbb Z[\alpha]\to\mathbb F_p`$. For two different native products $`v,v'`$ at width $`n`$,
```math
 0<|N(v-v')|\le 2^d n^{kd}\exp(k(n-1)H).
```
If this bound is below $`p`$, every product value remains distinct after reduction. This proves the every-prime assertion. More generally, a shared rational prime divides the norm with multiplicity at least the number of distinct reduced roots where the products coincide. Indeed the corresponding distinct evaluation ideals of $`\mathbb Z[\alpha]`$ have index $`p`$ and are pairwise comaximal, and the index of the principal ideal is the absolute norm. Thus any two distinct native values collide at $`O_{\alpha,k,C}(1)`$ prime–root pairs on $`X<p\le2X`$.

Fix one of the $`O_C(1)`$ possible widths on the dyad and let $`V`$ be the number of native products. Sample two uniform independent native values. Over all reductions the sum of their collision probabilities in excess of $`1/V`$ is $`O_{\alpha,k,C}(1)`$ by the preceding count. At a reduction with $`m`$ products the excess is at least $`1/m-1/V`$ by Cauchy–Schwarz. For any fixed $`A>1`$ this excludes
```math
 m<\min\{V/2, X/(\log X)^A\}
```
apart from $`O_{\alpha,k,C,A}(X/(\log X)^A)`$ prime–root pairs. Together with $`m\le\min(p,V)`$ and (1) this proves (2). Fixed-source primes with degree-one reductions have positive density, for example by complete splitting. [Native-value sampling for ordinary binary supports](counting-small-binary-supports-at-a-fixed-positive-exponent.md#from-a-frequent-collision-to-the-cardinality-of-the-native-support)

## The subgroup generated by two-term words

There is an unconditional conclusion even when the multiplier varies freely. Fix $`0<\delta<1/2`$. There exist integers $`J=J(\delta)`$ and a constant $`\kappa>0`$ such that, on $`X<p\le2X`$ outside $`O_\delta(X^{1-\kappa})`$ prime–root pairs, every $`x\in\mathbb F_p^\times`$ of order greater than $`2J`$ satisfies
```math
 \left|\left\langle x,\,1+x^j\ (1\le j\le J)\right\rangle\right|>p^\delta . \tag{3}
```
Every displayed generator is a one- or two-term binary sum through width $`J+1`$. In particular (3) applies at any fixed logarithmic width for large primes. It concerns the jointly generated cyclic subgroup. Results on large individual coordinate orders for reductions of varieties address a related question. [Chang, Kerr, Shparlinski and Zannier, Theorem 1.1](https://www.numdam.org/article/JTNB_2014__26_3_579_0.pdf#page=3)

Choose a fixed $`r`$ such that $`2\delta+3\delta/r<1`$, and set $`J=2^{16r+8}+1`$. At every complex $`\alpha`$ of infinite order or finite order greater than $`2J`$, the list $`\alpha,1+\alpha,\ldots,1+\alpha^J`$ generates a subgroup of rank at least $`r`$. Otherwise the direct square of this group has rank at most $`2(r-1)`$, whereas it gives $`J`$ distinct solutions to the unit equation,
```math
  \frac{1}{1+\alpha^j}+\frac{\alpha^j}{1+\alpha^j}=1,\qquad 1\le j\le J .
```
Beukers and Schlickewei bound the number of solutions in any rank-$`s`$ subgroup of the complex two-dimensional torus by $`2^{8s+8}`$. Thus one can choose $`r`$ multiplicatively independent elements from the displayed list itself. [Beukers and Schlickewei, Theorem 1.1](https://webspace.science.uu.nl/~beuke106/s-units.pdf#page=1)

Let $`T=(2X)^\delta`$ and $`B=\lceil 2T^{1/r}\rceil`$. In odd characteristic the $`r`$ polynomials $`1+Y^{2^i}`$, $`0\le i<r`$, are pairwise coprime because a root of an earlier polynomial raises to $`1`$ at every later power. They are also pairwise coprime over the rationals. Suppose the subgroup at a mark has size at most $`T`$. Products of these $`r`$ values with exponents in $`[0,B]`$ must collide. Cancelling common factors yields a nonzero polynomial difference of two products with disjoint sets of factors. It remains nonzero as a polynomial modulo $`p`$. Across exponent differences there are $`O_r(B^r)`$ possible polynomials, each of degree $`O_r(B)`$ and log Mahler measure $`O_r(B)`$ by its coefficient sum. They give at most $`O_r(B^{r+1})`$ primitive irreducible factors $`P`$ over the rationals, each with the same bounds. At least one factor vanishes at the mark, because the polynomial difference has nonzero reduction. Any such factor has a complex root $`\alpha`$ of infinite order or order greater than $`2J`$. Indeed a factor for a root of smaller finite order divides $`Y^m-1`$ for some $`m\le2J`$ and would force $`x^m=1`$. The zero root is excluded too.

For each candidate $`P`$ choose the $`r`$ independent native values supplied by the unit equation. The products with exponents in $`[0,B]`$ now give $`V=(B+1)^r>2T`$ distinct native values. Two unequal products differ by a polynomial $`G`$ of degree and log coefficient sum $`O_J(B)`$ that does not vanish at $`\alpha`$. Its integer resultant obeys
```math
 0<|\mathop{\mathrm{Res}}(P,G)|\le \|G\|_1^{\deg P} M(P)^{\deg G}
                               \le \exp(O_J(B^2)).
```
This applies to nonmonic $`P`$ as well. Each distinct common finite root modulo $`p`$ forces one dimension of rank defect in the integer Sylvester matrix modulo $`p`$. Evaluation at that root annihilates its polynomial image, and evaluations at distinct common roots are independent. Thus the number of marked root pairs where this difference vanishes is $`O_J(B^2/\log X)`$. Sampling uniform products as above costs at least $`1/T-1/V>1/(2T)`$ in extra collision probability at each offending mark. Summing over the candidate factors bounds the number of pairs by
```math
   O_J\!\left(\frac{T B^{r+3}}{\log X}\right)
           =X^{2\delta+3\delta/r+o(1)} .
```
This proves (3). It gives a square-root-scale lower exponent for the group generated by the words even if the number of word values itself has a much smaller exponent.

If the marks are already known to be roots of a list of $`X^{\Gamma+o(1)}`$ nontorsion unit polynomials whose degrees and log measures are $`X^{o(1)}`$, the first factor search can be omitted. For any fixed $`\eta<1-\Gamma`$ choose $`r`$ so large that $`\Gamma+\eta+\eta/r<1`$ and take $`T=(2X)^\eta`$. The same second box then has log resultants $`X^{\eta/r+o(1)}`$, giving $`X^{\Gamma+\eta+\eta/r+o(1)}`$ exceptional pairs. Consequently the generated subgroup exceeds $`p^\eta`$ on density-one primes simultaneously at all such marks of order greater than $`2J`$. In particular, whenever the small binary supports are covered by a list of $`X^{o(1)}`$ labels outside a density-zero set, their nonzero binary sums generate subgroups of size $`p^{1-o(1)}`$ there, using a slow diagonal over fixed $`\eta<1`$. All these group statements allow arbitrarily many successive multiplications. Equations (1) and (2) give the separate fixed-number-of-products bounds. [Native lists for small binary supports](counting-small-binary-supports-at-a-fixed-positive-exponent.md)

## All nonzero marks at a growing width

At smaller orders the full binary word set gives an additional set of generators. Let $`q_r`$ be the $`r`$th rational prime, and fix a width $`N>2Jq_r`$. At any mark of order $`m\le2J`$, the sites $`0,m,2m,\ldots,(q_r-1)m`$ make every integer from one to $`q_r`$ a binary sum. Use the first $`r`$ rational primes as independent native generators. Their exponent box through $`B`$ consists of distinct integers and each distinct pair has a nonzero difference of log absolute value $`O_r(B)`$. The same uniform collision count discards $`O_r(TB/\log X)`$ rational primes where these generators reduce into a subgroup of size at most $`T`$. Together with (3), this gives a fixed width $`N(\delta)`$ for which the nonzero binary sums at **every nonzero mark** generate a subgroup of size greater than $`p^\delta`$ on density-one primes.

Consequently, for every width function $`n(p)\to\infty`$ and every prescribed positive function $`\eta(p)\to0`$, on density-one primes one has simultaneously for every nonzero mark
```math
 \left|\left\langle S_{n(p)}(x)\setminus\{0\}\right\rangle\right|
                      >p^{1/2+\eta(p)}.                                     \tag{4}
```
To see this, apply the fixed-width bound at a sequence $`\delta\uparrow1/2`$ and let the sequence index increase sufficiently slowly over dyads. Thus for $`X<p\le2X`$ the orders exceed $`X^{1/2-a_X}`$ outside $`o(X/\log X)`$ primes for some $`a_X\downarrow0`$. They divide $`p-1`$. Put $`Y=X^{1/2-a_X}/\log X`$ and $`Z=(2X)^{1/2+\sup_{X<p\le2X}\eta(p)}`$. Ford's shifted-prime divisor bound applies with shift $`-1`$ and gives $`o(X/\log X)`$ primes for which $`p-1`$ has a divisor in $`(Y,Z]`$. Indeed $`2Y\le Z\le Y^2`$, $`Y\le \sqrt{2X}`$ and $`\log(Z/Y)/\log Y\to0`$, so the integer-divisor estimate in Theorem 1(v) multiplied by the shifted-prime factor in Theorem 6 is $`o(X/\log X)`$. This yields (4) and does not give a fixed positive improvement on the exponent one half on density-one primes. [Ford, Theorems 1(v) and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf#page=12)

## Eight signed summands cover the field

For every width function $`n(p)\to\infty`$ there is a function $`m(p)=p^{o(1)}`$ such that, on density-one primes and simultaneously for all $`x\ne0`$,
```math
 4V-4V=\mathbb F_p,\qquad V=S_{n(p)}(x)^{(m(p))}.                           \tag{5}
```
Here $`4V`$ denotes an ordinary fourfold sumset. The number of binary factors is counted with multiplicity, and the value $`1`$ permits padding shorter products.

Fix $`0<\epsilon<1/4`$ and take $`\delta=1/2-\epsilon/4`$. In (3) and its bounded-order supplement, the assumption that the group has at most $`T`$ elements was used only for two boxes of products. Every box used at most $`rB`$ factors from the same binary support. Take $`r`$ large enough that also $`\delta/r<\epsilon/4`$. The proofs therefore give a set $`A`$ of all products of at most $`\lfloor p^{\epsilon/3}\rfloor`$ nonzero factors with $`|A|>p^{1/2-\epsilon/4}`$ for every nonzero mark on density-one primes. The widths in those proofs depend only on $`\epsilon`$, so $`n(p)`$ eventually suffices.

The group generated by $`A`$ is the group $`G`$ in (4). Take for example $`\eta(p)=1/\sqrt{\log p}`$ there, so $`|G|>2\sqrt p`$. By Kneser's theorem, every $`j\ge1`$ satisfies $`|A^{(j)}|\ge\min(|G|,j|A|/2)`$. Indeed, if the stabilizer $`K`$ of $`A^{(j)}`$ is proper, then $`AK`$ meets at least two $`K`$-cosets because $`A`$ contains $`1`$ and generates $`G`$. In the quotient the final product is aperiodic, so $`|A^{(j)}|\ge j|AK|-(j-1)|K|\ge j|A|/2`$. Take $`j=\lceil p^{\epsilon/3}\rceil`$. The resulting set $`E=A^{(j)}`$ has more than $`\sqrt p`$ elements. [Kneser's addition theorem](https://arxiv.org/abs/1303.3539)

For every $`\xi\in\mathbb F_p`$ the map $`(a,b)\mapsto a+\xi b`$ on $`E^2`$ has a collision, giving $`\xi=(a-a')/(b'-b)`$ with nonzero denominator. Averaged over $`\xi`$, the number of ordered collisions including identical inputs is at most $`|E|^2+|E|^4/p<2|E|^4/p`$. Some $`E+\xi E`$ consequently has more than $`p/2`$ elements by Cauchy–Schwarz. Adding it to itself gives the entire field. Multiplying by $`b'-b`$ and expanding expresses each residue as four products from $`E E`$ minus four such products. Every product in $`EE`$ uses at most $`2j\lfloor p^{\epsilon/3}\rfloor\le p^\epsilon`$ binary factors for large $`p`$. Letting $`\epsilon`$ decrease sufficiently slowly along dyads proves (5). The cost concerns the product representation. Its expansion as a single polynomial may require the larger digit range proved above.
