# Products of logarithmically short ordinary Salem words

Fix a Salem number $`1<\lambda<\sqrt{2}`$ and write $`H=\log\lambda`$. Let $`A_w^\times`$ contain the distinct nonzero sums of subsets of $`1,\lambda,\ldots,\lambda^{w-1}`$. Give an ordered product of $`l`$ endpoints a total bit budget $`n`$ by taking $`w=\lfloor c\log n\rfloor`$ and $`l=\lfloor n/w\rfloor`$ for a fixed real $`c>0`$. Write $`T`$ for the number of distinct products and $`P`$ for the largest number of ordered tuples having one product. Then
```math
 \lim_{n\to\infty}\frac{\log T}{n}=\max\{H-1/c,0\},
 \qquad
 \lim_{n\to\infty}\frac{\log P}{n}=H .
```
The average multiplicity over the distinct products has exponential rate $`\min\{H,1/c\}`$. In particular, above the support threshold $`c=1/H`$, the largest and average multiplicities have different exponential rates. The same asymptotics hold along every sequence of degree-one prime reductions of the fixed source with $`p\to\infty`$ and $`n=\lfloor\log_2 p\rfloor`$. [The fixed-arity product theorem](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md)

## A supply of prime factors for ordinary words

Put $`O=\mathbb Z[\lambda]`$, $`K=\mathbb Q(\lambda)`$, $`d=[K:\mathbb Q]`$, and $`D=[O_K:O]`$. Fix an integer $`m\ge1`$. There are $`R\asymp_{\lambda,m}e^{wH/m}/w`$ distinct prime ideals $`\mathfrak p_i\nmid D`$ with totally positive generators $`a_i\in O_K`$ such that every element
```math
                D a_{i_1}\cdots a_{i_m}
```
belongs to $`A_w^\times`$, with repetitions allowed. Distinct multisets of indices give distinct elements by ideal factorization.

To see this, let $`r`$ be an infinity-norm covering radius of the logarithms of totally positive units in the hyperplane of weighted sum zero. Use the ordinary unweighted logarithms at each place, giving a complex place weight two in the sum. Fix $`b>r+\log 2+\log D+1`$ and put $`X=\exp((w-1)H/m-db)`$. Take the degree-one prime ideals in the identity narrow class of norm $`q_i\in[X,2X]`$, excluding the finitely many divisors of $`D`$. The prime ideal theorem in narrow classes gives the asserted count, since the number of prime ideals of residue degree greater than one and norm at most $`2X`$ is $`O_K(\sqrt X)`$. [Landau's theorem in Pollack and Troupe, Theorem 2.1](https://www.pollack-math.net/irreddiv-bams.pdf#page=4)

At the expanding real place prescribe the log modulus $`(w-1)H/m-b+\log(q_i/X)`$ and at every other place prescribe $`-b`$. Their weighted sum is $`\log q_i`$. A totally positive unit moves the logarithms of any totally positive generator within $`r`$ of these targets. A product of $`m`$ such generators times $`D`$ lies in $`O`$. Its contracting coordinate and its expanding coordinate normalized by $`\lambda^{w-1}`$ both belong to the same fixed compact subinterval of $`(0,1)`$. Its neutral moduli are at most one. The native interior theorem puts every such element in the ordinary binary set, uniformly over the indices for all sufficiently large $`w`$. [Unit theorem, Chapter 5](https://www.jmilne.org/math/CourseNotes/ANT.pdf) · [Native interior theorem](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places)

## Counting products and their largest fiber

The construction with $`m=1`$ supplies $`R\asymp_\lambda e^{wH}/w`$ multiplicatively independent endpoints because their valuations at the selected primes give the identity matrix. The Minkowski lattice bound gives $`K_w=|A_w^\times|\ll_\lambda e^{wH}w^{d-2}`$. Indeed, all words lie in a box of expanding side $`O_\lambda(e^{wH})`$, contracting side $`O_\lambda(1)`$, and neutral sides $`O(w)`$. Enlarging the sides by a fixed lattice fundamental domain bounds the point count by a constant times the same volume. In particular $`\log K_w=wH+O_\lambda(\log w)`$. Commutativity and independence now give
```math
       \binom{R+l-1}{l}\le T\le\binom{K_w+l-1}{l}.
```
Both $`R`$ and $`K_w`$ have logarithm $`cH\log n+O_\lambda(\log\log n)`$. For either choice $`k=R,K_w`$, the bounds $`\binom{k+l-1}{l}\le[e(1+k/l)]^l`$ and $`\binom{k+l-1}{l}\ge(k/l)^l`$, together with the lower bound one, give the asserted support rate. This also covers the equality $`cH=1`$.

For the maximum choose a fixed integer $`m>cH`$ and its associated prime family. The subset $`B\subset A_w^\times`$ supplied by its $`m`$-fold products has size $`\binom{R+m-1}{m}`$, so $`\log |B|=wH-O_{\lambda,m}(\log w)`$. Every product of $`l`$ elements of $`B`$ is determined by the multiplicities of its primes, each at most $`ml`$, together with the common scalar $`D^l`$. There are at most $`(ml+1)^R`$ such products. Since $`R\ll_{\lambda,m}n^{cH/m}/\log n`$, their logarithmic count is $`o(n)`$. Some product therefore occurs at least $`|B|^l/(ml+1)^R=\exp(Hn-o(n))`$ times. The upper bound $`P\le K_w^l`$ proves the limit. Dividing $`K_w^l`$ by $`T`$ gives the average multiplicity.

## Transfer to primes and the uniform question

At every archimedean embedding $`\sigma`$, an ordinary endpoint has modulus at most $`w\max(1,|\sigma\lambda|^{w-1})`$. The difference between any two products, including comparison with zero, therefore has absolute norm at most
```math
               2^d w^{dl}e^{l(w-1)H}=\exp(nH+o_\lambda(n)).
```
For $`n=\lfloor\log_2p\rfloor`$ this is below $`p`$ eventually, since $`H<\log 2`$. No unequal products or endpoints coalesce after reduction. Endpoints are included among the products because one is an endpoint. The reduction preserves the full multiplicity table.

The source-dependent threshold $`c=1/H`$ becomes arbitrarily large if Salem numbers tend to one. A uniform upper bound on that threshold at all the fixed Salem sources would prove the Salem gap. The estimates here leave the source dependence intact. For every fixed algebraic unit of any signature the embedding box still gives $`\log K_w\le w\log M(\lambda)+O_\lambda(\log w)`$. Hence the same multiset upper bound for the product support holds with $`\log M(\lambda)`$ in place of $`H`$; the matching prime-generator construction used the native Salem interior.

## The benchmark for almost every mark in a single prime field

The same statistic also has a source-free value in a single prime field. For each fixed $`c>1/\log 2`$, write $`s=\log 2-1/c`$. For all but $`o(p)`$ marks $`x\in\mathbb F_p`$ one has $`\log T(x)=s n+o(n)`$ at the natural width. More precisely, take the $`I\asymp 2^{w-1}/w`$ monic irreducible binary polynomials of degree $`w-1`$ over $`\mathbb F_2`$, lift their coefficients to zero and one, and form the family of all $`l`$-factor multisets. Its size is $`M=\binom{I+l-1}{l}=\exp(sn+o(n))`$. For every positive integer $`U`$ with $`2(U+1)\le M`$, the following bound holds:
```math
        \#\{x\in\mathbb F_p:T(x)\le U\}\le 2n(U+1).
```
The estimate is unconditional and includes the high-order marks. It still permits individual exceptional marks of high order.

Indeed the $`M`$ polynomial products are pairwise distinct even after reduction modulo two, by unique factorization in $`\mathbb F_2[X]`$. Their nonnegative integer coefficients are bounded by $`w^l=\exp(o(n))<p`$, so they are pairwise distinct as polynomials modulo $`p`$ for sufficiently large $`p`$. Each distinct pair agrees at at most $`n`$ marks by the degree bound. If $`T(x)\le U`$, the $`M`$ evaluations use at most $`U+1`$ values including zero. Cauchy–Schwarz gives at least $`M^2/(U+1)-M\ge M^2/(2(U+1))`$ ordered off-diagonal coincidences at that mark. Summing proves the bound. Take $`U=\lfloor M/3\rfloor-1`$ to get $`T(x)\gg M`$ outside $`O(nM)=o(p)`$ marks. The universal multiset bound with at most $`2^w-1`$ nonzero factors gives the matching upper exponent. When $`c\le 1/\log 2`$, that bound gives $`\log T(x)=o(n)`$ at every mark. [Finite-field prime polynomial theorem](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/FiniteFields.pdf#page=31)

For $`0<c<2/\log 2`$, almost every mark even preserves the entire product multiplicity table of the formal binary polynomials in $`\mathbb Z[X]`$. The universal multiset upper bound gives at most $`\exp(n\max\{\log 2-1/c,0\}+o(n))`$ formal products. Each pair of distinct products, including zero, collides at at most $`n`$ marks by the coefficient and degree bounds above. The union of all these exceptional sets has size $`o(p)`$ in this range. Equality of endpoint labels is preserved as well, because each endpoint is its product with $`l-1`$ copies of one.
