# What the primitive powers of one prime multiplier recover

Let $`x\in\mathbb F_p^\times`$ have exact order $`m`$, and write $`d=\varphi(m)`$. The $`d`$ primitive powers $`x^a`$ are the reductions of $`\zeta_m`$ at the $`d`$ distinct primes of $`\mathbb Q(\zeta_m)`$ above $`p`$. A reading at $`y`$ of one width-$`n`$ binary word $`w`$ is $`W(y)=\sum_{j=0}^{n-1}w_jy^j`$. At $`n=\lfloor\log_2p\rfloor`$ and $`m>p^{1/3}`$, five uniformly sampled primitive powers recover every word with probability tending to one at a polynomial rate, at every sufficiently large prime. At the cutoff $`m\ge n^2`$, only $`x`$ and $`x^{-1}`$ reproduce the original list of sites up to a common scalar and a permutation. The following bounds quantify both assertions, and the last section gives a necessary condition on reductions of a fixed algebraic unit at the quadratic order cutoff.

## The reductions needed to distinguish words

Assume $`n\le d`$. For nonzero $`F\in\{-1,0,1\}[T]`$ of degree below $`n`$ and with $`s`$ nonzero terms, let $`R_F`$ be the number of primitive powers where $`F`$ vanishes. Polynomial root counting and the cyclotomic norm give

```math
 R_F\le\min\left(n-1,\frac{d}{2\ln p}\ln\frac{ms}{d}\right).             \tag{1}
```

Indeed $`F(\zeta_m)\ne0`$ by degree. Its norm is divisible by $`p^{R_F}`$ by the distinct reduction ideals. For the archimedean bound, use the arithmetic-geometric mean of $`|F(\zeta_m^a)|^2`$ over the primitive powers. Parseval over all $`m`$-th roots gives the larger sum $`ms`$ since $`\deg F<m`$. This proves (1).

Put $`R=\min(n-1,d\ln(mn/d)/(2\ln p))`$. For $`t`$ independent uniformly sampled primitive powers, the probability that their joint readings fail to distinguish all binary words is at most $`(3^n-1)(R/d)^t`$. The expected fraction of input words sharing their joint reading with some other word is at most $`(2^n-1)(R/d)^t`$. The first bound counts possible nonzero signed differences. The second fixes the input word, counts its alternatives, then averages. The same bounds hold for sampling without replacement by the decreasing conditional chance to stay inside a fixed root set.

At $`m>p^{1/3}`$ one has $`d\ge p^{1/3-o(1)}`$, uniformly from $`\varphi(m)\gg m/\ln\ln(3m)`$. At $`n=\lfloor\log_2p\rfloor`$, five readings fail full recovery with probability at most $`p^{\log_2 3-5/3+o(1)}`$. Four readings leave expected ambiguous fraction at most $`p^{-1/3+o(1)}`$. If the original $`x`$ is prescribed as an additional reading, let $`c_x`$ be the probability that two independent fair words agree there. There are $`4^nc_x-2^n`$ ordered pairs of different words agreeing there, so the expected ambiguous fraction after $`t`$ random companions is at most $`(2^nc_x-1)(R/d)^t`$. Three companions suffice to make this fraction tend to zero uniformly even at $`m>p^{1/3}`$. In fact $`n\asymp\ln p`$, $`d\gg p^{1/3}/\ln\ln p`$, and the existing uniform large-order min-entropy bound makes $`c_x`$ smaller than every fixed negative power of $`n`$. Joint recovery with slow individual readings also occurs at reductions of fixed algebraic units. [Uniform min-entropy at the original width](../../solved-conjectures/research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width) · [Same-order examples with slow individual readings](../../solved-conjectures/research/lehmer-mahler-measure/joint-binary-recovery-by-generators-of-one-exact-order.md)

## Exact overlap with the original sites

Assume $`n\ge2`$ and $`m>(n-1)^2`$ with $`n\le m`$. For a unit $`a\bmod m`$, define $`L(a)`$ as the minimum of $`\max(|u|,|v|)`$ over nonzero integral pairs with $`v\equiv au\bmod m`$. For $`I=\{0,\ldots,n-1\}`$, the maximum number of sites shared with a scalar translate of the primitive power list is

```math
 \max_b|I\cap(aI+b\bmod m)|
                    =1+\left\lfloor\frac{n-1}{L(a)}\right\rfloor .        \tag{2}
```

Only scalars in the subgroup of $`x`$ can yield any overlap, so exponent translations $`b`$ suffice. The common sites correspond to the points $`(j,i)\in I^2`$ on $`i\equiv aj+b\bmod m`$. The doubled oriented area of any triangle of these points is divisible by $`m`$. Its absolute value is at most $`(n-1)^2`$, as can also be seen by maximizing the determinant over each vertex coordinate in turn at the endpoints of its interval. All such points are therefore collinear over the rationals. Consecutive points along their line have Chebyshev spacing at least $`L(a)`$. For the reverse inequality take a shortest lattice vector and put as many of its consecutive multiples as fit inside a translate of the square. Shifting the starting point adjusts $`b`$. If $`L(a)>n-1`$, a single site always fits.

For $`2\le t\le n`$ at most $`3L^2`$ different primitive powers can share $`t`$ sites after translation, where $`L=\lfloor(n-1)/(t-1)\rfloor`$. Such a power admits $`1\le u\le L`$ and $`|v|\le L`$ with $`au\equiv v\bmod m`$. The positive first coordinate can be arranged since $`L<m`$. For each $`u`$ put $`g=\gcd(u,m)`$. Only multiples of $`g`$ can occur as $`v`$ and each gives at most $`g`$ solutions for $`a`$. This counts at most $`2L+g\le3L`$ residues per $`u`$. If $`m`$ is prime and $`2L^2<m`$, the exact count is $`4\sum_{j\le L}\varphi(j)-2`$. The signed reduced fractions $`\pm v/u`$ with $`1\le u,v\le L`$ are distinct modulo $`m`$, since a nonzero cross difference has absolute value at most $`2L^2`$. There are $`2\sum_{j\le L}\varphi(j)-1`$ positive reduced fractions in this square. Thus the quadratic dependence is attained with asymptotic constant $`12/\pi^2`$ when $`L`$ tends to infinity in this range.

For an arbitrary set of exponent sites $`A\subset I`$ with $`|A|=t\ge2`$, suppose $`j\mapsto aj+b\bmod m`$ permutes $`A`$. Collinearity makes its restriction to $`A`$ a rational affine function. A strictly increasing permutation of a finite subset of the real line is the identity. A decreasing affine permutation exchanges its endpoints, so it is their reflection. Put $`g=\gcd(m,\{i-j:i,j\in A\})`$. Then $`a\equiv\pm1\bmod(m/g)`$ by Bézout on the differences. There are at most $`2\varphi(m)/\varphi(m/g)\le2g\le2(n-1)/(t-1)`$ such primitive powers in total. For the last inequality all sites are in one residue class modulo $`g`$. For $`A=I`$ one has $`g=1`$ and both signs occur. For a strided mask, dividing the exponents by their common step after removing a scalar makes the two signs the only possible actions on the reduced conductor $`m/g`$. Even a preserved mask preserves an individual signed relation only if the permuted coefficients give another vanishing relation.

## A norm bound for a prescribed original multiplier

Let $`P`$ be the monic irreducible polynomial of a nontorsion algebraic unit $`\alpha`$, with degree $`D`$ and logarithmic Mahler measure $`H`$. Suppose $`s`$ distinct scalar roots of $`P\bmod p`$ have the same exact order $`v`$. Always

```math
 s\ln p\le H\varphi(v)+O\big(D\,2^{\omega(v)}\ln(2\,\mathrm{rad}(v))\big).  \tag{3}
```

Indeed multiplication by $`\Phi_v`$ on $`\mathbb Z[T]/P`$ has nonzero determinant. Modulo $`p`$ its cokernel surjects onto $`\mathbb F_p^s`$ by the distinct evaluation maps, so its determinant is divisible by $`p^s`$, regardless of other roots or ramification. At an embedding $`\sigma`$, the triangle inequality gives $`|\Phi_v(\sigma\alpha)|\le\|\Phi_v\|_1\max(1,|\sigma\alpha|^{\varphi(v)})`$. For the uniform coefficient cost put $`r=\mathrm{rad}(v)`$. For $`v>1`$, $`\Phi_v(T)=\Phi_r(T^{v/r})`$. Write $`\Phi_r`$ as the Möbius product of the binomials $`1-T^{r/j}`$ to powers $`\mu(j)`$ for $`j\mid r`$. The positive factors cost at most two in one-norm each. In each inverse factor only its first $`j+1`$ terms can contribute through degree $`\varphi(r)\le r`$. Multiplying these bounds proves (3); $`v=1`$ is immediate.

For $`n=\lceil C\ln p\rceil`$, fixed $`B,\epsilon>0`$, $`v\le n^B`$, and $`D\le n^{1-\epsilon}`$, (3) gives $`H\varphi(v)\ge(s-o(1))\ln p`$ uniformly. Here $`2^{\omega(v)}\ln(2\,\mathrm{rad}(v))=O_\eta(v^\eta)`$ for every fixed $`\eta>0`$, by splitting off the fixed primes below $`2^{2/\eta}`$. In particular, if $`x^e`$ is a reduction of a fixed nontorsion unit of measure $`H`$, with $`e\mid m`$, $`e/n\to b>0`$, and $`m/n^2\to c>0`$, the base order $`v=m/e`$ must satisfy

```math
                \liminf\frac{\varphi(v)}{v}\ge \frac{b}{C c H}.          \tag{4}
```

Thus an unbounded totient loss at the base order excludes such logarithmic power preimages at the quadratic cutoff. When the base minimal polynomial is reciprocal, each scalar root and its inverse are distinct once $`v>2`$. One has $`s\ge2`$ in (3), so the right side of (4) doubles. More generally the same argument applies to $`\alpha^e`$ of degree $`D/D_e`$ and measure $`eH/D_e`$, where $`D_e=[\mathbb Q(\alpha):\mathbb Q(\alpha^e)]`$. The reduced order is $`m/\gcd(m,e)`$.

For a single prescribed reading there is a size obstruction to the triangle-inequality strategy far above that base order. Every nonzero integer return polynomial $`G`$ vanishing at the primitive complex $`m`$-th root has degree at least $`\varphi(m)`$. At $`m\ge n^2`$ and for a nontorsion marked unit of degree at most $`C'n`$, Dobrowolski's inequality and the totient lower bound give, uniformly for large $`n`$,

```math
 \frac{(\deg G)H}{\ln p}
               \gg_{C,C'} \frac{n(\ln\ln n)^2}{(\ln n)^3}.
```

The right side tends to infinity. An upper estimate of the form $`\ln|N G(\alpha)|\le(\deg G)H+D\ln\|G\|_1`$ already exceeds the cost of one prime ideal in its first term. More ideal factors, a smaller-order power with degree drop, or a bound capturing cancellation can change this comparison. [Marked-unit and norm bounds for every prime](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

The number of allowed terms also limits a separator. If a nonzero integer polynomial $`G`$ with $`T`$ nonzero coefficients vanishes at $`\zeta_m`$, put $`r=\prod_{\ell\mid m,\,\ell\le T}\ell`$. Then

```math
            \deg G\ge \frac mr\varphi(r)
                      =m\prod_{\ell\mid m,\,\ell\le T}(1-1/\ell).         \tag{5}
```

Partition the rational-coefficient relation $`G(\zeta_m)=0`$ into minimal vanishing subsums. Mann's theorem puts every ratio of the roots in one subsum in the group of order dividing the product of primes through its size. Such ratios have order dividing $`m`$ as well, hence their orders divide $`r`$. Each subsum therefore lies in one residue class of the exponents modulo $`m/r`$. Collecting the terms in each residue class gives independent vanishing polynomials in $`\zeta_m^{m/r}`$. At least one is nonzero as a polynomial. Its degree is at least $`\varphi(r)`$, proving (5). In particular, if the least prime factor of $`m`$ exceeds $`T`$, no separator with $`T`$ terms has degree smaller than $`m`$. This restriction uses the number of terms even when their integer coefficients have large absolute value. [Mann, *On linear relations between roots of unity*](https://doi.org/10.1112/S0025579300005210)

A sharper consequence uses the prime cost of a minimal relation. Choose any one minimal vanishing subsum of length $`b\le T`$ and let $`s`$ be the common order of its root ratios. It is squarefree, divides $`m`$ and obeys $`\sum_{\ell\mid s}(\ell-2)\le b-2`$ by Conway and Jones. Its own nonzero subpolynomial, on dividing out the lowest monomial and writing it in powers of $`X^{m/s}`$, is divisible by $`\Phi_s`$ in the new variable. Consequently $`D=\deg G\ge m\varphi(s)/s`$. Among all prime sets of cost at most $`T`$ the largest value of $`s/\varphi(s)`$ is attained by an initial prime segment, since smaller primes cost less and contribute larger factors. The largest such endpoint has $`\ln y=(1/2+o(1))\ln T`$, since $`\sum_{\ell\le y}(\ell-2)\sim y^2/(2\ln y)`$. Mertens' product now gives

```math
 D\ln T\ge(2e^{-\gamma}-o(1))m\quad (T\to\infty).
```

In particular $`D\ln\|G\|_1\gg m`$ uniformly, including bounded $`T`$ by (5). The generic norm upper estimate used above therefore has right side at least a constant times $`\sqrt{D_0mH}`$ for a native unit of degree $`D_0`$ and measure $`H`$, by the arithmetic-geometric mean inequality. This quantifies a restriction on the estimate itself. [Conway and Jones, Theorem 5](https://matwbn.icm.edu.pl/ksiazki/aa/aa30/aa3033.pdf#page=5)
