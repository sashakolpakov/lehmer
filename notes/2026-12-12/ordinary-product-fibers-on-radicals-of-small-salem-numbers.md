# Ordinary product fibers on radicals of small Salem numbers

Let $`A_n(z)`$ be the set of sums of subsets of the first $`n`$ nonnegative powers of $`z`$. Fix a Salem number $`1<\lambda<\sqrt 2`$, an integer $`q\ge1`$, and any complex $`\alpha`$ satisfying $`\alpha^q=\lambda`$. Write $`F=\mathbb Q(\lambda)`$, $`K=\mathbb Q(\alpha)`$, $`r=[K:F]`$ and $`H=\log M(\alpha)`$. Then $`r\le q`$ and $`H=(r/q)\log\lambda`$. For every fixed integer $`l\ge2`$, let $`P_{n,l}(\alpha)`$ be the maximum number of ordered factorizations of one nonzero element into $`l`$ members of $`A_n(\alpha)`$. Then

```math
   \lim_{n\to\infty}\frac{\log n}{n}\log P_{n,l}(\alpha)
        = l\log(l)\,H .
```

If $`lH<\log 2`$, the same limit holds at every sufficiently large degree-one reduction, with $`n=\lfloor\log_2 p\rfloor`$. For $`l=2`$ the hypothesis follows from $`\lambda<\sqrt2`$. In a full-degree radical extension $`r=q`$ the leading coefficient equals the coefficient for $`\lambda`$ for every fixed $`q`$. The width at which the estimate holds may depend on $`q`$ and $`\lambda`$.

## A binary window in the extension field

Use one coordinate per archimedean place, with a complex coordinate standing for two real coordinates. The positive and inverse real places of $`F`$ send $`\lambda`$ to $`\lambda`$ and $`\lambda^{-1}`$. Take an odd integer $`m=2s+1`$. For all sufficiently large $`s`$, the binary words on $`[-s,s]`$ cover every order point of the box in (5) of the cited native covering theorem. Its real center is $`C\lambda^{s+1}`$ in each real place, the real radii are $`b\lambda^{s+1}/4`$, and its neutral radius is $`c s`$, for fixed positive constants. The proof represents each such point by three disjoint binary words. The index condition in (5) is used to select a representative of an arbitrary residue class and can be met with index one for the native application. Multiplication by $`\lambda^s`$ converts the centered interval to $`[0,m-1]`$. After division of the expanding coordinate by $`\lambda^m`$, the two real intervals now have centers $`C`$ and $`C\lambda`$, respectively, with fixed positive radii. Multiplication at the neutral places preserves their joint Euclidean norm. Consequently there is a fixed nonempty bounded open set $`U_F\subset F\otimes_{\mathbb Q}\mathbb R`$ such that each point of $`\mathbb Z[\lambda]`$ with normalized coordinates in $`U_F`$ belongs to $`A_m(\lambda)`$. This uses only a single open box inside (5). [Native covering theorem, in particular (5) and the final three-interval construction](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

The full-rank lattice

```math
       L=\bigoplus_{j=0}^{r-1}\alpha^j\mathbb Z[\lambda]\subseteq\mathcal O_K
```

has an integral basis over $`\mathbb Z`$ obtained from the displayed $`F`$-basis and an integral basis of the order $`\mathbb Z[\lambda]`$. Write $`D_m`$ for the real-linear map on the Minkowski space of $`K`$ dividing every coordinate above the expanding place of $`F`$ by $`\lambda^m`$ and leaving the other coordinates fixed. The coefficient isomorphism $`(c_0,\ldots,c_{r-1})\mapsto\sum_{j<r}\alpha^j c_j`$ commutes with the corresponding normalization on the $`r`$ copies of $`F`$. Let $`U`$ be the image of $`U_F^r`$. It is open in the full Minkowski space of $`K`$. For all sufficiently large odd $`m`$,

```math
            z\in L,\quad D_m z\in U\quad\Longrightarrow\quad z\in A_{qm}(\alpha).
```

Indeed the $`r`$ coefficients are binary sums in base $`\lambda`$. Their terms occupy distinct positions $`qi+j`$ with $`0\le i<m`$ and $`0\le j<r\le q`$. This is the step that uses multiple digit lanes.

Choose a fixed $`w\in U`$ with all its archimedean coordinates nonzero. Such points are dense. For $`v`$ archimedean let $`d_v`$ be one at a real place and two at a complex place. Write $`\mathcal N(t)=\prod_v|t_v|^{d_v}`$ for any Minkowski vector. There are $`r`$ places above the expanding place counted with these weights. Thus $`\mathcal N(D_m^{-1}w)=\lambda^{mr}\mathcal N(w)`$. Every conjugate of $`\alpha`$ over that place has modulus $`\lambda^{1/q}`$, proving the claimed formula for $`H`$. At all other places its modulus is at most one.

## Rounding a multiplier simultaneously in all embeddings

Take a positive integer $`D`$ such that $`D\mathcal O_K\subset L`$. Given a target vector $`t`$ with every component nonzero and $`R=\mathcal N(t)^{1/[K:\mathbb Q]}`$, there is $`g\in D\mathcal O_K`$ with

```math
          \max_v\left|\frac{\sigma_v(g)}{t_v}-1\right|\ll_{K,D}R^{-1} .
```

In fact the target logarithms $`\log |t_v|-\log R`$ lie in the weighted-zero hyperplane. By Dirichlet's unit theorem a unit $`u`$ matches these logarithms within a fixed error. Every component of $`t/u`$ now has magnitude comparable to $`R`$. Round that vector to a point $`h`$ of the fixed lattice $`D\mathcal O_K`$ with bounded absolute error and take $`g=uh`$. Rounding the complex coordinates themselves controls the arguments as well. Multiplication by $`g`$ takes every integer of $`K`$ into $`L`$. [Dirichlet's unit theorem](https://www.jmilne.org/math/CourseNotes/ANT.pdf)

## Allocating prime factors

Fix $`0<\epsilon<1`$ and take $`m`$ to be the largest positive odd integer with $`qm\le n`$. Then $`n-qm<2q`$. Let $`k`$ be the largest multiple of $`l`$ at most $`l(1-\epsilon)nH/\log n`$. Take $`k`$ distinct principal prime ideals of $`\mathcal O_K`$ with norms $`\ll_K k\log(2k)`$. The prime ideal theorem in the principal class provides them. For their generators $`a_i`$ we can take $`\log|\sigma_v(a_i)|=(\log |N a_i|)/[K:\mathbb Q]+O_K(1)`$ at every place, by multiplying by units. [Prime ideal theorem in strict ray classes, Theorem 2.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/DCE43D12573DE107CAC946F0CCE93F5F/S0004972716001325a.pdf#page=4)

Partition the primes into $`l`$ labeled blocks $`I_1,\ldots,I_l`$, each of size $`k/l`$, and write $`b_j=\prod_{i\in I_j}a_i`$. For every block $`\log |N b_j|\le (k/l)\log(C_K k\log(2k))\le(1-\epsilon/2)nH`$ eventually. Each individual archimedean logarithm belongs to an interval of length $`O_K(n)`$. Partition these logarithms into intervals of a sufficiently small fixed length, the complex arguments into sufficiently short fixed arcs, and the real components by sign. Keep the ordered allocations in one common tuple of cells for $`b_1,\ldots,b_l`$. This costs at most a polynomial factor in $`n`$ for fixed $`K,l`$. Fix representatives $`b_j^0`$ from one retained allocation. For all retained allocations the ratios $`b_j/b_j^0`$ are uniformly close to one at every place. Choose the cell widths small enough that multiplication of $`w`$ by these ratios stays a positive distance inside $`U`$.

Set $`t_j=(D_m^{-1}w)/b_j^0`$, with division coordinatewise. Then $`\log\mathcal N(t_j)\ge \epsilon nH/2-O_{K,q,w}(1)`$. Choose a single $`g_j`$ for each position by the rounding lemma. Uniformly for every retained allocation, $`D_m(g_j b_j)`$ lies in $`U`$ for sufficiently large $`n`$. The $`g_j b_j`$ belong to $`L`$ and hence to $`A_n(\alpha)`$. Every resulting ordered tuple has the same nonzero product $`(\prod_j g_j)(\prod_i a_i)`$. Distinct allocations yield distinct tuples by unique factorization of ideals. The total number of allocations is $`k!/((k/l)!)^l=\exp(k\log l-O_l(\log k))`$. After the polynomial loss this gives the desired lower bound on sending $`\epsilon`$ to zero.

For the upper bound, an endpoint product has norm at most $`n^{l[K:\mathbb Q]}e^{l(n-1)H}`$. The previously proved ideal-divisor bound and polynomial count of unit choices give the upper coefficient $`l\log(l)H`$. A nonzero difference of two endpoint products has norm at most $`2^{[K:\mathbb Q]}n^{l[K:\mathbb Q]}e^{l(n-1)H}`$. This is below $`p`$ at all sufficiently large degree-one reductions at the stated width if $`lH<\log2`$. The multiplicities transfer exactly. [Ideal-divisor upper bound, unit count and product transfer](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#more-than-two-factors)

## An inequality at every width and every radical degree

For every $`m\ge1`$ and $`r\ge2`$ there is also the finite bound

```math
   P_{qm,l}(\alpha)\ \ge\ l^h\binom{r-2^h+l-1}{l-1} P_{m,l}(\lambda),
   \qquad h=\lfloor\log_2(r/2)\rfloor .
```

Allocate the $`h`$ binomials $`1+X^{2^i}`$, $`0\le i<h`$, to $`l`$ labeled factors. Their total degree is $`2^h-1`$. Allocate an additional monomial of degree $`r-2^h`$ by any weak composition of that degree into $`l`$ parts. This produces the displayed number of ordered tuples of nonzero binary polynomials $`U_1,\ldots,U_l`$, each of degree below $`r`$, with common product. Binary exponents identify the binomials assigned to each factor once its initial monomial has been removed. Independently take every tuple of nonzero $`b_j\in A_m(\lambda)`$ at a fixed maximizing product. Then $`b_j U_j(\alpha)\in A_{qm}(\alpha)`$ by the digit lanes. Its coefficients in the $`F`$-basis $`1,\ldots,\alpha^{r-1}`$ are zero or $`b_j`$, so it determines both $`b_j`$ and $`U_j`$. All tuples remain distinct and share the same nonzero product. The multiplier in this inequality is $`\gg_l r^{l-1+\log_2 l}`$ with a constant independent of the field. In particular it is at least $`r^2/8`$ for two factors. This gives a finite estimate in full-degree towers even when $`q=r`$ varies with $`m`$.
