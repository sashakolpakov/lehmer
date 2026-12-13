# Bounded-rank progressions containing slow binary power sums

Fix $`r\ge1`$ and $`\epsilon>0`$. There are constants $`C,H`$ depending only on these parameters with the following property. Let $`B\subset\mathbb F_p`$ be any translate of the image of an integer box under an additive map of rank at most $`r`$, meaning a box on at most $`r`$ generators. Suppose $`C\le |B|\le p/C`$ and

```math
       |B\cap(xB+t)|\ge\epsilon |B|,\qquad x\in\mathbb F_p^\times.
```

Then $`F(x)=0`$ for a nonzero integral polynomial of degree at most $`r`$ and coefficient height at most $`H`$. The size assumption uses the cardinality of the image, even for progressions with many representations. Consequently only a bounded number of multipliers per prime work for *any* progression and translation satisfying these hypotheses.

## Proper coordinates and the lattice of overlaps

Replacing a box image by a translate of its difference set makes the box symmetric and keeps its size within a factor $`2^r`$, by covering each coordinate difference interval with two translates of the old interval. We use the discrete John theorem of Tao and Vu. For fixed rank and dilation it gives a containing proper symmetric coset progression of comparable image size, and gives strict rank reduction if the indicated fixed dilation of the input fails properness. We can prescribe a dilation at least as large as any fixed dilation where a collision is known. The symmetry subgroup is trivial because the containing progression has size less than $`p`$ once $`p/|B|`$ is large enough. Apply this theorem first to get a proper symmetric progression. Containment preserves the number of overlaps, with a change in translation when the box is recentered. [Tao and Vu, Corollary 1.18](https://arxiv.org/pdf/math/0701005#page=7)

Write its sides as $`[-N_i,N_i]`$, with $`L_i=2N_i+1`$ and $`M=\prod_i L_i`$. Discard singleton sides and use $`r`$ for the current rank. Let $`g=(g_1,\ldots,g_r)^{\mathsf T}`$ be its generators. Each of the $`N\ge\epsilon' M`$ distinct overlap values gives a coefficient pair $`(u,v)`$ satisfying $`vg=xug+t'`$. Divide the coordinates in each copy of the box by the corresponding $`L_i`$. Differences of the resulting points generate a lattice $`\Gamma`$ in its real span of dimension $`s`$. Its normalized covolume satisfies

```math
               \mathrm{covol}(\Gamma)\le C_r/N\quad(N>4r).
```

Indeed, triangulate their convex hull using all the points. This can be done by successively subdividing a triangulation at each additional point. Its top simplices are connected through facets. A traversal starting with one simplex introduces at most one vertex per additional simplex, so there are at least $`N-s`$ top simplices. Each has $`s`$-volume at least $`\mathrm{covol}(\Gamma)/s!`$ and the hull has diameter at most $`\sqrt{2r}`$.

Project to the first copy by $`\pi`$, and let $`h=\dim(\pi\Gamma)`$ denote its rank. Its image is a lattice, being contained in the coordinate grid. A nonzero $`h`$-minor of an image basis has absolute value at least $`1/\prod_{i\in I}L_i`$ for an $`h`$-element index set $`I`$. In particular the image covolume is at least $`1/M`$, with the rank-zero covolume taken as one. Also

```math
 \mathrm{covol}(\Gamma\cap\ker\pi)\,\mathrm{covol}(\pi\Gamma)
          \le \mathrm{covol}(\Gamma).
```

A basis of the kernel lattice extends by lifts of an image basis to a basis of $`\Gamma`$. The covolume factors into the kernel covolume and the volume of those lifts after orthogonal projection away from the kernel. Applying $`\pi`$ there can only decrease volume.

## Rank descent and the determinant

If $`s>h`$, the kernel lattice has positive rank and covolume at most $`C_r/\epsilon'`$. Minkowski's first theorem in its span gives a nonzero vector of bounded Euclidean length. Unscaling gives an integral pair $`(0,a)`$ with $`|a_i|\le C_{r,\epsilon'}L_i`$ and $`ag=0`$ modulo $`p`$. Since $`L_i\le3N_i`$, the original proper progression fails properness at a bounded dilation. Corollary 1.18 now supplies a containing progression of strictly smaller rank, with comparable size and controlled overlap density.

If $`s=h<r`$, the minor bound improves the lower bound on image covolume to $`(\min_i L_i)^{r-h}/M`$. Thus the shortest side has bounded length $`L`$. Slice that side to obtain translates of a single smaller-rank box $`B_0`$ of size $`M/L`$. Some ordered pair of slices $`a+B_0,b+B_0`$ accounts for at least $`N/L^2`$ overlaps. In the smaller box the translation is $`t'+xa-b`$, so the new overlap density is at least $`\epsilon'/L`$.

Each descent reduces rank, and all losses in density and size depend only on the initial parameters. Taking the original lower bounds on both $`|B|`$ and $`p/|B|`$ large enough ensures that each intermediate overlap has more than $`4r`$ points and each enclosing subgroup remains trivial. In particular rank zero cannot terminate the descent.

In the remaining case $`s=h=r`$, unscale a basis of $`\Gamma`$ to form an integral row matrix $`[U\;V]`$, with $`\det U\ne0`$. Every maximal minor of the normalized basis has modulus at most its covolume by the Gram determinant identity. In every minor selecting one member from each column pair $`(U_i,V_i)`$, unscaling multiplies the determinant by exactly $`M`$. Multilinearity therefore bounds every coefficient of

```math
                         F(T)=\det(TU-V)
```

by $`2^r C_r/\epsilon'`$. The leading coefficient is nonzero. The defining difference relations give $`(xU-V)g=0`$ modulo $`p`$, and $`g`$ is nonzero since the positive-width box is proper. Thus $`F(x)=0`$ in the prime field. The finitely many possible integer polynomials have at most a bounded number of roots in total once $`p`$ exceeds the height bound. This proves the theorem.

## Binary support and bounded doubling

Put $`A=S_n(x)=\{\sum_{j=0}^{n-1}b_jx^j:b_j\in\{0,1\}\}`$ and $`m=|A|`$. Since $`A\subset xA\cup(xA+1)`$, for every set $`B`$ one has

```math
   m\le3|A\setminus B|+|B\cap xB|+|B\cap(xB+1)|.
```

Delete the missed outputs, and then the images of missed inputs for each of the two first digits. If $`|A\setminus B|\le\eta m`$, $`\eta<1/3`$, and $`|B|\le Km`$, one of the two intersections has density at least $`(1-3\eta)/(2K)`$ in $`B`$. Thus a bounded-rank progression capturing this much of a sparse growing support forces $`x`$ onto the finite polynomial list.

In particular, fix $`K`$ and assume $`|A+A|\le Km`$. The Green–Ruzsa theorem gives a containing coset progression with rank and size ratio bounded in terms of $`K`$. Its subgroup is trivial when $`p/m`$ is sufficiently large. For $`m`$ and $`p/m`$ both sufficiently large in terms of $`K`$, **there are only $`O_K(1)`$ possible multipliers at each prime**, uniformly in the window length. [Green and Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2)

The same finite-list conclusion holds for arbitrary $`A`$ with $`|A+xA|\le K|A|`$. Ruzsa's triangle inequality gives $`|A-A|\le K^2|A|`$. Plünnecke's inequality with summand $`-A`$ gives $`|A+A|\le K^4|A|`$. Some sum $`t`$ has at least $`|A|/K`$ representations, so $`A`$ and $`t-xA`$ overlap in at least that many elements. Apply the progression theorem to $`-x`$ in the Green–Ruzsa container and substitute $`-T`$ for $`T`$.

For every $`C>0`$ there is also $`\delta_{K,C}>0`$ such that, for all sufficiently large $`p`$ and $`n\ge C\log p`$, bounded doubling as above implies

```math
     |S_n(x)|\ge p^{\delta_{K,C}}
         \qquad\text{if }\mathrm{ord}_p(x)\ge(\log_2 p)^2 .
```

It suffices to consider $`m\le\sqrt p`$, and $`m\ge\min(n+1,p)`$ since each nonzero summand enlarges a proper subset by at least one when both choices are allowed. Factor the finite polynomial list over $`\mathbb Q`$. For sufficiently large primes, a high-order multiplier must be a root modulo $`p`$ of a nontorsion irreducible primitive factor $`P`$ with nonzero constant. Cyclotomic factors have bounded orders of reduction. Fix a root $`\alpha`$. If either extreme coefficient of $`P`$ has magnitude greater than one, $`P`$ divides no nonzero difference of binary words. After powers of $`T`$ are removed such a difference has both extreme coefficients of magnitude one, so this follows from Gauss's lemma. Here use $`q=1`$. Otherwise $`\alpha`$ is an algebraic unit and has a conjugate of modulus greater than one by Kronecker's theorem. Choose $`q\ge1`$ making its $`q`$-th power exceed two in modulus. Binary sums on powers spaced by $`q`$ are distinct at $`\alpha`$ by comparing the highest differing term with all lower terms.

Write $`M(P)`$ for multiplicative Mahler measure and choose $`0<c<C`$ with $`c\log M(P)<1/2`$. At width $`k=\lfloor c\log p\rfloor`$, a ternary difference $`D`$ nonzero at $`\alpha`$ satisfies

```math
          0<|\mathrm{Res}(P,D)|\le k^{\deg P}M(P)^k\lt p .
```

It cannot vanish at $`x`$ modulo $`p`$. This gives at least $`2^{\lfloor k/q\rfloor}`$ distinct values in the native window. Taking the minimum positive exponent over the finite list finishes the bound, including nonmonic factors. The dependence on $`K`$ leaves open multipliers whose binary supports have unbounded doubling.
