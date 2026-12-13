# Żuk's link for geometric generators in a prime field

For an odd prime $`p`$ and $`x\in\mathbb F_p^\times`$, take the symmetric additive generators $`S=\{\pm x^j:0\le j<n\}`$. Its link has vertex set $`S`$ and an undirected edge $`uv`$ when $`u-v\in S`$. Żuk's criterion requires a connected link whose first nonconstant normalized Laplacian eigenvalue satisfies $`\lambda_1>1/2`$. We test this numerical hypothesis on the actual generators. Every individual finite group already has property (T). [Bekka, de la Harpe and Valette, Theorem 5.6.1](https://perso.univ-rennes1.fr/bachir.bekka/KazhdanTotal.pdf#page=263).

**In every logarithmic exponent window the link either fails connectivity or has gap tending to zero**, uniformly over the multiplier as the number of distinct generators tends to infinity. At the other end, **every completed multiplicative subgroup of size at least $`2p^{3/4}`$ passes**, as do orbits omitting sufficiently few elements of such a subgroup.

## Logarithmic windows at every prime

Put $`m=\min(n,\mathrm{ord}(x\bmod\{1,-1\}))`$, so the generators are the $`2m`$ distinct labels $`\pm x^j`$ for $`0\le j<m`$. Every link edge comes from a signed equality of three such powers, with repetitions permitted. No proper subsum can vanish, since the remaining term would be zero. Shift the least exponent to zero. For $`m\le\kappa\log p`$ the number of normalized triples is bounded by $`C_\kappa`$, **before** counting translations. The short-cell proof fixes one exponent at zero and bounds the offset choices for each collection of cell labels by the finite-rank unit-equation theorem. The order of $`x`$ is at least $`m`$. [Proof with anchored triples](gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#lifting-short-cells-with-arbitrary-relative-phases).

Collect the positive exponent differences in these triples in $`D`$, of size $`h\le3C_\kappa`$. Vertex degrees are at most $`4h+2`$, and edge endpoints have equal exponents or exponents differing by an element of $`\pm D`$. Connectivity for $`m>1`$ requires $`h\ge1`$. Partition the $`h`$-torus into $`B^h<m`$ boxes with $`B=\lfloor(m-1)^{1/h}\rfloor`$. Two of the $`m`$ points $`(ja/m\bmod1)_{a\in D}`$, $`0\le j<m`$, occupy one box. Their index difference $`1\le l<m`$ has $`\|la/m\|_{\mathbb R/\mathbb Z}\le1/B`$ for every $`a\in D`$.

The test $`f(\pm x^j)=e^{2\pi ilj/m}`$ has edge differences of magnitude at most $`2\pi/B`$ and unweighted sum zero. In a connected link its degree-weighted squared distance to the constants is at least its unweighted one, $`2m`$. The Rayleigh quotient gives

```math
           \lambda_1\le \frac{(4h+2)2\pi^2}{B^2}
                     \ll_\kappa m^{-c_\kappa},\qquad c_\kappa>0 .       \tag{1}
```

The same argument controls the number of small eigenvalues. Put the $`m`$ torus points in $`B^h`$ boxes for any integer $`B\ge1`$. At least $`m^2/B^h`$ ordered pairs lie in the same box, and each modular index difference occurs at most $`m`$ times. At least $`m/B^h`$ frequencies are therefore small on every shift in $`D`$, including frequency zero. For $`g`$ in their Fourier span on $`\mathbb Z/m\mathbb Z`$, lift to the function $`g(j)`$ on both sign labels. Its link energy is at most

```math
     4\sum_{a\in D}\sum_{j\bmod m}|g(j+a)-g(j)|^2
                   \le \frac{16\pi^2 h}{B^2}\sum_{j\bmod m}|g(j)|^2.
```

The first inequality counts at most four sign pairs for each pair of distinct exponents, and edges at one exponent cost zero. The second follows by Fourier orthogonality. The degree-weighted squared norm is at least twice the last unweighted squared norm in a connected link. Hence at least $`m/B^h`$ eigenvalues, counted with multiplicity, are at most $`8\pi^2h/B^2`$. There is a polynomial lower bound, depending only on $`\kappa`$, on the fraction of eigenvalues below every fixed positive threshold.

For all but $`O(n^3)`$ multipliers at any prime $`p\ge5`$, the link is edgeless. Each normalized signed three-term polynomial is formally nonzero modulo $`p`$, even with repeated exponents. There are $`O(n^2)`$ possibilities of degree less than $`n`$, each contributing at most $`n`$ roots.

## Reciprocal units and adding short words

Let $`\alpha`$ be a nontorsion algebraic unit conjugate to its inverse. In any relation $`\sum_{i=1}^s y_i=0`$ with $`y_i=\epsilon_i\alpha^{j_i}`$ and $`\epsilon_i=\pm1`$, conjugacy gives $`\sum y_i^{-1}=0`$. Thus the first and penultimate elementary symmetric functions vanish. For $`s=3`$ all $`y_i^3`$ are equal, forcing all exponents equal. Three signs cannot then sum to zero. For $`s=4`$, $`\prod_i(T-y_i)`$ is even, so the terms pair as opposites. This includes repetitions and applies to every Salem number.

Let $`d=\deg\alpha`$, $`H=\log M(\alpha)`$ and let $`x`$ be a root of its minimal polynomial modulo $`p`$. A nonzero sum of at most $`s`$ signed powers with exponents in $`[0,n)`$ has nonzero integer norm of absolute value at most $`s^d e^{(n-1)H}`$. Hence at every $`p>3^d e^{(n-1)H}`$ the link is edgeless, and at $`p>4^d e^{(n-1)H}`$ all four-term returns still pair as opposites.

For any nontorsion algebraic unit, enlarge $`S`$ symmetrically by any number of nonzero generators of original word length at most $`R\ge1`$. Whenever

```math
                          (3R)^d e^{(n-1)H}\lt p ,                    \tag{2}
```

all new labels, their negatives and their triangles lift consistently to $`\mathbb Z[\alpha]`$. Two presentations of a label cost at most $`2R`$ letters and a triangle at most $`3R`$, so the norm test applies. Let $`F(u)`$ be any real additive functional evaluated at the lift of $`u`$. The map $`v\mapsto u-v`$ permutes the neighbors of $`u`$, and $`F(v)+F(u-v)=F(u)`$. On a connected link each nonzero such function is an eigenfunction at $`1/2`$. Their space has dimension at least $`\min(d,n)`$ from the original powers. Consequently for $`n\le\kappa\log p`$ with $`\kappa H<1`$ any successful enlargement must contain a word of length

```math
                            R\ge\tfrac13 p^{(1-\kappa H)/d}.           \tag{3}
```

The same obstruction applies when triangulating longer relations with these shortcuts. In the presentation link a relator $`a+b+c=0`$ gives the three edges $`(a,-b),(b,-c),(c,-a)`$. Their energy for $`F`$ equals $`F(a)^2+F(b)^2+F(c)^2`$, half their contribution to its degree-weighted squared norm. Oddness gives degree-weighted mean zero because each occurrence contributes once at each sign. This works with arbitrary multiplicities of whole relators. [Triangular presentation links](https://arxiv.org/pdf/1106.2242#page=7).

For general multipliers there is also a typical lower bound on the required word length. The number of coefficient vectors of $`\ell^1`$ norm at most $`3R`$ is bounded for each $`0<r<1`$ by

```math
                 r^{-3R}\left(\frac{1+r}{1-r}\right)^n .
```

For $`n\le\kappa\log p`$ choose $`r`$ so $`\kappa\log((1+r)/(1-r))<1/4`$, then $`c_\kappa>0`$ so $`3c_\kappa\log(1/r)<1/4`$. For $`R\le c_\kappa\log p`$ each nonzero vector gives a formally nonzero polynomial modulo every sufficiently large $`p`$, with at most $`n`$ roots. Outside $`O(n\sqrt p)`$ exceptional multipliers, all such triangle relations lift to the free abelian lattice $`\mathbb Z^n`$. Thus the connected full link of **every** enlargement with these word lengths has at least $`n`$ independent eigenfunctions at $`1/2`$.

## The cost at a fixed algebraic reduction is attained

For a fixed nontorsion algebraic unit $`\alpha`$ and $`n\ge d`$, let $`L_*`$ be the least original word radius allowing some nonzero symmetric enlargement of $`S`$ whose link passes the strict half test. Write $`\Delta`$ for the diameter of the original additive Cayley graph. For every root modulo $`p`$, set $`D_*=(p e^{-nH})^{1/d}`$. Then

```math
                        D_*/3\le L_*\le\Delta\ll_\alpha D_*+n .         \tag{5}
```

The lower bound follows from (2) and the middle inequality from using every nonzero residue, whose link is complete. For $`n\le\kappa\log p`$ with $`\kappa H<1`$, both quantities are therefore comparable to $`D_*`$ as $`p\to\infty`$, uniformly over all reductions of this fixed input.

Embed $`\mathcal O=\mathbb Z[\alpha]`$ in its real Minkowski space. Divide each real or complex embedding coordinate by $`s_\sigma=\max(1,|\sigma(\alpha)|^n)`$. The scaled kernel of evaluation at $`x`$ has covolume $`c_\alpha p e^{-nH}`$, since this kernel has index $`p`$ and the product of the scales over all $`d`$ embeddings is $`e^{nH}`$. Its nonzero elements have absolute norm divisible by $`p`$, so their scaled maximum modulus is at least $`D_*`$. Minkowski's second theorem for the product of intervals and complex disks bounds the product of the successive minima by $`O_\alpha(D_*^d)`$. As each minimum is at least $`D_*`$, the kernel contains $`d`$ independent vectors of scaled norm $`O_\alpha(D_*)`$. Rounding in their real basis puts a representative $`y\in\mathcal O`$ of every residue inside that scaled box.

Decompose $`y`$ in Minkowski space into its projections onto the expanding and remaining coordinates. The first $`d`$ powers form a real basis, so the nonexpanding projection has a real coefficient representation of $`\ell^1`$ norm $`O_\alpha(D_*)`$ on these powers. Divide the expanding projection coordinatewise by $`\sigma(\alpha)^{n-d}`$. The resulting coordinates have size $`O_\alpha(D_*)`$ as well. The same basis followed by multiplication by $`\alpha^{n-d}`$ represents the original expanding projection on the last $`d`$ powers. Adding the two representations, including any common positions, gives a real coefficient word $`f`$ supported in $`[0,n)`$ of $`\ell^1`$ norm $`O_\alpha(D_*)`$ representing $`y`$ simultaneously at every embedding.

Let $`g`$ be an integral power-basis word for $`y`$ and $`P`$ the monic minimal polynomial. Then $`f-g=Pq`$ for a real polynomial $`q`$, by vanishing at every conjugate. Rounding the coefficients of $`q`$ gives an integral word $`g+P\lfloor q\rceil`$ of degree less than $`n`$; its cost differs from the bound for $`f`$ by at most $`n\|P\|_1/2`$. This proves (5). [Power-basis coefficient rounding](the-density-of-very-bad-primes-at-fixed-parameters.md#finding-the-same-factor-for-two-alphabets).

## Wide multiplicative orbits

Suppose the signed powers cover a multiplicative subgroup $`G`$ of size $`m_0`$ containing $`-1`$. Put $`k=(p-1)/m_0`$ and $`C=\{z\in G:1-z\in G\}`$. The link is the multiplicative Cayley graph of $`G`$ with connection set $`C`$, since $`u-v=u(1-v/u)`$. Its degree $`D_0`$ satisfies

```math
                      D_0\ge (p-2)/k^2-\sqrt p .
```

Indeed expand both indicators of $`G`$ as averages over the $`k`$ characters trivial on $`G`$, extending all characters by zero at zero. The trivial pair contributes $`(p-2)/k^2`$ and every other Jacobi sum has modulus at most $`\sqrt p`$. For a nontrivial character $`\theta`$ of $`G`$, extend it to $`\mathbb F_p^\times`$ and expand $`\sum_{z\in C}\theta(z)`$ in the same way. No trivial pair occurs. Thus all nonconstant adjacency eigenvalues have modulus at most $`\sqrt p`$. [Conrad, Gauss and Jacobi sums, §2](https://kconrad.math.uconn.edu/blurbs/gradnumthy/Gauss-Jacobi-sums.pdf).

Even after omitting $`t`$ elements of $`G`$, leaving a nonempty symmetric set, the remaining link satisfies

```math
               \lambda_1\ge1-\frac{\sqrt p+t}{D_0-2t}
                     >\tfrac12\qquad\text{if }D_0>2\sqrt p+4t .        \tag{4}
```

At each vertex at most $`t`$ neighbors were removed and at most $`t`$ further edges have a deleted difference. This latter deletion has adjacency operator norm at most $`t`$ on the remaining vertices. For vectors of unweighted sum zero, extend by zero and use the subgroup bound. Since the degrees are at least $`D_0-2t`$, the min–max principle bounds the second eigenvalue of normalized adjacency by the fraction in (4), also proving connectivity. For $`t=0`$ the hypothesis holds when $`m_0\ge2p^{3/4}`$. This scale is much larger than the logarithmic windows in (1).

[Exact checks on raw links, shortcut eigenfunctions, and a completed subgroup](verify_geometric_zuk_links.py).
