# Gaussian spectral moments of short geometric progressions in every prime field

Let $`x`$ have order $`q`$ in the multiplicative group of the prime field $`\mathbb F_p`$. For a uniformly sampled additive character $`\xi`$, the normalized Laplacian of the undirected additive Cayley graph with steps $`\pm x^j`$, $`0\le j<n`$, has eigenvalue

```math
 \lambda_\xi=1-S_n(\xi)/n,\qquad S_n(\xi)=\sum_{j\lt n}\cos(2\pi\xi x^j/p).
```

At **every** odd prime, uniformly over **all** multipliers of order $`q\ge n`$, its variance parameter is

```math
 V_n=\mathbb E S_n^2=\tfrac12\#\{(i,j)\in[0,n)^2:x^i=\pm x^j\},
 \qquad n/2\le V_n\le n .
```

For even $`q`$ this is $`n/2+\max(0,n-q/2)`$, and for odd $`q`$ it is $`n/2`$. As $`n\to\infty`$ with $`n=o((\log p)^{4/3})`$, the empirical distribution of $`S_n/\sqrt{V_n}`$ tends to the standard normal law. In the logarithmic window $`n\le\kappa\log p`$, each fixed even moment differs from its Gaussian value by $`O_{r,\kappa}(1/n)`$ and each fixed odd moment by $`O_{r,\kappa}(1/\sqrt n)`$. There is also an unconditional estimate at every distance from the spectral center. For $`n\le\kappa\log p`$, $`n`$ sufficiently large, and $`0\le z\le1`$,

```math
 \Pr(|\lambda_\xi-1|\ge z)
   \le 2\exp\!\left[-c_\kappa z^2 n
          \left(\frac{\log\log n}{\log n}\right)^3\right].             \tag{1}
```

At $`n\asymp\log p`$ this yields an exponent of order $`\log p\,(\log\log\log p/\log\log p)^3`$ for each fixed $`z>0`$. A constant positive multiple of $`\log p`$ remains out of reach here. The heat trace provides additional information at the bottom of the spectrum. [Heat trace and small eigenvalue count](how-the-mahler-measure-governs-small-set-expansion-in-prime-fields.md).

## Lifting short cells with arbitrary relative phases

Fix $`r\ge2`$. Count labeled tuples of positions $`j_i\in[0,n)`$ and specified signs $`\epsilon_i\in\{-1,1\}`$ that satisfy

```math
               \sum_{i=1}^{r}\epsilon_i x^{j_i}=0                    \tag{2}
```

with no nonempty proper vanishing subsum. The count is

```math
         O_r\!\left(n\left(1+\frac{n}{\log p}\right)^{r-1}\right).   \tag{3}
```

Translate the least position to zero, marking one index attaining it. Translation preserves all subsum equalities and has at most $`n`$ possible inverses. Divide the range into cells of $`m=\min(n,\lfloor c_r\log p\rfloor)`$ positions for a positive constant $`c_r`$ chosen below. There are $`O_r((1+n/\log p)^{r-1})`$ choices of cell labels because one position is fixed at zero. We show that each choice permits only a bounded number of tuples.

Let $`h_1,\ldots,h_b`$ be the starts of the distinct cells used, with $`b\le r`$. For every solution of this shape form the row $`F=(F_1,\ldots,F_b)`$ in $`\mathbb Z[X]^b`$, where the contribution in cell $`l`$ is $`x^{h_l}F_l(x)`$. Each entry has degree less than $`m`$, and the sum of the absolute coefficients across the row is at most $`r`$. The matrix of rows evaluated at $`x`$ annihilates the column $`u=(x^{h_l})_l`$. Its rank $`s`$ is less than $`b`$. Choose a pivot minor $`D_0`$ of order $`s`$ nonzero at $`x`$, using $`D_0=1`$ when $`s=0`$. All minors of order $`s+1`$ vanish at $`x`$. Their degrees are at most $`rm`$ and their sums of absolute coefficients are at most $`K=r!r^r`$.

Suppose a family of nonzero integer polynomials has maximal degree $`M\ge1`$, sums of absolute coefficients at most $`K`$, and a common root $`x`$ modulo $`p`$, where $`K^{2M}<p`$ and $`p>K`$. Let $`G`$ be their primitive greatest common divisor over $`\mathbb Q`$, of degree $`g`$. The coefficient columns of their monomial shifts of degrees at most $`2M-1`$ have rank $`2M-g`$. Indeed divide by $`G`$. The cofactors have largest degree $`h=M-g`$ and no common factor. If $`h>0`$, choose two coprime linear combinations of degree $`h`$ over $`\mathbb Q`$, avoiding the finitely many roots of the first in choosing the second. Their shifts through degree $`2h-1`$ span all polynomials through that degree by the Sylvester determinant. Further shifts of a degree-$`h`$ cofactor supply each higher degree through $`2M-1-g`$. For $`h=0`$ a nonzero constant cofactor already does this.

A nonzero minor of this rank has magnitude at most $`K^{2M}<p`$ by Hadamard, as shifts of the original polynomials have Euclidean norm at most $`K`$. The rank therefore persists modulo $`p`$. The leading coefficient of $`G`$ divides each input leading coefficient by Gauss's lemma and stays nonzero modulo $`p`$. If $`G(x)\ne0`$, the reduced column space would be divisible by both $`G`$ and $`X-x`$, decreasing its dimension by one. Thus some primitive irreducible factor $`D`$ of $`G`$ vanishes at $`x`$. A nonzero constant input is impossible under $`p>K`$.

Choose $`c_r`$ so that $`2rc_r\log K<1`$. Apply this fact to the nonzero minors of order $`s+1`$ and take $`\beta`$ to be a complex root of $`D`$. If there are no nonzero minors of this order, take a transcendental complex $`\beta`$. In either case $`\beta\mapsto x`$ induces a homomorphism $`\mathbb Z[\beta,D_0(\beta)^{-1}]\to\mathbb F_p`$ because $`D_0(x)\ne0`$. The rows at $`\beta`$ have rank exactly $`s`$. Assign free coordinates of the kernel column integer representatives of their values in $`u`$ and solve the pivot equations by Cramer's rule. The resulting column $`\gamma=(\gamma_l)`$ maps to $`u`$, so every coordinate is nonzero, and every row at $`\beta`$ annihilates it. The same column works for the entire shape. Any vanishing proper subsum in the lift would specialize to a vanishing proper subsum of (2).

Once the anchor position is fixed at zero, the lifted equality is a nondegenerate unit equation with $`r-1`$ variables. Its coefficients, including the $`\gamma_l`$, are fixed for the shape. The variables belong to the product of $`r-1`$ copies of the cyclic group generated by $`\beta`$, of rank at most $`r-1`$. The unit equation theorem bounds the number of tuples of powers in terms of $`r`$ alone; for $`r=2`$ the single variable is already fixed. Distinct offsets give distinct powers, even if $`\beta`$ is torsion, since its order is then at least the order $`q\ge n`$ of its specialization. This proves (3). [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/abs/math/0409604).

## Computing the limiting moments

Expand $`S_n^r`$ into signed exponential monomials and average over $`\xi`$. Orthogonality assigns $`2^{-r}`$ to each labeled signed solution of (2), including solutions with vanishing proper subsums. Decompose every solution into disjoint minimal vanishing blocks. There are no singleton blocks. In a block of size two, the first signed index leaves at most two choices at the second since the powers are distinct. The weighted pair count is exactly $`V_n`$. For even $`r`$ the sum over the $`(r-1)!!`$ pairings, with multiplicity, is $`(r-1)!!V_n^{r/2}`$. Two distinct pairings on the same tuple have a union with at most $`r/2-1`$ connected components. In each component the first signed index leaves boundedly many choices for all remaining signed indices, giving a total overcount of $`O_r(n^{r/2-1})`$.

For every remaining partition, apply (3) to each block of size $`k\ge3`$ and the pair count to its other blocks. At $`n\le\kappa\log p`$ each block contributes $`O_{r,\kappa}(n)`$, and a partition containing a larger block has at most $`\lfloor(r-1)/2\rfloor`$ blocks. This proves the moment errors. More generally, for $`n=o((\log p)^{4/3})`$, the contribution of each block of size $`k\ge3`$ divided by $`n^{k/2}`$ tends to zero. For $`n\ge\log p`$ it is $`O_r(n^{k/2}/(\log p)^{k-1})`$, whose most restrictive case is $`k=3`$. The Gaussian moments determine their law. Thus every fixed list of limiting moments is shared by all high-order multipliers, including reductions of fixed nontorsion units of different Mahler measures.

For $`n\le\kappa\log p`$ and $`q\ge2n`$, linearly interpolate the partial sums $`\sqrt{2/n}\,S_{\lfloor nt\rfloor}`$ on $`0\le t\le1`$. They converge in distribution in $`C[0,1]`$ to standard Brownian motion. Pair contributions in bounded deterministic linear combinations of disjoint time increments give their Brownian covariance because distinct positions are never equal up to sign. Non-pairing bounds persist for bounded coefficients, so testing linear combinations gives the finite-dimensional limits. The fourth moment on any interval of $`L`$ positions is $`O_\kappa(L^2)`$ by shifting the interval and using the fourth-moment bound, also for bounded $`L`$. The interpolated increment has fourth moment $`O_\kappa(|t-s|^2)`$: for $`|t-s|<1/n`$ use its deterministic slope bound $`\sqrt{2n}`$, and for larger distances allow for two partial endpoint steps. The fourth-moment tightness criterion completes the proof.

## A tail estimate from a dissociated subset

Let $`b_n`$ denote the largest size of a set of positions whose binary subset sums are all distinct modulo $`p`$. For $`n\le\kappa\log p`$, $`q\ge n`$ and $`n`$ sufficiently large,

```math
      b_n\gg_\kappa n\left(\frac{\log\log n}{\log n}\right)^3.        \tag{4}
```

Write $`w_n=(\log\log n/\log n)^3`$. If $`b_n\le n w_n`$, maximality makes every generator a signed sum of the chosen $`b_n`$ generators using coefficients in $`\{-1,0,1\}`$. All binary sums therefore number at most $`(2n+1)^{b_n}`$. The negative logarithm of the largest binary atom is at most $`b_n\log(2n+1)=o(n\log\log n/\log n)`$. The full binary lifting theorem gives an algebraic unit $`\alpha`$ of degree at most $`n`$ at which **every** length-$`n`$ binary equality agrees, so the same $`b_n`$ applies there. For nontorsion $`\alpha`$ the dissociation density of its powers and Dobrowolski's theorem give $`b_n/n\gg\min(1,\log M(\alpha))\gg w_n`$. For torsion $`\alpha`$ of order $`a`$, the first $`\min(n,\varphi(a))`$ powers are independent over $`\mathbb Q`$, and $`\varphi(a)\ge\varphi(q)\gg n/\log\log n`$. This proves (4). [Full-word lifting at every prime](lifting-small-geometric-binary-fibers-at-every-prime.md#extension-to-all-binary-words). [Dissociation density](periodic-dissociated-powers-and-the-mahler-gap.md). [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401).

Take a dissociated set $`D\subseteq[0,n)`$ of size $`b=b_n`$. The $`2n-1`$ sets $`D+h`$ for $`1-n\le h<n`$, intersected with $`[0,n)`$, cover each position exactly $`b`$ times. They remain dissociated since a shift multiplies the generators by a nonzero scalar. On such a piece $`J`$ the chord bound $`e^{vy}\le\cosh(v)(1+y\tanh v)`$ for $`|y|\le1`$, followed by Fourier expansion, gives

```math
 \mathbb E_\xi\exp\!\left(v\sum_{j\in J}\cos(2\pi\xi x^j/p)\right)
   \le (\cosh v)^{|J|}.
```

Every nonconstant term in the product of chord bounds integrates to zero by dissociation. Hölder, with exponent $`2n-1`$ for each piece, now gives

```math
        \mathbb E e^{tS_n}
        \le\left(\cosh\big((2n-1)t/b\big)\right)^{nb/(2n-1)}.       \tag{5}
```

The Chernoff bound and $`\log\cosh v\le v^2/2`$ yield (1). On a prescribed subset of $`l`$ sites, the numerator $`nb`$ in the exponent in (5) becomes $`lb`$. Its average thus has effective sample size $`lb/(2n-1)`$, so every positive-density choice of sites retains the same order of concentration.

## When does the entire spectral distribution have a fixed exponential tail?

Consider any family of geometric progressions as above with $`n\to\infty`$. The following three properties are equivalent with uniform constants over that family:

1. The binary subset sums number at least $`\exp(cn)`$ for some $`c>0`$.
2. For some $`c'>0`$, at every $`0\le z\le1`$ the empirical spectral tail is at most $`2\exp(-c'z^2 n)`$.
3. At some fixed $`0<z_0<1`$, the fraction with $`\lambda_\xi\le1-z_0`$ is at most $`\exp(-c''n)`$ for some $`c''>0`$.

For the first implication, take the lexicographically earliest binary representative of each sum. Its restriction to any set of positions is lexicographically earliest for the corresponding restricted sum, since one could otherwise change just those bits. Every set of positions on which all binary patterns occur among the representatives is therefore dissociated. The Sauer–Shelah lemma gives an upper bound $`\sum_{k\le b_n}\binom nk`$ for their number. Exponential binary growth forces $`b_n\gg_c n`$, so (5) proves the second property. The second implies the third for large $`n`$. [Lexicographic restriction in binary fibers](binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation).

Conversely the collision probability of the binary sum is $`\mathbb E_\xi\prod_{j<n}\cos^2(\pi\xi x^j/p)\le\mathbb E_\xi e^{-n\lambda_\xi/2}`$. Splitting this heat average at $`1-z_0`$ gives an exponentially small collision probability under the third property. Its reciprocal lower bounds the number of binary sums by Cauchy–Schwarz. In particular one may replace Breuillard and Varjú's exponential binary support test by a fixed exponential estimate on the lower spectral tail in the same progression, with the same order requirement and exceptional prime count, after adjusting the positive exponents. This does not give a uniform positive exponent on those primes without the corresponding binary growth estimate. [Breuillard and Varjú, Theorem 4](https://doi.org/10.19086/da.8306).

## Relative displacement in the affine group

Let $`U`$ act by multiplication by $`x`$ on $`\mathbb F_p`$, and let $`T`$ act by addition of one. Consider unitary representations of the affine group they generate, restricted to the orthogonal complement of the vectors fixed by all translations. With just $`U`$ and the translations $`T^b`$ for $`|b|\le n=O(\log p)`$, the smallest possible maximum displacement of a unit vector tends to zero **for every multiplier of order at least $`n`$** when $`n\asymp\log p`$. To see this, act on the nonconstant functions on $`\mathbb F_p`$. Take $`L=\lfloor\log p/(4\log\log p)\rfloor`$. By applying the pigeonhole principle to the $`p`$ multiples of $`(1,x,\ldots,x^{L-1})/p`$ in the unit cube, obtain $`\xi\ne0`$ with $`\max_{j<L}\|\xi x^j/p\|_{\mathbb R/\mathbb Z}\ll p^{-1/L}`$. One can use $`\lfloor p^{1/L}/2\rfloor`$ boxes in each direction. Put coefficients proportional to $`\sin(\pi(j+1)/(L+1))`$, $`0\le j<L`$, on those character indices, zero elsewhere, and normalize in the Euclidean norm. Distinctness follows from $`q\ge n>L`$. The unit shift of the sine sequence has displacement $`O(1/L)`$, and each indicated translation moves the vector by $`O(n p^{-1/L})`$. Both bounds vanish. This construction concerns the relative action itself.

If instead the generators include every **dilation** $`U^j`$, $`1\le j\le n`$, together with $`T`$, write $`\mathcal K(n)`$ for the infimum, over those representations and unit vectors, of their maximum displacement. Let $`\lambda_*(m)`$ be the least nonconstant additive eigenvalue with the first $`m`$ powers as steps. For integers $`k\ge2`$ with $`kn\le q`$,

```math
 \sqrt{2\lambda_*(n)}/3\le\mathcal K(n)
   \le C\big(k^{-1}+\sqrt{\lambda_*(kn)}\big).                         \tag{6}
```

For the lower bound, a vector moved by at most $`\varepsilon`$ by each generator is moved by at most $`3\varepsilon`$ by each $`U^jTU^{-j}`$. Average its squared displacements over $`0\le j<n`$ and use the character decomposition for translations. Every nonconstant character contributes at least $`2\lambda_*(n)`$ times its mass. For the upper bound use the same sine vector on $`kn`$ frequencies starting at a character that minimizes the eigenvalue there. Each shift by at most $`n`$ has displacement $`O(1/k)`$ by telescoping. Each squared sine weight after normalization is at most $`2/(kn+1)`$, so the squared displacement by $`T`$ is at most $`4\lambda_*(kn)`$. The estimate survives cyclic wrapping since the sine vector has zero boundary values when extended by zero on the integer line, and a possible wrap can only reduce its unit-shift energy.

Thus a fixed positive relative displacement bound for these dilation windows forces a fixed positive additive gap after a constant enlargement of the window. Conversely a positive additive gap gives relative displacement at the same window. If translation powers $`|b|\le n`$ are included too, the upper bound still holds with $`n\sqrt{\lambda_*(kn)}`$ in place of its square root. In particular a polynomially small additive gap at the enlarged window still supplies a relative almost invariant vector after taking $`k`$ large. If Lehmer's conjecture fails, the finite-polynomial classification produces precisely such high-order reductions for each fixed enlargement by choosing the algebraic unit sufficiently close to measure one. [Prime-field gap classification and order of reductions](which-prime-field-cayley-graphs-have-polynomially-small-gaps.md).

The native replay compares Fourier averages against exact counts of signed pairs, triples and quadruples on five prime fields, including repeated cosine frequencies. It also checks the shifted dissociation estimate on three choices of sites per graph and the lifting of two different nondegenerate cell relations through both quadratic roots modulo 1009. [Exact moment and cell replay](verify_prime_field_gaussian_moments.py).
