# Which primary factors are needed when the first mode is shallow

Let $`n=\lfloor\log_2p\rfloor`$, $`y\in\mathbb F_p^\times`$ and let $`a n`$ be minus the log largest atom of the fair binary sum on the first $`n`$ powers of $`y`$. Write $`v=\ln(1/a)`$. Along any sequence with $`a\to0`$ we construct one monic integer polynomial $`D`$, of degree $`m=o(n)`$ with unit constant term and $`D(y)=0`$ modulo $`p`$. This same $`D`$ has two properties.

* At every cutoff $`0\lt s\le1`$, $`N_n(s)`$ counts frequencies $`j\in\mathbb F_p`$ with $`n^{-1}\sum_{i\lt n}\sin^2(\pi j y^i/p)\le s`$, including zero. Uniformly in the cutoff,
  ```math
        \ln p-\ln(2N_n(s))\le \tfrac12 m\ln(1/s)+o(n).                 \tag{1}
  ```
* Let $`r`$ be either the degree of any one nontorsion primary factor $`P^u\mid D`$, or the total degree of any divisor of $`D`$ whose distinct complex roots are all nontorsion and satisfy $`\alpha_i^u\ne\alpha_j^v`$ for every two different roots and every pair of positive integers $`u,v`$. Multiplicities are included in both cases. Then
  ```math
       r/n\ll a\,\frac{\sqrt{\ln v}}{v^{3/2}}.                           \tag{2}
  ```

For example, if $`r\ge\eta m`$ for fixed $`\eta>0`$ and $`0\lt c\lt1`$, a sufficiently small absolute $`c_0>0`$ gives at least $`p^{1-c-o(1)}`$ frequencies below $`\exp[-c_0 c\eta v^{3/2}/(a\sqrt{\ln v})]`$. This conclusion holds at every scale with no condition on a power-order discriminant.

Conversely let $`\lambda_n`$ be the minimum energy of a nonzero frequency and $`U=\ln(1/\lambda_n)`$. At $`s=\lambda_n/2`$, (1) gives $`m/n\ge(2\ln2-o(1))/(U+\ln2)`$. If $`U=O(v/a)`$, the scale realized by the explicit short-period examples, every degree allowed in (2) satisfies

```math
                 r/m\ll\sqrt{\ln v/v}\to0.                              \tag{3}
```

If nontorsion factors account for at least $`\eta m`$ of the degree, their number of distinct irreducible factors must then be $`\gg_\eta\sqrt{v/\ln v}`$. Repetition of one factor cannot give this degree. If the contributing factors preserve their degrees under all powers, a subcollection with no positive-power coincidences between its distinct factors can occupy at most the fraction in (3). [Cyclic first-mode scale and short-period examples](the-sharp-peak-probability-bound-from-the-first-eigenvalue.md)

## The covolume at a smaller lattice slope

Put $`Q=\ln p`$ and $`w=20\ln(2+v)`$. For each $`n\le T\le3n`$, let $`L_T\subset\mathbb Z^T`$ be the kernel of evaluating the coefficient word at $`y`$ modulo $`p`$. Its covolume is $`p`$. Choose a sublattice $`M`$, primitive in $`L_T`$, minimizing $`\ln\det M-w\,\mathrm{rank}(M)`$, taking the largest rank in a tie. Here lattice determinants denote Euclidean covolumes, written $`\det`$. Write $`V=\mathrm{span}(M)`$, $`\Pi`$ for orthogonal projection off $`V`$, $`\Gamma=\Pi L_T`$, and $`k=T-\dim V`$. Every rank-$`j`$ quotient of $`M`$ has determinant at most $`e^{wj}`$ and every rank-$`j`$ sublattice of $`\Gamma`$ has determinant at least $`e^{wj}`$. Also $`k\le Q/w`$ because $`\det M\ge1`$. These are the usual comparisons with kernels and saturated preimages in the minimization. We claim the stronger bound

```math
                         \ln\det M+kw/2\ll n a v\ln(2+v)=o(n)                                 \tag{4}
```

uniformly for these $`T`$. Use coordinate Gaussians with weights $`e^{-\pi z^2/S^2}`$ on the integers, at $`S=B e^w`$, with $`B=\sqrt{C_0v}`$ and sufficiently large absolute $`C_0`$. Their mass in $`|z|\le BS`$ is $`1-O(a^2)`$. Let $`K_n`$ be the number of ordinary endpoints. The finite binary dissociation and Sauer bound gives $`\ln K_n/n\ll a\ln(e/a)`$. Splitting the truncated digit cube into $`O(\ln(BS))`$ binary digit planes, and the $`T`$ sites into at most three blocks of length at most $`n`$, gives at most $`\exp[O(na v\ln(2+v))]`$ modular outputs, with trapped probability at least $`\exp[-O(na^2)]`$. The full modular Gaussian law has its largest atom at zero by Poisson summation on lattice cosets. Thus its zero probability is at least $`\exp[-O(na v\ln(2+v))]`$. [Binary support from the largest atom](the-sharp-peak-probability-bound-from-the-first-eigenvalue.md#digit-sets-and-a-fractional-translate-bound)

Denote by $`\rho_S`$ the unnormalized lattice Gaussian sum at this parameter. Splitting over $`\Gamma`$ and bounding each shifted Gaussian on $`M`$ by its centered value gives $`\rho_S(L_T)\le\rho_S(M)\rho_S(\Gamma)`$. The subdeterminant estimates say that $`e^w M^*`$ and $`e^{-w}\Gamma`$ are weakly stable. The weakly stable Gaussian bound and Poisson summation give

```math
 \rho_S(M)=\frac{S^{T-k}}{\det M}\rho_{1/S}(M^*)
        \le \frac{S^{T-k}}{\det M}e^{O(Ta^2)},\qquad
 \rho_S(\Gamma)\le e^{k(\ln v+O(1))}.
```

Indeed the rescaled Gaussian parameters on the two stable lattices are $`1/B`$ and $`B`$, respectively. In the latter case the logarithmic cost per dimension is at most $`-\ln(1-e^{-1/(2\mathrm e B^2)})=\ln v+O(1)`$. Since $`\rho_S(\mathbb Z^T)\ge S^T`$, the zero probability is at most $`(\det M)^{-1}\exp(O(na^2)-kw/2)`$: the factor $`S^{-k}`$ absorbs the Gaussian cost on $`\Gamma`$. The two bounds prove (4). In particular $`M=V\cap\mathbb Z^T`$. Otherwise the image of $`V\cap\mathbb Z^T`$ in the prime field is nonzero, and $`M=V\cap L_T`$ would have index $`p`$ there and determinant at least $`p`$. The same bound excludes $`k=0`$. [Lattice slope and saturation](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Weakly stable Gaussian bound, Corollary 4.4](https://arxiv.org/abs/2610.29238)

The coefficient inclusions with and without a shift embed $`V_T`$ in $`V_{T+1}`$, by the preceding subdeterminant comparison. Positive codimension cannot increase by the top-degree term. Starting at $`2n+\lceil Q/w\rceil`$, two consecutive codimensions agree within $`\lceil Q/w\rceil+1`$ additional steps. At the first such width write $`k=k_T`$. Equality in the one-variable dimension inequality gives $`V_T=X^\ell D\mathbb Q[X]_{\lt T-k}`$ with primitive integer polynomial $`D`$ with nonzero constant term, and $`\ell+\deg D\le k`$. Shift the original $`n`$ positions by $`X^\ell`$. Since $`T-2n\ge k`$, the same shift embeds any word of width at most $`2n`$, and on each such word the kernel of $`\Pi`$ consists precisely of the multiples of $`D`$. The projected original lattice $`\Lambda_0`$ has rank $`m=\deg D\le k`$. By saturation, $`D(y)=0`$. [Structure of the equal-codimension subspace and padded word](../../solved-conjectures/research/lehmer-mahler-measure/how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md#paying-for-the-degree-of-the-selected-polynomial)

The full projected lattice $`\Pi\mathbb Z^T`$ has covolume $`1/\det M`$ by primitivity. Extend a basis of $`\Lambda_0`$ by projected standard vectors of length at most one until it spans the full projected space. The resulting parallelepiped has volume at most $`\det\Lambda_0`$ and at least the full lattice covolume. Consequently $`\det\Lambda_0\ge e^{-o(n)}`$. The number of $`\Lambda_0`$ points in any ball of radius $`B`$ is at most

```math
                e^{o(n)}[C(1+B/\sqrt m)]^m.                              \tag{5}
```

Choose $`m`$ independent projected original columns, each of length at most one. The uniform point in their centered basis cell has second moment at most $`m/12`$. Therefore half of every cell centered in the ball lies within radius $`B+\sqrt m`$. Apply this separately in each coset of the lattice spanned by the chosen columns. The number of cosets equals that lattice's covolume divided by $`\det\Lambda_0`$, giving (5). All projected binary words lie in a ball of radius $`\sqrt n`$. The last factor is $`\exp(o(n))`$ there because $`m/n\to0`$. Thus two different binary words have the same projection. Their signed difference is divisible by $`D`$, so its two end coefficients have modulus one by Gauss's lemma. Normalize $`D`$ to be monic.

For the band use independent centered sine digits of width $`B_0=\lceil C/\sqrt s\rceil`$. Their projection into the word space has second moment at most $`m B_0^2`$ since the projected columns form a contraction. At least 99 percent of its mass is within radius $`10\sqrt m B_0`$. Equal projected values give the same modular endpoint by saturation. The square root of the modular digit law has at least 99 percent of its squared Fourier norm inside the band, by the sine-digit Dirichlet estimate with a sufficiently large $`C`$. Truncating to the image of the ball retains Fourier projection norm above $`1/\sqrt2`$, giving $`2N_n(s)`$ times its image size at least $`p`$ by the Hilbert–Schmidt bound. Equation (5) now proves (1). Its error is at most $`\ln\det M+O(m)=O(na v\ln(2+v))`$ by (4). [Sine digits, truncation and the band projection](a-log-log-gain-in-ordinary-binary-growth-from-a-sparse-fourier-band.md#a-dimension-lower-bound-from-the-band)

## Counting multiplicities and independent factors

Write $`A_n(F)`$ for the native negative log largest atom modulo any divisor $`F`$ of $`D`$. The projected-bit peak comparison yields $`A_n(F)\le(1+o(1))na`$. Indeed each projected atom is at most the native peak at $`F`$ and, by one-dimensional Hoeffding in its displacement from the mean, also at most $`e^{-2\|z-\mathbb EZ\|^2}`$. Interpolate with weight $`e^{-w}`$ on the latter bound and sum on the modular fiber, which lies in a coset of a lattice whose rank-$`j`$ subdeterminants are at least $`e^{wj}`$. The Gaussian loss is at most $`\exp[O(n\exp(-ce^w))]=\exp(o(na))`$. This applies whether or not the factor reduces to zero at $`y`$. [Peak comparison on a modular coset](a-log-log-gain-in-ordinary-binary-growth-from-a-sparse-fourier-band.md#comparing-individual-binary-fibers)

First take $`F=P^u`$ with nontorsion irreducible $`P`$. The many-prime native estimate holds with degree $`r=u\deg P`$ and with the same absolute constants. To verify the physical word test, write $`z=X\bmod P^u`$, and let $`P_B`$ be the minimal polynomial of $`\alpha^B`$ at a root $`\alpha`$ of $`P`$. As $`X\mapsto X^B`$ has nonzero derivative there, $`P_B(X^B)`$ is divisible by $`P`$ exactly once. Thus $`\mathbb Q[z^B]`$ has defining polynomial $`P_B^u`$ and its maximal ideal extends to the maximal ideal of $`\mathbb Q[z]`$. Put $`e=[\mathbb Q(\alpha):\mathbb Q(\alpha^B)]`$. The elements $`1,z,\ldots,z^{e-1}`$ span $`\mathbb Q[z]`$ over $`\mathbb Q[z^B]`$ by Nakayama's lemma on the residue field, and they form a basis by equality of dimensions. The proof at $`P`$ now uses $`(P_B(X^e))^u`$ at each leaf of degree $`r`$, with the same distinct root heights, prime congruences, and physical lanes. All mergers, including the ideal-power restrictions, apply unchanged. [All-unit native estimate and physical lanes](using-powers-of-a-congruence-ideal-to-bound-every-binary-atom.md)

Next let $`F`$ have only nontorsion roots and no two distinct roots with equal positive powers. Every power $`z^B`$ then generates $`\mathbb Q[z]`$: on each primary component the residue degrees and multiplicities are preserved, and the images of different components have disjoint root sets. In this case all physical tests have one lane. At stride $`B`$ their polynomial is the characteristic polynomial of $`z^B`$ in this algebra, including the primary multiplicities. For $`B\ne C`$ the two leaf polynomials are coprime by the hypothesis and nontorsion. Use the same prime grid with full degrees on all axes. The characteristic polynomials obey the Frobenius congruences by traces of powers of the integer multiplication matrix in exterior powers. The ideal-power proof gives

```math
       A_n(F)\gg r\frac{[\ln(n/r)]^{3/2}}{\sqrt{\ln\ln(n/r)}} .
```

Here $`r\le m=o(n)`$. The peak comparison first gives $`r/n=O(a)`$, and substitution of $`\ln(n/r)\ge v-O(1)`$ gives (2). Combining (1) and (2) proves all of the stated consequences.

## Removing factors with a polynomial in the shift

Let $`J\in\mathbb Z[X]`$ have degree at most $`n`$ and satisfy $`J(y)\ne0`$ modulo $`p`$. Put $`b_J=\|J\|_1`$ and $`r_J=m-\deg\gcd(D,J)`$. The same choice of $`D`$ satisfies, simultaneously for every such filter and every cutoff,

```math
 \ln p-\ln(2N_n(s))\le
             r_J\big(\tfrac12\ln(1/s)+\ln b_J\big)+o(n).                \tag{6}
```

In the width-$`2n`$ shifted window multiply each digit polynomial by $`J`$ before projecting. The projected column space has rank $`r_J`$, since $`n\ge m`$ and its image in $`\mathbb Q[X]/D`$ is the ideal generated by $`J`$. Its column lattice has covolume at least $`1/\det M`$ by extension with projected standard vectors, exactly as in (5). Each new column has norm at most $`b_J`$, and convolution by $`J`$ has Euclidean operator norm at most $`b_J`$. Thus a centered sine-digit law of digit width $`B_0`$ has projected second moment at most $`r_J(B_0b_J)^2`$. A centered cell on any independent set of these columns has second moment at most $`r_J b_J^2/12`$. Counting the retained points exactly as in (5) gives at most $`e^{o(n)}(C B_0 b_J)^{r_J}`$. Multiplication by $`J(y)`$ permutes the field and its dual, so the appropriately permuted energy band has the same cardinality $`N_n(s)`$. The truncation argument proves (6), again with error $`O(na v\ln(2+v))`$.

For example let $`\mathrm{ord}_p(y)>n`$ and take $`J=\prod_{i=1}^j(X^{u_i}-1)`$ for any positive integers $`u_i`$ with $`\sum_i u_i\le n`$. Then $`J(y)\ne0`$ and $`\ln b_J\le j\ln2`$. Uniformly when $`j r_J=o(n)`$, (6) gives $`r_J/n\ge(2\ln2-o(1))/(U+\ln2)`$. This degree is what remains after removing all the cyclotomic factors of the listed periods, up to the multiplicities in their product. Consequently a shallow first mode cannot be accounted for by those periods together with a remaining divisor whose degree is covered by (2). The same statement applies to any other filter satisfying $`r_J\ln b_J=o(n)`$.

In the sharper case $`aU/v\to\ln2`$, one has $`m\sim2na/v`$ and any filter with $`r_J\ln b_J=o(n)`$ satisfies $`r_J/m\to1`$. To see the upper bound on $`m`$, split the native fair word modulo $`D`$ into $`\lfloor n/m\rfloor`$ full power-basis blocks. Fourier inversion and Hölder give $`A_n(D)\ge(m/2)\ln(n/m)-O(m)`$ by the integral of an absolute cosine to power $`\lfloor n/m\rfloor`$ on each basis coordinate. Each translated block is a basis since the residue of $`X`$ is a unit. We already know $`A_n(D)\le(1+o(1))na`$ and $`m\le k=O(nav)`$ by (4), so $`\ln(n/m)\ge v-\ln v-O(1)`$ and $`m\le(2+o(1))na/v`$. Equation (6) at $`s=\lambda_n/2`$ gives the matching lower bound on $`r_J\le m`$. [Power-basis peak comparison](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)
