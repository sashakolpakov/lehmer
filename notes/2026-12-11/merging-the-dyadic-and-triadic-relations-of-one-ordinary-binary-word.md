# Merging the dyadic and triadic relations of one ordinary binary word

For a nontorsion algebraic unit $`\alpha`$ of degree $`d`$, let $`E_n`$ be minus the logarithm of the largest atom of the ordinary fair binary sum on its first $`n`$ powers. With $`L=\ln(n/d)\to\infty`$ one has, uniformly in the unit,

```math
           \frac{E_n}{d}\ge\frac{L}{2\ln2}
                    \big(\ln L-\ln\ln L-O(1)\big).                       \tag{1}
```

The binary collision entropy is at least $`E_n`$, so this also doubles the coefficient of the single-prime collision bound. A rectangular set of power substitutions supplies the additional levels. Keeping the scalar Gaussian normalization cancels the previous error proportional to the full input width at each merger. [Single-prime bound and physical word tests](../../solved-conjectures/research/lehmer-mahler-measure/merging-congruent-power-relations-on-one-original-binary-word.md)

## A merger with its Gaussian normalization

Fix the coefficient width $`w`$. For a monic integral $`F`$ with unit constant term, let $`\Lambda_F\subset\mathbb Z^w`$ comprise the coefficient lists divisible by $`F`$, including zero. Put

```math
 \Theta_F(s)=\sum_{v\in\Lambda_F}e^{-\|v\|^2/(2s^2)},\qquad
 D_F(s)=w\ln(\sqrt{2\pi}\,s)-\ln\Theta_F(s).
```

Suppose coprime $`A,B`$ of this kind have the same degree $`a\le w`$ and agree coefficientwise modulo the integer $`q\ge2`$. For every fixed $`c_0>0`$, $`s\ge1`$ and $`q\ge c_0s`$,

```math
 D_A(s)+D_B(s)\ge D_{AB}(s/\sqrt2)+a\ln s
                         -O_{c_0}(a+w e^{-c s^2}).                     \tag{2}
```

Draw independent lattice Gaussians on $`\Lambda_A,\Lambda_B`$. By Poisson summation and pairing opposite dual vectors, the characteristic function of either normalized Gaussian at $`z`$ is real and at least $`e^{-2\pi^2s^2\|z\|^2}`$. Fourier inversion on the first $`w-a`$ coordinates gives probability at least $`(\mathrm{erf}(\pi s)/(2\sqrt\pi s))^{w-a}`$ that these coordinates agree. Under agreement, the other $`a`$ differences belong to $`q\mathbb Z`$. Indeed the common polynomial reduction has an invertible constant coefficient. Division by it in $`(\mathbb Z/q\mathbb Z)[X]/(X^{w-a})`$ identifies the two cofactors there, and each has degree below $`w-a`$. This includes $`w=a`$ with zero cofactors.

For a fixed difference $`v`$ the possible second vectors form a translate of $`\Lambda_{AB}`$, or the empty set. Completing squares and using the centered Gaussian upper bound for any shifted lattice sum yields

```math
 \Theta_A(s)\Theta_B(s)\le
 \left(\frac{2\sqrt\pi s}{\mathrm{erf}(\pi s)}\right)^{w-a}
 \left(\sum_{j\in\mathbb Z} e^{-q^2j^2/(4s^2)}\right)^a
 \Theta_{AB}(s/\sqrt2).
```

The error-function loss per matched coordinate is $`O(e^{-cs^2})`$. The one-dimensional sum is $`O_{c_0}(1)`$. The identity $`(\sqrt{2\pi}s)^2=(\sqrt\pi s)(2\sqrt\pi s)`$ cancels all extensive normalization terms and gives (2). [Lattice matching and the common return lattice](../../solved-conjectures/research/lehmer-mahler-measure/merging-congruent-power-relations-on-one-original-binary-word.md#matching-two-coefficient-blocks-and-retaining-the-common-kernel)

## Field degrees on the rectangular set of powers

For nonnegative $`i,j`$ put $`b=2^i3^j`$, $`K_{ij}=\mathbb Q(\alpha^b)`$, $`e_{ij}=[\mathbb Q(\alpha):K_{ij}]`$, and let $`P_{ij}`$ be the monic minimal polynomial of $`\alpha^b`$. Put $`F_{ij}(X)=P_{ij}(X^{e_{ij}})`$ of degree $`d`$. A squaring step between fields has degree one or two. A cubing step has degree one, two or three. On each fixed-$`i`$ sequence at most one cubing step has degree two. Indeed if a root $`z`$ of $`X^3-b'`$ is quadratic over the smaller field $`K_{i,j+1}`$, the remaining linear factor supplies a root $`c`$ in the smaller field. Then $`z/c`$ is a primitive cube root of unity in $`K_{ij}`$, absent from the smaller field. All subsequent fields are contained in that smaller field.

Consequently

```math
 e_{ij}=2^{u_i+\epsilon_{ij}}3^{v_j},\qquad
       u_i=v_2(e_{i0}),\qquad v_j=v_3(e_{0j}),
```

where for each $`i`$ the flag $`\epsilon_{ij}\in\{0,1\}`$ is nondecreasing in $`j`$. The numbers $`T_i=2^{i-u_i}`$ hit every dyadic power, in nondecreasing order: $`u_i`$ has increments zero or one and is bounded by $`\log_2 d`$. Similarly $`S_j=3^{j-v_j}`$ hits every power of three. Also $`b/e_{ij}=2^{-\epsilon_{ij}}T_iS_j`$.

Across a full degree-$`p`$ field drop, for $`p=2,3`$, the two successive $`F`$ polynomials are identical, since the old minimal polynomial is the new one evaluated at $`X^p`$. Across a step of degree one the two $`F`$ polynomials agree modulo $`2^{i+1-v_2(e_{ij})}\ge T_i`$ horizontally, and modulo $`3^{j+1-v_3(e_{ij})}=3S_j`$ vertically. To see this at a prime $`p`$, the full degree-$`d`$ characteristic polynomials of the two powers, each acting on $`\mathbb Q(\alpha)`$, agree modulo $`p^{h+1}`$ when the starting exponent has $`p`$-adic valuation $`h`$. Each coefficient, up to sign, is a trace of a power of an integral exterior power matrix. For an integral matrix $`V`$, expanding $`\mathrm{tr}(V^{p^h})`$ into cyclic index words proves $`\mathrm{tr}(V^{p^{h+1}})\equiv\mathrm{tr}(V^{p^h})\pmod{p^{h+1}}`$. An orbit of primitive length $`p^s`$ contributes its length times a $`p^{h-s}`$th power of an integer weight. Use $`v^{p^{a+1}}\equiv v^{p^a}\pmod{p^{a+1}}`$ for each integer weight. The longest orbits at the next stage already have length $`p^{h+1}`$. Apply this trace formula after including the prime-to-$`p`$ part of the starting exponent in $`V`$.

At a same-degree step the two characteristic polynomials are $`P^e,(P')^e`$ with the same $`e=e_{ij}`$. The factor $`(P^e-(P')^e)/(P-P')`$ has leading coefficient $`e`$ when $`P\ne P'`$. Its minimum coefficient valuation is at most $`v_p(e)`$. Minimum coefficient valuations add for polynomial products, which gives the claimed congruence after the substitution $`X\mapsto X^e`$.

## Testing the same original bits

Let $`M`$ be the largest power of two not exceeding $`L/\ln L`$, and choose $`R=e^L/(M^2 6^{2M})`$. For large $`L`$, $`\ln R=L-O(L/\ln L)`$. Choose $`2M`$ successive distinct values of $`T_i`$ starting at the largest power of two at most $`\sqrt R`$, and $`2M`$ successive distinct values of $`S_j`$ starting at the largest power of three at most $`\sqrt R`$. Choose one grid index for each such value, in order. At the $`M`$th selected column at least $`M`$ rows agree on the flag. If its value is zero take the first $`M`$ columns, and otherwise take the last $`M`$ columns. Monotonicity leaves an $`M\times M`$ rectangle on which the flag is constant, also at all intervening column indices for the selected rows.

Put $`k=M^2`$, $`w=kd`$ and $`r=\lfloor R/24\rfloor`$. At each selected leaf the integer $`t=b/e_{ij}=2^{-\epsilon}T_iS_j`$ satisfies $`2r\le t\le R6^{2M}`$. It is even because $`T_i\ge4`$ for sufficiently large $`L`$. Hence $`wt\le n`$, and $`e_{ij}\mid w`$. The logarithmic absolute Weil heights of the roots of $`F_{ij}`$ equal $`t h(\alpha)`$; they are distinct across leaves by the constant flag and unique factorization of $`T_iS_j`$. Therefore polynomials at disjoint leaves are coprime.

The negative log largest atom of the original word is at least the negative log probability that $`F_{ij}`$ divides a polynomial of $`w`$ independent signed binomial digits of law $`p_r(z)=4^{-r}\binom{2r}{r+z}`$. Here are the physical sites in that comparison. Write $`e=e_{ij}`$ and use all exponents $`le+c+bt'`$ with $`0\le l\lt t`$, $`0\le c\lt e`$, $`0\le t'\lt w/e`$. They are exactly the first $`wt`$ sites. Taking absolute values in Fourier inversion bounds every atom by the integral of the product of absolute cosines over additive characters of the order. Dropping unused sites only increases the upper bound. Hölder across the $`t`$ groups indexed by $`l`$ raises each group's absolute cosine factors to their even $`t`$th powers. At fixed $`l`$ the lattices $`\alpha^{le+c}\mathbb Z[\alpha^b]`$ for the $`e`$ values of $`c`$ are in direct sum by field-basis independence. Haar characters restrict to independent Haar characters on those lattices. The resulting bound is precisely the return probability for digits $`p_{t/2}`$ modulo $`P_{ij}(X^e)`$, by splitting its coefficients into their $`e`$ residue classes. Reducing the binomial parameter $`t/2`$ to $`r`$ only increases the integral. [Original physical sites and independently restricted characters](../../solved-conjectures/research/lehmer-mahler-measure/merging-congruent-power-relations-on-one-original-binary-word.md#testing-the-same-physical-word-with-several-power-polynomials)

Take $`s^2=(r+1/2)/2`$. The signed binomial satisfies $`p_r(z)\le p_r(0)e^{-z^2/(2s^2)}`$, by the consecutive probability ratios. Stirling's formula gives $`p_r(0)\sqrt{2\pi}s\le 1+C/r`$. Hence every leaf satisfies $`E_n\ge D_{F_{ij}}(s)-Cw/r`$.

## Adding the two directions of mergers

Merge in balanced binary trees first along rows at each fixed column (changing $`i`$). All leaves in each such tree agree modulo the first selected $`T_i`$, by the horizontal congruences and the monotonicity of the values $`T_i`$. This includes steps across omitted rows. Products on blocks of the same size therefore agree modulo that same integer. Next merge the row products at different columns. For each fixed row the vertical interval of columns crosses no quadratic cubing step, so its leaves agree modulo the first selected $`S_j`$. The row products consequently agree modulo that integer. All mergers have equal degrees on both sides. Both moduli exceed an absolute constant times $`\sqrt r`$.

The tree has depth $`m=\log_2 k`$. At level $`l\lt m`$ there are $`k/2^{l+1}`$ sibling pairs, each of degree $`2^l d`$ and working at $`s_l=s/2^{l/2}`$. The root polynomial has degree $`w`$, so $`D_{\mathrm{root}}(s_m)=w\ln(\sqrt{2\pi}s_m)`$. Sum (2), include the leaf bound, and divide by $`kd`$ to get

```math
 \frac{E_n}{d}\ge\ln(\sqrt{2\pi}s_m)+\frac12\sum_{l\lt m}\ln s_l
                 -O(m+k/r+k e^{-c s_m^2})
 \ge \left(\frac12+\frac m4\right)\ln r-O(m^2+1).
```

Indeed $`s_m^2\asymp r/k`$ grows faster than every power of $`L`$. Now $`m=2(\ln L-\ln\ln L)/\ln2+O(1)`$ and $`\ln r=L-O(L/\ln L)`$. This proves (1). The bound remains sublinear in $`n/d`$.

## A discriminant consequence for the given unit

Let $`P`$ be the minimal polynomial of $`\alpha`$, $`R_P=|\mathrm{disc}(P)|^{1/d}`$ the power-order root discriminant and $`H=\ln M(P)>0`$. Along any hypothetical sequence with $`H\to0`$, set $`L_H=\ln(1/H)`$. The same binary words imply

```math
 \ln(d/R_P)\ge \frac{L_H}{\ln2}
                  \big(\ln L_H-\ln\ln L_H-O(1)\big).                    \tag{3}
```

For any integer $`j\ge d`$, center the independent binary digits by subtracting their expectations. After normalizing each conjugate by $`\max(1,|\sigma\alpha|)^{j-1}`$, their sum has expected squared Euclidean norm at most $`dj/4`$. Thus a ball of radius $`2\sqrt{dj}`$ about the normalized mean contains at least half the word mass. The centered power-basis cell has normalized second moment at most $`d^2/12`$, so a fixed fraction of each cell at a retained order point fits in a ball of radius $`4\sqrt{dj}`$ about the same mean. Counting those disjoint cell portions gives

```math
 E_j\le (j-1)H+\tfrac12 d\ln(j/R_P)+O(d).
```

Take $`j=\lceil d/H\rceil`$, so $`\ln(j/d)=L_H+O(H/d)`$, and combine this upper bound with (1). The $`L_H`$ term from $`\ln(j/R_P)=\ln(d/R_P)+\ln(j/d)`$ is absorbed by the absolute constant in (3). This proof applies also when passing to a power of the given unit lowers its degree. [Centered cell count, equation (3)](a-log-log-gain-in-ordinary-binary-growth-from-a-sparse-fourier-band.md#a-dimension-lower-bound-from-the-band)

Matveev proved a stronger discriminant estimate under the hypothesis $`\deg(\alpha^p)=d`$ for every prime $`p`$. For each fixed $`0\lt\varepsilon\lt2`$, putting $`D=\max(d/R_P,D_0(\varepsilon))`$, his inequality gives $`H\ge(2-\varepsilon)(\ln\ln D/\ln D)^3`$. Thus his result forces $`\ln(d/R_P)\gg H^{-1/3}\ln(1/H)`$ on such sequences, in particular at Salem numbers. Equation (3) records the consequence of the binary estimate at the original unit without a power-degree hypothesis. Neither bound excludes $`H\to0`$. [Matveev, Mathematical Notes (1996)](https://www.mathnet.ru/eng/mzm1729) · [Smyth, §9.1, equation (34)](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=15)
