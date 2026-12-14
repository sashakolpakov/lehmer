# How a proper box of short powers bounds the long return spans

Fix an odd prime $`p`$ and $`x\ne0`$ in its field. Let $`\nu_j`$ be the law of the fair binary sum on $`1,x,\ldots,x^{j-1}`$, $`H_j`$ its entropy in nats, $`D_j=\ln p-H_j`$, and $`\mu=\log_2 p`$. For the primitive return span $`L`$ one has $`\mathbb E L=\mu`$ and $`\mathbb E(L-j)_+=D_j/\ln2`$. Write $`W=\mathbb E L^2/\mu^2`$. A collision count at one width and a proper coefficient box of short powers bound the entire remaining entropy deficit. The estimate applies at individual primes, with no prime exceptional set. [Finite span identities](how-primitive-returns-control-the-entropy-lost-at-each-span.md#a-probability-law-on-spans-with-a-fixed-mean)

## A collision bound and a box in the original field

At width $`m\ge1`$ put $`B=p\sum_y\nu_m(y)^2`$, the collision probability divided by its value for uniform measure. If $`B\le p/4`$, then

```math
                 \sum_{j\ge m}D_j\ \ll\ m B^2.                         \tag{1}
```

There is a dimension-sensitive alternative. Choose distinct offsets $`0\le i_1<\cdots<i_d\le b`$ and an integer $`Q\ge1`$ such that the map

```math
 (c_1,\ldots,c_d)\longmapsto\sum_{v=1}^d c_v x^{i_v}
 \quad(-Q\le c_v\le Q)
```

is injective in the prime field, and $`(2Q+1)^d\ge 2B`$. Then

```math
         \sum_{j\ge m+b}D_j\ \ll\ (m+b)dQ^2\ln^2(2B).                \tag{2}
```

All implicit constants in (1) and (2) are absolute. In particular the second moment has the following direct upper bound. If $`m\Pr(L\ge m)\ge(1-\epsilon)\mu`$, put $`G=mB^2`$ when using (1), or $`G=b\ln p+(m+b)dQ^2\ln^2(2B)`$ when using (2). Then

```math
                W\le\frac m\mu
                \left(1+O\!\left(\epsilon+\frac G{m\ln p}\right)\right).
                                                                    \tag{3}
```

Indeed $`\mathbb E(L-m)_+\le\epsilon\mu`$ and $`\mathbb E\min(L,m)^2\le m\mu`$. The exact remaining square is $`(2m+1)\mathbb E(L-m)_++2\sum_{j>m}\mathbb E(L-j)_+`$. In the gap of at most $`b`$ indices before (2) starts, each $`D_j\le\ln p`$.

For (1), use the Fourier convention $`\widehat\nu_m(h)=\mathbb E e^{2\pi i hY/p}`$ for $`Y`$ of law $`\nu_m`$. The function $`r(h)=[2(1-|\widehat\nu_m(h)|^2)]^{1/2}`$ obeys the triangle inequality. It is the $`L^2`$ norm of $`e^{2\pi i h(Y-Y')/p}-1`$ for an independent copy $`Y'`$. The ball of radius one has at most $`2B`$ elements by Parseval. For $`0<u\le1`$, summing the radius-$`u`$ ball $`k=\lfloor1/u\rfloor`$ times stays in that radius-one ball. Cauchy–Davenport gives at most $`1+4Bu`$ elements in the smaller ball, since the larger one has fewer than $`p`$ elements. Thus the $`j`$-th smallest value of $`r`$ on nonzero frequencies inside the unit ball is at least $`j/(4B)`$. Summing there and using $`|\widehat\nu_m|^2<1/2`$ outside gives

```math
 \sum_{h\ne0}\frac{|\widehat\nu_m(h)|^2}{1-|\widehat\nu_m(h)|^2}\ll B^2.
```

At width $`km`$ the characteristic function is a product of $`k`$ dilated block factors. Hölder and the frequency permutations give $`\sum_{h\ne0}|\widehat\nu_{km}(h)|^2\le\sum_{h\ne0}|\widehat\nu_m(h)|^{2k}`$. The left side is the chi-squared divergence from uniform and dominates $`D_{km}`$. Sum over $`k\ge1`$ and use monotonicity of $`D_j`$ between multiples. This proves (1).

For (2), write $`M=m+b`$ and fix any $`h\ne0`$. Put $`r^2=2(1-|\widehat\nu_M(h)|^2)`$. Each shifted $`m`$-site window lies inside the $`M`$-site word, so $`2(1-|\widehat\nu_m(hx^{i_v})|^2)\le r^2`$ for every $`v`$. For the same random difference $`Y-Y'`$ as above, let $`\theta_v`$ be the principal argument of $`e^{2\pi i h x^{i_v}(Y-Y')/p}`$. Then $`\mathbb E\theta_v^2\le (\pi^2/4)r^2`$. Average over independent coefficients $`c_v`$ uniform on the integers $`[-Q,Q]`$. Centering the coefficients makes all cross terms vanish in their mean square. Since $`1-\cos z\le z^2/2`$, this gives

```math
 \mathbb E_c\big[1-|\widehat\nu_m(h\textstyle\sum_v c_v x^{i_v})|^2\big]
     \ \le\ \tfrac12\mathbb E_{c,Y,Y'}(\textstyle\sum_v c_v\theta_v)^2
     \ \ll\ dQ^2 r^2 .
```

By injectivity and Parseval the average squared coefficient on the left, before subtracting from one, is at most $`B/(2Q+1)^d\le1/2`$. Thus every nonzero squared coefficient of the $`M`$-site block is at most $`1-c/(dQ^2)`$ for an absolute $`c>0`$. Also its total squared Fourier mass is at most $`B`$. At width $`kM`$ the nonconstant mass is therefore at most $`B\exp[-c(k-1)/(dQ^2)]`$, by bounding all but one of the dilated block factors. Shannon entropy dominates collision entropy, giving

```math
 D_{kM}\le\ln\!\big(1+B\exp[-c(k-1)/(dQ^2)]\big).
```

The sum of these bounds over $`k\ge1`$ is $`O(dQ^2\ln^2(2B))`$, by splitting at $`1+(dQ^2/c)\ln(2B)`$ and summing the remaining exponential tail. Monotonicity gives (2).

## Every eligible multiplier with small short entropy

Set $`n=\lceil\log_2p\rceil`$, $`a=\lfloor\log_2 n\rfloor`$ and $`s=H_a/(a\ln2)`$. Suppose $`\mathop{\mathrm{ord}}_p(x)\ge n`$. At every sufficiently large prime with sufficiently small $`s`$, there is a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$, of degree $`d\le a`$ and logarithmic Mahler measure $`0<H\ll s`$. The short resultant argument recovers its entire width-$`a`$ binary partition from $`x`$. Its native entropy rate $`h`$ is at most $`s\ln2`$, and the absolute entropy-height lower bound implies $`H\ll s`$. [Short-prefix lifting](where-the-primitive-return-span-mass-goes-at-reducing-primes.md#a-finite-second-moment-test-near-equality) · [Entropy-height bounds, Theorem 5](https://arxiv.org/pdf/1510.04043#page=3)

Write $`T=(\ln p)/H`$, and set

```math
 m=\left\lfloor\frac{\ln p-d\ln(2T)}H\right\rfloor,\qquad
 \eta=C e^{-c/H}+\frac{d\ln(2T)+H}{\ln p},
 \quad c=\pi^2\ln(2)/8 .
```

Here $`C`$ is an absolute constant chosen from the native maximum-atom estimate. Uniformly over these marks $`m\sim T`$ as $`p\to\infty`$. To control the rounding term even when $`H`$ varies, the degree-$`d`$ monic integer polynomials with roots $`(\sigma\alpha)^j`$ over the $`d`$ embeddings have measures $`e^{jH}`$. For $`1\le j\le 1/H`$ they are all distinct, have coefficients bounded by $`\exp(1)2^d`$, and therefore number at most $`\exp(O(d^2))`$. This gives $`\ln(1/H)=O(1+d^2)`$ and $`d\ln(2T)=O((\ln\ln p)^3)`$.

At length $`m`$ every nonzero native ternary difference has absolute norm at most $`m^d e^{(m-1)H}<p`$. The entire partition and every shorter partition thus agree with their native versions. Native entropy increments decrease to $`h`$, so

```math
 m\Pr(L\ge m)=m(H_m-H_{m-1})/\ln2\ \ge\ (1-\eta)\mu .
```

Here the native fair-digit maximum atom at every width $`j`$ is at most $`\exp[-jH(1-Ce^{-c/H})]`$, giving both $`h\ge H(1-Ce^{-c/H})`$ and

```math
                    1\le B\le p^{\eta} .                                  \tag{4}
```

The native bound holds uniformly in degree for sufficiently small $`H`$. [Native maximum-atom bound, equation (5)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

Thus, even at an individual reducing prime, $`\mathbb E[L;L<m]+\mathbb E(L-m)_+\le\eta\mu`$. For any $`r\ge1`$ and $`K\ge1`$ this gives

```math
 1-\eta\ \le\ \frac{\mathbb E\min(L,Km)^r}{\mu m^{r-1}}
          \ \le\ 1+rK^{r-1}\eta .                                      \tag{5}
```

For the lower bound keep the contribution $`m^r\Pr(L\ge m)`$. At cutoff $`m`$ the upper bound is $`m^{r-1}\mu`$. Moving the cutoff to $`Km`$ costs at most $`r(Km)^{r-1}\mathbb E(L-m)_+`$. In particular if $`s\to0`$, the size-biased law of $`L/m`$ tends to one in probability along **every** such sequence of prime multipliers. Indeed the size-biased mass below $`m`$ is at most $`\eta`$, and above $`(1+\delta)m`$ it is at most $`(1+\delta)\eta/\delta`$ for any $`\delta>0`$. Formula (5) controls growing cutoffs with $`K^{r-1}\eta\to0`$. The algebraic source may vary with every prime.

The proper box for (2) is automatic here. Use $`i_v=v-1`$ and $`Q=\lceil(2B)^{1/d}\rceil`$. A nonzero difference on this box is a nonzero native polynomial value of degree less than $`d`$. Its absolute norm is at most $`(2Qd)^d e^{(d-1)H}\le 2B(4d)^d e^{dH}`$. This is below $`p`$ by (4) for sufficiently small $`s`$ and sufficiently large $`p`$, uniformly since $`d\le a`$. The difference thus stays nonzero in the field. In (3) take the better of (1) and (2) to obtain

```math
 \frac{W}{m/\mu}\ \le
 \ 1+O\!\left(\eta+\frac{d}{m}
        +\frac{\min(B^2,\ d B^{2/d}\ln^2(2B))}{\ln p}\right).       \tag{6}
```

Since $`\mathbb E L^2/(m\mu)\ge1-\eta`$, this gives the asymptotically sharp second moment $`W\sim\ln2/H`$ if $`\eta\to0`$ and the minimum in (6) is $`o(\ln p)`$.

## Two stronger bounds using binary returns

The coefficient argument also works with independent fair signs on the first $`r`$ shifts, provided their signed sum has largest atom at most $`1/(2B)`$. Multiplying the signed sum by $`h\ne0`$ preserves this cap, so the Parseval bound on its expected squared coefficient is at most $`1/2`$. The centered-phase argument with these signs gives $`\max_{h\ne0}|\widehat\nu_{m+r-1}(h)|^2\le1-c_1/r`$. At the slow marks just considered, choose $`r=\lceil\ln(2B)/(H(1-Ce^{-c/H}))\rceil`$. Here $`r\le m`$ uniformly for small $`s`$ and large $`p`$, by (4) and $`mH\sim\ln p`$. The signed sum equals twice the corresponding fair binary sum plus a fixed translation, so the native atom bound and preservation through $`m`$ give the required cap. Repeating the summation proving (2) bounds the subsequent entropy deficits by $`O((m+r)r\ln^2(2B))`$. This argument uses only the ordinary binary distributions at the two measured widths. [Related amplification using signed shifts](../2026-12-09/when-every-nonzero-frequency-has-large-energy-at-a-slow-binary-multiplier.md#amplifying-one-frequency-by-shifts-within-the-tested-window)

For a sharper bound at all the marks in (4), choose any short ternary return through $`x`$, divide by its lowest power, and normalize the leading sign. Denote the resulting polynomial by $`F`$, and let $`w`$ be its number of nonzero coefficients. One may use a primitive return by splitting a vanishing signed set until a minimal nonempty part remains. Take $`P`$ to be the marked irreducible factor recovered from this return, as in the short lifting proof. For an absolute constant $`C_0`$ there is an integer

```math
 J=a+\left\lceil\frac{\ln p+C_0 a d+1}{H}\right\rceil
 \quad\text{with}\quad
 \max_{h\ne0}|\widehat\nu_J(h)|^2\le e^{-\pi^2/w}.                    \tag{7}
```

The cost in the exponent is the weight of the original signed return, including when its marked factor has multiplicity greater than one. The proof below uses rational linear recurrences; a related carry separation for typical reducing primes appears in the fixed-source cutoff. [Carry separation over prime reductions](../2026-12-09/shannon-time-mixing-at-reductions-of-a-fixed-algebraic-integer.md#counting-equal-carry-patterns-across-primes)

Fix a nonzero frequency $`h`$. Take the centered phases $`t_i=[hx^i]_p/p`$ on $`0\le i<J`$ and let $`E`$ be the forward shift. The entries of $`F(E)t`$ where the polynomial fits are integers because $`F(x)=0`$. A nonzero entry gives $`\sum_{i<J}t_i^2\ge1/w`$ by Cauchy–Schwarz. The elementary bound $`\cos^2(\pi t)\le e^{-\pi^2 t^2}`$ on the centered interval then proves (7). Suppose instead that all entries vanish. Extend $`t`$ in both directions by the recurrence of $`F`$. The leading and constant coefficients are units, so the extension lies in $`p^{-1}\mathbb Z`$ and satisfies $`pt_i\equiv hx^i\bmod p`$ everywhere.

Write $`F=P^k R`$ with $`P\nmid R`$ in $`\mathbb Q[T]`$. Then $`R(x)\ne0`$ for all sufficiently large primes here. Indeed $`|\mathop{\mathrm{Res}}(P,R)|\le\exp(O(a^2))<p`$, using the root product and the bound $`\|A\|_1\le2^a M(F)\le2^a\sqrt a`$ for every monic divisor $`A`$ of $`F`$. Thus $`R(E)t`$ is a nonzero sequence, by reduction after multiplication by $`p`$. Take the greatest $`q<k`$ for which $`z=P(E)^qR(E)t`$ is nonzero. Then $`P(E)z=0`$. The filtering polynomial $`G=P^qR`$ has degree $`g\le a-d`$. If $`q\ge1`$ all $`z_i`$ are integral by reduction. If $`q=0`$, their residues satisfy $`pz_i\equiv hR(x)x^i\bmod p`$.

Write $`P(U)/(U-\alpha)=\sum_{i<d} b_i(\alpha)U^i`$ and $`v_j=\sum_{i<d}b_i(\alpha)z_{j+i}`$. The polynomial identity gives $`v_{j+1}=\alpha v_j`$. The coefficients $`b_i(\alpha)`$ form a rational basis of $`\mathbb Q(\alpha)`$ by triangularity in the powers of $`\alpha`$. The first $`d`$ entries of a nonzero $`P`$-sequence cannot all vanish, so $`v_0\ne0`$. If $`z`$ is integral, $`|N(v_0)|\ge1`$. In the remaining case $`pv_0\in\mathbb Z[\alpha]`$, and its image in $`\mathbb F_p[T]/(P)`$ is annihilated by $`T-x`$. This follows by substituting $`pz_i\equiv h R(x)x^i`$ in the quotient-polynomial identity. Multiplication by $`pv_0`$ modulo $`p`$ therefore has image in the one-dimensional kernel of multiplication by $`T-x`$. Its integral determinant is divisible by $`p^{d-1}`$ by integer row reduction or Smith normal form. Accordingly $`|N(v_0)|\ge1/p`$ in both cases.

At every embedding the sum of the absolute values of the coefficients of $`P(U)/(U-\sigma\alpha)`$ is at most $`2^{d-1}M(P)`$ by its roots. Also $`|z_j|\le\|G\|_1/2`$ whenever its filter fits inside the original centered tape. Consequently $`|\sigma v_j|\le\exp(C_1a)`$ both at $`j=0`$ and at $`j=J-g-d`$. Using $`v_j=\alpha^jv_0`$ and taking the better bound at each embedding gives

```math
          \frac1p\le |N(v_0)|\le\exp(C_1ad-(J-g-d)H).
```

This contradicts the choice of $`J`$ with $`C_0>C_1`$. This proves (7), with no simplicity condition on the marked root in $`F`$.

After the initial block of $`m`$ bits, concatenate $`k`$ blocks of $`J`$ bits. The nonconstant Fourier mass is at most $`(B-1)e^{-k\pi^2/w}`$ by (7). Summing $`\ln(1+(B-1)e^{-k\pi^2/w})`$ over $`k\ge0`$ as in (2), and using $`J/m\to1`$ uniformly, gives the improved full-moment bound

```math
 \frac{W}{m/\mu}
     \le 1+O\!\left(\eta+\frac{w\ln^2(2B)}{\ln p}\right).             \tag{8}
```

In particular $`W\sim\ln2/H`$ at every sequence of these marks for which $`s\to0`$ and $`\ln(2B)=o(\sqrt{\ln p/w})`$. The permitted one-block collision factor can grow far beyond a fixed power of $`\ln p`$. Without any additional collision measurement one still has the all-prime bound

```math
 W\ \ll\ \frac1H\Big[1+a e^{-2c/H}\ln p\Big].
```

Indeed $`w\le a`$, and the additional term $`a(d\ln(2T)+H+1)^2/\ln p`$ coming from (4) tends to zero uniformly. A bound uniform in the possible small marked measures themselves is still missing.

## Summing over all integer carry records

The same window actually distinguishes **every pair of frequencies** by its carry record, which removes the factor $`\ln p`$ in the last estimate. Write $`\mathcal F`$ for any probability distribution on normalized short ternary returns at this mark and put

```math
 A=\sup_{|z|=1}\mathbb E_{F\sim\mathcal F}|F(z)|^2 .
```

All these returns have the same marked factor $`P`$. Indeed the original short resultant argument gives $`P\mid F`$ over the integers for every such return, and a further distinct irreducible factor marked at $`x`$ would contradict the nonzero resultant bound between the two distinct factors. Choose the absolute window constant in (7) large enough for every short return. For each $`F`$ the map from a field frequency $`h`$ to the integer vector $`(F(E)t_i(h))_{0\le i<J-\deg F}`$ is injective. If two records coincide, their difference tape is homogeneous and has entries of absolute value at most one on the original window. Its residue is geometric with nonzero frequency $`h-h'`$. The proof of (7) applies verbatim with this factor of two in the embedding bound, which the absolute window constant absorbs.

Put $`E_h=\sum_{i<J}t_i(h)^2`$, and let $`S_F(h)`$ be the sum of the squared entries of this carry record. Extending the finite tape by zeros, Parseval for finite convolution shows $`\mathbb E_F S_F(h)\le A E_h`$. Only the interior entries of the convolution occur in the record. For each integer $`k\ge1`$, Jensen's inequality and injectivity give the full bound

```math
 \sum_h |\widehat\nu_J(h)|^{2k}
 \ \le\ \sum_h e^{-\pi^2 k E_h}
 \ \le\ \mathbb E_F\sum_h e^{-\pi^2 k S_F(h)/A}
 \ \le\ \left(\sum_{z\in\mathbb Z}e^{-\pi^2 k z^2/A}\right)^J.        \tag{9}
```

This estimate does not multiply by the number of available returns. For $`k\ge A`$ the logarithm of the last quantity is at most $`C J\exp(-c_2 k/A)`$ for absolute constants. Hölder applied to the dilations of the $`k`$ consecutive $`J`$-site blocks bounds their total squared Fourier mass by the left side of (9). Put $`b_0=\ln(2B)`$ and $`U=b_0/\ln p`$. Then $`D_{m+kJ}\le b_0`$ at all $`k`$, and it is also at most $`C J\exp(-c_2k/A)`$ once $`k\ge A`$. Summing the smaller bound on the two sides of $`k\asymp A[1+\ln^+(J/b_0)]`$ proves

```math
 \sum_{j\ge m}D_j\ \ll\ J A b_0[1+\ln^+(J/b_0)].
```

In particular the **full** scaled moment at each such prime satisfies

```math
 1-\eta\ \le\ \frac{W}{m/\mu}
     \ \le\ 1+C_3\left(\eta+A U[1+\ln^+(C_3/(HU))]\right).           \tag{10}
```

Here $`A\ge1`$ by the circle mean-square identity, and $`J/m\to1`$ uniformly as before. A single return gives $`A\le w^2`$. There is a second bound from the ensemble of actually used primitive returns at width $`a`$. On this word of independent fair **signs** the mean in-fiber covariance matrix $`C`$ obeys $`0\preceq C\preceq I`$ and $`\mathop{\mathrm{tr}} C\ge a-2H_a`$. Indeed the squared posterior mean of a fair sign is bounded in expectation by twice its mutual information with the observed sum, and the sum of the individual informations is at most $`H_a`$. The signed sum has the same entropy as the binary sum. The primitive partition of the disagreements of two conditional replicas gives nonnegative coefficients $`q_D`$ on nonempty primitive supports with $`C=\sum_D q_D r_Dr_D^*`$, where $`r_D`$ is the signed coefficient vector of the return. In detail, half the expected outer product of the difference of two sign words equals their mean conditional covariance. Given the partition, the contributions of distinct primitive blocks have independent fair signs, so all cross terms disappear. [Covariance decomposition and primitive returns](primitive-switches-preserve-the-binary-fiber-marginals.md)

Normalize the $`q_D`$ to a probability distribution, and let $`\bar w`$ be the resulting mean support size. Then $`\sum_D q_D=\mathop{\mathrm{tr}}C/\bar w`$. Testing $`C\preceq I`$ on $`(1,z,\ldots,z^{a-1})`$ gives $`\sum_D q_D|F_D(z)|^2\le a`$ on the circle; normalizing each polynomial by a monomial and a sign does not affect its absolute value. We may therefore take

```math
 A\le \min\!\left(w^2,\frac{\bar w}{1-2s\ln2}\right),\qquad \bar w\le a,
                                                                    \tag{11}
```

by choosing the better measure, for any individual short return of weight $`w`$.

Finally $`U\le C e^{-c/H}+O((\ln\ln p)^3/\ln p)`$ by (4). For $`U`$ in this range the increasing function $`u[1+\ln^+(C_3/(Hu))]`$ is subadditive, as follows directly from the decreasing ratio to $`u`$. The contribution of its first input is $`O(e^{-c/H}/H)`$. The second input contributes $`O((\ln\ln p)^5/\ln p)`$ using $`\ln(1/H)=O(1+a^2)`$; multiplying by the bound $`A=O(a)`$ still gives $`o(1)`$ uniformly. Equations (10) and (11) consequently imply

```math
 1-\eta\ \le\ \frac{W}{m/\mu}
 \ \le\ 1+O\!\left(\min(w^2,\bar w)\frac{e^{-c/H}}{H}
             +\frac{(\ln\ln p)^6}{\ln p}\right).                       \tag{12}
```

In particular along any possible sequence with $`s\to0`$ and $`\min(w^2,\bar w)e^{-c/H}=o(H)`$, the full second moment is asymptotic to $`\ln2/H`$ at every prime. Establishing a uniform positive short entropy still requires controlling the possible small measures as the marked factors vary.

## The retained fraction on the original short list

Put $a=\lfloor\log_2 n\rfloor\ge6$ and consider only the first $a$ powers. A primitive signed return is a sum of distinct powers with coefficients in $`\{-1,1\}`$ that vanishes although none of its nonempty proper subsums does. Suppose any two different supports of such returns in these $a$ positions share at most four sites. Then at least $a/75000$ of these positions can be retained with **every subset sum distinct**, at every eligible prime.

To see this, take $b=\lfloor(a-1)/16\rfloor+1$. If the first $b$ sites are dissociated we have at least $a/16$ sites. Otherwise start the endpoint cancellation described below at any primitive return on the $b$ sites. At most four doublings of its span fit within the original $a$ sites and produce a signed return with at most five terms. Its marked factor is nontorsion and gives exactly the same binary partition on all $a$ sites, by the short resultant bound. The individual sparse-factor bound below gives $M\ge 1+31/840000$. Since $(1+31/840000)^{62400}>10$, the every-width dissociation estimate gives a fraction at least $17/(40\cdot31200)>1/75000$. Thus the same selected sites pass the weighted test. [Exact transfer and every-width extraction](decoding-a-binary-power-cube-from-its-real-relation-space.md)

## Positive growth when distinct primitive returns meet in at most four sites

There is an absolute positive bound for this class, independent of degree, prime and number of primitive returns. At every sufficiently large odd prime take $`n=\lceil\log_2p\rceil`$ and any $`x`$ of multiplicative order at least $`n`$. Suppose any two distinct primitive supports among the first $`n`$ positions have at most four positions in common. Set

```math
  M_0=1+31/840000,\qquad c_*=(1-M_0^{-2})^2/2048 .
```

Then the ordinary subset sums satisfy $`\ln|\Sigma_n(x)|\ge c_* n`$. In fact at least $`10^{-14}n`$ of these original positions can be kept simultaneously with **all** their ordinary subset sums distinct. Consequently any sequence of eligible marks with subexponential support must have two distinct primitive returns sharing at least five positions inside the original window.

The combinatorial step is endpoint cancellation. Translate a primitive signed support of arity $`r`$ and span $`D`$ to begin at zero, and attach a copy shifted forward by $`D`$. Orient them oppositely at their single common site. The surviving signed return has $`2r-2`$ sites and polynomial $`(1\pm T^D)F(T)`$, where $`F`$ represents the first return. Partition it into disjoint primitive returns. Each part takes terms from both copies, since each original signing is primitive, and it is distinct from each original support since it omits the common site. Under the intersection bound every part therefore has at most eight sites. If $`r>5`$, one part alone would share $`r-1>4`$ sites with the first copy. Hence there are at least two parts and one has arity at most $`r-1`$. Provided the shifted copies fit in the window, this constructs a primitive return of arity at most $`\min(8,r-1)`$ and span at most $`2D`$. After at most four such doublings one reaches arity at most five.

Put $`m=\lfloor(n-1)/1024\rfloor`$. If the first $`m+1`$ positions have distinct subset sums, their contribution already proves the required support bound. Otherwise choose a primitive return there. The descent gives a normalized signed polynomial $`F`$ with at most five terms, span at most $`16m`$ and $`F(x)=0`$. Take an irreducible monic factor $`P`$ with $`P(x)=0`$ modulo $`p`$, and let $`\alpha`$ be a root of $`P`$ in characteristic zero. It is a unit since $`F`$ has unit end coefficients. If $`\alpha`$ were a root of unity of order $`q`$, choose a minimal vanishing subsum of $`F(\alpha)`$. Mann's theorem shows that the quotient of two powers in this subsum has order dividing $`30`$, the product of the primes at most five. Thus $`q\le30\cdot16m<n`$. But $`P`$ divides $`T^q-1`$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$, a contradiction. [Mann, *On linear relations between roots of unity*](https://doi.org/10.1112/S0025579300005210)

The sparse-factor estimate needed here is individual. For a signed polynomial with at most five terms and exponent width $`N`$, **each** noncyclotomic irreducible factor has degree at least $`N/70`$. The proof bounds its degree by the distance to the third term from either end, divided by $`35`$; one such distance is at least $`N/2`$. Dobrowolski's Lemma 1 gives $`M(P)\ge1+0.31\deg(P)/(5!N)`$. Together these give $`M(P)\ge M_0`$, whatever other noncyclotomic factors occur in the host. The circle mean-square bound also gives $`M(P)\le\sqrt5`$. [Individual degree bound for signed five-term polynomials](../../research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md) · [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

Every modular primitive return $`G`$ in the first $`m+1`$ positions now holds at $`\alpha`$. To prove this, normalize its initial monomial and apply the same cancellation with its translate. Every primitive part of the resulting polynomial has at most eight terms and degree at most $`2m`$. Such a part $`B`$ vanishes at $`\alpha`$ because otherwise its nonzero algebraic norm, divisible by $`p`$, would have logarithm at most

```math
   (\deg P)\ln8+2m\ln M(P)
      \le 16m\ln8+2m\ln\sqrt5 <\ln p .
```

It follows that $`(1\pm\alpha^{\deg G})G(\alpha)=0`$. The factor in parentheses is nonzero since $`\alpha`$ is nontorsion. Splitting arbitrary signed returns into primitive ones proves equality of the **entire** native and modular binary partitions on the $`m+1`$ sites. This argument handles returns with unboundedly many terms on the original prefix.

For the native unit with logarithmic measure $`H`$, the mean absolute posterior sign of the first bit, given a fair word sum at any width, is at least $`1-e^{-2H}`$. The information of that bit is at least $`(1-e^{-2H})^2/2`$ by Pinsker and Jensen. This information is the increment of the native word entropy, so the $`m+1`$-site entropy is at least $`(m+1)(1-M_0^{-2})^2/2`$. Since $`m+1\ge n/1024`$, this proves the claimed exponent. If $`b`$ is the maximum size of a dissociated set of original sites then $`|\Sigma_n(x)|\le\sum_{j\le b}\binom nj`$. For $`b/n\le10^{-14}`$ the log of this sum is at most $`n h_{\rm bin}(10^{-14})<c_*n`$, giving the stated density. [Native first-bit estimate](../../research/lehmer-mahler-measure/reading-the-first-bit-of-a-geometric-subset-sum.md) · [Counting dissociated binary faces](../../research/lehmer-mahler-measure/how-binary-dissociation-controls-the-size-of-every-wider-digit-box.md)

In characteristic zero the same positive conclusion holds in every degree if the intersection hypothesis holds at every width. Indeed choose a primitive return with the least possible arity $`r`$ whenever one exists. Its two-copy return is itself primitive, since $`2r-2<2r`$ cannot accommodate two primitive parts. It shares $`r-1`$ sites with the first copy, so $`r\le5`$ and the same factor and entropy bounds apply. If no return exists the ordinary bits are fully dissociated. In particular the native entropy rate in this class is at least $`(1-M_0^{-2})^2/2`$ nats per bit.
