# How consecutive sumset counts force two Fourier minima apart

Let $`y\ne0`$ in $`\mathbb F_p`$. For positive integers $`j,J`$, let $`K_j^{(J)}`$ count the distinct values of $`\sum_{i<j}c_i y^i`$ with $`c_i\in\{0,\ldots,J\}`$. For the lazy walk on the signed power generators put

```math
 \lambda_j=\min_{a\ne0}\frac1j\sum_{i=0}^{j-1}\sin^2(\pi ay^i/p),
 \qquad U_j=\ln(1/\lambda_j),\qquad Q=\ln p.
```

For every prime, every width $`1\le m\le n`$, and every integer $`J\ge1`$, put $`k=n-m+1`$ and

```math
 \theta=\frac{Q-\ln K_n^{(J)}}{Q-\ln K_n^{(J)}+\ln K_k^{(J)}}.
```

Then the following bound uses only finite cyclic group data:

```math
      \lambda_n\ge \frac{\lambda_m^\theta}{1024 J^2(J+1)^2 n^3}.        \tag{1}
```

In particular at $`m=\lfloor n/2\rfloor`$, any mark with $`K_k^{(1)}\ge p^\epsilon`$ has $`\theta\le1-\epsilon`$, since $`K_k^{(1)}\le K_n^{(1)}`$. This gives a fixed exponent gain at these marks throughout the intermediate range $`\ln n\ll U_n\ll\ln p`$. When $`U_n/\ln n\to\infty`$ the polynomial prefactor is absorbed by replacing the gain with any strictly smaller one. The bound permits $`\theta\to1`$ for marks with small binary support.

## Packing the shifted frequencies

Choose $`a\ne0`$ realizing $`\lambda_n`$, and let $`z_i`$ be the centered representative of $`ay^i/p`$ modulo one for $`0\le i<n`$. Write $`v_h=(z_h,\ldots,z_{h+m-1})`$ for $`0\le h<k`$. Each vector has Euclidean norm at most $`R=\sqrt{n\lambda_n}/2`$ because $`|\sin\pi z|\ge2|z|`$ on the centered interval. Let $`r`$ be the real rank of these columns, so $`1\le r\le\min(k,m)`$.

For every endpoint counted by $`K_k^{(J)}`$ select one coefficient vector $`(c_h)`$ and form $`\sum_h c_hv_h`$. The resulting points all lie in the same rank-$`r`$ ball of radius $`JkR/2`$, by subtracting the common center $`(J/2)\sum_hv_h`$. For two distinct endpoints $`x,x'`$, the coordinates of the difference reduce modulo one to $`a(x-x')y^i/p`$, $`0\le i<m`$. Since $`|\sin\pi z|\le\pi|z|`$, their Euclidean separation is at least $`\sqrt{m\lambda_m}/\pi`$. Comparing volumes of disjoint balls of half that radius yields

```math
 \frac{\ln K_k^{(J)}}r
 \le \frac{U_m-U_n}{2}
       +\ln\!\left[\left(1+\frac{\pi Jk}{2}\right)\sqrt{n/m}\right].  \tag{2}
```

Here $`n\lambda_n\ge m\lambda_m`$ by dropping the final nonnegative summands at the minimizing frequency.

## Counting many characters on the longer sumset

Put $`\ell=n-r+1`$. The $`r`$ columns $`w_h=(z_h,\ldots,z_{h+\ell-1})`$, $`0\le h<r`$, are independent. Indeed a relation would supply a nonzero length-$`r`$ coefficient vector annihilating all shifts of this length across the original tape. Padding its consecutive translates into $`m`$ sites gives $`m-r+1`$ independent row relations on all the $`v_h`$. This would force their rank below $`r`$. This argument includes relations with zero leading or trailing entries, since the translated copies still have distinct first occupied positions.

Take independent uniform integers $`b_h\in[-L,L]`$ with $`L=\lfloor1/(8Jn\sqrt{r\lambda_n})\rfloor`$. Each $`w_h`$ has norm at most $`R`$. By centering and independence, $`\mathbb E\|\sum b_hw_h\|^2\le rL^2R^2`$. At least half the coefficient tuples give norm at most $`\sqrt{2r}LR`$, including when $`L=0`$. Such a tuple determines the frequency $`b=a\sum_{h<r}b_hy^h`$. Its phases on all the endpoints counted by $`K_\ell^{(J)}`$ have representatives of absolute value at most $`J\sqrt\ell\sqrt{2r}LR<1/8`$. Indeed any chosen digit representative gives that scalar product before reduction. Two selected tuples with the same frequency have long vectors differing by an integer in every coordinate. Each coordinate of either vector has magnitude below $`1/8`$, so they are equal. Independence now identifies the tuples.

For the uniform probability measure on these $`K_\ell^{(J)}`$ endpoints, each selected frequency has squared Fourier coefficient at least $`1/2`$, by taking its real part. Parseval gives $`(2L+1)^r\le4p/K_\ell^{(J)}`$. Concatenation gives $`K_n^{(J)}\le(J+1)^{r-1}K_\ell^{(J)}`$. Using $`2L+1\ge1/(8Jn\sqrt{r\lambda_n})`$ yields

```math
      \frac{U_n}{2}\le\frac{Q-\ln K_n^{(J)}}r
                           +\ln\big(32 J(J+1)n\sqrt r\big).             \tag{3}
```

Use (3) with weight $`1-\theta`$ and (2), rearranged to bound $`(U_n-U_m)/2`$, with weight $`\theta`$. The two terms involving $`1/r`$ cancel. Both logarithmic errors are at most $`\ln(32 J(J+1)n^{3/2})`$, proving (1).

## Sharpness on prime reductions

Take a fixed nontorsion algebraic unit of degree $`d`$ with $`0<H=\ln M(\alpha)<\ln2`$. For a root of its polynomial modulo a sufficiently large prime put $`n=\lfloor\log_2p\rfloor`$ and $`m=\lfloor n/2\rfloor`$. With $`J=n`$, one has $`\ln K_j^{(J)}=jH+O_\alpha(\ln n)`$ at $`j=k,n`$. For the upper bound use the embedding box on digits of size $`n`$. For the lower bound, rounding after division by the fixed monic minimal polynomial places all lattice points in a fixed multiple of the power zonotope among the translated digit-box endpoints once $`n`$ is large. This zonotope has volume $`\gg_\alpha e^{jH}`$ from its first and last power bases. Every nonzero native difference has norm at most $`n^{2d}e^{nH}<p`$, so the counts transfer. [Digit-box volume and rounding](../../solved-conjectures/research/lehmer-mahler-measure/the-density-of-very-bad-primes-at-fixed-parameters.md#a-lower-bound-with-its-endpoint-constant)

The fixed-unit estimates for the two diameters and the spectral comparison give $`U_j=2(Q-jH)/d+O_\alpha(\ln n)`$ for $`j=m,n`$. Hence the exponent in (1) differs from the actual ratio $`U_n/U_m`$ by $`O_\alpha(\ln n/n)`$. For a fixed Salem source below the plastic number the ordinary binary choice $`J=1`$ already gives this accuracy because its logarithmic support is $`jH+(d-2)\ln j+O_\alpha(1)`$. Positive-density sets of these reducing primes have root order above $`p^{1/3}`$. [Two-diameter and spectral estimates](how-much-one-dilation-must-shorten-the-diameter-of-a-prime-cycle.md) · [Ordinary Salem count](../../solved-conjectures/research/lehmer-mahler-measure/how-many-binary-subset-sums-does-a-small-salem-number-have.md)

## When there is no fixed gain between the halves

At the natural width $`n=\lfloor\log_2 p\rfloor`$, let $`m=\lfloor n/2\rfloor`$. Consider a sequence with $`U_n/\ln n\to\infty`$ and $`U_n/U_m\to1`$. For every choice of integers $`J\ge1`$ with $`2\ln J/U_n\to\gamma\in[0,1]`$ one has, uniformly in $`m\le j\le n`$,

```math
                         \frac{\ln K_j^{(J)}}{Q}\longrightarrow\gamma. \tag{4}
```

For $`\gamma>1`$ the whole field is covered at every such width eventually. Throughout $`0\le\gamma\le1`$ the additive doubling ratios are $`p^{o(1)}`$, by applying (4) at $`J`$ and $`2J`$. The following proof takes place entirely in the finite cyclic group.

Write $`D_m`$ for the diameter with the $`m`$ signed power generators. The Chebyshev diameter bound gives $`\ln(2D_m)\le U_m/2+O(\ln n)`$. Digits from zero through $`2D_m`$ cover the field, by translating the digit box containing all signed paths of length at most $`D_m`$. Use this height in (2). Together with (3) at $`J=1`$ this gives $`r=(2+o(1))Q/U_n`$, in particular $`r=o(n)`$. Now (2) shows $`K_k^{(J)}\le p^{\gamma+o(1)}`$. For $`0<\gamma<1`$ split each digit up to $`2D_m`$ in radix $`J+1`$. Its upper digit is at most $`J'=\max(1,\lceil(2D_m+1)/(J+1)\rceil)`$, with $`2\ln J'/U_n\le1-\gamma+o(1)`$. By (2), $`K_m^{(J)} K_m^{(J')}\ge p`$ thus gives $`K_m^{(J)}\ge p^{\gamma-o(1)}`$.

The estimate $`(2L+1)^r\le4p/K_\ell^{(J)}`$ before truncation in (3), with $`\ell=n-r+1`$, gives $`K_\ell^{(cJ)}\le p^{\gamma+o(1)}`$ for every fixed positive integer $`c`$. Split the full digit box into its first $`r-1`$ sites, its middle, and its last $`r-1`$ sites. Write $`A,X,C`$ for the respective sets of sums. The middle contains at least $`m`$ consecutive sites for large $`n`$, so $`|X|\ge p^{\gamma-o(1)}`$. Both $`A+X`$ and $`X+C`$ have size $`K_\ell^{(J)}`$ by scaling. A maximal family of disjoint translates of $`X`$ by elements of $`A`$ has size at most $`|A+X|/|X|=p^{o(1)}`$. Maximality covers $`A`$ by this many translates of $`X-X`$, and the same proof covers $`C`$. Hence $`A+X+C`$ is covered by $`p^{o(1)}`$ translates of $`3X-2X`$. Central symmetry makes this last set a translate of $`5X`$, of size at most $`K_\ell^{(5J)}\le p^{\gamma+o(1)}`$. This proves (4) for intermediate $`\gamma`$; the endpoints follow by monotonicity using fixed interior parameters. The exact saturation for $`\gamma>1`$ follows from $`J\ge2D_m`$ eventually. [Spectral diameter comparison](how-much-one-dilation-must-shorten-the-diameter-of-a-prime-cycle.md#the-same-optimal-exponent-for-the-first-laplacian-eigenvalue)

## Excess representations in a covering sum

Let $`R`$ be the smallest digit cap for which the first $`n`$ powers of $`y`$ cover $`\mathbb F_p`$. Set $`q=\lceil\sqrt{R+1}\rceil`$ and let $`A`$ be the set of values with digits from zero through $`q-1`$ on the same powers. Every covered digit can be split into two base-$`q`$ digits. Consequently $`A+q\cdot A=\mathbb F_p`$, where $`q\cdot A`$ is the scalar dilate. In particular $`|A|\ge\sqrt p`$. Lehmer's conjecture is equivalent to the following quantitative strengthening:

> There are constants $`a,c>0`$ such that for every sufficiently large prime and every $`y`$ of order greater than $`p^{1/3}`$ with $`R>n^a`$, one has $`|A|\ge p^{1/2+c}`$.

Here is the growing-degree estimate underlying this formulation. At a fixed $`0<\gamma<1`$, take $`J=\lfloor e^{\gamma U_n/2}\rfloor`$. At every sufficiently large eligible prime with $`U_n>C_\gamma\ln n`$ there is a marked nontorsion unit of degree $`d\ll Q/U_n`$ and log measure $`H<\ln2`$ such that, uniformly for $`d\le j\le n`$,

```math
             \ln K_j^{(J)}=\gamma Q+(j-\gamma n)H+O(d\ln n).            \tag{5}
```

Indeed the one-width diameter inverse and the elementary packing inequality give $`d\ln D_n=Q-nH+O(d\ln n)`$ at this unit. The spectral comparison gives $`2\ln D_n=U_n+O(\ln n)`$. In particular $`d\ln(Jn)+nH<Q`$ for a sufficiently large $`C_\gamma`$, so every digit partition through width $`n`$ transfers by the norm bound. [One-width inverse and packing, (4)–(5)](how-much-one-dilation-must-shorten-the-diameter-of-a-prime-cycle.md#a-finite-inequality-at-every-large-diameter-multiplier)

At the unit itself the upper box bound gives $`\ln K_j^{(J)}\le jH+d\ln J+O(d\ln n)`$. For the reverse direction, the short annihilator and low-coefficient remainder argument, before the doubling estimate is applied, gives an integer $`B\ll d\ln(2d)`$ with $`\ln K_j^{(B)}\ge jH-O(d\ln(2d))`$ at every $`j\ge d`$. Indeed the argument covers the lattice centers meeting the continuous power zonotope by $`\exp(O(d\ln(2d)))`$ translates of a digit box of this height, and the lower radial volume is at least $`\exp(jH-O(d\ln(2d)))`$. The measure cap here is absolute. Put $`s=\lfloor(J+1)/(B+1)\rfloor`$, which is at least one for the chosen threshold. Multiply this small-digit set by $`s`$, and add arbitrary digits from zero through $`s-1`$ on the first $`d`$ powers. They are an integral power basis, so their reductions modulo $`s\mathbb Z[\alpha]`$ are all distinct. This construction gives exactly $`s^d K_j^{(B)}`$ values with digit cap $`J`$, yielding $`\ln K_j^{(J)}\ge jH+d\ln J-O(d\ln n)`$. Substitution of $`dU_n/2=Q-nH+O(d\ln n)`$ proves (5). [Short annihilator, lattice remainder and radial volume](what-a-small-fourth-power-loss-forces-on-the-conjugate-moduli.md#annihilating-the-digit-error-outside-a-short-initial-segment)

The inequalities $`R\le2D_n`$ and $`D_n\le nR`$ give $`\ln(q-1)=U_n/4+O(\ln n)`$ above the polynomial threshold. The proof of (5) absorbs this change of $`O(\ln n)`$ in the logarithmic digit height, with its transfer margin preserved by increasing the threshold. It follows that

```math
               \ln(|A|^2/p)=nH+O(d\ln n).                               \tag{6}
```

The quantity on the left is the logarithm of the mean number of representations of a residue as $`a_0+q a_1`$ by ordered pairs in $`A^2`$. Under Lehmer take $`a`$ sufficiently large that the uniform error is smaller than half the putative positive measure gap times $`n`$, using $`d\ll Q/\ln R`$. This proves the asserted excess above $`\sqrt p`$. Conversely under failure choose a fixed unit with $`H>0`$ sufficiently small. On the positive-density set of its high-order split reductions, $`\ln R=(Q-nH)/d+O_\alpha(\ln n)`$ by the fixed-unit diameter estimates. The same native count gives $`\ln(|A|^2/p)=nH+O_\alpha(\ln n)`$ there. Taking $`H<2c\ln2`$ contradicts the proposed exponent for every fixed $`a`$. Thus uniform excess multiplicity in this finite covering problem remains precisely the missing bound. [Fixed-unit diameters and split primes](how-much-one-dilation-must-shorten-the-diameter-of-a-prime-cycle.md#the-optimal-contraction-exponent)

More precisely the supremum of admissible $`c`$, including zero, equals $`H_*/(2\ln2)`$, where $`H_*`$ is the infimum of the positive log measures of nontorsion units. For each $`c`$ strictly below this value the error allowed by $`R>n^a`$ can be made small enough by choosing $`a`$. Each $`c`$ strictly above it is excluded by the same fixed-unit examples.

There is also a lower bound that keeps the neutral conjugates. Put $`S=\sum_\sigma\ln(1+|\sigma\alpha|+\cdots+|\sigma\alpha|^{n-1})`$, and let $`u`$ count the unit-modulus conjugates with multiplicity. The native embedding box at digit cap $`R`$ gives $`Q\le d\ln(C(R+1))+S`$ because its modular image covers the field. At the injective cap $`q-1`$, keep the full radial volume in the small-digit starting bound in the proof of (5). Coset amplification gives $`\ln |A|\ge d\ln q+S-O(d\ln(2d))`$. Since $`q^2\ge R+1`$, we obtain

```math
        \ln(|A|^2/p)\ge S-O(d\ln(2d))
                       \ge (n-1)H+u\ln n-O(d\ln(2d)).                  \tag{7}
```

## Representation counts at individual residues

Write $`A_J`$ for the set at digit cap $`J`$ on all $`n`$ sites, $`Y=\sum_{i<n}y^i`$, and $`r_J(x)=|\{(a,b)\in A_J^2:a+qb=x\}|`$. For every integer $`L\ge1`$, at every residue one has

```math
                    r_{(L+1)q-1}(x)\ge |A_L|.                           \tag{8}
```

Indeed write $`x-qLY=a+qb`$ at cap $`q-1`$. For every $`v\in A_L`$ the pair $`(a+qv,b+LY-v)`$ represents $`x`$ and meets the indicated cap. Its second component distinguishes the choices. At $`L=1`$ this gives at least the original binary support size at every target.

At the eligible marks above a sufficiently large polynomial threshold $`R>n^a`$, for $`L\le n^C`$ each of these fibers also satisfies

```math
                  \ln r_{(L+1)q-1}(x)\le nH+O_C(d\ln n).                \tag{9}
```

Choose a native lift of every endpoint in $`A_J`$, with $`J=(L+1)q-1`$. For a representing pair let $`w`$ be its native sum with multiplier $`q`$. Distinct $`w`$ above the same $`x`$ have differences of absolute norm at least $`p`$. Scale each embedding by $`\max(1,|\sigma\alpha|)^{-(n-1)}`$. The scaled $`w`$ have radius at most $`nJ(q+1)`$ in the maximum modulus norm and are mutually separated by $`(p/e^{(n-1)H})^{1/d}`$. Packing disjoint balls of half this radius of separation gives at most

```math
       \left(1+2nJ(q+1)(e^{(n-1)H}/p)^{1/d}\right)^d=n^{O_C(d)}
```

possible sums, using $`d\ln R=Q-nH+O(d\ln n)`$. For fixed $`w`$ the native first component lies in a single coset modulo $`q\mathbb Z[\alpha]`$. Differences have absolute norm at least $`q^d`$. The same packing bound gives at most $`(1+2nJ e^{(n-1)H/d}/q)^d\le\exp(nH+O_C(d\ln n))`$ possibilities. These determine the second component. This upper bound applies to every smaller cap as well. In (8), $`L=n^2`$ gives $`\ln r_{(n^2+1)q-1}(x)=nH+O(d\ln n)`$ for every $`x`$, by the native small-digit bound and full transfer at $`n^2`$.

At the **original cap** $`q-1`$, fix $`K>0`$. For $`R>n^{a_K}`$ with $`a_K`$ sufficiently large, one has

```math
               \ln r_{q-1}(x)=nH+O_K(d\ln n)
          \quad\text{on at least } (1-O(n^{-K-1}))p\text{ residues}.     \tag{10}
```

The proof uses a finite-group counting argument. Put $`h=\lfloor q/n^{K+2}\rfloor`$ and $`B=A_h`$. Some fiber of $`B+q\cdot B`$ has at least $`|B|^2/p`$ ordered pairs. Fix one pair in it. The differences $`t`$ of second components from this pair are distinct and both $`t`$ and $`qt`$ belong to $`B-B`$. Thus every target $`x=a+qb`$ representable with all $`2n`$ digits in $`[h,q-1-h]`$ has at least $`|B|^2/p`$ representations at cap $`q-1`$, by taking $`(a+qt,b-t)`$.

For any fixed set $`E`$ and step $`v`$, $`|E+[0,s-1]v|`$ is concave as a function of integer $`s\ge0`$, using the empty interval at zero. Subtracting $`v`$ injects each new layer into the preceding layer. Truncating one of the $`2n`$ digit intervals from length $`q`$ to length $`q-2h`$ retains at least the fraction $`1-2h/q`$. Applying this at every site to the full covering sum leaves at least $`(1-2h/q)^{2n}p\ge(1-4n^{-K-1})p`$ targets using only the interior digits. At the measured marks, $`\ln h=\ln q+O_K(\ln n)`$ and $`h`$ exceeds the polynomial height required for coset amplification. The proof of (5) gives $`\ln|B|=nH+d\ln q+O_K(d\ln n)`$. Combining $`2d\ln q=Q-nH+O(d\ln n)`$ with (9) proves (10).

An enlargement by only $`2h`$ gives the same bound at **every** target. Translate the full radix cover by $`h(1+q)Y`$, so a representative at each target now has all its digits in $`[h,h+q-1]`$. The same translations $`(qt,-t)`$ give distinct representations at cap $`q-1+2h`$. Thus $`\ln r_{q-1+2h}(x)=nH+O_K(d\ln n)`$ for every $`x`$, with a relative cap increase $`O(n^{-K-2})`$. Along any sequence with $`\ln R/\ln n\to\infty`$ these estimates apply for each fixed $`K`$.
