# How much of the quadratic trace cube fits in a negative Salem base?

Fix a Salem number $`1<\beta<\sqrt2`$, let $`K=\mathbb Q(\beta)`$, $`O=\mathbb Z[\beta]`$, $`d=[K:\mathbb Q]`$, and put $`x=-\beta`$ and $`y=x^2-2`$. Define $`A_n(x)=\{\sum_{i=1}^n e_i x^i:e_i\in\{0,1\}\}`$ and $`S_m(y)=\{\sum_{j=0}^{m-1} b_j y^j:b_j\in\{0,1\}\}`$. The original window excludes its constant site so that representing the integer two is a substantive condition. Write

```math
 M_K(y)=\prod_{\sigma:K\hookrightarrow\mathbb C}\max(1,|\sigma y|),
 \qquad B=\max_{|\sigma\beta|=1}|\sigma y| .
```

The maximum $`m`$ for which $`t+sS_m(y)\subset A_n(x)`$ for some $`t,s\in K`$ with $`s\ne0`$ satisfies

```math
 m=\frac{n\ln\beta+(d-2)\ln n}{\ln M_K(y)}+O_\beta(1).             \tag{1}
```

One may require $`t=0`$ in (1). More precisely, for **every** $`n\ge1`$ and reducing prime $`p>8^d\beta^n n^{d-2}`$, the modular maximum with arbitrary $`t,s\in\mathbb F_p`$, $`s\ne0`$, equals the native maximum at that same width $`n`$. The maxima also agree when both translations are fixed to zero. This applies at all sufficiently large reducing primes with $`n=\lfloor\log_2 p\rfloor`$. If the native scale is restricted to $`s=x^q`$ with integral $`q`$, the maximum instead equals $`(\ln n)/\ln B+O_\beta(1)`$. The latter estimate holds at the same primes for $`|q|\le n`$. These are statements about containment of sets of values. The representing bits may depend on the whole transformed word. Replacing $`A_n(x)`$ by the conventional $`S_n(x)`$ preserves (1) since $`A_n(x)=x S_n(x)`$.

## Which order points have an unsigned representation?

Write $`u_+,u_-`$ for an order point at $`\beta,\beta^{-1}`$, and $`u_z`$ for its conjugate at a unit-circle root $`z`$. Then

```math
 t\in\bigcup_{n\ge1} A_n(-\beta)
 \quad\Longleftrightarrow\quad
 -\frac{\beta}{\beta^2-1}< t_- <\frac1{\beta^2-1}
 \qquad(t\in O).                                                     \tag{2}
```

The strict inequalities are necessary by summing the odd and even powers at $`-\beta^{-1}`$. To prove sufficiency, complement the odd bits. For $`U_n=\sum_{1\le i\le n,\ i\ \mathrm{odd}}\beta^i`$ this gives the exact equality $`A_n(-\beta)+U_n=A_n(\beta)`$. The order at both bases is $`O`$. In particular $`\mathbb Z[\beta^2]+\beta\mathbb Z[\beta^2]=O`$ by separating the even and odd terms of an integer polynomial, so the sum has index one. In fact $`\mathbb Q(\beta^2)=K`$, since a proper quadratic extension would give the conjugate $`-\beta`$, which lies outside the unit circle alongside $`\beta`$. The argument with $`U_n`$ takes place in the original order. The contracting projection of $`O`$ is dense since it contains $`\mathbb Z+\beta^{-1}\mathbb Z`$, though no correction chosen from this dense group is required for (2).

The positive-base interior theorem applies to this fixed Salem number below $`\sqrt2`$. On $`[1,n]`$, divide the expanding coordinate by $`\beta^n`$ and the contracting coordinate by $`\beta^{-1}`$. Given any compact subinterval of $`(0,L_\beta)`$, $`L_\beta=(1-\beta^{-1})^{-1}`$, every order point having both normalized real coordinates in that subinterval and bounded neutral coordinates belongs to $`A_n(\beta)`$ for all sufficiently large $`n`$. Its proof also gives neutral radius $`c_\beta n`$ for a sufficiently small positive constant depending on the chosen compact subinterval. Indeed, shifting to the centered interval rotates the neutral coordinates. The two wings in the interior argument have lengths bounded independently of $`n`$ and hence bounded neutral cost. The symmetric central box admits neutral radius $`c'_\beta(n/2-O_\beta(1))`$. Shrinking the coefficient gives the claimed simultaneous linear radius. [Positive-base interior theorem and two-wing proof](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places) · [Underlying native box](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md)

At the expanding place $`U_n/\beta^n`$ tends along the two parities to $`1/(1-\beta^{-2})`$ or $`\beta^{-1}/(1-\beta^{-2})`$, both strictly inside $`(0,L_\beta)`$. The normalized contracting coordinate of $`t+U_n`$ tends to $`\beta(t_-+\beta/(\beta^2-1))`$. This lies in $`(0,L_\beta)`$ precisely under (2). Each neutral $`U_{n,z}`$ is bounded independently of $`n`$ because $`z^2\ne1`$. The positive-base theorem now gives (2). Taking fixed compact neighborhoods of these limits at $`t=0`$ also proves that some $`\epsilon=\epsilon_\beta>0`$ works in the following uniform statement for all sufficiently large $`n`$:

```math
 |t_+|\le\epsilon\beta^n,\qquad |t_-|\le\epsilon,\qquad
 \max_z |t_z|\le\epsilon n
 \quad\Longrightarrow\quad t\in A_n(-\beta)\quad(t\in O).           \tag{3}
```

The degree and constants in these assertions can depend on $`\beta`$.

## A linear window for arbitrary nonzero scales

Put $`a=2-\beta^{-2}>1`$ and $`b_z=|z^2-2|>1`$ at each neutral place. The strict inequality follows from $`|2-z^2|^2=5-4\mathrm{Re}(z^2)`$ and $`z^2\ne1`$. We have $`|y_+|=2-\beta^2<1`$, $`|y_-|=a`$, and $`M_K(y)=a\prod_z b_z`$, with both conjugates in every pair counted. For every binary word $`F`$ of width $`m`$, geometric summation yields

```math
 |F(y_+)|\ll_\beta1,\qquad |F(y_-)|\ll_\beta a^m,\qquad
 |F(y_z)|\ll_\beta b_z^m.                                            \tag{4}
```

For an upper bound, $`0,1\in S_m(y)`$ when $`m\ge1`$, hence $`s`$ is the difference of two original order points. In the expanding place that difference is $`O_\beta(\beta^n)`$. The difference $`sy^{m-1}`$ of two endpoints is bounded by $`O_\beta(1)`$ at the contracting place and by $`n`$ at each neutral place. Since $`s`$ is a nonzero algebraic integer, taking the norm gives

```math
 1\le|N_{K/\mathbb Q}s|\ll_\beta
            \beta^n n^{d-2}M_K(y)^{-(m-1)}.                          \tag{5}
```

For the lower bound take the origin-centered product of intervals and complex discs cut out by

```math
 |s_+|\le c\beta^n,\qquad |s_-|\le ca^{-m},\qquad
                    |s_z|\le cn b_z^{-m}.                            \tag{6}
```

Use one complex disc per conjugate pair. Its real volume is a fixed positive multiple of $`c^d\beta^n n^{d-2}/M_K(y)^m`$. The image of $`O`$ under the embeddings is a full lattice of fixed covolume. For sufficiently large volume Minkowski's convex body theorem gives a nonzero $`s\in O`$. Choose $`c`$ first so that (4) and (6) put every $`sF(y)`$ in (3). This proves (1) with zero translation.

For $`s=x^q`$ every neutral $`|s_z|=1`$, so $`B^{m-1}\le n`$ even for an arbitrary translation. Conversely take $`q=\lfloor n/2\rfloor`$. The real bounds in (3) follow from (4) for $`m=O_\beta(\ln n)`$. The neutral bounds follow for $`m\le(\ln n)/\ln B-C_\beta`$. This proves the stated logarithmic window.

## Lifting an arbitrary affine placement at a prime

Write $`V_n=\beta^n n^{d-2}`$ and $`\Delta=A_n(x)-A_n(x)`$. Fix any ring map $`O\to\mathbb F_p`$. Every element of its kernel has norm divisible by $`p`$ since the kernel has index $`p`$. At each place a difference $`D\in\Delta`$ has absolute value at most the corresponding radius

```math
 R_+=\sum_{i=1}^n\beta^i,\qquad R_-=\sum_{i=1}^n\beta^{-i},\qquad
                         R_z=n.
```

The real radii satisfy $`R_+R_-\le\beta^n\beta/(\beta-1)^2`$. The nonzero integer norm of $`1-\beta`$ gives $`\beta/(\beta-1)^2\le 2^{d-2}`$ since $`|1-z|\le2`$ at every neutral place. For $`D,D'\in\Delta`$, each coordinate of $`D-D'`$ is bounded by twice its radius. Each coordinate of $`D-yD'`$ is bounded by four times its radius since $`|\sigma y|\le3`$. Thus both absolute norms are bounded by $`4^d 2^{d-2}V_n<8^d V_n`$.

Assume $`p>8^d V_n`$. The difference set $`\Delta`$ reduces injectively, as does $`A_n(x)\subset\Delta`$. For a modular placement of an $`m`$-word cube with translation $`t`$ and scale $`s\ne0`$, lift the image of each binary vertex to its unique original value in $`A_n(x)`$. Different bit strings with the same modular image receive the same lift. Every oriented edge in direction $`j`$, from bit zero to bit one, has a lifted difference belonging to $`\Delta`$ and reducing to $`sy^j`$. Injectivity of $`\Delta`$ forces all these differences to be a single $`D_j`$, independent of the other bits. For $`0\le j<m-1`$ the element $`D_{j+1}-yD_j`$ reduces to zero, and its norm bound above gives $`D_{j+1}=yD_j`$ in $`O`$. Summing the edges from the zero vertex gives the native placements

```math
 B_0+D_0 F(y)\in A_n(x)
 \qquad\text{for every binary word }F\text{ of width }m.
```

Here $`B_0`$ lifts $`t`$ and $`D_0`$ reduces to $`s\ne0`$. If $`t=0`$, then $`B_0=0`$ by uniqueness. Conversely any native placement at $`m\ge1`$ has scale in $`\Delta\setminus\{0\}`$, which stays nonzero on reduction. This proves equivalence of the native and modular placements at **every transformed width** $`m`$ and thus exact equality of their maxima at the given $`n`$. A coincident pair of transformed endpoints presents no extra condition because vertices lift by their modular value.

For prescribed power scales $`s=x^q\bmod p`$ with $`1\le q\le n`$, the native $`x^q`$ already belongs to $`\Delta`$, so $`D_0=x^q`$. For $`q=0`$, $`1`$ is at most twice each embedding radius since $`n\ge1`$ and $`R_-\ge\beta^{-1}>1/2`$. The same norm test applied to $`D_0-1`$ therefore identifies the native scale. For $`-n\le q<0`$, the absolute norm of $`D_0-x^q`$ is $`O_\beta(\beta^{2n} n^{d-2})`$, since $`|x_+^q|\le1`$, $`|x_-^q|\le\beta^n`$ and $`|x_z^q|=1`$. This is below $`p`$ when $`n=\lfloor\log_2p\rfloor`$ and $`p`$ is sufficiently large, because $`\beta^2<2`$. At those binary widths the power-scale maxima also agree exactly for $`|q|\le n`$.

## Returns with the original scale and origin

Since $`y_-=-a`$, criterion (2) gives a fixed-power test. The value $`y^j`$ belongs to some $`A_n(-\beta)`$ if and only if

```math
 a^j<\frac1{\beta^2-1}\quad(j\ \mathrm{even}),\qquad
 a^j<\frac{\beta}{\beta^2-1}\quad(j\ \mathrm{odd}).                 \tag{7}
```

Similarly the entire $`S_m(y)`$ belongs to some common finite original window exactly when

```math
 \frac{a^{2\lceil m/2\rceil}-1}{a^2-1}<\frac1{\beta^2-1},\qquad
 a\frac{a^{2\lfloor m/2\rfloor}-1}{a^2-1}<\frac{\beta}{\beta^2-1}.  \tag{8}
```

Indeed, the even-only and odd-only words attain the two extreme contracting values. Once all the finitely many endpoints pass (2), the maximum of their individual representing widths works. Along any sequence of Salem numbers tending to one, the largest admissible $`m`$ in (8) is asymptotic to $`\ln3/(2(\beta-1))`$. This follows from $`a=1+2(\beta-1)+O((\beta-1)^2)`$ and $`(a^2-1)/(\beta^2-1)\to2`$. The integer two belongs to some $`A_n(-\beta)`$ if and only if $`\beta<\sqrt{3/2}`$.

For full cubes with unit scale and zero translation, the edge argument gives exact equivalence at the same original width $`n`$ whenever $`p>8^d V_n`$. For the isolated powers in (7), take $`n=\lfloor\log_2p\rfloor`$ and fix $`c_\beta>0`$ with $`\ln\beta+c_\beta\ln M_K(y)<\ln2`$. Then (7) survives simultaneously for every $`j\le c_\beta n`$ at every sufficiently large reducing prime. Indeed $`B-y^j`$ for $`B\in A_n(x)`$ has absolute norm $`O_\beta(n^d\beta^n M_K(y)^j)<p`$, so a modular representation lifts. At this fixed source only finitely many $`j`$ pass (7), and then their fixed representing widths fit once $`p`$ is sufficiently large.

## Lehmer's degree-ten example

Let $`\tau`$ be the Salem root of $`P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$. For $`x=-\tau`$ the integer two is represented on exactly the following positive sites in one certificate,

```math
                 2,\ 4,\ 6,\ 10,\ 12,\ 14,\ 15,\ 16,\ 17,\ 18,\ 19,\ 24,\ 25 .
```

Division of the sum of these monomials minus two by $`P(-T)`$ has zero remainder. Rational isolation $`147/125<\tau<1177/1000`$ proves that exactly $`j=0,1,2,3`$ pass (7), whereas $`1+y^2`$ fails (2). For example with $`a=2-\tau^{-2}`$, $`U=1/(\tau^2-1)`$ and $`V=\tau/(\tau^2-1)`$, the rational endpoint comparisons give $`a^2<U`$, $`a^3<V`$, $`a^4>U`$, $`a^5>V`$, $`1+a^2>U`$. Here $`a`$ increases with $`\tau`$, and $`U,V`$ decrease. Thus the unscaled whole-cube window has maximum $`m=2`$, even with arbitrarily many original sites.

At this source $`\mathrm{Res}(P,T^2-2)=423`$, so $`M_K(y)=423/(2-\tau^2)=686.28\ldots`$ and the linear coefficient in (1) is $`0.0248584\ldots`$. The ordinary original support, by comparison, has $`\ln|A_n(-\tau)|=n\ln\tau+O_\tau(\ln n)`$. This follows at once from the positive-base count and odd-bit complementation. The original word differences have norm $`\ll_\tau n^{d-2}\tau^n<p`$, so the same growth holds at all large reducing primes. [Native support count for fixed Salem sources](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md)

The transformed support can simultaneously be nearly full. At $`\tau`$, the norm $`423`$ shows that $`y`$ is a nonunit. Thus every two different binary words have different native values, since a nontrivial signed difference may be stripped to a monic unit polynomial. For a fair random nonzero word difference $`W`$ on the dyad $`2^n\le p<2^{n+1}`$, the integer $`|N(W(y))|`$ is at most $`n^d M_K(y)^n`$ and has $`O_\tau(1)`$ dyadic prime divisors. Summing over words with their probabilities, and bounding the worst modular root at each prime by the event that this norm is divisible by that prime, gives total additional collision probability $`O_\tau(1)`$ across the dyad. By Markov's inequality, for every increasing $`\omega(p)\to\infty`$ and a set of primes of relative density one, all reducing roots satisfy $`K_2(y)\gg_\tau p/(\omega(p)\ln p)`$, where $`K_2`$ is inverse fair-word collision probability. The diagonal probability is $`2^{-n}`$. The reducing primes have positive density by Chebotarev applied to the splitting field. Thus this near-full transformed count, the explicit representation of two and the affine width in (1) occur together on a positive-density set. At all fixed Salem sources below $`\sqrt2`$ the previously proved trace estimate also gives $`K_2(y)=p^{1-o(1)}`$ at density-one primes admitting reduction, using the small original support. [General quadratic trace estimate](when-a-small-quadratic-trace-forces-nearly-all-original-binary-sums.md)

In fact, for any sequence of distinct Salem numbers in $`(1,\sqrt2)`$ the ratio $`d^{-1}\ln M_K(y)`$ tends to $`\ln2`$. Their degrees tend to infinity by bounded measure and Northcott finiteness and their absolute heights $`(\ln\beta)/d`$ tend to zero. Apply Bilu's equidistribution theorem to the continuous test function $`\ln^+|z^2-2|`$ on the common compact disk containing the conjugates, extending the value at the zeros by zero. The circle mean equals $`\ln2`$ by Jensen's formula. Thus the precise fraction of the original width available to an affine copy is asymptotic to $`(\ln\beta)/(d\ln2)`$ in the leading coefficient of (1). The $`O_\beta(1)`$ in (1) concerns the limit of large windows at each fixed source. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

## Allowing Freiman isomorphisms of a fixed order

For $`1\le k\le422`$ at $`\beta=\tau`$, let $`m_k(n)`$ be the largest width such that $`S_m(y)`$ has a Freiman $`k`$-isomorphic copy inside $`A_n(-\tau)`$. This means an injective map under which two sums of $`k`$ elements, with repetitions allowed, agree exactly when their images agree. Then

```math
 m_k(n)=\frac{n\ln\tau+8\ln n}{\ln(k+1)}+O_{\tau,k}(1).             \tag{9}
```

The same conclusion holds at $`n=\lfloor\log_2 p\rfloor`$ for every reducing root outside a set of primes of relative density zero. At order two, (9) allows $`0.147784\ldots`$ of the original positions to leading order, while the best affine copy in (1) allows $`0.0248584\ldots`$.

Here is the more general native argument. Fix any of the negative Salem sources above, $`k\ge1`$ and a transformed element $`y\in O`$ such that finite sums with digits $`0,\ldots,k`$ give distinct values at $`y`$ for every width. For our $`y=\tau^2-2`$, we have $`\mathbb Q(y)=\mathbb Q(\tau)`$, so the monic minimal polynomial has constant term $`423`$. A nonzero integer relation trimmed of its initial zeros has nonzero constant divisible by $`423`$. Thus the hypothesis holds for every stated $`k`$.

Put $`b=k+1`$ and $`V=\beta^n n^{d-2}`$. A Freiman $`k`$-isomorphic copy requires exactly $`b^m`$ distinct $`k`$-term sums of its images. All lie in $`k A_n(x)`$, the $`k`$-fold sumset. Their embedding box has real radii $`O_{\beta,k}(\beta^n),O_{\beta,k}(1)`$ and neutral radii $`O_k(n)`$. Scale this box to unit radii. The norm of every nonzero lattice difference before scaling is at least one, so distinct scaled points have distance $`\gg_{\beta,k}V^{-1/d}`$. Packing gives $`b^m\ll_{\beta,k}V`$.

For the construction, scale the box in (3) to unit size, again with $`V`$ the product of its radii up to a constant. The lattice $`O`$ now has covolume $`\asymp_\beta V^{-1}`$ and first successive minimum $`\gg_\beta V^{-1/d}`$, by the same norm bound. Minkowski's second theorem for the symmetric convex box gives last minimum $`\ll_\beta V^{-1/d}`$. Choose $`d`$ independent order vectors $`v_i`$ of scaled norm at most $`C_\beta V^{-1/d}`$. For each $`i`$ take the directions

```math
                 v_i,\ bv_i,\ldots,b^{h-1}v_i,\qquad
 h=\left\lfloor\log_b V^{1/d}\right\rfloor-C_{\beta,k}.
```

For sufficiently large fixed integer $`C_{\beta,k}`$, every binary sum of these $`dh`$ directions lies in (3), by the triangle inequality and geometric summation in each coordinate. All digit sums on these sites with digits in $`0,\ldots,k=b-1`$ are different, by the independence of the $`v_i`$ and uniqueness of base-$`b`$ digits. Assign the source sites in any order to these directions. Two $`k`$-fold source sums agree exactly when their coordinatewise digit totals agree, and precisely the same criterion holds at the image. This constructs the claimed isomorphism with $`m=\log_b V+O_{\beta,k}(1)`$.

For the modular version, test the transformed source at one width a sufficiently large fixed integer above $`\log_b V`$. The differences between distinct $`k`$-fold sums are polynomials with coefficients in $`[-k,k]`$, giving fewer than $`(2k+1)^m`$ nonzero candidates. At the fixed source each nonzero norm has $`O_{\beta,y,k}(1)`$ prime divisors on the binary dyad because its logarithm is $`O_{\beta,y,k}(n)`$. Up to a constant depending on the fixed data, the number of exceptional primes is therefore at most

```math
 (2k+1)^m
 =\exp\!\left(n\ln\beta\,\frac{\ln(2k+1)}{\ln(k+1)}
                         +O_{\beta,k}(\ln n)\right)=o(2^n/n).
```

The strict exponent gap follows from $`\beta<\sqrt2`$ and $`2k+1<(k+1)^2`$. At the remaining primes every shorter source prefix retains its digit-sum profile. All original $`k`$-fold sums have difference norms $`O_{\beta,k}(V)<p`$ and hence inject on reduction. Thus the native construction works modulo $`p`$, while the $`O_{\beta,k}(V)`$ cardinality upper bound excludes the comparison width even for arbitrary modular target maps. Nestedness excludes every larger width. This proves (9).
