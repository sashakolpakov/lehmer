# Which ranks and angular spacings force escape at the next power

Let $P$ be the minimal polynomial of a nontorsion algebraic unit, of degree $d$, with roots $\alpha_i$. Write $H=\ln M(P)$ and set $w\ge d$. Let $\delta_{w+1}$ be the minimum coefficient two-norm of a real monic multiple of $P$ of degree $w$. The minimization uses real cofactor coefficients. We have the finite lower bound

```math
 \ln\delta_{w+1}\ge H+\frac{1}{2w}\sum_{i=1}^d
                      \ln(1+e^{-2w|\ln|\alpha_i||})
 \ge \frac{d}{2w}\ln\!\left(2\cosh\!\left(\frac{2wH}{d}\right)\right).       \tag{1}
```

It holds for every signature. In particular $\delta_{w+1}>2^{d/(2w)}$. If $t$ roots are on the unit circle, (1) gives $\delta_{w+1}\ge M(P)2^{t/(2w)}$.

At the prime-field marks in the one-step test, take $n=\lceil\log_2p\rceil$, $\ell=\lfloor\ln\ln n\rfloor$, and $w=\ell$, the length of the window containing an ordinary binary collision. Here $x$ has order at least $n$, and $P$ is the unique irreducible factor marked at $x$ in any such signed relation. Under the Gaussian frequency weight on the first $w$ powers, write $Z$ for the centered phase at the next power scaled by $s=(\ln n)^2$ and $`b_\tau=\sqrt{(\tau^2-1)/\pi}\,\mathrm{erf}^{-1}(1/2)`$ for the radius associated to the degree-ten benchmark. At every sufficiently large tested prime, **the sharp half-mass inequality $\Pr_x(|Z|\le b_\tau)<1/2$ holds whenever**

```math
                      d\ge \frac{2\ln\tau}{\ln 2}\,w .                    \tag{2}
```

Indeed the finite half-mass comparison puts the mass strictly below half whenever $\delta_{w+1}>\tau$. Formula (1) also bounds the allowed heights and signatures if this inequality fails. For the smooth survival $S_x=\mathbb E_x[w_s(\xi x^w/p)/w_s(0)]$, a lower bound $S_x\ge u>0$ requires $d/w\le (2/\ln2)(\ln(1/u)+O(e^{-(\ln n)^2}))$, since $S_x=(1+O(e^{-(\ln n)^2}))/\delta_{w+1}$. All of these tests refer to the same multiplier. At a fixed source the ratio $d/w$ tends to zero, so (2) alone leaves the uniform benchmark open. [Prime-field weights, exact orientation and shortening the window](the-gaussian-law-of-the-next-prime-field-phase-and-the-first-drop.md#an-interval-comparison-at-a-single-prime)

The rank condition itself can be read in the same prime field. Take the digit cap $L=\lceil 2^\ell\sqrt\ell\rceil$ and $j=\lceil(2\ln\tau/\ln2)\ell\rceil$. Condition (2) is exactly that the first $j$ powers with digits in $`\{0,\ldots,L\}`$ give $(L+1)^j$ distinct sums. In fact this digit map is injective for every width at most $d$. A nonzero difference of smaller degree cannot vanish at $\alpha$, and if it vanished at $x$ its norm would have log absolute value at most $d\ln(\ell L)+\ell H=o(\ln p)$. At width $d+1$ the coefficient vector of $P$ itself is a digit difference, because $`\|P\|_\infty\le 2^d M(P)\le L`$. This supplies an equivalent finite-group input for the rank branch of the test.

## Doubling the window

In the power basis of $\mathbb Q[T]/(P)$ let $A$ represent multiplication by $T$, $v_j=A^jv_0$ the column of $T^j$, and $G_j=\sum_{i<j}v_i v_i^{\mathsf T}$, with indices starting at zero. For $j\ge d$, $\det G_j$ is the squared covolume of the coefficient lattice of multiples of $P$ of degree below $j$, by the complementary-minor identity. Consequently $\det G_{j+1}/\det G_j=\delta_{j+1}^2$. Shifting an optimal multiple by one position shows these increments decrease with $j$. [Complementary minors and the monotone Gram ratios](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Put $B=G_w^{-1/2} A^w G_w^{1/2}$. Then

```math
 \delta_{w+1}^{2w}\ge\frac{\det G_{2w}}{\det G_w}
     =\det(I+BB^*)\ge\prod_{i=1}^d(1+|\alpha_i|^{2w}).
```

The equality follows by splitting the $2w$ columns into their two length-$`w`$ blocks. For the last inequality expand the determinant as the sum of squared Frobenius norms of the exterior powers of $B$, including degrees zero and $d$. In an orthonormal Schur basis each exterior power is triangular. Its squared Frobenius norm is at least the sum of the squared moduli of its diagonal entries, which are all products of the corresponding eigenvalues $\alpha_i^w$. Summing gives the bound. Factoring the expanding moduli gives the first inequality of (1). For the second, use $\sum_i |\ln|\alpha_i||=2H$ since $P$ is a unit polynomial, and apply Jensen's inequality to the convex function $u\mapsto\ln(1+e^{-2wu})$.

## The angular energy of the conjugates

Let $U$ be any nonempty subset of the unit-circle roots and choose real weights $t_z$ on $U$ of sum one. Set

```math
    E_w(U,t)=\sum_{j=1}^w\left|\sum_{z\in U}t_z z^j\right|^2.
```

There is an additional lower bound which uses the arguments of the roots,

```math
                 \delta_{w+1}^2\ge M(P)^2(1+1/E_w(U,t)).                \tag{3}
```

To prove it, reverse the monic multiple, obtaining a polynomial of degree at most $w$ with constant coefficient one, divisible by $T^dP(1/T)$. Divide the latter polynomial by its interior Blaschke factors and normalize its constant coefficient to one, obtaining the outer polynomial $O$. Explicitly $O(T)=\prod_i(1-b_i T)$ where $b_i=\alpha_i$ when $|\alpha_i|\le1$, and $b_i=1/\overline{\alpha_i}$ otherwise. On the unit circle one has $|T^dP(1/T)|=M(P)|O(T)|$. By Parseval, $\delta_{w+1}^2/M(P)^2$ is the minimum two-norm squared of $R(T)=1+\sum_{j=1}^w a_jT^j$ divisible by $O$. The allowed $R$'s have real coefficients. Every $z$ in $U$ is a zero of $O$ because $P$ is real and the conjugates on the circle are closed under inversion. Summing $R(z)=0$ with the weights $t_z$ and using Cauchy–Schwarz gives $\sum_j|a_j|^2\ge1/E_w(U,t)$. [Outer-factor identity on the circle](../../research/lehmer-mahler-measure/how-the-outer-factor-controls-adjacent-windows-of-the-original-recurrence.md#the-ordered-singular-values)

In particular suppose $U$ has $q\ge2$ arguments with minimum circular spacing $\gamma$ measured in turns. The dual large sieve of Montgomery and Vaughan at the $2w+1$ consecutive indices $-w,\ldots,w$, with weights $1/q$, gives

```math
 E_w(U,t)\le \frac{2w+1+\gamma^{-1}}{2q}-\frac12 .
```

The zero index contributes one, and the positive and negative indices contribute equally. For example, if $q\ge 2w/5$ and $q\gamma\ge9/10$, the right side is at most $23/9+1/(2q)$. This is strictly less than $1/(\tau^2-1)$ for all sufficiently large $w$, since $\tau<1.177$ and $23/9<1/(1.177^2-1)$. Thus this spacing condition gives the strict half-mass bound even when $d/w$ falls below the cutoff in (2). More generally (3) applies for every signed choice of weights, with no minimum spacing required. [Montgomery and Vaughan, Theorem 1](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=1)

## Accumulating the gain in the ordinary binary word

Let $N>d$ and let $h_j$ be the Shannon entropy in nats of the native sum of $j$ independent fair signs on consecutive powers of $\alpha$. Define $I(u)=[(1+v)\ln(1+v)+(1-v)\ln(1-v)]/2$, where $v=\sqrt{1-e^{-2u}}$. Put

```math
 L_k=H+\frac{1}{2k}\sum_i\ln(1+e^{-2k|\ln|\alpha_i||}),\qquad k\ge d .
```

Then the following bounds hold without an angular-spacing hypothesis,

```math
 h_N\ge d\ln2+\sum_{k=d}^{N-1}I(L_k)
     \ge d\ln2+(N-d)I(H)+\frac{e^{-2H}\,t\ln2}{4}\ln(N/d),             \tag{4}
```

where $t$ is the number of unit-circle conjugates. Inside the sum one may increase $L_k$ to $`\max\{L_k,H+\tfrac12\ln(1+1/E_k(U,t_\cdot))\}`$ using any of the angular weights above, selected separately at each width.

Indeed $h_{k+1}-h_k$ is the mutual information between the last sign $\epsilon_k$ and the full endpoint $X$, since knowing that sign leaves a translate of the preceding sum. The leverage $a=v_k^{\mathsf T}G_{k+1}^{-1}v_k$ equals $1-\delta_{k+1}^{-2}$ by removing the last column. For the power-basis vector of the sign sum, the real statistic $Y=v_k^{\mathsf T}G_{k+1}^{-1}X$ satisfies $\mathbb E[Y\epsilon_k]=a=\mathbb E Y^2$. Therefore the posterior mean $z=\mathbb E[\epsilon_k\mid X]$ satisfies $\mathbb E z^2\ge a$. The even function $[(1+z)\ln(1+z)+(1-z)\ln(1-z)]/2$ is increasing and convex as a function of $z^2$, by its power series with positive coefficients. Averaging it gives $h_{k+1}-h_k\ge I(\ln\delta_{k+1})$. Use (1), the angular estimate (3) if available, and $h_d=d\ln2$ to get the first bound. For the second, $L_k\ge H+t\ln2/(2k)$ and $I'(u)= e^{-2u}\mathrm{arctanh}(v)/v\ge e^{-2u}$. Throughout $[H,H+t\ln2/(2k)]$ this derivative is at least $e^{-2H}/2$ since $t\le k$. Also $\sum_{k=d}^{N-1}k^{-1}\ge\ln(N/d)$. This gives the neutral contribution in (4). [Finite leverage and the earlier determinant doubling bound](../../research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md#when-the-first-bit-is-nearly-unpredictable)

The prime-field word has the same entropy whenever $d\ln N+(N-1)H<\ln p$. Indeed a signed difference vanishing only after reduction would have nonzero integral norm divisible by $p$ of absolute value at most $N^d e^{(N-1)H}<p$. Switching between signs and binary digits scales and translates the support at odd primes. Thus (4) also bounds $\ln |S_N(x)|$ from below at every such prime. At the indicated shortened marks this applies in particular at $N=w+1$, since $d\le\ell$, $H\le(\ln\ell)/2$ and $d\ln(\ell+1)+\ell H=o(\ln p)$. For fixed-degree Salem sources there are also characteristic-zero and prime-field support estimates reaching the full neutral exponent with a degree-dependent multiplicative constant. [Salem support bounds uniform in the degree](../2026-12-16/a-degree-uniform-neutral-root-factor-in-ordinary-salem-subset-sums.md)
