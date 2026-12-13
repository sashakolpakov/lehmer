# The precision of polynomial evaluation on the original prime powers

For $`x\in\mathbf F_p^\times`$ and $`n=\lceil\log_2p\rceil`$ define

```math
       D_x(a,b)=\max_{0\le j\lt n}\|(a-b)x^j/p\|_{\mathbf R/\mathbf Z}.
```

Prescribe the values of $`T,\ldots,T^r`$ independently as uniform residues $`h_1,\ldots,h_r`$. Let $`R`$ be the smallest possible value of $`\max_{1\le i\le r}D_x(u^i,h_i)`$ when $`u`$ ranges over primitive roots of the prime field. Fix a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ with $`H=\ln M(\alpha)<\ln2`$, and take $`x`$ to be any reduction of it as $`p\to\infty`$. For every fixed $`r\ge2`$,

```math
        \frac{-\ln R}{\ln p}\ \longrightarrow
                          \frac{(1/r-H/\ln2)_+}{d}
                          \quad\text{in probability}.                    \tag{1}
```

The event $`R=0`$ has probability at most $`p^{1-r}`$. This is an unconditional fixed-source limit at every such prime. For Lehmer's degree-ten number the precision exponent is positive for $`r=2,3,4`$ and zero for $`r\ge5`$. The exponent in (1) measures simultaneous approximation of the full original phase vectors, with no omitted positions. It also applies if $`u`$ is required to generate $`\langle x\rangle`$ on a sequence of reductions where $`|\langle x\rangle|=p^{1-o(1)}`$.

There is a degree-free reading of the result. Let $`L_r(p,x)`$ be any median over the targets of $`-\ln R/\ln p`$ at degree $`r`$. If $`M(\alpha)<2^{1/3}`$, the quadratic and cubic readings both have positive limits and satisfy

```math
 \frac1{6(L_2-L_3)}\longrightarrow d,\qquad
 \frac{\ln2}{6}\frac{2L_2-3L_3}{L_2-L_3}\longrightarrow H.             \tag{1a}
```

Indeed each median has the limit (1) and its two limiting values differ by $`1/(6d)`$. The second ratio cancels the degree. In particular a sequence of nontorsion units tending to measure one would make the limiting cubic-to-quadratic median ratio tend to $`2/3`$, with the prime limit taken at each unit first. A uniform separation from this value over fixed sources with $`1<M<2^{1/3}`$ would give the full Lehmer gap.

The whole probability profile has an explicit limit at every fixed $`s>0`$:

```math
 -\frac{\ln\Pr(R\le p^{-s})}{\ln p}\ \longrightarrow
       \min\{r-1,\,[r(H/\ln2+ds)-1]_+\}.                                \tag{1b}
```

For $`r=2`$ there is always a nonempty open interval on which the right side is strictly between zero and one, since $`H<\ln2`$. Its slope is $`2d`$ and its intercept is $`2H/\ln2-1`$. Thus the quadratic probability curve alone determines degree and Mahler measure throughout $`1<M<2`$.

## Testing an arbitrary tuple and a random tuple

Write $`B(\rho)=\{z:D_x(z,0)\le\rho\}`$, $`\beta_s=|B(s)|/p`$, and use normalized counting measure for convolution on $`\mathbf F_p`$. The function

```math
 f=\frac{\mathbf1_{B(\rho/2)}*\mathbf1_{-B(\rho/2)}}{\beta_{\rho/2}}
```

has values in $`[0,1]`$, is supported on $`B(\rho)`$, and has mean $`\beta=\beta_{\rho/2}`$. Its Fourier coefficients are nonnegative and sum to $`f(0)=1`$. For any field-vector law $`\mu`$ on $`\mathbf F_p^r`$ whose nonconstant additive Fourier coefficients have modulus at most $`\Delta`$, put $`A(h)=\mathbb E_{v\sim\mu}\prod_{i=1}^r f(v_i-h_i)`$. Then

```math
 |A(h)-\beta^r|\le\Delta,\qquad
 \mathbb E_h |A(h)-\beta^r|^2\le\Delta^2\beta^r,\qquad
 \Pr_h(A(h)=0)\le\Delta^2/\beta^r.                                    \tag{2}
```

The first bound uses the coefficient absolute sum one of the product test, the second uses Plancherel and $`\mathbb E f^2\le\mathbb E f`$, and the last follows by Chebyshev. Here $`h`$ has independent uniform coordinates. Every positive value of $`A(h)`$ supplies a vector in the support of $`\mu`$ approximating the target at every site within $`\rho`$. Cauchy–Schwarz, applied to the mean of $`A`$ on the success event, also gives success probability at least $`\beta^r/(\beta^r+\Delta^2)`$. Conversely, if there are $`s`$ vectors in the support, the probability that some vector succeeds is at most $`s\beta_\rho^r`$ by the union bound.

For $`\mu`$ the law of $`(u,\ldots,u^r)`$ with $`u`$ a uniform primitive root, $`\Delta=p^{-1/2+o(1)}`$. To see this apply Möbius inversion to the subgroups of $`\mathbf F_p^\times`$. Each subgroup indicator is a linear combination of multiplicative characters with coefficient absolute sum one. Against the additive character of a nonconstant polynomial of degree at most $`r<p`$, each such complete mixed sum is $`O(r\sqrt p)`$ by Weil's bound. The number of divisors is $`p^{o(1)}`$ and the number of primitive roots is $`p^{1-o(1)}`$. The same argument on an arbitrary subgroup of order $`s`$ gives $`\Delta\le r p^{1/2+o(1)}/s`$ when sampling its generators. [Cochrane and Pinner, equation (1.3)](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf#page=1)

## A lower sieve for arbitrary target sets

For any nonempty sets $`A_i\subseteq\mathbf F_p`$, $`1\le i\le r<p`$, put $`a=\prod_i(|A_i|/p)`$. If the translates $`h_i+A_i`$ have independent uniform shifts, the probability $`P_*`$ that a primitive root $`u`$ satisfies $`u^i\in h_i+A_i`$ for all $`i`$ obeys

```math
 \frac1{1+r^2(2n)^C/(pa)}\ \le\ P_*\ \le\ \min(1,pa),\qquad
 1-P_*\le r^2(2n)^C/(pa),                                               \tag{2a}
```

with an absolute $`C`$. In particular $`-\ln P_*=[\ln(1/a)-\ln p]_++O(\ln(2n)+\ln(2r))`$.

Write $`u=g^t`$ for a fixed generator and $`t`$ uniform modulo $`p-1`$. Construct a signed lower weight $`w(t)\le\mathbf1_{\gcd(t,p-1)=1}`$ with mean at least $`c/n`$. Let $`y=(2n)^3`$. Partition the prime divisors of $`p-1`$ up to $`y`$ into the blocks $`(y^{2^{-j-1}},y^{2^{-j}}]`$, $`j=0,1,\ldots`$, stopping once the upper end is below two. The reciprocal sum in any block is bounded by an absolute $`C_1`$. Indeed $`\pi(z)\ll z/\ln z`$ and partial summation bound this sum on $`(\sqrt z,z]`$ by $`O(1+\int_{\sqrt z}^{z}du/(u\ln u))=O(1)`$ for $`z\ge4`$. The prime counting upper bound follows by bounding the product of primes in $`(m,2m]`$ by $`\binom{2m}{m}\le4^m`$ and summing dyadic ranges.

Take $`K_j=2A(j+1)`$ with a sufficiently large fixed integer $`A`$. For $`v_j`$ prime factors in block $`j`$ dividing $`t`$, put $`U_j=\sum_{i=0}^{K_j}(-1)^i\binom{v_j}i`$ and $`D_j=\binom{v_j}{K_j+1}`$. Even and odd Bonferroni give $`U_j\ge\mathbf1_{v_j=0}\ge U_j-D_j`$. Define

```math
  w(t)=\prod_j U_j-\sum_j D_j\prod_{\ell\ne j}U_\ell
           -\sum_{\substack{\ell\mid(p-1),\ \ell>y\\\ell\ {\rm prime}}}
                            \mathbf1_{\ell\mid t}.
```

Telescoping the difference of products and using $`U_j\ge\mathbf1_{v_j=0}\ge0`$ proves the pointwise lower bound. Prime divisibility indicators are independent by the Chinese remainder theorem. Thus $`\mathbb E U_j\ge\Pr(v_j=0)\ge e^{-2C_1}`$, and $`\mathbb E D_j\le C_1^{K_j+1}/(K_j+1)!`$. Choose $`A`$ so that $`\sum_j\mathbb E D_j/\mathbb E U_j\le1/4`$. The mean of the first two terms is at least $`(3/4)\prod_j\Pr(v_j=0)\ge3/(4(n+1))`$, since there are at most $`n`$ primes involved and the $`i`$th is at least $`i+1`$. The last sum has mean at most $`n/y`$. Every divisor in either product term is at most $`y^{\sum_j2^{-j}(K_j+1)}=y^{O(1)}`$. Each divisor occurs at most once in each product and with coefficient of modulus one. Including the block count and the at most $`n`$ individual large divisors yields total absolute divisor coefficient sum $`(2n)^{O(1)}`$.

The weighted curve measure has total mass $`w_0=\mathbb E w\ge c/n`$ and nonconstant Fourier coefficients of modulus at most $`r(2n)^{C_0}/\sqrt p`$ by the mixed character bound on each subgroup. For $`X(h)=\mathbb E_t w(t)\prod_i\mathbf1_{A_i}(g^{it}-h_i)`$, Plancherel gives $`\mathbb E X=w_0a`$ and $`\mathbb E|X-w_0a|^2\le r^2(2n)^{2C_0}a/p`$. On failure $`X\le0`$. Cauchy–Schwarz gives $`\mathbb E X\le\mathbb E[\mathbf1_{\rm success}X]\le(P_*\mathbb E X^2)^{1/2}`$, and Chebyshev bounds failure directly. This proves (2a), with its upper bound following from the union over primitive roots.

## The size of a small prime ball at a fixed unit

There is a fixed $`\rho_0(\alpha)>0`$ such that, uniformly for $`\Delta_n=o(\rho)`$ and $`0<\rho\le\rho_0`$,

```math
         \beta_\rho\asymp_\alpha \rho^d e^{-nH},\qquad
         \Delta_n=\frac{d\sqrt n}{2}
                \left(\frac{e^{(n-1)H}}p\right)^{1/d}.                  \tag{3}
```

On the character torus of $`\mathbf Z[\alpha]`$, sample $`y`$ with Haar probability and read $`y(\alpha^j)`$. These phases can be coupled to a uniform prime vector with maximum error at most $`\Delta_n`$ on the entire window. This follows from lattice transference for the index-$`p`$ reduction ideal in the power basis and the integral-norm bound. Thus the prime probability lies between native Haar probabilities with aperture $`\rho-\Delta_n`$ and $`\rho+\Delta_n`$. [Coupling and integral-norm bound](the-lower-tail-rate-for-an-arc-at-reductions-of-a-unit.md#coupling-all-the-original-phases-to-the-native-torus)

For the native volume let $`P`$ be the minimal polynomial, and take $`2\rho_0\|P\|_1<1`$ and $`2\rho_0<1/2`$. If all the phases lie within radius $`w\le2\rho_0`$ of zero, their centered real lifts $`a_j`$ obey the recurrence for $`P`$ over the reals. The discrepancy is an integer of magnitude at most $`w\|P\|_1<1`$. Hence $`a_j=\sum_z c_z z^j`$ over the roots of $`P`$, with conjugate coefficients paired. Inverting the Vandermonde on the first and the last $`d`$ readings gives $`|c_z|\le C_\alpha w\min(1,|z|^{-(n-d)})`$. Conversely, the box $`|c_z|\le w\min(1,|z|^{-(n-1)})/(2d)`$ gives such a word. The first $`d`$ readings are power-basis coordinates of Haar measure. On the small centered first-coordinate cube they lift uniquely, and the real transformation to embedding coefficients has fixed nonzero determinant. The volumes of the two boxes bound the native mass above and below by constant multiples of $`w^d e^{-nH}`$, proving (3).

If $`rH<\ln2`$, write $`s_0=(1/r-H/\ln2)/d`$. For any sufficiently small fixed $`\epsilon>0`$ the radii $`p^{-s_0\pm\epsilon}`$ both exceed $`\Delta_n`$ by a factor tending to infinity, since $`r\ge2`$. At the larger radius, $`\beta_{\rho/2}^r=p^{-1+rd\epsilon+o(1)}`$. The last inequality in (2) gives success probability tending to one. At the smaller radius $`p\beta_\rho^r=p^{-rd\epsilon+o(1)}`$ and the union bound gives success probability tending to zero. If $`rH\ge\ln2`$, apply the union bound at $`\rho=p^{-\epsilon}`$ for arbitrarily small fixed $`\epsilon>0`$ to obtain the zero exponent. This proves (1).

At $`0<s<(1-H/\ln2)/d`$, (3) gives $`\beta_{p^{-s}},\beta_{p^{-s}/2}=p^{-ds-H/\ln2+o(1)}`$. The Cauchy and union bounds now give the nonconstant part of (1b), including its zero-exponent range. For $`s\ge(1-H/\ln2)/d`$, take limits from below in the probability upper bound by monotonicity. The exact targets have probability $`\phi(p-1)/p^r=p^{1-r+o(1)}`$ at every scale, supplying the reverse bound. This proves (1b).

## A uniform error for the quadratic and cubic readings

Let $`d`$ and the source now vary, with $`d^2=o(n)`$. Fix $`r\ge2`$ and assume $`H\le(\ln2)/r-\epsilon`$ for fixed $`\epsilon>0`$. Write $`D=d^2+d\ln(2n)`$. The median satisfies

```math
       d L_r\ln p=\frac{\ln p}{r}-nH+O_r(D).                            \tag{4}
```

In particular (1a) recovers $`H`$ with absolute error $`O(D/n)`$ uniformly over reducing primes if $`H\le(\ln2)/3-\epsilon`$. This is relative error $`o(1)`$ when $`D=o(nH)`$. The degree reading recovers $`d`$ with relative error $`O(D/n)`$, and rounding gives the exact degree when $`dD=o(n)`$.

First make the volume constants uniform. One has $`\|P\|_1\le 2^d e^H`$, so the zero-carry proof of (3) applies inside radius $`2^{-d-4}`$. For each root $`z`$ the interpolation polynomial $`P(T)/((T-z)P'(z))`$ has coefficient one-norm at most $`2^{d-1}e^H/|P'(z)|`$. Pair this coefficient vector with the first and last $`d`$ real readings. The resulting bounds on $`|c_z|`$ multiply to at most

```math
   (2^{d-1}e^H w)^d e^{-(n-d)H}/|\mathrm{disc}(P)|.
```

The real Jacobian back to the first $`d`$ readings has absolute value $`2^{r_2}\sqrt{|\mathrm{disc}(P)|}`$ when each nonreal pair is represented by the real and imaginary parts of $`c_z`$. The smaller box in the proof of (3) supplies the lower volume. Since the integral discriminant has magnitude at least one, this gives

```math
        \ln\beta_\rho=d\ln\rho-nH+O(d^2)
        \qquad(2\Delta_n\le\rho\le 2^{-d-5}).                           \tag{5}
```

The factor of two in the mesh condition suffices, because changing the radius by a factor of two costs $`O(d)`$.

Apply (2a) to the exact ball at every site. Test the two radii with $`-d\ln\rho=(\ln p)/r-nH\pm C_2D`$. Both radii and their halves meet (5) for sufficiently large $`n`$. Indeed the fixed margin and $`d^2=o(n)`$ place them below the zero-carry bound, while $`(1-1/r)\ln p`$ dominates $`D+d\ln(2n)`$ in the logarithmic mesh comparison. With $`C_2`$ sufficiently large, the failure bound at the larger radius and the union bound at the smaller radius both have errors less than $`1/4`$. This proves (4). Subtracting (4) at two and three gives $`d(L_2-L_3)=1/6+O(D/\ln p)`$. Taking twice the quadratic reading minus three times the cubic one gives $`d(2L_2-3L_3)=nH/\ln p+O(D/\ln p)`$. Since $`\ln p=n\ln2+O(1)`$, the assertions about both readings follow.

There is also a uniform version of (1b) when $`d^2=o(n)`$ and $`H\le\ln2-\epsilon`$. At **every** radius $`0<\rho\le2^{-d-5}`$,

```math
 -\ln\Pr(R\le\rho)=
  \min\!\left((r-1)\ln p,\,
      [r(nH+d\ln(1/\rho))-\ln p]_+\right)+O_r(D).                       \tag{5a}
```

Apply (2a) to the exact ball and use (5) for its density. The exact targets give the saturation bound. This proves (5a) above four times the mesh. At $`4\Delta_n`$, (5) gives $`\beta_{4\Delta_n}\le\exp[-\ln p+O(D)]`$. Monotonicity and the exact targets now give $`-\ln\Pr(R\le\rho)=(r-1)\ln p+O(D)`$ throughout the finer radii. In this range the clipped expression in (5a) also has this value up to $`O(D)`$, by the definition of the mesh.

## A degree cutoff using only the prime data

At the single prescribed radius $`1/n`$, let $`K(p,x)`$ be the largest integer $`r\ge1`$ such that at least half the $`r`$-tuples of targets can be reached by one primitive root. Set it to zero when there is no such integer. For sufficiently large $`p`$ the success fraction decreases to zero as $`r`$ grows, since it is nonincreasing and at most $`p\beta_{1/n}^r`$ with $`\beta_{1/n}<1`$. At every sufficiently large reduction of a **fixed** unit of log measure $`0<H<\ln2`$ one has the exact integer

```math
                     K(p,x)=\left\lceil\frac{\ln2}{H}\right\rceil-1.    \tag{5b}
```

At this radius (3) gives $`\beta_{1/n},\beta_{1/(2n)}\asymp_\alpha n^{-d}e^{-nH}`$. At each fixed $`r`$ with $`rH<\ln2`$, (2) gives a success fraction tending to one, also for $`r=1`$. If $`rH\ge\ln2`$ then $`p\beta_{1/n}^r\to0`$, including at equality because of $`n^{-rd}`$. This proves (5b). In particular the cutoff at Lehmer's degree-ten number is four.

At **every** multiplier one also has $`K(p,x)=(\ln p)/\ln(1/\beta_{1/n})+O(1)`$ with an absolute additive error. The first phase alone gives $`\beta_{1/n}\le2/n+1/p`$. Write $`L=\ln(1/\beta_{1/n})\ge\ln n-O(1)`$. If $`r\ge(\ln p+\ln3)/L`$, the union bound gives success probability at most $`1/3`$. If $`1\le r\le(\ln p)/L-C_2`$ with sufficiently large absolute $`C_2`$, then $`r\le n`$ and $`p\beta_{1/n}^r\ge e^{C_2L}>2r^2(2n)^C`$. The failure bound in (2a), with all the sets equal to the exact ball, gives success probability greater than $`1/2`$.

There is a uniform result across changing fields. Suppose $`H\to0`$ and $`d\ln(2n)=o(nH)`$. Then at every reduction in this range and with every signature,

```math
                            H K(p,x)\longrightarrow\ln2 .               \tag{5c}
```

To see this, the native peak bound and faithful reduction of the binary sums give binary collision cost $`E=(1+o(1))nH`$ uniformly. On $`B(1/n)`$, the product $`F(h)=\prod_{j<n}\cos^2(\pi h x^j/p)`$ is at least $`e^{-C/n}`$, and $`\mathbb E F=e^{-E}`$. Hence $`\ln\beta_{1/n}\le-(1-o(1))nH`$. For the reverse bound, the trace-dual box estimate at radius $`1/(2n)`$ gives $`\ln\beta_{1/(2n)}\ge -nH-O(d\ln(2dn))`$, so the negative log masses at both radii are asymptotic to $`nH`$. The box estimate at these radii does not require a zero-carry condition. [Uniform native peak and support, and the reduction bound](../../solved-conjectures/research/lehmer-mahler-measure/the-exceptional-dilations-of-a-slow-binary-endpoint-law.md#a-collision-identifies-the-slope-at-the-same-prime) · [Trace-dual box at every reduction](../../solved-conjectures/research/lehmer-mahler-measure/how-many-frequencies-preserve-a-slow-binary-fourier-product.md#the-starts-with-uniformly-small-phases)

For fixed $`\epsilon>0`$ take first $`r=\lfloor(1-\epsilon)\ln p/(nH)\rfloor`$ and then $`r=\lceil(1+\epsilon)\ln p/(nH)\rceil`$. These degrees satisfy $`r=O(n)`$. The primitive-root curve has bias at most $`r p^{-1/2+o(1)}`$ with the $`o(1)`$ uniform here, by the subgroup character bound before (3). At the lower choice, (2) gives failure probability at most $`p^{-\epsilon+o(1)}`$. At the upper choice, the union bound gives success probability at most $`p^{-\epsilon+o(1)}`$. Monotonicity and $`H\to0`$ give (5c).

Uniform boundedness of $`K(p,x)`$ at all multipliers of order above $`\sqrt p`$ on a density-one set of primes is equivalent to Lehmer's conjecture. Under the gap the binary support grows exponentially there; binary shattering then gives a dissociated mask of size $`c n`$. Conditioning on the other binary digits bounds the fair sum's peak by $`2^{-cn}`$, so $`E\ge c n\ln2`$. The same upper bound $`\beta_{1/n}\le e^{-E+C/n}`$ makes the cutoff bounded. Conversely each fixed unit of arbitrarily small $`H>0`$ has reductions of order above $`\sqrt p`$ at a positive proportion of primes in every sufficiently large dyadic interval. Equation (5b) violates any proposed uniform bound at those primes. [High-order prime reductions and the ordinary support criterion](../../solved-conjectures/research/lehmer-mahler-measure/one-prescribed-sign-sequence-detects-all-slow-finite-power-sums.md)

## Approximating arbitrary additive assignments by ring evaluations

There is a separate, simultaneous conclusion on *all* high-order slow marks. It needs no fixed native source or random targets. Let $`m`$ be the order of $`x`$, assume $`m>\sqrt p`$ and let $`E`$ be minus the log collision probability of the ordinary binary sum. Take $`0<\gamma<1/2`$ fixed and suppose $`E=o(n)`$. For each fixed $`r`$ there is a $`c=c_{r,\gamma}>0`$ such that in every interval $`J`$ of $`p^\gamma\le |J|\le m`$ consecutive integers and for **every** $`h_1,\ldots,h_r`$, some $`k\in J`$ coprime to $`m`$ satisfies

```math
         \max_{i\le r}D_x(x^{ik},h_i)\le
                  \exp[-c\,n/(E+1)].                                    \tag{6}
```

Indeed the vector of these powers, for uniform eligible $`k`$, has nonconstant Fourier coefficients of modulus at most $`O_{r,\gamma}(p^{-\kappa})`$ with $`\kappa>0`$ by Bourgain's sparse exponential-sum theorem and Möbius inversion. The general compact Fourier test for the collision gives $`\beta_{\rho/2}\ge\exp[-C E\ln(4/\rho)]`$ for arbitrary lists of nonzero residues. At the radius in (6), take $`c`$ small enough for $`\beta_{\rho/2}^r>\Delta`$ eventually. The pointwise estimate in (2) proves the result. [Incomplete coprime stride estimate](when-one-stride-in-the-original-orbit-matches-prescribed-phase-words.md#a-generating-stride-from-each-long-interval) · [Collision-to-ball inequality, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-fair-binary-collision-mass-stays-away-from-the-fourier-zeros.md)

In particular prescribe any additive map $`\Theta:\mathbf Z[T]_{\le r}\to\mathbf F_p`$ with $`\Theta(1)=1`$. The same $`u=x^k`$ is a generator of the original subgroup and satisfies

```math
 D_x(P(u),\Theta(P))\le e^{-c n/(2(E+1))}
 \quad\text{for all }P\text{ with }
          \sum_{i=1}^r |[T^i]P|\le e^{c n/(2(E+1))}.
```

Apply (6) to $`h_i=\Theta(T^i)`$ and use the triangle inequality on the circle at every measured power. Constants contribute zero discrepancy. This supplies a genuine ring evaluation approximating a prescribed map throughout a growing coefficient range. For fixed $`\alpha`$ in (1), the elementary union bound also identifies the dimension-dependent scale on which prescribed images can cease to admit such an approximation. A uniform positive lower bound for $`H`$ remains open.
