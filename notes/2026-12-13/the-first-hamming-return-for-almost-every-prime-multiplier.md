# The first Hamming return for almost every prime multiplier

At an odd prime $`p`$ put $`n=\lceil\log_2p\rceil`$. Label the circle by two half-open semicircles with a fixed common cut. Read the first $`n`$ labels of $`hx^j/p`$ as a word $`W(h)`$. For uniform $`h\in\mathbf F_p`$, let $`\tau`$ be the first positive $`s`$ with Hamming distance from $`W(x^s h)`$ to $`W(h)`$ at most $`(1/2-\delta)n`$. Put

```math
 D(\delta)=(1/2+\delta)\ln(1+2\delta)+(1/2-\delta)\ln(1-2\delta).
```

At **every** prime, for any prescribed $`\delta\to0`$ with $`n\delta^2\to\infty`$, all but $`p^{o(1)}`$ nonzero multipliers satisfy, uniformly off the exceptional set,

```math
                      \frac{\ln\tau}{2n\delta^2}\ \longrightarrow\ 1
                             \quad\text{in probability over }h.         \tag{1}
```

There is also an exponential bound at fixed distortion. For all sufficiently small fixed $`\delta>0`$, outside at most $`p^{C\sqrt\delta+o(1)}`$ multipliers, with probability tending to one,

```math
        \left|\frac{\ln\tau}{n}-D(\delta)\right|
                             \le C\exp(-c\delta^{-1/4}).                  \tag{2}
```

Here $`c,C>0`$ are absolute. Thus for small fixed deficits the rate agrees with the independent-bit rate up to an error smaller than any fixed power of the deficit as $`\delta\downarrow0`$. Both estimates concern the actual first forward time, with overlapping words allowed. Lehmer's conjecture asks for control of every required high-order mark. The exceptional set in (1) or (2) can still include such marks at every prime. [All-mark first-return criterion](the-first-approximate-repetition-on-the-same-prime-orbit.md)

## Polynomial tests at genuine prime multipliers

Let $`f`$ be the sign of the semicircle label and $`m(v,w)=(1+f(v)f(w))/2`$ its match indicator. Take $`z_0=\exp(-10\delta^{-1/4})`$. There are trigonometric polynomials $`g`$ and $`m^-\le m\le m^+`$ of degree $`T\le \exp(C\delta^{-1/4})`$ in each variable with the following bounds. The real function $`g`$ has mean zero, $`|g|\le1`$, $`\int|g-f|\le Cz_0`$ and Fourier coefficient one-norm $`O(\ln T)`$. The two edge polynomials are bounded absolutely, have Fourier one-norm $`O(\ln^2 T)`$, and their difference has mean $`O(z_0)`$ on each of the four rectangles prescribed by the two bits.

For details convolve $`f`$ with the degree-$`T`$ Fejér kernel to get $`g`$. Its mass at distance greater than $`w=z_0^2`$ from zero is $`O(1/(Tw))`$. A bounded nonnegative polynomial $`e`$ majorizing $`|g-f|`$ is obtained from a sufficiently large constant times the convolution of the distance-$`2w`$ neighborhoods of the cuts with that kernel, plus $`O(1/(Tw))`$. Near a cut the convolution is at least $`1-O(1/(Tw))`$; farther than $`w`$ the tail bound controls the sign error. Take $`T=\lceil w^{-3}\rceil`$. The coefficient bounds follow from $`O(1/|k|)`$ for each arc. Add and subtract $`e(v)+e(w')`$ from $`(1+g(v)g(w'))/2`$ to obtain $`m^\pm`$.

Compare the prime phases against independent uniform circle phases at every distinct time index. Write $`\mathbb E_0`$ for this latter expectation. A nonconstant term of a Fourier expansion in the separate time variables can contribute at the prime only if $`x`$ is a root of the polynomial whose coefficient at exponent $`j`$ is the frequency at time $`j`$. For tests using times through $`n+R`$, with every resulting frequency smaller than $`p`$ in absolute value, that polynomial is nonzero modulo $`p`$ and has at most $`n+R`$ roots. Thus the sum over all $`x\ne0`$ of the absolute difference between the prime and independent means is at most $`(n+R)`$ times the Fourier coefficient one-norm of the test. The same bound holds with coefficientwise absolute majorants of its factors.

Use $`R=\lceil\exp(4n\delta^2)\rceil`$, the bound through which we test all single lags and pairs. The unmarked edge factors needed below are

```math
  1+(e^t-1)m^+,\qquad K(v,w)=1+\rho g(v)g(w),\qquad
  t=\ln\frac{1+2\delta}{1-2\delta},\qquad 2\delta\le\rho\le3\delta .
```

Their norms are at most $`1+C\sqrt\delta`$. We use at most $`2n`$ such factors, with at most four edges incident to a vertex. We also need products with one or two additional bounded polynomial factors $`m^-`$ or $`l`$ on specified edges, including repeats. Here $`l`$ majorizes $`\ln K`$ with uniform error $`O(z_0)`$ and $`|l|\le C\rho`$. Substitute $`\rho g(v)g(w)`$ in the Taylor series of $`\ln(1+y)`$ truncated at order $`J=\lceil C\delta^{-1/4}\rceil`$ and add an upper bound on the remainder. For small $`\delta`$, $`\rho\|g\|_A^2\le C\sqrt\delta<1/2`$, where $`\|\cdot\|_A`$ denotes the Fourier coefficient one-norm. Thus the norm of $`l`$ is bounded. Extra marked factors cost at most $`O((1+\ln T)^4)`$. The maximal degree at a vertex is $`O((J+1)T)<p`$ eventually since $`n\delta^2\to\infty`$.

There are at most $`O((1+R)^2 n^2)`$ tests. Discard any multiplier at which the total absolute comparison error exceeds $`n^{-12}`$. The root bound shows that the number discarded is at most $`\exp(Cn\sqrt\delta+O(\ln n+\ln(2+\ln T)))`$. These errors and exceptional sets suffice for both first and second moments. In (1) the count is $`p^{o(1)}`$, and in (2) it has the stated fixed-deficit bound.

## The lower return time

For a single lag the edges $`(j,j+s)`$, $`0\le j\lt n`$, form disjoint paths. In the independent model their match indicators are independent fair bits: a root bit and the edge indicators determine every bit of each tree. Consequently the exponential moment of the match count $`M_s`$ is $`((1+e^t)/2)^n`$ there. To transfer an upper bound use the polynomial product $`\prod(1+(e^t-1)m^+)`$. Relative to the exact product, its independent expectation increases by a factor at most $`\exp(Cnt z_0)`$. Indeed condition on all the vertex bits, so their exact product is fixed. The residual phases are independent inside their prescribed semicircles. The ratio of products is bounded by $`\exp(Ct\sum (m^+-m))`$. Split the edges into two matchings. Conditional independence within each matching, the bounded errors and their $`O(z_0)`$ conditional means give the claim by Cauchy–Schwarz. For a good multiplier the comparison adds at most $`n^{-12}`$ to the uncentered moment, which is at least one in the independent model. Chernoff therefore gives, for every lag through $`R`$,

```math
        \Pr_h(M_s\ge (1/2+\delta)n)
                    \le (1+n^{-12})\exp[-nD(\delta)+Cnt z_0].           \tag{3}
```

Summing this over all earlier lags gives the required lower bounds on $`\ln\tau`$, with any fixed relative slack in (1) and a slack of $`\sqrt{z_0}n`$ in (2).

## Counting later returns without assuming their independence

Tilt by the nonnegative product $`V_s=\prod_{j<n}K(\theta_j,\theta_{j+s})`$, with $`\theta_j=hx^j/p`$ at the prime. Take
$`\rho=2\delta+\delta(n\delta^2)^{-1/8}+\sqrt{z_0}`$. This lies in the specified range eventually for (1) and for sufficiently small fixed deficits in (2). In the independent model $`\mathbb E_0 V_s=1`$ by integrating along the paths from their leaves, since both integrals of $`K`$ in a single variable are one. Under this probability tilt each path is a stationary Markov chain with transition density $`K`$ and uniform marginals. Different paths are independent. The match mean per edge under the tilt is $`1/2+\rho(\int fg)^2/2`$. Replacing the match indicator by $`m^-`$ costs $`O(z_0)`$, since the edge density is bounded by two. This leaves a margin above $`1/2+\delta`$ much larger than $`1/\sqrt n`$.

Write $`I(\rho)=D(\rho/2)`$. The mean of $`\ln K`$ per edge under the tilt is at most $`I(\rho)`$. Indeed the chord of the convex function $`(1+\rho u)\ln(1+\rho u)`$ on $`[-1,1]`$ bounds its integral at $`u=g(v)g(w)`$ under independent uniform $`v,w`$, for which $`\mathbb E_0 u=0`$. Replacing $`\ln K`$ by $`l`$ costs $`O(z_0)`$. For any bounded edge test $`F`$ the variance of its sum along the paths is $`O(n\|F\|_\infty^2)`$. In fact the $`j`$-step transition density is $`1+\rho^j(\int g^2)^{j-1}g(v)g(w)`$ for $`j\ge1`$, so covariances at distance $`k\ge2`$ along a path are $`O(\rho^{k-1}\|F\|_\infty^2)`$. The variance bound is $`O(n)`$ for $`m^-`$ and $`O(n\rho^2)`$ for $`l`$.

All the means and second moments just used involve the unmarked $`K`$ products and up to two marked edges. They transfer at the good multipliers with total error $`O(n^{-8})`$, also after normalization by $`\mathbb E_h V_s=1+O(n^{-12})`$ and centering the sums. Put $`\gamma=\delta^2(n\delta^2)^{-1/8}+\sqrt{z_0}`$ and truncate $`V_s`$ to zero unless the true match count reaches $`(1/2+\delta)n`$ and $`\ln V_s\le n(I(\rho)+2\gamma)`$. Call the result $`U_s`$. Since $`\gamma\sqrt n/\rho\to\infty`$ and $`m^-\le m`$, $`\ln K\le l`$, Chebyshev for the two smooth tests gives

```math
    \mathbb E_h U_s=1-o(1),\qquad
    0\le U_s\le \exp[n(I(\rho)+2\gamma)].                              \tag{4}
```

For (1) fix any $`0<\epsilon<1`$ and allow lags through $`R'=\lfloor e^{(2+\epsilon)n\delta^2}\rfloor`$. For (2) take instead $`R'=\lfloor\exp[n(I(\rho)+4\gamma)]\rfloor`$. Both are within $`R`$ eventually, since $`D(\delta)\sim2\delta^2`$ as $`\delta\downarrow0`$. If $`n\delta^2\ge(\ln n)^2`$, take the multiples of $`n`$ through $`R'`$. Each pair of target blocks then forms disjoint two-edge stars with the common initial block, so $`\mathbb E_0 V_s V_{s'}=1`$. The cost of spacing is $`\ln n=o(n\delta^2)`$.

If $`n\delta^2<(\ln n)^2`$, use **all** the positive lags through $`R'`$. Two distinct positive lags give a simple graph of maximum degree four with $`2n`$ edges. On expanding the product of the edge kernels a nonempty term vanishes if it has a leaf, since $`g`$ has mean zero. Each connected component of a surviving term thus has at least three edges. There are at most $`2n C^k`$ connected edge sets of size $`k`$: choose a first edge and use a walk of length at most $`2k`$ traversing the doubled connected set. Each term has modulus at most $`\rho^k`$ on such a component. Summing over component families and dropping disjointness bounds the whole independent expectation above by $`\exp(C'n\rho^3)=1+o(1)`$ for small $`\rho`$ in this range. In both cases $`\mathbb E_h U_sU_{s'}\le1+o(1)`$ by the polynomial comparison for $`V_sV_{s'}`$.

The number of chosen lags times $`e^{-n(I(\rho)+2\gamma)}`$ tends to infinity. This uses $`I(\rho)+2\gamma=(2+o(1))\delta^2`$ in (1) and the fixed positive margin in (2). Hence the diagonal second moments from (4) are negligible compared with the square of the number of lags. The first and second moment bounds imply that with probability tending to one some $`U_s>0`$. This is an actual return. Since $`I(\rho)-D(\delta)=O(\sqrt{z_0})+o(1)`$ at fixed $`\delta`$, (3)–(4) prove both conclusions.
