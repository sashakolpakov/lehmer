# Repeated binary words and the directional run count in a prime cycle

Let $`n=\lceil\log_2p\rceil`$ and $`k=\lfloor\sqrt n\rfloor`$. On the additive group of the prime field, add $`k`$ independent copies of the fair binary sum on the jumps $`x,x^2,\ldots,x^{n-1}`$. Write $`\mu`$ for the resulting law. For any nonzero jump $`z`$ define

```math
 A_z(\mu)=\sum_{l\ge1} l\sum_y\min_{0\le j\le l}\mu(y+jz).
```

If $`x`$ ranges over roots modulo primes of a fixed nontorsion algebraic unit of Mahler measure $`1<M<2`$, then, uniformly over the roots at each prime,

```math
                \lim_{p\to\infty}\frac{A_1(\mu)}{k}
                         =\frac{1}{2(M^2-1)}.                              \tag{1}
```

Repeating the same list removes the bounded additive error in the single-word estimate. The new digits at each power are independent binomials with parameters $`k,1/2`$. The width and group are still the original ones. The proof also identifies the limiting directional counts for every fixed polynomial jump. [Single-word estimate](the-weighted-count-of-consecutive-primitive-matches.md)

## What convolution does to consecutive runs

First work on a free lattice $`\mathbb Z^d`$ with $`z\ne0`$ and a finitely supported probability $`\nu`$. At height $`v>0`$, decompose $`\{y:\nu(y)\ge v\}`$ into its consecutive $`z`$-intervals on each coset of $`\mathbb Z z`$. Give each interval $`I`$ mixture mass $`|I|\,dv`$ and sample a uniform site from it. This gives the law $`\nu`$. An interval of $`t`$ sites has $`(t-l)_+`$ length-$`l`$ segments and its uniform law $`U_I`$ has $`A_z(U_I)=(t^2-1)/6`$. Integrating the segment counts gives $`A_z(\nu)=\mathbb E A_z(U_I)`$.

For any two finite lattice laws and any linear functional $`f`$ with $`f(z)=1`$,

```math
 A_z(\nu*\tau)\ge A_z(\nu)+A_z(\tau),\qquad
 A_z(\nu)\le 2\mathop{\mathrm{Var}}_\nu(f).                                \tag{2}
```

For the second inequality, conditional on $`I`$ the variance of $`f`$ is $`(t^2-1)/12`$. For the first, mix the convolutions $`U_I*U_J`$ over independent interval labels. These conditional convolutions are symmetric and unimodal on a single $`z`$-line. Each of their superlevel intervals has the same midpoint, the sum of the two midpoints. Thus the second inequality is an equality for the conditional convolution, and its two independent variances add. Finally $`A_z`$ is concave in the law because it sums minima of linear functions with positive weights. This proves superadditivity. It also shows that appending any independent summand only increases $`A_z`$.

## The exact growth per copy on a lattice

Assume that the differences of the support of $`\nu`$ generate the full lattice. Its covariance $`C`$ is positive definite. For each nonzero lattice vector $`z`$,

```math
       \lim_{k\to\infty}\frac{A_z(\nu^{*k})}{k}
        =\sup_{k\ge1}\frac{A_z(\nu^{*k})}{k}
        =\frac{2}{z^{\mathsf T}C^{-1}z}.                                  \tag{3}
```

The variance inequality with $`f(y)=z^{\mathsf T}C^{-1}y/(z^{\mathsf T}C^{-1}z)`$ gives the upper bound at every $`k`$. To prove the lower bound, put $`q=z^{\mathsf T}C^{-1}z`$, let $`b`$ be the mean of $`\nu`$ and let $`g`$ denote the centered Gaussian density with covariance $`C`$. The lattice local central limit theorem gives the uniform approximation $`k^{d/2}\nu^{*k}(y)=g((y-kb)/\sqrt k)+o(1)`$. Here it follows directly by Fourier inversion. Off any neighborhood of the zero frequency the characteristic function has modulus bounded below one since the support differences generate. Near zero, centering gives $`1-\theta^{\mathsf T}C\theta/2+O(|\theta|^3)`$ in angular frequency. Rescaling by $`\sqrt k`$ gives convergence in the Fourier integral by a Gaussian majorant, uniformly in the output site. [Lawler and Limic, local central limit theorem and Fourier proof, Chapter 2](https://www.math.uchicago.edu/~lawler/srwbook.pdf#page=25)

Restrict the defining sum to $`|(y-kb)/\sqrt k|\le R`$ and $`l\le R\sqrt k`$. The uniform approximation controls each minimum with the same error as it controls each site. The minimum of $`g`$ along a segment is its smaller endpoint value by log concavity. After division by $`k`$, the restricted sums converge as Riemann sums. Let $`R`$ increase and use positivity. The lower bound is

```math
 \int_0^\infty u\int_{\mathbb R^d}\min(g(y),g(y+uz))\,dy\,du
   =\int_0^\infty 2u\,\Phi(-u\sqrt q/2)\,du=\frac{2}{q}.
```

The two Gaussian densities agree on the bisecting hyperplane in the covariance metric. Integrating on its two sides gives the displayed overlap, where $`\Phi`$ is the standard normal distribution function. The last integral uses $`\int_0^\infty v\Phi(-v)\,dv=1/4`$. No tail approximation for the lattice law is required for this lower bound.

## Passing to the prime at the original width

Let $`\alpha`$ be the fixed source with monic minimal polynomial $`P`$ and degree $`d`$. Work in the power basis of $`\mathbb Z[\alpha]`$ and write $`v_j`$ for the column of $`\alpha^j`$. For a nonzero fixed $`z=D(\alpha)`$, write $`z_p=D(x)`$. If two $`k`$-copy endpoints agree or differ by $`z_p`$ at the prime, their difference after subtracting the prescribed jump is represented by a polynomial $`W`$ of degree less than $`n`$ for large $`p`$, with $`\|W\|_1\le k(n-1)+\|D\|_1`$. Reduction gives $`p\mid N(W(\alpha))`$. The absolute norm is at most

```math
             (k(n-1)+\|D\|_1)^d M^{n-1}\lt p
```

for all sufficiently large $`p`$ at fixed source and polynomial. Hence all such comparisons lift. Also $`z_p\ne0`$ eventually since $`N(z)\ne0`$. The occupied sites and their directed $`z`$-edges then agree exactly with the lattice ones, with all their masses. A fully occupied prime cycle would lift to a closed walk with displacement $`pz\ne0`$, so every run count is finite and agrees at the prime. This argument allows every integer $`k=k(n)\to\infty`$ with $`\ln k=o(n)`$ for a fixed source.

For $`w>d`$ put $`G_w=\sum_{j=1}^{w-1}v_jv_j^{\mathsf T}`$. The first $`d`$ positive powers are an integral basis since $`\alpha`$ is a unit. By (3) the run count per copy at fixed width $`w`$ tends to $`Q_w(z)/2`$, where

```math
             Q_w(z)=\min_{f(z)=1}\sum_{j=1}^{w-1}f(v_j)^2
                       =\frac{1}{z^{\mathsf T}G_w^{-1}z}.
```

Appending the remaining $`n-w`$ sites is convolution, so the limit inferior at the original width is at least $`Q_w(z)/2`$. The variance inequality bounds the same statistic at each width from above by $`Q_n(z)/2`$. Taking $`w\to\infty`$ proves convergence to $`Q_\infty(z)/2`$. The argument first fixes a lattice dimension and a prefix in the lower bound. It requires no uniform local central limit theorem in a growing dimension.

For $`z=1`$, the minimum increases to $`1/(M^2-1)`$. Briefly, bounded energy gives bounded values on the power basis. A limit of minimizing functionals has square-summable values at the powers, and hence uses only the strictly contracting conjugates. Indeed consecutive blocks of $`d`$ values tend to zero, and the inverse Vandermonde matrix then makes each modal coefficient times its conjugate to the power $`j`$ tend to zero. The normalized minimum on these contracting modes is the stable projection formula. This proves (1). [Stable projection and finite-width minima, equation (3)](the-mahler-measure-from-a-ratio-of-two-prime-cycle-laplacians.md#the-stable-sequences-and-the-two-constants)

## Recovering the contracting roots from directional counts

Use real coordinates on the contracting conjugates, with a real plane for each nonreal pair. Write $`t(z)`$ for the vector of these embeddings and $`B=\sum_{j\ge1}t(\alpha^j)t(\alpha^j)^{\mathsf T}`$. This matrix is positive definite by independence of the distinct conjugates and invertibility of multiplication by $`\alpha`$. Every nonzero $`z\in\mathbb Z[\alpha]`$ has $`t(z)\ne0`$. The same compactness and minimization give

```math
 \left(2\lim_{p\to\infty}A_{z_p}(\mu)/k\right)^{-1}
                    =t(z)^{\mathsf T}B^{-1}t(z).                           \tag{4}
```

Assign the zero vector value zero on the right. Directional counts for the individual powers and their pairwise sums therefore give the Gram matrix of $`t(1),t(\alpha),\ldots,t(\alpha^r)`$ in the metric $`B^{-1}`$ by polarization. If $`s`$ is the number of strictly contracting conjugates, counted over the complex numbers, the first $`s`$ vectors are independent by Vandermonde. The first singular Gram matrix occurs at $`r=s`$. Its one-dimensional nullspace, normalized to have last coefficient one, gives the coefficients of $`\prod_{|\lambda|<1}(T-\lambda)`$. This recovers the contracting polynomial in the fixed-source limit from counts of consecutive residues alone.

## How much information one more binomial digit contributes

Let $`K`$ be independent of the repeated tail endpoint $`Y`$ with law $`\mu`$, with $`K\sim{\rm Bin}(k,1/2)`$. Define the Shannon entropy increment in nats by $`J_z=H(Y+Kz_p)-H(Y)`$. At a fixed source as in (1),

```math
       \lim_{p\to\infty}J_z
        =\tfrac12\ln(1+t(z)^{\mathsf T}B^{-1}t(z)),\qquad
       \lim_{p\to\infty}J_1=\ln M.                                        \tag{5}
```

There is also a finite bound with an absolute constant. With $`z=1`$ at every sufficiently large retained mark, the marked unit supplied by the distance criterion satisfies

```math
                         \ln M\le J_1+C/k^2.                               \tag{6}
```

In particular the error is $`O(1/n)`$ for the stated number of repetitions. All the entropies in (5) and (6) use only the two endpoint histograms at the prime.

To see the lower bound, use a real stable functional $`f`$ with $`f(z)=1`$ and minimum positive-site energy $`b=Q_\infty(z)`$. The scalar $`f(Y+Kz)`$, after centering, is the sum of the centered digit $`K-k/2`$ and independent noise of variance at most $`kb/4`$. Its linear estimator of the digit has mean square error at most $`v=kb/[4(1+b)]`$: take coefficient $`1/(1+b)`$ on the centered scalar and add back $`k/2`$. All full and tail endpoints lift by the norm test with $`k(n-1)+k\|D\|_1`$, so this estimator applies to the modular observation as well.

At each observation compare the conditional law of the integer digit with the discrete Gaussian on the integers of variance parameter $`v`$, centered at the (possibly nonintegral) estimate. Its normalizing sum is at most $`\sqrt{2\pi v}\,(1+2\sum_{l\ge1}e^{-2\pi^2v l^2})`$ by Poisson summation. Nonnegativity of relative entropy and the mean square error bound give

```math
 H(K\mid Y+Kz_p)
 \le\tfrac12\ln(2\pi{\rm e}v)+\ln(1+2\sum_{l\ge1}e^{-2\pi^2 v l^2}).
```

Subtract this from $`H(K)=\tfrac12\ln(2\pi{\rm e}k/4)+O(k^{-2})`$ to bound $`J_z=I(K;Y+Kz_p)`$ from below. The first-order term of the binomial entropy correction vanishes at success probability $`1/2`$. For $`z=1`$, $`v=k/(4M^2)\ge k/16`$ and the Poisson error is exponentially small with absolute constants. This gives (6) wherever the full and tail counts lift and $`M<2`$. [Adell, Lekuona and Yu, bounds and expansion for binomial entropy, Corollary 1](https://arxiv.org/pdf/1001.2897#page=4)

For the upper bound in (5), hold a prefix of width $`w>d`$ fixed and write $`Y_w`$ for its repeated tail. Appending independent tail digits degrades the observation of $`K`$, so $`J_z\le H(Y_w+Kz)-H(Y_w)`$ on the lattice. At fixed $`w`$, the entropy of a sum of $`k`$ independent copies of a full-lattice finite law of covariance $`C`$ is $`\tfrac d2\ln k+\tfrac12\ln((2\pi{\rm e})^d\det C)+o(1)`$. For the upper bound, add independent uniform noise on the centered unit cube and use the Gaussian maximum-entropy inequality with covariance $`kC+I/12`$. For the lower bound use the uniform local approximation in (3) on a fixed normalized ball. Outside the ball the integrand $`-\ln(k^{d/2}\nu^{*k})`$ is bounded below by a constant from the same uniform approximation, and the tail probability tends uniformly to zero as the ball grows by the second-moment bound. The resulting lower limit is the Gaussian differential entropy. Applying this to both endpoint laws and using the rank-one determinant formula gives the upper limit $`\tfrac12\ln(1+z^{\mathsf T}G_w^{-1}z)`$. Sending $`w\to\infty`$ and using the lower bound proves (5).

## The width cost of neutral conjugates

The finite variance bound retains the contribution of the conjugates on the unit circle. Put $`N=n-1\ge d`$ and let $`u`$ be their number. For $`k`$ independent copies, including $`k=1`$, one has at the native source and whenever the counts lift

```math
 \frac{A_1(\mu)}k\le
 \frac{1}{2\{M^2-1+M^2({\rm e}^{u/N}-1)/{\rm e}\}}.                      \tag{7}
```

For any fixed $`C_0>0`$ and all sufficiently small $`H=\ln M>0`$, reaching within $`C_0`$ of $`1/[2(M^2-1)]`$ therefore requires $`N\ge c_{C_0}u/H^2`$. For Salem numbers this uses $`u=d-2`$. The conclusion applies to the original single binary list as well as to its repetitions.

Indeed put $`q=v_0^{\mathsf T}G_n^{-1}v_0`$ for the **positive**-power Gram matrix defined above. Least squares gives a polynomial $`F=1+\sum_{j=1}^N a_jT^j`$ vanishing at the source whose coefficient energy $`\sum_j a_j^2=q`$ is minimal. The equation here is the vector equation on all power-basis coordinates, so $`P`$ divides $`F`$ over the reals. Form the finite Blaschke product $`U`$ of the strictly contracting roots, choosing its phase so that $`U(0)=1/M`$. Then $`L=F/(M U)`$ is still a polynomial of degree at most $`N`$. Each contracting root was replaced by its reciprocal conjugate, the neutral roots remain, and $`L(0)=1`$. Since $`|U|=1`$ on the circle, the energy of the nonconstant coefficients of $`L`$ is exactly $`(1+q)/M^2-1`$.

Jensen's formula on the circle of radius $`R=\exp(1/(2N))`$ counts each neutral root with log weight $`\ln R`$. Bounding the logarithmic mean by the mean square and applying Parseval gives

```math
  {\rm e}^{u/N}\le \int_0^1|L(R e^{2\pi it})|^2\,dt
             \le 1+{\rm e}\big((1+q)/M^2-1\big).
```

Equation (2) gives $`A_1(\mu)/k\le1/(2q)`$, proving (7). If this count is at least $`1/[2(M^2-1)]-C_0`$, then $`q-(M^2-1)\le 2C_0(M^2-1)^2/[1-2C_0(M^2-1)]`$ whenever the denominator is positive. Combining the two inequalities proves the width requirement.

The same calculation can count near-neutral roots individually. For any fixed $`t>0`$, replace the radius by $`\exp(t/N)`$. Then

```math
 \frac{1+q}{M^2}-1\ \ge\ e^{-2t}\left[
  \exp\!\left(2\sum_{P(\lambda)=0}
       (t/N-|\ln|\lambda||)_+\right)-1\right].
```

For the entropy increment, the estimator proof of (6) works with $`b=1/q`$. If $`q`$ is larger than the lower bound from (7), one can use the variance upper bound $`v=k/[4M^2(1+({\rm e}^{u/N}-1)/{\rm e})]`$. Since $`u\le N`$ and $`M<2`$, this chosen $`v`$ is bounded below by an absolute constant times $`k`$. It follows that at all sufficiently large retained primes

```math
     J_1\ge\ln M+
          \tfrac12\ln(1+({\rm e}^{u/N}-1)/{\rm e})-C/k^2.
```

## The remaining uniform inequality

Use the undirected Cayley graph with jumps $`\{\pm x^j:0\le j<n\}`$. Retain $`x`$ when there are $`2n`$ distinct jumps and the graph distance from $`0`$ to $`1/2\bmod p`$ exceeds $`n^3`$. At every sufficiently large retained mark the distance criterion supplies a nontorsion unit factor with $`d`$ and $`M`$ satisfying $`(M^{n-1}/p)^{1/d}\ll\sqrt{\ln(2n)}/n^2`$. Thus $`k=\lfloor\sqrt n\rfloor`$ meets the strict norm test above for $`z=1`$ uniformly, and the variance bound gives $`A_1(\mu)/k\le1/[2(M^2-1)]`$. Conversely every fixed source with $`1<M<\sqrt2`$ occurs on arbitrarily large retained reductions. The infimum $`M_*`$ of measures of nontorsion algebraic units is unchanged on restricting to that range, which contains the real root of $`T^3-T-1`$. Consequently

```math
 \limsup_{p\to\infty}\ \max_{x\ {\rm retained}}\frac{A_1(\mu)}{k}
                         =\frac{1}{2(M_*^2-1)},
```

with the maximum of an empty set taken as zero and the right side infinite for $`M_*=1`$. Along all pairs of retained marks and primes tending to infinity, (5) and (6) also give $`\liminf J_1=\ln M_*`$. Indeed (6) supplies the uniform lower estimate, and for each fixed source below $`\sqrt2`$ its retained reductions attain its log measure in (5). These identities leave open whether the infimum of the one-digit information is positive, or equivalently whether the run counts per copy have an absolute upper bound. [Distance criterion, norm slack and retained reductions](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#from-the-distance-to-an-approximating-character)
