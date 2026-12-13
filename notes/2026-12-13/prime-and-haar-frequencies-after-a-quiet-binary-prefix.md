# Prime and Haar frequencies after a quiet binary prefix

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$ and Mahler measure $`M`$ with $`1<M<2`$. Write $`H=\ln M`$. At a prime-field reduction $`x`$ set $`n=\lceil\log_2 p\rceil`$. For uniform $`h\in\mathbb F_p`$ count the indices $`0\le j<n`$ at which $`hx^j/p`$ belongs to the arc $`I=\{z:|\cos(\pi z)|\le1/4\}`$ of length $`\ell=2\arcsin(1/4)/\pi`$. Write $`Q_p=\Pr(N<bn)`$ for $`0<b<\ell`$ and $`Q_X(n)`$ for the same probability for a Haar character of $`X=\widehat{\mathbb Z[\alpha]}`$ applied to $`1,\alpha,\ldots,\alpha^{n-1}`$.

For every such prime there is a coupling of the two paths with every phase error at most $`\tfrac d2(M^{n-1}/p)^{1/d}`$. If $`(\ln2-H)/d>(1-b/\ell)H`$ for the fixed source, this gives the relative estimate

```math
Q_p/Q_X(n)=1+O_{\alpha,b}(e^{-c_{\alpha,b}n}).          \tag{1}
```

For example it applies to Lehmer's degree-ten number at $`b=1/7`$, where the two sides of the sufficient strict inequality are approximately $`0.05308`$ and $`0.01817`$.

There is a second construction entirely on the prime group. Take $`k=\lceil\ln n\rceil`$ and $`m=\lceil(1-b/\ell)n+\sqrt n\ln n\rceil`$. For sufficiently large $`n`$ this is less than $`n`$. Let $`Y`$ be the sum of $`k`$ independent fair binary words on the first $`m`$ powers at $`x`$, and $`Y'`$ an independent copy of $`Y`$. At every sufficiently large reducing prime of the fixed source,

```math
Q_p\ \ge\ \big(1-O_{\alpha,b}(1/\ln n)\big)\Pr(Y=Y')
       \ \ge\ \frac{1-O_{\alpha,b}(1/\ln n)}{|k\Sigma_m(x)|}.           \tag{2}
```

Here $`\Sigma_m`$ is the ordinary binary subset-sum set and $`k\Sigma_m`$ its $`k`$-fold sumset. At $`b=1/7`$ this requires a prefix of asymptotic length $`0.1119232\,n`$. The proof gives a tilted frequency measure on which the entire prefix misses the arc with probability tending to one, and almost all later sites collectively have the usual Haar hit frequency. [The fixed-arc problem](poisson-counts-for-small-fourier-factors-of-a-prime-binary-word.md#the-exponential-rate-in-a-fixed-arc) · [Native entropy rate and a finite-width lower bound](the-lower-tail-rate-for-an-arc-at-reductions-of-a-unit.md)

## A uniform maximum error in the orbit phases

Identify $`X`$ with $`K_{\mathbb R}/O^\vee`$ for $`K=\mathbb Q(\alpha)`$ and $`O=\mathbb Z[\alpha]`$, using the trace pairing. If $`\mathfrak p`$ is the kernel of the reduction $`O\to\mathbb F_p`$, its character group is $`\mathfrak p^\vee/O^\vee`$. Give $`K_{\mathbb R}`$ the Euclidean norm $`\|z\|^2=\sum_\sigma|\sigma z|^2`$ counting both members of each complex pair. Scale each embedding by $`W_\sigma=\max(1,|\sigma\alpha|^{n-1})`$ and denote this diagonal operator by $`W`$. The Euclidean dual of $`W\mathfrak p^\vee`$ equals $`W^{-1}\overline{\mathfrak p}`$, where the bar denotes coordinatewise complex conjugation. Every nonzero $`a\in\mathfrak p`$ has $`|N(a)|\ge p`$ since $`aO\subset\mathfrak p`$. Arithmetic-geometric mean bounds the shortest Euclidean dual length below by $`\sqrt d(p/M^{n-1})^{1/d}`$.

Round a Haar torus point to the nearest point of $`\mathfrak p^\vee`$ in the scaled metric modulo $`O^\vee`$. Translation equivariance gives a uniform prime character. The Euclidean covering radius times the first dual minimum is at most $`d/2`$. For the rounding error $`e`$, each phase error $`|\mathrm{Tr}(e\alpha^j)|`$ is at most $`\sqrt d\,\|We\|`$ for $`j<n`$. Thus the two phases at every site have circular distance at most

```math
E_n=\frac d2(M^{n-1}/p)^{1/d}.                   \tag{3}
```

Each Haar phase separately is uniform on the circle. A mismatch at one of the sites requires its Haar phase within $`E_n`$ of an arc endpoint. Hence $`|Q_p-Q_X(n)|\le4nE_n`$. The Haar entropy rate gives $`\limsup -n^{-1}\ln Q_X(n)\le(1-b/\ell)H`$ by mixing Haar with the point mass at zero. Equation (3) proves (1) under the strict inequality. For retained marks, allowing the lifted source to vary, the available norm slack gives $`(M^{n-1}/p)^{1/d}\ll\sqrt{\ln(2n)}/n^2`$. Combining it with $`M\ge1`$ and $`\ln p\le n\ln2`$ gives $`d\ll n/\ln(2n)`$. In particular the additive probability error at these marks is $`O(1/\sqrt{\ln(2n)})`$ with an absolute constant. [Banaszczyk's Euclidean transference theorem](https://doi.org/10.1007/BF01445125) · [Norm slack for retained marks](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#from-the-distance-to-an-approximating-character)

## Tilting by the collision weight of a shorter word

For now take arbitrary integers $`0<m<n`$, $`k,K\ge1`$. Assume all relations of degree below $`n`$ with coefficient one-norm at most $`km+2K`$ lift from $`x`$ to $`\alpha`$. This holds, for example, when $`(km+2K)^d M^{n-1}<p`$. Write $`\gamma=\max_\sigma|\sigma\alpha|>1`$ and put

```math
F_m(h)=\prod_{j\lt m}\cos^2(\pi hx^j/p),\qquad
 c_k=4^{-k}\binom{2k}{k},\qquad \eta_k=4^{-2k}/c_k,
 \qquad D_k=1+\left\lceil\max\left(0,
                         \frac{\ln(k/(\gamma-1))}{\ln\gamma}\right)\right\rceil .
```

Tilt uniform frequency by $`F_m^k`$, giving a law $`\rho`$ with normalizer $`Z=\mathbb E F_m^k=\Pr(Y=Y')`$. In particular $`Z\ge1/|k\Sigma_m|`$. Removing the $`k`$ bits at one specified site can increase the collision probability by at most the factor $`1/c_k`$: restoring them convolves with the binomial law on that jump, and the equal-increment terms alone retain the fraction $`c_k`$. On a hit, the one-site weight in $`F_m^k`$ is at most $`4^{-2k}`$. Thus each of the first $`m`$ sites has tilted hit probability at most $`\eta_k`$.

All Fourier frequencies in the tilt lie among sums $`\sum_{i<m}c_i x^i`$, $`|c_i|\le k`$. For $`j\ge m+D_k`$, each $`l x^j`$, $`1\le|l|\le K`$, misses this support. Otherwise lift the relation to the number field. In the fastest expanding embedding the left side has modulus at least $`\gamma^j`$, and the other side has modulus at most $`k(\gamma^m-1)/(\gamma-1)<\gamma^j`$. Thus the first $`K`$ nonconstant circle Fourier coefficients of the $`j`$th phase under the tilt all vanish. The circle discrepancy inequality bounds the absolute error of an arc probability by $`C/K`$. The intervening sites have hit probability at most one. For every such choice of parameters Markov gives the finite-group inequality

```math
Q_p\ \ge\ Z\left(1-
       \frac{\eta_k m+(\ell+C/K)(n-m)+D_k}{bn}\right)_+.               \tag{4}
```

Indeed uniform frequency measure of any event is at least $`Z`$ times its tilted probability since $`F_m^k\le1`$. [Erdős and Turán, discrepancy inequality](https://www.renyi.hu/~p_erdos/1948-03.pdf)

## Exact recovery of later Fourier tests and concentration

Consider any polynomial $`G\in\mathbb Z[T]`$ of degree $`s`$, coefficient one-norm $`A\ge1`$, and any $`j\ge m`$ with $`j+s<n`$. Assume relations lift through coefficient one-norm $`km+A`$. If $`G(\alpha)=0`$, the tilted expectation of $`e^{2\pi i h x^jG(x)/p}`$ equals one. Otherwise its native Haar expectation is zero and the tilted expectation at the prime is also **exactly zero** whenever

```math
\gamma^{j-m}>\frac{k}{\gamma-1}\,A^{d-1}(M/\gamma)^s.                  \tag{5}
```

Indeed the product of the absolute values of $`G(\alpha)`$ over all embeddings is a nonzero integer. Upon omitting one fastest embedding, the remaining product is at most $`A^{d-1}(M/\gamma)^s`$. Hence (5) makes the modulus of the fastest image of $`\alpha^j G(\alpha)`$ greater than $`k\gamma^m/(\gamma-1)`$, beyond the whole Fourier support of the tilt after lifting. In the Salem case $`M=\gamma`$, so for fixed $`A`$ the waiting time in (5) is independent of the temporal span $`s`$ of the test.

For the concentration needed in (2), two late positions $`i<j`$, both at least $`m+D_k`$, have every nonconstant joint frequency $`(a,b')`$, $`|a|,|b'|\le K`$, outside the tilt support whenever $`j-i\ge R_K=1+\lceil\ln(2K)/\ln\gamma\rceil`$. If $`b'=0`$ use the one-site result. Otherwise in the fastest embedding the modulus of $`a\alpha^i+b'\alpha^j`$ is at least $`\gamma^j-K\gamma^i\ge\gamma^j/2\ge\gamma^i`$, enough for the same support exclusion. The hypothesis $`km+2K`$ suffices to lift. The probability that both positions hit $`I`$ is then at most $`\ell^2+O(1/K)`$. For instance, multiply two nonnegative degree-$`K`$ Selberg majorants of the interval indicator, each of mean $`\ell+1/(K+1)`$; joint Fourier vanishing gives the product of the means. The one-site lower bound gives covariance at most $`O(1/K)`$. Intersecting or closer pairs cost at most one each. If $`S`$ counts the hits at sites $`j\ge m+D_k`$, then

```math
\mathbb E_\rho S=\ell(n-m)+O(D_k+n/K),\qquad
 \mathop{\mathrm{Var}}_\rho(S)\ll n^2/K+nR_K .                            \tag{6}
```

The expectation formula also holds if $`m+D_k>n`$, since $`n-m<D_k`$ then. [Vaaler, trigonometric approximation of interval indicators](https://doi.org/10.1090/S0273-0979-1985-15349-2)

Now use $`m,k`$ from (2) and $`K=n`$. The required coefficient one-norm is $`O(n\ln n)`$, so the lift condition holds eventually at every reducing prime of the fixed source because $`M<2`$. We have $`m\eta_k=o(1/\ln n)`$ by the central binomial estimate, $`D_k=O_\alpha(\ln\ln n)`$ and $`R_K=O_\alpha(\ln n)`$. With probability $`1-o(1/\ln n)`$ there are no prefix hits at all. Count all intervening sites as hits. The expected late contribution is below $`bn`$ by $`\ell\sqrt n\ln n+O_\alpha(\ln\ln n)`$. Chebyshev using (6) shows that with tilted probability $`1-O_{\alpha,b}(1/\ln n)`$ the full count is strictly below $`bn`$. This proves (2).

The bound describes a concrete subset of frequencies contributing to the prime lower tail and a finite spectral test for when the prime suffix has recovered its Haar expectations. The uniform exponential lower bound on the fixed-arc cost in the Lehmer problem remains open.
