# A fixed-time return for the unsigned walk on the original powers

In the additive group of a prime field, let $A$ be the averaging operator for a step chosen uniformly from $1,x,\ldots,x^{n-1}$. A walk of length $s$ makes independent choices with replacement. With $e_p(z)=\exp(2\pi iz/p)$, the Fourier eigenvalues, their moduli and the collision probability of two such walks are
```math
 \Phi_h=\frac1n\sum_{j=0}^{n-1}e_p(hx^j),\qquad R_h=|\Phi_h|,\qquad
 Q_s=\frac1p\sum_{h=0}^{p-1}R_h^{2s}
     =\frac1p\mathop{\rm tr}((A^*A)^s).
```
Let $C$ be the probability that two independent fair binary sums on these same $n$ sites coincide. For $x\ne0,1$ and $s=n$ there is a comparison at each prime and multiplier,
```math
 e^{-1}Q_n\le C^{\tanh(1/2)},\qquad
 C\le\left(\frac{1+Q_n^{1/(2n)}}{2}\right)^n.
 \tag{1}
```
In particular an exponentially small normalized trace at time $n$ is equivalent to an exponentially small binary collision probability. The operator is a convolution on the prime cycle. A Fourier mode near an arbitrary point of the unit circle contributes through its modulus. The earlier lazy signed step gives another return criterion. [The lazy signed walk](../../solved-conjectures/research/lehmer-mahler-measure/which-graph-measures-growth-of-binary-sums-in-a-prime-cycle.md)

## Passing from a nearly constant phase to the ordinary cube

For a uniform character indexed by $h$, define
```math
 I_n(\theta,x)=\mathbb E_h\prod_{j=0}^{n-1}(1-\theta\sin^2(\pi h x^j/p)).
```
For every $0<u<\infty$, with $\theta=1-e^{-u}$,
```math
 e^{-u}\mathbb E_h R_h^{2nu}\le I_n(\theta,x)\le C^{\tanh(u/2)}.
 \tag{2}
```
To obtain the first inequality put $z_j=e_p(hx^j)$ and $w=n^{-1}\sum_j z_j$. We have
```math
 \sum_{j=0}^{n-2}|z_{j+1}-z_j|^2\le4\sum_{j=0}^{n-1}|z_j-w|^2
     =4n(1-|w|^2).
```
At frequency $(x-1)h$ the first $n-1$ sine squares are $|z_{j+1}-z_j|^2/4$. The final one is at most one. Concavity gives $\ln(1-\theta v)\ge -uv$ for $0\le v\le1$, and $1-|w|^2\le-2\ln|w|$ for $|w|>0$. The product at this frequency is therefore at least $e^{-u}R_h^{2nu}$, also when $w=0$. Multiplication by $x-1$ permutes the characters.

For the upper inequality let $U,V$ be fair binary words on the $n$ sites. Independently at each site, copy the bit of $U$ into $V$ with probability $\rho=e^{-u}$ and resample it fairly otherwise. The chance that their endpoints agree is $I_n(1-\rho,x)$ by the one-site difference law and Fourier inversion. Write $\mu_y$ for the mass of endpoint fiber $y$. Boolean hypercontractivity bounds the probability that both words lie in this fiber by $\mu_y^{2/(1+\rho)}$. Summing and using concavity for the mass-weighted mean gives
```math
 \sum_y\mu_y\,\mu_y^{(1-\rho)/(1+\rho)}
 \le\left(\sum_y\mu_y^2\right)^{(1-\rho)/(1+\rho)} .
```
This proves (2). [O'Donnell, small-set expansion on the Boolean cube, Chapter 9](https://arxiv.org/abs/2105.10386)

For the other half of (1), at frequency $h$ the binary collision integrand is the product of $(1+\Re z_j)/2$. Its geometric mean is at most $(1+R_h)/2$. The triangle inequality in $L^n$ and monotonicity of probability-space norms bound $C^{1/n}$ by $`(1+\|R\|_{2n})/2`$. This also implies that it suffices to bound the fraction of frequencies in just one outer annulus. For any fixed $0<\epsilon<1$, if at most $e^{-cn}p$ frequencies have $R_h>1-\epsilon$, then $Q_n\le e^{-cn}+(1-\epsilon)^{2n}$. Conversely $Q_n\le e^{-cn}$ gives exponentially small density in every such annulus with $2\ln(1/(1-\epsilon))<c$.

## Averaging the exponent gaps

If $2\le L\le n$ and $x^d\ne1$ for $1\le d<L$, the first comparison in (2) improves to
```math
 e^{-u(L+1)/3}\mathbb E_h R_h^{nuL/(L-1)}
 \le I_n(1-e^{-u},x).
 \tag{3}
```
Use weights $w_d=2(L-d)/(L(L-1))$ for $1\le d<L$, which sum to one and have mean $(L+1)/3$. Extend $v_j=z_j-w$ by zero beyond the $n$ sites. For each $d$, the sum of squared within-word differences is at most the sum over all extended indices. Expanding the nonnegative sum $\sum_j|\sum_{i=0}^{L-1}v_{j+i}|^2$ gives
```math
 \sum_{d=1}^{L-1}w_d\sum_j|v_{j+d}-v_j|^2
 \le \frac{2L}{L-1}\sum_j|v_j|^2 .
```
At frequency $(x^d-1)h$ at most $d$ final sine squares are uncontrolled. Take the weighted geometric mean of the products over $d$ and apply the logarithmic chord from (2). Their arithmetic mean is larger, and each has mean $I_n$ over $h$. Use $1-R_h^2\le-2\ln R_h$ to obtain (3). For $s=n$ take $u=2(L-1)/L$. When $-\ln Q_n\to\infty$ and the order permits a choice $L\to\infty$ with $L=o(-\ln Q_n)$, this yields $-\ln C\le(\coth(1)+o(1))(-\ln Q_n)$. At the eligible primes below this choice always exists, since the steps are distinct and $Q_n\le Q_1=1/n$.

## How many steps suffice for the arithmetic lower bound

Set $n=\lceil\log_2p\rceil$, restrict $\mathop{\rm ord}_p(x)>2n^2$, and let $Y_s$ be the endpoint of the walk. Put $f=F(n)=(\ln n/\ln\ln n)^3$. For every integer schedule with $sf/n\to\infty$ and $\ln(2+s)=O(\ln n)$, and every Rényi order $0\le a\le\infty$,
```math
 \liminf_{p\to\infty}\frac{f}{n}\min_x H_a(Y_s)=\mathcal D,
 \qquad \mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)
 \ge\frac94 .
 \tag{4}
```
The arithmetic liminf is over nontorsion algebraic units. The statement includes $s=n$, giving the sharp coefficient at this scale for the scalar trace $-\ln Q_n$. The result for small-measure reductions of restricted degree was known in the working notes. [Walks with replacement at a marked unit](../../solved-conjectures/research/lehmer-mahler-measure/sampling-powers-at-a-prescribed-weight-in-the-prime-cycle.md)

Fourier inversion bounds the largest endpoint probability by $\mathbb E R_h^s$. In (2) take $u=\min(1,s/(2n))$. Then $\mathbb E R_h^s\le e I_n(1-e^{-u},x)$ and $\theta f\to\infty$. The finite-group rank bound, mask projection and thinned native estimate for $I_n$ now apply without a conditioning cost. Explicitly, on any subsequence with $-\ln I_n=O(n/f)$ the finite-group estimate forces a dissociated rank $b=O(n/f)$. The marked unit obtained at this rank has degree at most $n$ and cutoff $W\gg f$. Projection costs $o(n/f)$ in $-\ln I_n$. For each fixed $0<A_0<\mathcal D$ use $A_0/f$ as the native lower bound on the logarithmic measure. The native estimate is at least $(A_0 n/f)(1-C_0 e^{-c_0\theta f/A_0})$. This proves the lower bound for the peak exponent, including divergence when $\mathcal D=+\infty$. [Rank, fiber and thinned scalar estimates](the-arithmetic-entropy-bound-for-balanced-labels-on-one-prime-power-list.md#thinning-and-the-cost-of-projection-to-the-prime)

For the upper bound when $\mathcal D<\infty$, take degree-$`d`$ units with $F(d)H\to\mathcal D$, $H=\ln M(\alpha)$, and eligible reducing primes with $\ln p=d(\ln d)^4+O(1)$. At width $m\le n$ the log support of all sums of $s$ powers with replacement is at most $mH+d\ln(2+4s)$. At an embedding of modulus $r$, each sum has absolute value at most $s\max(1,r^{m-1})$, and norm packing bounds the number of distinct integers in the product of these disks. For $m=n$ the dimension term is $o(n/f)$, proving (4) for log support and hence for all orders. [Degree-scale reductions and norm packing](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

If $sf/n\to0$ and $\mathcal D<\infty$, the same normalized liminf is zero for every fixed $1<a\le\infty$. At the same primes put $m=\lceil s/H\rceil$, so $m/n\to0$. The event that all draws fall in the first $m$ sites has probability $(m/n)^s$. It places this mass on at most $\exp(mH+d\ln(2+4s))$ endpoints. Its negative log probability is at most $s\ln(nH/s)=o(n/f)$, and its log support is also $o(n/f)$. Hölder's inequality gives the assertion, with the largest-atom bound at infinity.

## Counting the eigenvalues in one shrinking outer annulus

For $0<\delta<1$ let $`N_\delta(p,x)=p^{-1}\#\{h:R_h\ge1-\delta\}`$. Eigenvalues are counted with multiplicity, including the constant mode. For every schedule $\delta_n\to0$ with $\ln(1/\delta_n)=O(\ln n)$, the precise worst-case rate is
```math
 \liminf_{p\to\infty}\frac{f}{n}\min_x[-\ln N_{\delta_n}(p,x)]=\mathcal D .
 \tag{5}
```
In particular $\delta_n=1/n$ suffices. For the lower bound take $s=\lceil(n/f)\min(f,\delta_n^{-1/2})\rceil$. Then $sf/n\to\infty$ and $s\delta_n=o(n/f)$. Since $Q_s\ge N_{\delta_n}(1-\delta_n)^{2s}$, (4) at order two proves the claim in this direction. For the upper bound when $\mathcal D<\infty$, take $s=\lceil n/\delta_n\rceil$ at the same degree-scale reductions. The support bound gives $Q_s\ge\exp[-(\mathcal D+o(1))n/f]$ there. The contribution from outside the annulus is at most $\exp(-2n)$, proving (5).

There is a separate equivalence at the linear scale which allows still narrower annuli. For **any one prescribed** $\delta_n\to0$ with $\ln(1/\delta_n)=o(n)$, Lehmer's conjecture is equivalent to the existence of $c>0$ with $N_{\delta_n}(p,x)\le e^{-cn}$ at every sufficiently large prime and every eligible $x$. Under Lehmer the measured-rank lift gives $b\gg n$ at every such mark. The fair cube has $C\le2^{-b}$ by retaining a dissociated set and convolving with the other digits. Equation (1) now gives an exponential bound on $Q_n$, and $N_{\delta_n}\le(1-\delta_n)^{-2n}Q_n$. In the reverse direction, if the gap fails, fix any nontorsion unit of positive log measure $H$ as small as desired. At its arbitrarily large eligible reductions, use $s=\lceil n/\delta_n\rceil$ and the same support bound. The degree $d$ is fixed and $d\ln(2+4s)=o(n)$, so $N_{\delta_n}\ge e^{-nH-o(n)}-e^{-2n}$. This excludes every proposed uniform positive rate. [Measured rank and eligible reductions of fixed units](how-many-disjoint-sparse-readings-retain-the-entropy-of-a-random-labeling.md#zero-or-full-asymptotic-collision-rate-in-the-finite-cyclic-group)

Thus the outstanding finite-group bound already has a test at a specific radius. At $\delta_n=1/n$, (5) yields $N_{1/n}\le\exp[-(9/4-o(1))n/f]$ uniformly. A bound $N_{1/n}\le\exp(-cn)$ with one absolute $c>0$ would prove Lehmer's conjecture.
