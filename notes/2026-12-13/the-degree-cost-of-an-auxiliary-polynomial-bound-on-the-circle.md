# The degree cost of an auxiliary polynomial bound on the circle

All circle measures below use angular coordinates in radians and normalized Haar measure. Suppose a continuous real function $U$ of mean zero has a pointwise lower bound

```math
 U(\theta)\ge\sum_i a_i\ln|A_i(e^{i\theta})|-\epsilon,
 \qquad a_i\ge0,\quad A_i\in\mathbb Z[T]\setminus\{0\},\quad
 T=\sum_i a_i\deg A_i .
```

A finite family of any size is allowed. Haar integration bounds $\sum_i a_i\ln M(A_i)\le\epsilon$. The same argument below works for countable families of finite weighted degree whose summed logarithms converge in $L^1$ and satisfy the inequality there.

Let $V(t)=k^{-1}\sum_{j=0}^{k-1}U((t+2\pi j)/k)$ for an integer $k\ge1$. If $`\|V-b\cos t\|_\infty\le\eta`$, put $e=\epsilon+\eta$. For $|b|/e$ sufficiently large one necessarily has

```math
                  T\gg \frac{k b^2}{e\ln(2+|b|/e)}.                  \tag{1}
```

All constants are absolute. For a uniform error bounded by three, a growing harmonic of amplitude $b$ can therefore require much more than $k|b|$ total degree. The obstruction applies even when the auxiliary polynomials may share factors with the polynomial that produced the test.

## A test on every primitive-root orbit

Replace $A_i$ by $`B_i(X)=\mathop{\mathrm{Res}}_Y(Y^k-X,A_i(Y))`$ and its weight by $a_i/k$. The new polynomials are nonzero and integral, with degree $\deg A_i$. Averaging the original bound over the $k$ preimages gives the same kind of bound for $V$ with total degree $D=T/k$. Let $h_m$ be the total weighted multiplicity of the cyclotomic factor $\Phi_m$ among these new polynomials. In particular $\sum_m\varphi(m)h_m\le D$.

Smooth with the Poisson kernel $P_\rho$ for $0<\rho<1$, then average over all primitive $m$-th roots. Denote the resulting functional by $J_{m,\rho}$. The following simultaneous necessary condition also applies to profiles with many Fourier modes.

```math
 J_{m,\rho}(V)\ge
 -\epsilon+\tfrac12 D\ln\rho+h_m\ln(1-\rho).                       \tag{2}
```

To see this, factor an auxiliary polynomial into $\Phi_m^h C$ with $C$ coprime to $\Phi_m$. For each root of $C$ fold its exterior radius into the disk by inversion in the unit circle. Its contribution to the boundary logarithm, up to an additive constant, is $\ln|1-z e^{-it}|$ with $|z|\le1$. Poisson smoothing replaces $z$ by $\rho z$. Since $`|1-\rho u|\ge\sqrt\rho\,|1-u|`$ for $|u|\le1$, smoothing costs at most $-(\deg C)\ln\rho/2$. The unsmoothed primitive-orbit mean of $\ln|C|$ is nonnegative by its nonzero integer resultant with $\Phi_m$. For one copy of $\Phi_m$, the matching root contributes $\ln(1-\rho)$. The remaining terms have unsmoothed orbit mean $`\ln|\mathop{\mathrm{disc}}\Phi_m|/\varphi(m)\ge0`$ and cost at most $-(\varphi(m)-1)\ln\rho/2$. Summation proves (2).

For each $m$ with $`\mu(m)=-\mathop{\mathrm{sgn}}(b)`$ the cosine has primitive-orbit mean $\mu(m)/\varphi(m)$, so $J_{m,\rho}(V)\le-\rho|b|/\varphi(m)+\eta$. Choose

```math
       1-\rho=\frac{|b|}{8(D+|b|)\varphi(m)} .
```

Then $\rho\ge7/8$ and $-D\ln\rho/2\le |b|/(8\varphi(m))$. When $\varphi(m)\le |b|/(4e)$, (2) gives

```math
 \varphi(m)h_m\ln\!\left(8(D+|b|)\varphi(m)/|b|\right)\ge |b|/2 .
```

There are $\gg |b|/e$ such orders. Each odd squarefree $u\le |b|/(8e)$ supplies either $u$ or $2u$ with the desired sign. These choices are all different. Odd squarefree integers have positive lower density, for example by deleting multiples of odd squares from the odd integers. The union bound costs at most $\sum_{j\ge3,\ j\ {\rm odd}}1/j^2<1/4$. Sum over the chosen orders to obtain $D\ln(2(D+|b|)/e)\gg b^2/e$. If $D\ge b^2/e$ this already suffices, and otherwise the logarithm is $O(\ln(2+|b|/e))$. This proves (1).

## Errors measured in an integral norm

For $1\le p\le\infty$ put $`e=\epsilon+\|V-b\cos t\|_{L^p}`$. For $|b|/e$ sufficiently large there is the interpolation bound

```math
 \frac{T}{k|b|}\gg
 \left(\frac{|b|/e}{\ln(2+|b|/e)}\right)^{p/(p+1)},                 \tag{3}
```

using exponent one for $p=\infty$. In particular even $L^1$ approximation with bounded error incurs a cost of order at least $k|b|^{3/2}/\sqrt{\ln(2+|b|)}$.

Indeed, the orbit defining $J_{m,\rho}$ has smoothed density bounded above by $m/\varphi(m)$ times the smoothed density of the complete $m$-point grid. The latter is a Poisson kernel of parameter $\rho^m$ evaluated at $mt$. Its maximum is at most $1+2/[m(1-\rho)]$, by $(1-(1-\rho))^{-m}\ge1+m(1-\rho)$. With the same choice of $\rho$ the orbit density is thus $O(1+D/|b|)$ whenever $m/\varphi(m)$ is bounded.

A positive fraction of the signed orders from the preceding count can be chosen with that ratio bounded by one absolute constant. Indeed $\sum_{u\le Y}u/\varphi(u)=O(Y)$ by the divisor expansion $u/\varphi(u)=\sum_{l\mid u}\mu(l)^2/\varphi(l)$ and the convergent product $\prod_p(1+1/(p(p-1)))$. Markov's inequality leaves a positive fraction of the odd squarefree $u$ after imposing a sufficiently large fixed upper bound, and passing to $2u$ costs a factor two in that ratio.

Write $y=D/|b|$. Hölder's inequality, the preceding supremum bound and total integral one give $|J_{m,\rho}(V-b\cos t)|\le C e(1+y)^{1/p}$. Repeat the degree sum with $e_1=C' e(1+y)^{1/p}$ in place of $e$ and with this restricted set of orders. If $|b|/e_1$ is at least a sufficiently large absolute constant one obtains $D\ln(2+(D+|b|)/e_1)\gg b^2/e_1$. One may assume $y\le |b|/e$, since larger values already imply (3). The logarithm is then $O(\ln(2+|b|/e))$. Rearranging proves (3). If $|b|/e_1$ is bounded, the definition of $e_1$ already forces (3) for large $|b|/e$.

## A negative block for which the degree bound fails

The example uses the projection and the 21 primes of the proposed correlation estimate. For $d\to\infty$ write $L=\ln d$, $H=\lfloor\exp(L^{1/3})\rfloor$, $D_n=e^{-n/d}/n$, and let $q=21$. Given an even positive measure of mass $d$, let $m_n$ be its $n$-th cosine moment and $v_j(n)=\sqrt{D_n}m_{jn}$. Project orthogonally off the vectors with entries $u_m(n)=\sqrt{D_n}c_m(n)$ for $m\le H$, where $c_m$ denotes the Ramanujan sum. Call this projection $Q$. Write $\bar v=q^{-1}\sum_\ell v_\ell$ with the sum over primes $101\le\ell\le199$. The block correlation is $C_I=\langle E_I Qv_1,E_I Q\bar v\rangle$ for the dyadic frequency blocks.

Choose $N$ a power of two with $d/(2L)<N\le d/L$ and two distinct primes $h,h'$ in $[N,1.1N]$. Such primes exist for all large $d$ by the prime number theorem. Put $l=101$, $b=L^{3/4}$ and $s=d/(b(D_{lh}^{-1}+D_{lh'}^{-1}))$. Prescribe just four nonzero positive-frequency moments,

```math
 m_h=qb/D_h,\quad m_{h'}=-qb/D_{h'},\qquad
 m_{lh}=-s/D_{lh},\quad m_{lh'}=s/D_{lh'} .
```

The density $d+2\sum m_n\cos(n\theta)$ realizes them. After division by $d$ it converges uniformly to one: the first pair has size $O(dL^{-1/4})$ and the second $O(dL^{-3/4})$. Thus the density is positive for all large $d$. Also $`\|v_1\|^2=O(d\sqrt L)`$, within the $O(d\ln d)$ energy bound.

Each pair of frequencies by itself is fixed by $Q$ after weighting by $\sqrt{D_n}$. Indeed $c_m(h)=c_m(h')$ and $c_m(lh)=c_m(lh')$ for $m\le H$, since $h,h'$ are primes greater than $H$ and $c_m(n)$ depends only on $\gcd(m,n)$. The two members of each pair lie in the same dyadic block. Write $I=[N,2N)$ for the first block. Of the 21 dilations only $v_l$ is nonzero and its support is $`\{h,h'\}`$. Moving $Q$ from $\bar v$ onto the first member of the inner product therefore gives $C_I=-bs(D_{lh}^{-1}+D_{lh'}^{-1})=-d$ and every other block correlation is zero.

For the union of the negative blocks, which here is just $I$, the projected test in the manuscript takes the form

```math
 F(\theta)=qb(\cos(h\theta)-\cos(h'\theta)),\qquad
 U(\theta)=b\sum_\ell(\cos(\ell h\theta)-\cos(\ell h'\theta)).
```

It has exactly zero mean on each complete grid of order $m\le H$, since divisibility by $m$ of $\ell h$ and $\ell h'$ agrees. Averaging over the preimages of order $k=lh$ in (1) gives exactly $b\cos t$, since $lh$ divides only the frequency $lh$ in the displayed sum. Thus for any fixed positive error, (1) requires degree $\gg d\sqrt{\ln d}/\ln\ln d$. The negative part of the block correlations totals just $d$. This separates the proposed degree-$`O(d)`$ certificate from the negative-correlation bound, even for positive densities uniformly approaching Haar with exact small-grid cancellation.

## A restriction supplied by actual conjugates

Actual degree-$`d`$ unit inputs in the manuscript have simple conjugates at every power. For their folded moments $m_n=\sum_j z_j^n$ and $\tau=\ln M(g)\le1$, the nonzero integer discriminant of the polynomial of the $n$-th powers gives

```math
               |m_n|^2\ll d(\ln(2d)+n\tau).
```

Indeed the squared norm of $v_n$ is the sum of the smoothed logarithmic kernel over pairs of conjugates. Its diagonal costs $d\ln(2d)$, and its off-diagonal terms are at most $O(d)+2(d-1)n\tau$ by the folding inequality and the discriminant. The squared first component of $v_n$ is $e^{-1/d}|m_n|^2$, which does not exceed the squared norm.

In particular if $|b|\le C|m_n|/n$ with a fixed $C$, one has $n b^2/\ln(2+|b|)\ll_C d$ uniformly. For $n\ge\ln(2d)$ the moment estimate directly gives $n b^2=O_C(d)$. For smaller $n$ split at $|b|=d^{1/4}$, using either $n b^2\le d^{1/2}\ln(2d)$ or $\ln(2+|b|)\gg\ln(2d)$. Thus the actual unprojected single-frequency amplitudes pass this necessary degree test. The positive-density example violates the displayed moment estimate at $n=h$. Bounding the full projected tests simultaneously for algebraic input, or proving the signed correlation bound directly, remains open.
