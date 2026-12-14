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

## A family satisfying every powered discriminant norm ceiling

The obstruction survives the entire family of norm bounds $`\|v_j\|^2\le d(\ln(2d)+1/2+2j\tau)`$ with some $\tau\to0$. We retain just one negative block of size $-d$. This time the necessary degree follows from accumulating simultaneous tests on distinct cyclotomic factors. The example concerns positive circle densities. It lacks the integral resultant divisibilities that supply the negative comparisons at all 21 primes.

Use $L,N,q,l,H$ as above and take $2J$ distinct primes $h$ in $[N,1.1N]$, with $J=\lfloor L^{1/2}\rfloor$. Assign signs $\varepsilon_h$, half of each sign. With $b=L^{1/3}$ and $s=d/(b\sum_h D_{lh}^{-1})$, prescribe

```math
           m_h=qb\varepsilon_h/D_h,\qquad
           m_{lh}=-s\varepsilon_h/D_{lh}.
```

All other positive-frequency moments vanish. The low moments have magnitude $O(dL^{-2/3})$ each, the high ones $O(dL^{-5/6})$ each, since $s=O(L^{1/6})$. The density $d+2\sum m_n\cos(n\theta)$ divided by $d$ is consequently $1+O(L^{-1/6})$ uniformly. At $j=1,l$, the inequality $D_{n/j}\le j/n$ on the occupied frequencies divisible by $j$ shows $`\|v_j\|^2=O(dL^{1/6})`$. At $j=h$ or $j=lh$ for an occupied prime, there are at most two terms in the norm and their sum is $O(d^2L^{-4/3})$. Every other $j$ has zero norm, since it divides none of the occupied frequencies. Thus $\tau=C L^{-1/3}$ with an absolute $C$ sufficiently large gives the asserted norm bounds for all $j$.

At every small order $u\le H$, the sums $c_u(h)$ are constant over the occupied primes and the sums $c_u(lh)$ are also constant. The signs in each block cancel, so $Q$ fixes both block vectors. Only $v_l$ contributes to $\bar v$, and $v_l$ is supported on the low block. As before $C_I=-bs\sum_hD_{lh}^{-1}=-d$ for the low block $I$, with all other correlations zero. The associated test for the union of the negative blocks is

```math
            U(\theta)=b\sum_{h}\varepsilon_h\sum_{\ell}\cos(\ell h\theta).
```

Its complete small-grid averages vanish because divisibility of $\ell h$ by $u\le H$ is independent of $h$.

We show that for any fixed additive error $\epsilon>0$ a certificate needs total degree

```math
                       T\gg_\epsilon d\,\frac{L^{1/6}}{\ln L}.         \tag{4}
```

We may assume $T\le dL$. For every positive-sign prime $h$ and every squarefree $m\le c_\epsilon b$ with $\mu(m)=-1$ and no prime divisor in $[101,199]$, test the orbit of order $M=hm$. Distinct choices of $(h,m)$ give distinct $M$, since the prime $h$ exceeds all the $m$ under consideration. There are $\gg_\epsilon b$ choices of $m$. Indeed a positive fraction of odd integers are squarefree and avoid the 21 primes even as a fraction of all integers: the deletions cost at most $(\sum_{j\ge3,\ j\ {\rm odd}}j^{-2}+21/101)x+O(1)$ through $x$, which is less than $x/2$ by an absolute margin for large $x$. From each survivor $u\le c_\epsilon b/2$ choose $u$ or $2u$ to obtain the negative Möbius sign.

Take $1-\rho=b/(16(T+d)\varphi(m))$. The smoothed primitive average of the frequency $\ell h$ is $-\rho^{\ell h}/\varphi(m)$ by multiplicativity of Ramanujan sums. At every other occupied $h'$ the corresponding absolute average is at most $1/((h-1)\varphi(m))$. Since $\ell h(1-\rho)=O(b/L)=o(1)$ and $J/h=o(1)$, uniformly over the chosen pairs,

```math
             J_{M,\rho}(U)\le -\frac{q b}{2\varphi(m)}
```

for large $d$. Decrease the fixed $c_\epsilon$ so that this depth exceeds the additive error and the smoothing loss with an absolute fraction to spare. Indeed $-T\ln\rho/2\le b/(16\varphi(m))$ eventually.

Now use (2) with $k=1$, keeping the self-discriminant term which was dropped there. Its refined right side is at least

```math
  -\epsilon+\tfrac12 T\ln\rho+
  h_M\left(\ln(1-\rho)+
          \frac{\ln|\mathop{\mathrm{disc}}\Phi_M|}{\varphi(M)}\right).
```

The standard cyclotomic discriminant formula gives $`\ln|\mathop{\mathrm{disc}}\Phi_M|/\varphi(M)=\ln M-\sum_{p\mid M}\ln(p)/(p-1)\ge\ln h-\ln(h)/(h-1)`$. The omitted prime contributions are nonnegative. Hence the loss per copy is at most $\ln(16(T+d)\varphi(m)/(bh))+O(1)=O_\epsilon(\ln L)$, using $T\le dL$, $h\asymp d/L$ and $m\le c_\epsilon b$. It follows that $h_M\gg_\epsilon b/(\varphi(m)\ln L)$. Each pair costs at least $\varphi(M)h_M\gg_\epsilon hb/\ln L$ in degree. Summing over $J$ positive signs and their $\gg_\epsilon b$ orders gives $T\gg_\epsilon J(d/L)b^2/\ln L$, which is (4). Thus passing the necessary single-frequency tests and the genuine numerical norm ceilings does not control this pooled degree charge. [Cyclotomic discriminant formula](https://leanprover-community.github.io/mathlib4_docs/Mathlib/NumberTheory/NumberField/Cyclotomic/Basic.html#IsCyclotomicExtension.Rat.natAbs_discr)
