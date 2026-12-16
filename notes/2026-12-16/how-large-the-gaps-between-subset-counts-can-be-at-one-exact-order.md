# Gaps between ordinary subset counts at one multiplicative order

For an odd prime $p$, put $n=\lceil\log_2p\rceil$. Let $Y_m(x)$ count the distinct subset sums of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$. For an order $r\mid p-1$ consider the finite set of real numbers $\{\ln Y_n(x):\operatorname{ord}_p(x)=r\}$. All the counts use the original binary width. Write $K(t)=-\ln(1-e^{-t})$ for $t>0$ and set
~~~math
 \Phi(v)=\min_{t>0}\left(t+24v\int_0^{1/v}K(tu)\,du\right),
 \qquad 0<v\le1 .
~~~
Let $A(p,x)$ count the 24-colored partitions of $n^2$ using those sizes $m$ at which $\lceil\log_2 Y_m(x)\rceil$ increases, starting with $Y_0=1$. This is a single coefficient of the reciprocal of the Euler product formed from the binary threshold crossings. [Coefficient definition and bounds](a-partition-coefficient-at-the-square-of-the-binary-width.md)

Here is an unconditional instance. Write $\tau=1.17628\ldots$ for the degree-ten Salem benchmark. Prescribe any closed interval $I$ of positive length inside $(\ln\tau,\ln2)$ and any such interval $J$ inside $(\Phi(\log_2\tau),\Phi(1))$. At a positive proportion of primes in **every** sufficiently large binary dyad there is one exact order $r>\sqrt p$ dividing $(p-1)/4$ with the following properties.

* Every point of $nI$ is within $O_I(\ln\ln n)$ of some $\ln Y_n(x)$ of that order. For any prescribed $s>0$, the mean $s$th power of the distance over $nI$ is $O_{I,s}(1)$.
* Every point of $nJ$ is within $O_J(\ln n)$ of some $\ln A(p,x)$ at the **same** order.

The constants and the retained prime proportion may depend on the fixed intervals and moment. The multipliers can vary with the target value. If the uniform positive gap fails, the same conclusions hold for **any** compact intervals inside $(0,\ln2)$ and $(0,\Phi(1))$, respectively, at orders $r>p^{1-\xi}$ dividing $(p-1)/D$ for any fixed $0<\xi<1$ and positive integer $D$. The witnesses can all be required to have no signed return on $w$ or fewer original sites, for any fixed $w$.

## The continuous curve from one algebraic unit

Fix a nontorsion algebraic unit $\alpha$ with minimal polynomial $P$, degree $d$, and log measure $H$. Define $s_m$ as its number of distinct native binary sums at width $m$, with $s_0=1$. Interpolate $\log_2s_m$ linearly at nonnegative real arguments to get $f$. Its slopes are in $[0,1]$. Its limiting slope in the sense of $f(v)/v$ is $h=\inf_{m\ge1}(\log_2s_m)/m$, by concatenation. In particular $h\le H/\ln2$ by the conjugate-box estimate. Choose an integer $\ell$ such that some conjugate of $\alpha^\ell$ has modulus at least two. The positions spaced $\ell$ apart are dissociated by their leading term, so $f(v)\ge v/\ell$.

There is an integer $u_0>0$ such that $P(T^j)$ is irreducible whenever $(j,u_0)=1$. Indeed choose a homomorphism from the units of $\mathbb Q(\alpha)$ to $\mathbb Z$ nonzero on $\alpha$ and let $u_0$ be its absolute value there. If $\gamma^j=\alpha$ and its relative degree is $e\le j$, the norm of $\gamma$ is a unit whose $j$th power is $\alpha^e$. Thus $j\mid e$. For $c=j/n$, the number of native sums at $\gamma$ at any width $m$ is exactly
~~~math
 U_{j,m}=2^{j f(m/j)} .
~~~
Grouping the positions by their residues modulo $j$ makes the lane values independent coordinates in the basis $1,\gamma,\ldots,\gamma^{j-1}$. In particular $n^{-1}\ln U_{j,n}=(\ln2)c f(1/c)$. This continuous function tends to $h\ln2$ as $c\downarrow0$ and equals $\ln2$ at $c=1$. It is piecewise affine with finitely many pieces on every $[c_0,1]$, $c_0>0$. [Lane product and native box bound](../../research/lehmer-mahler-measure/binary-sums-at-power-preimages-of-a-fixed-unit.md)

## Comparing all widths up to a fixed multiple of the binary width

In a dyad $X=2^{n-1}<p<2X$, fix $C\ge1$. Outside a relative proportion $o(1)$ of its primes, simultaneously for every allowed $j\le n$, every scalar root $x$ of $P(T^j)$ and $1\le m\le Cn$, one has
~~~math
       \frac{U_{j,m}}{1+U_{j,m} n^5/X}\le Y_m(x)\le\min(p,U_{j,m}).       \tag{1}
~~~
To see this, choose one binary word per distinct native sum and sample two representatives independently and uniformly. The native equality probability is exactly $1/U_{j,m}$. Each other pair has a difference $F$ with nonzero integer norm at $\gamma$ and
~~~math
        \ln |N F(\gamma)|\le dj\ln(2m)+(m-1)H .
~~~
If the pair agrees at $a$ scalar roots modulo $p$, the norm is divisible by $p^a$. Indeed the cokernel of multiplication by the difference on the integral power order maps onto one copy of the residue field for each of those roots, by the Chinese remainder theorem. Sum over dyadic primes and roots, and take the expectation. The total excess collision probability over the native diagonal is $O_{\alpha,C}(\ln n)$ for each $(j,m)$. There are $O_C(n^2)$ pairs of indices. Thus the primes with any excess greater than $n^5/X$ number $O_{\alpha,C}(X\ln n/n^3)=o(X/\ln X)$. Cauchy–Schwarz gives (1). In particular, uniformly when $U_{j,m}\le p^{1-\epsilon}$ for fixed $\epsilon>0$, one has $Y_m(x)/U_{j,m}=1-o(1)$.

## A whole interval at one order

Suppose on a lower proportion $\lambda>0$ of the primes in each large dyad there is a reduction $z$ of $\alpha$ of order $r>n$. The same argument permits a fixed finite list of source units, with one source selected at each prime. Apply the estimates to the whole list and use the product of their $u_0$ in the coprimality condition. On a fixed positive proportion of those primes the integers $j\le n$ coprime to $u_0(p-1)$ meet every subinterval of $[c_0 n,n]$ of length $C_1\ln\ln n$. For a fixed $s>0$ their mean $s$th power distance from integer positions in this range is bounded. The estimates hold throughout a prescribed compact subinterval of $(0,n)$ as well, by rescaling the endpoints. [Coprime index estimates and their range of sharpness](gaps-between-power-indices-coprime-to-a-shifted-prime.md)

For each such $j$ there is a unique $j$th root $x$ of $z$ in $\mathbb F_p$. It has the same order $r$, and different indices give distinct roots since $r>n$. Choose $c_0$ so that $c\mapsto(\ln2)c f(1/c)$ on $[c_0,1]$ traverses an open interval containing $I$. Any target in $nI$ comes from a real index on this curve. Moving to a nearby admissible integer index costs $O(\ln\ln n)$ in the unnormalized logarithm, since the finitely many slopes are bounded. Throughout a neighborhood of the target band the native counts are $\le p^{1-\epsilon}$ for some fixed $\epsilon>0$, so (1) changes this logarithm by $o(1)$. For the moment estimate, partition the target interval among the images of the finitely many nonconstant affine branches. Pull back integration on each branch to the real indices, incurring its constant absolute slope. The discrete nearest-index moment also bounds the corresponding real integral after rounding and enlarging the fixed interval of indices. Division by $|nI|$ gives the claimed bounded moment. The finitely many endpoints do not affect the integral. In fact the same primes work for all fixed moments: if $d(y)$ denotes the distance from $y$ to the log support sizes, the mean of $\exp(\kappa d(y)\ln(2+d(y)))$ over $nI$ is bounded for some $\kappa>0$. The affine change of variables only rescales the distance by a bounded factor and adds $O(1)$, so this follows from the corresponding exponential moment for indices.

## The partition coefficient along the same curve

For $c_0\le c\le1$ define
~~~math
 B_c(v)=\min\{1,c f(v/c)\},\qquad
 \Psi(c)=\min_{t>0}\left(t+24\int_0^\infty K(tv)\,dB_c(v)\right).
~~~
Each $B_c$ equals $v$ on $[0,c_0]$, has slopes in $[0,1]$ and equals one for $v\ge\ell$. On the density-one set in (1), with a further density-zero deletion, uniformly over $j/n=c\in[c_0,1]$ and the indicated roots,
~~~math
                      \ln A(p,x)=n\Psi(c)+O_{\alpha,c_0}(\ln n).         \tag{2}
~~~

Here are details for the errors in extracting one coefficient. Let $k_m=\lceil\log_2Y_m(x)\rceil$. From (1) with $C=\ell+1$ one has $k_{\lfloor nv\rfloor}=nB_c(v)+O(\ln n)$ throughout $[0,\ell+1]$, and hence also beyond it by monotonicity and $k_m\le n$. For some fixed $b<\min(c_0,1/4)$ one has $k_m=m$ through $bn$. In fact the $O(3^{bn})$ signed differences at these widths have degree below $j$ and hence nonzero native norm unless identically zero. Summing the prime factors of these norms over all $j\le n$ with $j\ge c_0 n$ excludes $O_\alpha(3^{bn}n^{O(1)})=o(X/\ln X)$ primes. Thus the discrepancy on $0\le v\le b$ comes only from rounding.

The minimizing $t=t_c$ solves $24\int v/(e^{tv}-1)\,dB_c(v)=1$. This derivative condition has a unique solution, lying in a fixed compact subinterval of $(0,\infty)$ uniformly in $c$ because the first $c_0$ of the density is one and the total mass is one. At $e^{-t/n}$ the log partition product differs from $24n\int K(tv)\,dB_c(v)$ by $O(\ln n)$. On $[0,b]$ this is the ordinary decreasing Riemann sum for a logarithmic singularity. Above $b$ the cumulative error is $O(\ln n)$ and partial summation costs bounded total variation. The product over all available sizes is finite with exactly $n$ such sizes, since adding each nonzero power strictly enlarges any proper support in the prime cyclic group until the entire group is reached.

Under the tilted partition law the $24n$ multiplicities are independent geometric variables. The mean weight is $n^2+O(n\ln n)$ by partial summation with the bounded decreasing function $v/(e^{tv}-1)$ and the equation for $t$. The variance is comparable to $n^3$, using the available sizes in $[bn/2,bn]$ for the lower bound. Each summand has variance $O(n^2)$ and absolute third centered moment $O(n^3)$ uniformly, by its geometric law and the compact range of $t$. Berry–Esseen therefore gives probability $\gg(\ln n)/\sqrt n$ to the interval $[n^2-n\ln n,n^2]$. Its standardized endpoints differ by a quantity comparable to $(\ln n)/\sqrt n$ and both tend to zero. The coefficient upper bound follows by evaluation at $e^{-t/n}$. For the lower bound undo the tilt on this interval and use monotonicity of the coefficients from the available size one. The log loss is $O(\ln n)$, proving (2). [Partition saddle estimate and Berry–Esseen reference](a-partition-coefficient-at-the-square-of-the-binary-width.md#the-coefficient-at-reductions-of-a-fixed-salem-number)

The function $\Psi$ is Lipschitz on each $[c_0,1]$. Indeed $c f(v/c)$ is uniformly Lipschitz in $c$ there for $0\le v\le\ell$, the profiles coincide for $v\le c_0$ and $v\ge\ell$, and the kernel on the remaining compact interval has bounded total variation uniformly at the minimizing parameters. At $c=1$ the profile is $\min(v,1)$, giving $\Psi(1)=\Phi(1)$. As $c\downarrow0$ the profile converges pointwise to $\min(hv,1)$ and $\Psi(c)\to\Phi(h)$. For this last limit the minimizers remain bounded above by evaluating at one. They remain bounded away from zero since all profiles have mass one on $[0,\ell]$. The bound $B_c(v)\le v$ handles the kernel singularity uniformly at the origin by partial summation. Thus compact convergence of the pressures follows by dominated convergence. The function $\Phi$ increases with $h$, by ordered cumulative counts and the decreasing kernel, and $\Phi(h)\le4\pi\sqrt h$ by extending the upper limit of its integral to infinity.

Continuity now supplies a compact interval of indices whose image contains any fixed $J$ interior to $(\Phi(h),\Phi(1))$, with room on either side. Approximation by admissible $j$ costs $O(\ln\ln n)$ in $n\Psi$, and (2) gives the asserted $O(\ln n)$ bound for log coefficients.

## Where the modular partition rate first falls below its full value

Suppose the first native binary collision is at width $b+1$ and set $e=b+1-\log_2s_{b+1}$. Then $0<e<1$, since adding a nonzero element to a finite subset in characteristic zero strictly enlarges it under union with its translate. The profile equals $\min(v,1)$ exactly when $c\ge1/b$. For $c<1/b$ it falls strictly below that profile on $(bc,\min((b+1)c,1))$. Consequently $\Psi(c)=\Phi(1)$ exactly for $c\ge1/b$, and the deficit immediately below the transition is quadratic. Put $z=1-bc$. As $z\downarrow0$,
~~~math
 \Phi(1)-\Psi(c)=
 \frac{12e}{1-e}\frac{t_*}{e^{t_*}-1}\,z^2+O_\alpha(z^3),
 \qquad 24\int_0^1\frac{v}{e^{t_*v}-1}\,dv=1.                          \tag{3}
~~~
Indeed on the first deficient piece the slope of $B_c$ is $1-e$. For $c$ close enough to $1/b$ this piece reaches one. The cumulative difference $\min(v,1)-B_c(v)$ is then a triangle on $[1-z,1+ez/(1-e)]$ with height $ez$ at one. Partial summation expresses the pressure difference at a fixed $t$ as the integral of this triangle against $24t/(e^{tv}-1)$. Its area is $ez^2/(2(1-e))$. The kernel and its first derivatives are bounded uniformly near $(t_*,1)$, giving (3) at fixed $t_*$. The derivative with respect to $t$ of the same integral is $O(z^2)$ locally. The full pressure has strictly positive second derivative there, and the minimizers converge to $t_*$ by uniform convergence on a compact range and uniqueness. The mean value theorem now gives $t_c-t_*=O(z^2)$ and moving the minimum changes the expansion only by $O(z^4)$. For any fixed $c<1/b$, positivity of the difference integrated at $t_*$ gives strict inequality.

For the degree-ten benchmark $b=10$ and $s_{11}=2044$. Through width ten a nonzero word difference has degree below the minimal polynomial. At width eleven the only possible differences are the two signs of the monic benchmark polynomial. Its two zero-coefficient sites give four disjoint pairs of equal words among $2048$. Thus $e=\log_2(512/511)$. On the positive proportion of primes supplied in each large dyad by the benchmark construction, choose admissible $j$ within $O(\ln\ln n)$ of $(n/10)(1-n^{-1/4})$. The resulting multiplier and a second admissible multiplier with $j/n>1/10$ have the same order $r$. If $A_{\rm below}$ and $A_{\rm full}$ are their two partition counts, (2) and (3) give
~~~math
 \ln A_{\rm full}-\ln A_{\rm below}
       =\left(\frac{12e}{1-e}\frac{t_*}{e^{t_*}-1}+o(1)\right)\sqrt n .
~~~
The $O(\ln n)$ coefficient errors are smaller than this difference. This locates and measures a drop of the finite cyclic generating function at an actual order. Whether a drop occurs in the unrestricted minimum-score series is the separate arithmetic comparison.


## A hole that would prove a positive gap

For $\alpha=\tau$ the benchmark prime construction supplies the required positive proportion with order $>\sqrt p$ dividing $(p-1)/4$. Under failure of the uniform gap, take the fixed finite list in the high-order construction with $H$ as small as needed for both bands. It gives the order $>p^{1-\xi}$ and the divisibility by $(p-1)/D$, simultaneously with the absence of any prescribed bounded-weight native return. At the irreducible radical preimages, grouping a signed difference of weight $\le w$ by its exponent modulo $j$ then rules out native returns at that weight. Through width $n$ there are only $O_w(n^w)$ such differences, so a norm sieve over $j\le n$ and the fixed source list excludes only $n^{O_w(1)}$ dyadic primes with an extra return. This proves both assertions. [Positive-proportion benchmark construction](ordinary-binary-growth-detected-by-sparse-lists-of-large-power-strides.md#a-discriminant-prefix-within-logarithmically-many-widths-of-saturation) · [Finite high-order source list and sparse exclusion](a-partition-coefficient-at-the-square-of-the-binary-width.md#orders-above-a-fixed-power-and-sparse-exclusions)

In particular, fix $0<a<b<\ln2$ and put $I=[a,b]$. It suffices on density-one primes to find, at **each** order $r>p^{0.99}$ dividing $(p-1)/4$, a subinterval of $nI$ of length $\omega(\ln\ln n)$ containing no log support size from that order. The growth of this length divided by $\ln\ln n$ must be uniform in $r$. Equivalently as an existential criterion, one may choose $a,b$ small enough under a positive gap since the published finite-field theorem then gives no such small supports. For the coefficient version the scale of a sufficient hole is $\omega(\ln n)$ in $nJ$ for some $J\subset(0,\Phi(1))$. Under a positive gap, $\ln A(p,x)\ge(\ln2)k_n\ge\ln Y_n(x)$ allows a small fixed coefficient band as well. The available norm and coprime-index estimates fill bands above the rate of a fixed source. An unconditional hole low enough to prove a gap remains unknown. [Finite-field growth formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## One prescribed count across many primes, with a shrinking error

Fix an integer $q\ge3$. Suppose there is a nontorsion unit with native log support rate $h\ln2<1/q$. For every $\theta<1/3$ with $\theta>0$, there are infinitely many binary widths $n$ and **one integer $V_n$ per such width**, satisfying
~~~math
                  |\ln V_n-n/q|<n^{-\theta},                              \tag{4}
~~~
such that at a fixed positive proportion of the primes $2^{n-1}<p<2^n$ some multiplier $x$ of order $r>\sqrt p$ dividing $(p-1)/4$ has $Y_n(x)=V_n$ exactly. All prime divisors of all the $V_n$ belong to a fixed finite set. In particular (4) holds unconditionally for $q=3,4,5,6$ by taking $\alpha=\tau$, since $\ln\tau<1/6$.

Choose $0<c<1$ on the source curve with $(\ln2)c f(1/c)=1/q$. This $c$ is irrational: at rational $c$ the exponential of the left side is a product of two integer counts to rational powers, whereas $e^{1/q}$ is transcendental. Put $k=\lfloor1/c\rfloor$. Matomäki's theorem at the irrational rotation $1/c$ gives infinitely many prime indices $j$ such that $\|j/c\|<j^{-1/3+\epsilon}$. Take $n$ to be the nearest integer to $j/c$. The indices $j/n$ stay in the interior of the same affine piece. Its bounded slope gives $|\ln U_{j,n}-n/q|=O_c(n^{-1/3+\epsilon})$. Choose $\epsilon<1/3-\theta$. Explicitly $V_n=U_{j,n}=s_k^{(k+1)j-n}s_{k+1}^{n-kj}$, proving the fixed prime-divisor assertion. [Matomäki, The distribution of $\alpha p$ modulo one, Theorem 1](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/abs/distribution-of-p-modulo-one/88B4CE39F31E14A859F0617B36AB63F9)

For the fixed source take primes splitting completely in the normal closure of $\mathbb Q(\alpha,\zeta_4,\alpha^{1/4})$. There is a fixed positive proportion of these in every large dyad, and the square-root order bound for reductions of a fixed unit discards only relative proportion $o(1)$. Their source orders divide $(p-1)/4$. Remove also $p\equiv1\bmod j$, which costs proportion $O(1/j)$ by Brun–Titchmarsh since $j$ is prime and $j\asymp n$. Eventually $j\nmid u_0$. The unique $j$th root $x$ of a chosen source reduction now has the same order. To get the exact count, sum the prime divisors of the nonzero norms of differences of the $V_n$ representatives in (1). At most $O_\alpha(V_n^2\ln n)$ dyadic primes have any collision between them at any root. This costs relative proportion $o(1)$ since $2/q\le2/3<\ln2$. Every remaining root therefore gives exactly $V_n$. The separation of the representative pairs strengthens (1) throughout any fixed band below $(\ln2)/2$. [Square-root order bound and splitting construction](a-partition-coefficient-at-the-square-of-the-binary-width.md#many-near-equalities-at-one-exact-order)

Consequently the uniform positive gap is equivalent to the existence of **one** integer $q\ge3$ for which the primes admitting an $x$ as above with
~~~math
                   |\ln Y_n(x)-n/q|<n^{-1/4}
~~~
have relative density zero. Under a positive gap the finite-field lower bound gives this for all sufficiently large fixed $q$. Under failure there is a source of log measure smaller than $1/q$ for each prescribed $q$, and the positive proportions in (4) along infinitely many dyads contradict density zero. This uses the full binary width $n$. Earlier perfect-power tests concern exact powers at a shorter modular width and integer counts at the native width. [Earlier arithmetic windows](../2026-12-14/perfect-powers-in-one-interval-of-ordinary-subset-counts.md) · [Finite-field growth theorem](https://arxiv.org/pdf/1810.13363#page=3)
