# The sharp radius for a fixed number of unsigned power walk tests

Put $n=\lceil\log_2p\rceil$ and $\Phi_x(h)=n^{-1}\sum_{j<n}\exp(2\pi i h x^j/p)$. Restrict to $x$ of multiplicative order greater than $2n^2$. For a fixed positive integer $k$, set
```math
 r_p(k)=\min_{U\subseteq\mathbb F_p^\times,\ |U|=k}
            \ \max_{x,\ h\ne0}\ \min_{u\in U}|\Phi_x(hu)|.
```
The directions in $U$ must work at every eligible $x$. All moduli in the maximum are less than one since $x\ne1$. Over nontorsion algebraic units $\alpha$ define
```math
 T_k=\sup_\alpha \frac{(\ln(2)/k-\ln M(\alpha))_+}{[\mathbb Q(\alpha):\mathbb Q]}.
```
Then
```math
                \limsup_{p\to\infty}\frac{-\ln(1-r_p(k))}{2n}=T_k.      \tag{1}
```
In fact for each $t>T_k$ a random $k$-set works with probability tending to one at radius $1-e^{-2nt}$, in the sense that no nonzero dilate of it lies in the outer annulus at any eligible multiplier. For $0<t<T_k$, arbitrarily large primes admit a single eligible multiplier at which every $k$-set has a successful nonzero dilate. The question of a positive uniform Mahler gap is equivalent to $T_k=0$ for some finite $k$. [The test at inverse word length](one-multiplicative-pattern-testing-every-unsigned-power-walk-at-a-prime.md)

## The upper bound and the constant frequency

Write $`A_x(t)=\{h\ne0:|\Phi_x(h)|\ge1-e^{-2nt}\}`$. For fixed $t>0$, only $O_t(1)$ multipliers can have $A_x(t)\ne\varnothing$. At each such multiplier a marked nontorsion unit polynomial $P$ of degree $d=O_t(1)$ and logarithmic measure $H<\ln2$ satisfies
```math
 n(H+dt)\le\ln p+O_t(\ln n),\qquad
 \frac{1+|A_x(t)|}{p}
   \le \exp\big(-\min(\ln p,n(H+dt))+O_t(\ln n)\big).                \tag{2}
```
For the first estimate the existence of a nonzero frequency matters. Here are the cutoff details. At such a frequency the $n-1$ centered residues $[(x-1)hx^j]_p/p$ have sup norm at most $\rho=\sqrt n e^{-nt}$ by differencing adjacent phases. To obtain a recurrence, use the weaker precision $\sqrt n e^{-nt'}$, where $t'=\min(t,\ln(2)/4)$. Pigeonholing coefficient choices up to $\lfloor e^{nt'}/(2l\sqrt n)\rfloor$ on $l>\ln(2)/t'$ sites gives a modular relation of degree less than $l$ which applies without wraps, with content less than $p$. The argument with the Hankel determinant and the minimal recurrence then gives a single monic irreducible unit $P$ at all nonzero starts. There are finitely many candidates because the degree is bounded and $M(P)<2$, and each has at most $d$ roots modulo $p$. At the actual precision $\rho$ the determinant bound is $`M(P)^{n-2d}\le p(2\sqrt d\,\rho)^d`$; this gives the first estimate. Packing the recurrence space gives the second. [Recovery and packing of the narrow differenced segments](the-degree-cost-of-the-outermost-eigenvalues-of-the-unsigned-power-walk.md#one-nonconstant-frequency-determines-a-marked-unit)

If $t>T_k$, every candidate satisfies $H+dt\ge\ln(2)/k+t-T_k$. Indeed when $H<\ln(2)/k$ this follows from the definition and $d\ge1$, and otherwise it follows directly. For $k=1$ the first inequality in (2) precludes any nonzero frequency at all. For $k\ge2$, both $\ln(2)$ and $H+dt$ exceed $\ln(2)/k$ by a fixed margin. For a uniform $k$-set $U$, the expected number of its nonzero dilates contained in $A_x(t)$ is at most
```math
 (p-1)\left(\frac{|A_x(t)|}{p-1}\right)^k
 \le p\left(\frac{1+|A_x(t)|}{p}\right)^k.
```
By (2) this tends to zero exponentially. Summing over the bounded number of multipliers having a nonzero frequency proves the upper statement.

## All patterns at one fixed reducing unit

If $0<t<T_k$, fix a nontorsion unit with $k(H+dt)<\ln2$. Take its arbitrarily large eligible reductions $x$. Let $S$ consist of all frequencies whose vector of phases $hx^j/p$ has Euclidean norm at most $c\sqrt n e^{-nt}$ modulo one, measuring each coordinate by its distance to the nearest integer. For a small enough absolute $c>0$, $`S-S\subseteq A_x(t)\cup\{0\}`$ by the triangle inequality and $`1-\cos(2\pi v)\le2\pi^2\|v\|^2`$. The centered ellipsoid in the unit's power basis gives
```math
                   |S|/p\ge\exp[-n(H+dt)-O_{\alpha}(1)] .
```
Indeed its lattice covolume is $1/p$, and the square root of the power Gram determinant is at most $n^{d/2}e^{(n-1)H}$. Averaging translates of the half ellipsoid and subtracting one point gives the lower bound. [Lattice count at the centered frequencies](the-degree-cost-of-the-outermost-eigenvalues-of-the-unsigned-power-walk.md#upper-and-lower-counts-at-the-same-mark)

Write $W(h)=|S\cap(h+S)|/|S|$. Its Fourier coefficients are nonnegative, the constant coefficient is $|S|/p$, and $0\le W\le W(0)=1$. For any $k$ nonzero directions, the constant term in the product of $W(hu)$ is at least $(|S|/p)^k$. Therefore the number of nonzero successful dilations is at least $p(|S|/p)^k-1$, which tends to infinity. This proves the lower statement. Taking $t$ on each side of $T_k$ proves (1), including the case $T_k=0$.

## The first three thresholds and the behavior for large k

Let $\theta=1.324717957\ldots$ be the plastic number and $\tau=1.176280818\ldots$ Lehmer's Salem number. The thresholds are
```math
 T_1=\frac{\ln2-\ln\theta}{3},\qquad
 T_2=\frac{(\ln2)/2-\ln\theta}{3},\qquad
 T_3=\frac{(\ln2)/3-\ln\tau}{10}.
```
For $A(t)=\inf_\alpha(\ln M(\alpha)+t\deg\alpha)$, the threshold is where $A(t)$ reaches $\ln(2)/k$, provided it starts below there. In all three cases the proposed crossing is above $\ln(\tau)/46$. In that range the known degree bounds give $\min(\ln2,A(t))=\min(\ln2,\ln\tau+10t,\ln\theta+3t)$. The two lines cross at $(\ln\theta-\ln\tau)/7$, below the first two proposed thresholds and above the third. Beyond the first crossing with $\ln2$, $A$ increases at least as fast as $t$. [Certified degree envelope, using Mossinghoff–Rhin–Wu and Smyth](the-sharp-count-of-almost-invariant-characters-at-exponential-tolerance.md#the-two-explicit-powers)

For $F(v)=(\ln v/\ln\ln v)^3$ on large arguments, put $F(+\infty)=+\infty$ and use $1/0=+\infty$. Define $\mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)$. Then
```math
                    \liminf_{k\to\infty}\frac{F(1/T_k)}{k}
                                   =\frac{\mathcal D}{\ln2}.             \tag{3}
```
Whenever $T_k>0$ the supremum is attained. Candidates giving at least half the supremum have bounded degree and bounded measure, so are finite in number. For a maximizing unit we have $H<\ln(2)/k$ and $d\le\ln(2)/(kT_k)$. Along any unbounded sequence of such $k$, bounded-degree finiteness gives $d\to\infty$. For any fixed $A_0<\mathcal D$ we obtain $F(1/T_k)\ge F(d)\ge A_0/H>A_0 k/\ln2$ eventually. This includes divergence when $\mathcal D=+\infty$ by choosing arbitrarily large $A_0$.

If $\mathcal D<\infty$, take units of degrees $d\to\infty$ with $F(d)H\to\mathcal D\ge9/4$. For fixed $0<\epsilon<1$ choose $k=\lfloor(1-\epsilon)\ln(2)/H\rfloor$. Then $T_k\ge\epsilon H/((1-\epsilon)d)$. The positivity of the arithmetic coefficient gives $1/H=O(F(d))$, so $F(1/T_k)\le(1+o(1))F(d)$. Divide by $k$ and let $\epsilon\downarrow0$ to obtain the reverse inequality. Formula (3) permits every $T_k$ to remain positive while tending rapidly to zero. It leaves open whether any finite $k$ has $T_k=0$.
