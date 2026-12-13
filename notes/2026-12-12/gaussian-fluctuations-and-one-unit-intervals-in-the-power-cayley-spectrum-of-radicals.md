# Gaussian fluctuations and one-unit intervals in the power Cayley spectrum of radicals

On $C_p$, let $x$ be a nonzero multiplier and $n=\lfloor\log_2p\rfloor$. At the additive character $h$ set
```math
 y_i(h)=\sin^2(\pi h x^i/p),\qquad Y(h)=\sum_{i\lt n}y_i(h),\qquad
 F(h)=1\quad\text{or}\quad F(h)=\prod_{i\lt n}(1-y_i(h)).
```
The normalized lazy Laplacian has eigenvalues $Y(h)/n$. The second weight is the squared Fourier transform of the ordinary binary endpoint law. Fix a nontorsion algebraic unit $\beta$ and a block length $m\ge1$. There is a positive-relative-density family of primes with marks $x$ of order greater than $p^{1/3}$ on which a finite block determines the spectrum in one unit interval. For the unweighted plastic cubic at block length four, for example,
```math
 \#\{h:|Y(h)-n/4|\le1/2\}
                    =p^{0.676284652919287566969\ldots+o(1)}.              \tag{1}
```
This is the fixed quarter-energy test at these high-order marks. A power saving uniform over all high-order marks on a density-one set of primes remains open. [The unit-interval test for Lehmer](counting-one-unit-interval-in-the-power-cayley-spectrum.md)

## The finite block and the exact center

On the character torus of $\mathbb Z[\beta]$ with Haar probability, define $y_i=(1-\mathop{\rm Re}\chi(\beta^i))/2$. On a block of length $r$ use the corresponding $Y_r,F_r$. Write
```math
 Z_r(s)=\mathbb E[F_r e^{-sY_r}],\qquad A_r(s)=-(\ln Z_r)'(s),\qquad
 V_r(s)=(\ln Z_r)''(s).
```
Here $A_r,V_r$ are the mean and variance of $Y_r$ in the tilted probability law. Every $V_r(s)>0$: $Y_r$ is continuous, equals zero at the identity and is positive on a nonempty open set. The tilted weight is positive almost everywhere since every nonzero power has infinite additive order.

On each dyad $2^n\le p<2^{n+1}$ take two distinct prime candidates $\ell$ just below $(n-\sqrt n)/m$ with $\ell\sim n/m$. For the one selected at a prime put $b=n-m\ell$. Then $b\to\infty$, $b=o(\ell)$, and the radical $\alpha^\ell=\beta$ has $\ell-b$ lanes of length $m$ and $b$ lanes of length $m+1$. Define
```math
 \begin{split}
 Z_n^*(s)&= Z_m(s)^{\ell-b}Z_{m+1}(s)^b,
 \\ M_n(s)&=(\ell-b)A_m(s)+b A_{m+1}(s),
 \\ T_n(s)^2&=(\ell-b)V_m(s)+b V_{m+1}(s).
 \end{split}                                                            \tag{2}
```
Fix $s\ge0$ for which $-m^{-1}\ln Z_m(s)<\ln2$. The assertions below also hold at $s_n\ge0$ tending to such an $s$, using $s_n$ in (2). At $s=0$ the condition for the fair weight holds exactly when two distinct length-$`m`$ words collide. Give the characters the probability weights proportional to $F(h)e^{-sY(h)}$. Their normalizing sum is $`p Z_n^*(s)(1+O(e^{-cn}))`$ for some $c>0$. Uniformly over real $u$,
```math
 \Pr\!\left(\frac{Y-M_n(s)}{T_n(s)}\le u\right)
                      =\Phi(u)+O(n^{-1/2}),                               \tag{3}
```
where $\Phi$ is the standard Gaussian distribution function. In the original weights, on the same primes,
```math
 \sum_{|Y(h)-M_n(s)|\le1/2} F(h)
             \asymp \frac{p Z_n^*(s)e^{sM_n(s)}}{\sqrt n}.                \tag{4}
```
The constants may depend on $\beta,m,s$ and the choice of $F$. The finite center in (2) retains the longer lanes, whose number can exceed $\sqrt n$. If $A_m(s)/m=a$ with $s>0$, the strict variance gives a unique $s_n$ near $s$ such that $M_n(s_n)=an$. For that fixed numerical center the log to base $p$ of (4) tends to
```math
          1+\frac{m^{-1}\ln Z_m(s)+s a}{\ln2}.                            \tag{5}
```

## Simultaneous modular transfer of mixed moments

The radical has degree $\ell$ over $\mathbb Q(\beta)$ for both candidates eventually. Otherwise taking its relative norm and using Bézout makes $\beta$ an $`\ell`$th power in this fixed field for arbitrarily large prime $\ell$, contradicting Northcott's finiteness theorem. Its powers in distinct lanes therefore span disjoint coordinates over $\mathbb Q(\beta)$. Restricting Haar character measure to the direct sum of the lane lattices gives the product of their Haar laws. This proves the independent-block factorization in (2). Choose primes splitting completely in the normal closure of $\mathbb Q(\beta)$ and remove the primes where any reduction of $\beta$ has order at most $2^{(n+1)/3}$. The norms of $\beta^j-1$ through this bound remove only $O_\beta(2^{2n/3})$ primes. At most $1+2^n/(\ell_1\ell_2)=o(2^n/n)$ dyadic integers are one modulo both candidates. At each remaining prime use a candidate coprime to $p-1$ and the unique radical root of the selected reduction. It retains the multiplicative order of that reduction. [Full-degree radical, density and weighted prime sieve](which-finite-block-collision-rates-occur-in-high-order-prime-fields.md#transferring-probabilities-to-primes-at-the-inverse-prime-scale)

Uniform character averages, at the native radical or the marked reduction, send each Fourier monomial to the indicator of its frequency evaluating to zero. Each average of $F(1-Y/n)^k$ for $0\le k\le n^2$ is a combination of these tests with nonnegative coefficients adding to one, since $1-y_i=(1+\cos\theta_i)/2$ has that property and $1-Y/n$ is their average. A monomial tests an integral polynomial $P$ of degree less than $n$ and coefficient one-norm at most $n+k$. Its value, if nonzero natively, has
```math
 \ln|N(P(\alpha))|\le [\mathbb Q(\alpha):\mathbb Q]\ln(2+n+k)
                                    + n\ln M(\alpha)=O_{\beta,m}(n\ln n).
```
Here $M(\alpha)=M(\beta)$ by the full relative degree and all the radical conjugates. Extra modular zeros occur only at dyadic primes dividing this norm. Thus the sum of the probability error over the dyadic primes, maximizing over root labels at each prime, is $O(\ln n)$ per test.

We shall also use fixed nonnegative smooth factors $G$ supported on selected boundary phases. They are products of smooth periodic functions at powers among $\alpha^0,\ldots,\alpha^{J-1}$ and $\alpha^n,\ldots,\alpha^{n+J-1}$ for fixed $J$. For a Fourier index vector $q$ the bound just gains $`O_{\beta,m,J}(n\ln(2+\|q\|_1))`$ in the log norm and the polynomial degree is at most $n+J$. A smooth function has absolutely summable Fourier coefficients even with this logarithmic weight, by integration by parts. Expanding $G$ term by term and summing absolute errors therefore gives $O_{\beta,m,G}(\ln n)$ per test. The choice $G=1$ is included.

For both weights, all $k\le n^2$ and both radical degrees, discard primes with error above $n^7 2^{-n}$ in any such mixed moment with factor $G$. Markov costs only $O_{\beta,m,G}(2^n\ln n/n^5)=o(2^n/n)$ primes. One can include the countable list of boundary factors below, one per positive integer $J$, on the same prime family: at stage $n$ include an initial list growing to infinity slowly enough that the sum of its implied constants is at most $n$ and each norm estimate applies. These exclusions preserve the density of the completely split primes. In particular the moment errors for each fixed $G$ are simultaneously at most $n^7 2^{-n}$ eventually.

## From the moments to a Gaussian at the prime

Write $Z_{x,G}(z)=\mathbb E_h[GF e^{-zY}]$ and use $Z_{\alpha,G}$ for the native average. Expand $e^{-zY}=e^{-nz}\exp(nz(1-Y/n))$. Truncating after $n^2$ and using the mixed moment errors gives, on each bounded subset of the complex plane,
```math
 |Z_{x,G}(z)-Z_{\alpha,G}(z)|\ll_G n^7 2^{-n}e^{n(|z|-\mathop{\rm Re}z)}
                                             +e^{-c n^2\ln n}.           \tag{6}
```
The tail bound follows from $0\le1-Y/n\le1$ and the exponential series. For $G=1$, $`Z_{\alpha,G}(s)=Z_n^*(s)`$. For a fixed boundary factor used below the ratio $`Z_{\alpha,G}(s)/Z_n^*(s)`$ tends to a strictly positive constant. The same statements hold along $s_n\to s$. By the strict cost condition choose $t_0>0$ so that $|s+it|-s$ stays below the cost margin for $|t|\le t_0$. Division in (6) by the two normalizations at $s$ then bounds the difference of the tilted characteristic functions by $O_G(e^{-c' n})$ in this interval. This also gives the stated estimate for the mass at $G=1$.

Under the native law weighted by $GF e^{-sY}$ the lanes are independent, including for the product boundary factors below. All summands are bounded by $m+1$ and the variance $T^2$ satisfies $T^2/n\to V_m(s)/m>0$. The modified native mean $M$ and variance differ from (2) by $O_{m,J}(1)$. For the standardized variable, the Taylor expansion of the log characteristic function at zero yields
```math
    |\phi_\alpha(u)-e^{-u^2/2}|\ll
                n^{-1/2}|u|^3 e^{-c u^2}\qquad(|u|\le c_0\sqrt n).
```
Indeed the sum of cubic remainders is $O(n^{-1/2}|u|^3)$, and a sufficiently small $c_0$ absorbs its real part into the Gaussian exponent. For each fixed $J$ the constants can be chosen independently of $J$ for all sufficiently large $n$, since every lane is uniformly bounded and the limiting variance per site is the same.

In Esseen's smoothing inequality truncate at a sufficiently small fixed multiple of $\sqrt n$ below $t_0 T$. In the integral of $|\phi_x-\phi_\alpha|/|u|$ use the smaller of the exponential error above and $O(\sqrt n |u|)$ from the common bound $0\le Y\le n$, centering both laws at $M$. This part is exponentially small. The native characteristic estimate and the smoothing remainder are $O(n^{-1/2})$. This proves (3), also for each fixed boundary factor about its own native mean and variance. The implied upper bound on $\limsup\sqrt n$ times the distribution-function error can be chosen independent of $J$ by the same variance estimate; the fixed normalization and constants for $G$ only enter the exponentially small comparison.

## Passing from a wide annulus to exactly one unit

Equation (3) first gives a two-sided probability of order $n^{-1/2}$ in any sufficiently wide fixed band near $M_n(s)$, and an upper bound of this order for an interval of length one there. Undoing the tilt gives the upper bound in (4).

To prove the lower bound let $D$ be a fixed sufficiently large integer and $J=5D+2$. For the first $J$ outgoing sites impose $y_i<1/10$, and for the $J$ entering sites impose $4/5<y_{n+i}<9/10$. Take $G$ a product of fixed smooth cutoffs between zero and one, each positive on an open subset of the required range and supported strictly inside it. For large $n$ these $2J$ conditions affect distinct lanes: the outgoing residues are $0,\ldots,J-1$ and the entering ones are $b,\ldots,b+J-1$, as $b\to\infty$ and $b=o(\ell)$. Each cutoff has positive integral in its own tilted block. Its phase is a nonzero character coordinate, Haar on the circle, and the word weight is positive almost everywhere. This gives the strictly positive normalization ratio used in (6).

Under this additional factor, the native mean may be $O_{m,J}(1)$ from $M_n(s)$. The Gaussian probability of $[M_n(s)-3D,M_n(s)-D]$ is nevertheless asymptotic to $2D/(\sqrt{2\pi}T_n(s))$ for every fixed $D,J$. The $J$-independent leading error bound in (3) permits choosing $D$ large enough that the modular tilted probability on this interval is $\gg n^{-1/2}$. Thus the unnormalized $F$-mass of starting characters satisfying the restrictions there is $`\gg p Z_n^*(s)e^{sM_n(s)}/\sqrt n`$, since $G\le1$ and the tilt varies by a bounded factor.

Multiplying a character by $x$ shifts the observed power window by one. For each restricted starting character every one of the next $J$ shifts raises its energy by more than $7/10$ and at most one. The energy crosses $M_n(s)$ within these shifts. One endpoint of the crossing step belongs to the closed interval of radius $1/2$. For the fair weight each step replaces an outgoing factor at most one by an incoming factor at least $1/10$, so the crossing weight is at least $10^{-J}$ times the initial one. For $F=1$ the weights are identical. Any crossing character can arise from at most $J+1$ starting characters by these shifts. Summing proves the lower bound in (4).

## Exact cubic seed values and the raw quarter-energy count

Take $\beta^3=1+\beta$ at the real root and $m=4$. In the ordinary squared-word weight the finite values at $s=0$ are
```math
 \begin{array}{c|ccc}
 r& Z_r(0)& A_r(0)& V_r(0)
 \\ 4&5/64&17/20&53/200
 \\ 5&13/256&97/104&3643/10816 .
 \end{array}
```
They follow by enumerating powers in the basis $1,\beta,\beta^2$. If $c(t)$ counts ordered pairs of words with endpoint difference $t$, the weighted mean of $\cos\theta_g$ is $c(g)/c(0)$, and the product of two cosines averages to $(c(g+h)+c(g-h))/(2c(0))$. Thus the limiting cost is $\ln(64/5)/4$, $M_n/n\to17/80$, and $T_n^2/n\to53/800$, with the exact center and normalization in (2). On the resulting unit window the arithmetic-geometric mean bounds $F\le(1-Y/n)^n$. Consequently the raw character count there is at least a constant times
```math
 \frac{p Z_n^*(0)}{\sqrt n}
        \left(1-\frac{M_n(0)-1/2}{n}\right)^{-n}
                    =p^{0.42513019510928\ldots+o(1)} .
```

For the raw count at the exact center $n/4$ instead take $F=1$. The four phases are independent circle variables $u,v,w$ and the phase $u+v$. Fourier integration gives
```math
 Z_4(s)=e^{-2s}I_0(s/2)\left[I_0(s/2)^3+2\sum_{j\ge1}I_j(s/2)^3\right],
```
where $I_j$ is the modified Bessel function. Set $\psi(s)=-\ln Z_4(s)/4$. The equation $\psi'(s)=1/4$ has its unique solution between $1.821879859597357567032$ and $1.821879859597357567034$. At this solution $\psi(s)=0.67985234503231933728\ldots<\ln2$. Thus its finite correction $s_n$ in (2) exists, and (5) gives (1). The verification bounds the Bessel series and its derivative by summing through index 21 with rigorous ball arithmetic and bounding the positive tails by the factorial series for $I_j$. [Cubic block and saddle certificate](verify_radical_spectral_window.py)

## The same exponent in shrinking intervals

Write $w_n=(\ln n)^2/n$. By choosing both prime candidates just below $(n-n/\ln n)/m$ in the construction, (5) continues to hold with $|Y-an|\le w_n$ in place of the unit interval, on the same positive-density family as (3) and (4). More generally for the center $M_n(s_n)$ of any admissible $s_n\to s$,
```math
  \sum_{|Y(h)-M_n(s_n)|\le w_n}F(h)
              =p Z_n^*(s_n)e^{s_nM_n(s_n)}\exp(o(n)).                   \tag{7}
```
The $\sqrt n$ factor and the two constant bounds in (4) apply to the fixed unit interval. Equation (7) gives the exponential rate in the shrinking one. In particular the exponent in (1) still holds for $|Y-n/4|\le(\ln n)^2/n$.

Here $b\ge n/\ln n$ and $b=o(\ell)$. Choose the same outgoing and entering sites as above, now with $J=\lceil C D/w_n\rceil$ where $D$ is a sufficiently large fixed integer and $C$ a sufficiently large constant. Then $J=o(b)$ and $J=o(\ell-b)$, so the $2J$ affected lanes are distinct. We describe angular cutoffs whose shifts increase $Y$ by a quantity between $c w_n$ and $w_n$ at every step. The phase convention here is $y(\theta)=(1-\cos\theta)/2$.

Choose a phase $`\theta_*`$ strictly inside $(0,\pi)$ such that the outgoing phase in a length-$`m+1`$ lane and the entering phase at power $\beta^m$ of a length-$`m`$ lane both have positive continuous density there under the respective normalized tilted measures. Such a choice can be made for both weights and independently of the tilt. Indeed the projection of Haar measure by each nonconstant phase is uniform. The word weight is continuous and positive almost everywhere, and its average over the fibers is continuous by translating Haar measure locally between nearby fibers. It is therefore positive at almost every phase. Tilting by $e^{-sY}$ for bounded $s$ changes densities by bounded factors.

Take fixed nonnegative smooth bumps scaled to width $c_1w_n$ near $`\theta_*`$ on outgoing phases, and translated by $c_2w_n$ on entering phases. Since $`y'(\theta_*)>0`$, small constants $0<2c_1<c_2$ can be chosen to give the claimed two bounds on the energy increment and also $1-y_{n+i}\ge c'>0$. Choose $C$ so that $J c w_n>3D+1$. Each bump has normalized mass at least $c''w_n$ in its own tilted block uniformly for tilts near $s$. Thus the product factor $G_n$ changes the normalization by at most a loss $\exp[-O(J\ln(1/w_n))]=\exp[-O(n/\ln n)]$.

The moment sieve remains valid at the exponential precision needed here. For a rescaled smooth bump its Fourier coefficient at integer $k$ has magnitude $O_N(w_n(1+w_n|k|)^{-N})$, by translation, scaling and integration by parts. Its absolute coefficient sum is bounded independently of $n$; inserting $\ln(2+|k|)$ costs $O(1+\ln(1/w_n))$. For $2J$ independent bumps the total log-weighted sum is at most $C_1^{2J}O(J\ln(2/w_n))$, by bounding $`\ln(2+\|q\|_1)`$ by the sum of the corresponding one-coordinate logarithms. The test polynomial now has degree at most $n+J$ and coefficient one-norm at most $`n+n^2+\|q\|_1`$. Consequently the sum of absolute mixed-moment errors over dyadic primes and all $k\le n^2$ is $\exp[O(J+\ln n)]$. Markov permits error $2^{-n}\exp(n/\sqrt{\ln n})$ in each such moment after discarding $o(2^n/n)$ primes. These exclusions can be made along with the fixed-bump exclusions. If multiple constants $C,D$ are required, add every fixed positive integer choice eventually by an initial list growing sufficiently slowly. The same applies to the two choices of $F$.

At $s_n$ the native tilted mean with the additional factor $G_n$ differs from $M_n(s_n)$ by $O(J)$, because only $2J$ lanes were modified. Uniformly at tilts near $s$ its negative derivative, the variance, is bounded below by $c_3 n$ from the unaffected lanes. There exists a real auxiliary tilt $s_n'=s_n+O(J/n)$ giving the modified native mean exactly $M_n(s_n)$. When the limit is zero a small negative auxiliary tilt is allowed: in (6) its additional cost $|s_n'|-s_n'$ tends to zero. The modified variance divided by $n$ tends to $V_m(s)/m$, since the $2J$ altered bounded summands are $o(n)$ in number. The modified partition function differs from $`Z_n^*(s_n)`$ by a factor $\exp(o(n))$, using the normalization bound above and the uniform energy bound $Y\le n$.

Repeating (6) with the new moment tolerance still gives exponentially small normalized characteristic errors at these tilts in a fixed neighborhood of frequency zero. The independent-lane characteristic and smoothing estimates then give the same $O(n^{-1/2})$ distribution-function bound. Its leading constant again uses only a common bound on each lane, a positive limiting variance and a fixed cost margin. Choose $D$ so that the interval $[M_n(s_n)-3D,M_n(s_n)-D]$ has tilted probability $\gg n^{-1/2}$. Removing the tilt as above, the unnormalized mass of qualifying starts is at least $`p Z_n^*(s_n)e^{s_n M_n(s_n)}\exp(-o(n))`$. Within $J$ shifts the energy crosses the prescribed center in steps of size at most $w_n$. At the crossing the weight loses at most $(c')^J$ and multiplicity is at most $J+1$, both subexponential. This gives the lower bound in (7); its upper bound follows from (4).
