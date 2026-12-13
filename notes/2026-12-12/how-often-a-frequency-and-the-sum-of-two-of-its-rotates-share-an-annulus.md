# How often a frequency and the sum of two of its rotates share an annulus

Work at a prime $p$ with $n=\lfloor\log_2p\rfloor$, $b=e^{-\sqrt n}$ and $\mathop{\rm ord}_p(x)>p^{1/3}$. Put $E(h)=\sum_{i=0}^{n-1}\sin^2(\pi hx^i/p)$ and $`A(u)=\{h:ub/2<E(h)\le ub\}`$. Suppose $|A(1)|\ge p^{9/16}$. Let $d,H$ be the degree and log Mahler measure of the marked unit $y$ supplied by the single-annulus inverse. Consider any sequence with $d\to\infty$ and any positive integers $j$ satisfying $jH=o(d)$. For either sign and each fixed $0<u<2$,
```math
 \frac1d\ln\frac{|\{h\in A(1):(1\pm x^j)h\in A(u)\}|}{|A(1)|}
     \longrightarrow \frac12\ln\!\left(\frac{u(4-u)}4\right).              \tag{1}
```
In particular the fraction staying in the **same annulus** after adding or subtracting the $`j`$th rotate is $(\sqrt3/2)^{d+o(d)}$. The conclusion holds along every sequence of admissible lags, including growing lags. The arithmetic measurement is on individual frequencies: the two summands $h,x^jh$ are determined by the same $h$. [Single-annulus inverse, mesh and one-step boundary](how-often-one-multiplicative-step-leaves-a-low-energy-spectral-set.md#the-sharp-constant-using-only-one-nonzero-annulus)

If at least one fifth of the annulus stays inside under either $1+x$ or $1-x$, every 124th position of the original word can be chosen independently. Half-retention gives the same assertion every 56 positions. The plastic cubic realizes the one-in-five test on a positive-density family of primes. [Fixed-stride certificate](#what-the-test-forces-on-ordinary-words) · [Plastic-cubic example](#a-family-passing-the-one-in-five-test)

There are also degree-dependent bounds for binary words. Let $B_j$ be minus the logarithm of the fraction in (1) at $u=1$, and put $c_0=\ln(2/\sqrt3)$. Write $S_L(a)$ for the ordinary binary subset sums of $1,a,\ldots,a^{L-1}$. At the original multiplier the following lower bound follows from (1):
```math
 \ln|S_n(x)|\ge (1-o(1))\frac{B_j}{c_0}\ln(1+c_0 n/B_j).                  \tag{2}
```
At the multiplier $a=1\pm x^j$, all $2^L$ ordinary words are distinct for
```math
 L=\left\lfloor(1-\epsilon)\frac{c_0\ln p}{m B_j}\right\rfloor,\qquad
 m=\int_0^{2\pi}\ln^+|1+e^{i\theta}|\,\frac{d\theta}{2\pi},                \tag{3}
```
for each fixed $0<\epsilon<1$ and all sufficiently large primes in the sequence. These statements measure the dimension by a two-site test on the finite group. Since $d=O(\sqrt n)$, (2) alone has sublinear logarithm on the scale $n$.

## The spectrum after the lag

Write $G$ for the power-basis Gram matrix of the $n$-site list, $U$ for the action of multiplication on the dual power basis and $T=G^{1/2}UG^{-1/2}$. Its only possibly nonunit singular values are $t$ and $t^{-1}$, and
```math
 H\le\ln t\le H+O(d\ln n/n),\qquad d\le0.62\sqrt n
```
for large $n$ here. In particular $\ln t/H\to1$ uniformly, by the degree-dependent lower bound for the Mahler measure. Set $D=T^j$ and $V$ equal to its orthogonal polar factor. Taking exterior-power norms gives $\sum_k\ln^+ s_k(D)\le j\ln t$ for the singular values $s_k(D)$. Since $|\det D|=1$, it follows that
```math
             \sum_k |\ln s_k(D)|\le 2j\ln t=o(d).                          \tag{4}
```
[Finite Gram estimates](how-often-one-multiplicative-step-leaves-a-low-energy-spectral-set.md#the-exact-finite-dimensional-distortion) · [Explicit height lower bound](https://arxiv.org/abs/1211.3110)

We claim that the eigenvalues of $V$ become uniformly distributed on the circle. The eigenvalues of $D$ are the conjugates of $y^j$, with equal multiplicity. These points converge in distribution to uniform circle measure by Bilu's theorem: their absolute logarithmic height is $jH/d=o(1)$, and bounded degree along a subsequence would contradict Northcott finiteness and the nontorsion assumption. To pass to $V$, on $|w|=2$ form
```math
          f(w)=\ln|\det(wI-D)|-\ln|\det(wI-V)|.
```
Except at zeros this is bounded above by $\sum_k\ln(1+|s_k(D)-1|)\le\sum_k|\ln s_k(D)|$. Indeed factor out $wI-V$, use $`\|(wI-V)^{-1}\|\le1`$, and bound $|\det(I+Z)|$ by $\prod_k(1+s_k(Z))$ using its exterior-power expansion. The singular values of $D-V$ are the numbers $|s_k(D)-1|$ in decreasing order. Jensen's formula gives a nonnegative circle mean for $f$, as each eigenvalue of $D$ contributes $\ln\max(2,|\sigma y^j|)$ and those of $V$ each contribute $\ln2$. Thus $\int |f|/d=o(1)$ in normalized arclength, with isolated logarithmic singularities integrable. For each nonzero Fourier mode the coefficient of $\theta\mapsto\ln|2e^{i\theta}-z|$ is a bounded continuous function of $z$, from the two expansions inside and outside the radius two. At $|z|=1$ it is a nonzero multiple of the corresponding angular character (up to conjugation). The Fourier coefficients of the normalized $D$ potential consequently tend to zero in each nonzero mode, and so do those for $V$. This proves the claim. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Let $`Q=(I\pm D)^*(I\pm D)`$. The empirical eigenvalue distribution of $Q$ tends to the law of $2+2\cos\theta$ for uniform $\theta$. Indeed $D-V$ is the sum of a matrix of arbitrarily small fixed operator norm and one of rank $o(d)$ by (4). The singular-value perturbation and rank inequalities then compare $I\pm D$ to $I\pm V$. There is also uniform control of logarithmic tails: $s_k(I\pm D)\le1+s_k(D)$, so the sum of the positive logarithms of any $o(d)$ largest such singular values is $o(d)$ by (4). Hence for any fixed $0<\alpha<1$,
```math
 \frac1d\ln\det C_\alpha\ \longrightarrow \int\ln\left(1-\alpha+\alpha\frac{2+2\cos\theta}{u}\right)\frac{d\theta}{2\pi},
 \qquad C_\alpha=(1-\alpha)I+\alpha Q/u.                                \tag{5}
```

## A matching volume bound for both annuli

Scale the $G^{1/2}$-coordinates by $\pi/\sqrt b$, and let $B$ denote the resulting unit ball centered at zero in the normalized Euclidean coordinates. The denominator count is asymptotic to $\mathop{\rm vol}(B)$ divided by the scaled lattice covolume, since the excluded inner ball has relative volume $2^{-d/2}$ and the cell comparison has relative error $o(1)$. The lattice has covering radius $\delta\le e^{-c\sqrt n}$ in this metric. A point with $h\in A(1)$ has its unique small lift, and the lift of $(1\pm x^j)h$ obtained by applying $I\pm D$ has, before scaling by $\pi/\sqrt b$, norm $O((1+t^j)\sqrt b)=o(1)$. Thus its phases have no wrap. If it satisfies the upper energy bound its norm is $O(\sqrt b)$ as well. The two upper squared-norm tests on a scaled vector $z$ are consequently $`\|z\|^2\le1`$ and $`z^*Qz\le u`$ up to relative Taylor errors $O_u(b)$. The corresponding lower cutoffs for the annuli are $1/2$ and $u/2$. Moving a vector by one cell changes its norms under the two maps by at most $(1+t^j)\delta=o(1)$, indeed exponentially little in $\sqrt n$.

The intersection of the two upper ellipsoids is contained in $`z^*C_\alpha z\le1`$. Its volume relative to the unit ball is therefore at most $(\det C_\alpha)^{-1/2}$. Allocating cells to the upper tests inflates this estimate by $\exp(o(d))$. For (5) the maximum of the limiting logarithm is
```math
      \ln\frac4{u(4-u)},\qquad \alpha_* =\frac{2(2-u)}{4-u}\in(0,1).
```
To verify it, the angular mean of $\ln(A+B\cos\theta)$ for $A>|B|$ is $\ln((A+\sqrt{A^2-B^2})/2)$ by factoring on the unit circle. Substitute $A=1-\alpha+2\alpha/u$, $B=2\alpha/u$ and differentiate. The objective is concave. For $`C=C_{\alpha_*}`$ the vanishing derivative and the definition of $C$ now imply
```math
       d^{-1}\mathop{\rm tr}(C^{-1})\to1,\qquad
       d^{-1}\mathop{\rm tr}(C^{-1}Q/u)\to1.
```
Here the trace convergence uses bounded continuous functions of the eigenvalues of $Q$.

For the matching lower bound take uniform volume on $`z^*Cz\le(1-\eta_d)^2`$, where $\eta_d\downarrow0$ sufficiently slowly to dominate the two trace errors, $d^{-1/4}$, the Taylor errors and the maximal cell displacement above. Under this law both $`\|z\|^2`$ and $`z^*Qz/u`$ have means $(1-\eta_d)^2(1+o(\eta_d))$ and variance $O_u(1/d)$. Indeed transform from the uniform ball, and use the spherical second and fourth moments for the bounded matrices $C^{-1}$ and $C^{-1/2}QC^{-1/2}/u$. With probability tending to one both tests therefore lie strictly between their half and full cutoffs, with upper slack at least $\eta_d/2$. Nearest lattice points to this region satisfy the actual sine tests and are counted without duplicate frequencies. The number of lattice points is at least the region's volume divided by a cell volume. Shrinking the ellipsoid costs $\exp(o(d))$ in volume. This proves (1) for the two-sided annuli.

## Comparing with every short power, and an explicit escape bound

Formula (1) still holds with $(1\pm x^j)h$ replaced by $x^{-k}(1\pm x^j)h$ for every integer $k$ with $|k|H=o(d)$. In particular at $u=1$ it gives the proportion of the image $(1\pm x^j)A(1)$ that lies in the rotated annulus $x^k A(1)$. To prove it put $W=I\pm T^j$. For every exterior degree the squared Hilbert–Schmidt norm of the exterior power of $T^{-k}W$ is within factors $e^{\pm2|k|\ln t}$ of the corresponding one for $W$. This follows from the operator norms of the exterior powers of $T^{-k}$ and its inverse. In the Cauchy–Binet expansion of $`\det(I+aW^*W)`$, all coefficients are precisely these squared norms. Thus the limiting normalized log determinant (5) is unchanged for every fixed $0<\alpha<1$. The concave normalized log determinants also have convergent derivatives at $`\alpha_*`$, by the upper and lower difference quotient bounds and differentiability of the limit. This gives both trace identities used in the lower bound. The operator norm used for the cell estimates grows by at most $t^{|k|}=e^{o(d)}$. All other steps apply without change. The multipliers $1\pm x^j$ are nonzero in this range: $j=o(d/H)$ is below half the stipulated multiplicative order by the degree and height bounds.

An explicit estimate also holds at **all** eligible degrees. For either sign and all sufficiently large eligible primes, at least one twentieth of the frequencies of $A(1)$ exit under multiplication by $1\pm x$. More precisely the uniform lower limit is at least
```math
 1-\left[\cosh\!\left(\ln\frac{1+\sqrt5}{2}-\frac7{24}\ln2\right)\right]^{-3/2}
       =0.05602596\ldots .                                                \tag{4a}
```
Write $a=1\pm y$ and let $g=h(a)$ be its absolute logarithmic height. Zagier's height inequality gives $g\ge (\ln\varphi)/2-H/d$, with $\varphi=(1+\sqrt5)/2$. Its exceptional cases are excluded since $y$ is a nontorsion unit. Also $d\ge3$ here. Indeed a quadratic nontorsion unit has real roots, and after changing sign and taking an inverse its expanding root is positive. Its integer trace for norm $-1$ is at least one and for norm $1$ at least three, so its measure is at least $\varphi$. This contradicts $H\le(7/16)\ln2+o(1)$. [Zagier, Theorem 1](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.2307/2152970/fulltext.pdf)

For any linear map $W$, the relative retention of a concentric spherical annulus under $W$ is at most that of its outer ball. On a ray write $`v=\|Wz\|/\|z\|`$ and let $a_0$ be the inner-to-outer radius ratio. For $v\ge1$ the annular retention is $(v^{-d}-a_0^d)_+/(1-a_0^d)\le v^{-d}$, and for $v<1$ it is at most one. Integrate over directions. Slightly enlarging both the source and image annuli by the same radial errors before this comparison accounts for the sine and cell errors, multiplying the normalized volume bound by $1+o(1)$ uniformly since $d(b+\delta)=o(1)$ and $W=I\pm T$ is bounded.

The relative ball intersection is at most $`\det((I+W^*W)/2)^{-1/2}`$ by the ellipsoid bound. The determinant is at least $\prod_\sigma(1+|\sigma a|^2)/2^d$, by the exterior-power expansion and Schur triangularization. Put $m_0=d^{-1}\ln|N(a)|\ge0$. The mean of $|\ln|\sigma a||$ is $2g-m_0$. Convexity of $\ln\cosh$ and the identity $\ln((1+e^{2v})/2)=v+\ln\cosh v$ give
```math
 \frac1d\ln\det((I+W^*W)/2)
     \ge m_0+\ln\cosh(2g-m_0)\ge\ln\cosh(2g).
```
The last inequality uses that the derivative of $\ln\cosh$ is at most one. Using $d\ge3$, the bound for $H$ and Zagier's inequality proves (4a).

This gives a sufficient condition on the **original** multiplier at a single prime. Fix an integer $K\ge1$. If for some $|k|\le K$ the normalized symmetric difference $|(1\pm x)A(1)\mathbin\triangle x^k A(1)|/(2|A(1)|)$ is at most $1/40$, then for all sufficiently large eligible $p$ one has $|S_n(x)|\ge\exp(n/(200K))$. Indeed the triangle inequality for symmetric differences and (4a) force $K e_x\ge1/40$, where $e_x$ is the one-step exit under $x$. The single-annulus formula gives $e_x\le3\Psi(H)+o(1)\le6H/\pi+o(1)$. The ordinary binary lower bound gives $n^{-1}\ln|S_n(x)|\ge0.44H$, since the native partition transfers exactly at these eligible primes. The constants give the claimed rate. By the power comparison above, whenever $d\to\infty$ even all lags with $|k|H=o(d)$ have exponentially small overlap with the binomial image. Thus this sufficient condition does not establish a uniform lower bound at arbitrary multipliers. [Native binary growth, Theorem 1](https://arxiv.org/pdf/1810.13363#page=1)

## Simultaneous tests for all bounded signed sums of rotations

Fix an integer $B\ge2$ and allow a growing integer $J\ge1$ with $JH=o(d)$ along the large-degree sequences above. Outside a fraction at most $\exp(-d/(100B))$ of the frequencies $h\in A(1)$, the following holds **for all** integral Laurent polynomials $F$ supported on $[-J,J]$ with coefficient length at most $B$. If $F(x)h\in A(1)$, then $F$ is formally a signed monomial. The zero polynomial always maps out of the annulus. Thus the exceptions already account for a search over every signed sum of at most $B$ of the permitted rotations of the same frequency.

To prove it, put $D_m=T^m$ and let $V_m$ be its orthogonal polar factor for $|m|\le2J$, with $V_0=I$. Uniformly in those $m$, the sum of absolute logarithmic singular values of $D_m$ is $o(d)$, by (4) applied also to the inverse. By clipping the singular values to $[1-\eta,1+\eta]$ for some $\eta\downarrow0$ sufficiently slowly, each $D_m$ becomes a bounded matrix within $\eta$ of $V_m$ after a change of rank $o(d)$. For $a\ne b$ in $[-J,J]$, the product $D_{-a}D_b=D_{b-a}$ can be clipped one factor at a time, changing it by rank $o(d)$. The clipped product is within $o(1)$ in norm of $`V_a^*V_b`$, since the clipped factors are bounded and $`V_{-a}=V_a^*`$. Comparing with a clipping of $D_{b-a}$ shows that the bounded matrices $`V_a^*V_b`$ and $V_{b-a}$ have normalized traces differing by $o(1)$. Indeed a bounded difference which is a sum of a rank-$`o(d)`$ matrix and an operator of norm $o(1)$ has trace $o(d)$. As the eigenvalues of $V_{b-a}$ equidistribute by the potential argument, one obtains $`d^{-1}\mathop{\rm tr}(V_a^*V_b)=o(1)`$, uniformly for distinct positions. Uniformity follows by applying the argument to any sequence of pairs.

Write $F(z)=\sum_m c_m z^m$, $b'=\sum_m|c_m|\le B$, and $W_0=\sum_m c_m V_m$. For a nonzero polynomial other than a signed monomial let $\tau=\sum_m c_m^2\ge2$. Then $`\|W_0\|\le b'`$, $`d^{-1}\mathop{\rm tr}(W_0^*W_0)=\tau+o(1)`$ and $\tau\ge b'$. Clipping the finitely many terms compares $F(T)$ to $W_0$ up to rank $o(d)$ and norm $o(1)$. Set $\alpha=1/(4b'^2)$. For the squared singular values $v$ of $W_0$, the inequality $\ln(1+z)\ge z-z^2$ on $[-1/2,1/2]$ gives
```math
 \frac1d\sum_v\ln(1+\alpha(v-1))
    \ge\alpha\left(\tau-1-\frac{b'^2\tau+1}{4b'^2}\right)+o(1)
    \ge\alpha\tau/5+o(1).
```
Here the mean of $(v-1)^2$ is at most $b'^2(\tau+o(1))+1$. This lower bound also holds for $F(T)$: cap its singular values at $B+1$ first and use the bounded continuous statistic, the rank inequality, and the norm perturbation. Removing the cap can only increase the logarithm. The upper ellipsoid estimate therefore bounds the individual surviving fraction by $\exp[-d/(40B)+o_B(d)]$. The no-wrap and mesh argument still applies since $`\|F(T)\|\le B t^J=e^{o(d)}`$. The bound is uniform over the polynomials by the same sequence argument, as there are at most $B$ nonzero coefficients. Finally there are at most $O_B((2J+1)^B)$ polynomials to check. Dimitrov's bound gives $H\ge(\ln2)/(4d)$, so $J=O(d^2)$ and the union costs only $\exp(o_B(d))$. This proves the simultaneous assertion.

There is a consequence for long geometric progressions **inside the annulus**. Denote the exit fraction under $x$ by $e_x$. For $h$ uniform on $A(1)$, the probability of leaving during the first $J$ steps in either direction is at most $2J e_x$. Indeed the first exit at any specified time injects into the directed boundary of $A(1)$ by applying the preceding permutation. Backward and forward boundary sizes agree. Consequently, outside a fraction at most $2Je_x+e^{-d/(100B)}$, all $hx^m$ with $|m|\le J$ lie in the annulus and every formally nonmonomial, nonzero signed sum of these rotations of coefficient length at most $B$ lies outside it.

In particular, along any eligible sequence with vanishing ordinary growth, one may take $J=\lfloor\epsilon/(2 e_x)\rfloor$ for fixed $0<\epsilon<1$. Here $e_x\sim 2H/\pi$, $d\to\infty$ and the lag condition holds. A proportion at least $1-\epsilon-o(1)$ of the annulus then gives such progressions of length of order $1/H$ inside it. For any fixed $B$, all subset sums using at most $\lfloor(B-1)/2\rfloor$ distinct sites from one of these progressions are pairwise distinct, once $J>B$. If two agreed, append a fresh monomial to the difference: this nonmonomial formal sum has cost at most $B$ and its value times $h$ belongs to the annulus, a contradiction. This describes a combinatorial obstruction that would necessarily persist even after testing all those bounded signed sums simultaneously.

## What the test forces on ordinary words

At $x$ every equality of binary words lifts exactly to $y$. A nonzero signed difference has absolute norm at most $n^d e^{(n-1)H}<p$ here, using $H\le(7/16)\ln2+o(1)$ and $d=O(\sqrt n)$. Among $\lfloor n/d\rfloor$ disjoint consecutive power bases, the number of independent sublists is at least $(1+\lfloor n/d\rfloor)^d$. Deleting a vector and projecting off its line shows that a binary sumset in characteristic zero has size at least this sublist count. By (1) at $u=1$, $d=(1+o(1))B_j/c_0$. Substitution gives (2). [Power bases and the independent-sublist bound](../../solved-conjectures/research/lehmer-mahler-measure/when-neighboring-multipliers-both-pass-the-binary-prefix-test.md#comparing-two-collisions)

For (3), equidistribution of $y^j$ gives a conjugate of $1\pm y^j$ of modulus strictly between zero and $1/2$ eventually. A nonzero signed word cannot vanish there: divide out the initial monomial and compare its constant term of modulus one to the geometric tail. Also
```math
       d^{-1}\sum_\sigma\ln^+|1\pm\sigma(y)^j|=m+o(1).
```
To see this, truncate at a fixed large radius and use equidistribution. At $|z|>2$, $\ln^+|1\pm z|\le\ln 2+\ln^+|z|$, and the total of $\ln^+|\sigma(y)^j|$ is $jH=o(d)$. For a signed word $W$ of length $L$ this bounds its nonzero native norm at the shifted multiplier by $L^d\exp((L-1)(m+o(1))d)$. At (3) this is strictly below $p$, since $d\ln n=o(\ln p)$. Thus even a single collision at that length is impossible.

There is a test that certifies a prescribed set of independently usable positions in the **original** binary word. Suppose at least half of $A(1)$ stays inside when multiplied by $1+x$ or by $1-x$, for at least one of the two choices. Then at every sufficiently large eligible prime,
```math
 \left|\left\{\sum_{0\le56i\lt n}\epsilon_i x^{56i}:\epsilon_i\in\{0,1\}\right\}\right|
        =2^{\lceil n/56\rceil}.                                            \tag{6}
```
In fact the height estimate above bounds the surviving fraction, uniformly for $d\ge15$, by
```math
 (1+o(1))\left[\cosh\!\left(\ln\varphi-\frac{7\ln2}{8\cdot15}\right)\right]^{-15/2}
       <0.495
```
eventually, since the limiting constant is below $0.494$. Both the argument of the hyperbolic cosine and its exponent in the reciprocal bound increase with $d$. Thus the observed half-retention forces $d\le14$. By Dimitrov's house bound, a conjugate of $y$ has modulus at least $2^{1/(4d)}$. Apply the published small-root form to its reciprocal polynomial, normalized to have constant one. At this conjugate each successive power on the stride of 56 has modulus at least twice that of its predecessor. The last nonzero coefficient of any finite signed word on the stride therefore dominates all previous terms. Exact transfer to $x$ proves (6). [Dimitrov's explicit Schinzel–Zassenhaus theorem](https://annals.math.princeton.edu/articles/22975)

At retention at least $1/5$ the same computation gives $d\le31$: the bound for $d\ge32$ is asymptotically at most $[\cosh(\ln\varphi-7\ln2/256)]^{-16}<0.192$. Thus arbitrary choices at exponents $0,124,248,\ldots<n$ give exactly $2^{\lceil n/124\rceil}$ distinct ordinary sums. The explicit finite-prime calculation below realizes this threshold.

There is also a quantitative obstruction if the original exponent $h_n=n^{-1}\ln|S_n(x)|$ tends to zero. Let $R$ be the surviving fraction under $x^{-k}(1\pm x^j)$, with $j\ge1$ and $(j+|k|)H=o(d)$. On any such sequence of eligible primes,
```math
 \liminf\frac{h_n^{1/3}\ln\ln(1/R)}{\ln(1/h_n)}
        \ \ge\ \frac{1}{3\sqrt[3]4}.                                      \tag{7}
```
Indeed the native collision and packing inequalities for the original word give $h_n\sim H$, $d\to\infty$ in this regime. Voutier's explicit inequality gives $H>\tfrac14(\ln\ln d/\ln d)^3$. With $L=\ln d$ this implies $L\ge (1-o(1))(4h_n)^{-1/3}\ln L$ and hence $\ln L\ge(1/3-o(1))\ln(1/h_n)$. Finally (1) and its power comparison give $\ln\ln(1/R)=L+O(1)$. This proves (7), which forces an explicit decay in the overlap of the actual finite sets whenever the ordinary word growth exponent approaches zero. [Sharp comparison with ordinary word growth](how-often-one-multiplicative-step-leaves-a-low-energy-spectral-set.md#the-sharp-constant-using-only-one-nonzero-annulus) · [Voutier's lower bound](https://arxiv.org/abs/1211.3110)

## A family passing the one-in-five test

Take the plastic unit $v$, the real root of $X^3-X-1$, and consider $1+x$ at its large high-order split reductions. Write $w,\bar w$ for the nonreal conjugates. In coordinates with real trajectories $Av^i+B\mathop{\rm Re}w^i+C\mathop{\rm Im}w^i$, rescale the expanding coordinate by $v^{-(n-1)}$. Its Gram cross terms with the stable plane tend to zero, since $|w|=v^{-1/2}<1$. The plane Gram matrix tends to the sum of the rank-one matrices from $(\mathop{\rm Re}w^i,\mathop{\rm Im}w^i)$ for $i\ge0$. Its eigenvalues are $(a\pm |c|)/2$ with $a=(1-|w|^2)^{-1}$ and $c=(1-w^2)^{-1}$, by summing the two geometric series. The multiplication map acts by $1+v$ on the real axis and by complex scalar $1+w$ (up to conjugation) in the stable plane. Thus its squared singular values for the limiting Gram norm are $(1+v)^2$ and two plane eigenvalues $l,L$. The latter have product $|1+w|^4$ and sum $2(1+\mathop{\rm Re}w)^2+(\mathop{\rm Im}w)^2(s+1/s)$ with $s=(a+|c|)/(a-|c|)$, by writing the plane map in Gram eigenaxes.

For a uniform direction on the two-sphere, its absolute axial coordinate $z$ is uniform on $[0,1]$ and independent of its folded azimuth $\theta$, uniform on $[0,\pi/2]$. The squared dilation on the ray is
```math
 v_0^2=(1+v)^2z^2+(1-z^2)(l+(L-l)\cos^2\theta).
```
The retained radial fraction is $[\min(1,v_0^{-3})-\max(2^{-3/2},2^{-3/2}v_0^{-3})]_+/(1-2^{-3/2})$. Interval arithmetic on 16 azimuth bins and 256 height bins gives an integral **greater than 0.2192**. The script sums lower endpoints over whole cells. The finite lattice count tends to this continuum fraction for fixed $v$ by the small mesh, convergence of the rescaled Gram forms, and the fact that ellipsoid boundaries have zero volume. These reductions pass the abundance test since $\ln v<(7/16)\ln2$. Thus the criterion applies to the original binary sums on a positive-density family. [Reproducible interval calculation](verify_plastic_binomial_annulus.py) · [Finite bounds for every cubic root at two specified 8192-bit primes](the-plastic-cubic-annulus-at-two-explicit-8192-bit-primes.md)

## A limit on the lag range

Take the plastic unit $v$, the real root of $X^3-X-1$. For sufficiently large primes $q$ take $y^q=v$ of degree $3q$ and the same Mahler measure, and then let $p$ run through sufficiently large high-order split reductions for each fixed $q$. The fixed-source count passes the required $p^{9/16}$ threshold. Full relative degree and the order assertion are as in the single-annulus proof. At $j=12q$ the plus map has absolute determinant $|N_{\mathbb Q(v)/\mathbb Q}(1+v^{12})|^q$ on this space. For each fixed $q$, the outer image-ball constraint by itself bounds the limiting annular return proportion by its reciprocal divided by $1-2^{-3q/2}$. This follows by lattice tiling as above, now at fixed $q,j$ before $p$ tends to infinity. The other two conjugates of $v$ have modulus $v^{-1/2}$, so the absolute norm in this bound is at least $(1+v^{12})(1-v^{-6})^2>2$ since $v>5/4$. Taking $q\to\infty$ along a diagonal sequence gives a negative log proportion per degree at least $(\ln2)/3>\ln(2/\sqrt3)$. Thus the condition $jH=o(d)$ cannot in general be replaced by $jH=O(d)$.
