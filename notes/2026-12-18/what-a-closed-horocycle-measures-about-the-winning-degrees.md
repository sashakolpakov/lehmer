# What a closed horocycle measures about the winning degrees

Let $G_k$ be the minimum of $`2^{\deg P}\|P^{[k]}\|_1`$ over the monic minimal polynomials of nontorsion algebraic units. Here $P^{[k]}$ raises each root to its $`k`$th power with multiplicity. Let $d_k$ be the least degree achieving the minimum. These are the exponents of the partition generating function

~~~math
             \Pi(q)=\prod_{k\ge1}(1-q^k)^{-d_k}.
~~~

The raw score series $\sum_{k\ge1}G_kq^k$ has an obstruction to meromorphic modularity on every finite-index subgroup. The partition product retains the minimizing degrees, and the parity product has a separate level-31 comparison. [Obstruction for the raw scores](../2026-12-16/why-the-integer-score-series-has-no-meromorphic-modular-model.md) · [Mean-square comparison for the parity product](the-quadratic-mean-transition-of-the-first-drop-eta-product.md)

There is an exactly invariant function on the level-one modular surface from which every exponent of $\Pi$ is recoverable. The rate of convergence of its closed-horocycle averages distinguishes a first drop from persistence. The same averages give a one-sided test for a positive gap that allows much slower convergence.

## The lattice count

Represent the unimodular lattice at $z=x+iy$ by $\Lambda_z=y^{-1/2}(\mathbb Z z+\mathbb Z)$. Define

~~~math
 \Phi(z)=\frac12\sum_{k\ge1}d_k
               \#\{v\in\Lambda_z:0<|v|\le1/k\}.
~~~

At each point the sum is finite. Changing $z$ by an element of $\mathrm{SL}_2(\mathbb Z)$ rotates the lattice, so $\Phi$ is invariant for all possible winning degrees. For $y>1$ only integer multiples of $1/\sqrt y$ contribute, giving $\Phi(x+iy)=\sum_k d_k\lfloor\sqrt y/k\rfloor$. Its jump at $y=m^2$ is $\sum_{k\mid m}d_k$ for $m\ge2$. The value for $1<y<4$ is $d_1$. Divisor inversion therefore recovers the partition product.

Use hyperbolic probability measure on the modular surface. Its mean and the mean on the closed horocycle at height $T^{-2}$ are

~~~math
 A=\frac\pi2\sum_{k\ge1}\frac{d_k}{k^2},\qquad
 H(T)=\int_0^1\Phi(x+iT^{-2})\,dx \quad(T>1).
~~~

The formula for $A$ follows from Siegel's mean value theorem for the disk of radius $1/k$ and monotone convergence. The series is finite by the two-width score comparison. [Siegel integration formula](https://sites.math.rutgers.edu/~sdmiller/Miller_automorphic_lattice_course.pdf) · [Summability of the winning degrees](../2026-12-16/a-summable-cubic-bound-on-the-partition-coefficients.md#a-finite-integral-bounds-the-sum-of-cubes)

Write $f(v)=\sqrt{(1-v^2)_+}$ for $v\ge0$. Then

~~~math
 K(u)=\frac2u\sum_{a\ge1}f(a/u),\qquad
 H(T)=\sum_{k\le T}\frac{d_k}{k^2}K(T/k).                             \tag{1}
~~~

To prove (1), write a lattice vector as $(az+b)/\sqrt y$. The row $a=0$ contributes nothing when $T>1$. In the row $a>0$, summing over $b$ and integrating over $0\le x\le1$ gives an interval of length $`2\sqrt y\,f(ka\sqrt y)/k`$. Indeed $ax$ traverses exactly $a$ unit periods. The identical negative rows cancel the factor $1/2$.

The right Riemann sum for the decreasing function $f$ satisfies $0\le K(u)\le 2\int_0^1 f=\pi/2$. Halving its mesh increases that sum, so $K(2u)\ge K(u)$. More precisely,

~~~math
 K(u)=\frac\pi2-\frac1u+O(u^{-3/2}) \qquad(u\ge1).                  \tag{2}
~~~

For mesh $v=1/u$, use the trapezoidal rule through $(\lfloor u\rfloor-1)v$. Its error is $`O(v^2\int_0^{1-v}|f''(w)|\,dw)=O(v^{3/2})`$. The remaining interval has length at most $2v$ and its function values are $O(\sqrt v)$. The trapezoidal correction at zero gives $-v f(0)$ after multiplication by two. The bounded range $1\le u\le2$ is absorbed into the error. Thus $H(T)\to A$ by dominated convergence, and at every $T>1$

~~~math
 A-H(T)\ \ge\ \frac\pi2\sum_{k>T}d_k/k^2.                           \tag{3}
~~~

## A test on two horocycles for the first drop

Write $J(T)=H(2T)-H(T)$. It is nonnegative, uses only $d_k$ for $k\le2T$, and requires no value for the global mean. If $\tau$ is the measure of the degree-ten Lehmer polynomial, a first drop means that its score loses strictly at some width $64\cdot2^j$. It occurs exactly when $h=\inf_P\log M(P)<\log\tau$. The following formula holds in the extended reals.

~~~math
 \lim_{T\to\infty}\frac{2T}{\log T}J(T)
  =\lim_{T\to\infty}\frac{T}{\log T}(A-H(T))
  =\begin{cases}
       10 & \text{if the benchmark persists},
       \\ \bar d\ge56 & \text{after a first drop}.
    \end{cases}                                                       \tag{4}
~~~

In the second line the limit is infinite precisely when the infimum is unattained. Thus an upper bound strictly below $56$ for the lower limit of the first expression would prove persistence. Each observation there is finite, and the required bound concerns arbitrarily large $T$.

Indeed, if the infimum is attained then the $d_k$ are bounded and have a Cesàro mean $\bar d$. At persistence $d_k=10$ from width $4096$ onward. After a strict drop all sufficiently late winners have degree at least $56$. These are arithmetic inputs into the modular calculation. [Winning degrees and their Cesàro mean](../2026-12-16/the-partition-product-of-the-least-winning-degrees.md#the-leading-term-at-the-positive-real-cusp) · [Low-degree measure bound of Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872)

For bounded $d_k$, applying (2) for $k\le T$ and bounding the rest of the defining difference gives

~~~math
 T(A-H(T))=\sum_{k\le T}d_k/k+O(1),\qquad
 2T J(T)=\sum_{k\le T}d_k/k+O(1).
~~~

The first remainder from (2) costs $O(T^{-1/2}\sum_{k\le T}k^{-1/2})=O(1)$ after multiplying by $T$. Subtraction at $2T$ costs a further bounded harmonic sum on $(T,2T]$. Partial summation gives (4). If the infimum is unattained, $d_k\to\infty$ by finiteness at bounded degree and bounded measure. For any $B>0$ we can then bound both errors from below by their values for the sequence equal to $B$ at all sufficiently late indices and zero earlier. This comparison uses $K(2u)-K(u)\ge0$ for $J$ and $\pi/2-K(u)\ge0$ for $A-H$. The bounded sequence has limit $B$ in (4), proving divergence.

## The weaker positive-gap estimate

For $T$ large put $g(T)=(\log\log T/\log T)^3$. A vanishing gap forces

~~~math
 \liminf_{T\to\infty}\frac{A-H(T)}{g(T)}\ \ge
       \ \frac{3\pi}{224\log 2}.                                       \tag{5}
~~~

In particular a little-oh estimate at this scale on just one sequence of horocycles proves $h>0$. To check the constant, take a dyadic integer $r\in[T,2T)$ and write $\gamma_r=r^{-1}\log G_r$. For $4m\le k<8m$ the score comparison gives $d_k\ge2d_m/7$. Summing $k^{-2}$ over this interval gives at least $1/(8m)$ by integration. The blocks for $m=2^j r$, $j\ge1$, are disjoint and lie above $T$. Consequently

~~~math
 \sum_{k>T}\frac{d_k}{k^2}\ge\frac1{28}\sum_{j\ge1}\frac{d_{2^j r}}{2^j r}
       \ge\frac{\gamma_r-h}{84\log 2}.
~~~

The last estimate telescopes the upper bound for $\gamma_m-\gamma_{2m}$. The degree-height bound gives $\gamma_r\ge(9/4-o(1))g(r)$, and $g(r)/g(T)\to1$. Multiplication by $\pi/2$ in (3) proves (5). [Dyadic telescoping and the height lower bound](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes) · [Two-width degree comparison](../2026-12-15/how-far-a-winning-graeffe-degree-can-fall-at-later-widths.md#comparison-by-the-exact-coefficient-loss)

There is a version using only the two finite horocycles at each scale. Since $A-H(2^j)=\sum_{i\ge j}J(2^i)$ and $\sum_{i\ge j}(\log i)^3/i^4\sim(\log j)^3/(3j^3)$, (5) implies under $h=0$

~~~math
 \limsup_{j\to\infty}\frac{j^4}{(\log j)^3}J(2^j)
       \ \ge\ \frac{9\pi}{224(\log 2)^4}.                            \tag{6}
~~~

The invariance, convergence, and positivity above hold for the unrestricted minima. The independent arithmetic estimate needed to put their horocycle error below the corresponding threshold in (4), (5), or (6) remains open.

## Two horocycles that remove every degree up to the chosen width

The disk count has a boundary contribution from small degrees. A different radial function removes it exactly. Use the Fourier transform with kernel $e^{-2\pi i x\cdot\xi}$. Let $D$ be the disk of radius $1/2$ in the frequency plane. Put $\psi(x)=|\check{\mathbf1}_D(x)|^2/|D|$. Its Fourier transform $b(|\xi|)$ is the fraction of $D$ covered by its translate by $\xi$. Thus $b(r)=0$ for $r\ge1$ and

~~~math
 b(r)=\frac2\pi\big(\arccos r-r\sqrt{1-r^2}\big)\qquad(0\le r\le1).
~~~

Here $b(0)=1$. Its derivative $-4\sqrt{1-r^2}/\pi$ is increasing on $(0,1)$ and reaches zero at one, so $b$ is decreasing and convex on the positive half-line. The radial function $\psi$ is nonnegative with $\psi(x)\ll(1+|x|)^{-3}$. In polar coordinates at $|x|=r>0$ the inverse transform of $\mathbf1_D$ is $J_1(\pi r)/(2r)$, and $J_1(v)=O(v^{-1/2})$ at infinity. Write $`f(s)=\int_{\mathbb R}\psi(s,v)\,dv`$, so $\widehat f(\xi)=b(|\xi|)$ and $f(s)\ll(1+|s|)^{-2}$. [Bessel integral representation](https://dlmf.nist.gov/10.9) · [Large-argument asymptotics](https://dlmf.nist.gov/10.17)

Use both signs of every lattice vector in this normalization. For $z=x+iy$ let

~~~math
 \mathcal V(z)=\sum_{k\ge1}d_k
   \sum_{(a,c)\in\mathbb Z^2\setminus\{(0,0)\}}
       \psi\!\left(ka\sqrt y,\frac{k(ax+c)}{\sqrt y}\right).
~~~

Radiality and the invariance of the lattice up to rotation make $\mathcal V$ invariant under $\mathrm{SL}_2(\mathbb Z)$. The cubic decay and $d_k=O(k)$ give absolute convergence, uniformly on compact subsets of the upper half-plane. At height $y=T^{-2}$ remove the contribution of the vectors with $a=0$. Define

~~~math
 R(T)=\sum_{k\ge1}d_k\sum_{c\in\mathbb Z\setminus\{0\}}\psi(0,kcT),
 \qquad U(T)=\int_0^1\mathcal V(x+iT^{-2})\,dx-R(T),
 \qquad W=\sum_{k\ge1}\frac{d_k}{k^2}.
~~~

Siegel's mean value formula gives $W$ as the hyperbolic probability mean of $\mathcal V$, since $\widehat\psi(0)=1$. Absolute integrability follows by applying the same formula to $|\psi|$ and using $W<\infty$. Here $R(T)=O(T^{-3})$ for $T\ge1$, by the cubic decay and $d_k=O(k)$. For each nonzero $a$, integration over $x$ and summation over $c$ replace the second coordinate with the integral over the real line divided by $kT$. Poisson summation in $a$, with $u=T/k$, now gives

~~~math
 U(T)=\sum_{k\ge1}\frac{d_k}{k^2}K_\psi(T/k),\qquad
 K_\psi(u)=\frac1u\sum_{a\ne0} f(a/u)
     =1-\frac{f(0)}u+2\sum_{j\ge1}b(ju).
~~~

Use the last expression only inside each kernel. Its three pieces need not be separately summable in $k$. The Poisson identity follows by periodizing $f$, whose translates converge uniformly and whose Fourier transform has compact support. The first expression for $K_\psi$ decays at zero by the quadratic decay of $f$, and Poisson summation bounds it at infinity, so the outer sum converges absolutely. The two-height difference

~~~math
 B(T)=W+U(T)-2U(2T)
     =\sum_{k\ge1}\frac{d_k}{k^2}L(T/k),
 \qquad L(u)=2\sum_{j\ge1}(-1)^{j-1}b(ju)
~~~

therefore has exactly zero contribution from $k\le T$. Indeed $L(u)=0$ for $u\ge1$. For $0<u<1$ the alternating sum is positive, since $b(u)>b(2u)$ and each successive pair contributes a nonnegative term. Also $L(u)\le2b(u)\le2$. At the origin $L(u)\to1$. To see this, express each difference $b((2j-1)u)-b(2ju)$ as an integral of $-b'$ on that interval. The alternating union of intervals has limiting integral one half of $`\int_0^1 -b'(v)\,dv`$ by uniform continuity of $b'$. Thus by continuity there is a constant $c>0$ with $L(u)\ge c$ on $0<u\le1/2$. It follows that

~~~math
 c\sum_{k\ge2T}\frac{d_k}{k^2}
 \ \le\ B(T)\ \le\ 2\sum_{k>T}\frac{d_k}{k^2}.
~~~

At each dyadic width $m$ this test measures the remaining normalized score decrease up to absolute factors. Write $\gamma_m=\ln G_m/m$. For $2^jm\le k<2^{j+1}m$ the all-width comparison gives $d_k\le(7/2)d_{2^{j+3}m}$. Summing $d_k/k^2$ on these blocks bounds the upper tail by a constant times $\sum_{j\ge0}d_{2^{j+3}m}/(2^{j+3}m)$, which is at most a constant times $\gamma_m-h$ by root squaring. In the other direction, on $[4v,8v)$ all $d_k\ge(2/7)d_v$, so that this block contributes at least $d_v/(28v)$. Use the disjoint blocks $v=2^jm$, $j\ge1$. The reverse dyadic score bound $\gamma_m-h\le3\ln2\sum_{j\ge1}d_{2^jm}/(2^jm)$ gives

~~~math
                         B(m)\asymp \gamma_m-h .
~~~

In particular, if $h=0$, the two-height average must be at least a constant times $(\ln\ln m/\ln m)^3$ at every large dyadic width. If a unit attains $h$, then $B(m)\asymp 1/m$, by the two score bounds using an attaining unit for the upper bound and the positive degree penalty for the lower bound. Proving faster decay than the gapless lower bound along even one dyadic subsequence remains open. [Dyadic score bounds](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Comparison across widths](../2026-12-15/how-far-a-winning-graeffe-degree-can-fall-at-later-widths.md)

## Three horocycles isolate the tail without a global mean

Take the three heights corresponding to $T,2T,4T$. With $U$ and $B$ as above, set

~~~math
 P(T)=U(T)-3U(2T)+2U(4T)=B(T)-B(2T)
     =\sum_{k>T}\frac{d_k}{k^2}Q(T/k),\qquad Q(u)=L(u)-L(2u).
~~~

The global mean cancels. This choice of radial function makes every remaining weight positive. Indeed, grouping the indices modulo four gives

~~~math
 Q(u)=2\sum_{l\ge0}\big[b((4l+1)u)-2b((4l+2)u)+b((4l+3)u)\big].
~~~

Convexity of $b$ gives nonnegativity term by term. The first bracket is strictly positive when $0<u<1$, since $b'$ increases strictly on $(0,1)$. Every term vanishes for $u\ge1$. Moreover $Q(u)\le 8u/\pi$. Each second difference integrates the curvature measure of $b$ against a triangular function of height $u$ on $[(4l+1)u,(4l+3)u]$. These intervals are disjoint and the total curvature on the positive half-line is $4/\pi$.

Put $c_b=4\log 2/(3\pi)$. Then the three averages satisfy

~~~math
 \lim_{T\to\infty}\frac{T P(T)}{c_b}
   =\begin{cases}
       10 & \text{if the benchmark persists},
       \\ \bar d\ge56 & \text{after a first drop}.
     \end{cases}                                                       \tag{7}
~~~

To calculate the normalization, integrate the alternating sum defining $L$. Its partial sums are bounded by $2b(u)$, so dominated convergence gives $\int_0^1 L=2\log 2\int_0^1 b$. Thus $\int_0^1 Q=(\log 2)\int_0^1 b=c_b$ by the disk overlap formula. Now $T P(T)$ averages $d_k$ with weights $T^{-1}w(k/T)$, where $w(v)=v^{-2}Q(1/v)$. The weight is continuous, zero through one, and $O(v^{-3})$ at infinity. For a bounded sequence with Cesàro mean $\bar d$, approximation by step functions on compact intervals and uniform summation of the tail show that the average tends to $\bar d\int w=c_b\bar d$. If $d_k\to\infty$, the part with $2T\le k\le3T$ alone tends to infinity. This proves (7). Restoring the horizontal row to each of the three averages changes $P(T)$ by $O(T^{-3})$, so (7) holds for the uncorrected modular averages as well. The explicit row subtraction gives the exact cutoff at finite $T$.

There is an equivalence at the scale relevant for a positive gap. On dyadic widths $m=2^j$,

~~~math
 P(2^j)=O(j^{-4})\qquad\Longleftrightarrow\qquad
 d_{2^j}=O(2^j/j^4).                                                   \tag{8}
~~~

Indeed $Q$ has a positive minimum on $[1/8,1/4]$. Keeping only $4m\le k<8m$ gives $P(m)\gg d_m/m$ by the two-width degree comparison. Conversely the assumed dyadic degree bound gives $d_k\ll k/(\log k)^4$ for every large integer $k$, by comparing $k$ with the dyadic width $2^{\lfloor\log_2 k\rfloor+3}$. The curvature bound gives $P(m)\ll m\sum_{k>m}d_k/k^3\ll(\log m)^{-4}$. Either side of (8) would prove $h>0$. For instance, summing $P(2^i)$ for $i\ge j$ then gives $B(2^j)=O(j^{-3})$, below the required lower bound for $h=0$. The geometric construction proves the exact cancellations and signs. Establishing this decay for the unrestricted degrees remains open.

The dependence on the degrees matters even though the modular surface is fixed. For example, use the artificial multiplicities $e_k=1+\lfloor k/(\log(2k))^2\rfloor$. The same construction is invariant, its mean is finite, and its averages converge. Nevertheless its three-horocycle difference has order $(\log T)^{-2}$. For the lower bound keep $4T\le k<8T$. For the upper bound use $Q(T/k)\le 8T/(\pi k)$ and sum over $k>T$. An equidistribution estimate giving (8) must therefore exploit a restriction on the arithmetic winning degrees.
