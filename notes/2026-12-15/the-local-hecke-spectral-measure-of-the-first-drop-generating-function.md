# The local Hecke spectral measure of the first-drop generating function

At the prime two, the degree-ten benchmark gives a single spectral atom at $3$. A first drop gives a signed measure with full support on $[-2\sqrt2,2\sqrt2]$. In the latter case the first $k+1$ dyadic coefficients require at least $(k-h)/2$ independent Hecke states, where $h$ is fixed once a drop occurs. The coefficient $1/2$ is sharp for abstract spectral models.

For a monic irreducible polynomial $P$ of a nontorsion algebraic unit, raise its roots to the $u$th power, retaining multiplicities, to obtain $P^{[u]}$. Write $G_u$ for the minimum of $2^{\deg P}\sum_j|[X^j]P^{[u]}|$ over these polynomials. Form

~~~math
 c_m=(G_{64m^6}/1024)\bmod2,\qquad
 L(q)=\frac54+\sum_{m\ge1}c_m\frac{mq^m}{1-q^m},
 \qquad a_n=[q^n]L(q)\quad(n\ge1).
~~~

A first drop means the degree-ten Lehmer polynomial loses the score minimum strictly at a dyadic width at least 64. The arithmetic facts used here are $c_1=1$, $c_{am}\le c_m$, and the following alternative. At the benchmark $c_m=\mathbf1_{31\nmid m}$ for all $m$. Following a drop the support is finite. If $M$ is the least missing index prime to $31$, all supported indices are below $bM$, where $b=(17/6)^{1/6}$. At the benchmark $L$ equals the holomorphic weight-two Eisenstein series $(31E_2(31z)-E_2(z))/24$, where $q=e^{2\pi iz}$. [Score comparison and finite transition](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval) · [Eisenstein identity](the-fricke-fixed-point-and-quasimodularity-of-the-first-drop-lambert-series.md#the-fricke-difference-at-every-height)

## One prime and one signed measure

Fix a prime $p\ne31$. On its powers the bits are ones through a last exponent $h\in\{0,1,\ldots,\infty\}$. The divisor expansion gives $a_{p^j}=\sum_{i=0}^{\min(j,h)}p^i$. Infinite $h$ occurs exactly at the benchmark. The weight-two Hecke polynomials have $V_0=1$, $V_1=X$, and $V_{j+1}=XV_j-pV_{j-1}$ for $j\ge1$. At a good prime they represent the operators $T_{p^j}=V_j(T_p)$ for trivial character. The linear functional $\mathcal L_p(V_j)=a_{p^j}$ is defined for the actual coefficients in either case. [Weight-two Hecke relations](https://public.websites.umich.edu/asnowden/teaching/2013/679/L16.html)

Let $d\omega_p(x)=\sqrt{4p-x^2}\,dx/(2\pi p)$ on $[-2\sqrt p,2\sqrt p]$. The unique compactly supported finite signed measure on the real line representing the functional is

~~~math
 \mu_p=
 \begin{cases}
       \delta_{p+1},& h=\infty,\\[3pt]
       \displaystyle\frac{p\,V_h(x)}{p+1-x}\,d\omega_p(x),& h<\infty .
 \end{cases}                                                        \tag{1}
~~~

For the infinite case $V_j(p+1)=1+p+\cdots+p^j$. For finite $h$, use $V_j(2\sqrt p\cos\theta)=p^{j/2}\sin((j+1)\theta)/\sin\theta$. Sine orthogonality gives $\int V_iV_j\,d\omega_p=p^j\mathbf1_{i=j}$. Moreover

~~~math
       \sum_{j\ge0}p^{-j}V_j(x)=\frac{p}{p+1-x}\qquad (|x|\le2\sqrt p),
~~~

by the generating function, uniformly since $|p^{-j}V_j|\le(j+1)p^{-j/2}$. Integrating against $V_h\,d\omega_p$ proves the proposed measure has mass one. Multiplication by $p+1-x$ gives moments $p^{h+1}\mathbf1_{j=h}$. The divisor formula gives precisely these moments for $\mathcal L_p((p+1-X)V_j)$, including at $j=0$ where $XV_0=V_1$. Every polynomial is a constant plus a multiple of $p+1-X$, proving (1). Uniqueness among compactly supported finite signed measures follows from polynomial approximation on an interval containing both supports. [Chebyshev orthogonality](https://dlmf.nist.gov/18.3) · [Generating functions](https://dlmf.nist.gov/18.12)

The finite case has full interval support, and for $h\ge1$ the density changes sign exactly $h$ times in the interior. Its total variation is comparable, for fixed $p$, to $p^{h/2}$. In the angle coordinate the absolute measure is $p^{h/2}|\sin((h+1)\theta)|$ times $2p\sin\theta\,d\theta/[\pi(p+1-2\sqrt p\cos\theta)]$. Each fixed closed subinterval of $(0,\pi)$ of positive length carries a positive fraction of the total variation uniformly in $h$. Indeed its continuous weight is bounded below there, and the integral of the absolute sine is bounded below by complete periods for large $h$ and by positivity for the finitely many remaining $h$. Since $M\le p^{h+1}$ and $p^h<bM$, the variation following a drop is comparable to $\sqrt M$ for fixed $p$.

Even a finite prefix forces this much variation if the model has spectrum in the interval together with the benchmark atom. For $h\ge1$ use $R_h(x)=(p+1-x)T_h(x/(2\sqrt p))$, with $T_h(\cos\theta)=\cos(h\theta)$. It vanishes at $p+1$ and has sup norm at most $p+1+2\sqrt p$ on the interval. By (1), $\mathcal L_p(R_h)=p^{1+h/2}/2$, since $2\cos(h\theta)\sin\theta=\sin((h+1)\theta)-\sin((h-1)\theta)$. Thus matching just through $j=h+1$ already forces the part carried by the interval to have total variation at least $p^{1+h/2}/(2(p+1+2\sqrt p))$, regardless of the mass allowed at $p+1$.

## Sharp dimension cost of matching the dyadic coefficients

Say a complex operator $T$, a vector $v$ and a linear functional $\lambda$ match through $p^k$ if $\lambda(V_j(T)v)=a_{p^j}$ for $0\le j\le k$. Write $D_k$ for the least possible dimension of the span of $v,Tv,T^2v,\ldots$. The eigenvalues can be arbitrary and Jordan blocks are allowed. At the benchmark $D_k=1$ for every $k$. Following a drop,

~~~math
       2D_k+h>k,\qquad
       D_k\le \left\lceil\frac{k+h+1}{2}\right\rceil .                 \tag{2}
~~~

For the lower bound let $Q$ be a monic annihilating polynomial of $v$ of degree at most $D_k$, and let $\overline Q$ denote coefficientwise conjugation. When $2D_k+h\le k$ all moments needed for $V_hQ\overline Q$ agree. Its value in the proposed system is zero. By (1) its true value is

~~~math
     \int_{-2\sqrt p}^{2\sqrt p}
        \frac{p\,V_h(x)^2 |Q(x)|^2}{p+1-x}\,d\omega_p(x)>0 .
~~~

For the upper bound use the positive measure $p\,d\omega_p/(p+1-x)$. Its $D$-node Gaussian quadrature integrates every polynomial of degree up to $2D-1$ exactly. To see this, take the zeros of its degree-$D$ monic orthogonal polynomial as nodes. They are distinct and interior by orthogonality against the product of the linear factors corresponding to interior sign changes. Divide an integrand by the orthogonal polynomial, use orthogonality for the quotient, and interpolate the remainder at the nodes. Multiplying the resulting quadrature weights by $V_h$ gives a signed representation through degree $k$ whenever $2D-1\ge k+h$. Diagonal $T$ with these real nodes gives the model in (2). The upper bound is for abstract operators.

Taking $p=2$, it would suffice to construct weight-two modular forms $f_k$ of trivial character at odd levels, possibly varying with $k$, that match only the coefficients at $2^j$ for $0\le j\le k$. Their cyclic dimensions $d_k=\dim\operatorname{span}\{T_2^i f_k:i\ge0\}$ must satisfy $k-2d_k\to+\infty$ along a subsequence. Indeed take $v=f_k$ and $\lambda(f)=[q]f$ in (2). This saving would rule out every finite $h$. Establishing it directly for the unrestricted minima remains open.

## Approximate matching and the square-root threshold

The same saving in dimension suffices even if the allowed coefficient error grows exponentially. Fix $1\le\rho<\sqrt p$ and $C\ge0$. Suppose a system of cyclic dimension $d_k$ gives $z_j=\lambda(V_j(T)v)$ with $z_0=1$ and

~~~math
              |z_j-a_{p^j}|\le C\rho^j\qquad(1\le j\le k).
~~~

After a drop it satisfies $k-2d_k\le O_{p,\rho}(h+1+\log(1+C))$, uniformly in $k$. In particular, at $p=2$ an error of $O(2^{(1/2-\epsilon)j})$ for fixed $0<\epsilon\le1/2$ is admissible. The benchmark itself matches exactly with dimension one.

To prove the bound put $B=C+\sum_{i=0}^h p^i$ and let
$F_k(x)=\sum_{j=0}^k p^{-j}\operatorname{Re}(z_j)V_j(x)$. By orthogonality its integral against $d\omega_p$ is one, and it realizes all the real parts of the modeled moments up to degree $k$. Choose $1<R<\sqrt p/\rho$. On the ellipse bounded by $x=\sqrt p(w+w^{-1})$ with $|w|=R$, the Laurent formula for $V_j$ gives $|V_j(x)|\le(j+1)p^{j/2}R^j$. Since $|z_j|\le B\rho^j$, summing the geometric majorant gives $|F_k|\le C_{p,\rho}B$ throughout the ellipse.

Uniformly in $k$, this polynomial has $O_{p,\rho}(\log(2+B))$ real zeros on the interval, counted with multiplicities. Indeed map the ellipse interior conformally to the unit disk. The compact interval maps into $|z|\le r_0<1$, and at some interval point $|F_k|\ge1$ by its integral. Divide out the Blaschke factors for all the interval zeros. The resulting analytic function is still bounded by $C_{p,\rho}B$ by the maximum principle (apply it on circles increasing to the unit circle). At the selected point each factor has magnitude at most $2r_0/(1+r_0^2)<1$. The claimed zero bound follows.

Take a real polynomial $D$ with one simple factor per interior sign change, choosing its sign so that $DF_k\ge0$ on the interval. If $Q(T)v=0$ with $Q$ monic of degree at most $d_k$, the moment of the real polynomial $D Q\overline Q$ has real part zero in the system. Its integral against $F_k\,d\omega_p$ is strictly positive. Thus $k<2d_k+\deg D$, or the two evaluations would agree. The zero bound proves the assertion.

At $p=2$ the exponent $1/2$ is sharp even for genuine modular forms. The normalized weight-two level-27 eigenform $\eta(3z)^2\eta(9z)^2$ has $T_2$ eigenvalue zero. Its coefficients at $2^j$ are $V_j(0)$, zero for odd $j$ and $(-2)^{j/2}$ for even $j$. Since the target coefficients are bounded after any fixed drop, this one-dimensional modular system achieves error $O_h(2^{j/2})$ in that case. The constant can depend on the drop. [Level-27 form and its Fourier expansion](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/27/2/a/a/)

## Logarithmic damping at the square-root scale

Write $\ell(t)=\log(e+t)$. Following a drop, suppose $z_0=1$ and, for fixed $c>0$ and $C\ge0$,

~~~math
           |z_j-a_{p^j}|\le C p^{j/2}\exp(-cj/\ell(j))
                     \qquad(1\le j\le k).
~~~

There are constants $A,K$ depending only on $p,c$ such that every such system satisfies

~~~math
            k-2d_k\le K\big(2+h+\log(1+C)\big)^A.                    \tag{3}
~~~

Use the angular polynomial $G_k(\theta)=\sin\theta\,F_k(2\sqrt p\cos\theta)$. Its sine coefficient at frequency $j+1$ is $p^{-j/2}\operatorname{Re}z_j$. For some $b=b(p,c)>0$ and $1\le B_0\ll_{p,c}1+C+\sum_{i=0}^h p^i$, its coefficients at frequencies $t\ge1$ have magnitudes at most $B_0\exp(-bt/\ell(t))$. This uses the bounded target and absorbs the shift by one. Orthogonality gives $\int_0^\pi G_k(\theta)\sin\theta\,d\theta=\pi/2$, so $\|G_k\|_{[0,\pi]}\ge\pi/4$ independently of $k$.

For each $m\ge1$, its $m$th derivative is bounded by $C_b B_0(C_b m\ell(m))^m$. Indeed put $y=t/\ell(t)$, so $t\ll y\log(e+y)$ since $y\gg\sqrt t$ for $t\ge1$. For $y\le m$ this bounds $t^m$ directly. For $y\ge m$, concavity gives $\log(e+y)\le(y/m)\ell(m)$, and maximizing $y^{2m}e^{-by/2}$ gives $t^m e^{-by/2}\le(C_bm\ell(m))^m$. The remaining factors sum to a constant because $\sum_t e^{-bt/(2\ell(t))}<\infty$. This also bounds the zeroth derivative by $C_b B_0$.

Rescale to $f(t)=G_k(\pi t)/(C_b B_0)$ on $[0,1]$, increasing $C_b$ if needed. All its derivatives satisfy $\|f^{(m)}\|\le M_m$, where $M_0=1$ and $M_m/M_{m-1}=D m\ell(m)$ for fixed sufficiently large $D=D(p,c)$. In fact $m!\ge(m/e)^m$ and $\ell(i)\ge(i/m)\ell(m)$ for $1\le i\le m$, so increasing $D$ absorbs the difference from the preceding derivative bound. The ratios are increasing. Bang's zero-counting theorem implies that the number $Z$ of zeros on the closed interval, with multiplicity, satisfies

~~~math
          \sum_{\log(1/\|f\|)<j\le Z}\frac{1}{D j\ell(j)}<e .
~~~

The lower bound on $\|G_k\|$ gives $\log(1/\|f\|)\le\log B_0+O_b(1)$. Comparing the sum with the integral of $1/(t\log(e+t))$ yields $Z\ll_{b,D}(2+\log B_0)^{A_D}$. In particular the bound includes zeros concentrating at $0$ or $\pi$. Each interior sign change of $F_k$ gives an interior zero of $G_k$. Using their linear factors in the preceding annihilator argument proves (3). [Bang's theorem in Nazarov, Sodin and Volberg, definition (1.6) and Theorem A](https://arxiv.org/pdf/math/0208233#page=3)

For abstract operators the power of the logarithm in this statement is sharp. Fix any $\eta,\delta>0$ and any fixed finite $h$. There are positive-weight diagonal models with real spectrum in $[-2\sqrt p,2\sqrt p]$, $z_0=1$, and, at every sufficiently large $k$,

~~~math
    d_k\le\delta k,\qquad
    |z_j-a_{p^j}|\ll_{p,h,\eta,\delta}
       p^{j/2}\exp\!\left(-j/\ell(j)^{1+\eta}\right)
                  \qquad(1\le j\le k).                                \tag{4}
~~~

Here is an explicit angular density for the construction. Center at $\pi/2$ a sum of independent uniform variables on $[-s_l,s_l]$ for $l\ge l_0$, with $s_l=16/(l\ell(l)^{1+\eta})$. Their absolute widths are summable, so $l_0$ can be chosen to put the entire distribution in an interval $I\subset(0,\pi)$ of length less than $\delta\pi/4$. View it on the circle. Write $P(t)=t/\ell(t)^{1+\eta}$. Its Fourier coefficients have magnitude at most $C_{\eta,\delta}e^{-4P(|t|)}$ at integer frequencies. For all sufficiently large $|t|$, each $l_0\le l\le\lfloor4P(|t|)\rfloor$ satisfies $|t|s_l\ge4$. The corresponding factor $|\sin(ts_l)/(ts_l)|$ is at most $1/4$, and $4\log4>4$. All other factors have magnitude at most one. This decay makes the distribution a smooth nonnegative density $b(\theta)$ supported in $I$.

Sample $b$ on the $N=4(k+1)$ equally spaced angles $\theta_l=2\pi l/N$. At each contributing node put weight proportional to $b(\theta_l)\sin\theta_l$ and eigenvalue $2\sqrt p\cos\theta_l$. The weights can be normalized to sum to one for large $k$, since their unnormalized mean tends to the positive circle mean of $b(\theta)\sin\theta$. At most $N|I|/(2\pi)+1\le\delta k$ nodes contribute eventually. The normalized moment $p^{-j/2}z_j$ is the ratio of the sampled mean of $b(\theta)\sin((j+1)\theta)$ to that of $b(\theta)\sin\theta$. In the numerator the equally spaced grid retains only Fourier frequencies congruent to $\pm(j+1)$ modulo $N$. For $j\le k$ these have magnitude at least $j+1$. Their absolute sum is $O_{\eta,\delta}(e^{-P(j)})$ because $P$ is eventually increasing and $\sum_t e^{-2P(|t|)}<\infty$. The target $a_{p^j}$ is bounded, and $p^{j/2}e^{-P(j)}\to\infty$, proving (4). This construction concerns abstract spectral measures. Producing a dimension saving with the errors in (3) for the actual score coefficients remains open.
