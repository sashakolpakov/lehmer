# A degree cutoff from radial differences on shrinking arcs

An exceptional determinant at degree $d$ produces a signal of fixed size inside the unit disk, at radii whose distance from one is of order $1/d^2$. It can be detected on **every** angular interval of length $16/\sqrt N$ when $N\le d^2<2N$. A bound on one such interval at each sufficiently large dyadic scale therefore gives an explicit last degree to check.

## The series and the cutoff

For even $d\ge8$, let $\mathcal P_d$ consist of the monic irreducible reciprocal noncyclotomic integer polynomials of degree $d$ with coefficient magnitudes at most $2^{d+1}$ and with no root-of-unity quotient between distinct roots. Use the empty list at the other positive degrees. For $P\in\mathcal P_d$, let $\Delta_k(P)$ be the Gram determinant of the coefficient vectors of $P,XP,\ldots,X^{k-1}P$ and put $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$. Fix a rational $s>1$. Set $b_d(s)=1$ if at least one member has $R(P)\le s$, and zero otherwise. The lists, including the root-quotient test, and the comparison of positive integer determinants are finite at each degree. [Admissibility tests and the determinant reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

Form the series and its radial difference at scale $N=2^j$, for integers $j\ge0$,

~~~math
 S_s(z)=\sum_{d\ge1}b_d(s)z^{d^2},\qquad r=2^{-1/N},\qquad
 D_{s,j}(t)=S_s(re^{it})-S_s(r^2e^{it}).
~~~

Both series converge absolutely. For $\ell=8/\sqrt N$ and an angular center $\theta$, average the modulus using the triangular probability density on the real interval,

~~~math
 A_j(s,\theta)=\int_{-\ell}^{\ell}
   |D_{s,j}(\theta+t)|\,\frac{1-|t|/\ell}{\ell}\,dt .
~~~

**Cutoff theorem.** If for every $j\ge J$ there exists a center $\theta_j$ with $A_j(s,\theta_j)\le 1/8$, then every exceptional degree satisfies $d^2<2^J$. One may choose the center afresh at each scale. In fact an exception anywhere in the block $N\le d^2<2N$ forces

~~~math
 \min_{\theta} A_j(s,\theta) \ge
 \beta:=\frac{3}{16}-\frac{\pi^2}{192}\ >\ \frac18.                  \tag{1}
~~~

To see this, write the coefficient of $e^{ik^2t}$ in $D_{s,j}$ as $q_k=b_k(s)u_k(1-u_k)$ with $u_k=2^{-k^2/N}$. All $q_k$ lie in $[0,1/4]$. For an exceptional $d$ in the block, $1/4<u_d\le1/2$ gives $q_d\ge3/16$. Multiply $D_{s,j}(\theta+t)$ by $e^{-id^2(\theta+t)}$ and integrate against the triangle. Its Fourier transform at an integer $v\ne0$ is

~~~math
 \left(\frac{\sin(\ell v/2)}{\ell v/2}\right)^2
 \le \frac{4}{\ell^2v^2}.
~~~

The contribution of degree $d$ is exactly $q_d$. The sum of the absolute values of all other contributions is at most

~~~math
 \frac{1}{\ell^2}\sum_{k\ge1,\,k\ne d}\frac{1}{(k^2-d^2)^2}
 \le \frac{1}{\ell^2d^2}\sum_{m\in\mathbb Z\setminus\{0\}}\frac1{m^2}
 =\frac{\pi^2}{3\ell^2d^2}\le\frac{\pi^2}{192}.
~~~

The weighted mean of the modulus bounds the absolute value of this integral. This proves (1) uniformly in the center. The final strict inequality uses $\pi^2<12$. On the positive real radius the coefficients have the same sign, so the simpler condition $S_s(r)-S_s(r^2)<3/16$ by itself excludes that block.

The scale $N^{-1/2}$ of the arc length is necessary for a bound such as (1) for arbitrary binary indicators on even squares. To see this take $d=2^k$, $N=d^2$, and the series having only the two marks $d,d+2$. At $\theta=\pi/((d+2)^2-d^2)$ their phases are opposite. On an arc of half-width $\ell$ about this center the supremum of the radial difference is at most $|q_d-q_{d+2}|+((d+2)^2-d^2)\ell/4$. The first term is $O(1/d)$ by the mean value theorem applied to $2^{-v}(1-2^{-v})$ at $v=1$ and $v=(d+2)^2/d^2$. Thus half-widths $o(N^{-1/2})$ allow the entire signal to tend to zero in an occupied block. This example concerns the spacing argument used for (1).

## Which asymptotic would suffice

If the exceptional set is finite then, uniformly in $\theta$,

~~~math
 A_j(s,\theta)\le\sum_{b_d(s)=1}(1-2^{-d^2/N})
       \le\frac{\ln2}{N}\sum_{b_d(s)=1}d^2 .
~~~

If it is infinite, there are infinitely many occupied blocks, and (1) applies at each of them. Consequently

~~~math
 \#\{d:b_d(s)=1\}\lt\infty
 \quad\Longleftrightarrow\quad
 \limsup_{j\to\infty}\min_{\theta}A_j(s,\theta)\le1/8 .
~~~

In the finite case the limit of the maxima is zero as well. For example, an upper estimate $\min_\theta A_j(s,\theta)\le C 2^{-\alpha j}$ for specified $C,\alpha>0$ and all $j\ge j_0$ gives the explicit starting scale $J=\max(0,j_0,\lceil\log_2(8C)/\alpha\rceil)$. A limit superior alone gives existence of a last degree. A numerical last degree requires a proved onset for the estimate.

The threshold in this asymptotic recovers the limiting determinant quantity. With $\min\varnothing=+\infty$, one has

~~~math
 \liminf_{d\to\infty}\min_{P\in\mathcal P_d}R(P)
 =
 \sup\left(\{1\}\cup
   \left\{s\in\mathbb Q:s>1,
        \limsup_{j\to\infty}\min_{\theta}A_j(s,\theta)\le1/8\right\}\right).
~~~

Indeed below the lower limit there are only finitely many exceptional degrees, and above it there are infinitely many. This leaves the equality independent of behavior at the endpoint. A proof at any one rational $s>1$ yields a positive uniform margin, by taking the lesser of $s-1$ and the finitely many positive margins below the cutoff. The square exponents here isolate one marked degree on an interval whose length shrinks with degree. Earlier tests use the ordinary degree indicators at fixed radii, or analytic continuation of the series that sums over every polynomial. [Fixed-radius moment tests](../2026-12-14/reading-the-last-exceptional-degree-from-derivatives-at-one-point.md) · [Continuation criterion for the full determinant series](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md)

## An unconditional interval of scales

Take the rational threshold $s=(2001/2000)^2$. The powered-discriminant bound gives $\log M(P)>1/2000$ through degree $10^{19}$, and the paired-conjugate estimate extends this through $D=275\cdot10^{17}$. The Gram inequality $R(P)\ge M(P)^2$ and $e^{1/2000}>2001/2000$ give $b_d(s)=0$ throughout this interval. [Powered-discriminant integer certificate](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md#one-integer-certificate-for-the-degree-range) · [Extension through degree 27.5 quintillion](a-uniform-binary-width-from-paired-conjugates-and-radial-volumes.md)

Consequently the test passes on **every arc through scale $j=124$**, uniformly over all unknown later coefficients. First, for any integer $D$ through which the indicators vanish,

~~~math
 \max_{\theta} A_j(s,\theta)
 \le \sum_{k>D}2^{-k^2/N}
 \le \int_D^\infty 2^{-x^2/N}\,dx
 \le \frac{N}{2D\ln2}\,2^{-D^2/N}.
~~~

The integral bound follows by multiplying the integrand by $x/D\ge1$ and integrating. At $D=10^{19}$ and $N\le2^{120}$ the prefactor is below $10^{17}$ and $D^2/N>75$. At $D=275\cdot10^{17}$ and $N\le2^{123}$ the prefactor is below $3\cdot10^{17}$ and $D^2/N>71$. In either case the upper bound is less than $1/1000$.

For the extra scale use the mean square on each arc. In the triangular probability measure, the Gram matrix of the exponentials at squares $k^2$ with $k>D$ has diagonal one. The absolute sum of the off-diagonal entries in each row is at most $\pi^2/(3\ell^2D^2)$, by the Fourier transform above and $|k^2-d^2|\ge2D|k-d|$. Bounding each cross product by the mean of the squared moduli of its two coefficients bounds the quadratic form by one plus this row sum times the squared coefficient norm. Since $q_k^2\le2^{-2k^2/N}$, Cauchy–Schwarz followed by the same integral bound gives

~~~math
 A_j(s,\theta)^2
 \le\left(1+\frac{\pi^2}{3\ell^2D^2}\right)
      \frac{N}{4D\ln2}\,2^{-2D^2/N}.
~~~

The finite-sum inequality passes to the full series by absolute convergence. At the larger $D$ and $N\le2^{124}$ one has $D^2/N>35.5$, $N/(4D\ln2)<3\cdot10^{17}$ and $\pi^2/(3\ell^2D^2)<0.002$. Thus $A_j(s,\theta)<1/64$. Also $2^{129}<D^2<2^{130}$. The degree result itself excludes exceptions in every block with $j<129$. An upper bound of $1/8$ at one center for every $j\ge129$ would therefore prove $R(P)>s$ at every degree.

## A finite cutoff from a coefficient recurrence

Write $a_m$ for the coefficient of $z^m$ in $S_s$. Suppose a polynomial-coefficient recurrence of order $h\ge1$ is proved,

~~~math
 \sum_{i=0}^{h}p_i(m)a_{m+i}=0\qquad(m\ge m_0),
~~~

where $p_h$ is a nonzero polynomial over the rationals. Choose an integer $B\ge\max(0,m_0)$ greater than every nonnegative integer root of $p_h$. Choose the least even $d\ge2$ with $d^2+1\ge B$ and $4d+3\ge h$. Then **every exceptional degree is at most $d$**. Indeed the $4d+3$ coefficients strictly between $d^2$ and $(d+2)^2$ vanish by the support on even squares. Starting at $m=d^2+1$, the recurrence propagates the first $h$ zeros there indefinitely. For the rational threshold above, if $B+h\le(D+2)^2$ with $D=275\cdot10^{17}$, already the $h$ coefficients from $B$ onward are zero by the arithmetic prefix, so the entire series vanishes. This is a sufficient condition on a recurrence for the actual indicators. Derivation of such a recurrence is open. [Related recurrence criteria](../2026-12-14/the-shortest-recurrence-that-bounds-the-exceptional-degrees.md)

## Certified evaluation at one scale

For an absolute error $\eta\in(0,1)$ take

~~~math
 K=\left\lceil\sqrt{N\log_2(2N/\eta)}\right\rceil .
~~~

Enumerate the admissible polynomials through degree $K$ to compute each $b_k(s)$ exactly. Truncating $D_{s,j}$ there changes it uniformly, and hence changes every triangular mean, by at most $\eta$. Indeed the positive integer exponents $k^2$ with $k>K$ are distinct and at least $(K+1)^2$. Their total omitted weight is at most

~~~math
 \sum_{v\ge(K+1)^2}2^{-v/N}
 =\frac{2^{-(K+1)^2/N}}{1-2^{-1/N}}
 \le 2N\,2^{-(K+1)^2/N}\le\eta .
~~~

Here $1-2^{-1/N}\ge1/(2N)$ by concavity of $1-2^{-x}$ on $[0,1]$. For a supplied computable center, a finite quadrature also has an explicit error. The truncated modulus is Lipschitz with constant at most $L=K(K+1)(2K+1)/24$, by $q_k\le1/4$. Split the interval into $M$ equal pieces, evaluate the truncated modulus at each midpoint, and weight by the exact triangle mass of that piece. The quadrature error is at most $L\ell/M$. An absolute error of at most $\eta$ in each midpoint value adds at most $\eta$ to the total. Those values can be enclosed using rational bounds for the elementary functions.

For example take $s=36/25$. The exact comparison is $25\Delta_{d^2}(P)\le36\Delta_{d^2-1}(P)$. Choose $\eta=1/256$, $K=\lceil\sqrt{2^j(j+9)}\rceil$, and $M\ge\max(1,256L\ell)$. A computed mean at most $29/256$ proves $A_j(s,\theta)\le1/8$, allowing $1/256$ each for the tail, quadrature, and midpoint evaluation. At $j=12$ the computation uses degrees through $294$. A certificate at that scale would exclude exceptional squares in $[4096,8192)$. At this precision the direct numerical evaluation already enumerates the whole block. The reduction in work would come from proving the bound across scales. A proof of the same bound at one center for **every** $j\ge12$ would give $d<64$ for every exception. For this threshold the existing exact comparisons already cover degrees through 55, leaving $56,58,60,62$ in that conditional finite search. The unrestricted all-scales estimate remains open. [Exact comparisons through degree 55](../2026-12-14/the-shortest-recurrence-that-bounds-the-exceptional-degrees.md#the-exact-doubling-limit-counts-all-marked-roots)
