# A degree cutoff from dyadic moments of the determinant series

For each even degree $d\ge8$, take the monic irreducible reciprocal noncyclotomic polynomials in $\mathbb Z[X]$ with coefficient magnitudes at most $2^{d+1}$ and no root-of-unity quotient between distinct roots. Write $\Delta_k(P)$ for the Gram determinant of the coefficient vectors of $P,XP,\ldots,X^{k-1}P$. Give degree $d$ the nonnegative rational weight

~~~math
 R(P)=\frac{\Delta_{d^2}(P)}{\Delta_{d^2-1}(P)},\qquad
 c_d=\sum_{\deg P=d} R(P)^{-d^2}.
~~~

Use zero for an empty degree. The generating function $F(z)=\sum_d c_d z^{d^2}$ has finite positive moments $U_k=\sum_d c_d d^{2k}$ at every integer $k\ge0$. Put $m_k=U_k/U_0$. For $j\ge0$ define the doubling ratio $Q_j=m_{2k}/m_k^2$ at $k=2^j$, and set

~~~math
 S_J=\sum_{j=0}^{J-1}\left(2^{-j}\log Q_j-\log4\right),
 \qquad S_0=0.
~~~

The geometric mean of $Q_j^{1/2^j}$ over the first $J$ scales tends to **four unconditionally**. A uniform gap above one for the determinant ratios is equivalent to the stronger assertion $\sup_J S_J<\infty$. A specified upper bound on this cumulative excess supplies an explicit last degree to check. The currently proved upper bound on the cumulative excess is $6\log J-6\log\log J+O(1)$. [Coefficient bounds and generating-function radius](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#what-the-coefficients-actually-measure) · [Reduction to the degree-squared ratio](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## From a cumulative bound to a last degree

The exact identity

~~~math
 S_J=2\log\frac{m_{2^J}^{1/2^J}}{2^J m_1}                              \tag{1}
~~~

follows by dividing $\log Q_j=\log m_{2k}-2\log m_k$ by $k$ and telescoping. Suppose $S_J\le A$ for all $J\ge0$. Set $B=m_1 e^{A/2}$. For every dyadic $k$, (1) gives $m_k\le(Bk)^k$. At any degree with $d^2\ge eB$, take the largest dyadic $k\le d^2/(eB)$. Then $k>d^2/(2eB)$ and

~~~math
 c_d\le U_0\left(\frac{Bk}{d^2}\right)^k\le U_0e^{-d^2/(2eB)} .
~~~

In particular, choose any $1<s<\exp(1/(2eB))$. Every polynomial with $R(P)\le s$ has

~~~math
 d^2\le \max\left(eB,\frac{\log\max(1,U_0)}{1/(2eB)-\log s}\right).   \tag{2}
~~~

Indeed its contribution to $c_d$ is at least $s^{-d^2}$. The degree lists up to (2) can be enumerated and their determinants are integers. The quantities $U_0$ and $m_1$ have effective upper bounds by the coefficient tail below. Outward rational bounds can be used for $B$ and the stopping degree.

Conversely, a uniform gap implies $F(q)<\infty$ for some $q>1$ by the radius formula for the complete degree series. The inequality $t^k\le k!e^t$ for $t\ge0$ gives $m_k\le[F(q)/U_0]k!/(\log q)^k$. Thus $m_k^{1/k}/k$ is bounded and (1) gives the claimed equivalence. [Radius formula and the coefficient-box count](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#what-the-coefficients-actually-measure)

## The mean amplification on the full degree list

Write $\ell(k)=(\log\log k/\log k)^3$ for sufficiently large $k$. The unconditional derivative estimate gives $(U_k/k!)^{1/k}=O(1/\ell(k))$. Stirling's formula therefore gives

~~~math
 \log\big(m_k^{1/k}/k\big)\le
          3\log\log k-3\log\log\log k+O(1).
~~~

At $k=2^J$ this and (1) give the claimed upper bound on $S_J$. For a uniform lower bound take the distinct noncyclotomic factors of the shifts of $X^3-X-1$ by their reciprocals. Their large degrees have bounded gaps, and their determinant ratios converge to $\rho^2$ for the real root $\rho>1$ of $X^3-X-1$. Their large factors are Salem, so all are on the normalized list. Choose one of degree $d=\sqrt k+O(1)$ and any fixed $C>\log\rho^2$. Its contribution gives $U_k\ge e^{-Cd^2}d^{2k}$ for all sufficiently large $k$. Hence $m_k^{1/k}/k$ is bounded below by a positive constant. Together the two bounds give

~~~math
 -O(1)\le S_J\le6\log J-6\log\log J+O(1),\qquad
 \left(\prod_{j\lt J}Q_j^{1/2^j}\right)^{1/J}=4\exp(S_J/J)\longrightarrow4 .
~~~

Thus the limit four allows logarithmic accumulation in (2)'s input $A$. The missing estimate is a bounded upper partial sum. [Unconditional derivative estimate](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#the-unconditional-asymptotic-for-the-derivatives) · [The plastic family, bounded degree gaps and determinant ratios](two-terms-for-the-gaussian-degree-sum-of-the-plastic-seed.md#summing-the-occupied-degrees)

## A sufficient inequality between finite rational sums

For each $j$ write $k=2^j$. Fix a degree $d_0$ and any one term $a=R(P_0)^{-d_0^2}>0$ in $c_{d_0}$, for instance the degree-ten Lehmer polynomial's term. Choose an integer $D>d_0$ satisfying

~~~math
 \log D\ge32,\qquad D/(\log(3D))^2\ge2\sqrt k,\qquad
 2e^{-D}/(1-e^{-1})\le a/16 .
~~~

For $l=0,k,2k$ let $U_l^{<D}=\sum_{d<D}c_dd^{2l}$. All three omitted tails are at most $a/16$ by the effective derivative estimate, and all three partial sums are at least $a$. Thus each $U_l/U_l^{<D}$ lies in $[1,17/16]$. Form the rational number

~~~math
 \widehat Q_j=\frac{U_0^{\lt D} U_{2k}^{\lt D}}{(U_k^{\lt D})^2}.
~~~

The difference between $\log Q_j$ and $\log\widehat Q_j$ is bounded in absolute value by $2\log(17/16)<1/8$. The resulting error in any $S_J$ is below $1/4$, since $\sum_j2^{-j}=2$. For each scale a sufficiently large constant times $\sqrt k(\log(2k))^2$ eventually suffices for $D$. [Effective truncation of the derivative moments](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#the-unconditional-asymptotic-for-the-derivatives)

For example it would suffice to prove that there are specified integers $C,j_0\ge1$ such that for every $j\ge j_0$,

~~~math
             \widehat Q_j\le 4^{2^j}\,2^{\lceil C2^j/(j+1)^2\rceil}.    \tag{3}
~~~

This is a comparison of two rationals after multiplication by the denominator. Its contribution to the cumulative excess is bounded by the sums of $C\log2/(j+1)^2$ and $2^{-j}\log2$, plus the bounded truncation error. Equation (2) then applies after evaluating the finite prefix. More general summable allowances work as well. Inequality (3) on the full sequence of scales remains open.

## What the excess looks like in a family with a genuine cutoff

Use only the plastic-family factors above and define $c_d,U_k,m_k,Q_j$ for this restricted series. Put $b=2\log\rho$. On its large occupied degrees the coefficient estimate is $\log c_d=-bd^2-d+O(1)$, uniformly. The bounded degree gaps therefore give

~~~math
 \log U_k=k\log\frac{k}{be}-\sqrt{k/b}+O(1).
~~~

In detail, at $t_0=\sqrt{k/b}$ the function $f(t)=2k\log t-bt^2-t$ has derivative $-1$ and second derivative at most $-2b$ everywhere on $t>0$. Hence $f(d)\le f(t_0)-(d-t_0)-b(d-t_0)^2$ and the sum of $e^{f(d)-f(t_0)}$ over positive integral $d$ is bounded uniformly. At an occupied degree within bounded distance of $t_0$ the second derivative has bounded magnitude as $k\to\infty$, giving the matching lower bound. The fixed initial coefficients can be absorbed in the same bounded factors. Substitution in the doubling ratio yields

~~~math
                 \log Q_j-k\log4=(2-\sqrt2)\sqrt{k/b}+O(1),
                  \qquad k=2^j.
~~~

Even here the *unnormalized* excess grows without bound. Its contribution divided by $k$ is summable on dyadic scales, and (3) holds eventually for any fixed $C>0$. In this family the exact degree-count polynomial for $R(P)\le\rho^2$ is $3z^{10}$. [Coefficient asymptotic at the critical tilt](two-terms-for-the-gaussian-degree-sum-of-the-plastic-seed.md#summing-the-occupied-degrees) · [Exact last degree](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#a-family-with-an-actual-last-degree)
