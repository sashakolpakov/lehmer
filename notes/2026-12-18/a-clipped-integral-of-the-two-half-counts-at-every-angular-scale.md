# A clipped integral of the two half counts at every angular scale

Let $\mu$ be any positive measure of mass $d>0$ on the circle of length one. Extend it periodically to the line, counting full turns with multiplicity. Write
~~~math
  \Delta_{x,\ell}\mu
       =\mu([x,x+\ell/2))-\mu([x+\ell/2,x+\ell)),\qquad
  \mathcal I_b(\mu)=\int_0^\infty\int_0^1
       \min\big((\Delta_{x,\ell}\mu)^2,b^2\ell^2\big)
                      \,dx\,\frac{d\ell}{\ell^2}.
~~~
For the directions of the roots of a polynomial, the two masses are ordinary counts with multiplicity. The cutoff $b\ell$ applies independently to each difference. There is no test on larger intervals.

Use $V(t)=-\ln|1-e^{2\pi i t}|$ and, for a bounded real density $u$, put
~~~math
    B(\mu,u)=\int (V*u)\,d\mu,\qquad
    \mathcal E(u)=B(u,u)=\sum_{k\ge1}|\widehat u(k)|^2/k,\qquad
    L_b(\mu)=\sup_{0\le u\le b,\ \int u=d}
                 \big(B(\mu,u)-\mathcal E(u)/2\big).
~~~
We identify densities with their measures against normalized arclength.

**Theorem.** Take $b\ge Ad$ for a sufficiently large absolute constant $A$. At any translation $\tau$ of the dyadic tree, stop the first time an interval $J$ has $m_J=\mu(J)>b|J|/2$. Put $S_b(\tau)=\sum_J m_J^2$ over the stopped intervals. Then, uniformly in $\tau$,
~~~math
 \boxed{\displaystyle
     |\mathcal I_b(\mu)-2L_b(\mu)|\ll S_b(\tau)
                   \ll \frac{L_b(\mu)}{\ln(b/d)} .}                    \tag{1}
~~~
The integral has an exact leading constant. A single tree suffices to estimate its error. In the last two sections we compare this integral directly with a Gram determinant and reduce the periodic scale integral to arcs of length at most one.

## A comparison density

On each stopped interval replace $\mu$ by the uniform measure of the same mass, keeping the rest unchanged. This gives a density $\nu$ with $0\le\nu\le b$. Indeed the upper bound on each stopped interval follows from its parent. The remaining measure is bounded by $b/2$ times length on every dyadic interval and thus on Borel sets. Write $S=S_b(\tau)$.

Use the [stopping estimates (5) and (8)](a-stopping-rule-for-binary-arc-counts-of-the-root-directions.md#smearing-each-leaf). They give the second inequality in (1) and, for every real $v$ with $|v|\le b$,
~~~math
              |B(\mu-\nu,v)|\ll S+\sqrt{S\mathcal E(v)}.                \tag{2}
~~~
For $\Phi(u)=B(\mu,u)-\mathcal E(u)/2$, take $v=u-\nu$ for each feasible $u$. Then
~~~math
        \Phi(u)-\Phi(\nu)
                =B(\mu-\nu,v)-\tfrac12\mathcal E(v)\ll S .
~~~
The negative quadratic absorbs the square root in (2). Since $\nu$ itself is feasible,
~~~math
                       0\le L_b(\mu)-\Phi(\nu)\ll S .                  \tag{3}
~~~
Keeping the mixed term in $\Phi(\nu)$ gives the error of order $S$.

## The exact integral of two differences

For every bounded real $u$,
~~~math
      \int_0^\infty\int_0^1
         (\Delta_{x,\ell}\mu)(\Delta_{x,\ell}u)
                    \,dx\,\frac{d\ell}{\ell^2}=B(\mu,u).              \tag{4}
~~~
Indeed the constant Fourier coefficient of the difference vanishes. At each nonzero frequency $k$ the squared absolute multiplier has integral
~~~math
       \int_0^\infty \frac{4\sin^4(\pi k\ell/2)}{\pi^2 k^2}
                          \frac{d\ell}{\ell^2}=\frac1{2|k|}.
~~~
To compute it use $`\int_0^\infty \sin^4 y\,dy/y^2=\pi/4`$, obtained by writing $\sin^4 y=(1-\cos 2y)/2-(1-\cos 4y)/8$ and integrating by parts with the Dirichlet integral. The resulting multiplier is precisely that of $V$.

For each fixed length, Parseval applies to the two bounded functions of $x$. Termwise integration is justified by $\sum_{k\ne0}|\widehat\mu(k)\widehat u(k)|/|k|<\infty$, since $|\widehat\mu(k)|\le d$ and $u\in L^2$. This also gives the pairing with the continuous function $`V*u`$. The mixed integral itself is absolutely convergent. At short lengths use $`\int_0^1|\Delta_{x,\ell}\mu|\,dx\le d\ell`$ and $|\Delta_{x,\ell}u|\le\ell\lVert u\rVert_\infty$. At long lengths the full turns cancel in each difference.

## The clipping error

Put $X=\Delta_{x,\ell}\mu$, $Y=\Delta_{x,\ell}\nu$ and $T=b\ell$. Since both halves of $\nu$ have masses between zero and $T/2$, we have $|Y|\le T/2$. Consequently
~~~math
  |\min(X^2,T^2)-2XY+Y^2|
            \ll \min\big(|X-Y|^2,T|X-Y|\big).                           \tag{5}
~~~
For $|X|\le T$ the left side is $|X-Y|^2$ and $|X-Y|\le3T/2$. For $|X|>T$ use $|X-Y|>T/2$ and the triangle inequality.

Let $r_J$ be the difference $\Delta_{x,\ell}$ applied to the periodic extension of $(\mu-\nu)|_J$. Only intervals containing the left endpoint, midpoint or right endpoint modulo one can contribute, as each full copy of $J$ has signed mass zero. Use half-open intervals throughout. Thus $X-Y=\sum_J r_J$ has at most three nonzero terms. The right side of (5) is bounded by an absolute constant times the sum of the corresponding minima for the individual terms, by taking the largest absolute one.

Fix $J$ of length $s$. At $\ell\ge s$ the possible starting points $x$ for a nonzero term have total length at most $3s$. Also $|r_J|\ll m_J$, by cancellation on full copies of $J$. The square bound contributes
~~~math
             \ll m_J^2\int_s^\infty s\,\frac{d\ell}{\ell^2}
                    =m_J^2 .
~~~
At $0<\ell<s$ use $`\int_0^1|r_J|\,dx\le2m_J\ell`$, by integrating the two positive measures separately. The linear bound contributes at most
~~~math
            \int_0^s b\ell\cdot 2m_J\ell\,\frac{d\ell}{\ell^2}
                   =2bm_Js<4m_J^2 .
~~~
Summation and (4) now give $\mathcal I_b(\mu)=2B(\mu,\nu)-\mathcal E(\nu)+O(S)$. This proves (1) by (3).

## Root directions and folded measures

For a monic polynomial $Q$ of degree $d$ let $D(n)$ be the log volume of its first $n$ consecutive shifts in coefficient norm. Put $H=\ln M(Q)$, $E(n)=D(n)-nH$ and $b=n+d\ge Ad$. Let $\mu_f$ be the sum of Poisson probability measures at its roots folded into the closed disk by reflecting the outside roots to their inverse conjugates. Use a point mass at each boundary point and normalized arclength for a zero root. Then
~~~math
       \boxed{\displaystyle
         |\mathcal I_b(\mu_f)-2E(n)|\ll S_b(\tau)+d
               \ll d+\frac{E(n)}{\ln(b/d)} ,}                          \tag{6}
~~~
where $S_b(\tau)$ is formed with $\mu_f$. Indeed $E(n)\le L_b(\mu_f)\le E(n)+d/2$ by the [circle variational formula (4) and (7)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). For the passage from radially contracted measures to $\mu_f$, the Gram determinants converge by uniform convergence of the squared symbols. The linear functionals on the feasible densities converge uniformly as the contraction $r$ tends to one. By Fourier Cauchy–Schwarz their difference is bounded by
~~~math
          d\sqrt{bd}\left(\sum_{k\ge1}(1-r^k)^2/k^2\right)^{1/2},
~~~
which tends to zero. Thus (1) applies directly.

For a monic polynomial $Q$ with constant coefficient of modulus one, let $\mu$ instead count the raw root directions. By the [angular comparison (4)](a-stopping-rule-for-binary-arc-counts-of-the-root-directions.md#a-density-constrained-by-the-width), $E(n)-dH\le L_b(\mu)\le E(n)+d/2+bH$. It follows that
~~~math
          |\mathcal I_b(\mu)-2E(n)|\ll S_b(\tau)+d+bH
                       \ll d+bH+\frac{E(n)}{\ln(b/d)} .                 \tag{7}
~~~
Here the stopping estimate uses the raw directions. In the direction needed for an upper bound on the determinant, the height cost stays independent of the width. In fact (1) gives $2E(n)\le\mathcal I_b(\mu)+2dH+O(S_b(\tau))$.

## Using only arcs of length at most one

For $0<\ell<1$ put $X=\Delta_{x,\ell}\mu$ and
~~~math
     W(\ell)=\frac{\pi^2}{4\sin^2(\pi\ell/2)}-\frac1{\ell^2}.
~~~
There is an exact formula with a bounded nonnegative weight,
~~~math
       \mathcal I_b(\mu)=\int_0^1\int_0^1
        \left(\frac{\min(X^2,b^2\ell^2)}{\ell^2}
                          +W(\ell)X^2\right)\,dx\,d\ell .               \tag{8}
~~~
Adding two to the length leaves the difference unchanged, and replacing $\ell$ by $2-\ell$ gives the same difference at starting point $x-\ell$. For lengths at least one the difference has magnitude at most $d$ after full turns cancel, so no clipping occurs. Summing the weights over $2j\pm\ell$, $j\ge1$, gives $W(\ell)$ by the partial fraction expansion of the squared cosecant. The series also gives its boundedness.

For $b\ge1$ the part of (8) below $1/b$ costs $O(d)$ in total. Indeed $`\int |X|\,dx\le d\ell`$, $|X|\le d$ and $\min(X^2,b^2\ell^2)\le b\ell|X|$, giving $O(d+d^2/b^2)=O(d)$ since $b\ge d$ and $b\ge1$. For integer counts (8) is a finite calculation even without this truncation. The positions where either half changes count are the root angles shifted by $0,-\ell/2,-\ell$. Their order changes only at finitely many lengths. Between those lengths split also at the finitely many thresholds $b\ell=|X|$. Each fixed count then occupies a length in $x$ affine in $\ell$, leaving elementary one-variable integrals.

## The change of the integral with the cap

One fixed tree at $b$ also controls every larger threshold. Write
~~~math
      A(t)=\int_0^\infty\int_0^1
                    1_{\{|\Delta_{x,\ell}\mu|>t\ell\}}\,dx\,d\ell .
~~~
Then for $t\ge b$,
~~~math
   t^2 A(t)\ll S_b(\tau),\qquad
   \mathcal I_t(\mu)-\mathcal I_b(\mu)
          =2\int_b^t s A(s)\,ds\ll S_b(\tau)\ln(t/b).                 \tag{9}
~~~
In fact on the counted set $|X-Y|>t\ell/2$, using the same $\nu$ as in (5). Hence one of the at most three terms must have $|r_J|>t\ell/6$. As $|r_J|\ll m_J$, this requires $\ell\ll m_J/t$. Also the set of $x$ with $|r_J|>t\ell/6$ has measure at most $12m_J/t$ by the linear integral bound. Integrating just this indicator over $\ell$ gives $O(m_J^2/t^2)$ at all lengths, proving the first estimate. The identity follows by integrating the change of the clipped square, using Tonelli's theorem.

For a finite list of distinct atoms of masses $m_i$ with minimum circular spacing $\delta>0$, the formula becomes exact beyond $t>d/\delta$. Indeed each counted length is below $d/t$, so each interval contains at most one atom. Then $A(t)=\sum_i m_i^2/(2t^2)$ by integrating the length $\ell$ of the possible starts up to $m_i/t$ for each atom. Thus the exact slope in $\ln t$ there is $\sum_i m_i^2$.
