# Irrational radial limits of the centered benchmark score series

Write $e(x)=\exp(2\pi i x)$. Choose one root $e(\alpha_j)$ from each of the four conjugate pairs on the unit circle of the degree-ten benchmark. On $\mathbb T^4$ put

~~~math
 f_0(x)=10\ln 2+\ln\left\|\prod_{j=1}^4
       (Z-e(x_j))(Z-e(-x_j))\right\|_1,\qquad C=\int_{\mathbb T^4} f_0 .
~~~

Here the norm sums the absolute coefficients. Take either centered observable $f=f_0-C$ or $`f=2f_0-f_0(2\,\cdot)-C`$. Both are Lipschitz. For $Q=1$ take $W(m)=1$, and for $Q=31$ take $W(m)=\mathbf1_{31\nmid m}$. Consider

~~~math
      R(q)=\sum_{m\ge1} W(m)\big(f(m\alpha)+u_m\big)
                 \frac{q^m}{1+q^m},\qquad |u_m|\ll e^{-c m}.
~~~

This includes arbitrary changes to finitely many weights. For the fixed benchmark it gives the centered residual of either its ordinary log score or its dyadic difference. If the first drop never occurs, these are also the actual centered residuals for the unrestricted minima. The four chosen roots are multiplicatively independent modulo torsion. Thus $1,\alpha_1,\ldots,\alpha_4$ are rationally independent. [Benchmark score, torus observable and independence proof](../2026-12-16/the-divisor-term-at-the-cusp-of-the-unrestricted-score-series.md#the-second-term-and-the-first-drop)

**Theorem.** The limit $\lim_{t\downarrow0}tR(e^{-t}e(\theta))$ exists at every irrational angle $\theta$. It is zero unless there are $\ell>0$, $h\in\mathbb Z^4$, and $c\in\mathbb Z/Q\mathbb Z$ such that

~~~math
                         \ell\theta+h\cdot\alpha+c/Q\in\mathbb Z .        \tag{1}
~~~

If there is a solution, let $(\ell_0,h_0,c_0)$ have least positive $\ell$. With Fourier coefficients in the convention $f(x)=\sum_h\widehat f(h)e(h\cdot x)$ and $W(m)=\sum_c\widehat W(c)e(cm/Q)$, the limit is the absolutely convergent series

~~~math
          \sum_{j\ge1}\frac{(-1)^{j\ell_0-1}}{j\ell_0}
                        \widehat f(jh_0)\widehat W(jc_0).                  \tag{2}
~~~

The Fourier convention specifies coefficient signs and requires no pointwise convergence of the Fourier series of $f$. The limit is nonzero on a dense set of irrational angles. The unit circle is consequently a natural boundary for both choices of observable and mask.

## Passing to the radial limit

Put $X=1/t$. The proof of the whole-circle estimate bounds the contribution of any subinterval of $[M,2M]$, $1\le M\le X$, after division by $X$, by $O(M^{-\kappa}+\sqrt{M/X})$ for some $\kappa>0$. Indeed the small-denominator progression estimate applies unchanged on a subinterval, and in the large-denominator case the absolute bound on the entire block suffices. These estimates apply to the masked centered weight. The finite and exponentially small corrections may also be discarded at each irrational angle: each individual normalized kernel tends to zero and is bounded in modulus by $1/m$. [Whole-circle estimate for the centered residual](a-divisor-eisenstein-correction-on-the-whole-circle-for-the-ordinary-scores.md)

For fixed $L\ge2$ and $0<\epsilon<1/2$, dyadic summation bounds the normalized contribution from $L\le m<\epsilon X$ by $O(L^{-\kappa}+\sqrt\epsilon)$. For $m<L$ each normalized term tends to zero at the fixed irrational angle. It remains to evaluate the part $m\ge\epsilon X$ before letting $\epsilon$ decrease to zero.

Expand the kernel as $\sum_{\ell\ge1}(-1)^{\ell-1}e^{-\ell m/X}e(\ell m\theta)$. After division by $X$ its tail in $\ell$ is summable uniformly in $X\ge1$, since the $m$-sum at each $\ell$ is bounded by $e^{-\epsilon\ell}(1+1/\ell)$. For fixed $\ell$, approximate $f$ uniformly by trigonometric polynomials. The normalized geometric sum of a mode $e(m(\ell\theta+h\cdot\alpha+c/Q))$ with the radial weight tends to zero unless (1) holds. For a resonant mode its limit is $e^{-\ell\epsilon}/\ell$. Rational independence gives at most one pair $(h,c)$ at a specified $\ell$. Uniform trigonometric approximation therefore gives the same formula with the actual Fourier coefficients. All solutions of (1) with $\ell>0$ are multiples of the minimal one, by subtracting solutions and using the uniqueness at $\ell=0$. At an irrational angle $h_0\ne0$. Translating the integral defining $\widehat f(jh_0)$ by a vector of length $O_{h_0}(1/j)$ that changes the sign of its character gives $|\widehat f(jh_0)|\ll_{h_0}1/j$ by Lipschitz continuity. Thus removing $e^{-j\ell_0\epsilon}$ is justified by absolute convergence. Sending $L$ to infinity and $\epsilon$ to zero proves (2).

## Dense nonzero irrational limits

Both observables are nonconstant. The coefficient norm in $f_0$ is $256$ when all four phases equal $1$, and $16$ when they all equal $i$. If $2f_0(x)-f_0(2x)$ were constant, iteration and boundedness would force $f_0$ itself to be constant. Hence some nonzero Fourier coefficient occurs. For $h\ne0$ write

~~~math
                     B(h)=\sum_{j\ge1}\widehat f(jh)/j .
~~~

At least one $B(h)$ is nonzero, since Möbius inversion gives $\widehat f(h)=\sum_{j\ge1}\mu(j)B(jh)/j$. The double series is absolutely convergent by the $O_h(1/n)$ bound on $\widehat f(nh)$ and $\sum_n d(n)/n^2<\infty$, with $d(n)$ the divisor count.

Fix such an $h$, let $k$ run over the powers of two $k=2^s$ with $s\ge1$, and take any odd integer $a$. At $\theta=(a-h\cdot\alpha)/k$, the resonances have exactly $(\ell,h',c)=(jk,jh,0)$. Indeed (1) and rational independence imply $h'=\ell h/k$ and $k\mid Q\ell a$. Both $Q$ and $a$ are odd, so $k\mid\ell$, and then $c=0$. The angle is irrational. Its limit is $-\widehat W(0)B(h)/k\ne0$, and these angles are dense as $s$ grows. Analytic continuation across any open arc would give bounded radial values on a smaller arc, contrary to this conclusion.

## The optimal scale even after refitting the two comparison terms

Take the unmasked ordinary benchmark log score series $B_0$, let $\lambda$ be the benchmark log measure, and put $E_0=\sum_{m\ge1}m q^m/(1+q^m)$ and $J=\sum_{m\ge1}q^m/(1+q^m)$. Write $`\|\cdot\|_X`$ for the supremum on $|q|=e^{-1/X}$. Then

~~~math
                 \inf_{a,c\in\mathbb C}\|B_0-aE_0-cJ\|_X\asymp X
                           \qquad (X\to\infty).
~~~

The same holds for the actual minimum series if there is no drop. The whole-circle bound gives the upper estimate at $a=\lambda$, $c=C$. Consider any fit having error at most a fixed multiple of $X$. Writing $r=e^{-1/X}$, one has $E_0(r)\asymp X^2$, $J(r)=O(X)$, $E_0(-r)=O(X^2)$ and $J(-r)=-(X/2)\ln X+O(X)$. For the last identity the odd terms with $m\le X$ are $-X/m+O(1)$ and the even terms and tail cost $O(X)$. Comparison at $r$ and $-r$ gives

~~~math
       X|a-\lambda|\ll1+|c-C|,\qquad
       |c-C|\ln X\ll1+X|a-\lambda|.
~~~

Consequently $a-\lambda=O(1/X)$ and $c-C=O(1/\ln X)$ uniformly over these fits.

At any fixed irrational angle $\theta$ one has $E_0(re(\theta))=o(X^2)$ and $J(re(\theta))=o(X\ln X)$. For the first estimate $m\le\epsilon X$ costs at most $\epsilon X^2$, as $m/(e^{m/X}-1)\le X$. For the rest expand the kernel as above: each mode has zero limiting mean since $\ell\theta\notin\mathbb Z$, and the fixed lower cutoff gives a summable exponential tail in $\ell$ even with the extra weight $m/X$. For the second estimate the terms $m\le X$ at distance at least $\epsilon$ from a half-integer in $m\theta$ cost $O(X/\epsilon)$. The other indices contribute in absolute value at most $X\sum 1/m$ on a set of density $2\epsilon$ by equidistribution, so their harmonic sum is $2\epsilon\ln X+o(\ln X)$ by partial summation. The tail costs $O(X)$. Let $\epsilon\downarrow0$ in both estimates.

At a fixed irrational angle with nonzero limit (2), changing $(\lambda,C)$ to any of the indicated fits therefore changes the series by $o(X)$ uniformly. The resulting lower bound of a positive constant times $X$ proves the assertion.

## An obstruction to holomorphic modularity

In fact $F(z)=R(e(z))$ cannot be a holomorphic modular form of any nonnegative integral weight on a congruence subgroup, allowing a unitary character. Every real quadratic irrational $\xi$ is nonresonant: (1) would imply that $e(\xi)$ is algebraic, whereas $e(\xi)=(-1)^{2\xi}$ with $\log(-1)=i\pi$ is transcendental by the Gelfond–Schneider theorem. Thus $yF(\xi+iy)\to0$. [Gelfond–Schneider theorem](https://people.math.harvard.edu/~siu/math113/20_gelfond_scheider_theorem_on_transcendental_numbers.pdf#page=7)

Choose a hyperbolic element of the group, for instance a suitable positive power of the matrix with rows $(2,1)$ and $(1,1)$, and let $\xi$ be its attracting fixed point. For any $z$ on its invariant semicircle, $z_n=\gamma^n z$ approaches $\xi$ and satisfies $|\Re z_n-\xi|=O_z(y_n^2)$ for $y_n=\Im z_n$. The whole-circle bound $F(x+iy)=O(1/y)$ and Cauchy's derivative estimate give $F'(x+iy)=O(y^{-2})$ uniformly for small $y$. Hence $y_n F(z_n)\to0$. If $F$ had weight $w\ge2$, its transformation law would give

~~~math
          y_n|F(z_n)|=(\Im z)^{w/2} y_n^{1-w/2}|F(z)| .
~~~

This forces $F$ to vanish on the whole semicircle, contradicting its nonzero radial limits.

For weight one, holomorphy at the finitely many cusps bounds every relevant slash transform on the standard fundamental domain. Reducing $z=\theta+iy$ into that domain by a matrix with bottom row $(c,d)$ gives $y|F(z)|\ll y/|cz+d|$. This upper bound tends to zero at every fixed irrational $\theta$ uniformly over all primitive $(c,d)$: for large $|c|$ it is at most $1/|c|$, and for bounded nonzero $c$ the distance of $c\theta$ to the nearest integer is positive. This contradicts (2) at the angles constructed above. Weight zero gives bounded values throughout the upper half-plane by the same finite-domain reduction. [Modular transformations and the fundamental domain](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=6)

The obstruction concerns the centered benchmark series. It gives no decision on whether the first drop occurs.
