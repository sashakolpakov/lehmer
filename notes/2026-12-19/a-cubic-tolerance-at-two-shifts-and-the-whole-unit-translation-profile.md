# A cubic tolerance at two shifts and the whole unit translation profile

The [unconditional bound (21)](the-entropy-and-the-first-two-differences-at-ordinary-cuts.md#one-ratio-at-one-displacement-with-no-auxiliary-checks) gives a coefficient of twelve for a statistic of ordinary returns. We show that failure of uniform growth requires it to approach twelve with an error at most linear in the small energy. Even the **sum of absolute errors** in a Gaussian approximation to the translations must tend to zero on arbitrarily long prescribed intervals.

## A test on counts

Use the [ordinary return counts](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question) at an odd prime $p$ and a multiplier $y$ of order at least the bit length $n$. For integers $j$ put

~~~math
     C_j=\frac1Z\sum_{s,x}\sqrt{F_s(x)F_s(x+j)},\qquad
     e=1-C_1,\qquad B=8e-2(1-C_2).
~~~

**Theorem.** If uniform exponential ordinary subset growth fails, then for every sufficiently small $h>0$ and **every** integer $M\ge2$ there are arbitrarily large such primes and multipliers with

~~~math
 \boxed{\begin{aligned}
        e&=h+O(h^2),\qquad B=12e^2+O(e^3),
        \\ |C_j-C_1^{j^2}|&\ll \min(e^3 j^4,e)
                                      \qquad(1\le j\le M),
        \\ \sum_{j=1}^M |C_j-C_1^{j^2}|&\ll \sqrt e .
 \end{aligned}}                                                       \tag{1}
~~~

All constants are absolute. The prime can depend on both $h$ and $M$. In particular even $|C_2-C_1^4|\ll e^3$ is necessary. It would suffice for uniform growth to show that for an unbounded sequence of positive constants $A$ there are arbitrarily small $h>0$ such that at all sufficiently large primes and all eligible multipliers

~~~math
          |e-h|\le A h^2\quad\Longrightarrow\quad
                              |C_2-C_1^4|> A h^3.                    \tag{2}
~~~

Uniform growth implies (2) by the [single digit comparison](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-finite-inequality), which bounds $e$ away from zero in that case. The separation in (2) remains open.

## From an omitted digit to a linear difference equation

Under failure of growth choose a reciprocal unit $\beta$ with $H=\ln M(\beta)=h+O(h^2)$ by the [selection by powers](a-square-root-test-for-matches-at-every-large-block-length.md#choosing-a-prescribed-scale-and-many-copies). We use this unit directly, without taking a further root. Choose arbitrarily large primes admitting reduction of $\beta$ to $y$, with $\ell=n+1>M$,

~~~math
           \ell H+\deg(\beta)\ln(10\ell)<\ln p,
       \qquad -\ell^{-1}\ln(N_\ell(0)/4^\ell)\le H+H^3 .
~~~

These choices are justified by the [norm and box bounds](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length). They ensure eligibility and identify all returns and all comparisons by integer shifts of size at most $M$ with the corresponding ones on the order $\mathbb Z[\beta]$. Indeed differences of two partial readings minus such shifts have coefficient sum in absolute values at most $3\ell$.

On the order let $\phi$ be the square root of the joint law of the phase and state just after a digit in a return of length $\ell$, conditioned on this digit being zero. The phase is uniform before conditioning. Then $C_j=\langle\phi,T^j\phi\rangle$ through $M$, where $T$ translates the argument by one, with the phase unchanged. In the proof use the inner product to define $C_j$ on the order for every integer $j$.

Put $\kappa=1-e^{-2H}$. We will use an additive function $Y$ of the state with $Y(x+1)=Y(x)-2\kappa$ and prove

~~~math
 \boxed{\begin{aligned}
    \left\|\left(\frac{T-T^{-1}}2-Y\right)\phi\right\|_2
                        &\ll H^{3/2},
                  \\ \|(T-I)^3\phi\|_2&\ll H^{3/2}.
 \end{aligned}}                                                       \tag{3}
~~~

All these norms are in counting measure. Use the [return clock calculation](a-second-difference-bound-at-the-minimum-match-count.md#one-class-including-the-clock), now with a single class of length $\ell$. At a zero edge into $x$, let $u,r$ be the forward signed bias and nonzero probability at the source, and $v,s$ the reverse ones at the destination. Write $a=u-v$. Under $\nu=\phi^2$,

~~~math
 \begin{gathered}
     \mathbb E_\nu(|u|^6+|v|^6)\ll H^3,\qquad
     \|2r-1-u^2+H\|_{L^2(\nu)}+\|2s-1-v^2+H\|_{L^2(\nu)}
                            \ll H^{3/2},
     \\ Y(x)=-\gamma^2 c^*Z(x)+b^*W(x),\qquad
                         \|a-Y\|_{L^2(\nu)}\ll H^{3/2}.
 \end{gathered}                                                       \tag{4}
~~~

For the last line use the [unit displacement formula](the-individual-and-averaged-drops-on-the-same-ordinary-cuts.md#resolving-the-unit-displacement) with the squared bias error $O(H^3)$ of the [transition theorem (2)](the-transition-law-on-a-finite-graph-of-carries.md#a-stationary-process-on-a-finite-set). The density change to a zero edge is bounded by two. The [coordinate identities](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time) give $Z(1)=c$, $W(1)=-b$ and $`\gamma^2\|c\|^2=\|b\|^2=\kappa`$, proving the claimed increment.

Retaining the error in the [ratio expansion (5)](a-second-difference-bound-at-the-minimum-match-count.md#the-change-of-density-and-the-second-difference) gives

~~~math
          T^{\pm1}\phi=\phi(1\pm a+a^2/2-2H)+O_{\ell^2}(H^{3/2}).     \tag{5}
~~~

In detail the bad mass and both translated bad masses are $O(H^3)$ by (4) and the neighbor comparison there. On the good set replace $r,s$ in the smooth ratio by $(1+u^2-H)/2,(1+v^2-H)/2$ at second norm cost $O(H^{3/2})$ under $\nu$. The remaining Taylor error is bounded by $C((|u|+|v|)^3+H(|u|+|v|)+H^2)$, giving (5).

Subtract the two signs to obtain the first line of (3). Let $Y_0$ be $Y$ clipped to $[-2,2]$. Then $`\|Y_0-a\|_{L^2(\nu)}\ll H^{3/2}`$, $\mathbb E_\nu Y_0^6\ll H^3$ by boundedness and (4), and $|TY_0-Y_0|\le2\kappa$. Adding the signs gives

~~~math
       (T+T^{-1}-2I)\phi=(Y_0^2-4H)\phi+O_{\ell^2}(H^{3/2}).
~~~

The first difference of the right side has norm $O(H^{3/2})$. Indeed the increment of $Y_0^2$ is bounded by $C H(|Y_0|+H)$, and $`\|Y_0^2(T-I)\phi\|_2\ll H^{3/2}`$ by (5), Hölder and the sixth moments. The increment bound can be used against $T\phi$ as well, by shifting back. Since $T$ is unitary, this proves the second line of (3). We also have $e=O(H)$ and $B=O(H^2)$ from (5).

## A differential equation on the frequency circle

Split the state space by phase and by cosets of $\mathbb Z$ in the order. Along each occupied line choose an origin and take the Fourier series with convention $\widehat f(\theta)=\sum_n f(n)e^{-\mathrm i n\theta}$. On $[-\pi,\pi]$ use normalized measure $d\theta/(2\pi)$, and write

~~~math
       Q(\theta)=\sum_{\rm lines}|\widehat\phi(\theta)|^2,\qquad
       R(\theta)=\kappa Q'(\theta)+\sin\theta\,Q(\theta).
~~~

Here $Q$ is a probability density and its cosine coefficients are $C_j$. With $q=1-\cos\theta$, we have

~~~math
 \begin{aligned}
     &\int q Q=e,\qquad 4\int q^2 Q=B,\qquad
                               \int q^3 Q\ll H^3,
     \\ &\int R^2/Q\ll H^3 .
 \end{aligned}                                                       \tag{6}
~~~

Use zero at a vanishing denominator. The third moment is the second line of (3) by Parseval. For the last estimate the transform of the first residual in (3) is

~~~math
       \mathrm i\sin\theta\,\widehat\phi
          -Y(0)\widehat\phi+2\mathrm i\kappa\,\widehat\phi'
~~~

on each line, with $Y(0)$ denoting its value at the chosen origin. Multiply by $\overline{\widehat\phi}$, sum the imaginary parts and apply Cauchy–Schwarz. The real constants at the origins disappear.

Integration against any smooth periodic $\psi$ now gives

~~~math
     \int \psi\sin\theta\,Q
       =\kappa\int\psi' Q+O\left(H^{3/2}\sqrt{\int|\psi|^2Q}\right).   \tag{7}
~~~

Use first $\psi=\sin\theta$ and then $\psi=q\sin\theta$. The latter squared is at most $2q^3$, so the error gains another power of $H$. This yields

~~~math
 \begin{aligned}
       2e-B/4&=\kappa(1-e)+O(H^2),
       \\ B/2&=\kappa(3e-B/2)+O(H^3).
 \end{aligned}
~~~

Indeed $\sin^2\theta=2q-q^2$ and $(q\sin\theta)'=3q-2q^2$. Since $e=O(H)$ and $B=O(H^2)$, we have $2e=\kappa+O(H^2)$ and $B=12e^2+O(e^3)$. This proves the first line of (1).

## Absolute summability of the errors

Let $P$ be the density in normalized circle measure of a real normal of variance $\sigma^2=-2\ln C_1$ reduced modulo $2\pi$. Its cosine coefficients are $C_1^{j^2}$ and $\sigma^2=\kappa+O(H^2)$. It satisfies

~~~math
    \int(\kappa P'+\sin\theta\,P)^2/P\ll H^3,\qquad
    \int q^3 P\ll H^3,\qquad \|P\|_\infty\ll H^{-1/2}.
~~~

For the first bound use the real normal density on the line before summing its translates. The residual divided by that density is $\sin x-\kappa x/\sigma^2=O(|x|^3+H|x|)$. Cauchy–Schwarz over the translates preserves the squared bound. The other claims follow from the sixth moment and summing the Gaussian densities.

Put $U=Q-P$ and $`r=\kappa U'+\sin\theta\,U`$. By (6) and Cauchy–Schwarz, $`\|r\|_1\ll H^{3/2}`$. On $[0,\pi]$ solve the equation from zero,

~~~math
       U(x)=U(0)e^{(\cos x-1)/\kappa}
              +\int_0^x e^{(\cos x-\cos v)/\kappa} r(v)\,dv/\kappa .
~~~

For $0\le v\le x\le\pi$ we have $\cos v-\cos x\ge2\sin^2((x-v)/2)\gg(x-v)^2$. Thus the integral term has supremum $O(\sqrt H)$ and first norm $O(H)$. Use evenness on the other half. The homogeneous factor has integral comparable to $\sqrt H$ and $\int U=0$. Therefore

~~~math
              \|U\|_\infty\ll\sqrt H,\qquad
              \|U\|_1\ll H,\qquad \|U\|_2^2\ll H^{3/2}.
~~~

In particular $`\|Q\|_\infty\ll H^{-1/2}`$, so the weighted estimates give $`\|r\|_2^2\ll H^{5/2}`$. Expanding the square and integrating by parts,

~~~math
            \kappa^2\|U'\|_2^2
                  \le \|r\|_2^2+\kappa\|U\|_2^2\ll H^{5/2}.
~~~

Write $d_j=C_j-C_1^{j^2}$. The first norm gives $|d_j|\ll H$. Parseval and Cauchy–Schwarz give the stronger summed conclusion

~~~math
      \sum_{j\in\mathbb Z}|d_j|
        \le\left(\sum_j(1+Hj^2)^{-1}\right)^{1/2}
             \left(\|U\|_2^2+H\|U'\|_2^2\right)^{1/2}
                    \ll\sqrt H .
~~~

This sum on the order controls the finite list in the prime field.

## Retaining the cubic tolerance near zero

We have $d_0=d_1=0$ and $d_2=O(H^3)$ by the first line of (1). Apply (7) to $Q$ and to $P$ with

~~~math
                        \psi=\sin(j\theta)-j\sin\theta.
~~~

Since $|\psi|\ll j^3 q^{3/2}$ on $[-\pi,\pi]$, the two errors are $O(j^3 H^3)$. Subtracting gives

~~~math
      d_{j-1}-d_{j+1}+j d_2
                          =2\kappa j d_j+O(j^3 H^3).
~~~

Thus $M_j=\max_{0\le i\le j}|d_i|$ satisfies $M_{j+1}\le (1+2\kappa j)M_j+C j^3 H^3$. Through $j\le H^{-1/2}$ the product of the factors is bounded, giving $|d_j|\ll H^3 j^4$. Beyond this range use the first norm estimate above. Since $H\sim e$, this completes (1).

## Total variation at the same precision

At the same primes we also have the following refinement for the original match loss at one,

~~~math
         D=\tfrac12\sum_{s,x}|\nu(s,x+1)-\nu(s,x)|
                          =2\sqrt{e/\pi}+O(e^{3/2}).                 \tag{8}
~~~

This estimate is useful because the leading term has order $\sqrt e$. An error of order $e$ would compete with the second term of the Abel minimum.

Squaring (5) gives

~~~math
             T^{\pm1}\nu-\nu
                 =\nu(\pm2a+2a^2-4H)+O_{\ell^1}(H^{3/2}).
~~~

This uses Cauchy–Schwarz on the residual and the sixth moments for the other terms. Put $X=Y/\sqrt\kappa$. The law of $X$ under $\nu$ has total variation at most $D=O(\sqrt H)$ from its translate by $2\sqrt\kappa$ by the increment formula and $D^2\le2e$. Testing on half-lines bounds the mass of each half-open interval of length $2\sqrt\kappa$ by $D$. Subtracting the two signed formulas above and using (4) yields for bounded $\psi$,

~~~math
    \mathbb E_\nu
         \frac{\psi(X+2\sqrt\kappa)-\psi(X-2\sqrt\kappa)}{4\sqrt\kappa}
           =\mathbb E_\nu X\psi(X)+O(H\|\psi\|_\infty).
~~~

Choose the odd function given for $x\ge0$ by

~~~math
        \psi(x)=-1+\sqrt{2/\pi}\int_0^\infty e^{-xu-u^2/2}\,du .
~~~

It vanishes at zero, has a Lipschitz first derivative and bounded third derivative on each open half-line, and satisfies $\psi'(x)-x\psi(x)=|x|-\sqrt{2/\pi}$ by integration by parts. Replacing the centered quotient by the derivative costs $O(H)$ in expectation. Indeed outside $|X|\le2\sqrt\kappa$ this follows by Taylor expansion, and inside that interval the cost is $O(\sqrt H)$ on a set of probability $O(\sqrt H)$. Consequently $\mathbb E_\nu|Y|=\sqrt{2\kappa/\pi}+O(H^{3/2})$.

By averaging the absolute differences in the two orientations and using the elementary formula for $|x+y|+|x-y|$,

~~~math
       D=\mathbb E_\nu\max(|a|,|a^2-2H|)+O(H^{3/2}).
~~~

The maximum differs from $|a|$ only when $|a|\le 4H$ or $|a|>1$ for small $H$. The second set costs $O(H^3)$ by (4). The first costs $O(H^{3/2})$ since its probability is $O(\sqrt H)$ by the interval bound for $|Y|\le5H$ and $\Pr(|a-Y|>H)\ll H$. Replace $a$ by $Y$ in the absolute moment by (4) and use $\kappa=2e+O(e^2)$ to obtain (8).
