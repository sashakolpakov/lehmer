# The sharp coefficient-length bound for Graeffe root squaring

Let $F$ be a real monic polynomial of degree $d\ge1$. Write $L(F)$ for the sum of its absolute coefficients and $F^{[2]}$ for the monic polynomial whose roots are the squares of those of $F$, counted with multiplicity. The optimal constant in the reverse root-squaring inequality is

~~~math
 \frac{L(F)^2}{L(F^{[2]})}\le B_d,\qquad
 B_d=\frac12\prod_{\zeta^d=(-1)^{d+1}}|1+\sqrt\zeta|^2
       <\exp\!\left(\frac{4\mathcal G}{\pi}d\right),            \tag{1}
~~~

where the square root has nonnegative real part and $\mathcal G=\sum_{k\ge0}(-1)^k/(2k+1)^2$ is Catalan's constant. Equality in the first inequality occurs at each degree, including odd degrees. For the dyadic score minimum this gives $d_{j+1}>0.37278\,d_j$ at every width, for every choice of winners at the two widths.

For even degree and roots on the unit circle, the same finite-degree constant was derived previously. Formula (1) extends it to arbitrary real monic polynomials and includes odd degree. [Earlier circle-pair bound](../2026-12-15/the-sharp-coefficient-norm-ratio-for-circle-pairs.md)

The exponential constant also follows from Boyd's real-factor inequality on the unit circle. Factor $F(T)F(-T)$ over the reals into linear and conjugate-quadratic factors. Each factor has unit-circle supremum equal to its coefficient length, attained at $1$ or $-1$. Apply Boyd's bound to all these factors and bound the supremum of their product by $L(F^{[2]})$. The following direct proof gives the optimal finite-degree constant for coefficient length. [Boyd, *Sharp Inequalities for the Product of Polynomials*](https://academic.oup.com/blms/article-abstract/26/5/449/449730) · [Pritsker's account of the disk constants, equations (1.8) and (1.9)](https://arxiv.org/abs/math/0101164)

## An integral for the factors

The probability measure $d\mu(t)=dt/(\pi\sqrt t(1+t))$ on $t>0$ is invariant under $t\mapsto1/t$. For every complex $z$,

~~~math
 2\ln|1+\sqrt z|=\int_0^\infty\ln|z+t|\,d\mu(t).               \tag{2}
~~~

On $z>0$, substitute $t=u^2$ in the derivative of the right side. Partial fractions give

~~~math
 \frac2\pi\int_0^\infty\frac{du}{(1+u^2)(z+u^2)}
      =\frac1{\sqrt z(1+\sqrt z)}.
~~~

This agrees with the derivative of $2\ln(1+\sqrt z)$, including at $z=1$ by continuity. At $z\downarrow0$ the constant is fixed by $\int\ln t\,d\mu=0$, using inversion and absolute convergence. Replacing the two logarithms by their principal holomorphic branches extends the equality to the slit plane by the identity theorem. At $z=-a$, $a>0$, take boundary values vertically. Near $t=a$ the density is bounded and $|\ln|t-a+i\epsilon||$ is dominated locally by a constant plus $|\ln|t-a||$. Away from this point dominated convergence is immediate. Both choices of the purely imaginary square root give the same absolute value on the left.

For a real root $\alpha$, the squared length of $T-\alpha$ is $|1+\sqrt{\alpha^2}|^2$. For a conjugate pair $\alpha,\bar\alpha$, its monic quadratic has length $1+2|\operatorname{Re}\alpha|+|\alpha|^2=|1+\sqrt{\alpha^2}|^2$. Thus its squared length is the product of that last expression over both roots. Applying submultiplicativity to the real factorization, and then (2) to each root of $H=F^{[2]}$, gives

~~~math
 2\ln L(F)\le\int_0^\infty\ln|H(-t)|\,d\mu(t).                 \tag{3}
~~~

## The sharp integral bound

Write $H(T)=\sum_{h=0}^d c_hT^h$ and give $h$ probability $|c_h|/L(H)$. For $0<t<1$ put $Y=t^h$. Since $t^d\le Y\le1$, the inequality $(1-Y)(Y-t^d)\ge0$ gives $\mathbb EY+t^d\mathbb EY^{-1}\le1+t^d$. Applying the arithmetic-geometric mean inequality and bounding the two evaluations termwise yields

~~~math
 \frac{|H(-t)H(-1/t)|}{L(H)^2}
 \le (\mathbb EY)(\mathbb EY^{-1})
 \le\frac{(1+t^d)^2}{4t^d}.
~~~

Pairing reciprocal arguments in (3) now gives

~~~math
 2\ln L(F)-\ln L(H)\le\int_0^\infty
                  \ln\!\left(\frac{1+t^d}{2}\right)d\mu(t)=\ln B_d. \tag{4}
~~~

To evaluate the integral, set $H_*(T)=T^d+(-1)^d$. Then $|H_*(-t)|=1+t^d$ and $L(H_*)=2$. Applying (2) at its roots proves the product in (1). The roots of $H_*$ avoid $-1$, occur in conjugate pairs, and include the single real root $1$ precisely when $d$ is odd. Taking their principal square roots gives a real monic $F_*$ with $F_*^{[2]}=H_*$. Its real linear and quadratic factors all have alternating coefficient signs because their roots have positive real part. Their product therefore attains equality in submultiplicativity. The two endpoint coefficients of $H_*$ give equality in the reciprocal evaluation bound. This proves sharpness in both parities.

Finally $(1+t^d)/2<\max(1,t)^d$ for $t\ne1$. Substitute $t=u^2$ and then $u=1/v$ to obtain

~~~math
 \int_1^\infty\ln t\,d\mu(t)
   =\frac4\pi\int_0^1\frac{-\ln v}{1+v^2}\,dv
   =\frac{4\mathcal G}{\pi}.
~~~

The alternating geometric partial sums are bounded on $[0,1]$, so dominated convergence against $-\ln v$ gives the last identity. Formula (4) also yields $\ln B_d=(4\mathcal G/\pi)d-\ln2+o(1)$ as $d\to\infty$, since the remaining integral of $\ln(1+\min(t,t^{-1})^d)$ tends to zero by dominated convergence.

## Consecutive winners and the benchmark

At $m_j=64\cdot2^j$ write $g_j=\min_P\ln(2^{\deg P}L(P^{[m_j]}))$ over minimal polynomials of nontorsion algebraic units. If $d_j$ is any winning degree, direct root squaring gives $d_j\ln2\le\Delta_j=2g_j-g_{j+1}$. Conversely, let a minimizer at $2m_j$ have degree $e=d_{j+1}$. Test that same polynomial back at $m_j$ and apply (1) to $F=P^{[m_j]}$. The two estimates give

~~~math
 d_j\ln2\le\Delta_j\le e\ln2+\ln B_e
    < e\left(\ln2+\frac{4\mathcal G}{\pi}\right).
~~~

Thus every next winning degree is strictly greater than $\ln2/(\ln2+4\mathcal G/\pi)$ times every current winning degree. The constant is approximately $0.37278187$. The estimate gives a relative lower bound on the next degree. An upper bound for degrees or losses along an unbounded sequence of widths remains open. [Root squaring and the dyadic minima](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

For the degree-ten benchmark with real roots $\tau,\tau^{-1}$, let $r=\tau^m$ and apply (1) to the eight unit-circle roots at width $m$. The reverse triangle inequality for the remaining real quadratic gives, at $m\ge64$,

~~~math
 \frac{L(P_0^{[m]})^2}{L(P_0^{[2m]})}
 \le\left(\frac{r+1}{r-1}\right)^2B_8,\qquad
 B_8=\frac12\prod_{k=1}^4\left(2+2\cos\frac{(2k-1)\pi}{16}\right)^2.
~~~

Here $B_8$ is approximately $5821.9023$. The elementary bound $r>64$ makes the right side smaller than $(65/63)^2B_8$, approximately $6197.4143$. When the benchmark wins at both widths an upper bound for $\Delta_j$ is consequently $10\ln2+\ln((65/63)^2 B_8)$, approximately $22.59746\ln2$. The coefficient estimate with rational constants already proves $\Delta_j<23\ln2$, and the positive theta test gives $C_J>40\ln2$ after a first drop. [The benchmark factorization and the two theta thresholds](a-positive-theta-kernel-for-the-dyadic-winning-degrees.md#a-coefficient-bound-when-the-benchmark-wins-twice)

## Removing two degrees for algebraic units

Suppose $d\ge2$ and the constant term of the monic polynomial $H=F^{[2]}$ has absolute value one. Write $S=L(H)$ and set $B_0=1$. Then

~~~math
 \frac{L(F)^2}{S}\le B_{d-2}\left(1+\sqrt{\frac2S}\right)^4.    \tag{5}
~~~

Indeed put $h(t)=\sum_{k=0}^d |c_k|t^k$. Pair the evaluations at $t$ and $1/t$ in (3). For $0<t\le1$, each interior index has $t^k+t^{d-k}\le t+t^{d-1}$, since $(1-t^{k-1})(1-t^{d-1-k})\ge0$. The two endpoints each have coefficient of absolute value one. Hence

~~~math
 \sqrt{t^d h(t)h(1/t)}
   \le\frac{h(t)+t^d h(1/t)}2
   \le 1+t^d+\frac{S-2}{2}(t+t^{d-1})
   \le\frac S2(t+t^{d-1})\left(1+\frac2{St}\right).
~~~

The last step uses $(1+t^d)/(t+t^{d-1})\le1/t$. Thus one may replace the normalized coefficient polynomial $h(t)/S$ under the paired logarithmic integral by $t(1+t^{d-2})/2$, with total logarithmic error at most $2\int_0^1\ln(1+2/(St))\,d\mu(t)$. The integral of the log of this replacement is $\ln B_{d-2}$ by (4) and $\int\ln t\,d\mu=0$. Extend the error integral to the whole positive axis and apply (2) at $z=2/S$. This gives the upper bound $4\ln(1+\sqrt{2/S})$ and proves (5).

For a winner $P$ at $2m$, take $F=P^{[m]}$. The unit hypothesis supplies the two endpoint coefficients and $S=L(P^{[2m]})\ge M(P)^{2m}$. The score comparison with the fixed benchmark gives $d\ln2\le\ln(2^dS)\le 2m\ln\tau+20\ln2$, so $d=O(m)$ uniformly in the winner. Voutier's lower bound implies $\ln M(P)\gg1/\ln^3(3d)$, adjusting the constant in bounded degree by Northcott's finiteness theorem and Kronecker's theorem. Consequently there is an absolute $c>0$ such that at every sufficiently large winning width $2m$,

~~~math
 2g_j-g_{j+1}\le d\ln2+\ln B_{d-2}
      +O\!\left(\exp\!\left[-\frac{cm}{\ln^3(3m)}\right]\right)
      \qquad(m=m_j).
~~~

This removes two degrees from the coefficient-length constant with an error tending uniformly to zero over all winners. [Voutier, *An effective lower bound for the height of algebraic numbers*](https://arxiv.org/abs/1211.3110)
