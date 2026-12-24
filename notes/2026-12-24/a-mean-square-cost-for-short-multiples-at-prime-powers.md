# A mean square cost for short multiples at prime powers

## Integer coefficients and signed collisions

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and let $H=\ln M(\alpha)$. Take any nonzero integral Laurent polynomial $F$ vanishing at $\alpha$. After a monomial shift write

~~~math
   F(T)=\sum_{j=0}^N c_jT^j,\quad c_0c_N\ne0,\quad
   L=\sum_j|c_j|,\quad k=\#\{j:c_j\ne0\},\quad
   R=N/d,\quad Q=\frac{1}{RH}.
~~~

Thus $R\ge1$ and $Q^{-1}=Nh(\alpha)$ with $h$ the absolute logarithmic height. All estimates below hold for sufficiently large $Q$ with absolute constants unless a dependence is indicated.

**Theorem.** For any fixed $C>0$, if $R-1\le C Q^{3/4}/(\ln Q)^{7/4}$, then

~~~math
             \boxed{\displaystyle L\gg_C\frac{Q^{5/4}}{(\ln Q)^{1/4}}.}       \tag{1}
~~~

In particular for bounded $R$ and $H\to0$, two distinct binary words of equal value at $\alpha$ must differ in at least a constant times $H^{-5/4}/(\ln(1/H))^{1/4}$ positions. Here $N$ is the span of the differing positions. For the minimal polynomial $P$ the choice $F=(T-1)P$ gives the same lower bound on the total variation of its coefficients, including the differences to zero at both ends.

Two estimates without the restriction on $R$ are

~~~math
     \boxed{\displaystyle
       \sum_{\substack{q\ {\rm prime}\\ F(\alpha^q)\ne0}}
                        q^4 e^{-6q/Q}\ll L^4,}                          \tag{2}
~~~

~~~math
             \frac{Q}{\ln Q}\ll
             (L/Q)^4+(R-1)+\sqrt{(R-1)k}.                             \tag{3}
~~~

For instance (2) alone proves (1) at arbitrary $R$ when the only nontorsion roots of $F$ are conjugates of $\alpha$. No positive power of exponent greater than one can be a conjugate, by its height. For (3) we also use the [joint degree estimate for powers](../../research/lehmer-mahler-measure/how-many-signs-a-relation-of-bounded-relative-width-must-use.md#normalization-and-degrees-of-powers). That note gives $`L\gg_R H^{-1}`$ at bounded relative width by testing primes separately. The improvement here comes from a sum over the prime exponents. The [circle norm test](../2026-12-09/what-the-circle-norm-of-the-first-binary-return-forces.md) can give a stronger result when the circle norm is known to be small.

These are bounds on coefficient length. For a count of monomials with unrestricted coefficients see the [coefficient correlation bound](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md) and [Chen, Theorem 3](https://hexagonmath.org/pdf/2612.04014v1#page=3). A growing lower bound on the length of individual relations still allows a vanishing exponential rate for the number of distinct sums.

## A simultaneous bound on the cross terms

Average over all conjugates $z$ of $\alpha$, denoting the average by $\mathbb E$. For $`0\le b<a\le N`$ put

~~~math
    t=a-b,\qquad
    w_z=\frac{z^a\overline z^{\,b}}{\max(1,|z|)^{2N}},
      \qquad A_z=-\ln |w_z| .
~~~

The following estimate retains the radial normalization of both columns for every power at once.

~~~math
       \sum_{v\ge1}\frac{e^{-v/Q}}v\,|\mathbb E w_z^v|^2
                                 \ll 1/Q .                            \tag{4}
~~~

Indeed $`t|\ln |z||\le A_z\le 2N|\ln |z||`$ by considering the two sides of the circle, so $`\mathbb E A_z\le4/Q`$. Write $u=z^t$ and $r=\deg(\alpha^t)$. The value $`w_z`$ is determined by $u$ since its angular part is $`u/|u|`$ and its modulus depends only on $`|z|`$. Thus we can average on the $r$ distinct $u$ with equal weights, writing $w(u)$ and $A(u)$ for the corresponding quantities.

For distinct $u,u'$ put $B=A(u)+A(u')$ and $\theta=\arg(u/u')$. Since $`B\ge|\ln|u/u'||`$,

~~~math
 \begin{aligned}
     |1-w(u)\overline{w(u')}|^2
       &=2e^{-B}(\cosh B-\cos\theta)
         \ \ge\ e^{-B}\frac{|u-u'|^2}{|uu'|}.
 \end{aligned}
~~~

Take $\rho=e^{-1/Q}$. For $`|y|\le1`$, $`|1-\rho y|\ge\sqrt\rho\,|1-y|`$. Expanding $`-\ln|1-\rho w(u)\overline{w(u')}|`$ and averaging over ordered pairs gives exactly the left side of (4). The diagonal contributes at most $r^{-1}\ln(2Q)$. For the other pairs use the two displayed comparisons. The terms from $`\ln |u|`$ sum to zero by the unit norm, and the sum of $`-\ln|u-u'|`$ is nonpositive by the nonzero integral discriminant. This gives the upper bound

~~~math
                 \frac{\ln(2Q)}r+\frac1{2Q}+\mathbb E A_z.
~~~

For completeness, the relative norm of $\alpha$ down to $\mathbb Q(\alpha^t)$ is a nontorsion unit of degree at most $r$ and log Mahler measure at most $H$. Its $t$-th power equals $(\alpha^t)^{d/r}$, and grouping conjugates bounds its measure. The [Voutier degree bound](https://arxiv.org/abs/1211.3110) gives $H\gg (\ln(3r))^{-3}$, absorbing bounded degrees by finiteness at bounded measure. Since $H\le1/Q$, the diagonal is $o(1/Q)$. This proves (4) even when powering drops the degree.

## The prime sum

For $v\ge1$ let

~~~math
 \begin{aligned}
   Y_v&=\mathbb E\frac{|F(z^v)|^2}{\max(1,|z|)^{2Nv}},
   \qquad
   D_v=\sum_j |c_j|^2
            \mathbb E\frac{|z|^{2jv}}{\max(1,|z|)^{2Nv}},
   \qquad B_v=Y_v-D_v .
 \end{aligned}
~~~

The triangle inequality in weighted $\ell^2$, applied to the off-diagonal terms using (4) and their conjugates, gives

~~~math
                  \sum_{v\ge1}\frac{e^{-v/Q}}v |B_v|^2
                                  \ll L^4/Q .                          \tag{5}
~~~

Since $`Y_1=0`$, this bounds $`D_1=|B_1|\ll L^2/\sqrt Q`$. Each diagonal factor in $`D_v`$ is nonincreasing with $v$. In particular $`0\le D_v\le D_1`$. Using $v e^{-v/Q}\le Q$ in (5) and summing the geometric series for the diagonal yields

~~~math
                  \sum_{v\ge1} e^{-2v/Q} Y_v^2\ll L^4 .                \tag{6}
~~~

For a prime $q$ with $F(\alpha^q)\ne0$, the congruence $F(\alpha^q)\equiv F(\alpha)^q\bmod q$ puts the value in $q$ times the ring of integers. Its absolute norm is at least $q^d$. Taking the geometric mean in $`Y_q`$ gives

~~~math
                            Y_q\ge q^2 e^{-2q/Q}.
~~~

Now (6) gives (2). In particular there are at most $O((L/Q)^4)$ primes in $[Q,2Q]$ where the value is nonzero.

## Allowing prime powers that are also roots

Choose an inclusion-minimal nonempty vanishing subsum of the terms of $F(\alpha)$, shift its least exponent to zero, then divide the exponents by their gcd $g$. Call the resulting polynomial $f$ and write $\beta=\alpha^g$. It has at most $k$ terms and coefficient length at most $L$. With $D=\deg\beta$ and $n=\deg f$, we have

~~~math
            n/D\le R,\qquad n h(\beta)\le 1/Q .
~~~

Indeed $n\le N/g$ and $d/D\le g$. Thus (2) for $f,\beta$ gives the same bound $O((L/Q)^4)$ for the number of primes in $[Q,2Q]$ where $f(\beta^q)\ne0$, since its parameter $1/(nh(\beta))$ is at least $Q$.

For the remaining $m$ primes put $`e_q=[\mathbb Q(\beta):\mathbb Q(\beta^q)]`$. By the [joint degree estimate (3)](../../research/lehmer-mahler-measure/how-many-signs-a-relation-of-bounded-relative-width-must-use.md#normalization-and-degrees-of-powers), minimality of the subsum and the primitive exponents give $`\sum_q(e_q-1)\le k-2`$. Also the minimal polynomials of $\beta$ and all these $\beta^q$ divide $f$ and are distinct by their heights. Consequently

~~~math
       \sum_q 1/e_q\le n/D-1\le R-1,
       \qquad m^2\le (R-1)(m+k-2)
~~~

by Cauchy–Schwarz. Hence $m\le R-1+\sqrt{(R-1)k}$. Adding the nonvanishing count and applying the prime number theorem on $[Q,2Q]$ proves (3).

Under the hypothesis of (1), $R-1=o(Q/\ln Q)$. If the fourth power in (3) supplies a fixed fraction of the lower bound then (1) follows immediately. Otherwise the square root gives $(R-1)k\gg (Q/\ln Q)^2$, which proves (1) by $k\le L$ and the stated upper bound on $R-1$.
