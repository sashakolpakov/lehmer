# A normal tail lower bound for matched subsets in an abelian group

Let $\mu_s$ be probability masses on a finite abelian group with weights $w_s\ge0$ summing to one. Take any $m$ directions $v_i$ with $0\le i<m$. Write $a=\sum_i \xi_i v_i$, where the digits are independent differences of two fair bits. Thus $a$ is the difference of two independent uniform binary subset sums. We estimate

~~~math
              J=\sum_s w_s\mathbb E_a
                              \sum_x\min(\mu_s(x),\mu_s(x+a)).
~~~

For the [prime cycle counts](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question) take $\mu_s=F_s/Z_s$, $w_s=Z_s/Z$ and $v_i=y^i$. This gives exactly $J(m)$.

## Two quantities from individual directions

Write $f_s=\sqrt{\mu_s}$, $T_v f(x)=f(x+v)$ and $e_s(v)=1-\langle f_s,T_v f_s\rangle$ with counting measure. Define

~~~math
 \begin{aligned}
       S &= \sum_s w_s\sum_i e_s(v_i),
       \\ B &= \sum_s w_s\sum_i \|(T_{v_i}+T_{-v_i}-2I)f_s\|_2^2
         \\ &= \sum_s w_s\sum_i (8 e_s(v_i)-2 e_s(2v_i)).
 \end{aligned}
~~~

The last equality follows by expanding the square. In particular $0\le B\le 8S$. Put $s_0=\max(1,S)$ and $G(u)=2\Phi(-\sqrt u)$, with $\Phi$ the standard normal distribution function.

**Theorem.** With an absolute $C$,

~~~math
 \boxed{\begin{aligned}
        J&\ge G(s_0)\left(1-C(1+s_0)B\right),
        \\ J&\ge G(s_0)\exp\left(-C B\ln(1+s_0/B)\right).
 \end{aligned}}                                                       \tag{1}
~~~

At $B=0$ use the continuous value in the second line. In the first line one may take $s_0=S$ for every $S>0$ if the error factor $1+s_0$ is replaced by $1+S+S^{-2}$. The coefficient $1/2$ in the exponential decay of $G(S)$ is important here. The [application to ordinary cuts](the-pi-over-eight-bound-with-the-normal-tail-factor.md) compares it with the coefficient $\pi/8$ in the question about translation by one.

## Fourier inversion for the smaller mass

Use the complex function $f_{s,t}=f_s^{1+\mathrm i t}$, with value zero at zero. For $u,v\ge0$ one has

~~~math
 \min(u^2,v^2)=
       \int_{\mathbb R}\overline{u^{1+\mathrm i t}}\,v^{1+\mathrm i t}
                              \frac{dt}{\pi(1+t^2)} .
~~~

Indeed for positive arguments the integral is $uv\exp(-|\ln(v/u)|)$ by the Fourier transform of $e^{-|x|}$. Write $d\lambda(t)=dt/(\pi(1+t^2))$. At each $t$ choose $s$ with law $w$ and a character $\chi$ with probabilities $|\widehat f_{s,t}(\chi)|^2$ for the unitary Fourier transform. This is a probability law by Parseval. Denote expectation by $\mathbb E_t$. Put

~~~math
       q_i(\chi)=\tfrac14|1-\chi(v_i)|^2,\qquad
       X=\sum_i q_i,\qquad Y=\sum_i q_i^2.
~~~

For $0\le\delta<1$, replace each digit by zero with probability $\delta$, independently of everything else. Write $J_\delta$ for the resulting fraction, with $J_0=J$. Each averaging operator has multiplier $1-(1-\delta)q_i$. Consequently

~~~math
            J_\delta=\int_{\mathbb R}
               \mathbb E_t\prod_i (1-(1-\delta)q_i)\,d\lambda(t).
                                                                         \tag{2}
~~~

The required moment bounds are

~~~math
       \mathbb E_t X\le (1+t^2) S/2,\qquad
       \mathbb E_t Y\ll (1+t^2)^2 B .                                 \tag{3}
~~~

For the first, $\mathbb E_t q_i$ is one quarter of the mean squared first difference of $f_{s,t}$. The map $z\mapsto z^{1+\mathrm i t}$ on the nonnegative axis is Lipschitz with constant $\sqrt{1+t^2}$ by its derivative on the open half-line. The squared first difference of $f_s$ has sum $2e_s(v_i)$.

For the second, $\mathbb E_t q_i^2$ is one sixteenth of the mean squared second difference. We give the required estimate at zeros as well as at positive entries.

## A discrete second difference estimate

Work along the cycles of one translation, and let $f_j\ge0$ be the entries of $f$ in cyclic order. Put $a=f_{j+1}-f_j$, $b=f_j-f_{j-1}$, $u=f_{j+1}+f_j$, $v=f_j+f_{j-1}$. Ratios with denominator zero in the next calculation have value zero. We claim

~~~math
               \sum_j \frac{a^4}{u^2}
                          \ll\sum_j(a-b)^2 .                          \tag{4}
~~~

First bound the positive increments. With $a_+=\max(a,0)$,

~~~math
        \frac{a_+^3}{u}-\frac{b_+^3}{v}
           \le 3|a-b|\left(\frac{a^2}{u}+\frac{b^2}{v}\right)
                                  -\frac{b_+^4}{2v^2}.
~~~

When $a,b>0$, use $u=v+a+b$, split the difference into $(a^3-b^3)/u-b^3(a+b)/(uv)$, and note $(a+b)/u\ge b/(v+b)\ge b/(2v)$. For $a\le0<b$ use $b\le v$. For $b\le0$ the assertion follows from $a_+\le |a-b|$ if $a>0$, and is immediate otherwise. Sum around the cycle, then in reverse to cover the negative increments. The left sides telescope and Cauchy–Schwarz gives (4).

Let $\psi(z)=z^{1+\mathrm i t}$ and put $\psi'(0)=0$ just as a convention for the linear term. For $x,y\ge0$,

~~~math
    |\psi(y)-\psi(x)-\psi'(x)(y-x)|
                 \ll (1+t^2)\frac{(y-x)^2}{x+y}.
~~~

Indeed when the two positive arguments are within a factor two, integrate the second derivative of modulus $|t|\sqrt{1+t^2}/z$. Otherwise use the Lipschitz estimate and $|x-y|\ge(x+y)/3$. Expand both neighbors about $f_j$. The linear part of the second difference is bounded by $\sqrt{1+t^2}|a-b|$, and the remainder by a constant times $(1+t^2)(a^2/u+b^2/v)$. Square, sum and use (4) to prove the second bound in (3).

## The normal tail and a linear error

For $u>0$ the identity

~~~math
             \int e^{-(1+t^2)u/2}\,d\lambda(t)=G(u)                  \tag{5}
~~~

follows by differentiating and using the Gaussian integral, with both sides one at zero. After normalizing this integrand to a probability law, the expectation of $|t|^{2j}$ for $j=1,2,3$ is $O_j(u^{-j})$. Indeed relative to a normal of variance $1/u$ the new density is proportional to $1/(1+t^2)$, decreasing in $|t|$. An increasing and a decreasing function of the same variable have nonpositive covariance by taking two independent copies.

For any $A\ge0$,

~~~math
        \prod_i(1-q_i)
           \ge e^{-A}\big(1+A-X-4(1+A)Y\big).                        \tag{6}
~~~

If some $q_i>1/2$ the right side is nonpositive. Otherwise use $\ln(1-q)\ge-q-2q^2$ through $1/2$ and the tangent to the exponential at $-A$. Set $A=(1+t^2)s_0/2$. By (3) the expected $A-X$ is nonnegative. Integrate (6) by (2), (3), (5). The relative error is bounded by $C B$ times the normalized expectation of $(1+A)(1+t^2)^2$. This is $O(1+s_0)$ for $s_0\ge1$, or $O(1+S+S^{-2})$ if using $s_0=S>0$. This proves the first assertion in (1).

## Returning from a partial mask to the full word

For $0<\delta\le1/2$ the power series of the logarithm gives

~~~math
      -\ln(1-(1-\delta)q)
                     \le (1-\delta)q+q^2\ln(1/\delta)
                      \qquad(0\le q\le1).
~~~

Apply Jensen's inequality inside (2), use (3), and then apply Jensen under the normalized law of (5). We obtain

~~~math
                 J_\delta\ge G(s_0)\exp(-C B\ln(1/\delta)).           \tag{7}
~~~

The comparison with the full word uses positivity of the original masses. In fact,

~~~math
                       J_\delta\le J^{(1-\delta)/(1+\delta)} .        \tag{8}
~~~

To see this, for each $s,x$ and real level $l>0$ form the indicator on the binary cube

~~~math
                    h(b)=\mathbf1\{\mu_s(x+\sum_i b_i v_i)\ge l\}.
~~~

Write $a=\mathbb E h$ for uniform $b$. Draw a second word $b'$ by independently retaining each bit with probability $\delta$, redrawing it fairly otherwise. The expectation of $h(b)h(b')$ is at most $a^{2/(1+\delta)}$ by the noise inequality below. Sum over $x$, integrate over $l$, and average over $s$. The integral of $a$ is one and that of $a^2$ is $J$, as in the [cube counting argument](the-cube-bound-for-matches-and-its-sharpness.md#proof-by-counting-the-edges-that-stay-inside). The integral of the left side is $J_\delta$. Jensen under the weights $a$ proves (8).

Here is a direct proof of the noise inequality. For a nonnegative function $h$ the claim is $`\mathbb E h(b)h(b')\le\|h\|_{1+\delta}^2`$. On one bit let its values be $x,y$. With $p=1+\delta$ it reduces to

~~~math
          ((x+y)/2)^2+(p-1)((x-y)/2)^2
                             \le ((x^p+y^p)/2)^{2/p}.
~~~

Normalize the mean to one. The binomial series of the mean of $(1+z)^p,(1-z)^p$ has nonnegative even coefficients for $1<p<2$. Keeping the quadratic term and raising to $2/p\ge1$ proves the inequality, with endpoints by continuity. For the induction, split according to the first bit. The noise operator on the other bits is positive semidefinite since the one-bit operator has eigenvalues $1,\delta$ and the coordinates are independent. By Cauchy–Schwarz for this quadratic form and the induction hypothesis, the mixed term is at most the product of the two section norms in $L^p$. Apply the one-bit inequality to these two norms. This proves (8).

Finally $-\ln G(s_0)\ll s_0$ by (5) restricted to $|t|\le1$. From (7)–(8),

~~~math
         \ln J\ge \ln G(s_0)-C\big(\delta s_0+B\ln(1/\delta)\big).
~~~

Take $\delta=\min(1/2,B/s_0)$ when $B>0$. This gives the second assertion in (1), since $B\le8s_0$. At $B=0$ take the limit.
