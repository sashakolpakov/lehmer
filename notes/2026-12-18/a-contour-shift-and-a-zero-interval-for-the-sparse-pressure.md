# A contour shift and a zero interval for the sparse pressure

Let $\alpha$ be a nontorsion algebraic unit, $H=\ln M(\alpha)$, and $X$ the character torus of the discrete additive group $\mathbb Z[\alpha]$. Write $y_j$ for the angle in radians of a character at $\alpha^j$. With Haar probability define

~~~math
     F_n(t)=\int_X\exp\left(t\sum_{0\le j\lt n}\cos y_j\right),\qquad
     P(t)=\lim_{n\to\infty}\frac{\ln F_n(t)}{n}\qquad(t\ge0).
~~~

The width limit in $P$ is always taken at a fixed unit. We prove a zero interval for limits of $P(\lambda H)/H$. The hypothesis uses just the contracting roots and permits their number to grow. The [estimate using the largest conjugates](../2026-12-13/what-the-largest-expanding-conjugates-force-in-one-cosine-tail.md) treats a different condition.

Let $V\subset\ell^2(\mathbb Z_{\ge0};\mathbb R)$ consist of real linear combinations of the real and imaginary parts of $(z^j)_{j\ge0}$ for conjugates $z$ of $\alpha$ inside the unit disk. Use the orthogonal projection $\Pi$ onto $V$ to define

~~~math
            v=\Pi e_0/\|\Pi e_0\|^2,\qquad
            \mathcal R=H\sum_{j\ge1} v_j^4 .
~~~

Thus $v$ has minimum squared norm in $V$ subject to $v_0=1$. The hypothesis is $\mathcal R=o(1)$. Equivalently, for every fixed $\delta>0$, only $o(1/H)$ of these coefficients have $|v_j|\ge\delta$. The norm calculation below proves the equivalence.

**Theorem.** Along any sequence with $H\to0$ and $\mathcal R\to0$, put $`\lambda_0=\exp\big(\int_0^\infty e^{-x}\ln x\,dx\big)`$ (equivalently $e^{-\gamma_{\rm E}}$ with Euler's constant $\gamma_{\rm E}$). Then

~~~math
       \boxed{\displaystyle
         \sup_{0\le\lambda\le\lambda_0}\frac{P(\lambda H)}H\to 0 .}      \tag{1}
~~~

In particular, at **every width** $n$, with $Z_n(z)$ the sum of $`z^{|\mathrm{supp}\,w|}`$ over all $`w\in\{-1,0,1\}^n`$ with $\sum_j w_j\alpha^j=0$, including zero,

~~~math
             0\le \ln Z_n(\lambda_0 H/2)=o(nH).
~~~

There is a bound at **every** fixed $\lambda>0$ as well. For $u\ge0$ set

~~~math
      B(u)=\exp\left(\int_0^\infty e^{-x}\ln(u+x)\,dx\right),\qquad
      G(s)=\begin{cases}
        0 & 0\le s\le B(0),
        \\ B^{-1}(s)&s>B(0).
      \end{cases}
~~~

The function $B$ is continuous and strictly increasing with $u<B(u)<u+1$ by strict Jensen and positivity of $x$. We will prove

~~~math
        (\lambda-1)_+\le\liminf\frac{P(\lambda H)}{H}
           \le\limsup\frac{P(\lambda H)}{H}\le G(\lambda).              \tag{2}
~~~

This gives an upper bound on the single-signing term, whereas the [growing moment estimate](the-sparse-moment-transition-for-growing-numbers-of-signings.md) requires no hypothesis on $v$. The [weighted projection argument](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md) reaches the full endpoint $P(H)=o(H)$ under the hypothesis in (1). The last section here gives an estimate with **no fourth moment hypothesis**.

## Monotonicity of the local expectations

For finitely supported couplings $t_j\ge0$ on integer sites use the probability on $X$ proportional to $\exp(\sum_j t_j\cos y_j)$. Denote its normalizing integral by $F(\mathbf t)$. Under this probability every $\cos y_i$ has nonnegative mean, by expansion into characters with nonnegative coefficients. Moreover

~~~math
               \partial_{t_j}\mathbb E_{\mathbf t}\cos y_i
                =\mathop{\mathrm{Cov}}_{\mathbf t}(\cos y_i,\cos y_j)\ge0 .
~~~

Here is the two-copy proof. Multiply the covariance by $2 F(\mathbf t)^2$ and write the integral with a product of two differences, one at each index. In the two copies substitute the sum and difference of two independent Haar characters. They are again independent Haar since the substitution is onto on a torus. With angles $u_k,v_k$ in the new variables the differences are $-2\sin u_i\sin v_i$ and $-2\sin u_j\sin v_j$. The remaining weight is $\prod_k\exp(2t_k\cos u_k\cos v_k)$. Expand it in powers of the products. Each term is a nonnegative constant times the square of a real integral.

Multiplication by $\alpha$ is an automorphism of $\mathbb Z[\alpha]$, so translation of the sites preserves Haar integrals. For $t>0$ write $A_n(t)$ for the mean of $\cos y_0$ with just sites $1,\ldots,n$ at coupling $t$. These means increase to a limit $A(t)$. The log increment $\ln F_{n+1}(t)-\ln F_n(t)$ integrates the mean at site zero as its coupling goes from $0$ to $t$. That mean has derivative in $[0,1]$, being a variance. The increments are increasing in $n$ and at most $t$. This proves existence of the limit defining $P$ and yields

~~~math
      0\le\ln F_n(t)\le nP(t),\qquad
           A(t)\le P(t)/t\le A(t)+t/2 .                             \tag{3}
~~~

In particular $P$ is convex, increasing and 1-Lipschitz. Further, the mean of any site under any finite choice of couplings in $[0,t]$ is bounded by $P'_+(t)$. Indeed translate the configuration to each site of a long interval sufficiently far from its ends and use monotonicity. The derivative of the normalized log integral on that interval is at least the given mean times the fraction of interior sites. Take the width limit, bounding the derivative above by the forward difference quotient, then let the step decrease to zero.

For $t\le1$, orthogonality and $1+t\cos y\le e^{t\cos y}$ give $Z_n(t/2)\le F_n(t)$. Also $Z_n(t/2)/(1+t)^n$ is the collision probability of two independent binary sums at a common bit bias $b$ with $b(1-b)=t/(2+2t)$. The [embedding count](when-the-abel-limit-commutes-with-growing-prime-size.md) bounds their support by $\exp(nH+O_\alpha(\ln(n+1)))$. Cauchy–Schwarz and (3) imply $P(t)\ge\ln(1+t)-H$. This gives the lower bound in (2).

## Moving the endpoint integral

As in the [projection calculation](a-degree-independent-loss-before-binary-fourier-phases-can-wrap.md), the squared norm of $\Pi e_0$ is $1-e^{-2H}$. In fact in the Hardy space the orthogonal complement of the complexified $V$ consists of functions vanishing at all the contracting conjugates. It is the range of multiplication by their Blaschke product, whose modulus at zero is $e^{-H}$. The projection of one onto that range has norm $e^{-H}$, by the isometry of multiplication.

Every forward shift of a vector in $V$ is in $V$ and has no larger norm. Apply the norm of evaluation at zero to each shift of $v$. Consequently

~~~math
            v_0=1,\qquad |v_j|\le1,\qquad
                   \sum_{j\ge1} v_j^2=(e^{2H}-1)^{-1}.                \tag{4}
~~~

Splitting the fourth moment at $|v_j|=\delta$ gives the equivalence of the two hypotheses stated before (1).

The sequence $v$ is obtained by a real additive functional on $\mathbb Z[\alpha]$ evaluated on the powers. Indeed it is a real combination of real and imaginary parts of the embeddings. In the Haar integral for $A_n(t)$ replace the observable by $e^{iy_0}$, which gives the same integral by reflection. Shift angles $y_j$ to $y_j+i r v_j$, with fixed $r>0$. This preserves the integral since it is a translation in the complexification of the torus by the indicated functional. In coordinates on an integral basis this follows by moving the integration path in each variable of an entire periodic integrand. Taking absolute values gives

~~~math
          A_n(t)\le e^{-r}
             \frac{F\big((t\cosh(r v_j))_{1\le j\le n}\big)}{F_n(t)}.
                                                                         \tag{5}
~~~

This estimate uses the one-sided geometry of the missing site. No approximation of an individual phase by a small real number is needed.

In (5) first raise the couplings at the sites with $|v_j|\le\delta$ for $0<\delta<1$. Along this path the log derivative in each coordinate is at most $P'_+(t\cosh(r\delta))$ by monotonicity and (3). Raise the remaining couplings only afterwards, using the bound one on those derivatives. Since $\cosh(ry)-1\le y^2(\cosh(r\delta)-1)/\delta^2$ when $|y|\le\delta$, we obtain

~~~math
 \boxed{\displaystyle
   \frac{P(t)}{t}\le\frac t2+
      \exp\left(
      -r+\frac{t}{e^{2H}-1}\frac{\cosh(r\delta)-1}{\delta^2}
                    P'_+(t\cosh(r\delta))
         +\frac{t(\cosh r-1)}{H\delta^2}\mathcal R
      \right).}                                                       \tag{6}
~~~

For the last term use $\cosh(ry)-1\le y^2(\cosh r-1)$ and $y^2\le y^4/\delta^2$ on $\delta<|y|\le1$. Formula (6) holds at each unit separately.

## Integrating the inverse function

Take any subsequence. By compactness on bounded intervals we can pass further so that $P(\lambda H)/H$ converges locally uniformly for $\lambda\ge0$ to a convex, increasing, 1-Lipschitz function $p$ between $`(\lambda-1)_+`$ and $\lambda$. At every differentiability point $\lambda>0$, take $t=\lambda H$ in (6). For fixed $r,\delta$ the derivative has upper limit at most $p'_+(\lambda\cosh(r\delta))$ by forward secants. First pass to the limit of the units and then send $\delta$ to zero, using right continuity of the right derivative. This gives

~~~math
             p(\lambda)\le \lambda
                    \exp(-r+\lambda r^2 p'(\lambda)/4).
~~~

If $p(\lambda)>0$ the derivative is positive by convexity. Optimizing at $r=2/(\lambda p'(\lambda))$ gives

~~~math
                p'(\lambda)\ln\frac{\lambda}{p(\lambda)}
                           \ge \frac1\lambda .                        \tag{7}
~~~

For $u>0$ let $s(u)$ solve $p(s(u))=u$. This inverse is unique and locally Lipschitz, since the slopes on compact intervals of the positive part are bounded below by a positive secant slope from zero. We have $u\le s(u)\le u+1$. At almost every $u>0$ the inverse derivative rule in (7) gives

~~~math
                  \frac{d}{du}\big(e^{-u}\ln s(u)\big)
                                  \le -e^{-u}\ln u .
~~~

The upper bound on $s$ makes the boundary term at infinity vanish. Integrating from $u$ to infinity gives

~~~math
          \ln s(u)\ge \int_0^\infty e^{-x}\ln(u+x)\,dx .
~~~

Therefore $s(u)\ge B(u)$ and $p(\lambda)\le G(\lambda)$. This holds for every subsequential limit and proves (1) and (2). In particular $\lim_{u\downarrow0}s(u)\ge B(0)$.

## A logarithmic improvement at low activity without any spreading hypothesis

Uniformly for **every** nontorsion unit with small $H$ and every $0<\lambda\le1/2$,

~~~math
          \frac{P(\lambda H)}H
             \ll \frac{\lambda^2}{\ln(1/\lambda)}+H\lambda^2 .        \tag{8}
~~~

In particular, for $\lambda\to0$ this is $o(\lambda^2)$ along every sequence with $H\to0$. The same upper bound applies to $\ln Z_n(\lambda H/2)/(nH)$ at every width.

Write $a=1-e^{-2H}$. Let $s_j=1-a\sum_{i<j}v_i^2$, so $s_0=1$, $s_j\downarrow0$. The norm of evaluation at zero applied to the shifted vector shows $v_j^2\le s_j$. More precisely, $s_{j+1}\ge e^{-2H}s_j$. Thus the increasing function

~~~math
               f(x)=\frac{\cosh(r\sqrt x)-1}{x}
~~~

with its continuous value at zero satisfies

~~~math
 a\sum_{j\ge1}\big(\cosh(rv_j)-1\big)
   \le\sum_{j\ge1}(s_j-s_{j+1}) f(s_j)
   \le\int_0^{s_1}f(e^{2H} x)\,dx
   \le 2\int_0^r\frac{\cosh y-1}{y}\,dy .
~~~

For the middle inequality integrate on each interval $[s_{j+1},s_j]$, where $e^{2H}x\ge s_j$. The last step substitutes $y=r e^H\sqrt x$ and uses $s_1=e^{-2H}$.

Use (5), bounding each log derivative by one, and then (3). This gives

~~~math
 \frac{P(t)}t\le\frac t2+
   \exp\left(-r+\frac{2t}{a}\int_0^r\frac{\cosh y-1}{y}\,dy\right).
~~~

For $r\ge1$ the integral is $O(e^r/r)$ by splitting at $r/2$ and using $(\cosh y-1)/y\ll e^y$ on the first part. Set $t=\lambda H$, $L=\ln(1/\lambda)$ and $r=L+\ln(1+L)$. Then $r\ge1$, $t/a\ll\lambda$, and the positive term in the exponent is bounded absolutely. Since $e^{-r}=\lambda/(1+L)$, this proves (8).
