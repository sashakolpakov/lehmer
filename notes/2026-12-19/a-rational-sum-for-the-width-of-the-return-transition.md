# A rational sum for the width of the return transition

The critical Abel average and uniform binary growth admit tests with **the same finite statistic**. The difference lies in whether we normalize by the collision entropy. No estimate of the binary support is needed to choose the arguments for the statistic.

## The rational sum

For any list $g_1,\ldots,g_n$ of nonzero elements of a finite abelian group let

~~~math
 Y=\#\left\{\sum_i b_i g_i:b_i\in\{0,1\}\right\},\quad h=\frac{\ln Y}n,
 \qquad
 Z(z)=\sum_{\substack{v\in\{0,\pm1\}^n\\\sum_i v_i g_i=0}}z^{|\mathop{\mathrm{supp}}v|}.
~~~

Form the degree at most $n$ polynomial

~~~math
       B(r)=\left(\frac{1+r}{2}\right)^n
                          Z\left(\frac{1-r}{2(1+r)}\right).
~~~

For $1\le a\le N$ put $r_a=(a/N)^2$ and compute

~~~math
       f_a=\frac{2r_a B'(r_a)}{n B(r_a)},\qquad
       U_N=\sum_{a=1}^N\frac{f_a}{a},\qquad
       W_N=\sum_{a=1}^N\frac{f_a(1-f_a)}{a}.
~~~

All these quantities are rational and $0\le f_a\le1$. We can take $N=n$. With $\mu=-n^{-1}\ln B(0)$,

~~~math
 \boxed{\begin{aligned}
       h/96&\le\mu\le h,\qquad |U_N-\mu|\le 5/N,
       \\ e^\mu-1-\mu-5/N&\le W_N\le U_N .
 \end{aligned}}                                                       \tag{1}
~~~

In particular, for $n=\lceil\log_2p\rceil$ and $g_i=x^{i-1}$ with $x$ of order at least $n$ modulo $p$, **uniform exponential growth is equivalent** to $W_n\ge\delta$ for some absolute $\delta>0$ on every sufficiently large eligible input. The lower bound in (1) is at least $h^2/(2\cdot96^2)-5/N$ since $0\le\mu\le\ln2$.

Take instead the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth, using the selected multiplier. Then $n=2^j$, $h\to0$ and the [critical Abel average](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-prime-calculation) satisfies

~~~math
 \boxed{\displaystyle
          \mathcal A-O(h+1/j)
                 \ \le\ \frac{W_n}{U_n}
                 \ \le\ 2\mathcal A+O(h+1/j).}                          \tag{2}
~~~

In particular $W_n=o(U_n)$ is exactly the vanishing test on those inputs. The full problem requires a positive bound on $W_n$ itself. Neither (1) nor (2) settles it.

## A decreasing function from one polynomial

For a uniform character $\chi$ put $c_i=\Re\chi(g_i)$. Expanding the product shows

~~~math
 B(r)=\mathbb E\prod_i\left(\frac{1+c_i}{2}
                                +r\frac{1-c_i}{2}\right).
~~~

In particular $B$ has nonnegative coefficients summing to one. At $r=0$ it is the probability that two fair binary words have equal readings. Cauchy–Schwarz gives $B(0)\ge1/Y$. It is at most the largest atom of a fair reading, which is at most $Y^{-1/96}$ by [the support versus largest atom bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). This proves the first comparison of (1).

Set

~~~math
       F(t)=-\frac1n\ln B(e^{-2t}),\qquad
       f(t)=F'(t),\qquad 0\le t<\infty .
~~~

Give index $l$ probability proportional to $[r^l]B(r)$ times $e^{-2tl}$. Then $f(t)=2\mathbb E_t l/n$ and $`f'(t)=-4\mathop{\mathrm{Var}}_t(l)/n`$. We have $f(0)=1$ since every $g_i$ is nonzero, and $f(\infty)=0$ since $B(0)>0$. Thus $f$ is a survival function of mean $`\int_0^\infty f(t)\,dt=\mu`$. Direct substitution gives

~~~math
          F(t)=t-\ln\cosh t-\frac1n\ln Z\left(\frac{\tanh t}{2}\right),
          \qquad f(t)\le 1-\tanh t .                                 \tag{3}
~~~

The inequality follows from nonnegativity of the coefficients of $Z$.

## The integral and its converse

Let $`W=\int_0^\infty f(t)(1-f(t))\,dt`$. With $D=\mu-F(\mu)$ we have

~~~math
         \int_0^\mu(1-f(t))\,dt=D=\int_\mu^\infty f(t)\,dt,\qquad
                           D\le W\le2D .                             \tag{4}
~~~

For the upper bound drop $f$ on the left interval and $1-f$ on the right. For the lower bound replace the same factors by $f(\mu)$ and $1-f(\mu)$ respectively, using monotonicity. In probability language $2D$ is the mean absolute deviation of the random time from its mean, and $2W$ is the expected absolute difference of two independent such times. By (3),

~~~math
            D=\ln\cosh\mu+\frac1n\ln Z\left(\frac{\tanh\mu}{2}\right)
                        \ge\ln\cosh\mu .                             \tag{5}
~~~

This is an exact finite comparison, valid for every list. For a sharper lower bound on $W$ put $a(t)=1-\tanh t$ and take $T$ such that $\int_0^T a=\mu$, allowing $T=\infty$ at $\mu=\ln2$. Since $a$ is decreasing and $f\le a$, we have $\int_0^\infty f^2\le\int_0^\infty fa\le\int_0^T a^2$. For the last inequality compare the equal masses $f$ and $a\mathbf1_{[0,T]}$ after subtracting the constant $a(T)$ from the weight. Therefore

~~~math
          W\ge\int_0^T a(1-a)
            =\tanh T-\mu=e^\mu-1-\mu\ge\mu^2/2 .
~~~


## Uniform rational quadrature

Write $y=e^{-t}$ and $g(y)=f(-\ln y)$ for $0<y\le1$. By (3), $0\le g(y)\le2y^2$ and $g$ is increasing. Both integrals $\mu,W$ become integrals on $[0,1]$ of $P(g(y))/y$, with $P(v)=v$ or $v(1-v)$. Extend the integrands by zero at the origin. Since $|P'|\le1$ and $0\le P(v)\le v$ on $[0,1]$, each has total variation at most

~~~math
     \int_0^1\left(\frac{g'(y)}y+\frac{g(y)}{y^2}\right)dy
                    =1+2\int_0^1\frac{g(y)}{y^2}dy\le5.
~~~

On each interval of length $1/N$ the error of using the right endpoint is at most the interval length times the variation there. The sums are precisely $U_N,W_N$. Thus $|U_N-\mu|,|W_N-W|\le5/N$, proving (1).

## Recovering the Abel average

At the selected inputs put $M=nh$ and $Q=2M-\ln Y_{2n}$ for the doubled word. The [fixed-bias estimate (4)](conditional-intersections-on-both-sides-of-the-critical-bias.md#comparing-biases) at $q=1/2$ gives

~~~math
              0\le h-\mu\ll h(1/j+e^{-c/h}),
~~~

since $Q\ll M/j$. Also $0\le F'\le1$, so replacing $\mu-F(\mu)$ by $h-F(h)$ costs at most $h-\mu$. The derivative of $n^{-1}\ln Z(\tanh t/2)$ is between zero and one by (3). Moving $t$ from $h$ to $`\mathop{\mathrm{arctanh}}h`$ costs $O(h^3)$ and therefore

~~~math
        \frac D\mu
           =\frac{\ln Z(h/2)}{M}+O(h+1/j)
           =\mathcal A+O(h+1/j)
~~~

by the [Abel comparison (1)](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-prime-calculation). Finally $1/(n\mu)\ll1/M=o(1/j)$ by the [selected scales](escape-of-the-perron-fourier-orbit-at-the-field-size.md#the-finite-orbit-product). Divide (4) by $\mu$ and use the quadrature errors to obtain (2).
