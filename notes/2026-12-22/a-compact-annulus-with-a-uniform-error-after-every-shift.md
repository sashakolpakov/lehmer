# A compact annulus with a uniform error after every shift

## The finite calculation

Here is a variant of the [binomial count test](a-radial-abel-test-for-the-growth-of-one-shifted-sum.md#what-the-coefficients-count) with a narrower annulus, a different minimizer and an explicit bound for the entire approximation error past any index.

At each integer $m\ge8$ use monic irreducible integer polynomials $P$ of nontorsion units. For their roots $`z_i`$ set

~~~math
 x_i=\frac{\big||z_i|-1\big|}{|z_i|+1},\qquad
 G_P(m)=\sum_{i=1}^d\left(x_i+\frac{(1-mx_i)_+^2}{2m}\right),
 \qquad g_m=\min_P G_P(m).
~~~

Here $`a_+=\max(0,a)`$. Choose any minimizer $`P_m`$ independently at each integer. With its roots form one integer

~~~math
      b_m=\left\lfloor
           \frac{\sum_i (1-m^2 x_i^2)_+}{2g_m}
                                 \right\rfloor,\qquad 0\le b_m\le m. \tag{1}
~~~

The numerator uses precisely the roots in

~~~math
            \boxed{\displaystyle
                     \frac{m-1}{m+1}<|z_i|<\frac{m+1}{m-1}.}         \tag{2}
~~~

Each root on the circle contributes one. Roots outside the annulus still enter the choice of polynomial and the denominator. All comparisons use real algebraic numbers. It suffices to test $`d<m`$ and coefficients of magnitude at most $2^{d+1}$.

**Theorem.** For every integer $M\ge8$, uniformly in all choices of ties,

~~~math
 \boxed{\displaystyle
       \sum_{m\ge M}\left|
             \frac{b_m}{m^2}-\ln\frac{g_m}{g_{m+1}}\right|
                        \le\frac9M .}                                 \tag{3}
~~~

Consequently the uniform exponential subset-sum bound in the [prime cycle problem](a-radial-abel-test-for-the-growth-of-one-shifted-sum.md#what-the-coefficients-count) is equivalent to

~~~math
                  \boxed{\displaystyle
                \sup_{0\lt r<1}\sum_{m\ge8}\frac{b_m}{m^2}r^m<\infty .}    \tag{4}
~~~

The $9/M$ bounds the sum of the absolute **errors**. It gives no such bound on the sum of $`b_m/m^2`$ itself. We prove only an upper bound of order $\ln\ln(1/(1-r))$ for the series as $r\uparrow1$.

## Finiteness and comparison with shifted sums

Let $`h_P`$ denote log Mahler measure and $`u_i=|\ln|z_i||`$. Then

~~~math
 x_i=\tanh(u_i/2),\qquad h_P=\tfrac12\sum_i u_i
                             =\sum_i\mathrm{artanh}(x_i).
~~~

Each summand of $`G_P(m)`$ is at least $1/(2m)$. For $T^2-T-1$ both $`x_i`$ equal $\sqrt5-2$, so the score is $`2(\sqrt5-2)<1/2`$ for $m\ge8$. A competitor at least as good must have $`d<m`$, $`\sum_i x_i<1/2`$, and

~~~math
       h_P\le\mathrm{artanh}\left(\sum_i x_i\right)
                    <\mathrm{artanh}(1/2)<\ln2.
~~~

Indeed the derivative of $\mathrm{artanh}$ is increasing on $[0,1)$. The coefficient bound follows by expanding the elementary symmetric functions, giving the claimed finiteness. The same finite list with $d\le T$ suffices for all real arguments in $[8,T]$.

Put $`h_*=\inf_P h_P`$. Every score decreases weakly to $`\sum_i x_i`$ as $m$ increases. Thus

~~~math
             \tanh h_*\le\lim_m g_m=\inf_P\sum_i x_i\le h_* ,          \tag{5}
~~~

where the first inequality follows from the addition formula for $\tanh$. There is also the pointwise comparison

~~~math
        G_P(m)\le \frac1m\ln\prod_i(1+|z_i|^m).
~~~

In fact the right side is $`m^{-1}\sum_i\ln(2\cosh(mu_i/2))`$ by the unit norm. For $`v=mx_i\ge1`$ use $\ln(2\cosh v)\ge v$. For $0\le v\le1$ use $\ln(2\cosh v)\ge(1+v^2)/2$, since the difference is decreasing and positive at one. In both cases $`v\le mu_i/2`$. Hence on the [prime inputs with small growth per shift](a-radial-abel-test-for-the-growth-of-one-shifted-sum.md#why-this-score-controls-the-finite-sum),

~~~math
               \ln\frac{|W+x^m W|}{|W|}\ge (1-o(1))\,m g_m .
~~~

## Bounding the error through every change of minimizer

For a fixed polynomial and a real argument $t>0$ let

~~~math
 R_P(t)=-\frac{d\ln G_P(t)}{d\ln t}
       =\frac{A(t)}{B(t)},\quad
 A(t)=\sum_i(1-t^2x_i^2)_+,\qquad B(t)=2tG_P(t).
~~~

The derivative exists even at the thresholds because the positive part is squared in $`G_P`$. We have $0\le A\le d\le B$, so $`0\le R_P\le1`$ and $`d\ln B/d\ln t=1-R_P`$ lies in $[0,1]$. The function $A$ is continuous and piecewise differentiable with $`|dA/d\ln t|\le2d`$ where defined. Thus $`R_P`$ is Lipschitz with constant three in $\ln t$, uniformly in the polynomial.

Write $`R_m=R_{P_m}(m)`$, $`\eta_m=\ln(g_m/g_{m+1})`$ and $`\delta_m=\ln(1+1/m)`$. The left winner gives a lower bound for $`\eta_m`$ by testing it at $m+1$. The right winner gives an upper bound by testing it at $m$. Integrating their respective derivatives yields

~~~math
       \delta_m R_m-\tfrac32\delta_m^2\le \eta_m
              \le \delta_m R_{m+1}+\tfrac32\delta_m^2 .
~~~

Since $`1/m-1/(2m^2)\le\delta_m\le1/m`$ and $`b_m=\lfloor mR_m\rfloor`$, the signed error $`e_m=\eta_m-b_m/m^2`$ satisfies

~~~math
      -\frac2{m^2}\le e_m\le
            \frac{R_{m+1}-R_m}{m}+\frac5{2m^2}.
~~~

The signed difference on the right telescopes with weights. For $N\ge M$,

~~~math
  \sum_{m=M}^N\frac{R_{m+1}-R_m}{m}
    =\frac{R_{N+1}}{N}-\frac{R_M}{M}
       +\sum_{m=M+1}^N\frac{R_m}{m(m-1)}
    \le\frac1M .
~~~

As $`|e_m|\le e_m+4/m^2`$, we obtain

~~~math
               \sum_{m=M}^N |e_m|
                   \le \frac1M+\frac{13}{2(M-1)}\le\frac9M .
~~~

Letting $N$ increase proves (3), with no regularity assumption on the sequence of chosen minimizers.

## Comparing a radius and a partial sum

Let $F(r)$ be the series in (4) and $N=\lfloor 1/(1-r)\rfloor\ge8$. There is a direct Tauberian estimate

~~~math
                  \left|F(r)-\sum_{m=8}^N b_m/m^2\right|\le1 .
~~~

Indeed the contribution lost up to $N$ is at most $`\sum_{m=8}^N(1-r^m)/m\le N(1-r)\le1`$. The contribution gained beyond $N$ is at most $r^{N+1}/((N+1)(1-r))\le1$. The two quantities appear with opposite signs.

The absolute errors in (3) give a more precise formula for the Abel average itself. With $`c=-\sum_{m\ge8}e_m`$, summation by parts yields

~~~math
 \left|F(r)-(1-r)\sum_{N\ge8}r^N\ln\frac{g_8}{g_{N+1}}-c\right|
    \le \frac{9(1-r)}{r}\ln\frac1{1-r}.
~~~

In fact the left side is at most $`\sum_{m\ge8}(1-r^m)|e_m|`$. Expand $`1-r^m=(1-r)\sum_{k=1}^m r^{k-1}`$ and use the tail bound $9/\max(8,k)\le9/k$. Thus a uniform bound on the Abel average would already control the partial sums at every matching scale.

## The series that remains

By (3) the partial sums through $N$ equal $`\ln(g_8/g_{N+1})+O(1)`$. Hence (5) and monotone convergence prove (4) is equivalent to $`h_*>0`$, which gives the claimed equivalence with the prime cycle problem.

By the [degree estimate (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime), $`g_m\ge\tanh(h_{P_m})\gg(\ln\ln m/\ln m)^3`$ at sufficiently large $m$, using $`d<m`$ and finiteness at bounded degree. Therefore

~~~math
          \sum_{m=8}^N \frac{b_m}{m^2}
            \le 3\ln\ln N-3\ln\ln\ln N+O(1).
~~~

Average the partial sums with weights $(1-r)r^N$ on $N\ge0$. Jensen for $\ln\ln(N+8)$ gives the claimed Abel upper bound. Removing this remaining growth is open.
