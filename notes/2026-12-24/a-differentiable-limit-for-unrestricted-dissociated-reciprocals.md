# A differentiable limit for unrestricted dissociated reciprocals

## No forbidden ratios

Let $H(T)$ be the largest number of distinct positive integers $h\le T$ for which the subset sums of the reciprocals $1/h$ are all distinct. There are no further restrictions on the integers. For a finite union $E$ of intervals and points in $(0,1]$, let $`H_E(T)`$ be the same maximum with $h/T\in E$. Include the empty set among the choices. Use real $T\ge1$.

Use natural logarithms, $`\ln_j`$ for $j$ iterations, and the [previous order of growth](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#dissociated-rational-numbers)

~~~math
      M_*(T)=\frac{T}{\ln T}U(\ln_3 T),\qquad
      U(x)=
        \begin{cases}
          1,&x\le1,
          \\ xU(\ln x),&x>1.
        \end{cases}
~~~

Write $T(y)=\exp(\exp(\exp y))$. For $x>0$ define

~~~math
       y_0=x,\qquad y_{k+1}=e^{y_k},\qquad
       p_0=1,\qquad p_k=\prod_{j=1}^k y_j .
~~~

**Theorem.** For each fixed $E$ there is a continuously differentiable function $`A_E`$ on $(0,\infty)$ such that locally uniformly in $x$,

~~~math
 \boxed{\displaystyle
       \lim_{k\to\infty}
        \frac{H_E(T(y_k))}{M_*(T(y_k))}=\frac{A_E(x)}{U(x)},
                        \qquad A_E(e^x)=e^x A_E(x) .}               \tag{1}
~~~

Write $A$ for the unrestricted case. Then $A>0$. In particular

~~~math
            \boxed{\displaystyle
                \frac{H(T)}{M_*(T)}\ \text{does not converge}.}       \tag{2}
~~~

In the [earlier oscillation proof](oscillations-in-the-number-of-dissociated-reciprocals.md#an-integer-problem-and-a-prime-field-consequence) one must forbid ratios of two small integers up to a large fixed cutoff. Here the extra information is differentiability. The function $U$ has left derivative zero and right derivative one at $x=1$. Thus the right derivative of $A/U$ there minus the left derivative is exactly $`-A(1)<0`$. A constant limit is impossible. This argument concerns the specified normalization. It does not exclude normalization by a different slowly varying factor.

For $`0<c\le1`$ we have $`A_{cE}=c A_E`$. In particular restricting to $(0,c]$ scales the entire curve by $c$. We give the [application to a single prime-field generating function](one-abel-limit-without-excluding-ratios-of-root-degrees.md).

## A vanishing absolute error in the integral equation

Use $`F=H_E`$. By [the rational upper bound (5)](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#dissociated-rational-numbers), $`F(T)\le H(T)\ll M_*(T)`$ at large $T$. Also $`H(T)\gg M_*(T)`$ by [the recursive construction (6)–(7)](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#a-recursive-construction-with-large-reduced-denominators) with fixed parameters, since every nontrivial signed sum is nonzero. We use $U(x)\ll x^2$ for $x\ge1$.

Put $L=\ln T$, $J=\ln L$, $y=\ln J$. As $T\to\infty$,

~~~math
       \frac L T F(T)=\int_1^L \frac{F(u)}{u^2}\,du
                         +O_E\left((1+y)^3 e^{-y}\right).             \tag{3}
~~~

We detail the error because bounded error alone does not give the regularity in (1).

For the upper bound, first set aside the labels all of whose prime factors are at most $T/(LJ)$. The log least common multiple of all their possible prime powers is $O(T/(LJ)+\sqrt T\ln T)$ by the prime number theorem. Clearing that denominator makes the subset sums distinct nonnegative integers bounded by $T$ times the common denominator. Hence the cost after normalization is $O(1/J)$. Each other label has a unique prime divisor $q>T/(LJ)$. Upon dividing by $q$ we are left with the very same test at $T/q$ since the ratio to the upper endpoint is preserved. This gives

~~~math
   \sum_{8T/L\lt q\le T} F(T/q)
       \le F(T)\le O(T/(LJ))+\sum_{T/(LJ)\lt q\le T}F(T/q),             \tag{4}
~~~

where $q$ runs over primes. For the lower bound take an optimal family at $T/q$ in each group of the left sum and multiply by $q$. In any nonzero signed vector choose a participating $q$. The part of its reciprocal sum from that group, multiplied by $q$ and by the least common multiple through $\lfloor T/q\rfloor$, is a nonzero integer of magnitude at most $`(T/q)\exp(2T/q+O(1))<q`$ for large $T$. No other group has $q$ in its denominators. This precludes a zero sum.

To evaluate the prime sums, $F$ need not be monotone. Its total variation on $[1,V]$ is $`O_E(V)`$. For each label $h\le V$ its membership as the endpoint varies changes only $`O_E(1)`$ times. Adding or removing one available label changes the maximum by at most one. Thus for either $Z=L/8$ or $Z=LJ$, [the prime counting error bound of Fiori, Kadiri and Swidinsky](https://arxiv.org/abs/2206.12557) and partial summation give

~~~math
       \frac L T\sum_{T/Z\lt q\le T}F(T/q)
           =\int_1^Z \frac{F(u)}{u^2}\frac{L}{\ln(T/u)}\,du
                                  +O_E(J/L^2).
~~~

Indeed $`\pi(v)-\mathop{\mathrm{Li}}(v)=O(T/L^4)`$ on the interval and the supremum and variation of the weight are $`O_E(LJ)`$. The estimate also follows by summing over the intervals of constancy and their endpoints, including isolated jumps. Replacing $L/\ln(T/u)$ by one costs $O(J^2/L)$ by $F(u)\le u$. To change $Z$ to $L$ use the stronger bound

~~~math
      \int_{L/8}^{LJ}\frac{F(u)}{u^2}\,du
          \ll (1+y)^2 \int_{L/8}^{LJ}\frac{du}{u\ln u}
          \ll (1+y)^3/J .
~~~

Here $`\ln_3 u=O(1+y)`$ on the interval. These estimates yield (3).

For any fixed compact interval of multipliers $c\in(0,\infty)$, (3) gives uniformly

~~~math
       \frac{\ln(cT)}{cT}F(cT)-\frac{\ln T}{T}F(T)=o(1),              \tag{5}
~~~

since changing the integration limit by $O(1)$ costs $O(1/L)$. This proves the asserted scaling property once (1) is shown, by $`H_{cE}(T)=H_E(cT)`$ for $c\le1$. It will also allow rounding the arguments of (1) to integers.

## The error after one exponential

Set

~~~math
     f(y)=\frac{\ln T(y)}{T(y)}F(T(y)),\qquad
     B(y)=\int_1^{\ln T(y)} \frac{F(u)}{u^2}\,du .
~~~

The function $B$ is locally absolutely continuous. From (3) and a change of variables,

~~~math
       f(y)-B(y)=O_E((1+y)^3 e^{-y}),\qquad
                B'(y)=f(\ln y)\quad\text{a.e. for }y>0 .             \tag{6}
~~~

The error bound here and below is for large positive arguments. The derivative follows since $\ln T(y)=T(\ln y)$ for $y>0$. In particular $B'(y)\ll (1+\ln y)^2$ for large $y$.

The key estimate for $R(t)=e^{-t}B(e^t)-B(t)$ is

~~~math
  \begin{aligned}
    R(t)&=-f(\ln t)+O_E((1+\ln t)^3/t),
    \\ R'(t)&=O_E((1+\ln t)^3/t)\qquad\text{a.e.}
  \end{aligned}                                                       \tag{7}
~~~

To see the first line integrate (6) from 1 to $e^t$ and put $v=t-\ln y$. This gives

~~~math
                e^{-t}B(e^t)=e^{-t}B(1)
                          +\int_0^t e^{-v}f(t-v)\,dv.
~~~

The range $v>t/2$ contributes $O((1+t)^2e^{-t/2})$. For $0\le v\le t/2$, replace $f(t-v)$ by $B(t-v)$ by (6). On $t-v\le z\le t$ we have

~~~math
        f(\ln z)=f(\ln t)+
             O_E\left((1+v)(1+\ln t)^3/t\right).
~~~

Indeed (6) controls the errors on replacing both values by $B$, and $\ln t-\ln z\le 2v/t$ controls the difference of the two $B$ values by the derivative bound. Thus

~~~math
       B(t-v)=B(t)-v f(\ln t)
              +O_E\left(v(1+v)(1+\ln t)^3/t\right).
~~~

Integration proves the first line of (7). Differentiating the definition of $R$ almost everywhere gives $R'(t)=f(t)-B(t)-R(t)-f(\ln t)$, proving the second.

## Differentiability of the limiting function

On any compact subinterval of $(0,\infty)$ let

~~~math
           A_k(x)=\frac{B(y_k)}{p_k},\qquad
           S_k=\sum_{j=0}^{k-1}p_j .
~~~

We have $`y_k'=p_k`$ and $`p_k'/p_k=S_k`$. Also $`S_k/p_k=O(1/y_k)`$ for large $k$, uniformly on the compact interval, by geometric growth of the last factors. Thus

~~~math
       A_{k+1}-A_k=\frac{R(y_k)}{p_k},\qquad
       (A_{k+1}-A_k)'=R'(y_k)-\frac{S_k}{p_k}R(y_k)
                                             \quad\text{a.e.}
~~~

By (7) both the difference and its almost everywhere derivative are bounded in absolute value by $`O_E((1+\ln y_k)^3/y_k)`$. These bounds are summable uniformly on the compact interval, since the minimum $`y_k`$ grows at least geometrically for large $k$. The functions converge uniformly there and their derivatives converge in $L^\infty$.

We still need continuity of the limiting derivative since the original counts have jumps. We have $`A_k'=f(\ln y_k)-S_k A_k`$ almost everywhere. For large $k$ this derivative differs from the **continuous** function $`B(\ln y_k)-S_k A_k`$ by $`O_E((1+\ln y_k)^3/y_k)`$ in essential supremum, by (6). The continuous functions therefore form a uniformly Cauchy sequence, since the supremum and essential supremum agree for continuous functions on intervals. Their limit is continuous. Integrating the derivatives shows that the uniform limit $`A_E`$ of $`A_k`$ is continuously differentiable.

By (6) the same limit is obtained from $`f(y_k)/p_k`$. For every $j\ge1$ one has $`y_j>1`$, so $`U(y_k)=p_k U(x)`$. This proves (1). Shifting the starting point to $e^x$ removes the factor $e^x$ from the product in the denominator, giving $`A_E(e^x)=e^x A_E(x)`$. The two-sided order bounds for $H$ give $A(x)\asymp U(x)$, so $A$ is strictly positive.

Finally the entire set of subsequential limits of $`H_E(T)/M_*(T)`$ is the image of $[1,e]$ under $`A_E/U`$. Indeed every sufficiently large $`\ln_3 T`$ is obtained by iteration from that interval, and the convergence is uniform there. Both integer and real arguments give this same image by (5) and $`M_*(\lfloor T\rfloor)\sim M_*(T)`$. In particular the interval of limits for unrestricted reciprocals has positive length.
