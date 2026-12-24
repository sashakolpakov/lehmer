# One central target for geometric digits in a prime cycle

## A finite ratio that locates the rank

Let $p>2^{n-1}$ be an odd prime, $n\ge2$, and let $x$ have order at least $n$ modulo $p$. Write $h=\lfloor n/2\rfloor$. **Omit** position $h$ from $[0,n)$ and take the other powers $x^i$. Give a digit $`a\in\{0,\ldots,p-1\}`$ weight

~~~math
                      w_t(a)=t^a+t^{p-a},\qquad 0\lt t<1 .
~~~

For a residue $y$ sum the products of these weights over words satisfying $`\sum_{i\ne h} a_i x^i=y\bmod p`$, writing the result as $`C_t(y)`$. Define

~~~math
             q(t)=\frac{C_t(x^h)}{C_t(0)},\qquad
             q(t_*)=\tfrac12.
~~~

**Theorem.** The ratio is strictly increasing from zero to one. Let $d$ be the largest number of positions in the **original** list on which all ordinary binary sums are distinct. With $\delta=d/n$,

~~~math
       \boxed{\displaystyle t_*\asymp\delta.}                         \tag{1}
~~~

More precisely for $`0<t\le1/8`$ and any fixed positive integer $B$,

~~~math
 \begin{aligned}
         q(t)&\ll_B t+(t/\delta)^B,
       \\ 1-q(t)&\ll \frac{\delta}{t}\ln(2+t/\delta).
 \end{aligned}                                                       \tag{2}
~~~

In particular specialize to $`n=\lceil\log_2 p\rceil`$. Uniform exponential growth of the number of ordinary binary sums is equivalent to finding **one fixed rational** $`t_0\in(0,1/8]`$ at which

~~~math
                         2 C_{t_0}(x^h)\le C_{t_0}(0)
~~~

for every sufficiently large prime and every eligible multiplier. The [binary Sauer bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum) puts the log count between $d\ln 2$ and $d\ln(\mathrm e/\delta)$. This gives the equivalence from (1) and monotonicity. If growth fails, on one sequence $q(t)\to1$ for every fixed $`0<t<1`$. We have not established the required uniform inequality.

## Fourier comparison

For $`a,b\in\mathbb F_p`$ use $`\theta_a=2\pi ab/p`$, with $b$ the variable of uniform averaging. The Poisson kernel has the expansions

~~~math
 \begin{aligned}
 P_t(\theta)
   &=\sum_{k\in\mathbb Z}t^{|k|}e^{ik\theta}
     =\frac{1-t^2}{1-2t\cos\theta+t^2},
 \\ \ln P_t(\theta)
   &=\ln(1-t^2)+2\sum_{k\ge1}\frac{t^k}k\cos(k\theta).
 \end{aligned}
~~~

At a $p$-th root of unity the coefficient sum for $k\equiv a\bmod p$ in the first expansion is $`w_t(a)/(1-t^p)`$. Thus the ratio of counts at $y$ and zero equals the mean of $`\cos\theta_y`$ under the density proportional to the product of $`P_t(\theta_{x^i})`$ over the chosen positions.

We use the following comparison. For two real cosine sums $`H_+,H_-`$, if the coefficients of $`H_+`$ dominate the absolute values of the respective coefficients of $`H_-`$, the mean of $`\cos\theta_y`$ tilted by $`e^{H_+}`$ is at least its mean tilted by $`e^{H_-}`$. Constants in the exponents do not matter. Indeed take independent uniform $b,b'$ and multiply the difference of the means by the two normalizers. Expand $`e^{H_+(b)+H_-(b')}`$ in sums and differences of corresponding cosines, with nonnegative coefficients. It suffices to integrate products of these sums and differences, including the extra difference at $y$. Put $b=v+w,\ b'=v-w$, so $v,w$ are independent uniform because $p$ is odd. Each sum becomes twice a product of two cosines, each difference minus twice a product of two sines. An odd number of differences gives zero by reflection. An even number gives a positive constant times a square. Absolute convergence justifies the expansions.

In particular, means for Poisson kernels are nonnegative and increase weakly with the parameters and with inclusion of sites. For the punctured list $q(0)=0$ by continuity and the limit at one is one since the finite digit weights become constant and at least one position remains. The ratio is rational in $t$, hence cannot be constant on a subinterval. This proves strict monotonicity.

## Sparse activity

We give a more general version of the first bound in (2). On **any** sublist of the original $n$ powers take the ratio $`Q_y`$ of counts at $y\ne0$ and zero. Use either the geometric weights above or digits $0,\pm1$ with weights $1,t,t$. For the latter impose $t\le1/2$ so that the Fourier factors $1+2t\cos\theta$ are nonnegative. Suppose $y$ is not the sum of fewer than $m$ terms

~~~math
                      \pm x^i,\qquad 1-n\le i\le 2n-1 ,
~~~

allowing repetitions. For fixed integers $m,B\ge1$, $t=\lambda\delta$, $`0<\lambda\le1`$,

~~~math
                  \boxed{\displaystyle
                     Q_y\ll_{B,m} t^m+\lambda^B.}                    \tag{3}
~~~

In particular $m=1$ works for every nonzero $y$. The estimate is relative to the **full** count at zero, with no exponential factor in $d$.

We can take $\lambda$ sufficiently small since $`0\le Q_y\le1`$ by Fourier inversion. For either choice of weights the comparison above bounds $`Q_y`$ by the corresponding mean with Poisson kernels of parameter $s=2t$. Indeed for the signed choice write $t=\rho/(1+\rho^2)$, $`0<\rho<1`$, so that the log Fourier factor has cosine coefficients $2(-1)^{k-1}\rho^k/k$ and $\rho\le 2t$.

For each $`0\le l<n`$, translate exponents by $l$ and multiply $y$ by $x^l$. This preserves the original ratio. Complete the translated list to $[0,2n)$, using the comparison again. Thus under the probability measure $\mu$ with density proportional to

~~~math
                  \prod_{0\le i<2n} P_s(\theta_{x^i}),
~~~

the mean of every $`\cos\theta_{yx^l}`$ is at least $`Q_y`$. For $u=\delta\lambda^B$ put

~~~math
           D=\mathbb E_\mu\prod_{0\le l\lt n}P_u(\theta_{yx^l}).
~~~

Jensen and nonnegativity of all the harmonic means give

~~~math
          \ln D\ge n\ln(1-u^2)+2nu Q_y\ge 2nu Q_y-O(nu^2).           \tag{4}
~~~

### Counting the terms that use the target list

Take $A=2B+2$. We claim

~~~math
            \ln D\ll_{B,m} d\lambda^A+nu^2+nu s^m.                  \tag{5}
~~~

The numerator of $D$ counts integer digit returns on the original double interval with weights $`s^{|k|}`$ and on the extra list $`(yx^l)_{l<n}`$ with weights $`u^{|k|}`$. The denominator counts all returns on the double interval alone. Treat all sites as distinct, even if their labels agree.

* Set aside sites with digit magnitude at least $A$. Allowing their places and digits freely costs at most $\exp(O(n s^A))$, since $u\le s$ and $s$ is small. For a fixed choice the remaining word has a prescribed target.
* Repeatedly remove primitive zero subsums on fewer than $A$ occupied sites, keeping each digit unchanged. Primitive means nonempty with no proper nonempty zero subsum. Those entirely on the double interval together form **one** return counted by the denominator. Record only their union with its digits.
* Of the primitives meeting the extra list there are $`O_A(n)`$ possibilities by [the uniform short equation bound](short-equations-with-arbitrary-coefficients-at-every-prime.md#a-uniform-bound-up-to-translation). Split the double interval into two lists with multipliers $1,x^n$ and use the third multiplier $y$. All digits have magnitude below $A$. We may assume $p>A$, since for bounded $n$ the $`O_A(n)`$ bound follows directly by counting placements. Those with total absolute digit weight at least two on the extra list cost at most $u^2$ each. The others use one digit $\pm1$ there. Dividing the relation by $x^l$ at that digit gives a representation of $y$ in the range of (3). They cost at most $us^m$ each. Summing over subsets of primitives therefore costs at most $`\exp(O_A(nu^2+nu s^m))`$.
* The residual bounded digits have no short zero subsum. Their prescribed target can be arbitrary. With $K=A-1$ use [the several-list estimate](short-equations-with-arbitrary-coefficients-at-every-prime.md#several-lists) at activity $s=2\lambda\delta$, which dominates the weight per occupied site. This costs at most $`\exp(O_A(d\lambda^A))`$.

With a fixed removal order these records recover the word. Dropping disjointness in the upper counts only increases their product. Cancel the denominator and use $`n s^A\ll_A d\lambda^A`$ to prove (5). Now divide (4) and (5) by $nu=d\lambda^B$ to obtain (3).

## Above the rank scale

Take $`0<t\le 1/8`$ and an interval of length $L=\lfloor n/2\rfloor$ starting at zero. Write

~~~math
        f(b)=\prod_{i\lt L}\frac{P_t(\theta_{x^i})}{P_t(0)},
                        \qquad Z=\mathbb E_b f(b).
~~~

One normalized factor is

~~~math
       \frac1{1+v(1-\cos\theta)},\qquad v=\frac{2t}{(1-t)^2}.
~~~

It is at least $1-v(1-\cos\theta)$, the average of $1$ and $(1+\cos\theta)/2$ with respective probabilities $1-2v$ and $2v$. These are probabilities since $`2v<1`$.

Select a mask $J$ on these $L$ sites independently with probability $2v$. The uniform Fourier integral of the product of $(1+\cos\theta)/2$ over the selected sites is the probability of a collision of two independent uniform binary sums on $J$. This is at least the reciprocal of the number of sums. The binary Sauer bound on the mask gives a log count at most $`d\ln(\mathrm e(1+|J|/d))`$, using the trivial count if $`|J|<d`$. Consequently

~~~math
          -\ln Z\le d\ln(\mathrm e(1+2vL/d))
                            \ll d\ln(2+t/\delta)
~~~

by Jensen.

For the measure $\nu$ with density $f/Z$, nonnegative relative entropy gives $`\mathbb E_\nu[-\ln f]\le-\ln Z`$. Since $\ln(1+v(1-\cos\theta))\gg t(1-\cos\theta)$, at least one $`j<L`$ satisfies

~~~math
         \mathbb E_\nu(1-\cos\theta_{x^j})
              \ll \frac d{t L}\ln(2+t/\delta).
~~~

Translate this interval by $h-j$ so that $j$ lands at $h$. It fits inside $[0,n)$. Completing to all $n$ sites can only decrease the defect by Fourier comparison. Removing the factor at $h$ increases the expectation of the nonnegative defect by at most $`P_t(0)/P_t(\pi)=((1+t)/(1-t))^2`$. This proves the second bound of (2).

Finally at $t=c\delta$ the first inequality in (2) gives $`q(t)<1/2`$ for a sufficiently small absolute $c$. At $t=C\delta\le1/8$ the second gives $q(t)>1/2$ for a sufficiently large absolute $C$. When $C\delta>1/8$ use $`t_*<1<8C\delta`$. This proves (1).
