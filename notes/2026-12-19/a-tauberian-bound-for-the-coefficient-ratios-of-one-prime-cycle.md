# A Tauberian bound for the coefficient ratios of one prime cycle

From the [rounded doubling ratios in one prime cycle](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#a-finite-experiment) we construct an exponential generating function. Its consecutive coefficient ratios decrease to the quantity we want to bound away from zero. We give a uniform error estimate for recovering these ratios from one finite cycle. An Abelian average recovers each ratio at a specified argument with relative error at most $1/(r+1)$.

## Constructing the coefficients

Keep $n=8^J$, $a=4^J$, $b=n/1024$, $\lambda=\ln2$ and the observed quantities $s_k,d_k,I_k$ from that experiment. In particular $d_k$ is obtained by rounding the base-two logarithm of a sumset doubling ratio. Set

~~~math
 \begin{aligned}
        \Delta_k&=d_k-d_{k+1},\qquad y_k=k\lambda/n,
        \\ R_J(z)&=\exp(I_a z/n)
                    \prod_{a\le k\lt b}(1+y_k z)^{\Delta_k},
        \\ A_{J,r}&=r!\,[z^r]R_J(z),\qquad
                     p_{J,r}=A_{J,r+1}/A_{J,r}.
 \end{aligned}                                                        \tag{1}
~~~

At all sufficiently large $J$ these are positive coefficients. Only the **changes** in the rounded integers are needed in the product.

**Theorem.** There is an entire function $R$ with $R(0)=1$ and positive Taylor coefficients such that $R_J\to R$ locally uniformly. Write $`A_r=r!\,[z^r]R(z)`$, $p_r=A_{r+1}/A_r$ and $\phi(u)=R'(u)/R(u)$. The following estimates hold with absolute constants, independently of ties,

~~~math
        |p_{J,r}-p_r|\ll (r+1)^2 2^{-J} \quad(r\ge0),                  \tag{2}
~~~

~~~math
         0\le p_r-\phi\left(\frac{r+1}{p_r}\right)
             \le \frac{p_r-p_{r+1}}{1+(r+1)(p_r-p_{r+1})/p_r},          \tag{3}
~~~

~~~math
       p_r \gg \left(\frac{\ln\ln(10+r)}{\ln(10+r)}\right)^3 .        \tag{4}
~~~

Inequality (3) holds also for $R_J,p_{J,r}$. Both sequences of ratios are nonincreasing in $r$. The error in (3) is at most $p_r/(r+1)$ and is **absolutely summable** with total at most $p_0-p_\infty$, where $p_\infty$ is the limiting ratio. With $h$ the infimum of log Mahler measure of nontorsion algebraic units,

~~~math
 \boxed{\displaystyle
    \lim_{u\to\infty}\phi(u)
      =\lim_{r\to\infty}p_r
      =\lim_{r\to\infty} A_r^{1/r}
      =\lim_{J\to\infty}p_{J,\lfloor 2^{J/3}\rfloor}=h .}             \tag{5}
~~~

Thus the remaining estimate can be asked directly of **two consecutive coefficients** of (1). It suffices to have $p_{J,\lfloor2^{J/3}\rfloor}\ge c$ for any absolute $c>0$ along any unbounded sequence of $J$. The unconditional lower bound at this index is of order $(\ln J/J)^3$ by (2) and (4). The constant lower bound remains open. The [stronger estimate for squared ratios](#extending-the-range-of-coefficient-indices) below lets us take the larger index $\lfloor 2^J/J^7\rfloor$ with vanishing relative error.

## A concave function and its integer slopes

Use [the minimum with a degree penalty](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#the-generating-function-in-the-same-cycle),

~~~math
        F(t)=\min_\alpha(H(\alpha)+t d(\alpha)),\qquad
        T=\lambda/1024,\qquad t_J=\lambda 2^{-J}.
~~~

Let $`d_*`$ be the unique minimizing degree at $T$ and put $`H_*=F(T)-Td_*`$. Uniqueness follows from the [unit argument at the upper endpoint](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#comparing-each-endpoint-with-its-limiting-value). On $0<t\le T$ put $`B(t)=F(t)-d_*t`$, extending it by $B(0)=h$ and by the constant $`H_*`$ for $t\ge T$.

This is a nondecreasing concave function, piecewise linear on every closed interval away from zero. Indeed only finitely many units up to conjugacy can win on such an interval in $(0,T]$. List the positive arguments where the slope decreases, in descending order, repeating each argument according to the size of the decrease. Call this sequence $w_i$ and pad by zeros if finite. These multiplicities are integers. Integrating the slope from zero, first from a positive point and then by monotone convergence, gives

~~~math
       B(t)=h+\sum_i\min(t,w_i),\qquad
           h+\sum_i w_i=H_* .                                        \tag{6}
~~~

In particular every $w_i\le T$. The function in the theorem will be

~~~math
            R(z)=e^{hz}\prod_i(1+w_i z).
~~~

The product converges locally uniformly. If $h=0$, infinitely many $w_i$ must be positive, since otherwise the winning degrees would stay bounded down to zero. Thus all coefficients are positive in either case.

### What is recovered in a finite cycle

List $y_k$ with multiplicities $\Delta_k$ in descending order and pad by zeros, giving $w_{J,i}$. Define

~~~math
   B_J(t)=I_a/n+\sum_i\min(t,w_{J,i}),\qquad M_J=B_J(T).
~~~

We claim

~~~math
     \sup_{t\ge t_J}|B_J(t)-B(t)|\ll J4^{-J},\qquad
                  \sup_i |w_{J,i}-w_i|\ll 2^{-J}.                     \tag{7}
~~~

For large $J$, $`d_b=d_*`$ by the upper endpoint proof. At the first mesh point $`B_J(t_J)=s_a/n-d_*t_J`$. Between $y_l$ and $y_{l+1}$ its slope is $`d_{l+1}-d_*`$. By [the adjacent comparison (7)](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#the-total-cost-of-switching-minimizers), the total error between $B_J(y_k)$ and $`s_k/n-d_* y_k`$ at any mesh point is at most

~~~math
             O\left(\frac{\sum_{a\le l\lt b}\Delta_l+n2^{-a/2}}{n}\right)
                   =O(4^{-J}).
~~~

By [the endpoint estimate (8)](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#comparing-each-endpoint-with-its-limiting-value), $|s_k/n-F(y_k)|\ll(\ln n)/k$. Both functions have slopes at most $2^J$ here by the degree bound for the minimizing units. Interpolation over a mesh of width $\lambda/n$ and constant extension give the first claim.

For the second claim take, for integers $l\ge0$,

~~~math
                  C_l=\sup_{t_J\le t\le T}(B(t)-lt).
~~~

By (6), $C_{l-1}-C_l=\max(t_J,w_l)$ for $l\ge1$. Indeed when $w_l\ge t_J$ it simultaneously maximizes both expressions, and otherwise the maximizing left endpoint works for both. The identical statement holds with $B_J$ in place of $B$. Each supremum changes by at most the error in the first claim. Removing the cutoff changes each entry by at most $t_J$. This proves (7).

For later use $`|M_J-H_*|\ll J4^{-J}`$. We also have

~~~math
       \sum_i |w_{J,i}^2-w_i^2|\le
                   (M_J+H_*)\sup_i|w_{J,i}-w_i|\ll 2^{-J}.
~~~

Thus the products converge even when the first powers are treated separately. Explicitly,

~~~math
       R_J(z)=e^{M_J z}
                   \prod_i(1+w_{J,i}z)e^{-w_{J,i}z}.
~~~

On a compact disk the factors differ from one by $O(|w_{J,i}|^2)$ with a disk-dependent constant. Separating finitely many factors and bounding the tails proves local uniform convergence to $R$. This argument never assumes the positive first powers alone have uniformly small tails.


## A stability estimate for the coefficient ratios

Consider generally

~~~math
       G(z)=e^{qz}\prod_i(1+v_i z),\quad q,v_i\ge0,\qquad
          M=q+\sum_i v_i<\infty,\qquad c_l=[z^l]G(z).
~~~

Assume all coefficients positive. The ratios $P_l=(l+1)c_{l+1}/c_l$ are nonincreasing. For finite products without the exponential this follows by taking $l-1$ derivatives, since the resulting polynomial has only real nonpositive roots by Rolle's theorem. Its logarithmic derivative is nonincreasing at zero, giving $P_l\le P_{l-1}$. Approximate $e^{qz}$ by $(1+qz/N)^N$ and take finite products, then pass to limits.

Interpolate linearly in the numbers $q$ and $v_i$ between two such functions. Denote differentiation in the interpolation variable by a dot and write $E=\sup_i|\dot v_i|$. For finite lists,

~~~math
          \dot G(z)=\dot M zG(z)
                   -z^2\sum_i \dot v_i v_i\frac{G(z)}{1+v_i z}.
~~~

All coefficients in each quotient are nonnegative, and the sum of the quotients weighted by $v_i$ is $G'-qG$. Consequently

~~~math
               |\dot c_l|\le (|\dot M|+(l-1)E)c_{l-1}
                                       \qquad(l\ge1).
~~~

On differentiating $P_r$, the numerator term costs at most $(r+1)(|\dot M|+rE)$. The denominator term costs at most $r(|\dot M|+(r-1)E)P_r/P_{r-1}$ for $r\ge1$. Since this last ratio is at most one, integration yields

~~~math
        |P_r(1)-P_r(0)|
                   \le(2r+1)(|M(1)-M(0)|+rE).                        \tag{8}
~~~

For infinite lists truncate and add all omitted mass to $q$, adding also an arbitrarily small common positive amount there if necessary. The finite coefficients converge to the desired ones, and the two totals keep the same difference. Use (8) with (7) to prove (2). Controlling the total and the largest individual error suffices here, even without a bound of the same order on the sum of the individual errors.

## The Abelian average at two equal probabilities

Use the general function $G$ above. For a term of degree $r$ in the product expansion say that factor $i$ is used if it supplies its linear term. Sample a term with probability proportional to its contribution to $c_r$. The probability that $i$ is used equals

~~~math
        Q_{r,i}=\frac{v_i}{c_r} [z^{r-1}]\left(\frac{G(z)}{1+v_i z}\right),
                       \qquad Q_{0,i}=0.
~~~

Here the coefficient operation is on the entire quotient. Each $Q_{r,i}$ increases weakly in $r$. Indeed the odds are $v_i$ times the ratio of coefficients of indices $r-1$ and $r$ in the product with this factor removed, so use log concavity there. Terms of weight zero are irrelevant. Differentiation of the product gives

~~~math
       P_r=q+\sum_i v_i(1-Q_{r,i}).
~~~

Also $\sum_i Q_{r,i}=r-q r/P_{r-1}$ for $r\ge1$, since the expected degree supplied by the exponential is $q c_{r-1}/c_r$. Hence $D_i=Q_{r+1,i}-Q_{r,i}$ are nonnegative and satisfy

~~~math
       \sum_i D_i\le1,\qquad
       \sum_i v_i D_i=P_r-P_{r+1}.
~~~

The first inequality uses monotonicity of $P_r$ and holds also at zero.

Now at $u=(r+1)/P_r$ the two terms $c_r u^r$ and $c_{r+1}u^{r+1}$ are equal. Adding factor $i$ to the terms of degree $r$ that omit it gives the exact equation $Q_{r+1,i}=u v_i(1-Q_{r,i})$. Thus

~~~math
       P_r-\frac{G'(u)}{G(u)}
          =\sum_i v_i\left(\frac{u v_i}{1+u v_i}-Q_{r,i}\right)
          =\sum_i D_i\frac{v_i}{1+u v_i}.                             \tag{9}
~~~

Apply Jensen's inequality to the concave function $x/(1+u x)$ with weights $D_i$, putting any remaining probability at zero. This proves (3). All coefficient identities for infinite lists follow by expanding nonnegative series. In particular the total comparison error from index $l$ onwards is at most $P_l-\lim_r P_r$.

## An unconditional lower bound and the missing constant

For $G=R$ we have the exact identity

~~~math
       \phi(u)=h+\sum_i\frac{w_i}{1+u w_i}
                    \longrightarrow h \quad(u\to\infty)
~~~

by summability. Since $`p_r\le p_0=H_*`$ the arguments in (3) tend to infinity. This proves convergence of $p_r$ to $h$. Taking geometric means gives the root limit in (5), including when $h=0$, and (2) gives the last limit.

For the lower bound consider the coefficient of $z^r$ in $R$. Each term uses some subset of at most $r$ of the factors $1+w_i z$ in positive degree. Draw a term with probability proportional to its contribution. By differentiating the product, $p_r$ is the expectation of $h$ plus the sum of the weights of the **unused** factors. This also follows by monotone convergence from finite products. Hence

~~~math
       p_r\ge h+\sum_{i>r}w_i
           =\sup_{0\le t\le T}\{B(t)-rt\}
           \ge F(t)-(r+d_*)t\qquad(0\lt t\le T).                         \tag{10}
~~~

For large $r$ take $t=r^{-2}$. The minimizing unit has degree at most $r^2$ since $F(t)<1$. Apply the [degree lower bound (8)](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range) to get $F(t)\gg(\ln\ln r/\ln r)^3$. The subtraction in (10) is $O(1/r)$. This proves (4).

The remaining issue is whether the unused weight has a positive lower bound independent of $r$. The error in the Abelian comparison already tends to zero relatively, even if the weight itself tends to zero.

## Extending the range of coefficient indices

A second estimate reaches coefficient indices almost as large as $2^J$. We have

~~~math
             \boxed{|p_{J,r}^2-p_r^2|\ll(r+1)2^{-J}.}                 \tag{11}
~~~

For example at $r=\lfloor2^J/J^7\rfloor$ the finite ratio has relative error $O(1/(J(\ln J)^6))$ by (4). No uniform positive lower bound on $p_r$ is used.

For a general product as in (8) and integer $r\ge1$ take $u=(r+1)/P_r$ as before. The probabilities $b_l=c_lu^l/G(u)$ have adjacent modes $r,r+1$ by log concavity. Their mean $\mu$ satisfies $r\le\mu\le r+1$ by (3) applied to this product. Their probability generating function $G(uz)/G(u)$ is that of a Poisson variable of mean $uq$ plus independent Bernoulli variables with parameters $\theta_i=uv_i/(1+uv_i)$. The variance $V$ therefore satisfies

~~~math
       V=uq+\sum_i\theta_i(1-\theta_i),\qquad
       V\ge\frac{\mu^2}{uM}\ge\frac{rP_r}{2M}.
~~~

For the middle inequality apply Cauchy–Schwarz to $uq+\sum_i\theta_i$, using $\theta_i/(1-\theta_i)=uv_i$. Chebyshev's inequality on an interval of radius $2\sqrt{1+V}$ gives $b_r\gg (1+V)^{-1/2}$. The absolute characteristic function is at most $\exp(-2V\sin^2(t/2))$ by multiplying the Poisson and Bernoulli bounds. Since $b_r=b_{r+1}$, Fourier inversion of the second difference gives

~~~math
 \begin{aligned}
 b_r-b_{r-1}
     &=2b_r-b_{r+1}-b_{r-1}
     \\ &\ll\int_{-\pi}^\pi \sin^2(t/2)\exp(-2V\sin^2(t/2))\,dt
       \ll(1+V)^{-3/2}.
 \end{aligned}
~~~

Use $b_{r-1}/b_r=rP_r/((r+1)P_{r-1})$. Then

~~~math
           P_r\left(r+1-rP_r/P_{r-1}\right)
                    \ll (r+1)P_r/(1+V)\ll M .                         \tag{12}
~~~

Return to the interpolation proof of (8). For finite lists the coefficient identity for $\dot G$ gives exactly

~~~math
        \dot c_l/c_l=\frac{l}{P_{l-1}}
                       \left(\dot M-\sum_i\dot v_i Q_{l-1,i}\right)
                                  \qquad(l\ge1).
~~~

Subtract the formulas at $r+1$ and $r$ and multiply by $P_r$ to obtain

~~~math
 \begin{aligned}
   \dot P_r={}&(r+1-rP_r/P_{r-1})
                       \left(\dot M-\sum_i\dot v_i Q_{r-1,i}\right)
              \\ &-(r+1)\sum_i\dot v_i(Q_{r,i}-Q_{r-1,i}).
 \end{aligned}
~~~

The last sum has absolute value at most $E$ by the monotonicity and total increment bound preceding (9). In the first sum use $\sum_i Q_{r-1,i}\le r-1$. Multiplying through by $2P_r$ and using (12) gives

~~~math
                 \left|\frac{d}{ds}P_r^2\right|
                       \ll M(|\dot M|+rE)
~~~

with $s$ the interpolation parameter. At zero index $P_0=M$ gives the same estimate. Integrate and pass to infinite lists as in (8). In (7) the totals stay bounded, their difference is $O(J4^{-J})$ and $E\ll2^{-J}$. This proves (11).
