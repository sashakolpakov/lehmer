# The constant term in the Abel sum of ordinary losses

## One window and the individual rates

Use the [shortening losses](summing-the-loss-on-shortening-a-minimizing-word.md#the-finite-counts) $`W_k`$, or their explicit binary version. Start at a sufficiently large index $I$ with $`s_I`$ sufficiently small. Write

~~~math
 T(x)=\sum_{I\le k\le x}W_k,\qquad
 D(x)=\sum_{k\ge I}W_k e^{-k/x},\qquad R(x)=s_{\lfloor x\rfloor+1}.
~~~

Here $`s_k`$ is the minimum log number of binary sums per site at length $2^k$. In fact we only need $`W_k\ge0`$ and

~~~math
   E=\sum_{k\ge I}\left(W_k-\ln(s_k/s_{k+1})\right)
     \quad\text{absolutely convergent}.
~~~

Thus $`T(x)=\ln(s_I/R(x))+E+o(1)`$. There is no assumption about how often the minimizing input changes. We give a Tauberian implication that keeps the constant term even for an unbounded Abel sum.

**Theorem.** For $\alpha\ge0$, the following conditions are equivalent as real $x\to\infty$.

1. The single positive average $D(2x)+D(3x)-2D(x)$ tends to $\alpha\ln6$.
2. For every fixed $b>0$ one has $R(bx)/R(x)\to b^{-\alpha}$.

Either implies $\alpha\le3$ and

~~~math
      \boxed{\displaystyle
        D(x)=\ln\frac{s_I}{R(x)}+E-\alpha\gamma+o(1),}                 \tag{1}
~~~

where $\gamma$ is Euler's constant. In particular, for any real $v,C$,

~~~math
 \begin{aligned}
 D(x)&=\alpha\ln x+v\ln\ln x+C+o(1)
 \\ &\quad\Longleftrightarrow\quad
 s_k\sim s_I\exp(E-C-\alpha\gamma)\,k^{-\alpha}(\ln k)^{-v}.
 \end{aligned}                                                        \tag{2}
~~~

The average in condition 1 uses the positive weight $e^{-t/2}+e^{-t/3}-2e^{-t}$ at $t=k/x$. Its leading coefficient determines both dilation increments separately. Conversely, it suffices to test condition 2 at $b=2,3$. Indeed the ratio law for a fixed multiplier can be inverted and composed with the law for another multiplier. This gives all products $2^m3^n$ with integer exponents. Their logarithms are dense since $\ln2/\ln3$ is irrational. Monotonicity gives all positive multipliers by squeezing.

Without either hypothesis we have the unconditional bound

~~~math
         0\le D(x)\le3\ln x-3\ln\ln x+O_I(1).                         \tag{3}
~~~

Indeed [the lower bound on the rates](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) gives $`s_k\gg(\ln k/k)^3`$. Thus $`T(t)\le3\ln t-3\ln\ln t+O_I(1)`$ for $t\ge3$. Integrate against $`e^{-t/x}\,dt/x`$ to obtain $D(x)$, taking $T(t)=0$ for $`t<I`$ and $I\ge3$. The integral of $\ln t$ over $t\ge3$ is $\ln x+O(1)$. The mass on $t\ge\sqrt x$ alone gives at least $\ln\ln x-O(1)$ for the integral of $\ln\ln t$. This proves (3). Under condition 1 the next argument separates the increments. Summing the increments at powers of two then gives $\alpha\le3$.

## Separating two dilations from their sum

Assume condition 1. Write $`g_b(x)=D(bx)-D(x)`$ for $b=2,3$. Both functions are nonnegative and eventually bounded because their sum has a finite limit. Subtract the condition at $x$ from the same condition at $bx$. For either function $g$ we get

~~~math
           g(x)=\tfrac12(g(2x)+g(3x))+o(1).
~~~

For any fixed integer $m\ge1$, iterate $m$ times at both $2x$ and $3x$. The resulting two averages are on the points $2^{m+1-j}3^j x$ with the binomial weights $2^{-m}\binom mj$ and their translate by one place. The sum of the absolute differences of the weights is twice their largest value by unimodality. Consequently

~~~math
      \limsup_{x\to\infty}|g(2x)-g(3x)|\ll m^{-1/2}.
~~~

Letting $m$ tend to infinity and using the preceding identity gives $g(2x)-g(x)\to0$ and $g(3x)-g(x)\to0$. In particular for fixed positive integers $l,m$ with $2^l\le3^m$,

~~~math
       l g_2(x)+o(1)=D(2^l x)-D(x)
           \le D(3^m x)-D(x)=m g_3(x)+o(1).
~~~

Reverse the inequality for $2^l\ge3^m$. Every subsequential limit $(u,v)$ of the pair therefore has $u\ln3=v\ln2$ by rational approximation. Since $u+v=\alpha\ln6$, the limits are unique. This proves $D(bx)-D(x)\to\alpha\ln b$ at $b=2,3$, hence at every $b>0$ by the same composition and monotonicity argument as for the ratios.

## From the Abel differences to individual scales

Assume condition 1, extended to every positive multiplier as above. On $[0,1]$ form the positive measures

~~~math
        \mu_x=\sum_{k\ge I} W_k u_k(1-u_k)\delta_{u_k},
                  \qquad u_k=e^{-k/x}.
~~~

For every integer $m\ge0$,

~~~math
 \begin{aligned}
       \int u^m\,d\mu_x
       &=D(x/(m+1))-D(x/(m+2))
       \\ &\longrightarrow\alpha\ln\frac{m+2}{m+1}
         =\alpha\int_0^1 \frac{u^m(1-u)}{-\ln u}\,du .
 \end{aligned}
~~~

For the last equality integrate $u^t$ first over $m\le t\le m+1$, then over $`0<u<1`$. Total masses are bounded by the case $m=0$. Polynomial approximation gives weak convergence to the displayed measure. This also gives convergence for bounded functions continuous except at finitely many points, since the limit has no atoms.

For $b>1$ integrate $1/(u(1-u))$ on $[e^{-b},e^{-1})$ and zero outside. This yields

~~~math
       T(bx)-T(x)\longrightarrow\alpha\int_1^b\frac{dt}{t}
                                 =\alpha\ln b .
~~~

This proves condition 2. To keep the constant, integrate instead the bounded function

~~~math
       \frac{u-\mathbf1_{\{u\ge e^{-1}\}}}{u(1-u)}
~~~

with endpoint values defined by limits. Its integral against $`\mu_x`$ is $D(x)-T(x)$. Substituting $u=e^{-t}$ in the limit gives

~~~math
       \alpha\int_0^\infty
               \frac{e^{-t}-\mathbf1_{\{t\le1\}}}{t}\,dt
           =\alpha\int_0^\infty e^{-t}\ln t\,dt=-\alpha\gamma .
~~~

The middle equality follows by integration by parts on the two sides of one. This proves (1) in this direction.

## The Abelian direction and the missing bound

Assume condition 2. Then $T(bx)-T(x)\to\alpha\ln b$ at every fixed $b>0$. The nonnegative function $T(2y)-T(y)$ is bounded on the entire positive axis, by the limit at infinity and finiteness on bounded intervals. Chaining doublings gives

~~~math
       |T(tx)-T(x)|\ll 1+|\ln t| \qquad(t,x>0).
~~~

Hence dominated convergence in

~~~math
        D(x)-T(x)=\int_0^\infty e^{-t}(T(tx)-T(x))\,dt
~~~

gives the same constant. This proves (1), hence condition 1. Substitution proves (2), using $k=\lfloor x\rfloor+1$.

There is a quantitative criterion on this same window. Write $Q(x)=D(2x)+D(3x)-2D(x)$. For every integer $M\ge0$,

~~~math
    D(2^{M+1})-D(1)\le\frac12\sum_{m=0}^M Q(2^m)
                      \le D(2^{M+2})+D(2^{M+1}) .
~~~

Indeed use $D(2x)\le D(3x)\le D(4x)$ and telescope. Thus for the binary cutoff in [the growth criterion (14)](summing-the-loss-on-shortening-a-minimizing-word.md#what-still-has-to-be-controlled), apply the window to the sequence $`W_k^{\rm bin}\mathbf1_{\{q s_k\le\ln2\}}`$. Uniform growth is equivalent to $`\sum_{m\ge0}Q(2^m)<\infty`$ for some integer $q\ge1$. For each sufficiently large fixed cutoff parameter, (3) and telescoping give only $O(1+M)$ through $m=M$, with the constant allowed to depend on the cutoff.

## One finite sum with rational weights

The Abel window can be implemented with finite data and no exponential weights. For real $x\ge2$ put $N=\lfloor x\rfloor$ and take

~~~math
 \widehat Q(x)=\sum_{\substack{k\ge I\\ \sqrt N\le k\le N^2}}
 W_k\left[
    \left(1-\frac1{2N}\right)^k
    +\left(1-\frac1{3N}\right)^k
    -2\left(1-\frac1N\right)^k
 \right].
~~~

The weights are nonnegative rationals. Then

~~~math
       |\widehat Q(x)-Q(x)|\ll_I\frac{1+\ln N}{\sqrt N}.
~~~

Indeed the omitted lower terms of $Q$ cost $O(T(\sqrt N)/\sqrt N)$ since the smooth weight vanishes at zero and has bounded derivative. The upper tail is $O(e^{-N/12}D(6x))$ since $x\le2N$. For $b=1,2,3$ the difference between $-\ln(1-1/(bN))$ and $1/(bx)$ is $O(1/N^2)$, and their minimum is at least $1/(6N)$. By the mean value theorem the total replacement error is at most

~~~math
      \frac{C}{N^2}\sum_k k W_k e^{-k/(6N)}
                     \ll D(12N)/N .
~~~

Apply (3) and its sharp-cutoff bound. The estimate also holds with the binary cutoff just described for every sufficiently large $q$, with constants depending on the cutoff. Indeed choose $q$ so that $\ln2/q$ is within the small-rate range. If infinitely many indices are retained, eventual monotonicity makes them a tail up to finitely many terms. Otherwise the estimates are immediate.

Thus the same limit theorem holds with $\widehat Q$ in condition 1. The error on $x=2^m$ is even absolutely summable. For the criterion with the binary cutoff, one may use only sufficiently large integers $q$. It is equivalent to ask for one such $q$ with

~~~math
             \boxed{\displaystyle\sum_{m\ge1}\widehat Q(2^m)<\infty .}
~~~

### Exact rational summands

Even the values used for $`W_i`$ can be computed by integer comparisons. At $`N_i=2^i`$ let $`C_i`$ be the minimum binary support size, and choose the largest integer $`a_i\ge0`$ with $`C_i^{2^{a_i}}\le 2^{N_i}`$. In the [explicit binary rule (13)](summing-the-loss-on-shortening-a-minimizing-word.md#what-still-has-to-be-controlled) take the smallest power of two at least $`(1+a_i)^2`$ for $`L_i`$, capped at $`N_i`$. Since $`a_i=\lfloor\log_2((\ln 2)/s_i)\rfloor`$, this is still comparable to $`(1+\ln(1/s_i))^2`$ on the tail. That proof uses only this comparison.

For each right endpoint $n$ in that rule write $C,C'$ for the binary counts at $n,n-h$ at its winner. With $M=2^{2i}$ use $l/M$ for the contribution, where $l$ is the largest positive integer satisfying

~~~math
             (C')^{Mn}\ge C^{(M+l)(n-h)},
~~~

or zero if none exists. This rounds the positive part of the contribution down to a multiple of $1/M$. The test is finite since $C'\le C$ and $C>1$. Maximizing over winners and adding over the $`L_i`$ endpoints loses at most $`L_i/M\le 2^{-i}`$. The cutoff $`q s_i\le\ln2`$ is exactly $`C_i^q\le2^{N_i}`$. Thus all summands in the boxed series may be nonnegative rationals obtained from finite cyclic groups by integer operations. The rounding errors are summable in the coefficient index and hence also in the dyadic window index by the telescoping bound and the finite-window estimate. No bound on the number of summands needed follows.

A vanishing increment at the two dilations would only give (1) with $\alpha=0$. Even a term $\ln\ln x$ would have such increments. For instance the abstract rates $`s_k=1/\ln(k+2)`$ with exact log drops have this behavior. They are an example for the summation argument alone. For the actual counts the outstanding estimate is **boundedness of the Abel sums** on the small-rate tail, as in [the finite binary criterion](summing-the-loss-on-shortening-a-minimizing-word.md#what-still-has-to-be-controlled).
