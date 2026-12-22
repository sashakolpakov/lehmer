# Smoothing the variance by forcing repeated positions

Take the [random crossing experiment](the-variance-at-a-random-crossing-of-the-abel-bound.md#a-finite-test-with-a-non-strict-bound-at-every-input) at an odd $n$-bit prime $p$ with $x$ of order at least $n$. Thus on frequencies $r$ modulo $p$ we use

~~~math
 F_i(r)=\frac4{5-3\cos(2\pi r x^i/p)},\qquad
 G=\frac1n\sum_{i=0}^{n-1} F_i .
~~~

The measure $`\nu_j`$ starts uniform and is multiplied and renormalized by the factors at $j$ independent uniform positions, with replacement. Put
$`u_j=\mathbb E\nu_j(G)-1`$ and $`V_j=\mathop{\mathrm{Var}}_{\nu_j}G`$.
We use the infinite sequence of draws, including for indices above $n$.

## Uniform estimates

For every fixed $`0<\epsilon<1/2`$, at all sufficiently large $n$,

~~~math
 \boxed{\displaystyle
   \sup_{k\ge0} \sum_{j=k}^{k+\lfloor n^{1/2-\epsilon}\rfloor}
                 \mathbb E V_j
            \ll_\epsilon \frac{\ln\ln n}{\ln n}.}                    \tag{1}
~~~

This gives decay even at the single largest term. A separate estimate at two fixed levels gives an absolute $c>0$ such that

~~~math
 u_l\le1/32,\quad u_r\ge31/32,\quad 1\le l\lt r
       \quad\Longrightarrow\quad
             r-l+1\ge c l/\sqrt n .                                 \tag{2}
~~~

In particular, for the finite average of the same experiment,

~~~math
 P(z)=(1-z)\sum_{j=0}^{n-1}u_j z^j+z^n,
~~~

we obtain the following absolute positive remainder for all sufficiently large inputs,

~~~math
   \boxed{\displaystyle
       \frac14-P(z)+P(z^2)\gg\frac1n
                          \qquad(0\lt z\le e^{-1/n}).}                  \tag{3}
~~~

The bounds allow a transition on $o(k)$ indices at a scale $k=o(n)$. A fixed positive remainder for the indicated small scales would suffice for uniform exponential growth.

## Repeating one position

The [positive covariance calculation](the-variance-at-a-random-crossing-of-the-abel-bound.md#positivity-normalization-and-the-sharp-bound) gives $`1\le\nu_j(F_i)\le2`$, increasing weakly along any sequence of draws, and

~~~math
            \tfrac12\mathbb E V_j\le u_{j+1}-u_j\le\mathbb E V_j.
~~~

Define

~~~math
  g(\nu)=\frac1n\sum_i\ln\nu(F_i),\qquad
  g_j=\mathbb E g(\nu_j),\qquad
  H_m(j)=\mathbb E\frac1n\sum_i\ln\nu_j(F_i^m) .
~~~

Since the derivative of the log lies between $1/2$ and one on $[1,2]$,

~~~math
     \tfrac14 \mathbb E V_j\le g_{j+1}-g_j,\qquad
             u_j\ln2\le g_j\le u_j.                                 \tag{4}
~~~

For $m\ge1$ we have uniformly in $j$,

~~~math
        \ln2-O(1/m)\le H_{m+1}(j)-H_m(j)\le\ln2.                     \tag{5}
~~~

Indeed for a fixed $i$, start with $m$ draws of that same position. Appending any list only increases the mean of $`F_i`$. Thus
$`\nu_j(F_i^{m+1})/\nu_j(F_i^m)`$ lies between $`Z_{m+1}/Z_m`$ and two, where $`Z_m`$ is the uniform frequency mean of $`F_i^m`$. It is independent of $i$ since $x^i$ is invertible. In fact

~~~math
        Z_v/2^v\asymp p^{-1}+v^{-1/2}\qquad (v\ge1/2).
~~~

To see this use $`F_i/2=(1+3\sin^2(\pi r x^i/p))^{-1}`$. The sum divided by $p$ is between the corresponding Gaussian sums with exponents $-C v(a/p)^2$ and $-c v(a/p)^2$ on $`|a|\le(p-1)/2`$, by taking least representatives. Comparison with the integral for the upper bound and keeping $`|a|\le p/(4\sqrt v)`$ for the lower bound give the claim. Since $(1-y)y^m\le (2/m)y^{m/2}$ on $[0,1]$, this yields $`Z_{m+1}/Z_m\ge2-O(1/m)`$. The ratio is always at least one by the same positivity, proving (5).

## The cost of planting equal indices

For $a\ge m\ge1$ let

~~~math
     D(a,m)^2=\frac1n\sum_{s=2}^m {m\choose s}(mn/a)^s
             \le \frac{(1+mn/a)^m}n .
~~~

For a symmetric function of $a$ independent uniform positions bounded in absolute value by one, forcing the first $m$ positions to be identical changes its expectation by at most $D(a,m)$. More precisely one draws a common uniform index there independently of the rest. By symmetry this experiment can use a uniform $m$-subset of the $a$ slots. Its density relative to independent draws is

~~~math
 \frac{n^{m-1}}{{a\choose m}}
       \sum_{|I|=m}1_{\{\text{all indices in }I\text{ agree}\}} .
~~~

In the second moment two independent uniform subsets with overlap $s=0$ or $1$ contribute a factor one, and for $s\ge2$ they contribute $n^{s-1}$. The probability of exact overlap $s$ is at most $\binom ms(m/a)^s$ by testing which $s$ elements of the first subset occur in the second. Thus the variance is at most $D(a,m)^2$, and Cauchy–Schwarz proves the estimate.

Writing $`\Delta H_m(j)=H_m(j+1)-H_m(j)`$, this implies

~~~math
       \left|\Delta H_m(j)-(g_{j+m}-g_j)\right|
                              \le (\ln2)D(j+m,m).                  \tag{6}
~~~

In fact append a fresh draw $b$ to the $j$ original ones and use a uniform independent position $i$ for the $m$ repetitions. The increment in the log moment at $i$ is

~~~math
     \ln\frac{\nu_j(F_i^m F_b)}{\nu_j(F_i^m)}-\ln\nu_j(F_b).
~~~

After averaging in $b$ the first term is $g$ of the measure with the $m$ repetitions appended. It is a symmetric function of all $j+m$ positions before enforcing equality, and is between zero and $\ln2$. The second term averages to $`g_j`$ over the original list and $b$. This proves (6).

## A finite interval bound

Take $k\ge m\ge1$ and an integer $r\ge1$. Subtract (6) for $m$ from that for $m+1$ and sum over $j=k-m,\ldots,k-m+r-1$. Both $D$ terms decrease with their first argument. By (5) the difference of the endpoint increments in the repetition number is $O(1/m)$. Hence (4) gives

~~~math
 \boxed{\displaystyle
   \sum_{j=k}^{k+r-1}\mathbb E V_j
    \le 4(g_{k+r}-g_k)
    \ll \frac1m + r\big(D(k,m)+D(k+1,m+1)\big).}                    \tag{7}
~~~

Use $k\ge n/(\ln n)^6$ and $m=\lfloor(\epsilon/20)\ln n/\ln\ln n\rfloor$. For sufficiently large $n$, both $D$ terms are at most $n^{-1/2+\epsilon/2}$ since $\ln(1+(m+1)n/k)\le8\ln\ln n$. This proves (1) in this range.

For the remaining $k$ let $d$ be the largest size of a set of positions having all its binary sums distinct. We have

~~~math
                       d\gg n/(\ln n)^4 .
~~~

Indeed the [all-prime bound (2)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant) give log support at least $c n/(\ln n)^3$. By the [shattering argument](counting-distinct-disagreement-sets-inside-one-random-sample.md#from-a-sparse-sample-to-a-fixed-fraction) it is at most $`\ln\sum_{i=0}^d\binom ni\le d\ln(en/d)`$. Therefore the [bound (7) from distinct sums](the-variance-at-a-random-crossing-of-the-abel-bound.md#a-direct-bound-from-distinct-subset-sums) gives $`u_{k+r}=O(1/\ln n)`$ for $`k<n/(\ln n)^6`$ and $r\le 1+ n^{1/2-\epsilon}$. Summing (4) proves (1).

## Two repetitions give a separation between fixed levels

Use

~~~math
                   R_j=H_2(j)-g_{j+1}-g_j .
~~~

By (6), $`|R_{j+1}-R_j|\ll\sqrt n/(j+2)`$. On the other hand $`\ln(5/4)\le H_2(j)\le2\ln2`$. Indeed $`F_i^2`$ has nonnegative Fourier coefficients, with constant coefficient $`1+2\sum_{a\ge1}3^{-2a}=5/4`$, and every cosine has nonnegative mean under $`\nu_j`$. Thus in (2),

~~~math
      R_{l-1}\ge \ln(5/4)-2/32,\qquad
      R_r\le 2(\ln2)/32 .
~~~

The first lower bound is strictly greater than the second upper bound. Telescoping proves (2).

Finally take the random variable $R\in[0,n]$ with cumulative probabilities $`u_j`$ through $n-1$ and one at $n$, so the left side of (3) is $\mathbb E(z^R-1/2)^2$ by the [Abel identity (5)](the-variance-at-a-random-crossing-of-the-abel-bound.md#positivity-normalization-and-the-sharp-bound). Let $a,b$ be the first indices where these cumulative probabilities reach $1/32,31/32$ respectively. If $b=n$ then the atom at $n$ has mass at least $1/32$ and $z^n\le e^{-1}$ gives a constant gap. Otherwise $a\gg n/(\ln n)^4$ by the same distinct sums estimate. Apply (2) with $l=a-1,r=b$. Absorbing two indices gives $b-a\gg a/\sqrt n$ for large $n$.

Both events $R\le a$ and $R\ge b$ have probability at least $1/32$. If $z^a\le1/4$ or $z^b\ge3/4$, one of them gives a constant gap. Otherwise $z^a-z^b\gg n^{-1/2}$ since $z^a>1/4$, $-b\ln z>\ln(4/3)$ and $(b-a)/b\gg n^{-1/2}$. At least one event then stays at distance $\gg n^{-1/2}$ from the midpoint after taking the power of $z$. This proves (3).

## Extending the repetition number analytically

The interval bound (1) can be sharpened to

~~~math
 \boxed{\displaystyle
   \sup_{k\ge0} \sum_{j=k}^{k+\lfloor n^{1/2-\epsilon}\rfloor}
                 \mathbb E V_j
            \ll_\epsilon \frac{(\ln\ln n)^{7/3}}{(\ln n)^{5/3}}.}     \tag{8}
~~~

The integer estimates only permit forcing about $\ln n/\ln\ln n$ copies. For larger arguments we use that increasing the number of repetitions or increasing the number of independent draws predicts the same shift in (6). This agreement extends to a larger range by bounded analytic interpolation.

### A sector free of zeros

Write $`Y_i=-\ln(F_i/2)`$. For $t>0$ and any realized list give $`\nu_j`$ the extra factor $`e^{-tY_i}`$ and normalize, obtaining $`\mu_t`$. For an absolute $`t_0`$ and all $`t\ge t_0`$ we have

~~~math
                              t\mu_t(Y_i)\le 0.54.                    \tag{9}
~~~

Indeed adding any original factor increases the mean of $`-Y_i`$ since its nonconstant Fourier coefficients are nonnegative, as are those of the log density. The same positive covariance proof works for arbitrary positive real exponents. Thus the upper bound can be proved starting from uniform frequencies. Even there the tilted mean of $`Y_i`$ is at most the analogous tilted mean on the continuous circle. To see this write $Y(\theta)=\ln(1+3\sin^2(\theta/2))$, and use the probability on the circle proportional to $e^{-tY(\theta)}$ relative to Haar probability. Under this law the mean of every cosine $\cos(l\theta)$ is nonnegative and nondecreasing in $t$. Its derivative is the covariance with $-Y$, which is nonnegative by the same two-copy calculation. The map $(v,w)\mapsto(v+w,v-w)$ preserves Haar probability on the two-dimensional torus by surjectivity.

By the absolutely convergent Fourier series, the ratio of the uniform discrete mean of $`e^{-tY_i}`$ to the continuous mean of $e^{-tY}$ is the sum of the tilted cosine means over $l\in p\mathbb Z$. This ratio is nondecreasing, so taking its logarithmic derivative proves the desired comparison. Finally the continuous tilted mean times $t$ tends to $1/2$. Substitute $\theta=y/\sqrt t$ on $[-\pi,\pi]$, use $Y(\theta)\asymp\theta^2$ and $Y(\theta)/\theta^2\to3/4$, and apply dominated convergence to numerator and denominator. This proves (9).

Consequently at $w=t+iv$ with $`t>t_0`$ and $`|v|\le\sqrt3(t-t_0)`$,

~~~math
        \left|\frac{\nu_j(e^{-wY_i})}{\nu_j(e^{-tY_i})}-1\right|
              \le |v|\mu_t(Y_i)\le0.54\sqrt3<1.
~~~

The principal log of each moment is analytic inside the sector. There define

~~~math
 K_j(w)=\mathbb E\frac1n\sum_i
       \big(\ln\nu_j(e^{-(w+1)Y_i})-\ln\nu_j(e^{-wY_i})\big).
~~~

These functions are bounded by an absolute constant, in fact $`|K_j(w)|\ll 1/t`$. The log derivative of the moment is bounded by $`\mu_t(Y_i)/(1-0.54\sqrt3)`$ in modulus by (9) and the last display, and we integrate over the unit segment. At positive integers $`m>t_0`$ this gives $`K_j(m)=H_{m+1}(j)-H_m(j)-\ln2`$.

### Propagating a unit shift

Fix $r\le 1+n^{1/2-\epsilon}$ positive and integral. Put

~~~math
       B_j(w)=K_{j+r}(w)-K_j(w),\qquad
       M=\left\lfloor \frac{\epsilon\ln n}{100\ln\ln n}\right\rfloor .
~~~

For $j\ge n/(3(\ln n)^{10})$ and $M\le m\le 2M+1$, summing (6) as for (7) gives

~~~math
          B_j(m)=g_{j+m+r}-g_{j+m}+O(n^{-\epsilon/2}).
~~~

Indeed $\ln(1+(m+1)n/j)\le 12\ln\ln n$ for large $n$. Thus for every $j\ge n/(2(\ln n)^{10})$ the bounded analytic function

~~~math
                           A_j(w)=B_j(w)-B_{j-1}(w+1)
~~~

is $O(n^{-\epsilon/2})$ at the integers from $M$ through $2M$.

Map the sector onto the right half-plane by $`z=(w-t_0)^{3/2}`$ and set $`z_m=(m-t_0)^{3/2}`$. The function $`b_m(z)=(z-z_m)/(z+z_m)`$ has modulus at most one there. At any node $`z_a`$,

~~~math
       \prod_{m\ne a}|b_m(z_a)|
          \ge \prod_{m\ne a} \frac{c |a-m|}{M}
          \ge e^{-CM},
~~~

where the product runs through the other nodes. Use the mean value theorem and $(a-M)!(2M-a)!\ge M!/2^M$. Thus we may interpolate the node values by a function of sup norm at most $O((M+1)e^{CM}n^{-\epsilon/2})$. Use for each $a$ the product of the other factors divided by its value at $`z_a`$. Subtract this interpolant. The bounded remainder vanishes at the nodes, so it is bounded in modulus by an absolute constant times the product of all $`|b_m(z)|`$, by successive applications of the Schwarz lemma after mapping the half-plane to a disk.

For real $x\ge M$ each factor at $`z=(x-t_0)^{3/2}`$ is at most $\exp(-c(M/x)^{3/2})$, by comparing the smaller and larger of $`z,z_m`$. We conclude that

~~~math
      |A_j(x)|\ll n^{-\epsilon/3}
             +\exp\left(-c M^{5/2}/x^{3/2}\right)
                                      \qquad(x\ge M).
~~~

Choose $`X=\lfloor c_0 M^{5/3}/(\ln M)^{2/3}\rfloor`$ for a sufficiently small absolute $`c_0>0`$, so this bound is $O(M^{-5})$ through $X$. If $k\ge n/(\ln n)^{10}$ we may telescope at $j=k-m$ for $m=M,\ldots,X-1$, obtaining

~~~math
   g_{k+r}-g_k
     =B_{k-M}(M)+O(n^{-\epsilon/2})
     =B_{k-X}(X)+O(XM^{-5}+n^{-\epsilon/2})\ll 1/X .
~~~

Here the final bound uses $`|K_j(X)|\ll 1/X`$. Apply (4). For the smaller $k$ the distinct sums estimate used above gives $`u_{k+r}=O((\ln n)^{-3})`$. This proves (8).
