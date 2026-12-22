# Three positive arguments for the subset count polynomial

There is a three-point log-concavity test for uniform exponential growth. It uses the value of the entire polynomial at each argument. We prove the inequality up to a specified argument and compute the sharp cubic obstruction immediately beyond it. Taking first inverse powers makes the finite test rational.

## A rational test

Let $p$ be an $n$-bit prime, $x$ of order at least $n$, $`m=\lfloor\log_2 n\rfloor`$ and $k=2m$. For an integer $D\ge2$ put $W=Dk$. Require a binary collision among the first $\lfloor\sqrt m\rfloor$ powers. For $A\subseteq[0,W)$ let $`Y_A`$ be the number of distinct sums of subsets of the powers $x^i$ with $i\in A$. For $T$ uniform among $k$-sets define

~~~math
       Z_T(z)=\sum_{A\subseteq T} Y_A z^{|A|},\qquad
       B_q(z)=\mathbb E_T Z_T(z)^{-q},\qquad B=B_1 .
~~~

These polynomials have nonnegative coefficients and constant term one. Each individual reciprocal is log-concave in $\ln z$ by convexity of log-sum-exp. We ask about the average.

**Unconditional estimate.** For $`0<a<b<c\le1/2`$ with $b^2=ac$, and each $\epsilon>0$, for all sufficiently large fixed $D$ and then all sufficiently large $n$ depending on $D$, every eligible input has

~~~math
                         B(a) B(c)\le e^{\epsilon k} B(b)^2 .         \tag{1}
~~~

**Open estimate.** For arbitrarily large integers $j$ put $r=1+1/j$. For arbitrarily large fixed $D$ at each such $j$, and infinitely many bit lengths $n$ at each such $j,D$, prove at every eligible input

~~~math
             \boxed{\displaystyle
              B(1/2)B(r^2/2)\le
                   \left(1+\frac1{17j^3}\right)^k B(r/2)^2 .}        \tag{2}
~~~

This is equivalent to uniform exponential growth, meaning at least $e^{cn}$ distinct sums on the first $n$ powers for some absolute $c>0$ at every sufficiently large $n$-bit prime and every multiplier of order at least $n$. The short collision restriction belongs only to the test.

If growth fails then the sharp constant in the log excess just beyond $1/2$ is $1/16$. More precisely put

~~~math
     E_{D,n}(r)=\max_{p,x}
          \left(\frac1k\ln\frac{B(1/2)B(r^2/2)}{B(r/2)^2}\right)_+,
~~~

using zero for an empty maximum. We prove

~~~math
  \boxed{\displaystyle
    \lim_{r\downarrow1}\frac{\limsup_D\limsup_n E_{D,n}(r)}{(r-1)^3}
       =\lim_{r\downarrow1}\frac{\liminf_D\liminf_n E_{D,n}(r)}{(r-1)^3}
       =\begin{cases}
           0&\text{under uniform growth},
           \\ 1/16&\text{if uniform growth fails}.
         \end{cases}}                                               \tag{3}
~~~

Thus any constant strictly less than $1/16$ in place of $1/17$ in (2) suffices. We also prove the general version with $`B_q`$ at $1/(2q),r/(2q),r^2/(2q)$ for any fixed $q>0$. The boundary for (1) becomes $1/(2q)$ and the positive constant in (3) becomes $q^2/(4(1+q)^2)$.

## The limit at a fixed positive argument

Use $L=\ln2$, $h=L/2$, $z=e^{2v}/2$ and

~~~math
       X_v(T)=L+v-k^{-1}\ln Z_T(z),\qquad
       g(t)=t-\ln\cosh t,\qquad G(t)=e^{qg(t)} .
~~~

The term $L+v$ is affine in $\ln z$, so it cancels in (1)–(3). The parameter $v$ may be any fixed real number.

Take a diagonal $D\to\infty$ with $n$ arbitrarily large at each fixed $D$, imposing $m\ge D$. The [short collision transfer](two-harmonic-means-and-the-bias-of-one-extra-position.md#upper-bound-including-the-endpoint) supplies a nontorsion unit of degree $d\le\sqrt m$ and log measure $H$ preserving all binary equalities at width $W$. Thus $d\ln(6W)=o(k)$. Pass to a subsequence with $WH/(kh)\to\alpha$ in $[0,\infty]$.

For $`0<\alpha<\infty`$ the formula is

~~~math
 \boxed{\displaystyle
    \lim k^{-1}\ln\mathbb E_T e^{qkX_v(T)}
       =P_{\alpha,q}(v)
       =\max_\mu
          \left\{\ln\int G(y-v)\,d\mu(y)+qv-q\alpha\int y\,d\mu(y)\right\}.}
                                                                        \tag{4}
~~~

The maximum is over all probability measures on $[0,h]$. The formula also holds at zero, and at infinity with the measure restricted to $`\delta_0`$. The same formula at finite positive $\alpha$ holds directly for units of degree $d$ when $H\to0$, $WH/(kh)\to\alpha$ and $d\ln(6W)=o(k)$, with $k\to\infty$.

### Upper bound

We give the details needed to sum over all sizes in the [deterministic list proof](the-two-maximizers-at-the-critical-width.md#the-pressure-at-a-moving-width). For $`0<\alpha<\infty`$, a list $\mathcal F$ of $\exp(o(k))$ vectors in $[0,1]^W$ gives, simultaneously on all $A\subseteq T$,

~~~math
      \ln Y_A\ge |A|L+
          \min_{F\in\mathcal F}
              \left(\alpha kh\bar F-L\sum_{i\in A}F_i\right)-o(k),
              \qquad\bar F=W^{-1}\sum_i F_i ,                        \tag{4a}
~~~

except on a set of $T$ of probability $\exp(-\omega(k))$, meaning its $`k`$th root tends to zero.

Indeed draw $T$ uniformly and retain each element independently with probability $1/2$ to get $A$. Given its size $a$, $A$ is uniform. Its density relative to independent retention on $[0,W)$ with odds $H$ is at most

~~~math
                  (1+H)^W\left(\binom Wa H^a\right)^{-1}
                                \le \exp(O_\alpha(k))
~~~

since $a\le k$ and $WH\asymp k$. Thus every collection of probability at least $e^{-Ck}$ has conditional relative entropy $`O_{\alpha,C}(k)`$ against that retention law. This is the input needed by the [list extraction proof](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#a-list-that-works-simultaneously-on-the-inner-samples). Deletion, the short description inequality and selection of a deterministic list give (4a) on this distribution of $A$, with $`|A|L`$ in place of the fixed digit count and $WH\bar F$ in the population term. All costs are $`O_\alpha(k)`$, so the successive removal of a fixed fraction of each remaining collection is unchanged. Each subset has conditional probability $2^{-k}$ given $T$, proving the simultaneous claim.

Now take any independent inclusion probabilities $`p_i`$ on $T$. The entropy lower bound for a sum of exponentials and (4a) give

~~~math
  k^{-1}\ln Z_T(z)\ge -o(1)+
       \max_{0\le p_i\le1}\min_{F\in\mathop{\mathrm{conv}}\mathcal F}
       \left\{\alpha h\bar F+
          \left\langle S(p_i)+(2v-LF_i)p_i\right\rangle_T\right\},
~~~

where $S$ is binary entropy in nats and angle brackets denote the sample mean. The mean absolute error of replacing the selected sums by their expectations simultaneously on the list is $o(k)$ by Hoeffding. The expression is concave in the probabilities and affine in $F$. Interchange the extrema by compact convex minimax. Maximizing over $`p_i`$ gives $`\ln(1+e^{2v-LF_i})`$ in the sample mean.

Approximate the convex hull by a subexponential list as in the [inner averaging proof](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#taking-the-average-inside-the-logarithm). Averages of a slowly growing number of original vectors approximate any convex combination to mean absolute error $o(1)$ both on the population and on the given sample, by independent sampling of the vectors. The number of all such averages is $\exp(o(k))$. With $`y_i=hF_i`$ this yields

~~~math
       X_v(T)\le o(1)+
                  \max_y\{\langle g(y_i-v)\rangle_T+v-\alpha\bar y\}.
~~~

For each vector take independent population draws and condition on distinctness, costing at most $\exp(o(k))$ in probability since $k=o(W)$. Its log moment per site is bounded by the objective in (4) at its empirical law, up to $o(1)$. Sum over the list. The exceptional set is negligible since $`X_v`$ is bounded for fixed $v$.

### Lower bound and the extreme ratios

In fact **every** law in (4) can be used for the lower bound. Approximate it by a fixed finite mixture of atoms $`y_j`$ of proportions $`z_j`$. Partition the population into consecutive intervals of lengths $`z_jW+O(1)`$. On interval $`I_j`$ the count on $`A\cap I_j`$ is at most $`2^{|A\cap I_j|}`$ and at most $`\exp(H|I_j|+d\ln(6W))`$ by translation and the [embedding estimate](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). Interpolate with weight $`y_j/h`$ on the second bound and multiply over intervals. Writing $`y_i`$ for the value at each position gives

~~~math
            \ln Y_A\le L|A|-2\sum_{i\in A}y_i+\alpha k\bar y+o(k).
~~~

Summing over $A\subseteq T$ gives the reverse score bound for this vector. Under independent draws tilted proportionally to $`G(y_i-v)`$ the largest single position probability is $O(1/W)$, so distinctness still has probability at least $\exp(-O(k^2/W))$. The resulting lower moment bound is precisely the desired objective in the limit. Finite mixtures suffice by continuity.

At $\alpha=0$ all counts are $\exp(o(k))$ by the embedding bound, so $`Z_T(z)=(1+z)^k\exp(o(k))`$ uniformly, giving (4) with $`\mu=\delta_h`$. At $\alpha=\infty$, write $`Z_T(z)/(1+2z)^k`$ as the mean of $`Y_A/2^{|A|}`$ under independent retention with probability $2z/(1+2z)$ in $T$. The ratio lies between $`Y_T/2^k`$ and one, since an additional site at most doubles a count. The [above-critical proof](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#above-the-critical-rate) gives

~~~math
                   \ln\mathbb E_U(2^k/Y_T)^q=o(k).
~~~

Use its uniform subset argument at size $k$ in place of the half size. This proves the formula with $`\mu=\delta_0`$. Under uniform growth the same last bound applies directly at the prime by the signed relation count at that link. Thus the normalized log of $`B_q(z)`$ tends to $-q\ln(1+2z)$, strictly concave in $\ln z$.

If uniform growth fails, every fixed $\alpha>0$ can be realized on arbitrary sequences $D\to\infty$ and all sufficiently large bit lengths for each fixed $D$. Use [the attaining reductions](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#attaining-the-bound-if-growth-fails), rounding the powering exponent to target $DH\to\alpha h$ and taking the bit lengths large enough that the [short collision](two-harmonic-means-and-the-bias-of-one-extra-position.md#the-positive-obstruction-beyond-the-endpoint) holds. In particular the lower limits of the maxima may be tested at any such $\alpha$.

## The region of log-concavity

Put $`t_0=(\ln q)/2`$. Since

~~~math
         G''(t)=qG(t)(1-\tanh t)((q-1)-(q+1)\tanh t),
~~~

$G$ is concave for $`t\ge t_0`$. If $`v\le-t_0`$ then in (4) one can replace any $\mu$ by the point mass at its mean by Jensen. Consequently on that half-line

~~~math
            P_{\alpha,q}(v)
                  =q\max_{0\le y\le h}(g(y-v)+v-\alpha y).
~~~

The function being optimized is jointly concave in $y,v$. Interpolating two maximizing choices proves concavity of the maximum in $v$. The extreme ratio cases are also concave. This proves (1) by taking a violating diagonal if necessary, since $`v\le-t_0`$ is equivalent to $2qz\le1$.

## Just beyond the boundary

Fix $q>0$ and write

~~~math
    A=\frac{2q}{1+q},\qquad
    R(s)=\frac{G(t_0+s)}{G(t_0)},\qquad
    a=q\alpha,\qquad v=-t_0+d .
~~~

Here $d$ is a small nonnegative real increment, unrelated to any degree. Translate $y$ in (4) by putting $s=y-d$. After dropping terms affine in $d$ at fixed $a$ we have to study

~~~math
   H_a(d)=\max_{\mu}
          \left\{\ln\int R(s)\,d\mu-a\int s\,d\mu\right\},
         \qquad \mathop{\mathrm{supp}}\mu\subseteq[-d,h-d].             \tag{5}
~~~

The Taylor expansion and the exact logarithmic derivative are

~~~math
     R(s)=1+As-\frac{A^2}{3}s^3+O_q(s^4),\qquad
                 \frac{R(s)}{R'(s)}=\frac1A+\frac{e^{2s}-1}{2}.
~~~

The sign of $R''$ changes from positive to negative at zero.

### The contact point

For small positive $d$ let $w=w(d)>0$ solve

~~~math
             R(w)-R(-d)=(w+d)R'(w).
~~~

There is a unique such solution in $(0,h-d)$. The difference of the two sides increases strictly in positive $w$ and is negative at zero. For existence and the expansion, put $w=du$ and divide the difference by $d^3$. The result extends analytically to $d=0$ with value $A^2(2u^3+3u^2-1)/3$. Its root $1/2$ is simple. Hence $w$ is analytic near zero with $`w=d/2+O_q(d^2)`$.

The least concave majorant of $R$ is the chord from $-d$ to $w$, followed by $R$ itself. The tangent at $w$ dominates on the concave part and also on $[-d,0]$ by convexity there and the endpoint bounds. The chord is achieved by mixing its endpoints. Write

~~~math
     b_d=R'(w(d)),\qquad
     C_d=(e^{2w(d)}-1)/2-w(d)=d^2/4+O_q(d^3).
~~~

The line has equation $`b_d(1/A+C_d+s)`$. Use $`w(0)=C_0=0`$ and $`b_0=A`$. In particular $`C_d`$ is strictly increasing and convex for sufficiently small positive $d$.

By fixing the mean $s$ in (5), $`H_a(d)`$ is the maximum of the log of this majorant minus $as$. It has a unique maximizing mean $`s_a(d)`$ by strict concavity of the log of a positive, strictly increasing concave function. The derivative in $a$ is $`-s_a(d)`$ by compactness and uniqueness.

### Maximizing the second difference uniformly

Put $`D_a(d)=H_a(2d)-2H_a(d)+H_a(0)`$. For $`0<a\le A`$ let $x\ge0$ solve $R'(x)/R(x)=a$. Then

~~~math
             s_a(d)=\min\{h-d,\ x,\ 1/a-1/A-C_d\}.                   \tag{6}
~~~

Indeed the unconstrained optimum on the line occurs at the third entry, which is at least $-d$ for small $d$. This entry minus $x$ equals $`(e^{2x}-1)/2-x-C_d`$. Its sign is that of $x-w(d)$, giving the two cases for the optimizer on the chord and on the original graph. All entries in (6) are concave in $d$, hence so is their minimum. Consequently

~~~math
           \partial_a D_a(d)=2s_a(d)-s_a(0)-s_a(2d)\ge0
                    \qquad(0\lt a\le A).
~~~

For $a\ge A$ put $c=1/A-1/a\ge0$. The optimum is on the chord, possibly at the left endpoint, and

~~~math
   s_a(d)=-\min(d,c+C_d),\qquad
   \partial_a D_a(d)=\min(2d,c+C_{2d})-2\min(d,c+C_d).
~~~

If $`c\ge d-C_d`$ this derivative is nonpositive. Otherwise for sufficiently small $d$ it equals $`C_{2d}-2C_d-c`$. Hence the positive maximum is attained at

~~~math
             c_*=C_{2d}-2C_d=d^2/2+O_q(d^3),
          \qquad a_*=(1/A-c_*)^{-1}.
~~~

At this value the maximizing points at both positive increments are strictly inside their chords and $`H_{a_*}(0)=0`$. Using $`H_a(d)=\ln(b_d/a)-1+a(1/A+C_d)`$ on an interior chord gives the exact maximum

~~~math
      \max_{a\ge0}D_a(d)=
                 \ln\frac{a_* b_{2d}}{b_d^2}.                       \tag{7}
~~~

The case $a=0$ follows by continuity. For the infinite ratio the second difference is nonpositive by concavity.

### The cubic term and the inputs giving it

Integrating the derivative from $A$ to $`a_*`$ changes $`D_a(d)`$ by $`O_q(d^4)`$, since both the derivative and the interval length are $`O_q(d^2)`$ there. At $a=A$ the intercept of the chord is

~~~math
   b_d(1/A+C_d)=R(w)-wR'(w)=1+\frac{A^2 d^3}{12}+O_q(d^4).
~~~

Thus $`H_A(d)`$ is the log of this intercept plus $`AC_d-\ln(1+AC_d)=O_q(d^4)`$. It follows that

~~~math
        D_A(d)=\frac{A^2 d^3}2+O_q(d^4),\qquad
        \max_{a\ge0}D_a(d)=\frac{A^2 d^3}2+O_q(d^4).
~~~

In particular (7) is positive for sufficiently small $d>0$. In the original arguments take $d=(\ln r)/2$. The three values of $v$ then give exactly the stated geometric progression of arguments of $`B_q`$. The diagonal argument for (4) bounds the upper limits of the maximum positive log excess per site by (7). Under failure one realizes $`a_*/q`$ as the ratio $\alpha$ for the lower limits, so both iterated limits equal (7). Even the single ratio $\alpha=A/q=2/(1+q)$ suffices for the leading term. Dividing by $(r-1)^3$ gives $A^2/16=q^2/(4(1+q)^2)$.

Under uniform growth the strictly concave limiting log gives eventual strict log-concavity at each fixed triple in the iterated limits. This proves (3) and the equivalence of (2) to uniform growth, since $j^3\ln(1+1/(17j^3))\to1/17$.
