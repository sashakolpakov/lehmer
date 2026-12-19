# A Tauberian converse at one Abel parameter

A single value of the generating function detects the total absolute error in the match profile, after normalizing the length by the one-step loss. We use the constant term at infinite time as a separate restriction. The main point is to control cancellation. A contribution at short lengths has a definite sign and bounds the possible losses at greater lengths.

## A statement in terms of subset counts

Use the [integer counts](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question) in the field of an odd prime $p$ of bit length $n$, with $y$ of order at least $n$. Put $J(0)=1$ and

~~~math
  \begin{gathered}
      D=1-L(1)/L(0),\qquad h=\pi D^2/4,\qquad
      b=\frac{\sum_a L(a)}{p L(0)},
      \\ \mathcal A(t)=t\sum_{j\ge0}(1-t)^j J(j),\qquad
      G(v)=2\Phi(-\sqrt v),\qquad
      F(s)=1-\frac1{\sqrt{1+2s}} .
  \end{gathered}
~~~

Here $\Phi$ is the standard normal distribution function. The value $\mathcal A(t)$ is a [finite geometric series calculation](the-abel-average-of-integer-matches-and-the-one-third-power.md#finite-summation-and-the-two-directions-of-comparison) for $0<t<1$. Also $b=\mathcal A(0+)$.

**Theorem.** Suppose

~~~math
              D\longrightarrow0,\qquad pb\le n^{\lceil\log_2 n\rceil}. \tag{1}
~~~

For any fixed $s\ge10^5$ take a single parameter $t$ with $t/h\to s$. Write

~~~math
              E=h\sum_{j\ge1}|J(j)-b-G(jh)|.
~~~

There are constants $c_s,C_s>0$ depending only on $s$ such that

~~~math
            \boxed{\displaystyle
         c_s E-o(1)\le \mathcal A(t)-F(s)\le C_s E+o(1).}              \tag{2}
~~~

The same bounds hold with $E$ replaced by the finite quantity

~~~math
      h\sum_{j=1}^{\lfloor p/n^{\lceil\log_2 n\rceil}\rfloor}
                       |J(j)-T_k(j)|,\qquad
      k=\left\lfloor1/h+1/2\right\rfloor,                            \tag{3}
~~~

where $T_k$ is the [binomial target](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question), zero beyond $2k^3$. For a rational choice take $t=10^5 D^2$, giving $s=4\cdot10^5/\pi$. The cutoff on $s$ is just a sufficient value from the estimates below.

The upper inequality is Abelian. Summing the comparison curve gives $F(s)+o(1)$ by the integral of $s e^{-sv}G(v)$, and each weight is at most $t$. The lower inequality is Tauberian. It shows that even the one-sided condition $\mathcal A(t)\le F(s)+o(1)$ forces $E\to0$, and hence the correct profile at every fixed positive multiple of $1/h$ by monotonicity. When $t=sh$ the errors are bounded by a fixed positive power of $h$. The [angular interpretation](#a-power-error-and-the-angular-interpretation) identifies the quantity measured by the Abel excess with a probability for two expanding conjugates.

## Obtaining the lift without profile assumptions

Write $N=n+1$ and $U=1+\ln(pb)\ll(\ln n)^2$. We have $D>0$ since at an endpoint the omitted law is a point mass. Thus $n\to\infty$. We first show $h\gg(\ln n)^{-3}$. The [endpoint lift (14)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#a-lifting-unit-from-the-endpoint-norms) gives a nontorsion unit of degree $O(N)$ and positive log measure $O(h)$. Apply the [degree lower bound for log measure](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length), using the fixed gap in bounded degrees.

The [short block proof](the-low-degree-lift-for-a-long-binomial-comparison.md#a-short-block-controls-the-degree) applies directly with $k$ as in (3). Indeed $D^2\asymp1/k$ by definition, $k=O((\ln n)^3)$, and $U\ll(\ln n)^2$. These are the only inputs there for the estimate $\ln |B_i(y)|\ll U+i/k$ through $N/8$ and the extraction at length $\lceil k U\rceil$. Hence $y$ admits a reciprocal unit lift $\alpha$ of degree $d\ll U$ and log measure $0<H\ll h$. The norm argument there identifies all required comparisons through $n$. The [one-bit bound](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-finite-inequality) and the embedding box count give

~~~math
    h\ll N^{-1}\ln |B_N(y)|\le H+d\ln(10N)/N .
~~~

Thus $H\asymp h$ and the log return cost per digit is at most $H+o(H^4)$. The [exact profile (1)–(2)](the-exact-match-profile-through-logarithmically-many-decay-times.md#statement-for-the-finite-counts) gives $D\sim 2\sqrt{H/\pi}$ and hence $H/h\to1$. We can use $H$ in place of $h$ in the comparison curve since by monotonicity

~~~math
               H\sum_{j\ge1}|G(jH)-G(jh)|=o(1)
~~~

by subtracting the two Riemann sums.

### Uniform control after the bit length

The [lifted match estimate (4)](the-entire-match-series-in-one-prime-field.md#an-absolute-exponential-bound-through-the-bit-length) gives $0\le J(j)-b\le J(j)\le e^{-cHj}$ for $1\le j\le n$. We check that the [contraction beyond the word](the-entire-match-series-in-one-prime-field.md#a-contraction-beyond-the-original-word) still works with the changing lift.

Write $P$ for the minimal polynomial. Its coefficient one-norm is at most $2^d e^H$. Take $\eta=2^{-d-3}$. If successive centered representatives of a nonzero frequency multiplied by powers of $y$ all have magnitude below $\eta p$, all fitting recurrences for $P$ hold over the integers. Let $V_i$ be the vector of $d$ consecutive representatives starting at $i$. Take a root $\lambda$ of largest modulus, so $\ln|\lambda|\ge H/d$. The coefficient row $w$ in ascending order of $P(X)/(X-\lambda)$ satisfies $w V_{i+1}=\lambda w V_i$ by the recurrence. It has algebraic integer coefficients of one-norm at most $2^d e^H$ under every embedding. Its conjugate rows span by evaluation at the roots of $P$, so $wV_0\ne0$. Taking norms yields

~~~math
            (p 2^d e^H)^{1-d}\le |w V_0|,\qquad
                  |\lambda|^i |w V_0|\le p2^d e^H .
~~~

Thus $i\ll nd^2/H$. Every block of $\lceil Cnd^2/H\rceil$ frequencies with sufficiently large $C$ contracts the nonconstant Fourier products by a factor at most $\cos^2(\pi\eta)$. Summing in blocks gives

~~~math
        \sum_{j\ge n}(J(j)-b)\ll(nd^2/H)\,4^d e^{-cHn}=o(1).
~~~

Consequently $E$ is bounded. To pass to (3), restoring $b$ up to its cutoff costs at most $h$ by (1), and the tails beyond the cutoff are negligible. The [binomial comparison (2)](an-integer-test-against-one-row-of-pascals-triangle.md#from-the-binomial-row-to-the-normal-tail) costs $O(h)$ and replacing $1/k$ by $h$ costs $o(1)$ by the same Riemann sum argument.

## One nonnegative quantity controls every length

Let $A$ denote the contraction in the exact profile and let $r_i(j)$ be the negative logs of the singular values of $A^j$. They are nonnegative and sum to $v=jH$. Use the squared Hilbert–Schmidt norm

~~~math
       V_j=\|I-A^j(A^*)^j\|_{\rm HS}^2
           =\sum_i(1-e^{-2r_i(j)})^2,\qquad
       l=\lfloor1/H\rfloor,\qquad W=V_l .
~~~

In particular $W\le2$. Writing $`B_j=I-A^j(A^*)^j`$ gives $`B_{a+b}=B_a+A^a B_b(A^*)^a`$. Thus $V_j$ is nondecreasing and $\sqrt{V_j}$ subadditive. For small $H$ this gives

~~~math
       V_j\le(1+2v)^2W,\qquad V_j\ge\frac{v^2}{(1+v)^2} W .          \tag{4}
~~~

Indeed use $\lceil j/l\rceil$ pieces for the upper bound and $\lceil l/j\rceil$ for the lower. For $j\le l$ we also have

~~~math
                            V_j\ll v W .                             \tag{5}
~~~

Split $B_l$ into $\lfloor l/j\rfloor$ full blocks and a remainder. The cross terms in the squared norm are nonnegative by positive semidefiniteness. Each full block $`A^a B_j(A^*)^a`$ has norm at least $e^{-2} \sqrt{V_j}$ since the least singular value of $A^a$ is at least $e^{-aH}\ge e^{-1}$.

For a given $j$ omit it from $r_i(j)$ and use the [Gaussian representation (7)](the-low-degree-lift-for-a-long-binomial-comparison.md#reading-the-scale-back-from-the-profile). With $Z$ standard real Gaussian and $K$ the sum of the two positive semidefinite matrices with eigenvalues $e^{2r_i}-1$ and $1-e^{-2r_i}$ up to zeros, put

~~~math
   X=Z^*KZ/4,\quad \mu=\mathbb EX=\tfrac12\sum_i\sinh(2r_i),\quad
   \sigma^2=\mathop{\mathrm{tr}}(K^2)/8,\qquad
   \Delta_j=\mathbb E G(X)-G(v).
~~~

We have $\sigma^2=\mathop{\mathrm{Var}}X$, $\mathbb E(X-\mu)^4\le15\sigma^4$ by diagonalization, and

~~~math
 \begin{aligned}
    \sigma^2&\ge \tfrac12\sum_i r_i^2,\qquad
      0\le\mu-v\le v e^{2v}\sum_i r_i^2,
       \\ 4 e^{-4v}\sum_i r_i^2&\le V_j\le4\sum_i r_i^2 .
 \end{aligned}                                                        \tag{6}
~~~

Use the trace square of the first summand alone for the variance and Taylor's theorem for the mean. The determinant bound in the same representation gives $\mathbb E e^{-X/2}\le e^{-v/\sqrt5}$.

Uniformly on every fixed bounded interval of $v$, we have $J(j)=\mathbb E G(X)+o(1)$. Both the centered matches and the Gaussian quantities have summable exponential tails on the scale $1/H$, by the preceding section and $G(X)\le e^{-X/2}$. Consequently

~~~math
 \begin{aligned}
            E &= H\sum_{j\ge1} |\Delta_j|+o(1),
            \\ \mathcal A(t)-F(s)&=sH\sum_{j\ge1}e^{-sv}\Delta_j+o(1).
 \end{aligned}                                                        \tag{7}
~~~

For the second line the ratio $t/H$ tends to $s$, so the weights divided by $H$ converge uniformly to $s e^{-sv}$ on bounded intervals. In each line one first truncates to $v\le R$, lets $H$ decrease to zero and then takes $R\to\infty$.

## The short lengths dominate possible cancellation

We claim that

~~~math
 \begin{aligned}
         \Delta_j&\ge 10^{-6}v^{-3/2} V_j &&(0\lt v\le10^{-3}),
         \\ \Delta_j&\ge -e^{11v}W &&(v>0).
 \end{aligned}                                                        \tag{8}
~~~

For the second line use Jensen and $G'(z)=-e^{-z/2}/\sqrt{2\pi z}$. Equations (4) and (6) give

~~~math
        \Delta_j\ge G(\mu)-G(v)\ge-\sqrt v\,e^{6v} V_j/4
                                             \ge -e^{11v}W .
~~~

At small $v$ we retain a positive remainder. We have $\mu\le2v$ and by Markov and Cauchy–Schwarz,

~~~math
        \mathbb E[(X-\mu)^2\mathbf1_{X>128v}]
                         \le\sqrt{30/128}\,\sigma^2\le\sigma^2/2 .
~~~

The tangent remainder of $G$ at $\mu$ is nonnegative on the whole half-line. On $0<z\le128v$ the second derivative satisfies

~~~math
      G''(z)=\frac{(1+z)e^{-z/2}}{2\sqrt{2\pi}z^{3/2}}
                                    \ge \frac{1}{15000\,v^{3/2}} .
~~~

Hence $`\mathbb E G(X)-G(\mu)\ge \sigma^2/(60000\,v^{3/2})`$. The decrease $G(v)-G(\mu)$ is at most $\sqrt v \sum_i r_i^2$ by (6). Since $v^2\le10^{-6}$, the first line of (8) follows.

On $1/s\le v\le2/s$ equations (4) and (8) give $\Delta_j\ge 10^{-6}W/(4\sqrt s)$. The Abel weight $sH e^{-sv}$ on these indices sums to $e^{-1}-e^{-2}+o(1)$. All other terms through $10^{-3}$ have the same sign. By (8) the total negative contribution in the rest of the series has magnitude at most

~~~math
         \left(\frac{s}{s-11}e^{-(s-11)/1000}+o(1)\right)W
                    \le (2e^{-s/2000}+o(1))W .
~~~

For $s\ge10^5$ this proves

~~~math
                 \mathcal A(t)-F(s)\ge10^{-8} W/\sqrt s-o(1).        \tag{9}
~~~

## Summing the absolute errors

We finish by proving

~~~math
                       H\sum_{j\ge1}|\Delta_j|\ll W .                \tag{10}
~~~

For $v\le1$ we have $\sigma^2\ll V_j$ by the two eigenvalue lists and the triangle inequality for the Hilbert–Schmidt norm. The tangent remainder at $\mu$ evaluated at any $x\ge0$ is at most $C v^{-3/2}(x-\mu)^2$. Indeed for $x\ge\mu/2$ use the second derivative. Below $\mu/2$ bound the remainder by $1-G(\mu)\ll\sqrt\mu$ and use $|x-\mu|\ge\mu/2$. It follows by (5)–(6) that

~~~math
                   |\Delta_j|\ll v^{-3/2} V_j\ll v^{-1/2} W .
~~~

For $v\ge1$ we show $|\Delta_j|\ll e^{-cv} V_j$ with some absolute $c>0$. If $V_j\ge1/16$ this follows from the exponential bounds on both terms. Otherwise each $r_i$ is below $1/4$, so $\sigma^2\ll V_j$ and $\mu-v\ll V_j$ by the scalar Taylor bounds. Hence $G(v)-G(\mu)\ll e^{-v/2}V_j$. At $x\ge\mu/2$ the tangent remainder at $\mu$ is at most $C e^{-v/4}(x-\mu)^2$. At $x<\mu/2$ it is at most $G(x)\le e^{-x/2}\le4(x-\mu)^2 e^{-x/2}$. Now

~~~math
       \mathbb E[(X-\mu)^2e^{-X/2}]
            \le \sqrt{15}\,\sigma^2(\mathbb E e^{-X})^{1/2}
            \le \sqrt{15}\,\sigma^2 e^{-v/(2\sqrt5)} .
~~~

This proves the asserted exponential estimate. Summing it with (4) for $v\ge1$ and the integrable small-$`v`$ estimate gives (10). Combining (7), (9) and (10) proves (2). It also gives

~~~math
       \mathcal A(t)\to F(s)\quad\Longleftrightarrow\quad
                    W\to0\quad\Longleftrightarrow\quad E\to0 .
~~~

Thus the one Abel value controls the squared singular value deficits of the contraction over a full decay time.

## A power error and the angular interpretation

For $t=sh$ with $s$ fixed as above, the errors $o(1)$ in (2) may be replaced by $O_s(h^\eta)$ for an absolute $\eta>0$. Indeed the [additive error in the exact profile](the-exact-match-profile-through-logarithmically-many-decay-times.md#two-gaussian-replacements) is bounded by a fixed positive power of $H$ through $v\le c_0\ln(1/H)$ for a sufficiently small absolute $c_0>0$. The tails at this cutoff contribute another power by the exponential bounds. The same profile gives $h/H=1+O(H^{1/8})$. Changing the mesh in the normal sum costs $O(H^{1/8})$ by monotonicity. Replacing $t(1-t)^j$ by $sH e^{-sHj}$ costs $O_s(H^{1/8})$ in total since the exponential rates differ by $O_s(H^{1+1/8})$ and $\sum_{j\ge0} j e^{-c_s Hj}\ll_s H^{-2}$. The Riemann sum of the decreasing comparison function costs $O_s(H)$. In (9) the comparison weights on the two fixed ranges also have Riemann errors $O_s(H)$. This proves the power error for (2), (3) and (7).

There is an arithmetic interpretation. Select an expanding conjugate $\lambda$ of the lift with probability $a_\lambda/H$, where $a_\lambda=\ln|\lambda|$. Let $P_h$ be the probability that **two independent choices** have angular distance at most $h$, in radians. Then

~~~math
                       \boxed{W\asymp P_h .}                         \tag{11}
~~~

Consequently (2) also holds with $P_h$ in place of $E$, including the power error when $t=sh$. Indeed (9) and (10) bound the Abel excess below and above by multiples of $W$ up to the stated errors.

To verify (11), fix a small absolute $a>0$ and take $j=\lfloor a/H\rfloor$. Let $B$ be the Blaschke product with constant term $e^{-H}$ and zeros reciprocal to the expanding conjugates. Set $U_j=B(S_j)$ for the upper shift. By the [triangular identity (18)](the-exact-match-profile-through-logarithmically-many-decay-times.md#the-exact-threshold-when-each-singular-value-stays-near-one), $`I-U_j^*U_j`$ has eigenvalues $1-e^{-2r_i}$ up to zeros. Thus $U_j$ is a contraction and

~~~math
   \tfrac14 V_j\le\|I-U_j\|_{\rm HS}^2
     =2j(1-e^{-H})-\sum_i(1-e^{-2r_i})
     \le 2\sum_i r_i^2\ll V_j .
~~~

The first inequality factors the defect as $`(I-U_j^*)+U_j^*(I-U_j)`$. Since $\sum r_i=jH\le a$, we have $`\|I-U_j\|_{\rm HS}\le\sqrt2 a`$. For $D_j=-\log U_j$ the log and exponential series give $`\|D_j\|_{\rm HS}\asymp\sqrt{V_j}`$.

Put $\mu_d=H^{-1}\sum_\lambda a_\lambda e^{-\mathrm i d\arg\lambda}$. As in the [angular expansion](a-single-squaring-for-two-binomial-comparisons.md#testing-the-angular-moments), the diagonal of $D_j$ is $H$, and each superdiagonal $d>0$ has entry

~~~math
       2\sum_\lambda a_\lambda e^{-\mathrm i d\arg\lambda}
                \frac{\sinh(d a_\lambda)}{d a_\lambda}
                        =2H\mu_d+O(H V_j).
~~~

Indeed $`j a_\lambda\le\ln\|A^{-j}\|=\max r_i\ll\sqrt{V_j}`$. By triangularity $`\|D_j+D_j^*\|_{\rm HS}\asymp\|D_j\|_{\rm HS}`$. The error in replacing $`D_j+D_j^*`$ by $2H(\mu_{t-r})_{0\le r,t<j}$ is $O(jH V_j)$ in Hilbert–Schmidt norm and is absorbed by taking $a$ small. The squared norm of the replacement equals

~~~math
            4H^2\,\mathbb E\left|
                  \sum_{r=0}^{j-1}e^{\mathrm i r\Theta}
                             \right|^2 ,
~~~

where $\Theta$ is the difference between the two angles. For $|\Theta|\le h$ modulo $2\pi$ the squared sum is at least a constant times $j^2$ since $jh\le2a$. For the upper bound divide the circle into equal intervals of length between $h/2$ and $h$ with masses $p_i$. For cyclic index distance $d$ between the intervals, the squared sum is bounded by $C_a j^2/(1+d^2)$ by geometric summation. Each index offset contributes probability at most $\sum_i p_i^2\le P_h$ by Cauchy–Schwarz. Summing over offsets gives the upper bound $O_a(j^2 P_h)$. Since $jH\asymp a$ and $V_j\asymp_a W$ by (4), this proves (11).

## What remains to prove

For example, fix $t=10^5D^2$ and $s=4\cdot10^5/\pi$. Uniform exponential growth is equivalent to the existence of constants $\epsilon>0$ and $0<\delta<10^{-3}$ such that at every sufficiently large prime and every eligible multiplier,

~~~math
      0\lt D<\delta,\qquad pb\le n^{\lceil\log_2 n\rceil}
         \quad\Longrightarrow\quad
           \mathcal A(t)-F(s)\ge\epsilon .
~~~

Under growth the one-bit comparison bounds $D$ away from zero, so the cutoff can be chosen below this bound.

If growth fails, the [whole series construction](the-entire-match-series-in-one-prime-field.md#a-finite-test-for-the-infinite-sum) for each large integer $k$ uses a lift of log measure $H=1/k+O(k^{-2})$ at arbitrarily large primes. Take $n$ sufficiently large at each $k$ that (1) holds, the log return cost per digit is at most $H+H^4$, and the norm comparisons apply. The exact profile gives $h/H\to1$. The absolute centered discrepancy against $T_k$ is bounded by an absolute constant. The normal comparison and a change of mesh then give $E\to0$, so $\mathcal A(t)\to F(s)$ as well. No positive margin has been established. The gain in (2) is that any sequence meeting this Abel threshold with $D\to0$ under (1) must reproduce the **entire** centered curve in normalized absolute error.
