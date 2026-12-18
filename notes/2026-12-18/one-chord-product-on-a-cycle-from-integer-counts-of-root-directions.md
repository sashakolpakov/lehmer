# One chord product on a cycle from integer counts of root directions

A small positive log measure forces a large ratio of two explicit products of chord lengths. Both products use points on a single cycle. The data from the polynomial are **integer counts of directions**. The test uses neither root radii nor a continuous optimization over weights.

## Counts and products

Let $Q$ be the minimal polynomial of a nontorsion algebraic unit, $d=\deg Q$ and $0<H=\ln M(Q)\le1$. Fix any integer $p\ge3$, write $\zeta=e^{2\pi i/p}$ and put $m=\lfloor p/2\rfloor$. This works for any such $p$, in particular primes.

Construct the integer histogram $N$ on $C_p$ as follows. Measure angles in turns.

1. Round each root direction to the nearest multiple of $1/p^2$ on the circle, resolving ties in the increasing direction.
2. For a rounded point $(ap+r)/p^2$, $0\le r<p$, put mass $1-r/p$ at $a$ and $r/p$ at $a+1$ modulo $p$. Add these masses to get counts $v_a$.
3. In order from $0$ to $p-1$, round the cumulative counts down and take differences,
   $N_a=\lfloor\sum_{i\le a}v_i\rfloor-\lfloor\sum_{i<a}v_i\rfloor$.

Thus $N_a$ are nonnegative integers and sum to $d$. Only the first step uses the roots. For $a,b\in C_p$ let
~~~math
              D_{ab}=\begin{cases}
                   |\zeta^a-\zeta^b|&a\ne b,
                   \\ 1/p&a=b .
                    \end{cases}
~~~
For any $S\subset C_p$ of cardinality $m$ form the positive real algebraic number
~~~math
           P(N,S)=
       \frac{\displaystyle\prod_{a,b\in S}D_{ab}^{\,d}}
            {\displaystyle\prod_{a\in C_p,\,b\in S}
                                           D_{ab}^{\,2mN_a}} .           \tag{1}
~~~
Both products count ordered pairs, including the diagonal.

**Theorem.** There are absolute $c>0$ and $B>0$ such that for every sufficiently small $H>0$ and **every** $p\ge\max(3,Bd H^{1/3})$ there exists an $m$-element subset with
~~~math
                 \boxed{\displaystyle
                 \ln P(N,S)\ge c m^2 H^{-1/3}.}                        \tag{2}
~~~
In particular, for $d\le p\le2d$, some set has $\ln P(N,S)/(dm)\gg H^{-1/3}$. It would suffice to prove that, for every sufficiently large degree and every such $Q$, one can choose just **one** integer $p$ in this range on which
~~~math
                      P(N,S)\le C^{dm}\qquad (|S|=m)                   \tag{3}
~~~
with a fixed constant $C$. Indeed (2) would then bound $H$ away from zero in large degrees. In bounded degree only finitely many minimal polynomials have $H\le1$ by expanding the product over roots. The bound (3) remains open.

### Just one cycle of size twice the degree

Set $p=2d$, $m=d$, and take the positive $d$-th root of (1). Then **some** $d$-element subset of $C_{2d}$ satisfies
~~~math
 \boxed{\displaystyle
  \frac{\prod_{a,b\in S} D_{ab}}
       {\prod_{a\in C_{2d},\,b\in S} D_{ab}^{\,2N_a}}
                    \ge \exp(c d H^{-1/3}) .}                          \tag{3a}
~~~
Here and below the lower bound presupposes $H$ sufficiently small. It suffices to bound the ratio on the left by $C^d$ for all such subsets of this one cycle. The normalization at the diagonal has the useful property $\prod_{a\in C_p}D_{ab}=1$ for every $b$, by differentiating $T^p-1$ at $\zeta^b$.

### Summing all subsets in a single determinant

There is no need to check the $\binom{2d}d$ sets individually. At $p=2d$ put
~~~math
       w_b=\prod_{a\in C_p}D_{ab}^{-2N_a},\qquad
       X_{bj}=\zeta^{bj}/\sqrt p\quad (b\in C_p,\ 0\le j\lt d).
~~~
Then the sum of all the ratios on the left of (3a) is
~~~math
       Z=\det(X^*\mathop{\mathrm{diag}}(w_b)X)
          =\det(X^*\mathop{\mathrm{diag}}(w_b^{-1})X).                   \tag{3b}
~~~
Indeed the squared modulus of the minor on $S$ is $p^{-d}$ times the squared Vandermonde product, precisely $\prod_{a,b\in S}D_{ab}$. Apply Cauchy–Binet. Since every row product of $D$ is one, $\prod_b w_b=1$. The internal products of $S$ and its complement coincide, both being the reciprocal of the cross product. Pairing complementary sets proves the second identity.

In particular, replacing the maximum in (3a) by $Z$ costs at most $d\ln4$ on the log scale, and $Z\ge1$ by pairing the two weights and using $`X^*X=I`$. A uniform upper bound on $Z^{1/d}$ in this class would suffice. The forcing inequality is $\ln Z/d\gg H^{-1/3}$ for small positive $H$.

## Comparison with a determinant at width proportional to the degree

Take the absolute integer $A\ge4$ from the [angular cutoff theorem](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test). Put $k=Ad$, $K=\lfloor(p-1)/2\rfloor$ and define
~~~math
 J(N,S)=\frac{d}{2m^2}\ln P(N,S),\qquad
 J_*=\max(0,\max_{|S|=m}J(N,S)),\qquad
 R=d+d^2/p .
~~~
For the determinant excess $E_Q(k)$ of the [angular cutoff theorem](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test) we prove
~~~math
                         J_*+R\asymp E_Q(Ad)+R .                        \tag{4}
~~~
The constants are absolute. At $p$ comparable to $d$ the additive cost is only of order $d$.

Use the [subset rounding argument (12)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-test-on-subsets-of-prescribed-size) with one change to the cardinality. For $m=\lfloor p/2\rfloor$ we have $2d\le b'=pd/m\le3d$. Thus $b'\le k+d$, and for an optimizer $y$ at $k,K$ the rescaling
~~~math
            y'=d+\gamma(y-d),\qquad \gamma=(b'-d)/(Ad)\ge1/A
~~~
retains at least $1/A$ of the objective by concavity. Now $0\le y'\le b'$ and $\sum y'(a)/b'=m$. The identical rounding and Parseval argument gives error $O(d^2/p)$, because the prefix errors have magnitude at most $b'\le3d$. Hence the maximum over these half-sized sets, clipped below at zero, lies between $\mathcal C(k,K)/A-O(d^2/p)$ and $\mathcal C(k,K)$.

Write $U_a=(d/m)1_S(a)$ and
~~~math
   W_\beta(t)=\sum_{l=1}^K
            \left(1-\frac l{K+1}\right)^\beta
                       \frac{\cos(2\pi lt)}{l}\qquad (\beta=1,2).
~~~
Let $\mu$ be the folded angular measure of the roots. Each root contributes Poisson probability measure at its reflected point in the closed disk, with a point mass at boundary points. The objective in that subset test is exactly
~~~math
  \sum_b U_b\int W_1(t-b/p)\,d\mu(t)
       -\frac12\sum_{a,b}U_a U_b W_2((a-b)/p).                        \tag{5}
~~~
This follows by expanding the Fourier coefficients. We prove uniformly in $S$ that (5) equals $J(N,S)+O(R)$. Equation (2) of the linked note and the preceding rounding comparison then give (4) with $n=k$, since $kd/(K+1)\ll d^2/p$.

For small $H$ the [lower estimate (10)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-necessary-signal-below-the-degree) and the upper bound on its quadratic maximum give $E_Q(Ad)\gg dH^{-1/3}$. In (4) take $B$ sufficiently large and then $H$ sufficiently small to absorb $R$ whenever $p\ge Bd H^{1/3}$. Thus $`J_*\gg d H^{-1/3}`$, proving (2).
## Discarding the radii

Let $F_K$ be the Fejér kernel of mass one. For a root at angle $t$, let $s=|\ln|\alpha||$. Its contribution to the integral in (5) is the Poisson smoothing of $W_1$ at time $s$, evaluated at $t-b/p$. Call the Poisson semigroup $P_s$ with multipliers $e^{-s|l|}$. Then
~~~math
                  \partial_s P_s W_1=(1-P_s F_K)/2 .
~~~
Since the kernel on the right after $P_s$ is nonnegative with exact grid mean one at every translate, the grid mean of the absolute derivative is at most one. Integrate from zero to $s$ and use $\max U_b=d/m\le3d/p$. Summing over the roots costs at most
~~~math
                         3d\sum_\alpha |\ln|\alpha||=6dH.
~~~
The identity uses the unit constant term. This is $O(d)$ under the height restriction.

## Turning the angles into integer counts

First $`\|W_1'\|_\infty\ll K`$, so the first rounding step changes the weighted sum for one root by $O(dK/p^2)=O(d/p)$. For linear interpolation we use
~~~math
                         \|W_1''\|_1\ll K .                            \tag{6}
~~~
Indeed, apart from an absolute constant its Fourier coefficients are $|l|(1-|l|/(K+1))_+$. Their absolute sum is $O(K^2)$ and the sum of absolute second differences is $O(1)$ by the piecewise quadratic formula. Multiplying the Fourier series by $|1-e^{2\pi it}|^2$ thus bounds the second derivative by $O(\min(K^2,\mathop{\rm dist}(t,\mathbb Z)^{-2}))$ before integration.

On a cell of length $1/p$, the error of linear interpolation of a function is bounded by $1/p$ times the integral of the absolute second derivative on the cell. This follows by comparing its derivative with the mean derivative. The $p$ translates of the cell in step 2 tile the circle. Thus the sum of the absolute interpolation errors over $b$ is $O(K/p)=O(1)$ per root by (6). Multiplication by $\max U_b$ and summation over roots gives $O(d^2/p)$.

For step 3 let $e_a=N_a-v_a$. Its prefix sums $L_a=\sum_{i<a}e_i$ are bounded by one in absolute value, with $L_p=L_0=0$. With the unnormalized transform $E_l=\sum_a e_a e^{-2\pi i la/p}$,
~~~math
                \sum_{l=1}^K |E_l|^2/l^2\le 4\pi^2 .
~~~
Indeed the transform of $L$ is multiplied by $e^{2\pi i l/p}-1$ to get $E_l$. Apply Parseval and $\sum_a |L_a|^2\le p$. Also the unnormalized transform of $U$ has sum of squares $p\sum U_a^2=pd^2/m\le3d^2$. Cauchy–Schwarz in the Fourier expansion of $W_1$ bounds the resulting error by $O(d)$.

## Passing to actual chord lengths

For $\beta=1,2$ we have the uniform row estimate
~~~math
             \sum_{a\in C_p}|W_\beta(a/p)+\ln D_{a0}|\ll1.             \tag{7}
~~~
The difference $W_2-W_1=-(F_K-1)/(2(K+1))$ already has this bound by positivity and grid averaging. At zero $W_1(0)=\ln p+O(1)$. For nonzero $t$ modulo one use the Fourier expansion of $-\ln|1-e^{2\pi i t}|$. The cosine coefficients of its difference from $W_1$ are
~~~math
                     c_l=\min(1/(K+1),1/l),\qquad l\ge1 .
~~~
Extend evenly to the integers with $c_0=1/(K+1)$. The absolute sum of the second differences is $O(1/K^2)$, by the jump in first differences at $K+1$ followed by the monotone decay of those differences in magnitude. The two-sided series converges away from zero by summation by parts. Multiply it by $|1-e^{2\pi it}|^2$ and remove the constant term to bound the cosine series by
~~~math
        O\left(1/K+1/(K^2\mathop{\rm dist}(t,\mathbb Z)^2)\right).
~~~
Summing over $t=a/p$ off zero proves (7).

The linear term now has masses $N$ and $U$ and the quadratic term has $U$ on both sides. In each case the first mass totals $d$ and the largest entry of the second is at most $3d/p$. Thus (7) costs $O(d^2/p)$ in (5). Replacing both kernels by $-\ln D_{ab}$ gives precisely $J(N,S)$, which proves (4) and the theorem.
