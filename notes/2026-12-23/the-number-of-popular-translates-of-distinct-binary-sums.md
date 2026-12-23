# The number of popular translates of distinct binary sums

Given a finite nonempty set $A$ in an abelian group and an integer $r\ge2$, put $`u_1=0`$ and

~~~math
  P_A(u_2,\ldots,u_r)=\frac{1}{|A|}
             \left|\bigcap_{i=1}^r(A+u_i)\right|.
~~~

We determine the exponential size of **every fixed positive level** on the logarithmic scale in the small-rate regime below. We then use just the entry at rank $`|A|^{r-1}`$ in the nonincreasing list of these numbers to give a finite test for the uniform growth problem.

For $r=2$ and the support $A$ of binary subset sums, the list is also the list of numbers of representations of each sum as $a+b$, divided by $`|A|`$. Indeed $A$ is symmetric about half the total reading, in the sense that subtracting any member from the total gives another member. Each ordered pair in $A^2$ is counted once, including $a=b$. Multiplicities of the original binary words play no role.

## The profile

Let $\theta$ be a nontorsion algebraic unit of degree $d$ and $H=\ln M(\theta)$. Take $`A_n`$ to be the binary sums on the first $n$ powers starting at exponent zero. We can also work at any reduction to an $n$-bit prime. For $a>0$ put

~~~math
   B_{n,r}(a)=\frac{1}{|A_n|^{r-1}}
                 \#\{u:P_{A_n}(u)\ge e^{-ad}\}.
~~~

Along any sequence with $d\to\infty$ and $H\ln d\to0$ we have

~~~math
 \boxed{\displaystyle
  \frac{1}{d}\ln B_{n,r}(a)\ \longrightarrow
    \ b_r(a):=\frac12\ln r+\frac{r-1}{2}
                  \ln\!\left(\frac{r(1-e^{-2a})}{r-1}\right).}       \tag{1}
~~~

Throughout, take the lower or upper limit in width $n$ first at fixed unit, then the limit along the sequence of units. The prime version uses available reductions at increasing widths. In fact for fixed $\theta$ with $H\le10^{-5}$ and large $n$, the norm bound $`(2n)^d e^{nH}<p`$ preserves all equalities and inequalities of differences. Every tuple with positive intersection uses differences of elements of $`A_n`$ as shifts.

### The moment calculation

For fixed $t>0$ let $`I_{n,r}(t)=|A_n|^{1-r}\sum_u P_{A_n}(u)^t`$. The [linear image formula](moments-of-fixed-linear-images-of-distinct-binary-sums.md) gives

~~~math
 \lim_{d\to\infty}\lim_{n\to\infty}\frac{\ln I_{n,r}(t)}d
   =\psi_r(t):=\frac12\left(r\ln r+t\ln t-(r+t-1)\ln(r+t-1)\right).
                                                                        \tag{2}
~~~

Here the matrix $D$ takes $r$ inputs to the $r-1$ differences of the first input with the others. It maps the integer lattice onto the integer lattice. The output probabilities for independent uniform inputs are $`|A_n|^{1-r}P_{A_n}(u)`$.

For clarity the maximized expression, before the factor $1/2$, is

~~~math
     t\ln\det\Gamma+(1-t)\ln\det(D\Gamma D^{\mathsf T}),
            \qquad \Gamma\succ0,\quad \Gamma_{ii}\le1 .
~~~

It is concave and increasing in positive semidefinite order. Indeed it is $\ln\det(D\Gamma D^{\mathsf T})$ plus $t$ times the log of the conditional variance of the first coordinate after linear prediction by the differences. That variance is the infimum, over predictors, of the residual quadratic form in $\Gamma$. Using differences and the first coordinate gives a change of determinant of modulus one. Permuting the inputs induces a unimodular change of the difference coordinates. Thus we can fill the diagonal to one and average over permutations. For common off-diagonal entry $\rho$ the two determinants are $(1+(r-1)\rho)(1-\rho)^{r-1}$ and $r(1-\rho)^{r-1}$. The maximum occurs at $\rho=(t-1)/(r+t-1)$, giving (2).

### From moments to counts

Write $`X=-d^{-1}\ln P_{A_n}(u)`$ on positive entries and tilt their counting measure to a probability by weights $`P_{A_n}(u)^t`$. Under this law $X$ concentrates exponentially at

~~~math
            a(t)=-\psi_r'(t)=\tfrac12\ln(1+(r-1)/t).
~~~

Indeed the probability of $X\ge a(t)+\delta$ is at most
$`e^{-sd(a(t)+\delta)}I_{n,r}(t-s)/I_{n,r}(t)`$ for $`0<s<t`$. Its upper logarithmic rate is negative for sufficiently small fixed $s$ by differentiability. For $X\le a(t)-\delta$ use $t+s$ instead with the opposite sign in the exponential.

For the upper bound in (1), $`B_{n,r}(a)\le e^{tda}I_{n,r}(t)`$. Choose $t$ with $a(t)=a$. For the lower bound first take $`a'=a(t')<a`$, $`0<\delta<a-a'`$. The entries with $`|X-a'|<\delta`$ alone give
$`B_{n,r}(a)\ge e^{t'd(a'-\delta)}I_{n,r}(t')`$ times their tilted probability. Let $\delta$ decrease to zero and $a'$ increase to $a$. Both bounds give $`\psi_r(t)+ta=b_r(a)`$.

For example, at $t=1$ the tilted law comes from $r$ independent uniform members of the support. A typical tuple of differences has common intersection fraction $\exp(-(\tfrac12\ln r+o(1))d)$. The exceptional probability for any fixed error in the exponent per degree is exponentially small.

## A test at one rank

Let $`R_r(A)`$ denote the entry at rank $`|A|^{r-1}`$, counting ties, and put $`V_r(A)=-\ln R_r(A)`$. There are enough positive entries since $`\sum P_A=|A|^{r-1}`$ and $`P_A\le1`$. The unique zero of $`b_r`$ in (1) gives

~~~math
     \frac{V_r(A_n)}{d}\ \longrightarrow
              \ a_r:=-\frac12\ln\left(1-\frac{r-1}{r^{r/(r-1)}}\right). \tag{3}
~~~

Indeed $`b_r`$ is strictly increasing, so levels on opposite sides of $`a_r`$ eventually give fewer and more than the required number of shifts. In particular $`a_2=\tfrac12\ln(4/3)`$.

Here is the finite test. For every $n$-bit prime $p$ and each $x$ of order at least $n$ let $A$ be the distinct sums of subsets of $1,x,\ldots,x^{n-1}$ in the prime cycle and $E(A)=\Pr(a+b-c\in A)$ on independent uniform members. For an integer $k$ maximize

~~~math
         E(A)|A|^{-k/n}
~~~

over these inputs with a floor at $e^{-10^{-5}k}$. Allow the floor as an extra candidate with $`V_r=0`$. Put $\lambda(k)=(\ln\ln k)^3/(\ln k)^4$ and $`c_1=\ln(3\sqrt3/4)`$.

**Necessary condition for failure.** If uniform exponential growth fails, for any fixed $r\ge2$, any $`0<C<27a_r/(4c_1)`$ and any $K\ge4$, at every sufficiently large width $n$ there is an integer

~~~math
   K\le k\le n/(\ln n)^8
     \quad\text{such that every maximizer satisfies}\quad
                  V_r(A)>C k\lambda(k).                              \tag{4}
~~~

For $r=2$ the limiting constant is about $3.71115$. In other words, fewer than $`|A|`$ sums have at least $`|A|e^{-Ck\lambda(k)}`$ ordered representations. It would suffice to reverse this count for one maximizer at each index in the range at infinitely many widths. The upper cutoff in (4) can be replaced by any function tending to infinity.

### Proof that the finite test suffices

For any finite $A$, counting pairs of common points at the same shifts gives

~~~math
       R_r(A)^2\ \le\ I_r(2)
              =\frac{1}{|A|}\sum_v P_{A,2}(v)^r
              \ \le\ E(A).                                           \tag{5}
~~~

Here $`I_r(2)=|A|^{1-r}\sum P_A^2`$ and the subscript 2 denotes the two-set overlap. For the identity fix the difference $v$ of the two common points. For each of the $r$ sets one can choose independently an ordered pair in $A$ with this difference. The first pair gives the common points, and each other pair determines its shift. The last inequality uses $`0\le P_{A,2}\le1`$ and the energy identity for $r=2$.

Suppose that growth fails and that (4) fails at arbitrarily large widths for some $C,K$. For each fixed sufficiently large $k$, along these widths choose a maximizer with $`V_r(A)\le Ck\lambda(k)`$. The [ordinary convergence theorem (6)](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#ordinary-convergence-before-the-abel-average) gives the limiting negative log maximum

~~~math
        F_k=\min\left(\{10^{-5}k\}\cup
              \{kH+w_\theta:0\lt H\le10^{-5}\}\right),
             \qquad w_\theta=-\ln\lim_n E(A_n(\theta)).
~~~

Since $`F_k/k\to0`$, for each such fixed $k$ the floor eventually loses. The [finite list](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#positive-energy-forces-a-finite-list) then applies since $E(A)\ge e^{-10^{-5}k}$. Pass to a subsequence in width at this $k$ giving one fixed unit $`\theta_k`$. Its support and difference partition agree with those at the maximizing inputs, and by the ordinary convergence proof it attains $`F_k`$. In particular (5) and the [dimension bound (5)](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#the-limiting-probability-at-one-unit) give

~~~math
    c_1 d_k\le w_{\theta_k}\le 2Ck\lambda(k),\qquad d_k=\deg\theta_k.
~~~

Do this separately at every sufficiently large integer $k$. The [all-index argument (7)](the-sharp-energy-cost-at-small-logarithmic-rates.md#the-threshold-at-all-indices) now gives $`F_k/k=O((\ln\ln k/\ln k)^3)`$. In particular $`d_k\to\infty`$ by finiteness at bounded degree, and $`H_k\ln d_k\to0`$ since $`H_k\le F_k/k`$ and $`d_k=O(k)`$. Therefore (3) applies to the width subsequences just selected, giving

~~~math
     (a_r-o(1))d_k\le Ck\lambda(k).
~~~

This contradicts the lower bound $`27/(4c_1)`$ in [the all-index theorem (6)](the-sharp-energy-cost-at-small-logarithmic-rates.md#the-threshold-at-all-indices). No simultaneous convergence in width and degree was used. The missing estimate is a lower bound on the representation count at the specified rank.

## A bound at every fixed degree

For every fixed unit with $H\le10^{-5}$ the width limit $`v_r(\theta)=\lim_n V_r(A_n)`$ exists and obeys

~~~math
                       v_r(\theta)\ge a_r d.                          \tag{6}
~~~

No hypothesis on $H\ln d$ enters this bound. The [general moment upper bound](moments-of-fixed-linear-images-of-distinct-binary-sums.md#an-upper-bound-without-geometric-assumptions) applied with the difference matrix shows that for $t>1$,

~~~math
       \limsup_n R_r(A_n)^t\le\lim_n I_{n,r}(t)
                                           \le e^{d\psi_r(t)} .
~~~

Take $t=r^{r/(r-1)}-r+1>1$. Then $`a(t)=a_r`$ and $`\psi_r(t)=-ta_r`$, giving (6) once existence is proved.

For existence, on the body $\Omega$ used in the [lattice limit (10)](moments-of-fixed-linear-images-of-distinct-binary-sums.md#passing-to-the-lattice) take $`P_\Omega`$ defined by the same formula with volume. Give the shift space Lebesgue measure divided by $`|\Omega|^{r-1}`$. We have $`\int P_\Omega=1`$ in this measure. The function is continuous by continuity of translations in $L^1$ and telescoping the product of indicators. It has bounded support and takes every value from zero to one. Thus every open subinterval of $(0,1)$ has preimage of positive measure. The value one occurs only at zero, since a bounded set of positive volume cannot be translation invariant modulo null sets by a nonzero shift. Moreover the positive set has measure strictly greater than one by the integral identity.

Consequently there is a unique $q\in(0,1)$ for which $`\{P_\Omega>q\}`$ has measure at most one and $`\{P_\Omega\ge q\}`$ has measure at least one. In fact the tail decreases strictly through the crossing, allowing a jump. The finite tails $`|A_n|^{1-r}\#\{P_{A_n}>u\}`$ converge to the continuous body's tails at each continuity point $`0<u<1`$. To see this, give each positive entry $`P_{A_n}`$ probability $`|A_n|^{1-r}P_{A_n}`$. These probability laws on $[0,1]$ converge weakly to the corresponding law for $\Omega$, since every nonnegative integer moment converges by (10) at $t=1,2,\ldots$ and polynomials uniformly approximate continuous functions. Integrate the bounded function $`1_{\{z>u\}}/z`$, taken to be zero at zero, at the indicated continuity points. Using continuity points arbitrarily close on both sides of $q$ proves $`R_r(A_n)\to q`$.

This also allows a shorter proof of (4). After choosing the units at fixed $k$, use (6) directly to get $`a_r d_k\le Ck\lambda(k)`$ and apply the all-index degree theorem. By (3), the coefficient in (6) is asymptotically exact if $H\ln d\to0$ and $d\to\infty$.

## A test using only ranks and cardinalities

We can even omit energy from the optimization. In the same prime window write $`m_r(A)=|A|R_r(A)`$, the unnormalized count at rank $`|A|^{r-1}`$. At each positive integer $k$ **maximize the rational number**

~~~math
                    \frac{m_r(A)^n}{|A|^{n+k}}                       \tag{7}
~~~

over eligible $p,x$, with no extra candidate. One can compare all choices by integer cross multiplication.

**Theorem.** If uniform growth fails, fix $r\ge2$, $`0<C<27/4`$ and $K\ge4$. There is a single integer $k\ge K$ such that at **every sufficiently large width**, every maximizer of (7) satisfies

~~~math
  \boxed{\displaystyle
         m_r(A)< |A|\exp\left(-Ck\,\frac{(\ln\ln k)^3}{(\ln k)^4}\right).} \tag{8}
~~~

Thus for $r=2$ a lower bound on the number of ordered representations at just one rank would settle uniform growth. For every sufficiently large integer $k$ it suffices to reverse (8) for one maximizer at arbitrarily large widths, for a fixed $`C<27/4`$. The widths can depend on $k$.

**Proof.** Write $\tau=10^{-5}$. The negative logarithm of (7) divided by $n$ is $`V_r(A)+k(\ln|A|)/n`$. Clip its minimum from above at $\tau k$ for the proof only. For each fixed $k$ the clipped minimum has ordinary limit

~~~math
             J_k=\min\left(\{\tau k\}\cup
                       \{kH+v_r(\theta):0\lt H\le\tau\}\right).          \tag{9}
~~~

Indeed an input beating the clip has $`E(A)\ge R_r(A)^2\ge e^{-2\tau k}`$ by (5), and $`\ln|A|\le\tau n`$. The [finite list of lifts](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#positive-energy-forces-a-finite-list) and fixed-unit convergence prove the lower limit bound. Conversely each fixed unit in (9) gives reductions at [every sufficiently large width](../2026-12-21/recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction), with the same differences and $`(\ln |A|)/n\to H`$. The minimum exists by (6) and bounded-degree finiteness.

Under failure $`J_k/k\to0`$ by comparison with fixed units of arbitrarily small $H$. For sufficiently large $k$ every winner of (9) has degree $`d\le \tau k/a_r`$ by (6), so by the [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution),

~~~math
                  J_k/k\ge (9/4-o(1))L(k),\qquad
                         L(k)=(\ln\ln k/\ln k)^3 .                   \tag{10}
~~~

Here all winning degrees go to infinity since their $H$ tend to zero.

Suppose the assertion fails. For every sufficiently large $k$ we can take arbitrarily large widths and maximizers of (7) with $`V_r(A)\le C k\lambda(k)`$. At each such fixed $k$ the clip eventually loses because $`J_k<\tau k`$. Select a subsequence giving one fixed winning unit in (9) with $`v_r(\theta_k)\le Ck\lambda(k)`$. Testing it at $k-1$ gives

~~~math
     0\le \frac{J_{k-1}}{k-1}-\frac{J_k}{k}
                       \le \frac{C\lambda(k)}{k-1}.
~~~

Sum from $k=N+1$ to infinity. The [tail integral](the-sharp-energy-cost-at-small-logarithmic-rates.md#the-threshold-at-all-indices) yields $`J_N/N\le (C/3+o(1)) L(N)`$, contradicting (10). This proves (8). The lower bound on the ranked count needed to exclude (8) remains open.

## The exact upper limit in the rank test

One can identify the threshold in (8) more precisely. Let $`B^-_{n,k}`$ and $`B^+_{n,k}`$ be the minimum and maximum of $`V_r(A)`$ over the maximizers of (7). Under failure of uniform growth,

~~~math
 \boxed{\displaystyle
    \limsup_{k\to\infty}\frac{\liminf_{n\to\infty} B^-_{n,k}}{k\lambda(k)}
   =\limsup_{k\to\infty}\frac{\limsup_{n\to\infty} B^+_{n,k}}{k\lambda(k)}
   = c_1 A_* .}                                                     \tag{11}
~~~

Here $`A_*`$ is the [upper limit for optimizing degrees](exposed-degree-records-and-the-tauberian-threshold.md#degree-records). Thus the two sides are independent of $r$, even when infinite. If the number of exposed records through $D$ is $o(\ln D)$ along any unbounded subsequence, both sides are infinite by the [sparse record bound](exposed-degree-records-and-the-tauberian-threshold.md#a-higher-threshold-for-sparse-records). In that case (8) holds for **every** fixed $C>0$.

To prove (11), take $`a=a_r`$. Replace $`v_r(\theta)`$ in (9) by $a\deg\theta$ and denote the resulting minimum by $`G^a_k`$, with winning degree $D(k)$. By the [entry time calculation](exposed-degree-records-and-the-tauberian-threshold.md#transferring-the-upper-limit-to-degrees-alone),

~~~math
       \limsup_k\frac{aD(k)}{k\lambda(k)}=c_1 A_* .
~~~

Indeed multiplying the degree price by $`a/c_1`$ multiplies each real entry time by the same constant. The factor in $\lambda$ tends to one, and taking the next larger integer after each entry gives the same upper limit even across ties.

Choose any winning unit $`\theta_k`$ in (9) for each sufficiently large $k$. We compare the upper limits for $`v_k=v_r(\theta_k)`$ and $aD(k)$ with denominator $k\lambda(k)$. If either upper limit is finite, summing the one-step inequalities as in (10) gives $`G^a_k/k=O(L(k))`$, using $`G^a_k\le J_k`$ in the first case. Thus $H\ln D(k)\to0$ for the winners in $`G^a_k`$, whose degrees tend to infinity. Testing them in $`J_k`$ and using (3) gives

~~~math
                          0\le J_k-G^a_k=o(D(k)).
~~~

Fix $t>1$, put $u=\lfloor tk\rfloor$, $s=u/k$. By testing the winner in $`G^a_k`$ at $`J_u`$ and the winner in $`J_u`$ at $`J_k`$,

~~~math
     ((s-1)a-o(1))D(k)\le sJ_k-J_u\le(s-1)v_u .
~~~

In the other direction use $`J_u\ge G^a_u`$ and test the winner in $`J_k`$ at $`J_u`$ to obtain

~~~math
        (s-1)v_k-o(D(k))\le sG^a_k-G^a_u\le(s-1)aD(u).
~~~

These estimates first give finiteness of the other upper limit and then bound each by $t$ times the other. Send $t$ down to one. Finally, for each sufficiently large fixed $k$ the two inner limits in (11) are attained as $`v_r(\theta_k)`$ for some winners of (9), by the finite list and the fixed-unit rank convergence. The choices may differ at every index. This proves (11).
