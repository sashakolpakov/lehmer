# A power saving and local ratios for equal subset sums

## A uniform bound for every unit

Let $\alpha$ be any nontorsion algebraic unit of log Mahler measure $H$, let $I$ be a finite set of integers and put

~~~math
    F_I(t)=\int\exp\left(t\sum_{j\in I}\Re\chi(\alpha^j)\right)d\chi,
    \qquad
    Z_I(u)=\sum_{\substack{e\in\{0,\pm1\}^I\\\sum e_j\alpha^j=0}}
                                  u^{|\mathop{\mathrm{supp}} e|} .
~~~

The integral uses Haar probability on the character group of $\mathbb Z[\alpha]$ under addition. For every fixed $`0<\lambda<1`$ and

~~~math
                  0<\delta<\min(1/2,1-\lambda)
~~~

we have, for all sufficiently small $H$ depending only on $\lambda,\delta$,

~~~math
 \boxed{\displaystyle
   0\le\ln Z_I(\lambda H/2)\le\ln F_I(\lambda H)\le |I|H^{1+\delta}.} \tag{1}
~~~

The bound applies at every degree and needs no restriction on the distribution of conjugates. Its gain over the [previous bound](a-uniform-rate-below-the-transition-by-additive-energy.md) is a fixed power of $H$ for each $\lambda$.

To prove it put $`L_H=\ln(1/H)`$ and take the [normalized projection and fourth moment](a-uniform-rate-below-the-transition-by-additive-energy.md#the-fourth-moment-and-the-size-of-the-grid) for all contracting roots. If $`\rho<L_H^{-4}`$, [the estimate at small fourth moment](a-uniform-rate-below-the-transition-by-additive-energy.md#comparing-two-activities) already gives $`\ln F_I(\lambda H)\ll_\lambda |I|H^2`$. Otherwise the [progression of simultaneous angular shifts](a-large-progression-of-angular-shifts-from-additive-energy.md) has the following properties.

* The number of shifts generating the progression is $`O((\ln L_H)^6)`$. The log of its cardinality is $`(1+o(1))L_H`$.
* The selected contracting roots have log mass $h$ with $`\ln(H/h)=O((\ln L_H)^7)`$. The angular errors and cell masses satisfy precisely the bounds in the [several-shift estimate](a-power-saving-from-several-angular-shifts.md#a-box-of-shifts).

Take any fixed $`c<1`$ sufficiently close to one that $`\delta<c\min(1/2,1-\lambda)`$. The latter estimate applies with this $c$, proving the last inequality in (1). For the middle one, multiply the pointwise inequalities $1+t\cos y\le\exp(t\cos y)$ with nonnegative factors at $t=\lambda H$, then integrate.

## A consequence stated in the prime cycle

Let $n=2^j$. Among primes $p$ of bit length $n$ and multipliers $x$ of order at least $n$ modulo $p$, minimize

~~~math
       S=\ln\left|\left\{\sum_{i\in A}x^i\bmod p:
                                  A\subseteq[0,n)\right\}\right|.
~~~

Set $s=S/n$, $L=\ln(1/s)$. For $I\subseteq[0,n)$ write $`P_l(I)`$ for the number of ordered pairs of $l$-subsets of $I$ with equal sums, including identical pairs. At size $r$ choose a pair uniformly and write $C$ for its intersection. Define the **exact ratio**

~~~math
                            q=\frac{P_{r-1}(I)}{P_r(I)} .
~~~

Suppose uniform exponential growth of the ordinary subset count fails. There are infinitely many widths with $s\to0$ on which the following holds for **every** minimizing input, every $`|I|=n-o(n)`$ and every size satisfying

~~~math
       r=o(S),\qquad \frac{\ln(S/r)}L\longrightarrow b,\qquad
                           0\le b<1/3 .                              \tag{2}
~~~

The endpoint $b=1/3$ is also allowed if $S s^{1/3}/L=o(r)$, in particular for $r=\lfloor S s^{1/3}\rfloor$. Then

~~~math
 \boxed{\begin{aligned}
       (1-b)^2-o(1)&\le \frac{4q}{s^2}\le 1+o(1),
       \\ \Pr(i\in C\mid K\subseteq C)&=(1+o(1))q
                \qquad (K\subset I,\ |K|=o(r),\ i\in I\setminus K).
 \end{aligned}}                                                       \tag{3}
~~~

All estimates hold in the sequential sense. In particular, at the endpoint the ratio lies between $(1-o(1))s^2/9$ and $(1+o(1))s^2/4$. There is a local law even if the normalized ratio has no limit.

* On every deterministic $J\subseteq I$ with $`q|J|=O(1)`$ the law of $C\cap J$ has total variation distance $o(1)$ from independent inclusions of probability $q$. For example on $\lfloor 1/q\rfloor$ positions the chance of no common position tends to $1/\mathrm e$.
* For $`\mu=q|J|\to\infty`$, $`|C\cap J|/\mu\to1`$ in probability. For every fixed $u>1$,

~~~math
       \ln\Pr(|C\cap J|\ge u\mu)=-(u\ln u-u+1+o(1))\mu .              \tag{4}
~~~

The ratio estimate at positive $b$ uses a supporting line for counts at **all** sizes. Bounds on the log count at $r$ alone can have an error proportional to $r$ here.

## Finding one radius for all sizes

Use the [choice of widths at the original prime](../2026-12-19/selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime). Every minimizer at these widths lifts to a nontorsion unit of degree $D$ with the same equalities between binary sums and with

~~~math
  H\sim s,\qquad D\ln(20n)\ll S s^{1/3}/L=o(r),\qquad
  nH^2=o(r),\qquad \ln n=o(r).
~~~

Indeed $s\gg(\ln j/j)^3$. Work on the character torus of this unit and put $`z_i=\chi(\alpha^i)`$, $`X_I=\sum_{i\in I}z_i`$. Let $`E_l(I)`$ be the elementary symmetric polynomial of degree $l$ in these $`z_i`$. We have $`\|E_l(I)\|_2^2=P_l(I)`$.

For any fixed $`0<\lambda<1-b`$ we have

~~~math
                    \ln\int e^{\lambda H |X_I|}=o(r).                 \tag{5}
~~~

Indeed choose $\lambda'$ strictly between $\lambda$ and $1-b$, and $\delta$ strictly between $b$ and $\min(1/2,1-\lambda')$. A fixed finite net of angles gives one projection of $`X_I`$ which, multiplied by $\lambda'$, dominates $`\lambda |X_I|`$. For each angle the exponential integral is bounded by the integral at angle zero by taking absolute values of its Fourier coefficients in the expansion. Apply (1) with $\lambda'$ and use $nH^{1+\delta}=o(r)$.

Write $`m=|I|`$ and $`f_l=\ln P_l(I)`$. For every $l\asymp r$,

~~~math
    2l\ln(2/H)-o(r)\le f_l
                  \le 2l\ln(2/(\lambda H))+o(r).                     \tag{6}
~~~

For the lower bound, an interval of width $\lfloor 2l/H\rfloor=o(n)$ contains a fraction $1-o(1)$ of its sites in $I$, by averaging over disjoint intervals. Its available $l$-subsets have log count $l(1+\ln(2/H))+o(r)$, with log number of sums at most $2l+o(r)$ by [boxing the conjugates](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list). Apply Cauchy–Schwarz. For the upper bound use Cauchy's coefficient estimate for $`\prod_{i\in I}(1+w z_i)`$ at radius $u$,

~~~math
         u^{2l}|E_l(I)|^2\le\exp(2u|X_I|+nu^2),                      \tag{7}
~~~

with $u=\lambda H/2$, and integrate using (5).

The [two-cut inequality (3)](a-finite-transition-for-colliding-subsets-on-every-dense-mask.md#two-cuts-give-concavity-to-finite-accuracy) implies that $`f_l`$ is within $O(D\ln(20n))$ of its least concave majorant on $[0,m]$ at every integer. Indeed at an integer the majorant is given by a chord between two data points or by the value there. The number of possible prefix readings of signed returns at any cut is at most $(20n)^D$ by the [prefix argument](a-finite-transition-for-colliding-subsets-on-every-dense-mask.md#the-prime-cycle-on-every-dense-mask). Divide the prefix by the power of $\alpha$ at the cut. On conjugates of modulus at least one this bounds its modulus by $n$. On the remaining conjugates use the negative suffix to get the same bound. Distinct algebraic integers cannot occupy the same box of side $1/4$ in the real and imaginary coordinates, by the integer norm of their difference.

Choose any supporting slope $-2\ln v$ for this majorant at $r$. Then

~~~math
        g_l:= f_l+2l\ln v\le g_r+o(r)
                                \qquad (0\le l\le m).                \tag{8}
~~~

Putting $l=0$ gives $`g_r\ge-o(r)`$, so the upper bound in (6) gives $2v/H\ge\lambda-o(1)$. Putting $l=\lfloor Ar\rfloor$ for fixed $A>1$ and using (6) at both ends gives

~~~math
        (A-1)\ln(2v/H)\le\ln(1/\lambda)+o(1).
~~~

First let $A$ increase, then let $\lambda$ approach $1-b$. We obtain

~~~math
                    1-b-o(1)\le 2v/H\le1+o(1).                       \tag{9}
~~~

In particular $`g_r=O(r)`$ and $`g_{\lfloor r/2\rfloor}\ge-O(r)`$. Interpolation between these two sizes gives $`g_l=g_r+o(r)`$ for $l=r-o(r)$ by the same two-cut inequality.

## Recovering adjacent ratios from the supporting line

For each character choose the phase of $w$ with $`|w|=v`$ and $`wX_I=v|X_I|`$. Since $`\ln|1+y|\ge\Re y-O(|y|^2)`$ for $`|y|\le1/2`$, the product at this phase and Cauchy–Schwarz give

~~~math
    \int e^{2v|X_I|}
       \le e^{O(nv^2)}(m+1)\sum_{j=0}^m v^{2j} P_j(I)
       \le \exp(g_r+o(r)).                                           \tag{10}
~~~

Here the phase can depend on the character because the upper bound on the squared product by $`(m+1)\sum_j v^{2j}|E_j(I)|^2`$ holds pointwise. This recovers an exponential integral at the chosen radius from the counts themselves, even when $2v$ is above the range of (5).

Delete any $o(r)$ positions to obtain $I'$. Equation (10) holds with $`X_{I'}`$ on the left since the sum changes by $o(r)$. For $l=r-o(r)$ we also have

~~~math
                    \ln(v^{2l}P_l(I'))=g_r+o(r).                     \tag{11}
~~~

In fact for each intermediate mask $B$,

~~~math
              \frac{P_{l-1}(B)}{P_l(B)}
                         \le\frac{l}{|B|-2(l-1)}=O(r/n).
~~~

Extend a pair by any unused site on both sides and count at most $l$ preimages. Deleting one site changes $`\|E_l(B)\|_2`$ by at most $`\sqrt{P_{l-1}(B)}`$, hence the log count by $O(\sqrt{r/n})$. Now use (8) and its interpolation consequence.

Under density $`|E_l(I')|^2/P_l(I')`$ put $`Y=v|X_{I'}|/l`$. We claim $\mathbb E Y^2=1+o(1)$. For a fixed $a>0$ use (7) at $u=av$, then (10) and (11). For any set of nonnegative reals $B$,

~~~math
     \mathbb E[(1+Y^2)\mathbf1_{Y\in B}]
      \le e^{o(r)}\sup_{y\in B}(1+y^2)
                  \exp\left(2l((a-1)y-\ln a)\right).
~~~

On $y\le1-\epsilon$ choose $a=1/(1-\epsilon)$ and on $y\ge1+\epsilon$ choose $a=1/(1+\epsilon)$, for fixed $`0<\epsilon<1`$. Both bounds decay exponentially, since $`\ln y+1-y<0`$ at either endpoint and the exponential dominates the polynomial on the upper tail. This proves the claim.

Finally,

~~~math
 X_{I'} E_{l-1}(I')=l E_l(I')
                +\sum_{i\in I'}z_i^2 E_{l-2}(I'\setminus\{i\}).
~~~

The last sum has norm at most $`n\sqrt{P_{l-2}(I')}`$. Relative to $`(l/v)\sqrt{P_{l-1}(I')}`$ this is $O(v\sqrt{n/l})=o(1)$ by the extension bound. Apply the claim at $l-1$ to the left side. Thus

~~~math
           \frac{P_{l-1}(I')}{P_l(I')}=(1+o(1))v^2.                   \tag{12}
~~~

In particular $q\sim v^2$. Given $K\subseteq C$, remove $K$ on both sides. The conditional chance in (3) equals $`P_{l-1}(I'\setminus\{i\})/P_l(I')`$ for $I'=I\setminus K$, $`l=r-|K|`$. One deletion has negligible relative cost, proving (3).

## From the ratios to common positions

For $`k_0=\lfloor r/\sqrt L\rfloor`$, iterating (3) shows that the probability of including any specified $`k\le k_0`$ sites of $I$ in $C$ lies between $((1-\xi)q)^k$ and $((1+\xi)q)^k$ with a common $\xi=o(1)$. The [inclusion-exclusion proof for bounded means](a-poisson-law-for-shared-positions-at-the-minimum-in-the-prime-cycle.md#from-prescribed-matches-to-their-law) gives the claimed total variation estimate. The first two moments prove concentration for $\mu\to\infty$.

For (4) put $`V=|C\cap J|`$. For any fixed $t>0$, expand $(1+(e^t-1))^V$. The expected terms through order $`k_0`$ give the log of the truncated expectation equal to $\mu(e^t-1+o(1))$, by comparison with the two binomial laws of parameters $(1\pm\xi)q$. Indeed $`k_0/\mu\to\infty`$ so their series tails are $o(1)$ by the exponential series. For the true law the remaining terms have expectation at most

~~~math
       e^{tr}\Pr(V\ge k_0)
        \le e^{tr}(2\mathrm e\mu/k_0)^{k_0}=o(1),
~~~

since $`\ln(k_0/\mu)\ge(1-b-o(1))L`$. This proves the same log estimate for the full exponential moment. Markov's inequality at $t=\ln u$ gives the upper bound. For the lower bound tilt by $e^{tV}$ with $t=\ln w$, $w>u$. In the tilted law $V/\mu$ tends in probability to $w$, using the exponential moment estimate at $t$ and $t\pm h$ for small fixed $h>0$. Undo the tilt on $u\le V/\mu\le 2w-u$ and let $w$ decrease to $u$.

## The range with a specified limit

For $r=o(S)$ with $\ln(S/r)=o(L)$ we have $b=0$. Then $q\sim s^2/4$ and this value is unchanged to relative error $o(1)$ under any prescribed matches on at most $r/2$ sites. Indeed (12) applies anew to the reduced mask and size, for which $b$ is still zero. The [Poisson law and rank estimates](a-poisson-law-for-shared-positions-at-the-minimum-in-the-prime-cycle.md) therefore hold in this larger range. For the ranks, the only change to that proof is to use (5) for every fixed $`\lambda<1`$. The [class calculation for higher moments](independence-inside-one-class-sampled-by-a-real-power.md) uses the same input.

For positive $b$ as in (2), let $`B_i`$ be the class sizes on $I$ at size $r$. For every real $`p_0\ge2`$ and $`a=p_0/(p_0-1)`$ we still have

~~~math
        -o(1)\le \frac1r\ln\big\|(B_i)\big\|_{p_0}-\ln(a/s)
                       \le -\ln(1-b)+o(1).
~~~

For the lower bound take a short interval as in (6) with width $\lfloor ar/H\rfloor$ and apply Hölder to its class sizes. For the upper bound use Hausdorff–Young on $`E_r(I)`$, then (7) at $u=\lambda H/a$ raised to the power $a/2$ and (5). Let $\lambda$ increase to $1-b$.

The estimates at the prime minima are necessary consequences of failure of uniform growth. Proving that such minima cannot occur remains open.
