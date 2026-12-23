# A simultaneous lower bound on the loss at every power

Use the [finite stride test](from-the-maximal-stride-to-one-ordinary-sum.md#a-test-stated-in-finite-groups). At $B=2^n$ take primes $`2^{B^3}<p\le 2^{B^6}`$ and multipliers $x$ of order at least $`\lceil\log_2 p\rceil`$. Let $`Y_r(p,x)`$ be the number of possible arrays

~~~math
 \left(\sum_{0\le a+ij\lt B,\ j\ge0} b_{a+ij} x^j\bmod p
                          \right)_{1\le i\le r,\ 0\le a\lt i}
                  \qquad (b\in\{0,1\}^B).
~~~

Write $A(y)$ for the ordinary binary subset sums on the first $B$ powers of $y$ starting at one, and $`S(y)=\ln|A(y)|`$. For an input $(p,x)$ put

~~~math
   D_q(p,x)=\frac{q S(x)-S(x^q)}{(q-1)S(x)},\qquad q\ge2.
~~~

The usual relative loss $1-S(x^q)/(q S(x))$ is $`(1-1/q)D_q`$. The same prime and the same word length are used at every power.

## Two cutoffs made from finite counts

Put $\lambda=(\ln 2)/150$. Let $`t=T_n`$ be the largest passing stride $1\le r\le B$ for the first cutoff below, with zero for an empty maximum. When $t>0$ put $`Y=\min_{p,x}Y_t(p,x)`$.

* The first cutoff is $`Y_r(p,x)^{150}\le 2^B`$.
* The second cutoff is $`Y_r(p,x)<Y`$.

In each case consider only inputs passing at the **largest** passing stride for that cutoff. The strict cutoff has largest stride at most $t-1$ by monotonicity.

Let $`n^+=n+\lceil10\log_2(n+2)\rceil`$ and $`K=T_{n^+}-t+1`$. The estimates below hold uniformly as $t\to\infty$ with $K\le t^{7/10}$. These indices have natural density one under failure of uniform exponential growth by the [moving increment bound](ordinary-counts-at-shorter-lengths-and-many-powers.md#reading-the-same-word-at-different-powers).

**Theorem.** For one of the two cutoffs there is an input at its largest passing stride such that

~~~math
 \boxed{\displaystyle
         D_q(p,x)\ \ge\ \frac{1-o(1)}{t(t-1)}
                         \qquad\text{for every integer }q\ge2.}       \tag{1}
~~~

The stride used is $t$ for the first cutoff or exactly $t-1$ for the second. The input can be chosen so that raising the lifted unit to any odd prime exponent preserves its degree. In the second case of the proof we also get

~~~math
 \boxed{\displaystyle
   \ln Y-\min_{p,x}\ln Y_{t-1}(p,x)
                  \ \ge\ (1/2-o(1))\lambda B/t .}                    \tag{2}
~~~

For the first cutoff alone there is always an input at $t$, with the same degree preservation, satisfying

~~~math
 \boxed{\displaystyle
       D_q(p,x)\ \ge\ (1-o(1))\frac{\lambda-B^{-1}\ln Y}{\lambda(t+1)}
                         \qquad(q\ge2).}                              \tag{3}
~~~

Thus an observable slack $c/t$ in the joint rate gives a simultaneous loss of order at least $t^{-2}$ on the original test. The two-cutoff statement avoids any slack assumption. These lower bounds are compatible with the [upper bound at the original maximum](ordinary-counts-at-shorter-lengths-and-many-powers.md#a-sufficient-inequality-using-just-one-prime-exponent), which is $O(K^2\ln^{26}t/t^2)$ at prime exponents through $4t$ that preserve the degree.

## A uniform bound from the ordinary excess

Let $`h_B`$ be the least positive log Mahler measure of algebraic units of degree at most $B$. Take an input realizing $Y$. By the [lifting theorem](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input), its array count is the native binary remainder count for $`\prod_{i\le t}P(X^i)`$ with $P$ a monic minimal polynomial of a nontorsion unit $\alpha$. Write $d=\deg P$ and $H=\ln M(P)$. We have $tH\le B^{-1}\ln Y\le\lambda$. We can take $P$ with no substitution $`P_0(X^a)`$ for $a>1$ by [splitting into residues and concatenating](where-prediction-fails-at-a-maximizing-stride.md#the-first-and-last-rows). The array count cannot increase and hence still equals $Y$ by minimality.

The [measure floor (4)](from-the-maximal-stride-to-one-ordinary-sum.md#a-simultaneous-finite-estimate) and [ordinary rate (3)](ordinary-counts-at-shorter-lengths-and-many-powers.md#finite-consequences) give

~~~math
              h_B\sim H\sim\lambda/t,\qquad
              S(x)/B\sim H.                                         \tag{4}
~~~

Indeed $`(t+K)h_B\ge\lambda-O(n^{-3})`$ and $K^2\ln^{26}t/t^3=o(1/t)$.

The next argument works for any nontorsion unit $\beta$ of degree $b\le B$ with the same log measure $H$, provided its native log support $F(l)$ at length $l$ satisfies $F(B)/B\sim H$. Set $e=F(B)/B-H$. Then

~~~math
   b\ln t\ll Be,\qquad
   q F(B)-F(qB)\ge(1-o(1))(q-1)Be
                         \qquad(q\ge2).                              \tag{5}
~~~

In fact take the primitive polynomial gcd $G$ of the greatest-rank minimizing lattice at threshold $\ln\sqrt2$ in the length-$`B`$ kernel. By [the gcd bound (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), $G$ is monic with unit constant term, vanishes at $\beta$, and has degree at most $B$ and log measure at most $F(B)/B$. Any additional nontorsion factor would cost at least $`h_B`$, impossible by (4). Thus its log measure is exactly $H$. The codimension bound there and the [uniform overlap inequality (21)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) now give (5).

Use the [prime construction](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) for $\beta$. It gives an admissible input with the native partition of the first $B$ powers, by the norm bound $`b\ln B+BH<\ln p`$. The same lift bounds $S(x^q)\le F(qB)$ for **all** $q$, by using just the positions divisible by $q$ and then reducing. Only this direction is needed. Therefore

~~~math
              D_q(p,x)\ge (1-o(1))\, e/(H+e)
                                \qquad(q\ge2).                        \tag{6}
~~~

For comparison, whenever $2\le q\le4t$ preserves the degree one also has $`D_q(p,x)\le q e/((q-1)(H+e))`$. Indeed the native measure of $\beta^q$ is then $`qH\le4\lambda<1/50`$. Its support at length $B$ lifts exactly since $`b\ln B+BqH<\ln p`$. The [contracting volume bound](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives $S(x^q)\ge BqH$.

## Increasing the excess while retaining a pass

We give the details of a choice with prescribed small excess. Start at the stripped minimizing $\alpha$ of (4) and write $`e_0`$ for its $e$. Suppose a target $a$ satisfies $`0<a=o(H)`$ and $`e_0<(1-\eta)a`$, where $\eta=(\ln t)^{-1/2}$. We claim we can use a root $\beta$ of $P(X^{2^j})$ for some $j\ge1$ to attain

~~~math
          (1-\eta)a\le e\le 2(1-\eta)(1+O(1/\ln t))a.               \tag{7}
~~~

Indeed as long as $`e<(1-\eta)a`$ for the current unit, (5) gives $b=o(B)$. Its square root is a nontorsion unit with degree at most $2b\le B$. If the square root were in the current field, it would generate that field and have log measure $`H/2<h_B`$. Thus the degree doubles, the log measure stays $H$ by the height formula, and the new minimal polynomial is obtained by substituting $X^2$.

The two parity lists are independent over the old field. Therefore the new excess per position equals $2F(B/2)/B-H$. The [earlier support inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) gives

~~~math
        F(l)-lH\le Be+b\ln64\qquad(1\le l\le B).                    \tag{8}
~~~

By (5) the new excess is at most $2e(1+O(1/\ln t))$. It is at least $e$ by concatenation. The first crossing exists since the degree cannot keep doubling below $B$. This proves (7), and (5) applies also at the crossing since $a=o(H)$.

For the resulting input the sum of the log support bounds (8) over the $r(r+1)/2$ separate lists gives

~~~math
       \frac{\ln Y_r(p,x)}B
            \le rH+\frac{r(r+1)}2 e(1+O(1/\ln t))
            \lt rH+r(r+1)a .                                      \tag{9}
~~~

The last strict inequality uses (7) and the choice of $\eta$. At every stage all odd prime exponents preserve the degree. Partial degree loss is excluded by the [relative norm argument](from-the-maximal-stride-to-one-ordinary-sum.md#degree-losses-at-prime-exponents) since $`H/2<h_B`$. Full degree loss at an odd prime would force a substitution by that prime, whereas the gcd of the positive exponents of $P(X^{2^j})$ is $2^j$.

In particular each of the inputs used here satisfies the two-sided estimate

~~~math
       \min_{2\le q\le4t} D_q(p,x)
                  =(1+o(1))\frac{e}{H+e}.                           \tag{10}
~~~

For the upper bound use the largest odd prime through $4t$ in the comparison following (6). This prime tends to infinity. For the lower bound use (6) itself. Thus taking a minimum over integer exponents still measures the full fraction of the ordinary log count above its linear term.

## The two choices of target

For (1) take $a=H/(t(t-1))$. If $`e_0\ge(1-\eta)a`$, apply (6) at the original stripped minimizer. Otherwise take the crossing and use (9) with $r=t-1$. The log rate is strictly below $tH\le B^{-1}\ln Y$, so the second cutoff has maximum exactly $t-1$. Equation (6) proves (1) there. On the initial input, (8) and (5) give

~~~math
   \frac{\ln Y_{t-1}(p,x)}B
       \le (t-1)H+\frac{t(t-1)}2 e_0(1+O(1/\ln t))
       \le tH-(1/2-o(1))H.
~~~

This proves (2) by (4).

Finally put $\sigma=\lambda-B^{-1}\ln Y$. If $\sigma=0$ then (3) follows by concatenation. Otherwise take $a=\sigma/(t(t+1))=o(H)$. Again if the original excess is large enough we use (6) there. In the other case (9) with $r=t$ gives a rate below $tH+\sigma\le\lambda$. In both cases (6) gives (3) since $H\le\lambda/t$.

The remaining problem is to force a larger loss at the original cutoff. The [two-prime estimate (17)](two-prime-factors-and-the-ordinary-count-at-the-last-stride.md#a-sufficient-loss-on-one-input) now gives a sufficient scale $t^{-1.01}$ for the two-block loss there. The construction in (1) reaches the smaller scale $t^{-2}$ for that loss by (5). The argument identifies the ordinary excess as the quantity that must grow, and gives a finite construction at the scale $t^{-2}$ even when no lower bound on the degree is available.
