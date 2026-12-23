# Label entropy at the collision transition

The [two evaluations of the row polynomial](high-moments-of-rows-at-the-binary-collision-transition.md#two-evaluations-determined-by-the-full-count) would have to give quite different mean counts if uniform exponential growth fails. On those inputs one can recover almost the entire pattern of active rows from a vanishing fraction of the selected rows. The recovery uses ordinary binary collision probabilities and works at both evaluations without knowing which was used.

## Statement

Take the [long lifts for the row polynomial](high-moments-of-rows-at-the-binary-collision-transition.md#the-inputs-and-the-mean). Thus $x$ modulo an $n$-bit prime $p$ is the reduction of a nontorsion unit $\alpha$ of degree $d$ and log measure $H$. The binary equality partition on the first $qL\le n$ sites is preserved. Write

~~~math
       \theta=LH,\qquad \mathcal E=d\ln(6qL)/q\le e^{-L^2}.
~~~

Take $L\to\infty$ with $\theta$ in a fixed compact subinterval of $(0,\infty)$. We use two divisors $h,g$ of $q$ with $\deg\alpha^h=\deg\alpha^g=d$ and

~~~math
           hH\sim .049\ln L,\qquad gH\to b
~~~

for a sufficiently large fixed $b$. One may take $h,g$ nearest the indicated values divided by $H$ and round $n/L$ down to a multiple of $10hg$ in the long lifts. The units there preserve degree at every power. The larger stride $10h$ still gives the constant $.49$ used for the two evaluations, and the starting bit length for each unit can be increased so $qL\sim n$ and the stated bound on $\mathcal E$ hold.

For $`0\le a<q`$ and $`0\le j<L`$ put

~~~math
 v_{a,j}(\xi)=\sin^2(\pi\xi x^{a+jq}/p),\qquad
 S_a=\sum_j v_{a,j},\qquad u_a=\prod_j(1-v_{a,j}),\qquad
 A=A(\xi)=\{a:S_a\le1\}.
~~~

Write $`\mathbb E_0`$ for uniform averaging over frequencies $\xi$ modulo $p$. The collision probability for a mask $I$ of whole rows is $`c(I)=\mathbb E_0\prod_{a\in I}u_a`$. Use the following joint law, with $t$ in a fixed compact subinterval of $(0,\infty)$,

~~~math
   W_t=\prod_a(1+t u_a),\qquad Z(t)=\mathbb E_0 W_t,\qquad
   \nu_t(\xi)=\frac{W_t(\xi)}{pZ(t)},\qquad
   \Pr(a\in C\mid \xi)=\frac{t u_a}{1+t u_a}.
~~~

Given $\xi$, select the rows of $C$ independently. Then $`\Pr(C=I)=t^{|I|}c(I)/Z(t)`$. The active set $A$ records the [two local phase types](local-orbits-at-the-row-collision-transition.md#the-two-types-of-rows).

**Theorem.** The entropy of the entire label vector, in nats, satisfies

~~~math
                    \boxed{\mathsf H_{\nu_t}(A)=O(q/L).}              \tag{1}
~~~

In fact a common family of $\exp(O(q/L))$ masks contains $A$ except with probability $\exp(-\Omega(q/h))$.

Independently keep each row of $C$ with probability $\rho$, obtaining $B$. Take $R=\rho L\to\infty$ at any rate with $R\le L$. Then, except with probability $\exp(-\Omega(q/h))$,

~~~math
       \boxed{\begin{aligned}
        \theta |A|-O(q\ln R/R)&\le-\ln c(B)\le-\ln c(C)
                                  \le\theta|A|+O(q/L),
        \\ \sum_{a\lt q}|F_a(B)-\mathbf1_A(a)|&=O(q\ln R/R).
       \end{aligned}}                                                 \tag{2}
~~~

Here $`F_a(B)=1`$ on $B$. Elsewhere, in row $a$ form a random subset $J$ by keeping each site independently with probability $\lambda=D\ln R/L$ for a sufficiently large fixed $D$. Take $`F_a(B)`$ to be the mean collision probability on all sites of $B$ together with $J$, divided by $c(B)$. The two binary words use the same sampled mask. These numbers lie in $[0,1]$. Thresholding at $1/2$ makes $O(q\ln R/R)$ errors. In particular $R$ can grow slowly while the expected number of rows observed is at most $qR/L$.

There is a mask $M$ containing $C$, differing from $A$ on $O(q/h)$ rows, for which the same bounds hold as follows. Any mask between $B$ and $M$ costs $`\theta|A|+O(q\ln R/R)`$ in negative log collision probability. Adding any $k$ rows outside $M$ to any such mask raises the cost by at least $\theta k-O(q\ln R/R)$, simultaneously over all the choices.

## A bound after independent erasures

For any $`0<\lambda\le1`$ put

~~~math
       w_a(\xi)=\prod_j(1-\lambda v_{a,j}(\xi)),\quad
       Z_\lambda(t)=\mathbb E_0\prod_a(1+t w_a),\quad
       s=\ln(1+t)-\theta .
~~~

We will use two estimates, uniform on the indicated compact ranges,

~~~math
 \begin{aligned}
    q^{-1}\ln Z_{L^{-3/4}}(t)
        &\le h^{-1}\ln(1+e^{hs})+O(e^{-L^\gamma}),
    \\ q^{-1}\ln Z_\lambda(e^\theta-1)
        &\le O(1/L+e^{-c\lambda L})
                        \qquad(\lambda L\to\infty)
 \end{aligned}                                                        \tag{3}
~~~

for fixed $\gamma,c>0$. To see this, write $m=h$ or $g$, $U=mH$ and use the [mixed moment estimate (3) and row comparison (5)](high-moments-of-rows-at-the-binary-collision-transition.md#bounding-the-row-polynomial). Each factor is a positive mixture of a cosine square and one, so the mean before taking moments transfers to the character torus of $\mathbb Z[\alpha]$. In a moment of order $i$ the exponent of the cosine square at each site independently has law $J\sim\mathrm{Bin}(i,\lambda)$. Thus

~~~math
 Z_\lambda(t)\le
    \left(1+\sum_{i=1}^m\binom mi t^i \overline M_U(i)^L\right)^{q/m},
 \qquad \overline M_U(i)=\mathbb E M_U(J).                            \tag{4}
~~~

Use $`M_U(0)=1`$ and the minimum of the two choices there and one. The cap at one is valid by omitting a factor before applying the mixed estimate. No higher moments in the prime field have been transferred.

For $m=h$, $U\sim .049\ln L$, the cited estimates give $`M_U(j)\le\kappa<1`$ for all $j\ge1$. Indeed for $j\le e^U$ the first choice is at most $1/2+o(1)$, and above this the second is $O(e^{-U/2})$. Hence $`\overline M_U(i)\le\exp(-c\min(i\lambda,1))`$, decreasing $c$ as necessary. With $\lambda=L^{-3/4}$ the terms through $2e^U/\lambda$ contribute $\exp(-\Omega(L^{1/4}))$. For $i\lambda\le1$ sum the bound $\exp(O(i\ln h)-ciL^{1/4})$, and for the remaining terms use $(2e^U/\lambda)\ln h=o(L)$.

Up to $`i_1=\lceil h/\sqrt{\ln L}\rceil`$ the terms above this first range have $`\overline M_U(i)\ll e^{-U/2}`$ by the binomial lower tail at $i\lambda/2$. They contribute $\exp(-LU/2+o(h))$ since the log of the sum of binomial weights through $`i_1`$ is $o(h)$. For $`i\ge i_1`$, the second Gaussian estimate at $J\ge i\lambda/2$ gives

~~~math
        \overline M_U(i)
             \le e^{-U}\left(1+O(\exp(-c i_1\lambda e^{-2U}))\right).
~~~

The lower tail contributes at most $`e^{-c'i_1\lambda}`$ before factoring out $e^{-U}$ and is absorbed. Now $`i_1\lambda e^{-2U}\ge L^{.14}`$ for large $L$. Summing this range gives at most $e^{hs}(1+O(e^{-L^\gamma}))$ for sufficiently small $\gamma>0$. This proves the first bound in (3).

For $m=g$ take $b$ large enough that the same bound $`M_U(j)\le\kappa<1`$ for $j\ge1$ holds when $`|U-b|\le1`$. At $i\lambda\le1$ the contribution in (4) is bounded by $(1+t e^{-c\lambda L})^g$. At $i\lambda>1$ and $`i<\epsilon g`$ it is at most $\exp(-cL/2)$ by taking $\epsilon>0$ sufficiently small, since $g=O(L)$ and the log sum of these binomial weights is $O(\epsilon\ln(1/\epsilon)g)$. For $i\ge\epsilon g$ the same Gaussian and binomial tail argument gives $`\overline M_U(i)\le e^{-U}(1+O(e^{-c'\lambda L}))`$ since $U$ is bounded. This last contribution is at most

~~~math
           (1+t)^g e^{-LU}\exp(O(L e^{-c'\lambda L})).
~~~

At $t=e^\theta-1$ the first two factors cancel. Taking logs and dividing by $g\asymp L$ proves the second bound in (3).

## Control at many multiples of a frequency

In this and the next section put $\lambda=L^{-3/4}$ and $K=\lfloor1/(4\sqrt\lambda)\rfloor$. For each $1\le k\le K$ define

~~~math
       Y_k=\sum_{a\in A}S_a(\xi)+
                     \sum_{a\notin A}\exp(-2\lambda S_a(k\xi)).
~~~

There is a constant $\beta>0$ such that

~~~math
   \ln\mathbb E_{\nu_t}e^{\beta Y_k}
       \le q\left(\frac{\ln(1+e^{-h|s|})}{h}
                         +\mathcal E+O(e^{-L^\gamma})\right).         \tag{5}
~~~

In fact $`S_a(k\xi)\le k^2 S_a(\xi)`$ by the sine inequality. Hence

~~~math
       w_a(k\xi)\ge e^{-2\lambda S_a(k\xi)}
                \ge e^{-S_a(\xi)/2},\qquad u_a(\xi)\le e^{-S_a(\xi)} .
~~~

The difference $`w_a(k\xi)-u_a(\xi)`$ is at least a constant times $`S_a(\xi)`$ on $A$. Off $A$ it is at least $`(1-e^{-1/2})w_a(k\xi)`$. The derivative of $\ln(1+t z)$ on $[0,1]$ is bounded below uniformly, giving $`W_t(\xi)e^{\beta Y_k}\le\prod_a(1+t w_a(k\xi))`$. Now $k$ permutes the frequencies, and $`q^{-1}\ln Z(t)\ge s_+-\mathcal E`$ by the [embedding bound in (1)](high-moments-of-rows-at-the-binary-collision-transition.md#a-narrow-transition-for-one-sum-in-the-prime-cycle). Apply (3).

Consequently $`\max_{k\le K}Y_k=O(q/h)`$ except with probability $\exp(-\Omega(q/h))$ by a union bound, since $\ln K=o(q/h)$. For example, the labels at $k\xi$ and $\xi$ then differ on at most $O((1+k^2)q/h)$ rows. On a row leaving $A$ we must have $`S_a(\xi)>1/k^2`$, and on a row entering $A$ the second summand in $`Y_k`$ is at least $e^{-2\lambda}$.

## Encoding the labels with three trajectories

We need a net for the turns of a single character along $1,\alpha,\ldots,\alpha^{q-1}$. For any $`0<\delta<1/4`$ these trajectories have a net in the supremum circle distance of radius $\delta$ and size at most

~~~math
                    \exp(qH+O(d\ln(q/\delta))).                      \tag{6}
~~~

Here characters are additive characters of $\mathbb Z[\alpha]$. For a proof let $\epsilon=\delta/3$ and use the tent $`f(y)=(1-\|y\|/\epsilon)_+`$ on the circle, where $`\|y\|`$ denotes distance to the nearest integer. Its Fourier coefficients are the probability masses $\epsilon(\sin(\pi\epsilon j)/(\pi\epsilon j))^2$ with the ratio one at zero. For independent integer digits $`Z_a`$ with those masses, the Haar mean of $`\prod_{a<q}f(y_a)^2`$ is the collision probability of $`\sum_a Z_a\alpha^a`$. This mean lower bounds the Haar mass of the ball of radius $\epsilon$ about zero. With probability at least $1/2$ all digits are at most $M=\lceil C q/\epsilon\rceil$ in absolute value by their $O(1/(\epsilon M))$ tail. The [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) gives at most $e^{qH}(C' qM)^d$ possible values there. Indeed in each embedding the coordinate is bounded by $`qM\max(1,|\alpha_i|)^q`$, and two values cannot differ by less than one in every embedding by integrality of the norm. Cauchy–Schwarz gives ball mass at least $e^{-qH}(C'qM)^{-d}/4$. Disjoint balls at a maximal $\delta$-separated set now give (6). The trajectories with turns $\xi' x^a/p$ are included by reduction for every $\xi'$.

Take $\eta=1/(16K)$. The labels will be predicted from three net trajectories of radius $\eta/4$. Predict active where all three turns are within $\eta$ of zero. To show the existence of suitable trajectories at a given $\xi$, draw three independent copies of

~~~math
           D'=\sum_{j\lt L}(B_j-B'_j)x^{jq}\pmod p ,
~~~

where all bits are independent of mean $\tau$ chosen so $4\tau(1-\tau)=2\lambda$. Use the trajectories with turns $`y_a=D'\xi x^a/p`$, rounded to the net. The unrounded turns satisfy

~~~math
       \mathbb E e^{2\pi\mathrm i k y_a}
                   =\prod_{j\lt L}(1-2\lambda v_{a,j}(k\xi)).
~~~

In particular $`\mathbb E\sin^2(\pi y_a)\le\lambda S_a(\xi)`$. On an active row the probability of failing the test after rounding is $`O(S_a)`$ by Markov's inequality and $\eta\asymp\sqrt\lambda$.

On an inactive row a passing trajectory has $`\|y_a\|\le2\eta`$. The Fejér kernel $`K^{-1}|\sum_{j<K}e^{2\pi\mathrm i j y}|^2`$ is at least a constant times $K$ there. Its Fourier coefficients are between zero and one on $`|k|<K`$, zero elsewhere. Therefore

~~~math
    \Pr(\|y_a\|\le2\eta)\ll \frac1K+
                         \frac1K\sum_{k=1}^K e^{-2\lambda S_a(k\xi)} .
~~~

For all three to pass, cube this estimate. The average of exponentials is at most one, so its cube is bounded by the average itself. The expected number of errors on all rows is consequently

~~~math
                      O\left(qK^{-3}+\frac1K\sum_{k=1}^K Y_k\right).
~~~

Some triple achieves this bound. We have $K^{-3}=O(L^{-9/8})=o(1/h)$. By (5), outside an exceptional probability $\exp(-\Omega(q/h))$, $A$ lies within $O(q/h)$ errors of a prediction. The three nets have at most $\exp(3qH+O(d\ln(qL)))$ triples. Enlarging their predictions by these Hamming balls multiplies the count by at most $\exp(O(q\ln h/h))$. Both log costs are $O(q/L)$. This proves the family assertion of (1), and conditioning on whether the family contains $A$ proves the entropy bound since the exceptional masks cost at most $q\ln 2$ nats each.

## The cost of the selected rows

First, $`|C\setminus A|=O(q/h)`$ with the same exceptional probability. Indeed, given $\xi$ the expected count is $`O(Y_1)`$ since $`u_a\le e^{-S_a}`$. Use (5) and the independent Bernoulli upper tail. Also, with the same exception,

~~~math
       \left||C|-\frac{t}{1+t}|A|\right|=O(q/\sqrt h) .               \tag{7}
~~~

The conditional mean differs from the target by $`O(Y_1)`$ since $`1-u_a\le S_a`$ on $A$. Hoeffding's inequality gives (7).

Let $`A'=\{a:S_a(\xi)\le1/2\}\subseteq A`$ and $M=A'\cup C$. By (5), $`|A\setminus A'|=O(q/h)`$ with the stated exception. Thus $M$ belongs to a family of $\exp(O(q/L))$ masks, obtained by enlarging the family from (1) by Hamming balls of radius $O(q/h)$. Also,

~~~math
     -\sum_{a\in M}\ln u_a(\xi)=O(q/h)
~~~

with the same exception. Indeed on $A'$ use $`-\ln u_a\le2S_a`$. Off $A'$ the conditional exponential moment of half the sum of $`-\ln u_a`$ over selected rows is at most

~~~math
     \prod_{a\notin A'}(1+t\sqrt{u_a})
        \le \exp\big(O(|A\setminus A'|+Y_1)\big)
~~~

since $`\sqrt{u_a}\le e^{-S_a/2}`$. Apply Markov's inequality conditional on the bounds from (5).

On this event the density $`W_t/Z(t)`$ relative to uniform frequencies is at most

~~~math
    \exp\big(\ln(1+t)|A|-q s_+ +q\mathcal E+O(q/h)\big)
           \le \exp\big(\theta|M|+O(q/h)\big),
~~~

using $`\sum_{a\notin A}u_a\le Y_1`$. For any prescribed $`M_0`$, the uniform frequency probability that $`\prod_{a\in M_0}u_a\ge e^{-C_0q/h}`$ is at most $`e^{C_0q/h}c(M_0)`$. Hence the joint probability of the good event with $`M=M_0`$ is at most $`\exp(\theta |M_0|+O(q/h))c(M_0)`$. Summing over the above family shows that $`-\ln c(M)>\theta|M|+C_1 q/L`$ has probability $\exp(-\Omega(q/h))$ for sufficiently large $`C_1`$. Thus

~~~math
      -\ln c(B)\le-\ln c(C)\le-\ln c(M)\le\theta|A|+O(q/L)
~~~

by monotonicity under adding independent sites.

## A simultaneous bound at every test frequency

Conditional on the original frequency $\xi$, the indicators of $B$ are independent and each on $A'$ has probability at least $`c_0\rho`$ for some fixed $`c_0>0`$ since $`u_a\ge1-S_a`$. We claim that, with conditional exceptional probability at most $\exp(-\Omega(q/L))$,

~~~math
       \sum_{a\in B}S_a(\zeta)
           \ge c_2\rho\sum_{a\in A'} S_a(\zeta)-C_2 q
                   \qquad\text{for every frequency }\zeta .          \tag{8}
~~~

For any fixed profile $`0\le f_a\le1`$,

~~~math
 \mathbb E\left[\exp\left(-\sum_{a\in B}f_a\right)\biggm|\xi\right]
       \le\exp\left(-c_0\rho(1-e^{-1})\sum_{a\in A'}f_a\right)
~~~

by independence and concavity of $1-e^{-u}$ on $[0,1]$. Take $`f_a=\sin^2(\pi y_a)`$ on each trajectory of the net (6) with radius $L^{-2}$. The log size is $O(q/L)$, so Markov's inequality gives the asserted comparison for all net profiles with additive loss $C q/L$ in place of $`C_2q`$, for large enough $C$. By Lipschitz continuity it extends with the same order of loss to every character. For any $\zeta$ apply it to each trajectory $\zeta x^{jq}x^a/p$, and sum over $j$. This proves (8).

## Recovery from binary collisions

Now reset $\lambda=D\ln R/L$ as in (2), so $\lambda/\rho=D\ln R/R=o(1)$. Write $`t_0=e^\theta-1`$. On the event just proved, uniformly in $\zeta$,

~~~math
 \prod_{a\in B}u_a(\zeta)
   \le\exp\left(-\frac{2\lambda}{c_2\rho}\sum_{a\in B}S_a(\zeta)\right)
   \le e^{O(q\lambda/\rho)}\prod_{a\in A'} w_a(\zeta).
~~~

The first inequality uses $`2\lambda/(c_2\rho)\le1`$, and the second follows from (8) and $`w_a\ge e^{-2\lambda S_a}`$. Multiply by $`\prod_{a\notin A'}(1+t_0 w_a)`$ and average over uniform $\zeta$. Since $`(1+t_0)w_a\le1+t_0w_a`$, the resulting mean is at most

~~~math
       e^{O(q\lambda/\rho)}(1+t_0)^{-|A'|} Z_\lambda(t_0)
         \le \exp(-\theta |A|+O(q\ln R/R)).                          \tag{9}
~~~

Here we used the second inequality of (3) with $D$ large enough to have $e^{-c\lambda L}\le1/R$. The extra factors on the left are at least one, proving the first inequality of (2).

For any $J$ disjoint from $M$, multiply the left integrand in (9) by $`\prod_{a\in J}u_a/(1+t_0 w_a)`$. Each new factor is at most $`1/(1+t_0)`$ since $`u_a\le w_a\le1`$. As $J$ is disjoint from $B$ and $A'$, the mean of the new integrand is at least $c(B\cup J)$. Thus

~~~math
          -\ln c(B\cup J)\ge\theta(|A|+|J|)-O(q\ln R/R).
~~~

Combining this with the upper cost bound for $M$ proves the simultaneous assertion about additions.

Let $`\mu_B`$ denote the frequency law with density $`\prod_{a\in B}u_a/c(B)`$ relative to the uniform law. By Fourier inversion and expansion in erased sites, $`F_a(B)=\mathbb E_{\mu_B}w_a`$ for $a\notin B$. Dividing (9) by $`c(B)\ge\exp(-\theta |A|-O(q/L))`$ and using Jensen's inequality gives

~~~math
    \theta\sum_{a\notin A'}\mathbb E_{\mu_B}w_a
      \le\mathbb E_{\mu_B}\sum_{a\notin A'}\ln(1+t_0w_a)
      \le O(q\ln R/R).
~~~

The rows of $B\setminus A$ contribute at most $`|C\setminus A|=O(q/h)`$ further errors. For the active rows, nonnegativity of the relative entropy of $`\mu_B`$ with respect to the uniform law gives

~~~math
      \mathbb E_{\mu_B}\sum_{a\in B}S_a
            \le\mathbb E_{\mu_B}\sum_{a\in B}(-\ln u_a)
            \le-\ln c(B)=O(q).
~~~

Apply (8) under $`\mu_B`$ and use $`1-w_a\le\lambda S_a`$ to obtain $`\sum_{a\in A'}\mathbb E_{\mu_B}(1-w_a)=O(q\lambda/\rho)`$. Adding the $O(q/h)$ other active rows proves (2).

## A necessary jump after thinning

For the [test at the two evaluations](high-moments-of-rows-at-the-binary-collision-transition.md#two-evaluations-determined-by-the-full-count) take $\theta\to\ln 2$ as there and $`t_\pm=e^{v_*\pm 8/(L\ln L)}`$. The event law for $C$ is exactly the one in that test. Under failure of uniform growth, its proof gives

~~~math
   \frac{\mathbb E_+|C|-\mathbb E_-|C|}{q}
       \ge \frac12-\frac{(\ln2)^2}{4\cdot .49}-o(1).
~~~

Because $`t_\pm\to1`$, equations (2) and (7) imply for **either** statistic

~~~math
       T(B)=\frac1q\sum_a F_a(B)
            \qquad\text{or}\qquad
       T(B)=\frac{-\ln c(B)}{q\ln 2}
~~~

that

~~~math
      \boxed{\displaystyle
       \mathbb E_+ T(B)-\mathbb E_- T(B)
         \ge 1-\frac{(\ln2)^2}{2\cdot .49}-o(1)>\frac12.}
~~~

The second statistic stays bounded since the full mask has cost at most $q(\theta+\mathcal E)$. Both statistics ignore the erased rows and can use the same thinning probability at the two evaluations. The proof gives an upper bound on the number of label patterns and recovers their locations from a small sample. It still allows the two laws to concentrate on very different patterns. Excluding that change remains open.
