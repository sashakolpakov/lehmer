# What two intervals contribute to the four-signing probability

## A lower bound at and around three times the log count

Use the [four-signing experiment](a-test-using-four-signings-of-the-same-list.md#a-single-probability-in-the-prime-cycle) under failure of uniform growth, at any minimizing inputs on the retained bands. Thus $S$ is the log number of ordinary sums, $I$ is a list of $m$ positions with repetitions allowed, and $`N_I`$ counts its balanced returning signings. Write $`E_I`$ for the number of quadruples of such signings with componentwise product one. Under the law proportional to $`N_I`$ put

~~~math
 Q_I=E_I/N_I^3,\qquad R_{m,\theta}=\mathbb E Q_I^\theta,\qquad
 P_m=R_{m,1},\qquad L=\ln2,\quad \lambda=\ln(4/3).
~~~

Take even $m$ with $S/m\to a\in(0,L)$. Then

~~~math
 \boxed{\displaystyle
 \liminf P_m^{1/m}\ge
 \begin{cases}
   e^{-a} & 0\lt a\le1/4,
   \\ e^{3a-1}/(4a) & 1/4\le a\le1/2,
   \\ e^a/2 & 1/2\le a\lt L .
 \end{cases}}                                                       \tag{1}
~~~

The minimum is $3/4$, attained by this bound only at $a=1/3$. In the open middle interval except at $1/3$ it strictly exceeds the [typical value](a-test-using-four-signings-of-the-same-list.md#the-probability-given-the-list) of $`Q_I^{1/m}`$. Thus there the lists outside a fixed neighborhood of the typical value have exponentially small probability and contribute almost all of $`P_m`$.

At $a=1/3$ a family of probability $\exp(-m(\lambda-L/3)+o(m))$ already contributes at least $(3/4)^m\exp(-o(m))$. It uses **two thirds of the slots in the first half of the positions**, with $`Q_I^{1/m}\ge 2^{-1/3}-o(1)`$ on that family.

In the [bounds for arbitrary weights (1)](the-fourth-moment-of-arbitrary-weights-on-the-returning-signings.md#a-test-allowing-any-subfamily-on-each-list), we have $`P_m\le C_m\le B_m`$. Thus at $a=193/807$ all three lower limits of the $`m`$th roots are at least $e^{-193/807}$, and at $a=1/3$ they are at least $3/4$. The first branch of (1) agrees with the exact value throughout $`0<a\le193/1000`$ there.

## Allocating the slots

Choose one or two prices $`z_j\in(0,L)`$ with positive weights $`y_j`$ such that $`\sum y_j=1`$, $`\sum y_j z_j=a`$. Use consecutive intervals with fractions $`x_j=y_j z_j/a`$ of the positions, and prescribe fractions $`y_j`$ of the slots in them. Round the position counts $`n_j`$ and even slot counts $`m_j`$ with bounded errors preserving the totals. Put

~~~math
       D(y\Vert x)=\sum_j y_j\ln(y_j/x_j),\qquad
       f(z)=\min\{z,\lambda,L-z\}.
~~~

The count prescription has probability $\exp(-mD(y\Vert x)+o(m))$. Within it a family of the **same probability exponent** satisfies

~~~math
                  \frac1m\ln Q_I\ge-\sum_j y_j f(z_j)-o(1).          \tag{2}
~~~

Indeed work at the [fitted unit](the-threshold-for-intersections-of-zero-subrelation-sums.md#information-in-one-signed-list) of degree $d$ and log measure $H\sim S/n$. Thus $`S_j=n_j H\sim x_j S`$, $`S_j/m_j\to z_j`$ and $`d\ln(6n)=o(S_j)`$. With independent uniform positions and fair signs, balance and return cost $S+o(S)$ in negative log probability, or $`S_j+o(S)`$ on interval $j$, by the [return exponent](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers). Requiring separate balanced returns and using the multinomial probability of the prescription gives the asserted probability lower bound after conditioning.

For the upper bound, a global return allows only $\exp(o(S))$ vectors of interval totals by the [boundary value argument](replicas-of-a-quadruple-of-signings-over-a-common-list.md#signing-counts-after-combining-the-intervals). Even ignoring balance, each prescribed total on interval $j$ has probability at most $`\exp(-S_j+o(S))`$. Indeed writing $`X_j(b)`$ for the mean of the character $b$ over the powers in that interval, Fourier inversion bounds this probability by the uniform mean of $`|X_j(b)|^{m_j}`$. Since $`m_j`$ is even this is the return probability with exactly half the signs positive, at the same exponent. The interval draws are independent given the allocation, so summing over the allowed totals proves the upper bound.

Under the separate balanced returns the interval lists have independent laws proportional to their local counts $`N_j`$. The [interval signing estimates](the-cube-root-of-the-number-of-four-signing-relations.md#combining-the-intervals) give

~~~math
 \ln N_j=m_j L-S_j+o(S),\qquad
 \ln(E_j/N_j^3)\ge-m_j f(z_j)-o(S)
~~~

in probability. For the first estimate the log likelihood ratio of the positions to uniform is $`\ln N_j-m_j L+S_j+o(S)`$. Its expectation is $o(S)$, and its negative part has expectation at most one by the likelihood ratio bound. For the second estimate use $`E_j\ge\max(N_j^2,N_j^4/2^{m_j})`$ and, when $`f(z_j)=\lambda`$, the [weighted pair bound (11)](a-test-using-four-signings-of-the-same-list.md#a-weighted-count-of-pairs). Its upper tail estimate for the denominator transfers to the interval law by the $o(S)$ divergence of the positions from uniform, as in the cited interval proof. Here $`m_j/S_j>1/L`$ with a fixed margin eventually, and the middle case has $`z_j\le\ln(3/2)`$.

Concatenation gives $`E_I\ge\prod E_j`$ and $`N_I\ge\prod N_j`$. The ratio $`N_I/\prod N_j`$ has expectation at most $\exp(o(S))$ under the separate returns, since summing the numerator over their lists is bounded by the global count with the same allocation. This uses the matching probability exponents above. Markov's inequality gives (2) in probability under separate returns. Keeping these lists in the lower bound for the original law proves the family assertion.

## The two-interval bound for every higher moment

For every fixed $\theta\ge1/2$, put $F(z)=\ln z-\theta f(z)$ on $(0,L]$. Write $\widehat F$ for its least concave majorant. Then

~~~math
             \boxed{\displaystyle
       \liminf\frac{\ln R_{m,\theta}}m\ge\widehat F(a)-\ln a.}         \tag{3}
~~~

Indeed (2) gives the bound $`\sum_j y_j F(z_j)-\ln a`$. The chords below give the majorant with just two prices, using limits from below for $L$. On a chord $[u,v]$ use $`y_1=(v-a)/(v-u)`$ and $`y_2=1-y_1`$. Off the chords use a single price $a$.

* For $1/2\le\theta\le1$ replace $F$ by chords on

~~~math
 \left[\frac{1-(3/4)^\theta}{\theta},
                  \frac{(4/3)^\theta-1}{\theta}\right],\qquad
 \left[\frac{1-(2/3)^\theta}{\theta},
                  \frac{(3/2)^\theta-1}{\theta}\right].
~~~

* For $`1\le\theta\le\theta_*`$ use the single chord

~~~math
      \left[\frac{1-2^{-\theta}}{2\theta},
                    \frac{2^\theta-1}{2\theta}\right],
       \qquad 2^{\theta_*}-1=2\theta_* L,\quad \theta_*>1 .
~~~

* Above $`\theta_*`$ use $[L/v,L]$ with $v>1$ solving $v-1-\ln v=\theta L$.

For verification, $F$ is the maximum of $\ln z-\theta z$, $\ln z-\theta\lambda$ and $\ln z+\theta z-\theta L$. The first two chords are the common tangents of consecutive branches. They do not overlap in their interiors since $(4/3)^\theta+(2/3)^\theta\le2$ by concavity of the power. For $\theta\ge1$ the reverse inequality says the common tangent of the outer branches dominates the middle branch, by maximizing the middle branch minus the tangent. This tangent gives the second case until its right contact reaches $L$.

Thereafter the tangent of the first branch through $(L,\ln L)$ has the indicated left contact. Its slope is at most $1/L+\theta$ since $2^\theta\ge1+2\theta L$, so it dominates the last branch. It dominates the middle branch precisely when $\ln(v/(1+\ln v))\le\theta\lambda$ upon maximizing over $z>0$. This holds at the transition and persists since $v\ge3$ there and

~~~math
 \frac{d\ln(v/(1+\ln v))}{d(v-1-\ln v)}
   =\frac{\ln v}{(1+\ln v)(v-1)}\le\frac1v<\lambda/L .
~~~

Indeed $`\theta_* L>1`$ since $`e<3`$. Thus the replacements are concave majorants and are minimal by their endpoint values. At $\theta=1$ the chord has slope three from $1/4$ to $1/2$, giving (1). The lower bound concerns the contribution of these allocations. It leaves open extra contributions from other lists.
