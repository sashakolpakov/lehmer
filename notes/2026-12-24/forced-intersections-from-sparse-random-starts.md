# Forced intersections from sparse random starts

## An upper bound at fractional orders

Use the [chosen prime widths and the lift to a unit](a-power-saving-and-local-ratios-for-equal-subset-sums.md#the-range-with-a-specified-limit) under failure of exponential growth. Use any minimizing input at these widths. Thus $S=ns$ is the log number of ordinary subset sums, $s\to0$ and $L=\ln(1/s)$. Take an integer size $r$ with

~~~math
        d=\ln(S/r)>0,\qquad (\ln L)^7=o(d),\qquad
                           d/L\longrightarrow b\in[0,1/3].
~~~

At $b=1/3$ assume also $S s^{1/3}/L=o(r)$, which holds for $r=\lfloor S s^{1/3}\rfloor$. At $b=0$ one can take $d=L^{9/10}+o(1)$. For a set $I$ of $n-o(n)$ positions let $F$ run through the classes of $r$-subsets of $I$ with equal sums and let $`b_F=|F|`$. The lift to a nontorsion unit $\alpha$ of log Mahler measure $H\sim s$ preserves these classes.

In this note assume the [fourth moment of the contracting projection](a-large-progression-of-angular-shifts-from-additive-energy.md#statement) satisfies $\rho\ge (\ln(1/H))^{-4}$. For every fixed $`0<\nu<1`$ put $\tau=\nu d/L$. Then

~~~math
          \boxed{\displaystyle
             \ln\sum_F b_F^{1+\tau}
                  \le r(L+d)+\tau rd+o(rd).}                         \tag{1}
~~~

When $b=0$ the last two terms together are $o(rd)$. The point of (1) is that one can take the fractional order as close as desired to $1+d/L$ in relative distance from one.

## Random starts carrying independent uniform offsets

Take the [box of angular shifts (1)–(2)](a-large-progression-of-angular-shifts-from-additive-energy.md#statement), writing $\mathcal B$ for its distinct integer offsets, $`B=|\mathcal B|`$, $m$ for its distinguished shift, and $h$ for the log mass after the deletion step of the [several-shift estimate](a-power-saving-from-several-angular-shifts.md#controlling-linear-combinations-of-the-shifts). Thus

~~~math
     \ln B=L+o(L),\qquad h\ge H\exp(-O((\ln L)^7)).
~~~

We can take $N\ge n+\max\mathcal B$ a multiple of $m$ with $N\sim n$. Indeed there are at most $D$ occupied cells, for $D$ the degree of $\alpha$. Since $`m h_c\le\epsilon_0`$ for each cell mass, $`m/\epsilon_0\le D/h`$. With the notation of the box, $`m_i/\epsilon_i\le m/\epsilon_0`$ and $`T_i\epsilon_i\le1`$. Thus

~~~math
      m+\max\mathcal B\ll (1+(\ln L)^6)D/h=o(n)
~~~

by $D\ln(20n)\ll ns^{4/3}/L$.

At each of $N$ consecutive integer starts beginning at $-\max\mathcal B$, draw an independent Poisson count of mean $t=r/N$. Place every occurrence at its start plus an independent uniform offset in $\mathcal B$. Let $Y$ be the sum of the corresponding powers of $\alpha$ and let $R$ be the total count. Conditional on $R=r$, these are $r$ independent draws, and each position of $[0,n)$ has probability $1/N$ in one draw. Thus each class of sum $y$ satisfies

~~~math
                   \mu(y):=\Pr(Y=y\mid R=r)\ge r! b_F/N^r.            \tag{2}
~~~

Apply the [selection rule (5) and estimates (8)–(10)](a-power-saving-from-several-angular-shifts.md#processing-the-starts) with all signs positive, translating the interval of starts to zero. This common translation multiplies the sum by a fixed unit. The rule processes starts in a fixed order and sees only counts. Let $U$ count the unselected occurrences. Conditional on the counts, the selected sum has maximum point mass at most $`(C_1/B)^{R-U}`$ with $`C_1`$ absolute. Independent addition of the unselected sum preserves this upper bound. By convexity of the sum of powers of the point masses,

~~~math
          \sum_y\mu(y)^{1+\tau}
                  \le (C_1/B)^{\tau r}
                          \mathbb E[e^{\omega U}\mid R=r],
          \qquad \omega=\tau\ln(B/C_1)=(\nu+o(1))d .                 \tag{3}
~~~

We bound this last expectation using how the selection rule depends on previously processed counts.

## Charging a failure before seeing its count

At start $j$, test the rule for its first occurrence **before** reading the Poisson count $`K_j`$. Write $`D_j=1`$ for failure and zero otherwise, including this test even at empty starts. Failure persists at all later updates at the same time because the covariance only increases. Consequently all starts with $`D_j=1`$ belong to the final set of failed starts in the cited estimate (10). By that estimate and the determinant bound (8), for every realization,

~~~math
                \sum_j D_j\le R H^{-1}\exp(O((\ln L)^7)).             \tag{4}
~~~

Let $`U_j`$ be the actual number unselected there. Given the past, $`K_j`$ has its original Poisson law. For $`D_j=1`$ use $`U_j\le K_j`$. Otherwise use $`U_j\le(K_j-1)_+`$. Since $t e^\omega=o(1)$, we obtain

~~~math
   \mathbb E[e^{\omega U_j}\mid\text{past}]
                    \le\exp(t e^\omega D_j+C t^2 e^\omega).
~~~

For the second case the increase over one is at most $`\sum_{k\ge2}e^{(k-1)\omega}t^k/k!\ll t^2 e^\omega`$. Iterating the conditional inequality gives

~~~math
           \mathbb E\exp\left(\omega U-t e^\omega\sum_j D_j
                              -CN t^2e^\omega\right)\le1 .
~~~

Restrict to $R=r$ and use (4). The cost in the exponent for the sum of the $`D_j`$ is at most $r\exp(-(1-\nu+o(1))d)=o(r)$ since $t/H=(1+o(1))e^{-d}$. The other cost is also $o(r)$. As $\Pr(R=r)\gg r^{-1/2}$, this proves

~~~math
                  \ln\mathbb E[e^{\omega U}\mid R=r]=o(r).
~~~

Combine (2) and (3). Using Stirling and $\ln(N/r)=L+d+o(1)$ gives

~~~math
       \ln\sum_F b_F^{1+\tau}
           \le(1+\tau)r(L+d+O(1))-\tau r(L+o(L))+o(r).
~~~

Since $\tau L=\nu d$, this proves (1).

## The class conditioned on a large overlap

Fix a real $p\ge2$ and $k\sim\theta r$ with $`0<\theta<1`$. Take a pair $(F,T)$, where $T$ is a $k$-set of sites and $F$ is a class at size $r$, with probability proportional to $`c_{F,T}^p`$, where $`c_{F,T}`$ counts the members of $F$ containing $T$. Define $`\gamma_p=1`$ for $p>2$ and $`\gamma_2=1-b^2`$. We prove

~~~math
      \boxed{\displaystyle
        \gamma_p(r-k)L-o(rL)\le\ln b_F
             \le \min\{(1+b)(r-k),r-bk\}L+o(rL)}                    \tag{5}
~~~

in probability. For $b=0$ this determines the leading term. For integer $p$ the same assertion holds for a uniform ordered $p$-tuple of equal-sum sets conditional on at least $k$ sites in their common intersection.

Here are the estimates used at the two sizes. For every fixed $p\ge2$ and $u\asymp r$, on every mask of size $n-o(n)$ the sum of the $p$-th powers of class sizes has log $`puL+O_p(r)`$. This follows from the [real-order argument (3)](independence-inside-one-class-sampled-by-a-real-power.md#the-moment-at-every-real-order), taking a fixed exponential parameter below $1-b$ in the [extended integral estimate (5)](a-power-saving-and-local-ratios-for-equal-subset-sums.md#the-range-with-a-specified-limit). The lower box bound still applies since $D\ln(20n)=o(r)$. With $T$ fixed the nonzero $`c_{F,T}`$ are precisely the class sizes on $I\setminus T$ at size $r-k$. Hence

~~~math
  \ln\sum_{F,T}c_{F,T}^p=p(r-k)L+k(L+d)+O_p(r),
   \qquad \max_{F,T}\ln c_{F,T}\le(r-k)L+O(r)
~~~

where the maximum uses positive counts. For any $v>0$, using $`\sum_T c_{F,T}=\binom rk b_F`$ gives

~~~math
      \sum_{F,T} b_F^v c_{F,T}^p
             \le(\max c_{F,T})^{p-1}\binom rk\sum_F b_F^{1+v}.
~~~

At $v=1$ this gives $`\ln\mathbb E_* b_F\le rL-kd+O_p(r)`$, proving the second upper estimate by Markov's inequality.

For $b=0$, subtract the logarithm of the denominator at $v=\tau$ and apply (1) to get

~~~math
             \ln\mathbb E_* b_F^\tau
                       \le(r-k)d+o(rd).
~~~

Markov's inequality gives the upper bound $(r-k)L/\nu$ at every fixed positive tolerance times $rL$, with failure probability $\exp(-\Omega(rd))$. Let $\nu$ increase to one.

For $b>0$, take any fixed $`0<v<b/(1+b)`$. The [entropy inequality for every source](recovering-sparse-subsets-from-many-angular-shifts.md#an-entropy-inequality-for-every-source) gives, at size $u=r$ or $u=r-k$ and on either mask,

~~~math
             \ln\sum_G |G|^{1+v}\le (1+b)uL+o(rL),                   \tag{6}
~~~

where $G$ runs through the corresponding classes. Indeed the log sparsity ratio $\ln(nH/u)$ equals $bL+o(L)$ for both sizes. One can use the bound for the full interval, since restricting the mask only decreases each class size. Equivalently, take the source with class law proportional to $`|G|^{1+v}`$ and uniform within a class. The log moment in (6) equals the entropy of the source plus $v$ times its entropy conditional on the sum.

Using (6) at size $r$ in the numerator bound yields

~~~math
                \ln\mathbb E_* b_F^v\le b(r-k)L+o(rL).
~~~

Apply Markov's inequality and let $v$ increase to $b/(1+b)$ to obtain the first upper estimate in (5). For each fixed tolerance the failure probability decays exponentially in $rL$.

For the lower bound when $p>2$, the second moment bound on the reduced mask shows that $`\ln c_{F,T}<(r-k)L-\epsilon rL`$ has probability at most $`\exp(-(p-2)\epsilon rL+O_p(r))`$. At $p=2$ with $b=0$ use the same argument with the first moment instead of the second. Indeed $`\ln\binom{|I|-k}{r-k}=(r-k)L+o(rL)`$.

Finally let $p=2$ and $b>0$. At each fixed $T$ use (6) on the reduced mask. The conditional probability of $`\ln c_{F,T}\le x(r-k)L`$ is bounded by

~~~math
        \frac{e^{(1-v)x(r-k)L}\sum_F c_{F,T}^{1+v}}
             {\sum_F c_{F,T}^2}
            \le\exp\big(((1-v)x+b-1)(r-k)L+o(rL)\big).
~~~

For every $`x<1-b^2`$ one can choose $`v<b/(1+b)`$ sufficiently close to the endpoint that the exponent is strictly negative on the scale $rL$, uniformly over $T$. This proves the lower bound since $`b_F\ge c_{F,T}`$.

For integer $p$ the number of choices of a distinguished common $k$-set on an eligible tuple lies between one and $\binom rk\le2^r$. Removing this bias costs at most $2^r$ in the probability bounds, preserving convergence. For $b=0$ the proof also gives $`\ln(b_F/c_{F,T})=o(rL)`$ in probability. Thus a fraction $\exp(-o(rL))$ of the members of the resulting class can be required to contain the same $k$ positions.
