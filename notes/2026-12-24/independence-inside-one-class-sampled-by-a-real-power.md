# Independence inside one class sampled by a real power

## Which classes and which sizes

Use the [minimizers, widths and notation of the pair theorem](a-poisson-law-for-shared-positions-at-the-minimum-in-the-prime-cycle.md#a-test-using-ordinary-subsets) under failure of uniform ordinary growth. Thus $n=2^j$, $S=ns$ is the minimum log number of ordinary subset sums, $s\to0$, $L=\ln(1/s)$, and

~~~math
                  r=o(S),\qquad \ln(S/r)=o(L).
~~~

This is the [extended range at the same widths](a-power-saving-and-local-ratios-for-equal-subset-sums.md#the-range-with-a-specified-limit). For instance $r=\lfloor S e^{-\sqrt L}\rfloor$ works. Use any minimizing input along the common sequence in that theorem. Choose a set $I$ of $m=n-o(n)$ positions. At size $l$, group the $l$-subsets of $I$ by their sum in the prime cycle. For a fixed **real** $p\ge2$ put

~~~math
   a=\frac p{p-1},\qquad q=(s/a)^p,\qquad M=mq,\qquad
   P_l=\sum_F b_F^p,
~~~

where $`b_F=|F|`$ for each nonempty class $F$. Sample one class with probability $`b_F^p/P_l`$. In this class let $`\pi_T`$ be the fraction of its members containing $T$, write $`\pi_i=\pi_{\{i\}}`$ and put $`A=\sum_{i\in I}\pi_i^p`$. For integer $p$, this sampling is equivalent to choosing an ordered $p$-tuple of $l$-sets of equal sum uniformly. Given the class the sets are independent uniform members, and $A$ is the conditional mean size of their common intersection.

**Theorem.** One can choose $l\sim r$ so the following hold simultaneously for every fixed positive integer $k$.

~~~math
 \begin{aligned}
    P_{l-k}/P_l&=(1+o(1))q^k,
    \\ \mathbb E|A/M-1|^k&=o(1),
    \\ \mathbb E\sum_{(i_1,\ldots,i_k)\in I^k}
         |\pi_{\{i_1,\ldots,i_k\}}-\pi_{i_1}\cdots\pi_{i_k}|^p
                                &=o(M^k).
 \end{aligned}                                                       \tag{1}
~~~

For $p=2$ take $l=r$. For $p>2$ the choice can depend on the input, mask and $p$. A finite prescription for $l$ is given in the proof.

For integer $p$, write $C$ for the common intersection. For every deterministic $J\subseteq I$ with $`q|J|=O(1)`$ the law of $C\cap J$ is within $o(1)$ in total variation of independent inclusions of probability $q$. For three sets this is $q=8s^3/27$.

There is also a conclusion **given the particular class**. Draw $J$ independently and uniformly from sets of any prescribed size with $`q|J|=O(1)`$. Then

~~~math
    \boxed{\displaystyle
       \mathbb E_{F,J}\,d_{\rm TV}\left(
           \mathcal L(C\cap J\mid F,J),
           \bigotimes_{i\in J}{\rm Bernoulli}(\pi_i^p)\right)=o(1).}  \tag{2}
~~~

These class-dependent probabilities must be very uneven. Put $d=s(S/r)^{1/(2p-2)}$. In **every** class at most $ld^{p-1}=o(M)$ of $A$ can come from sites with $`\pi_i\le d`$, since $`\sum_i\pi_i=l`$. Yet at most $l/d=o(m)$ sites can have $`\pi_i>d`$. Thus almost all the expected overlap in a typical class must come from a vanishing fraction of the positions. The test (2) permits even sites forced in every member of the class.

## The moment at every real order

Uniformly for $u\asymp r$,

~~~math
                   \ln P_u=pu\ln(a/s)+o(r).                         \tag{3}
~~~

In particular $M\to\infty$ and $n s^2=o(r)$ by the [size and lifting conditions](a-poisson-law-for-shared-positions-at-the-minimum-in-the-prime-cycle.md#what-is-known-at-the-chosen-widths), including $s\gg (\ln j/j)^3$. Use the lift to a unit with $H=\ln M(\alpha)\sim s$. The notation $M(\alpha)$ denotes Mahler measure here. The subset classes are preserved exactly. Indeed in this extended range $n s^2/r=s e^{o(L)}\to0$ and the degree $D$ still satisfies $D\ln(20n)/r\ll s^{1/3}e^{o(L)}/L=o(1)$.

For the lower bound, use an interval of length $w=\lfloor au/H\rfloor=o(n)$ containing $w-o(w)$ sites of $I$, available by averaging disjoint intervals. The log number of subsets of size $u$ there is $u(1+\ln(a/H))+o(r)$. Their log number of sums is at most $au+o(r)$ by the [box estimate used for (5)](a-poisson-law-for-shared-positions-at-the-minimum-in-the-prime-cycle.md#concentration-under-the-squared-coefficient). Hölder gives (3) from below since $a(p-1)=p$.

For the upper bound use the characters $`z_i`$, sum $X$ and elementary symmetric polynomial $`E_u`$ from the same proof. The Fourier coefficients of $`E_u`$ are the class sizes. Hausdorff–Young, interpolating the integral bound for a single coefficient with Parseval, gives

~~~math
       P_u^{1/p}\le\|E_u\|_a.
~~~

For every fixed $`0<\lambda<1`$, Cauchy's coefficient bound at radius $\lambda H/a$ gives

~~~math
     |E_u|^a\le (a/(\lambda H))^{au}
               \exp\big(\lambda H |X|+O(nH^2)\big).
~~~

By [the power saving below the transition](a-power-saving-and-local-ratios-for-equal-subset-sums.md#the-range-with-a-specified-limit), the integral of the exponential costs $\exp(o(r))$. Indeed the finite angular net at a slightly larger fixed activity below $H$ costs $`O_\lambda(1)`$ in the logarithm, and $nH^{1+\delta}/r=s^\delta e^{o(L)}\to0$ for every fixed $\delta>0$. Let $\lambda$ increase to one to obtain (3).

For each fixed $p>2$ a class sampled at $u\asymp r$ therefore satisfies

~~~math
        \ln b_F=u\left(\ln(a/s)-\frac1{p-1}\right)+o(r)              \tag{4}
~~~

in probability and in mean. Indeed apply (3) at $p$ and $p\pm h$ for fixed small $h>0$. The derivative of $p\ln(p/(p-1))$ is $\ln a-1/(p-1)$. Convex secants give convergence of the mean on this scale, and exponential Markov bounds give exponentially small tails at any fixed tolerance times $r$.

## Locating consecutive ratios

Write $`R_u=m P_{u-1}/P_u`$. At level $u$ and for a tuple $\mathbf i$ of indices let $`\pi_{\mathbf i}`$ denote inclusion of its underlying set. Summing only on tuples of distinct indices gives

~~~math
    \mathbb E_u\sum_{\mathbf i\ {\rm distinct}}\pi_{\mathbf i}^p
       =\frac1{P_u}\sum_{\mathbf i\ {\rm distinct}}P_{u-k}(I\setminus\mathbf i)
       =(1+o(1))R_u\cdots R_{u-k+1}.                                \tag{5}
~~~

Here $\mathbf i$ has length $k$. Indeed each forced set can be removed from every member containing it, translating their sum. For $k=1$ the bounds are $`(1-p(u-1)/m)R_u`$ and $`R_u`$. Deleting one site from classes at level $u-1$ loses at most $`p\pi_i b_F^p`$ in each class by $1-(1-x)^p\le px$. Sum this loss over the sites. For fixed $k$ the same argument with a union bound costs at most a fraction $pk(u-k)/m$ averaged over the distinct tuples. The falling factorial of order $k$ is asymptotic to $m^k$.

For each individual class and any $k$, repetitions now allowed, write $`B_{\mathbf i}=\prod_{j=1}^k\pi_{i_j}`$. If $D$ is a uniform member, Jensen gives

~~~math
    \sum_{\mathbf i}\pi_{\mathbf i} B_{\mathbf i}^{p-1}
       =\mathbb E_D\left(\sum_{i\in D}\pi_i^{p-1}\right)^k
       \ge A^k=\sum_{\mathbf i} B_{\mathbf i}^p.
~~~

For $x,y\ge0$ and $p\ge2$,

~~~math
                  x^p\ge y^p+p y^{p-1}(x-y)+|x-y|^p.
~~~

For $x\ge y$ integrate $(y+t)^{p-1}\ge y^{p-1}+t^{p-1}$, and for $x\le y$ integrate $y^{p-1}-(y-t)^{p-1}\ge t^{p-1}$. Consequently

~~~math
   \boxed{\displaystyle
       \sum_{\mathbf i}\pi_{\mathbf i}^p
        \ge A^k+\sum_{\mathbf i}|\pi_{\mathbf i}-B_{\mathbf i}|^p .}   \tag{6}
~~~

For $k=2$, (5), (6) and Jensen imply

~~~math
       (1-p(u-1)/m)^2 R_u^2\le R_u R_{u-1}+R_u .
~~~

Thus $`R_u/M\le(1+o(1))R_{u-1}/M+o(1)`$ uniformly on the indicated range. By (3), the sum of $`\ln(R_u/M)`$ over any subinterval of $[r,2r]$ is $o(r)$ uniformly, by telescoping.

Fix $`0<\delta<1/4`$ and an integer $h\ge1$. In $[r,(1+\delta)r]$ take an early index $v$ in the first third with $`R_v/M\le1+\delta`$ and a late one in the last third with $`R_u/M\ge1-\delta`$. Both exist eventually by telescoping. Take the first $l\ge v+h$ with $`R_l/M\ge1-\delta`$. Each of $`R_{l-j}/M`$ for $0\le j\le h$ is at least $1-\delta-o(1)$ by iterating the one-step inequality backwards. Each is at most $1+\delta+o(1)$ by the definition of the first crossing and forward iteration for the first $h$ steps from $v$. This gives the desired ratios by a diagonal choice. Explicitly take the largest integer $4\le h\le\lfloor\ln r\rfloor$ for which some $l\in[r,(1+1/h)r]$ satisfies $`|R_{l-j}/M-1|\le 2/h`$ for $0\le j\le h$, then take the first such $l$. This $h$ tends to infinity. For $p=2$ use [the adjacent pair ratio in the extended range](a-power-saving-and-local-ratios-for-equal-subset-sums.md#the-range-with-a-specified-limit) directly.

## Equality in the moment comparison

At the chosen size, (5) gives $(1+o(1))M^k$ for every fixed $k$. Tuples with fewer distinct entries contribute $`O_k(\sum_{j<k}M^j)=o(M^k)`$, grouping by equality patterns. Since $`\mathbb E_l A\sim M`$, Jensen and (6) imply $`\mathbb E_l A^k\sim M^k`$ and the last assertion of (1). All even centered moments after division by $M$ therefore tend to zero, proving (1).

For fixed $k$ the forced-set bound also holds uniformly for **each** distinct tuple,

~~~math
              \mathbb E_l\pi_{\mathbf i}^p=(1+o(1))q^k.              \tag{7}
~~~

Indeed deleting $k$ sites from level $l-k$ changes the vector of class sizes in $\ell^p$ norm by at most $`kP_{l-k-1}^{1/p}`$, by removing one site at a time and translating the remaining sum. This is $`o(P_{l-k}^{1/p})`$ by (1). Apply the first identity in (5) before summation.

When $p$ is an integer, the left side of (7) is the inclusion probability for the common intersection. For deterministic $J$ the [truncated inclusion-exclusion argument](a-poisson-law-for-shared-positions-at-the-minimum-in-the-prime-cycle.md#from-prescribed-matches-to-their-law) gives the stated conclusion, since only fixed orders are required.

For (2) use (1) and Hölder on classes and index tuples, with $`|x^p-y^p|\le p|x-y|(x^{p-1}+y^{p-1})`$. This gives

~~~math
     \mathbb E_l\sum_{\mathbf i}|\pi_{\mathbf i}^p-B_{\mathbf i}^p|
                                                        =o(M^k).
~~~

A random test $J$ contains any given distinct tuple with probability at most $`(|J|/m)^k=O(M^{-k})`$. Thus on averaging over the class and the test, the sum of the absolute discrepancies in all order-$`k`$ inclusion probabilities is $o(1)$. For both laws the expected sum of order-$`k`$ inclusion probabilities over unordered sets is at most $C^k/k!+o(1)$ for a common $`C>\sup q|J|`$, by (7). For point probabilities at sets of size $i$ truncate inclusion-exclusion after $j$ additional sites. The total discrepancy of the retained terms tends to zero for fixed $i,j$, since each term of order $i+t$ occurs $\binom{i+t}i$ times. The total expected truncation error is at most $2C^{i+j+1}/(i!(j+1)!)+o(1)$. Let $j$ tend to infinity, then truncate the range of $i$ by the bounded first moments. This proves (2).

## A negative covariance forced by deletion

Here $p>2$ is fixed. To obtain an exact comparison across levels, use **all** masks of size $`m_u=n-2r+u`$ for $r\le u\le2r$. Give each pair $(I,F)$ consisting of one such mask and one class at size $u$ probability proportional to $`b_F^p`$. Write $`\mathbb E_u`$ and $`\mathop{\mathrm{Cov}}_u`$ for this distribution. With $A$ defined in each class as before, one must have

~~~math
   \boxed{\displaystyle
     \frac1r\sum_{u=r+1}^{2r}
        \frac{-\mathop{\mathrm{Cov}}_u(A,\ln b_F)}{\mathbb E_u A}
        \ge \frac{\ln(S/r)}{p-1}-O_p(1).}                            \tag{8}
~~~

In particular this average diverges. The concentration in (1) controls relative deviations at selected levels on a fixed mask.

Let $`W_u`$ be the average of $`P_u(I)`$ over masks of size $`m_u`$. Both (3) and the mean formula of (4) hold with the new sampling by uniformity, with $`W_u`$ replacing $`P_u`$ in (3). Write $`a_u=\mathbb E_u A`$. Sample a triple $(I,F,i)$ with probability proportional to $`b_F^p\pi_i^p`$. The members of $F$ containing $i$ become an entire class of size $`b_F\pi_i`$ in $`I\setminus\{i\}`$ at level $u-1$. Each such smaller class has exactly $`n-m_u+1`$ possible extensions of the triple, one per outside site. Hence it has exactly the preceding level's law after deletion, and

~~~math
       a_u=m_u W_{u-1}/W_u,\qquad
       \mathbb E_u\ln b_F-\mathbb E_{u-1}\ln b_F
        = -\frac{\mathop{\mathrm{Cov}}_u(A,\ln b_F)}{a_u}
              +\mathbb E_{\rm triple}[-\ln\pi_i] .
~~~

Under the triple law, $`\mathbb E_{\rm triple}\pi_i^{1-p}=u/a_u`$ since $`\sum_i\pi_i=u`$. Jensen bounds the final term by $`\ln(u/a_u)/(p-1)`$. Summing, the mean change of log size per level is $\ln(a/s)-1/(p-1)+o(1)$ by (4). Also

~~~math
       \frac1r\sum_{u=r+1}^{2r}\ln(u/a_u)
          = \ln(r/n)+p\ln(a/s)+O(1)
          = (p-1)L-\ln(S/r)+O_p(1)
~~~

by telescoping the $`W_u`$. This proves (8). Thus a uniform upper bound on the normalized negative covariance in this finite experiment for even one fixed $p>2$ would suffice for uniform exponential growth. We do not have such a bound.

## Large intersections come from rare classes

Return to a fixed mask and set $l=r$. Fix $p\ge2$ and take $k\sim\theta r$ with $`0<\theta<1`$. Consider

~~~math
           W_k(F)=\sum_{T\subseteq I,\ |T|=k}\pi_T^p,\qquad
                          d=\ln(S/r).
~~~

For integer $p$ this is the expected value of $`\binom{|C|}k`$ given the class. The comparison with its unconditional mean changes dramatically at this size. For **every** class,

~~~math
       \ln\frac{W_k(F)}{\mathbb E W_k(F)}
              \le (p-1)(rL-\ln b_F)-kd+O_p(r).                       \tag{9}
~~~

In particular for $p>2$ on the typical classes from (4) the ratio is at most $`\exp(-kd+O_p(r))`$. A draw biased by the number of common $k$-sets therefore sees very different classes.

Indeed deleting a fixed $k$-set leaves a mask of size $n-o(n)$ and subset size $r-k\asymp r$. The exact identity in (5) and the uniform estimate (3) give

~~~math
        \ln\mathbb E W_k=\ln\binom mk-pk\ln(a/s)+o(r)
                =-(p-1)kL+kd+O_p(r).
~~~

Meanwhile $`b_F\pi_T`$ is bounded by the largest class on the reduced mask. That largest size is at most $\exp((r-k)L+O(r))$ by (3) at order two. Combining this with $`\sum_{|T|=k}\pi_T=\binom rk`$ gives (9).

There is a stronger bound after averaging. Give the pairs $(F,T)$ with $`|T|=k`$ probability proportional to $`(b_F\pi_T)^p`$ and denote expectation by $`\mathbb E_*`$. This gives the class law biased by $`W_k(F)`$. We have

~~~math
            \boxed{\displaystyle
                \ln\mathbb E_* b_F\le rL-kd+O_p(r).}                 \tag{10}
~~~

Indeed the denominator is $`P_r\mathbb E W_k`$, with log $`prL-(p-1)kL+kd+O_p(r)`$. The numerator satisfies

~~~math
   \begin{aligned}
      \sum_{F,T} b_F(b_F\pi_T)^p
          &\le \big(\max_{F,T} b_F\pi_T\big)^{p-1}
                         \binom rk\sum_F b_F^2
       \\ &\le \exp\big((p-1)(r-k)L+2rL+O_p(r)\big)
   \end{aligned}
~~~

by the reduced-mask bound and (3) at order two. Subtraction proves (10).

For every fixed $B>0$, a constant $`C_{p,B}`$ can therefore be chosen such that

~~~math
                 \ln b_F\le rL-kd+C_{p,B}r
~~~

except with probability at most $e^{-Br}$ under the biased law, by Markov's inequality. For integer $p\ge2$ this also holds under ordinary conditioning on $`|C|\ge k`$, increasing the constant if necessary. Indeed $`\mathbf1_{|C|\ge k}\le\binom{|C|}k\le2^r\mathbf1_{|C|\ge k}`$, so the conditional expectation of $`b_F`$ is at most $`2^r\mathbb E_* b_F`$.

For $p>2$ the displayed event has probability at most $`\exp(-(p-2)kd+O_{p,B}(r))`$ under the original class law. Bound $`b_F^{p-2}`$ on the event and use (3) at orders two and $p$. Thus the class sizes forced by large intersections lie in an exponentially rare part of that law.
