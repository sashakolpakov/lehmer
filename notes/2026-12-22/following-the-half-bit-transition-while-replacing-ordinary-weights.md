# Following the half-bit transition while replacing ordinary weights

One issue in a [comparison at a fixed mean](the-first-drop-after-replacing-single-powers-by-signed-pairs.md) is that the transition could move as the proportion of pairs increases. Here we keep the information from a fresh ordinary bit at exactly one half throughout. Under failure of uniform exponential growth the resulting transition would be sharp even at the scale of ordinary sampling fluctuations, for almost all proportions of pairs. This gives a test involving only the two integer sample counts and overlaps.

## The moving test

Use the [two types of weights](the-transition-with-both-sample-counts-fixed.md#statement) on the list $`y_i=x^i`$, $`0\le i<n`$, at an $n$-bit prime. Each weight uses a single fair bit. The two counts of ordinary and signed-pair weights are independent Poisson with means $a,b$. Use bits for entropy and write $g$ for the mean entropy of the sum given the lists, and $`j_1,j_2`$ for its partial derivatives. These are the informations from one more ordinary bit or pair bit respectively.

For any $b$ where possible, choose $a=a(b)>0$ to satisfy

~~~math
                         j_1(a(b),b)=1/2.                            \tag{1}
~~~

Write $N(b)=a(b)+b$. For deterministic counts $k,l$ write $F(k,l)$ for the mean overlap with a fresh ordinary translate. It is computed by averaging

~~~math
        \frac1n\sum_{i=0}^{n-1}\min\left(1,\frac{r(Z+x^i)}{r(Z)}\right)
~~~

on a uniform word of sum $Z$, where $r$ counts words on the sampled list giving a specified sum.

**Consequence of failure.** If there is no fixed positive exponential lower bound for the ordinary subset count at order at least $n$, then there are inputs of order greater than $p^{1/3}$ and scales $Q\to\infty$ with $Q=o(n)$ satisfying the following. Let $`0<\alpha<\beta<1`$ be arbitrary fixed constants.

* Equation (1) has a unique solution on $[\alpha Q,\beta Q]$ for large inputs, and $N(b)/Q\to1$ uniformly.
* Outside a set of $b$ of length $o(Q)$ in this interval, let $N=N(b)$. For any fixed $R,\epsilon>0$, uniformly over the integer counts with

~~~math
    |k-a(b)|,\ |l-b|\le R\sqrt N,\qquad |k+l-N|\ge\epsilon\sqrt N ,
~~~

we have

~~~math
       \boxed{\displaystyle
                     F(k,l)=1_{\{k+l>N\}}+o(1).}                    \tag{2}
~~~

In particular an excess of $\epsilon\sqrt N$ in **either** count gives overlap tending to one, and a shortfall gives overlap tending to zero when the other count is held at its rounded mean. On these same portions of the interval,

~~~math
 \boxed{\displaystyle
  j_1(a(b)+s\sqrt N,b+t\sqrt N)\longrightarrow\Phi(-s-t),\qquad
       -\sqrt N\,\partial_a j_1(a(b),b)\longrightarrow
                         \frac1{\sqrt{2\pi}} .}                      \tag{3}
~~~

Here $s,t$ are fixed real numbers and $\Phi$ is the standard normal distribution function. The same conclusions hold for $`j_2`$. In fact $a'(b)\to-1$ there. These results concern the sample counts. They assert no normal law for the locations of the subset sums in the prime cycle.

## The half-bit equation as a maximum

For a finite list of powers, $`j_1(a,b)`$ is strictly decreasing in $a>0$. Indeed its negative derivative is the mean drop in fresh information when one more ordinary bit is included in the noise. The drop is nonnegative by data processing. With positive probability the original lists are empty and both fresh weights are equal, which gives strictly positive drop in expectation. The functions are smooth by Poisson differentiation.

Where (1) has an interior solution define

~~~math
             E(b)=\max_{a\ge0}\left\{g(a,b)-\tfrac12(a+b)\right\}.
~~~

The maximum exists since $`g\le\log_2 p`$ and it is attained uniquely at $a(b)$. By implicit differentiation and (1),

~~~math
    E'(b)=j_2(a(b),b)-j_1(a(b),b)=K(a(b),b)-D(a(b),b).              \tag{4}
~~~

Here $K,D$ are the [nonnegative parity and two-bit costs](the-first-drop-after-replacing-single-powers-by-signed-pairs.md#a-derivative-with-a-nonnegative-correction). We have $0\le D(a,b)\ll a^{-1/2}$ independently of $b$, by shifting only the ordinary count by one. In particular on an interval $[u,v]$ where $a(b)\ge A>0$,

~~~math
    \int_u^v |j_2(a(b),b)-1/2|\,db
             \le E(v)-E(u)+O((v-u)/\sqrt A).                        \tag{5}
~~~

This is the reason for the choice of half information. The unknown speed of the transition contributes no term to (4).

## Bounding the maximum under failure

Choose the [long prime inputs at ordinary half overlap](localization-of-the-posterior-for-ordinary-powers.md#at-the-crossings-under-failure-of-uniform-growth). Thus the multiplier reduces a unit of degree $d$ and positive log Mahler measure $H\to0$. We can take the lengths so large that, writing $Q=nH/\ln2$,

~~~math
                     d\ln(20n)=o(\sqrt Q).
~~~

For $a+b$ in any fixed compact multiple of $Q$ bounded away from zero,

~~~math
                      g(a,b)=\min(a+b,Q)+o(Q)                       \tag{6}
~~~

uniformly. Indeed for $b=0$ this is the ordinary entropy limit in the linked note, uniform on compact intervals by monotonicity and continuity of the limit in the scaled parameter. On moving from $(a+b,0)$ to $(a,b)$ at fixed total mean, the derivative in the pair mean is $`j_2-j_1\ge-C/\sqrt{\text{ordinary mean}}`$ by the same comparison used in (4). Its integrated loss is $O(\sqrt{a+b})$. For the upper bound use the expected number of bits and the [embedding bound](two-adjacent-powers-at-the-critical-sample-size.md#how-the-finite-experiment-recovers-the-limit) for sums of total absolute coefficient size at most $4n$ and width $n$. When more than $2n$ weights are sampled, charging the number of bits costs $o(1)$ in expectation by the Poisson tail.

Fix $\alpha,\beta$ as in the statement. By taking secants at fixed $b$ in (6), $`j_1`$ tends uniformly to one and zero at $a=(1-\epsilon)Q-b$ and $a=(1+\epsilon)Q-b$ respectively, for every small fixed $\epsilon>0$ with $`\beta+\epsilon<1`$. Thus (1) has the asserted solution and $a(b)+b=Q+o(Q)$ uniformly. By (6), $E(b)=Q/2+o(Q)$ throughout. Applying (5) gives

~~~math
          \frac1Q\int_{\alpha Q}^{\beta Q}
                           |j_2(a(b),b)-1/2|\,db\to0 .               \tag{7}
~~~

Outside an exceptional set of length $o(Q)$ the integrand is uniformly $o(1)$, by taking the cutoff to decrease sufficiently slowly. The [fixed-count theorem](the-transition-with-both-sample-counts-fixed.md#statement) now applies on every sequence of remaining parameters since both means are bounded below by fixed multiples of $Q$. This proves (2) by the [overlap form (8)](the-transition-with-both-sample-counts-fixed.md#a-direct-test-with-subset-counts) and proves (3). The ratio of the two partial derivatives of $`j_1`$ tends to one there, giving the claim on $a'$ by (1).

In fact $N$ has total variation $o(Q)$ on $[\alpha Q,\beta Q]$. The function $a$ is nonincreasing by data processing. Its full decrease is $(\beta-\alpha)Q+o(Q)$ by the endpoint estimates. The integral of $-a'$ over the good set already accounts for this up to $o(Q)$, so the integral over the exceptional set is $o(Q)$. Add the variation of $b$ on this exceptional set and use $N'=o(1)$ elsewhere.

## An inequality involving just two deterministic lists of counts

There is no need to compute a real crossing or any entropy to state a sufficient and necessary condition. For integers $m\ge1$ and $m\le k\le2m$, use $F$ above with exactly $m$ pairs and the indicated number of ordinary weights. Put $h=\lfloor\sqrt m\rfloor$. The open estimate asks for a fixed loss from one at all sufficiently large $n$-bit primes, all $x$ of order greater than $p^{1/3}$ and all these counts,

~~~math
       \boxed{\displaystyle
          F(k+h,m)-F(k,m)\ \le\ 1-\delta\qquad(\delta>0) .}              \tag{8}
~~~

All quantities on the left are rational. The difference $F(k+h,m)-F(k,m)$ is nonnegative by convolution. It is at most one. The question is whether it can approach one.

Under failure restrict $b$ to $[2Q/5,9Q/20]$. For all but $o(Q)$ integers $m$ in this interval one can choose a good $b$ with $`|b-m|\le1`$. Indeed apart from the two endpoints, a missing integer would account for a disjoint interval of length one in the exceptional set, by using cells centered at the integers. Put

~~~math
                 k=\left\lfloor N(b)-m-h/2\right\rfloor .
~~~

Then $m\le k\le2m$ for large inputs, and (2) at $(k,m)$ and $(k+h,m)$ gives $F(k,m)\to0$ and $F(k+h,m)\to1$. The conclusion remains valid for $h=\lfloor c\sqrt m\rfloor$ with any fixed $c>0$. One can even arrange $k/m\to1$ by using fixed intervals approaching $Q/2$ from below in successive subsequences.

In the other direction, uniform exponential growth implies that the largest size $s$ of a sublist with distinct binary sums satisfies $s\gg n$ by the [shattering estimate](a-common-erasure-experiment-at-the-critical-sample-size.md#what-uniform-exponential-growth-would-imply). Then the [rotation bound](one-decision-for-almost-all-powers-on-a-single-word.md#the-remaining-finite-inequality) gives $F(k+h,m)\le2(k+h+m)/s\ll m/n$. This proves (8) when $m/n$ is sufficiently small. For every list we also have

~~~math
              F(k,m)\ge\tfrac12\big(1-(1-1/n)^k\big).
~~~

Indeed when a queried position occurs among the ordinary samples, an independent bit in that direction alone gives at least half overlap, which convolution can only increase. Thus for $m/n$ bounded below, (8) follows from $k\ge m$. This proves the equivalence.

For the ordinary experiment without pairs, [localization](localization-of-the-posterior-for-ordinary-powers.md#a-larger-range-for-the-added-edges-on-powers) obstructs a transition on this scale on the long inputs used above. The pairs in (8) can connect distant positions. Establishing an analogous obstruction with these pairs remains open.
