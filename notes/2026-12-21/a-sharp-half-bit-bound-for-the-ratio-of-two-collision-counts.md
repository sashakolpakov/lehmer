# A sharp half-bit bound for the ratio of two collision counts

## One number at each sample size

Use any odd prime $p$, any nonzero $x\bmod p$ and any positive **even** width $n$. Draw $D=(i_1,\ldots,i_k)$ independently and uniformly from $0,\ldots,n-1$, with replacement. Each draw gets a bit, including repeated draws. Count ordered pairs by

~~~math
      R_y(D)=\#\left\{(A,B): A,B\subseteq[k],
             \ \sum_{h\in A}y^{i_h}=\sum_{h\in B}y^{i_h}\bmod p\right\}.
~~~

Here $`[k]=\{1,\ldots,k\}`$. All logs in this note are in base two except $\ln$. Then

~~~math
 \boxed{\displaystyle
   \frac1k\,\mathbb E_D\log_2\frac{R_x(D)}{R_{x^2}(D)}
        \le \frac12-\frac{\log_2(3/2)}{4k}
                    \left(k-n+n(1-1/n)^k\right).}                     \tag{1}
~~~

The bound is strict below $1/2$ for $k>1$. For sparse sampling the explicit saving has order $k/n$. Both counts are on the same list of positions.

For $k\ge2$ let $T_k$ be the maximum of the left side over even widths $n$ with $k\le n\le k^2$, $n$-bit primes and multipliers of order greater than $p^{1/3}$. Equivalently compare the following products, using every ordered list including repetitions.

~~~math
       2^{kT_k}=\max_{n,p,x}
              \left(\frac{\prod_D R_x(D)}{\prod_D R_{x^2}(D)}
                       \right)^{1/n^k}.
~~~

Uniform exponential growth means that some $c>0$ gives at least $2^{cn}$ distinct binary sums on the first $n$ powers at every sufficiently large $n$-bit prime and every multiplier of order at least $n$. We prove

~~~math
       \boxed{\begin{aligned}
       &\limsup_{k\to\infty} T_k<1/2
                            &&\text{under uniform exponential growth},
       \\ &\lim_{k\to\infty} T_k=1/2
                            &&\text{if uniform exponential growth fails}.
       \end{aligned}}                                                   \tag{2}
~~~

Thus one fixed strict saving on any infinite subsequence of sizes suffices. The same equivalence holds for a strict saving from $1/2$ in the lower limit of $(1-z)\sum_{k\ge2}T_k z^k$ as $z\uparrow1$. Indeed $|T_k|\le1$ and one can sum geometric series in either case. A uniform saving is open.

## A finite inequality for a stride

Write $H_y(D)=-\log_2(4^{-|D|}R_y(D))$ for collision entropy and put $C_y(D)=2^{-|D|}R_y(D)$, $L_y(D)=\log_2 C_y(D)=|D|-H_y(D)$. In particular $0\le L_y(D)\le|D|$. The sum law is for fair independent bits given the list. We prove, whenever $J\ge2$ is an integer dividing $n$,

~~~math
 \boxed{\displaystyle
     \mathbb E H_x(D)\ \ge
          \ -\log_2\mathbb E\,2^{-H_x(D)}
                        \ \ge\ \frac1J\,\mathbb E H_{x^J}(D).}          \tag{3}
~~~

The middle quantity takes the mean collision probability before the logarithm. The first inequality is Jensen's. The second uses the [Fourier comparison and change of measure for two different sample sizes](the-window-for-compression-and-separation-at-the-square.md#folding-the-full-interval-into-two-parity-classes). At the same sample size we can match the number of proposals exactly in distribution, eliminating the error from comparing random lengths.

Set $m=n/J$, $y=x^J$ and write $\mathbb E_{k,m}$ for expectation over $k$ independent draws from $0,\ldots,m-1$. With $\xi$ uniform modulo $p$, put

~~~math
          g(\xi)=1+\frac1m\sum_{i=0}^{m-1}\cos(2\pi\xi y^i/p).
~~~

Orthogonality gives

~~~math
       \mathbb E_{k,n} C_x
           =\mathbb E_\xi\left(J^{-1}\sum_{a=0}^{J-1}g(x^a\xi)\right)^k
           \le \mathbb E_\xi g(\xi)^k
           =\mathbb E_{k,m} C_y.                                       \tag{4}
~~~

Each normalized collision factor for one bit is one plus the cosine. All the $g$ values are nonnegative and $x^a$ permutes the frequencies.

### A one-coordinate inequality

For a list $D$, inserting a new bit increases $L_y$ by a number in $[0,1]$. Indeed replacing the sum law $\mu$ by $(\mu+\tau_v\mu)/2$ changes the squared norm by a factor in $[1/2,1]$ by nonnegativity and convexity. The same bound on the ratio of $C_y$ holds after averaging over any other entries of a list.

Suppose a positive function of one coordinate takes value $A$ when that coordinate is deleted and value $A 2^{l_i}$ if it has position $i$, where $0\le l_i\le1$. For $0\le u\le1/(2\ln2)$ and any distribution of $i$,

~~~math
      \log_2\mathbb E_i(A2^{l_i})
          \le(1-u)+ (1-u)\log_2 A+u\,\mathbb E_i\log_2(A2^{l_i}).       \tag{5}
~~~

Indeed $2^l\le1+l$ on $[0,1]$ and $\log_2(1+z)\le 1-u+uz$ there by the tangent at $z=1$ and the bound on $u$.

Apply (5) with $u=1/J$ to the first entry of a list of length $k$ in width $m$, averaging $C_y$ over all later entries before applying it. This replaces the first entry on the right by an independent thinning that retains it with probability $u$, and places the expectation for that entry outside the logarithm. Repeat on each later entry given the partially thinned prefix. With $D'$ the thinned list,

~~~math
       \log_2\mathbb E_{k,m} C_y\le (1-1/J)k+\mathbb E L_y(D').         \tag{6}
~~~

Divide the width $n$ at $y$ into $J$ consecutive intervals of length $m$. Each of their sublists, translated back, has the law of $D'$. The translation just rescales the sums. Collisions can be formed independently in each sublist and then combined, so $L_y$ on the whole list is at least the sum on the sublists. Thus

~~~math
                   J\mathbb E L_y(D')\le\mathbb E_{k,n} L_y .
~~~

With (4) and (6) this proves (3). The same argument works with any $u$ in (5) if the additive term $1-u$ is replaced by $\max_{0\le z\le1}(\log_2(1+z)-uz)$.

### Repeated positions and the half-bit bound

With $J=2$, (3) bounds the log ratio in (1) in expectation by $\mathbb E H_{x^2}/2$. Two copies of a position have $C_{x^2}\ge3/2$, from the multiplicities $1,2,1$ before any further identifications. If $d$ different positions occur, one can form at least $(k-d)/2$ disjoint identical pairs. Combining collisions again gives

~~~math
   L_{x^2}(D)\ge\frac{\log_2(3/2)}2(k-d),\qquad
           \mathbb E d=n(1-(1-1/n)^k).
~~~

This proves (1). For $2\le k\le n$, $\mathbb E(k-d)\ge k(k-1)/(4n)$ by summing $1-(1-1/n)^j\ge j/(2n)$ for $0\le j<k$.

For completeness when $n$ is not divisible by $J$, use $n'=J\lceil n/J\rceil$. Sampling in width $n'$ conditional on avoiding the extra sites gives the original law, so the log of the mean collision probability in width $n$ increases by at most $k\log_2(n'/n)$. Resampling just the extra sites also changes expected collision entropy by at most $k(n'-n)/n'$ since changing one entry changes it by at most one. Thus (3) holds with an error at most $k\log_2(n'/n)+k(n'-n)/(Jn')$ in the second inequality.

### A saving even at arbitrarily large widths

There is an additional uniform saving from the imbalance between the two halves. For $n=2m$ set $f(s)=\mathbb E_{s,m}H_{x^2}$, a nondecreasing function since convolution with another bit cannot increase the squared norm. Let $B$ be binomial with parameters $k,1/2$ and put $V=\min(B,k-B)$. For absolute $c,C>0$,

~~~math
 \boxed{\displaystyle
   \mathbb E\log_2\frac{R_x}{R_{x^2}}
       \le \mathbb E f(V)+ C k e^{-ck}
       \le\frac k2-\mathbb E|B-k/2|+ C k e^{-ck}.}
~~~

Indeed, run (5) with retention $u=0.7$ instead of $1/2$. By (4) and the same iteration,
$`\mathbb E H_x\ge -\log_2\mathbb E\,2^{-H_x}\ge\mathbb E f(U)`$
where $U$ is binomial with parameters $k,u$. Splitting at $m$ gives $\mathbb E H_{x^2}\le\mathbb E(f(V)+f(k-V))$. For independent $B,U$ the chance of $U<k-V$ is exponentially small by splitting at $0.6 k$ and using the binomial tail bound. Thus $\mathbb E f(k-V)-\mathbb E f(U)\le C k e^{-ck}$ as required. By the central limit theorem and the bounded normalized second moment, $\mathbb E|B-k/2|\sim\sqrt{k/(2\pi)}$. One may also subtract the repeat loss in $f(V)$ by the same calculation as in (1), now at width $m$.

## How a small deficit forces a small measure

Let $\Delta$ be $1/2$ minus the left side of (1) on an input in the definition of $T_k$. Put $q=k/n$. Along any sequence with $\Delta\to0$ and $k\to\infty$, (1) gives $q\to0$. Counting just the positions drawn exactly twice improves the bound. Their expected number is $\binom k2 (1-1/n)^{k-2}/n$. Consequently

~~~math
        \Delta\ge \frac{\mathbb E L_{x^2}}{2k}
                      \ge(\log_2(3/2)/4-o(1))q .                       \tag{7}
~~~

The definition of the deficit also gives $\mathbb E H_x\le(1/2+\Delta)k$.

We claim there is a nontorsion unit reducing to $x$ with log measure $H$ satisfying

~~~math
             H\le(\tfrac12\ln2+o(1)) q .
~~~

Here one must use collision entropy on the masks. Replacing it by log support in this implication would require a separate argument.

First let $m_x$ be the maximum number of dissociated sites among the first $n$ powers, and fix such a set $E$. We have $m_x=O(k)$. Indeed otherwise pass to $k/m_x\to0$ and use

~~~math
  \mathbb E_{k,n} C_x\le
    \mathbb E_\xi \exp\left(\frac{k}{n}
                 \sum_{i=0}^{n-1}\cos(2\pi\xi x^i/p)\right)
                   \le\exp(4k^2/m_x).
~~~

For the first inequality use (4) at the original width with $1+z\le e^z$. For the second, the intersections of $E+s$ with the interval for $-(n-1)\le s\le n-1$ cover each position $m_x$ times. Use convexity to average over these $2n-1$ sets with coefficient $t=k(2n-1)/(nm_x)\le1/2$. On each such set use $e^{tz}\le e^{t^2}(1+tz)$ for $|z|\le1$. The product of the linear factors integrates to one because every nonconstant Fourier term has frequency a nonempty signed sum on a dissociated set. This proves the estimate, contradicting $\mathbb E L_x\ge(1/2-\Delta)k$ by Jensen.

As in the [inverse estimate for a small support](the-degree-and-measure-forced-by-one-large-sampling-probability.md#the-inverse-estimate), $m_x=O(k)=o(n)$ gives a unit $\theta$ reducing to $x$ with $H\to0$, $m_\theta(n)=O(k)$ and $nH=O(k)$. The [projection argument for the common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) bounds the number of readings at $\theta$ in **each** prime fiber on any list of $k$ distinct positions by $\exp(o(k))$. Cauchy–Schwarz within each fiber bounds the increase of collision entropy by $o(k)$ bits. A list with replacement becomes a uniform $k$-set by replacing repeated draws uniformly among unused positions. This costs at most $\binom k2/n=o(k)$ bits in expectation.

If $nH/k$ has a limit greater than $(\ln2)/2$ along a subsequence, the [largest fiber bound (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) at $\theta$ forces collision entropy at least $\min(k,nH/\ln2)-o(k)$ bits in expectation on uniform $k$-sets. This contradicts the preceding upper bound. This proves the claim.

By the [powered degree argument](the-degree-and-measure-forced-by-one-large-sampling-probability.md#the-inverse-estimate), some nontorsion unit of degree $O(kq^{1/3}/(\ln(1/q))^{2/3})$ has log measure at most $H$. In particular, for the minimum $h(k)$ through degree $k$, we get from (7)

~~~math
             \Delta\ge
                \left(\frac{\log_2(3/2)}{2\ln2}-o(1)\right) h(k).
~~~

Thus a sequence approaching $1/2$ forces $\inf h=0$. The same reasoning gives the unconditional estimate by [Dobrowolski with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2),

~~~math
       \boxed{\displaystyle
          T_k\le\frac12-
             \left(\frac{9\log_2(3/2)}{8\ln2}-o(1)\right)
                             \left(\frac{\ln\ln k}{\ln k}\right)^3 .}  \tag{8}
~~~

## Attaining the boundary under failure

Recall the [two directions of the growth equivalence](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#the-two-directions-of-the-abel-test). The previous section proves the first line of (2). For the second, assume $\inf h=0$. At each $k$ choose a unit $\theta$ attaining $H=h(k/(\ln k)^2)$ with the least degree $d$ in a tie. Thus $H\to0$ and $\theta^2$ retains degree with log measure $2H$, by multiplying each class of conjugates having the same square. Use the nearest even $n$ to $k\ln2/(2H)$, so $k\le n\le k^2$ eventually by the lower bound on $H$ and $d\ln(6n)=o(k)$. The [uniform reduction estimate](the-degree-and-measure-forced-by-one-large-sampling-probability.md#reductions-with-growing-degree) gives an $n$-bit prime and reduction $x$ of the required order. The norm bound $2nH+d\ln(2n)<\ln p$ preserves all binary equalities on sets of distinct positions at both readings.

The embedding bound gives $\log_2|W_x|\le nH/\ln2+O(d\ln(6n))=k/2+o(k)$ for the support $W_x$ on every $k$-list, allowing repetitions. This bounds $H_x$ above. At the square the [largest fiber bound](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) gives mean collision entropy at least $k-o(k)$ on uniform $k$-sets because $2nH\sim k\ln2$. The mean loss on restoring repetitions is $o(k)$ as before. The log ratio is $H_{x^2}-H_x$, proving the second line of (2).

Thus at this endpoint the hypothesis of small measure forces the two readings to use asymptotically half and all of the input bits, respectively, in collision entropy. The outstanding estimate is an absolute saving in (8) along any infinite sequence.

## What a pair of bits would have to do

There is a version of the remaining problem involving only one multiplier and two distinguished bits. On the first $s$ independent draws let $Y_s$ be the sum of independent fair bits times the drawn powers. Let $D_s$ be the list of positions. Write $F(s)=\mathsf H(Y_s\mid D_s)$ for Shannon entropy **in bits**, and let

~~~math
     P_s=\mathsf I(B_{s+1}; B_{s+2}\mid Y_{s+2},D_{s+2}),
                 \qquad s=0,1,\ldots
~~~

for the last two bits in the longer experiment. The information includes the average over all lists and totals. These numbers are a probability distribution with

~~~math
 \boxed{\begin{aligned}
      P_s&=2F(s+1)-F(s)-F(s+2),
      \\ \sum_{s\ge0}P_s&=1,\qquad
      \sum_{s\ge0}(s+1)P_s=\log_2 p,\qquad
      F(l)=\sum_{s\ge0}\min(l,s+1)P_s .
 \end{aligned}}                                                       \tag{9}
~~~

Indeed conditioning on either bit removes its summand up to translation. The chain rule and independence give the second difference. The increments of $F$ start at one and decrease to zero since $F$ is bounded. Telescoping gives the probability and truncation identities. For fixed odd $p$ every nonconstant Fourier coefficient of the conditional law has modulus at most $\cos(\pi/p)^s$, since every drawn power is nonzero. Hence $F(s)\to\log_2 p$ by Fourier inversion and continuity of entropy. This proves the mean identity.

For any fixed $0<\epsilon<1$, uniform growth is equivalent to the following assertion. For some constants $C>1$ and $\eta>0$, at infinitely many $k$, every even width $Ck\le n\le k^2$, $n$-bit prime and $x$ of order greater than $p^{1/3}$ satisfies

~~~math
       \boxed{\displaystyle
            \sum_{(1-\epsilon)k\le s+1\le(1+\epsilon)k} P_s
                                                  \le1-\eta .}         \tag{10}
~~~

To see the forward direction, under uniform growth $m_x\gg n$ by shattering. For any $l\le m_x/4$ the exponential moment argument above gives

~~~math
     F(l)\ge\mathbb E H_x(D_l)\ge l-\frac{4l^2}{m_x\ln2}.
~~~

For $s+1\le l/2$ the loss relative to $l$ in (9) is at least $l/2$. Taking $l=4k$ bounds the left side of (10) by $O(k/n)$ for $C$ sufficiently large. Thus even $\eta=1/2$ is allowed.

Conversely use the degree-minimizing units from the preceding section under failure, now rounding $k\ln2/H$ to the nearest even $n$. Then $n/k\to\infty$ and $n\le k^2$ eventually. For any fixed integer $J\ge1$ reduce $\theta$ as before. The norm estimate with $JnH$ in place of $2nH$ transfers the binary partitions for every $x^j$, $1\le j\le J$. At the multiplier $x^j$ let $F_j,P_{j,s}$ denote the same quantities. The largest fiber lower bound on entropy and the embedding upper bound, with the same replacement estimate, give for every fixed $t>0$

~~~math
                  F_j(\lfloor tk\rfloor)/k\longrightarrow\min(t,j).
~~~

The increments decrease, so they converge to one at any fixed fractional distance to the left of $jk$, and zero to the right, by bounding them with secants on either side. They are precisely $\sum_{s\ge l}P_{j,s}$ at increment $F_j(l+1)-F_j(l)$. Thus on this **same input**, for all $1\le j\le J$,

~~~math
           \sum_{|s+1-jk|\le\epsilon jk}P_{j,s}\longrightarrow1 .
~~~

This contradicts (10) at $j=1$. In particular a uniform bound $P_s\le A/(s+1)$ with any fixed $A$ throughout $k/2\le s+1\le2k$ and $Ck\le n\le k^2$ for infinitely many $k$ would suffice, by choosing $\epsilon$ sufficiently small. The unit total mass alone only bounds the average over such an interval. The sharper concentration exclusion (10) remains open.
