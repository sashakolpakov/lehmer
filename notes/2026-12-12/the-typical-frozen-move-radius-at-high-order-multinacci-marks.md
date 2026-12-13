# The typical frozen move radius at high-order multinacci marks

Let $d\ge2$ and let $\beta=\beta_d\in(1,2)$ satisfy $\beta^d=1+\cdots+\beta^{d-1}$. Choose two independent uniform binary words of width $m$, conditional on equality of their ordinary sums at $\beta$. Write $J$ for their disagreement sites. Let $R_m$ be the least integer $t$ for which the pair can be joined at their exact endpoint, changing at most $t$ bits per move and fixing every site outside $J$. Set $R_m=0$ for identical words.

Let $\lambda_d>2$ be the largest positive root of $\lambda^{d+1}-2\lambda^d-2\lambda+2=0$. Put $a_d=2/\lambda_d^d$ and, for integer $t\ge0$, put $j=\max(1,1+\lfloor(t-2)/(d-1)\rfloor)$. Uniformly in $d,m,t$, with absolute $c,C>0$,
```math
 \Pr(R_m>t)\le C m a_d^j,\qquad
 \Pr(R_m\le t)\le C e^{-c m a_d^j}+C e^{-cm}.                            \qquad (1)
```
For every fixed $d$, this gives a bounded-in-probability fluctuation about the explicit logarithmic threshold
```math
 R_m=\frac{d-1}{\log(\lambda_d^d/2)}\log m+O_{\Pr,d}(1).
```
In particular at the golden ratio the coefficient of $\log m$ is $0.889416327\ldots$. In contrast, allowing the bits outside $J$ to change connects **every** endpoint fiber using moves of at most $d+1$ bits. At every logarithmic-width scalar reduction preserving the ordinary partition, all these statements hold exactly for the original prime-cycle graph. Each fixed $d$ has such reductions of order greater than any fixed power of $\log p$ at a positive density of primes.

For the **unrestricted** graph let $C_t$ be the probability that two independent fair words belong to the same component. Its exact value at every radius is
```math
 C_t=\begin{cases}
       2^{-m},& 0\le t\le d,
       \\ (\lambda_d/4)^m u_m,&t\ge d+1,
     \end{cases}
 \qquad c\le u_m\le1.                                                     \qquad (2)
```
Here $u_m$ is the probability that the renewal process below hits $m$. The unrestricted integral rank of the moves jumps from zero to $\max(m-d,0)$ at this same radius.

In fact the frozen graph can be read exactly from $J$. Its nonzero excursions have indices $k_1,\ldots,k_e$ uniquely determined by the unsigned support. Its fiber is a Boolean cube on these $e$ choices of orientation, with coordinate costs $(d-1)k_i+2$. Thus $R_m$ is the largest of these costs and the graph at radius $t$ has exactly $2^{N_t}$ equal-size components, where $`N_t=|\{i:k_i\ge j\}|`$. In particular the following is the exact distribution at finite width, with coefficients taken in formal power series:
```math
 \Pr(R_m\le t)=
 \frac{[z^m](1-2z-\sum_{1\le k\lt j}2^k z^{dk+1})^{-1}}
      {[z^m](1-2z-\sum_{k\ge1}2^k z^{dk+1})^{-1}}.                      \qquad (3)
```
At every fixed $d$ and every sequence with $m a_d^j\to\tau\in(0,\infty)$, $N_t$ converges in law to a Poisson variable of mean $\tau/[\mu_d\lambda_d(1-a_d)]$, where $\mu_d$ is the mean excursion length below. This identifies the limiting probability in (3) throughout the lattice-valued critical window.

There is a separate integral rank formula on **every prescribed mask**, including ones that support no fully occupied collision. It counts consecutive occupied sites in each residue class modulo $d$, as detailed below. On the disagreement set of a colliding pair, the quotient by the $t$-site move lattice splits off at least $N_t$ independent primitive directions.

## Excursions of an ordinary collision

Read the difference digits from the highest exponent to the lowest with state update $z\mapsto\beta z+w$ and digits $w=0,\pm1$. A digit zero has two ordered binary realizations and a nonzero digit has one. Each nonzero excursion from zero to zero, with no intermediate visit to zero, has length $dk+1$ for $k\ge1$. Its weight is $(d-1)k+2$, and it has $2^k$ ordered binary realizations, including both signs.

Indeed a state that can return has $|z|<1/(\beta-1)$. After an initial positive digit there must be $d-1$ negatives leading to $1/\beta$, before a final negative ends the excursion or a zero returns to $+1$. The states before these forced negatives are $\sum_{h=1}^{d-i}\beta^{-h}$ for $0\le i\le d-2$; multiplication by $\beta$ alone would give at least $1+1/\beta\ge1/(\beta-1)$, since $\beta\ge(1+\sqrt5)/2$. At $1/\beta$ the positive digit is inadmissible. Negative excursions follow by reflection. Thus there are $k-1$ zero digits with two realizations each and two possible orientations. The remaining excursion type is a single zero digit, with two realizations. [Exact native first-return classification](../../solved-conjectures/research/lehmer-mahler-measure/exact-first-meeting-times-at-moving-multinacci-roots.md#the-strict-excursions-over-the-reals)

Choose independent excursions, giving each individual ordered realization of length $l$ probability $\lambda_d^{-l}$. The masses add up to one because
```math
 2/\lambda_d+\lambda_d^{-1}\sum_{k\ge1} a_d^k=1 .
```
The generating expression is strictly decreasing in $\lambda>2$, exceeds one at $2$, and is below one at $5/2$, giving the stated root and $2<\lambda_d<5/2$. The nontrivial type indexed by $k$ has mass $\lambda_d^{-1}a_d^k$. The short loop has mass $p_1=2/\lambda_d>4/5$. Condition the partial sums of excursion lengths to hit $m$. Each ordered colliding binary pair then has the same probability, since before conditioning its excursion sequence has probability $\lambda_d^{-m}$.

The probability of hitting $m$ is at least an absolute constant. The lengths have an exponential moment bounded uniformly in $d$: for small fixed $h>0$, the nontrivial part of the moment is a geometric series of ratio $2(e^h/\lambda_d)^d$ bounded away from one. Choose a fixed $B$ so $\sum_{l>B}\Pr(\text{length}>l)<1/2$. If $m>B$, the first partial sum at least $m-B$ overshoots $m$ with probability at most this tail, by summing over its possible preceding partial sum. From any resulting time in $[m-B,m]$, the chance of completing with short loops is at least $(4/5)^B$. For $m\le B$ these loops alone suffice.

## The entire frozen fiber and its threshold

For a colliding pair every intermediate word fixing the exterior of $J$ corresponds to a signing with values $\pm1$ on **all** of $J$ and total zero. Indeed the two original words are complementary on $J$, so twice their common subtotal there equals the sum of all the powers on $J$. A candidate attains this subtotal exactly when its signed total on $J$ is zero.

In low-to-high exponent order one nontrivial excursion starting at $b$ has support $b$, $b+dk$, and $b+dh+i$ for $0\le h<k$, $1\le i<d$. Its top value equals the sum of all its lower values by telescoping $\beta^{d(h+1)}-\beta^{dh}=\sum_{i=1}^{d-1}\beta^{dh+i}$. Starting at the least occupied site $b$ of a returning mask, inspect $b+d,b+2d,\ldots$. The first occupied one must be the top of the lowest excursion, since all the preceding ones are its mandatory zeros. Remove the determined segment and repeat. This recovers every nonzero excursion solely from the mask. The classification of signed excursions leaves exactly two orientations on each such segment. Conversely all orientation choices give signings of total zero. The frozen fiber is therefore exactly the asserted weighted Boolean cube. Changing several orientations at once has cost the sum of their weights, because their supports are disjoint. Formula (3) follows by excluding every excursion indexed by $k\ge j$.

In the independent excursion process the probability of one index at least $j$ is $b_j=a_d^j/[\lambda_d(1-a_d)]$. Before time $m$ at most $m$ excursions can start. A union bound and the uniform probability of hitting $m$ prove the first half of (1). For a small absolute $c_0>0$, the first $\lfloor c_0m\rfloor$ excursions finish by time $m$ except with probability $Ce^{-cm}$, by the uniform exponential moment. Their large-index indicators are independent before conditioning. The chance of no success is at most $C\exp(-c m a_d^j)$. A binomial lower-tail bound also gives at least $c m a_d^j$ successes with the same error whenever $m a_d^j\to\infty$. Dividing these failure probabilities by the uniform lower bound on hitting $m$ gives (1) and the corresponding count for the colliding pair.

For the critical-window law fix $d$. Let $F(z)$ be the normalized generating function of excursion lengths, obtained by replacing $z$ by $z/\lambda_d$ in $2z+\sum_{k\ge1}2^k z^{dk+1}$. Then $F(1)=1$ and $F'(1)=\mu_d$. Write $U(z)=1/(1-F(z))$ and let $B_j(z)$ retain just the terms of $F$ with $k\ge j$. The rational function $U$ has a simple pole at 1 and no other poles on the closed unit disk. This follows by the triangle inequality and the positive one-step mass for $F(z)=1$ on the circle. Thus $U(z)-1/[\mu_d(1-z)]$ is analytic in a larger disk. Marking $r$ distinct large excursions gives the exact factorial-moment identity
```math
 u_m\,\mathbb E\binom{N_t}{r}=[z^m] B_j(z)^r U(z)^{r+1}.
```
For fixed $r\ge1$, $[z^n]U(z)^{r+1}=n^r/[r!\mu_d^{r+1}]+O_{r,d}((n+1)^{r-1})$ and $u_m\to1/\mu_d$. After division by $b_j^r$, the terms of $B_j^r$ are the distribution of a sum of $r$ independent lengths conditioned to be large. Their indices exceed $j$ by geometric random variables of bounded mean. Since $m a_d^j\to\tau$, their total length is $O_{\Pr,r,d}(\log m)=o_{\Pr}(m)$. The coefficient asymptotic and bounded convergence after normalization by $m^r$ give $\mathbb E\binom{N_t}{r}\to (\tau/[\mu_d\lambda_d(1-a_d)])^r/r!$. These factorial moments determine the Poisson distribution.

## A primitive sparse-return basis on every mask

On any deterministic set $I$ of sites, let $\mathcal L_t(I)$ be the integral span of all signed zero-sum polynomials with support in $I$ and weight at most $t$. For $k\ge1$ call $(b,b+dk)$ an admissible gap if both endpoints belong to $I$, all sites strictly between them congruent to $b$ modulo $d$ are absent, and all the other intervening sites belong to $I$. Include only in-width pairs. There is a primitive integral basis of $\mathcal L_t(I)$ with exactly one row per admissible gap having $(d-1)k+2\le t$. Consequently $\mathcal L_m(I)/\mathcal L_t(I)$ is free of rank exactly the number of admissible gaps with $(d-1)k+2>t$.

To see this, decompose any signed return into its primitive excursions. The polynomial of an excursion with endpoints $b,b+dk$ is, up to sign,
```math
 P_d(X) X^b (1+X^d+\cdots+X^{d(k-1)}).
```
Whenever one of its intermediate sites in the residue class of $b$ belongs to $I$, split this cofactor interval at that index. Both new shorter excursion rows use sites in $I$, and their sum is the original row. Iterating gives precisely admissible gaps, each of weight at most that of the initial row. Conversely each listed gap is an allowed signed return. The resulting cofactor intervals have disjoint supports: in one residue class they run between consecutive occupied sites, omitting the upper endpoint, and different classes are disjoint. Each contains a coefficient one, so their rows span a primitive direct summand of the integral cofactor module. Multiplication by the monic $P_d$ identifies that module with the full evaluation kernel at width $m$, itself primitive in $\mathbb Z^m$. This proves the basis and quotient claims also when $m\le d$, when the kernel is zero. Every original nonzero excursion of a returning mask is an admissible gap there, so each one above the threshold yields its own direct summand.

For comparison, on an unconditioned mask of independent site retention $v\in(0,1)$, the expected missing rank is exactly
```math
 \mathbb E\,\mathop{\mathrm{rank}}(\mathcal L_m(I)/\mathcal L_t(I))
   =\sum_{k\ge j}(m-dk)_+ v^{(d-1)k+2}(1-v)^{k-1}.                       \qquad (4)
```
There are $(m-dk)_+$ possible starts and the gap prescribes every site of its interval. At $v=1/2$ the probability per start is $2^{-(dk+1)}$. The rank formula counts every supported sparse direction, while (3) measures the graph accessible from the specified pair.

## Unrestricted moves and the actual scalar reductions

In low-to-high digit order replace $d$ consecutive ones followed by a zero by $d$ zeros followed by a one. This preserves the ordinary sum and decreases the Hamming weight by $d-1$. It terminates within the given width. Two terminal words at the same endpoint agree: at their highest disagreement site $i$, the word with a zero there has no run of $d$ ones below it, since a maximal such run ending below or just before that zero could have been rewritten. Its entire lower subtotal is strictly less than $\beta^i$. To see this, group the positions descending from $i-1$ into consecutive blocks of $d$. Each full block misses at least one digit, so its subtotal divided by the power at the top boundary is at most $\sum_{l=1}^{d-1}\beta^{-l}=1-\beta^{-d}$. Pad the finite sequence by zeros at lower negative positions and sum the geometric series, with strict inequality from the eventually empty blocks. The other word already contributes $\beta^i$ at the disagreement and the higher digits agree. This contradiction proves uniqueness and the connectivity claim.

Since a nontrivial excursion changes at least $d+1$ sites, there is no nontrivial allowed move at radius $t\le d$. At $t\ge d+1$ the connected components are precisely the full fibers. There are $\lambda_d^m u_m$ colliding ordered pairs by the renewal law, giving (2). At this radius the moves include all shifts fitting in the width of $P_d=X^d-(1+\cdots+X^{d-1})$. This is the minimal polynomial, and monic division shows that these shifts are an integral basis of the kernel of evaluation from $\mathbb Z^m$. The quotient is free: the first $\min(d,m)$ powers give its integral basis. Thus both sides of the unrestricted rank jump are exact. [Irreducibility and root bounds for the multinacci polynomial](../../solved-conjectures/research/lehmer-mahler-measure/exact-first-meeting-times-at-moving-multinacci-roots.md)

For each fixed $d$, at width $m=\lceil\log_2 p\rceil$ every scalar root of the defining polynomial preserves all labeled binary equalities for sufficiently large $p$. Indeed at the unique expanding root a signed word has magnitude $O_d(\beta^m)$ and at its contracting conjugates it has magnitude $O_d(1)$. Its nonzero integral norm is therefore $O_d(\beta^m)<p$. A positive density of primes admits scalar roots, for instance the completely split primes. The primes up to $X$ where some such root has order at most $(\log X)^A$ divide the product of the nonzero norms of $\beta^l-1$ for $l\le(\log X)^A$; its logarithm is $O_{d,A}((\log X)^{2A}+1)$. Removing them preserves positive density. For varying $d$ the explicit condition $\beta_d^m(6d)^{d-1}<p$ ensures the same transfer whenever a marked root exists. [Norm bound and high-order reduction estimates](../../solved-conjectures/research/lehmer-mahler-measure/exact-first-meeting-times-at-moving-multinacci-roots.md)

The ordinary support of each of these fixed units already grows exponentially, for example by taking the independent powers of stride two since $\beta_d^2>2$. The theorem identifies a sharp obstruction for frozen paths and for the sparse relation rank on their original disagreement positions. The uniform exponential upper bound for component mass with moves of a positive fraction of the width at all required marks remains open. [Fixed-radius component bound](../../solved-conjectures/research/lehmer-mahler-measure/how-small-the-components-of-a-binary-fiber-remain-under-bounded-moves.md) · [General frozen-path estimate](how-many-bit-flips-connect-two-words-at-one-ordinary-endpoint.md)
