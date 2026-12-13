# The critical number of disjoint readings at the Dobrowolski scale

For a prime $p$, put $n=\lceil\log_2p\rceil$ and take $x$ of multiplicative order greater than $2n^2$. Uniformly assign disjoint sets of $k=\lfloor n/t\rfloor$ sites of the word $1,x,\ldots,x^{n-1}$ to each of $t$ labels. Let $X_i$ be the ordinary sum on label $i$ and let $X$ be the tuple. All entropies are in nats. Write $H_\infty(X)$ for minus the logarithm of the largest probability, $H_2(X)$ for minus the logarithm of the collision probability, and $H_0(X)$ for log support. Set
```math
 f=F(n),\qquad F(v)=\left(\frac{\ln v}{\ln\ln v}\right)^3,\qquad
 \mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)
```
over nontorsion algebraic units. The lower bound of Louboutin gives $\mathcal D\ge9/4$. Below the scale $t\asymp f$ the sharp coefficient for the minimum over eligible multipliers is $\mathcal D$ on the scale $(t-1)n/f$. Here we consider $t/f\to u\in(0,\infty)$. [Arithmetic entropy bound below the critical scale](the-arithmetic-entropy-bound-for-balanced-labels-on-one-prime-power-list.md)

## A test at one growing number of readings

For each fixed $u>0$ and every Rényi order $0\le a\le\infty$,
```math
 \mathcal D=+\infty\quad\Longleftrightarrow\quad
 \liminf_{p\to\infty}\ \min_x\frac{H_a(X)}{n}=+\infty .
 \tag{1}
```
Unconditionally, at every sufficiently large eligible prime and multiplier and for every $2\le t\le n$,
```math
 H_\infty(X)\ge c n\ln\!\left(1+\frac{t-1}{f}\right)
 \tag{2}
```
with an absolute $c>0$. In particular $t=\lceil f\rceil$ gives at least $\exp(c'n)$ joint outputs. The implication for a single ordinary sum from the tuple support alone is $\ln|S_n(x)|\ge H_0(X)/t$, where $S_n(x)$ consists of the ordinary binary subset sums. At $t=\lceil f\rceil$ this recovers an order $n/f$ lower bound.

To prove these claims, write $b$ for the maximum number of sites with all binary subsums distinct and $K=tk$. The translated dissociated-set bound and the disjoint sparse-layer bound give absolute constants with
```math
 \begin{aligned}
 H_\infty(X)&\ge c_0(t-1)\min(n/t,b)-C_0t\ln(k+1),
 \\ H_\infty(X)&\ge \tfrac12 H_2(X)
             \ge \tfrac K2\left[\ln\!\left(\frac{tb}{n}\right)-C_1\right].
 \end{aligned}
```
For the second inequality use $n/k\ge t$. We have $b\ge c_1n/f$ and $K\ge n/2$. For $t\le f$, the error in the first bound is $o((t-1)n/f)$ uniformly. For $f\le t\le Bf$ with $B$ any fixed constant, the same bound is at least a positive constant times $n$ because $k\to\infty$ uniformly in that range. Above $Bf$ the second bound gives (2) on choosing $B$ sufficiently large. [Peak and rank estimate](the-arithmetic-entropy-bound-for-balanced-labels-on-one-prime-power-list.md#a-finite-group-lower-bound-in-terms-of-dissociation) · [Disjoint sparse-layer estimate](how-many-disjoint-sparse-readings-retain-the-entropy-of-a-random-labeling.md#zero-or-full-asymptotic-collision-rate-in-the-finite-cyclic-group)

If $\mathcal D=+\infty$, then $bf/n\to\infty$ uniformly. Otherwise a bounded subsequence lifts to units of degrees $d\le n$ with $\ln M(\alpha)\ll b/n=O(1/f)$. Their degrees tend to infinity by finiteness at bounded degree and bounded measure. Eventual increase of $F$ gives $F(d)\ln M(\alpha)=O(1)$, a contradiction. Hence the second entropy estimate divided by $n$ diverges for $t/f\to u$. If $\mathcal D$ is finite, there are units of degree $d\to\infty$ with $F(d)H\to\mathcal D$, where $H=\ln M(\alpha)$, and eligible reductions with $\ln p=d(\ln d)^4+O(1)$. There $f\sim F(d)$ and $td\ln(2+4n)=o(n)$. Each reading lies in a set of log size at most $nH+d\ln(2+4n)$, by the conjugate box bound. It follows that $H_0(X)/n\le u\mathcal D+o(1)$ along these primes, proving (1). A divergent $\mathcal D$ still permits logarithmic Mahler measures tending to zero more slowly than $1/F(d)$. [Lift at the measured rank](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md) · [Eligible reductions at the degree scale and the conjugate box bound](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

## How much probability can concentrate on short intervals

Suppose $\mathcal D$ is finite and $t/f\to u>0$. For $1<a\le\infty$, put $\gamma=a/(a-1)$ with $\gamma=1$ at infinity, and $\lambda=u\mathcal D$. Then
```math
 \liminf_{p\to\infty}\min_x\frac{H_a(X)}n
 \le \min_{0<\ell\le1}\left(\gamma\ln(1/\ell)+\lambda\ell\right)
 =\begin{cases}
 \lambda & \lambda\le\gamma,
 \\ \gamma(1+\ln(\lambda/\gamma)) & \lambda>\gamma .
 \end{cases}
 \tag{3}
```
For example, if a uniform bound $H_\infty(X)\ge (L-o(1))n$ is proved at $t=\lceil f\rceil$ with $L>1$, it forces $\mathcal D\ge e^{L-1}$.

Work at the preceding reductions. Fix integers $1\le h\le g$ and write $\ell=h/g$. Require the $r=n-tk<t$ unused sites to be the last $r$. This costs $\ln\binom nr=o(n)$ since $t=O(f)$. Partition the labels into $g$ cohorts of sizes $t_i$ differing by at most one. Their totals are $N_i=t_i k$. Cohort $i$ will occupy only cells $i,i+1,\ldots,i+h-1$ modulo $g$. Distribute its $N_i$ occurrences as equally as possible among these cells, assigning integer table entries $c_{ij}$. Use the resulting column totals $m_j=\sum_i c_{ij}$ as the lengths of consecutive cells in the first $K=n-r$ positions. Since $g,h$ are fixed and $t\to\infty$, we have $m_j/n\to1/g$ and each allowed entry divided by $n$ tends to $1/(gh)$.

Conditional on the omitted sites, the exact table has probability
```math
 v=\frac{\prod_i N_i!\,\prod_j m_j!}{K!\prod_{i,j}c_{ij}!},
 \qquad \frac1n\ln v\longrightarrow\ln(h/g).
```
Indeed the word of cohort names is uniform at its prescribed totals. Counting words cell by cell gives the factorial quotient, and Stirling's formula gives the limit. Every individual label now occupies at most two ordinary intervals, of total length $(\ell+o(1))n$. A translated interval of length $m$ has log support at most $mH+d\ln(2+4n)$, since translation of the exponent scales each endpoint by a common power. For two intervals the log support is at most the sum of these bounds, including when the two pieces are far apart. Hence the event places mass $\exp(n\ln\ell+o(n))$ on a set of tuples of log size at most $n(\ell\lambda+o(1))$.

Mass $v'$ on at most $N$ points gives $H_a\le\ln N+\gamma\ln(1/v')$, by convexity for finite $a$ and by the largest atom for $a=\infty$. This proves the bound for every rational $\ell\in(0,1]$ along the same reducing primes. Taking the infimum gives (3) by continuity. The minimizing fraction is $\min(1,\gamma/\lambda)$.

## The cost of restricting the available sites

The probability term used above is optimal for the following specific counting argument. Prescribe an arbitrary allowed set of $s_i$ sites to label $i$, and use the event that all its $k$ occurrences lie there for every $i$. An event of positive probability has $s_i\ge k$. Give each occurrence a distinct ticket and allow the last $r$ tickets to occupy any site. A uniform permutation of the $n$ tickets induces the original uniform labeling. The event probability is the permanent of its zero-one ticket-to-site incidence matrix divided by $n!$. Applying the Brégman bound row by row gives
```math
 \ln\Pr(E)\le
 k\sum_{i=1}^t\frac{\ln(s_i!)}{s_i}
 +r\frac{\ln(n!)}{n}-\ln(n!)
 \le k\sum_{i=1}^t\ln(s_i/n)+o(n).
```
The error is uniform, since $k\to\infty$ and the Stirling error per row is $O(\ln(k+1)/k)$ for all $s_i\ge k$. Thus if $\bar\ell=t^{-1}\sum_i s_i/n$, Jensen's inequality yields $-\ln\Pr(E)\ge K\ln(1/\bar\ell)-o(n)$. The exact-table construction attains this cost for each fixed rational limiting length. When costing the joint support by $H\sum_i s_i$ plus the box overhead for boundedly many intervals per label, the best normalized bound available from this probability and length calculation is (3). Tighter counts of the endpoints within those intervals could improve the estimate. [Radhakrishnan's entropy proof of Brégman's theorem](https://repository.ias.ac.in/57644/)
