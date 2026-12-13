# How many different distances fast multipliers need at the same prime

For every $\eta>0$ there are constants $a_\eta,b_\eta>0$ with the following property. A proportion at least $a_\eta$ of the primes in every sufficiently large dyadic interval have a collection of at least $b_\eta n$ distinct multipliers $y$, with $n=\lfloor\log_2p\rfloor$. Each multiplier has order above $p^{1/3}$, has $|S_n(y)|\ge2^{(1-\eta)n}$ ordinary binary subset sums, and has minimum distance-cover size **one**. Yet every single set of distances covering all these multipliers has at least $c_\eta n$ elements for some $c_\eta>0$.

A distance cover must meet a pair of positions with the same nonzero sign in each nonzero signed return. Equivalently, the binary subsets avoiding those pair distances have distinct sums. The distances in the theorem may depend on the prime and the entire collection. [Finite-group counting inequality](which-distances-must-occur-within-one-sign-of-an-ordinary-binary-return.md)

## All optimal singleton distances at the seed

For $t\ge2$ let $\beta$ be the real root in $(1,2)$ of $P_t(X)=X^t-\sum_{i=0}^{t-1}X^i$. It obeys $2-\beta=\beta^{-t}$, is at least the golden ratio, and tends to two as $t$ tends to infinity. These facts follow from the strictly decreasing equation $\sum_{j=1}^t\beta^{-j}=1$. The other roots have modulus strictly less than one. Indeed for $1<r<\beta$ one has $2r^t>r^{t+1}+1$. Rouché's theorem applied to $(X-1)P_t=X^{t+1}-2X^t+1$ puts $t$ roots inside each such circle. On the unit circle the equation $|2-z|=1$ permits only $z=1$, which is not a root of $P_t$. Monicity and the unit constant term then force irreducibility, since a nonconstant leftover monic integral factor with every root strictly inside the unit disk is impossible.

At every width at least $t+1$, the possible singleton covers are exactly $\{j\}$ for $1\le j<t$. The relation $P_t(\beta)=0$ demands one of those distances. Conversely, normalize a return by its largest term and make its coefficient positive. If its negative terms contain no pair at distance $j$, the sum of their absolute normalized weights is strictly below
$$
 \frac{1}{(\beta-1)(1+\beta^{-j})}.
$$
To obtain this bound partition the lags into classes modulo $j$. Pair off the first two, the next two, and so on in each class; in each pair at most its larger weight is available. Summing the resulting geometric series yields the expression above. It is at most one, since $(\beta-1)\beta^{t-j}\ge1$ for $j<t$ and $\beta\ge(1+\sqrt5)/2$. The negative terms therefore cannot pay for the leading term.

## Distinct radical multipliers with faithful ordinary returns

Fix $t$ so that $\log_2\beta\ge1-\eta$. Let $K=\mathbb Q(\beta)$. In the free part of its unit group the nonzero vector representing $\beta$ has a positive integer content $e$. If $(m,e)=1$ and $\alpha_m=\beta^{1/m}$, then $[K(\alpha_m):K]=m$. In fact the relative norm identity $N(\alpha_m)^m=\beta^{[K(\alpha_m):K]}$ gives $m\mid e[K(\alpha_m):K]$, and the degree is at most $m$. Thus $P_t(T^m)$ is the minimal polynomial of $\alpha_m$ and the $m$ residue classes of positions give independent endpoint coordinates. If $tm<n$, the preceding proof gives **all** optimal singleton covers $\{m\},\{2m\},\ldots,\{(t-1)m\}$. Every cover, of any size, must contain one of these distances by the planted relation $P_t(T^m)$.

At the seed, consecutive binary sums have successive real gaps at most one. When one adds a translate by $\beta^l$, the separation between ranges is at most one since $\sum_{i<l}\beta^i\ge\beta^l-1$; merging two lists with internal gaps at most one preserves the bound. Hence a lane of length $l$ gives at least $\beta^l$ sums, and their product gives at least $\beta^n$ sums at the radical.

For the transfer on $X\le p\le2X$ put $N=\lceil\log_2(2X)\rceil$. The number of distinct native **signed** values on $l$ sites at $\beta$ is at most $C_t\beta^l$ for a fixed $C_t>1$, including $l=0$. Each value is in a real interval of length $O_t(\beta^l)$. In the other embeddings the difference of any two such values has modulus at most $2/(1-|\sigma\beta|)$. The nonzero integer norm of their difference gives a fixed positive real separation. Thus there are at most $C_t^m\beta^N$ signed values on the $N$ sites at $\alpha_m$ by decomposition into lanes. Each nonzero value has integer norm of absolute value at most $N^{tm}\beta^{N-1}$, since $M(\alpha_m)=\beta$. A modular collision between previously distinct words requires $p$ to divide one of these norms. Choose a fixed $u_t>0$ such that $2tu_t<1$ and $2u_t\ln C_t+\ln\beta<\ln2$. Simultaneously for all integers $u_tN\le m\le2u_tN$ coprime to $e$, the number of exceptional dyadic primes is at most $X^{1-\epsilon_t}$ times a polynomial in $N$, for some $\epsilon_t>0$. This counts one norm per distinct nonzero signed value and $O(N)$ radical degrees. At all remaining primes the full native equality partition transfers to every reducing root through width $n$, which is $N+O(1)$.

## Counting the admissible strides at one prime

A fixed positive proportion $\delta_t$ of primes split completely in the normal closure of $K$ by Chebotarev. At all but $o(X/\ln X)$ of the dyadic primes, every root $z$ of the reduction of $P_t$ has order above $p^{1/3}$. Indeed any contrary prime divides one of the nonzero integer norms of $\beta^j-1$ for $j\le(2X)^{1/3}$. The logarithm of their product is $O_t(X^{2/3})$.

On a fixed positive proportion of the splitting primes, at least a constant fraction of the integers in $I=[u_tN,2u_tN]$ are coprime to $e(p-1)$. Here are the details for this moving interval. Fix $B$ larger than the primes dividing $e$ and remove from $I$ all multiples of primes up to $B$. At least $(v_B-o(1))|I|$ candidates remain, with $v_B=\prod_{q\le B, q\ {\rm prime}}(1-1/q)$. Average over all dyadic primes the number of candidates lost to some prime $q>B$ dividing $p-1$. The Brun–Titchmarsh bound at $q\le2u_tN=O_t(\ln X)$ bounds this average by
$$
 C\sum_{B<q\le 2u_tN,\ q\ {\rm prime}}\frac{|I|/q+1}{q-1}
 \ \le\ C'\bigl(|I|/B+\ln N\bigr).
$$
The same upper bound counts the losses on the splitting primes when normalized by the number of all dyadic primes. Choose $B$ so large that $C'/B<\delta_t v_B/16$, possible since $v_B\asymp1/\ln B$. By Markov's inequality, on at least $\delta_t/2$ of all dyadic primes the prime splits and at least $v_B|I|/2$ candidates survive, for sufficiently large $X$. The previous exceptional sets have density zero. [Arithmetic-progression estimate](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

At such a prime choose one reducing root $z$. Each surviving $m$ gives a unique $m$-th root $y_m$ of $z$ in the prime field. Its order is at least that of $z$. Two of these roots cannot coincide, as then their common order would divide the difference of the two strides, which is smaller than $p^{1/3}$. Each obligatory list $\{m,2m,\ldots,(t-1)m\}$ must be hit. A single distance can hit the lists of at most $t-1$ distinct $m$. This proves the linear lower bound for a shared cover. In the golden-ratio case $t=2$ the unique optimal cover at $y_m$ is $\{m\}$ itself.

This obstruction concerns uniformity in the distances themselves. The finite-group sufficient condition for Lehmer allows them to depend on the multiplier and asks for an absolute bound on their **number**. That bound remains open.
