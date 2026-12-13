# The collision cost at the transition between central and off-center subset sums

Let $n=\lfloor\log_2p\rfloor$ and write $U_A=\sum_{i\in A}x^i$, $G_A=|A|-U_A$, for $`A\subseteq\{0,\ldots,n-1\}`$ and $x\in\mathbb F_p^\times$. All probabilities in the definitions below use two independent uniform binary masks. Set
```math
  \rho_n=\Pr(U_A=U_B),\qquad u=-n^{-1}\ln\rho_n,\qquad
  R_q(k)=-n^{-1}\ln\Pr(G_B-x^qG_A=k(1-x^q)).
```
On a single density-one set of primes, for every fixed positive integer $q$, every sequence with $n\to\infty$, $\mathop{\rm ord}_p(x)>n^2$, and every integer $k$ with $\lambda=k/n\to1/2$,
```math
             R_q(k)= I(\lambda)+(1+o(1))u,
       \qquad I(\lambda)=2\{\ln2+\lambda\ln\lambda+(1-\lambda)\ln(1-\lambda)\}.       \tag{1}
```
No comparison between the two terms is assumed. In particular, if $u\to0$ and $(\lambda-1/2)/\sqrt u\to b\in\mathbb R$, the ratio $R_q(k)/u$ tends to $1+4b^2$. At the exact middle $k=\lfloor(n-q)/2\rfloor$, one has $R_q(k)=u+O((q+\ln n)/n)$ at **every prime** for $1\le q<n$, including orders below the cutoff. The ordinary fair collision rate $u$ could still tend to zero at high order.

## Exact middle layers and finite-width comparison

Consider any list of $N$ elements in a discrete abelian group. Denote by $\rho_N$ the fair ordinary collision probability and by $C_{N,k}$ the collision probability of two independent uniform $k$-subsets. For $k=\lfloor N/2\rfloor$ an absolute constant satisfies
```math
                 \Pr(U_A=U_B,\ |A|=|B|=k)\ge c\rho_N/(N+1).           \tag{2}
```
For the fair pair, adjoining the integer cardinality to the endpoint retains joint zero return of probability at least $c\rho_N/\sqrt{N+1}$. One proof writes $A_j=\Pr(U_A=U_B,\ |A|-|B|=j)$ and bounds $A_j\le A_0\exp(-j^2/(2N))$ by tilting the integer cardinality Fourier variable. [Cardinality comparison with its proof, equation (3)](../2026-12-09/the-fair-collision-probability-on-every-positive-layer-of-a-slow-list.md#recording-cardinality-in-a-dense-layer)

Now condition on both the signed difference word and its sum being zero with equal weights. Its positive and negative supports have a common size $j$. The $N-2j$ remaining sites have independent fair identical bits. Both weights equal $k$ with conditional probability $2^{-(N-2j)}\binom{N-2j}{\lfloor(N-2j)/2\rfloor}\gg1/\sqrt{N+1}$. This proves (2) without a growth assumption. In particular $C_{N,\lfloor N/2\rfloor}\gg\rho_N$ even when the original fair collision probability is exponentially small.

Return to the powers and take $N=n-q$. From every ordinary coincidence $U_A=U_C$ of two weight-$`k`$ subsets of $`\{0,\ldots,N-1\}`$ one obtains a centered match by putting $B=C+q$. This yields at every $0\le k\le N$
```math
        e^{-nR_q(k)}\ge 4^{-n}\binom Nk^2 C_{N,k} .                     \tag{3}
```
At the middle, (2) gives $e^{-nR_q(k)}\gg 4^{-q}\rho_n/(N+1)$, since $\rho_N\ge\rho_n$. The layer decomposition of the centered law gives $e^{-nR_q(k)}\le(n+1)\rho_n$ at all $k$. Indeed splitting the ordinary law into its nonnormalized cardinality layers $\mu_j$, the centered mass at $t$ is $\sum_j\mu_j(j-t)$, whose squared norm is at most $`(n+1)\sum_j\|\mu_j\|_2^2\le(n+1)\rho_n`$. Cauchy–Schwarz after the affine permutation gives the claim.

In fact for every list and every $r$ one has $C_{N,r}\ge c\rho_N/\sqrt{N+1}$. Adjoin the coordinate $1$ at each site, and let $A_0$ be the resulting fair collision probability. Start at an independent uniform fair mask $X$ and flip two independent uniform $r$-subsets $M,M'$ of its bits. Conditional on $X$ the two augmented endpoints are independent and identically distributed. Their expected collision is at least $A_0$ by Jensen, since each mask is uniform after averaging over $X$. Given the symmetric difference (of size $2j$), the random center makes the $2j$ difference signs independent and fair. The augmented return requires exactly $j$ signs of each kind. Conditional on that balance the signs are uniform balanced signs on the symmetric difference, exactly their law in the original pair $M,M'$. Hence the random-center collision probability is at most $C_{N,r}$. The preceding bound on $A_0$ proves the claim. An elementary alternative $A_0\ge\rho_N/(N+1)$ follows from Cauchy–Schwarz within each ordinary endpoint fiber and suffices below. [Random center and comparison of the signs](../2026-12-09/the-fair-collision-probability-on-every-positive-layer-of-a-slow-list.md#recording-cardinality-in-a-dense-layer)

In (3), for fixed $q$, Stirling's inequalities now give at every prime, every multiplier and every $0\le k\le n-q$,
```math
                   R_q(k)\le I(\lambda)+u+O_q(\ln(n)/n).               \tag{4}
```
Indeed $\binom{n-q}k\ge n^{-q}\binom nk$ throughout that range by the factorial formula. At the boundary use the continuous definition of $I$.

## How tilting the bit weights changes the collision entropy

Let $\rho_{n,\lambda}$ denote the ordinary collision probability for two independent Bernoulli-$`\lambda`$ words. Put $s=(1-2\lambda)^2$. A pair of fair words with independent coordinates and correlation $s$ at each coordinate has the same ternary difference distribution as that biased pair. For the fair mass $\mu_t$ of an endpoint fiber $F_t$, the cube noise operator $T$ and Bonami–Beckner give
```math
      \rho_{n,\lambda}=\sum_t\|T_{\sqrt s}{\bf1}_{F_t}\|_2^2
        \le\sum_t\mu_t^{2/(1+s)}\le \rho_n^{(1-s)/(1+s)} .             \tag{5}
```
The second inequality is interpolation between moments one and two. [Noise inequality for these fibers](../../solved-conjectures/research/lehmer-mahler-measure/how-much-fair-binary-collision-mass-stays-away-from-the-fourier-zeros.md#visits-to-the-antipode-under-the-collision-law)

Write $a=|A|$ and $b=|B|$. On the exact-partition prime set, as $u\to0$ the marked reciprocal unit has degree $d<n$ and every centered match satisfies $|a+b-2k|\ll n\sqrt{\ln(2d)/d}$ for fixed $q$ and large $n$. To check that the errors are negligible relative to $u$, the fair dissociated rank is at most $nu/\ln2$, and Sauer–Shelah on the lexicographically first representatives gives the support rate $h=n^{-1}\ln|S_n(x)|\ll u\ln(e/u)$. At these orders the label is nontorsion, and $h\gg(\ln\ln(4+d)/\ln(4+d))^3$ by the native atom estimate and Dobrowolski. Thus $d$ exceeds every fixed power of $1/u$ eventually. Since $n\ge d$, both $\sqrt{\ln(2d)/d}$ and $\ln(n+1)/n$ are $o(u^j)$ for every fixed $j>0$. [Exact degree and weight estimates (10) and (12)](when-one-pair-of-centered-subset-sums-uses-many-sites.md#the-whole-profile-under-translation-by-an-integer-multiple-of-the-drift)

The likelihood ratio of the fair law to the biased law of both words is exactly $e^{-nI(\lambda)}((1-\lambda)/\lambda)^{a+b-2k}$. Repeat the cardinality layer upper bound with biased probabilities and apply (5). On $1/4\le\lambda\le3/4$ one obtains, for each fixed $j$ in the low-$`u`$ regime,
```math
                 R_q(k)\ge I(\lambda)+\frac{1-s}{1+s}\,u-o(u^j).        \tag{6}
```
Equations (4) and (6) prove (1) when $u\to0$.

To cover any subsequence with $u$ bounded away from zero, combine (4) with $R_q(k)\ge u-\ln(n+1)/n$ and $I(\lambda)=o(1)$. This covers all remaining subsequences of (1).

## The shape seen after dividing by the central match probability

On the low-rate branch let $k_0=\lfloor(n-q)/2\rfloor$, $P_k=e^{-nR_q(k)}$ and $\Delta=|k/n-1/2|$. Before absorbing the errors in (6), the proof gives, for $\Delta\le1/4$,
```math
  \frac1n\ln(P_k/P_{k_0})=-I(k/n)+
  O_q\left(\Delta^2u+\Delta\sqrt{\frac{\ln(2d)}d}+\frac{\ln n}{n}\right).
```
The factor $\Delta$ in the middle error follows by retaining $|\ln((1-\lambda)/\lambda)|$ in the likelihood ratio. Hence even in the range $\Delta^2=o(u)$ the ratio has log $-(4+o(1))n\Delta^2$ when $u\to0$, $\Delta\to0$ and $\Delta$ dominates both $\sqrt{\ln(2d)/d}$ and $\sqrt{\ln(n)/n}$ by a factor tending to infinity. This compares the shape of the central layers independently of the remaining question of a uniform positive central decay rate.
