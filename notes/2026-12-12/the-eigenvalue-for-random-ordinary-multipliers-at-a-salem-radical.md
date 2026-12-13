# The eigenvalue for random ordinary multipliers at a Salem radical

Fix a complex radical $\beta^{q_0}=\lambda$ of a Salem number $1<\lambda<\sqrt2$, and put $K=\mathbb Q(\beta)$, $d=[K:\mathbb Q]$ and $H=\log M(\beta)$. Let $A_l$ be the distinct nonzero ordinary sums of its first $l$ powers. Choose $k=\lfloor n^a\rfloor$ independent uniform elements of $A_m$ with fixed $a>0$ and $m\le n$. Let $\rho$ be the largest eigenvalue on $A_n$ of the symmetric uniform walk on these directions and their inverses. The statements hold with probability tending to one, natively and at all sufficiently large degree-one reductions at $n=\lfloor\log_2p\rfloor$.

* If $m/n\to\theta\in(0,1)$ with $1/\theta$ not an integer, put $r=\lfloor1/\theta\rfloor$. Then $2\sqrt k\rho\to\xi_{r+1}$, where $\xi_{r+1}$ is the largest zero of the probabilists' Hermite polynomial of degree $r+1$.
* If $\liminf m/n>1/2$, including $m=n$, every component is a star or an isolated vertex and $\rho=1/(2\sqrt k)$ exactly.
* If $(\log n)^2=o(m)$, $m=o(n)$ and $n/m=o(k)$, then $\rho\sim\sqrt{n/(mk)}$.

The last two conclusions give small killed-walk eigenvalues for directions sampled from many ordinary endpoints. The ratios of *two* independently sampled short endpoints have a different walk and a linear-time certificate at a particular logarithmic prefix. [Ratio-sampling result](linear-time-returns-of-the-uniform-short-ratio-walk.md#a-test-using-just-the-short-endpoint-list-and-one-multiplicative-moment)

## Large private ideal factors

Put $X_l=e^{lH}l^u$ where $u$ is the real dimension of the neutral places. We use the scaled word boxes at this fixed source: the upper box of the maximal order has side lengths $O_K(X_l^{1/d})$ after division by a common unit; after division by this unit and a fixed conductor multiplier there is an entire annular inner box of the same scale. In particular $|A_l|\asymp_K X_l$. For a uniform tag $z$ of width $m$ and any integral ideal $J$, this gives
```math
      \Pr(J\mid(z))\ll_K 1/NJ .
```
Indeed if a multiple occurs then $NJ\ll_K X_m$, and differences of points in the ideal have absolute norm at least $NJ$. Packing its upper box gives $O_K(1+X_m/NJ)$ points. [The two boxes at every radical](the-largest-product-count-certified-by-all-ratios-from-one-prefix.md#comparing-the-graph-with-a-greatest-common-divisor-matrix)

Uniformly over our $k$ tags we have $\log|N_{K/\mathbb Q}z|=\log X_m+O_K(\log n)$ with probability tending to one, with the constant also depending on $a$. Indeed each ideal has at most $O_K((1+n)^d)$ endpoint generators by word upper bounds, integrality, and the unit lattice. The number of integral ideals of norm at most $T$ is $O_K(T)$ by the ideal counting theorem. Choose a large constant $C$ and discard the tags with norm below $X_m/n^C$; the probability of any such event is $o(1)$. At the embeddings above the expanding real base place this gives $\log|z_v|=m(\log\lambda)/q_0+O_K(\log n)$, at all other places $\log|z_v|=O_K(\log n)$. For the lower sides of these estimates divide the norm lower bound by the product of the upper bounds at all the other embeddings. The distinguished real signs, when required in the radical window, are positive.

Let $Y=n^{2a+3}$. No two tags share a prime ideal of norm greater than $Y$ except with probability $O_K(k^2/Y)=o(1)$ by independence, the divisibility estimate, and the ideal count. Also, for every tag, the ideal part supported on primes of norm at most $Y$ has log norm $O_{K,a}((\log n)^2)$ with probability tending to one simultaneously. To see this put $t=1/\log n$, bound the $t$-th power of that norm by the sum of $(NJ)^t$ over its ideal divisors, and use the divisibility estimate. The expectation is at most
```math
   C_K\prod_{N\mathfrak p\le Y}(1-(N\mathfrak p)^{-1+t})^{-1}
                           \le (\log n)^{O_{K,a}(1)}
```
by the prime ideal Chebyshev bound and partial summation. Here $q^t\le e^{2a+3}$ up to $Y$, and primes of bounded norm can be handled separately. Markov's inequality at $\exp(C(\log n)^2)$ and a union bound over the tags prove the statement.

Consequently each tag $z_i$ has a private ideal factor $J_i$ of log norm at least $mH-O_{K,a}((\log n)^2)$, coprime to every other tag ideal. For $m\gg(\log n)^2$ with the ratio tending to infinity these factors are nontrivial. For each nonzero endpoint $v$ define $e_i(v)$ as the largest nonnegative integer $e$ with $J_i^e\mid(v)$. Use for $J_i$ the entire part of $(z_i)$ above the cutoff. Multiplication by $z_i$ increases $e_i$ by exactly one, and leaves all other coordinates unchanged. The $J_i$ are pairwise coprime. Thus all vertices have total level $j=\sum_i e_i$ at most
```math
       R=\left\lfloor\frac{nH+O_K(\log n)}
                                  {mH-O_{K,a}((\log n)^2)}\right\rfloor .
```
A vertex at level $j$ has at most $k$ upward and at most $j$ downward neighbors. All the native comparisons used to define edges lift from the reducing prime: $z_i v=w$ compares a product of two endpoints with a single endpoint, and a nonzero difference has norm at most $\exp(2nH+O_K(\log n))<p$. The vertices, labels, and edge matrices therefore identify with their native counterparts.

## A spectral estimate by levels

The incidence matrix between levels $j$ and $j+1$ has norm at most $\sqrt{k(j+1)}$ by its row and column sums. Splitting any test vector into its levels and using Cauchy–Schwarz, $2\sqrt k\rho$ is at most the top eigenvalue of the $(R+1)$-point path with off-diagonal entries $\sqrt{j+1}$ for $0\le j<R$. Its characteristic polynomial is $\mathrm{He}_{R+1}$ by the three-term determinant recurrence. If $\liminf m/n>1/2$ there are only two levels and every level-one vertex has at most one incoming edge. The graph is a forest of stars and contains a full $k$-star at vertex one, giving the exact norm. If $m=o(n)$ with the stated separation, $\rho\le\sqrt{R/k}=(1+o(1))\sqrt{n/(mk)}$.

Here is the lower construction. When $m/n\to\theta$ away from the reciprocal-integer boundaries take $s=r=\lfloor1/\theta\rfloor$. In the sublinear regime take $s=\lfloor(1-\delta_n)n/m\rfloor$ for some $\delta_n\downarrow0$ slowly enough that $n-sm\gg_K s\log n+1$, with the ratio tending to infinity. In both cases there is one nonzero scalar $g$ putting all squarefree products $g\prod_{i\in I}z_i$, $0\le |I|\le s$, into $A_n$. The private ideal factors distinguish all these vertices.

For clarity, the archimedean log moduli of $b_I=\prod_{i\in I}z_i$ equal $t_I L+O(E)$ over the expanding base place and $O(E)$ elsewhere, where $t_I=|I|m/q_0$, $L=\log\lambda$ and $E=C_{K,a}(s\log n+1)$. Write $N=\lfloor n/q_0\rfloor$, $T=sm/q_0$ and $J=\lceil E/L\rceil+3$, enlarging the constant in $E$ if needed. The condition $N-T\gg_K E$ with a growing margin holds in both regimes. In the negative-lift case the zero-centered native window permits common expanding log target $(N-1-T)L-E-C_K$ for the integral multiplier $g$ and $-E-C_K$ elsewhere. The log norm budget tends to infinity and balancing gives an integral point in the required order sublattice.

In the positive-lift case set $M_0=\lfloor N-T\rfloor-5J$ and use the two distinguished real log targets $(M_0-1+J)L-C_K$ and $-JL-C_K$. On nondistinguished conjugates above those base places use their corresponding targets lowered by $4E+O_K(1)$, and use $-E-C_K$ at neutral places. The scalar exists by unit balancing and rounding, since the weighted log sum is bounded below by a fixed positive multiple of $(N-T)L$ minus $O_K(E+1)$. As in the variable-width construction, match the required signs and log targets to bounded error. For each $b_I$ let $d_-,d_+$ be its distinguished log errors from $0,t_I L$. Choose the site shift $h$ nearest to $J-d_-/L$ and the lane width nearest to $M_0+J-h+t_I+d_+/L$. The shift lies between zero and $2J$, the widths tend to infinity, and the sum of shift and width is at most $N$. After shifting $g b_I$ down by $\lambda^h$, both normalized distinguished logs lie within fixed distance of $-C_K$. The imposed shrinkage bounds the sum of the other components over each real place by half the distinguished component. The inverse coefficient maps and bounded neutral coordinates put every lane in the base binary window. Interleaving and shifting back give the claimed width-$`n`$ words. [Native scalar and variable-width construction](which-entire-layers-of-a-multiplicative-cube-fit-inside-the-ordinary-salem-sums.md#normalizing-all-products-in-one-layer)

On the normalized indicators of the resulting squarefree layers, neighboring levels have matrix entries at least $\sqrt{(k-j)(j+1)}/(2k)$. For fixed $s=r$, the lower path tends after rescaling to the Hermite path used for the upper bound. For growing $s$ with $s=o(k)$, restrict to $s-\lfloor\sqrt s\rfloor\le j\le s$. Across these levels the entries are uniformly $(1-o(1))\sqrt{s/k}/2$. The positive sine vector gives $\rho\ge(1-o(1))\sqrt{s/k}$. This proves the stated spectral laws.

## Optimizing the return certificate over all times

Write $`B(s)=\rho^{2s}/\mu^{*2s}(1)`$ for $s\ge1$ and $B(0)=1$. Under the sublinear-width hypotheses of the third assertion, with probability tending to one,
```math
      \sup_{s\ge0}\log B(s)=(1+o(1))n/m .
```
The choice $s=\lfloor n/m\rfloor$ attains this asymptotic, both natively and after reduction. Under the first assertion, for fixed $r$, the corresponding conclusion is
```math
      \sup_{s\ge0} B(s)\longrightarrow
           \max_{0\le j\le r}\frac{(\xi_{r+1}^2/2)^j}{(2j-1)!!}
```
with the zeroth term equal to one. In the exact star regime $B(s)\le2^{-s}$ for every $s\ge1$, since each of $s$ successive pairs can immediately cancel with probability $1/(2k)$.

For the growing case set $L=n/m$. The free return $R_k(2s)$ on $\mathbb Z^k$ bounds the actual return from below at all times. Pair counting gives
```math
       \log R_k(2s)=s\log(s/(e k))
                +O(\log(s+1)+s^2/k),\qquad 1\le s\le4L+1 .
```
Indeed unrestricted opposite pairings give the upper bound and pairings using $s$ distinct labels give the lower bound with the additional factor $(k)_s/k^s$. Consequently, uniformly over these times,
```math
      \log B(s)\le s(1+\log(L/s))+o(L)\le L+o(L).
```
The root $R_k(2s)^{1/(2s)}$ is nondecreasing by the Fourier integral and monotonicity of probability-space norms. At $s=\lceil4L\rceil$ it exceeds $\rho$ by a limiting factor $\sqrt{4/e}>1$. Thus all larger times yield $B(s)\le1$. At $s=\lfloor L\rfloor$ the private factors force the native return to be free. At the reducing primes a nonzero difference of the positive and the negative products in a $2s$-step word has norm at most $\exp(2s(mH+O_K(\log m))+O_K(1))<p$, since $2H<\log2$. The returns remain exactly free at this time. The eigenvalue asymptotic and the same pairing estimate give the claimed lower bound.

For fixed $r$ and fixed $s$, the pair count gives $k^s R_k(2s)\to(2s-1)!!/2^s$. This bounds the limit superior of $B(s)$ by $b_s=(\xi_{r+1}^2/2)^s/(2s-1)!!$. All $s\le r$ lift their returns by the same norm bound, since $2r\theta H<\log2$, and attain their stated limits. For uniformity over all $s$, choose a fixed $S$ large enough that $b_S<1$. The root-monotonicity argument removes every $s\ge S$ for all sufficiently large $n$, with probability tending to one. Finally $b_{s+1}/b_s=\xi_{r+1}^2/(4s+2)$, and the Hermite path has norm at most $2\sqrt r$ by its maximum row sum. The maximum is therefore attained in $0\le s\le r$.
