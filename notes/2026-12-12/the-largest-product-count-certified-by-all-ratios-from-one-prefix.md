# The largest product count certified by all ratios from one prefix

Fix a Salem number $1<\lambda<\sqrt2$, an integer $q_0\ge1$ and a complex root $\beta^{q_0}=\lambda$. Write $K=\mathbb Q(\beta)$, $H=\log M(\beta)$ and $d=[K:\mathbb Q]$. Let $A_n$ consist of the nonzero binary sums of the first $n$ powers of $\beta$. Take *every* ratio in $D_m=A_m/A_m$, including one, with uniform weight, and let $\rho_{n,m}$ be the largest eigenvalue of the resulting walk restricted to $A_n$. At this fixed source,
```math
   \max_{1\le m\le n}\log\big(|D_m|\rho_{n,m}^2\big)
                              \asymp_\beta \sqrt{n/\log n}.
```
The lower bound already occurs at some $m\asymp_\beta\sqrt{n\log n}$. Both bounds transfer to every sufficiently large degree-one reduction at $n=\lfloor\log_2p\rfloor$. The quantity $|D_m|\rho_{n,m}^2$ is a lower bound on the largest ordinary product multiplicity. For comparison, choosing a subset of the directions from a prefix of length $\lfloor n/2\rfloor$ gives logarithm $(2H\log2+o(1))n/\log n$ at the same source. [Optimized direction sets](which-uniform-multiplicative-walk-recovers-the-sharp-product-count.md#the-full-profile-as-the-permitted-prefix-grows)

## Comparing the graph with a greatest-common-divisor matrix

Put $X_l=e^{lH}l^u$, where $u$ is the real dimension of the embeddings of modulus one. The two window inclusions below also hold for the radical. Indeed the scales are $\lambda^{\lfloor l/q_0\rfloor-1}$ over the expanding base place, one over the contracting place, and $l$ over neutral places, with weighted product comparable to $X_l$. In the positive-lift case choose the normalized distinguished real coordinates in fixed positive intervals and the other lifts over the two real base places in balls of sufficiently small fixed relative radii. The inverse coefficient map puts the real lane coordinates in a compact subinterval of $(0,1)$. At neutral places it is a fixed linear map, where the base interior has radius proportional to the width. In the zero-centered case the coefficient correction is bounded at neutral places, so one obtains the same linear neutral radius. In each case shrink to a product subbox a fixed relative distance from zero in every coordinate. The lane lattice contains a fixed integer multiple of the maximal order. [The neutral radii and coefficient maps](simultaneous-invariance-under-every-ratio-of-short-ordinary-words.md)

 At width $l$ the common unit normalization puts all endpoints in an integral box of side lengths $O_K(X_l^{1/d})$. Conversely, after division by the same unit and a fixed conductor integer, the ordinary set contains all integral points in a product box of side lengths comparable to $X_l^{1/d}$ with every archimedean modulus comparable to $X_l^{1/d}$. In particular $|D_m|\asymp_K X_m^2$. Here are the details of the lower count. In the inner box the number of pairs generating relatively prime ideals together is $\gg_K X_m^2$. Sieve the finitely many prime ideals of norm at most $T$ first by counting residue classes on the lattice. Their surviving density is at least $\prod_{\mathfrak p}(1-(N\mathfrak p)^{-2})>0$. A larger common prime $\mathfrak p$ removes at most $O_K((X_m/N\mathfrak p)^2)$ pairs. Indeed the norm of a nonzero member of that ideal is at least $N\mathfrak p$ and the word box has norm bound $O_K(X_m)$; packing in the scaled box gives $O_K(1+X_m/N\mathfrak p)$ points, which is $O_K(X_m/N\mathfrak p)$ for a prime that actually occurs. Summing and then taking large fixed $T$ proves the lower count. Coprime pairs with the same ratio differ by a common unit, with all its archimedean moduli bounded above and below in these boxes, so have bounded multiplicity. Constants may be enlarged for bounded widths. [Balanced inner and outer word boxes](fixed-moments-of-the-number-of-ordinary-salem-factorizations.md#the-archimedean-window)

Write $M_m$ for the unnormalized adjacency matrix, so its norm is $|D_m|\rho_{n,m}$ by nonnegativity. If $w/u\in D_m$, the numerator and denominator of the reduced fractional ideal $(w/u)$ both have norm $O_K(X_m)$. For $I=(u),J=(w)$ this gives
```math
  \frac{(M_m)_{uw}}{\sqrt{|D_m|}}
                     \ll_K \frac{N\gcd(I,J)}{\sqrt{NI\,NJ}}.
```
The right side defines a nonnegative matrix on ideals of norm at most $B=O_K(X_n)$. Repeating an ideal for its several possible generators costs at most $n^{O_K(1)}$ in operator norm, by the unit lattice and the $O_K(n)$ log bounds at every embedding of a nonzero endpoint. Thus it suffices to bound the norm of this ideal matrix. Its integer counterpart is the classical critical GCD matrix on consecutive integers. [Hilberdink on arithmetical matrices](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/139/44/82846/an-arithmetical-mapping-and-applications-to-mit-omega-results-for-the-riemann-zeta-function)

For completeness an elementary norm bound for ideals follows. Fix small $\epsilon>0$. Multiply entry $(I,J)$ by $`(NI\,NJ)^{-\epsilon}`$, at cost at most $B^{2\epsilon}$ on the truncated norm. The damped matrix factors over prime ideals, with local matrix
```math
         T_q(a,b)=q^{-|a-b|/2-\epsilon(a+b)},\qquad a,b\ge0,
```
where $q$ is the norm of the prime ideal. One may restrict to the finitely many primes of norm $\le B$ and bound the compression by the product of the local norms. For all $q$ the undamped row sum gives the bound $(1+q^{-1/2})/(1-q^{-1/2})$. Take $Q=C/\epsilon^2$ with a sufficiently large absolute $C$. The small primes $q\le Q$ therefore cost $O_K(\sqrt Q/\log Q)$ on the log scale, by partial summation from $`\#\{\mathfrak p:N\mathfrak p\le t\}\ll_K t/\log(2t)`$. This last bound also follows by grouping the prime ideals over rational primes.

For $q>Q$, split off the coordinate $a=0$. The remaining block has norm at most $q^{-2\epsilon}(1+q^{-1/2})/(1-q^{-1/2})\le1-(1-q^{-2\epsilon})/2$. The squared norm of the off-diagonal column is $O(q^{-1-2\epsilon})$. Completing the square bounds $`\|T_q\|`$ by $1+O(q^{-1}/(q^{2\epsilon}-1))$. The large primes cost at most
```math
       O\left(\epsilon^{-1}\sum_{q>Q}\frac{1}{q\log q}\right)
                         = O_K(1/(\epsilon\log Q)),
```
again by the prime count. Taking $\epsilon=(\log B\log\log B)^{-1/2}$ proves the log norm upper bound $O_K(\sqrt{\log B/\log\log B})$, hence the asserted upper bound simultaneously for every prefix.

## A vector attaining this order for one prefix

Use all the narrow-principal degree-one prime ideals with norms $q$ in $[n,n^2]$, choosing a totally positive generator $a_q$ at each with log moduli $(\log q)/d+O_K(1)$ at every archimedean place. Here $q$ indexes the ideals with multiplicity if norms coincide. The prime ideal theorem in the narrow class and partial summation give $\sum 1/q\asymp_K1$ and $\sum (\log q)/q\asymp_K\log n$ on this interval. Let $W=\delta\sqrt{n/\log n}$ for a sufficiently small fixed $\delta>0$ and set $f_q=W/\sqrt q$. On subsets $S$ of these primes, take the unit vector
```math
          v(S)=\frac{\prod_{q\in S} f_q}{\prod_q(1+f_q^2)^{1/2}} .
```
Use a fixed $0<c<1$ to be specified below. For a pair $S,T$ set $I=S\setminus T$, $J=T\setminus S$, let $h=|I|+|J|$, and write $b(U)=\sum_{q\in U}\log q$ for any subset $U$. Give the pair weight
```math
             v(S)v(T)c^h\exp(-(b(I)+b(J))/2).
```
Its total mass is
```math
   Z=\prod_q\left(1+\frac{2c f_q}{\sqrt q(1+f_q^2)}\right)
                           \ge\exp(c_1 W)
```
for a fixed $c_1=c_1(c,K)>0$. Under the probability obtained by dividing by $Z$ the coordinates of the pair are independent. At each coordinate the unnormalized local probabilities of neither, both, and the two possible single occupations are proportional to $1,f_q^2,cW/q,cW/q$.

The expected log norm $b(S)$, and likewise $b(T)$, is $O_K(W^2\log n+W\log n)$. Choose a sufficiently small constant $\eta>0$ depending on the binary window. With $\delta$ small, both $b(S),b(T)\le\eta n$ with probability at least $3/4$ by Markov's inequality. The mismatch log sum $b(I)+b(J)$ has mean comparable to $W\log n$ and variance $O_K(W(\log n)^2)$. The signed difference $b(I)-b(J)$ has mean zero and variance of the same order. By Chebyshev's inequality, with probability tending to one the log sum is between two fixed positive multiples of $W\log n$ and $|b(I)-b(J)|\le W^{3/4}\log n=o(W)$. Call pairs satisfying all these conditions good. They carry at least $Z/2$ of the original mass for large $n$.

There is one scalar $g$ placing all $g\prod_{q\in S}a_q$ with $b(S)\le\eta n$ in $A_n$. Each product has positive real embeddings and archimedean logs bounded in magnitude by $O_K(\eta n)$ since each selected prime costs at least $\log n$. Use the simultaneous scalar with variable starting site and word width. With log center zero, its end allowance and archimedean loss are $O_K(\eta n+1)$, leaving a positive fraction of the $nH$ norm budget when $\eta$ is sufficiently small. Distinct subsets have distinct ideals. The vector supported on these endpoints with entries $v(S)$ therefore has norm at most one. [Simultaneous placement by one scalar](which-entire-layers-of-a-multiplicative-cube-fit-inside-the-ordinary-salem-sums.md#normalizing-all-products-in-one-layer)

For each good pair its ratio occurs in a short set $D_m$ where
```math
       m\asymp_K W\log n,\qquad
       \log X_m\le \tfrac12(b(I)+b(J))
             + C_K\big(h+1+|b(I)-b(J)|\big)+O_K(\log n).
```
To see this, apply the same scalar construction just to the two products on $I,J$. At every embedding their log moduli differ from the common center $(b(I)+b(J))/(2d)$ by $O_K(h+|b(I)-b(J)|)$. A width whose log norm budget $mH$ exceeds $(b(I)+b(J))/2$ by a sufficiently large fixed multiple of $1+h+|b(I)-b(J)|$ gives one scalar placing both in the short word. Rounding $m$ up costs at most $H$, and $\log X_m=mH+O_K(\log m)$. Here $h=O_K(W)$ for good pairs by their log sum. This proves both estimates.

Choose $c$ at the start with $c\le e^{-C_K}$ for the fixed scalar constant. Then $1/X_m$ is at least $c^h\exp(-(b(I)+b(J))/2-o(W))$ uniformly on the good pairs. As $\sqrt{|D_m|}\ll_K X_m$, summing the Rayleigh forms of $M_m/\sqrt{|D_m|}$ over the admissible prefixes counts at least $\exp(c_1W-o(W))/O_K(1)$. There are at most $n$ prefixes, and $\log n=o(W)$. At least one prefix therefore gives the claimed logarithmic lower bound. The comparison of two ordinary products transfers the entire graph at every prefix $m\le n$ to the stated reductions, since $2H<\log2$. [Product comparison at the prime](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#upper-estimate-and-exact-transfer)

This calculation gives a restriction on a particular finite test, using all short ratios with equal step probability and the two-step return. Selecting directions or changing walk time changes the test; the fixed-source upper bound above concerns precisely $|D_m|\rho_{n,m}^2$.
