# The eighteen short-collision ratios at the degree-ten Salem number

Let $\tau>1$ be the Salem root of Lehmer's polynomial $P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. At a prime $p$ let $x$ be any reduction of $\tau$ in $\mathbb F_p$ and put $n=\lceil\log_2p\rceil$. For a nonzero multiplier $b$, write $S_m(b)$ for all sums of subsets of $1,b,\ldots,b^{m-1}$, $Y_m(b)=|S_m(b)|$, and

~~~math
 D_m(b)=S_m(b)-S_m(b),\qquad
 R_m(b)=\{u/v:u,v\in D_m(b),\ uv\ne0\}.
~~~

Write $Z_m(p)$ for the multipliers where two different length-$`m`$ binary words agree. With independent fair bits at $b$, let $X_b$ be the endpoint at width $n$, let $H_n(b)$ be its Shannon entropy in nats, and let $K_n(b)=1/\Pr(X_b=X'_b)$ for an independent copy $X'_b$.

**Theorem.** On a set of primes of relative density one, for every sufficiently large $p$ and every such $x$,

~~~math
 R_n(x)\cap Z_{\lfloor n/3\rfloor}(p)=\{\pm x^j:-4\le j\le4\}.       \tag{1}
~~~

These 18 slopes are distinct. Within $R_n(x)$ the following three sets all consist of precisely the same ten slopes $`\{\pm x^j:-2\le j\le2\}`$:

~~~math
 \{b:Y_n(b)\le\sqrt p\},\qquad
 \{b:H_n(b)\le\tfrac12\ln p\},\qquad
 \{b:K_n(b)\le\sqrt p\}.                                             \tag{2}
~~~

Along every sequence of primes admitting a reduction, $\ln Y_n(x)/n\to\ln\tau$ as $p\to\infty$. The elementary stride argument at the end already forces all 18 slopes in (1). Thus this example attains that lower count even on a positive-density set of primes where $`\mathop{\mathrm{ord}}_p(x)>p^{1/3}`$.

## The collision roots in the field

Set $K=\mathbb Q(\tau)$ and $F=\mathbb Q(\tau+\tau^{-1})$. A nonzero signed polynomial has coefficients in $`\{-1,0,1\}`$ and specifies the difference of two binary words. The Salem-field classification gives all of its possible roots in $K$, over all word lengths. They are signed powers of the primitive positive relative norm-one generator of $K/F$ of house strictly below two, together with the golden-ratio units in $F$. The trace field $F$ has degree five, so it cannot contain $\sqrt5$. The positive generator is $\tau$. Indeed a smaller generator would itself be a degree-ten Salem number, since it has unit modulus at the four complex pairs and reciprocal positive values at the two real embeddings. Its house would be less than $\tau$. The fixed-field integral-basis certificate lists all algebraic integers in $K$ of house at most $7/5$, ruling this out. Independently, the published exhaustive degree-ten Mahler minimum rules out such a Salem number. [Salem-field classification](all-binary-collisions-in-a-salem-field.md) · [Fixed-field certificate](../2026-12-15/the-first-two-perron-numbers-in-the-field-of-lehmers-salem-number.md) · [Mossinghoff, Rhin and Wu, *Minimal Mahler Measures*](https://doi.org/10.1080/10586458.2008.10128872)

For the numerical cutoffs, $P(7/6)=-13481789/60466176<0$ and $P(20/17)=9504606389/2015993900449>0$. There is a unique root above one, so $7/6<\tau<20/17$. The integer comparisons $20^4<2\cdot17^4$, $7^5>2\cdot6^5$ and $3\cdot20^6<8\cdot17^6$ give

~~~math
 \tau^4<2<\tau^5,\qquad
 2\ln\tau+\tfrac13\ln3<\ln2,\qquad 2\ln\tau<\tfrac12\ln2.        \tag{3}
~~~

The complete signed-root list in $K$ is consequently $`E=\{\pm\tau^j:|j|\le4\}`$. Each member has some fixed finite collision and lies in $R_n(\tau)$ for $n\ge5$, by taking ratios of single powers with signs. The collision persists on reduction, and distinct list members remain distinct outside finitely many primes by the norms of their nonzero differences. This gives the inclusion of their reductions in (1) for all sufficiently large $p$.

## Transferring the two tests at the original width

Here is the prime count for a fixed Salem number $\lambda\in(1,2)$ with degree $d$ and $L=\ln\lambda$. Use its own field $K'=\mathbb Q(\lambda)$ and let $E'$ be all signed-word roots in $K'^\times$. At $X=2^{n-1}<p<2X$ lift every ratio at a reduction of $\lambda$ to a pair of nonzero $u,v\in D_n(\lambda)$ with $\bar v\ne0$. There are at most $n^{O_d(1)}e^{2nL}$ pairs. Indeed at each embedding $\sigma$ an element of $D_n(\lambda)$ has modulus at most $n\max(1,|\sigma\lambda|)^{n-1}$. After dividing by these coordinate bounds without the $n$, the distance between two distinct elements in the maximum norm is at least $e^{-(n-1)L/d}$ by their nonzero integer norm. Disjoint balls of half this radius about the points lie in a ball of radius $n+1$, giving $|D_n(\lambda)|\le (2n+2)^d e^{(n-1)L}$. [Embedding count for binary differences](one-ratio-with-a-late-first-binary-collision-and-its-relative-norm.md#one-witness-for-the-full-gap)

For any lifted ratio $z=u/v\notin E'$ and nonzero signed polynomial $W$ of degree $k<n$, the algebraic integer $v^kW(u/v)$ is nonzero. A collision at $\bar z$ of difference $W$ makes $p$ divide its absolute norm. The coordinate bounds just used give

~~~math
 \ln|N_{K'/\mathbb Q}(v^kW(u/v))|
    \le d\ln n+kd\ln n+k(n-1)L=O_{K'}(n^2).                        \tag{4}
~~~

Thus each pair and each $W$ can charge at most $O_{K'}(n^2/\ln X)$ primes in the dyad, across all reductions at once. At length $m\le n$ there are at most $3^m$ signed polynomials. A union bound shows that at most $n^{O_{K'}(1)}e^{2nL}3^m$ primes admit any such short collision at a slope outside the reductions of $E'$. For $\lambda=\tau$ and $m=\lfloor n/3\rfloor$, (3) makes this $O(X^{1-\delta})$ for some fixed $\delta>0$. This proves the reverse inclusion of (1).

For fair words, sample $W$ as the difference of two independent words of full length $n$. The probability of $W=0$ is $2^{-n}$. For each nonzero draw, summing (4) over the lifted pairs bounds the number of primes at which some ratio outside the reductions of $E'$ exhibits that collision. Averaging and applying Markov's inequality shows that, outside $O(X/(\ln X)^2)$ primes, every such ratio $b$ satisfies

~~~math
 \Pr(X_b=X'_b)\le 2^{-n}+n^{O_{K'}(1)}e^{2nL}/X.                      \tag{5}
~~~

The exceptional counts sum over dyads to a set of relative prime density zero. At $\lambda=\tau$ the right side is $p^{-1+2\ln\tau/\ln2+o(1)}$, strictly smaller than $p^{-1/2}$ by (3). Jensen's inequality gives $\ln K_n(b)\le H_n(b)\le\ln Y_n(b)$, so every slope outside the 18 exceeds all the thresholds in (2). [Resultant averaging at ratios of differences](testing-neighboring-multipliers-at-an-original-subset-sum.md#transfer-at-every-ratio-of-differences)

For $b=\pm x^j$ with $|j|\le2$, the same embedding count applied to the powers of $\pm\tau^j$ gives $Y_n(b)\le (2n+2)^{10}\tau^{2(n-1)}<\sqrt p$ eventually. For $3\le|j|\le4$ all equality tests between full-width binary words agree before and after reduction for every sufficiently large prime. A nonzero value of $W(\pm\tau^j)$ has absolute norm at most $n^{10}\tau^{|j|(n-1)}<p$ by (3). Now keep the $\lceil n/2\rceil$ even-index bits and condition on the other bits. At the embedding where $|\tau^j|=\tau^{|j|}$, the even-index powers are dissociated since $\tau^{2|j|}>2$. The highest differing term dominates all the lower ones. Thus every atom has probability at most $2^{-\lceil n/2\rceil}$ after reduction. It follows that $K_n(b)\ge2^{\lceil n/2\rceil}>\sqrt p$, even when $n$ is even since $p<2^n$. This proves (2) including the entropy assertion.

## Why the stride count is attained

At every prime, put $l=\lfloor\log_2Y_n(x)\rfloor\ge1$ and $J=\lfloor(n-1)/l\rfloor$. If $m>l$, then for each $1\le j\le J$ the positions $0,j,\ldots,lj$ fit in the original word. Their $2^{l+1}$ choices exceed $Y_n(x)$, so two give the same sum. Hence $x^j\in Z_m(p)$. Substitution of $-T$ and reversal of a signed difference prove the same for $\pm x^{\pm j}$. These slopes are all ratios of signed single sites. The two slopes $\pm1$ themselves have collisions for $m\ge2$. If $`\mathop{\mathrm{ord}}_p(x)>4J`$ then these $4J+2$ residues are distinct. This order condition holds for all large $n$ if $`\mathop{\mathrm{ord}}_p(x)\ge n`$, since $Y_n(x)\ge n+1$: adding a nonzero site increases a proper subset of $\mathbb F_p$ by at least one, until it fills the field.

At $x=\bar\tau$, the norm bound $n^{10}\tau^{n-1}<p$ transfers the entire original width-$`n`$ binary partition for all sufficiently large $p$. For real $1<\tau<2$ the sorted elements of $S_n(\tau)$ have consecutive gaps at most one. Inductively the next set is the union of this set and its translate by $\tau^n$. When their containing intervals are disjoint, the gap is at most $\tau^n-\sum_{i<n}\tau^i\le1$. When they overlap the gap bound persists. The span is $\sum_{i<n}\tau^i$, so $Y_n(\tau)\gg_\tau\tau^n$. Together with the embedding upper bound, this gives $\ln Y_n(x)=n\ln\tau+O(\ln n)$. By (3), $4<\ln2/\ln\tau<5$ and $\ln\tau/\ln2<1/3$. Thus $J=4$ and $m>l$ for $m=\lfloor n/3\rfloor$ eventually. Also $x$ has order at least $n$, since $x^k=1$ for $1\le k<n$ would give a binary equality at $x$ that fails at $\tau$. This proves the stated equality with the stride count.

Finally, the completely split primes of the normal closure of $K$ have positive density by Chebotarev's theorem. On a dyad the product of the nonzero norms of $\tau^k-1$ for $1\le k\le(2X)^{1/3}$ has logarithm $O_K(X^{2/3})$, since each summand is at most $10\ln2+k\ln\tau$. Removing its prime divisors and the exceptional primes above leaves positive density and order greater than $p^{1/3}$ at every reduction. This establishes the example at high order. Its positive original growth rate leaves open what a uniform lower bound would be for all eligible multipliers. [Order estimate at split primes](excluding-short-relations-at-a-power-of-the-original-slow-multiplier.md#a-sufficient-problem-about-one-finite-cyclic-group)
