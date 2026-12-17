# Multiplicative orders on every Hamming sphere of the original binary word

At a prime $p$ write $n=\lceil\log_2p\rceil$. For a multiplier $x$ of order at least $n$ let $W(x)=\sum_{j<n}w_jx^j$ for $`w\in\{0,1\}^n`$, and put $`Y=|\{W(x):w\in\{0,1\}^n\}|`$. Fix $0<\delta<1/2$ and $0<\epsilon<1$. There is a relative density-one set of primes on which the following holds simultaneously for every eligible multiplier with $Y\le p^{1/2-\delta}$, for all sufficiently large primes. Put $R=p^{1-\epsilon}/Y$.

* For **every word with nonzero endpoint**, at most $C_\epsilon$ of its one-bit neighbors have endpoint in any one multiplicative coset of a subgroup of size at most $R$. This includes cosets chosen after seeing the center, the multiplier and the prime.
* On the exact Hamming sphere of **any radius** $2\le t\le n-2$ about **every center**, including a word with endpoint zero, the proportion of words $v$ with $V(x)\ne0$ and $Y\mathop{\mathrm{ord}}_p V(x)>p^{1-\epsilon}$ is at least
  ~~~math
                            1-n^{-(1-\ln2)+o(1)} .
  ~~~
  This conclusion holds also for $t=1$ if the center has nonzero endpoint, and for $t=n-1$ if the complementary center has nonzero endpoint. Each sphere uses the uniform measure on its labeled words.
* In particular fix $0<s<1/2$, $0<\theta<1-s$. If a single such sphere has a fixed positive fraction of zero or order-at-most-$`p^\theta`$ endpoints, then $Y\ge p^s$ for every sufficiently large retained prime. Even a single coset of order at most $p^\theta$ containing sufficiently many one-bit neighbors of one nonzero endpoint gives this conclusion. All tests concern the original multiplier.

The arithmetic input for the one-bit test is the rank lemma for flipped words from the earlier proof of the multiplicative-order estimate. That estimate averages over the center. Here a list of possible sources and a count of their *distinct* endpoints allow selection of the center and the radius after reduction. The existence of a concentrating sphere at every remaining high-order multiplier is open. [Earlier random-center estimate and rank lemma](../2026-12-15/multiplicative-orders-of-almost-all-ordinary-subset-sums.md#one-word-relation-and-one-independent-center)

## The list of centers at one prime width

On the dyad $X=2^{n-1}<p<2X$, at all but $o(X/\ln X)$ primes any eligible $x$ with $Y\le p^{1/2-\delta}$ has a marked nontorsion unit source $\alpha$ on a common list of $X^{o(1)}$ polynomials. Its degree is at most $n$ and its log Mahler measure has an absolute upper bound. Indeed the inverse collision probability on the first $n-1$ positions is at most $Y$, below the catalogue threshold $\sqrt p/(\sqrt{\ln p}\ln\ln p)$. [Catalogue and the order exclusion](../2026-12-16/long-dilations-of-differences-of-symmetric-binary-blocks.md#source-and-size-of-a-difference-set)

At each source stop its native sets of ordinary endpoints at the first width with more than $U_0=(2X)^{1/2-\delta}$ values, or at width $n$ if no crossing occurs. Their sizes at most double in one step, so the stopped set has at most $2U_0$ values for large $X$. Delete the prime divisors of norms of its nonzero pairwise differences. Their log norms are $O(n^2)$ because all words have width at most $n$ and coefficients of magnitude at most one. Across all sources this deletion has total prime log weight $X^{1-2\delta+o(1)}$. At surviving marks below the size threshold there can be no crossing. The width-$`n`$ native endpoint set reduces injectively, so its size is exactly $Y$. This argument uses no reciprocity assumption on the source. It is the stopped-set argument applied at the indicated square-root margin. [Stopped sets](../2026-12-16/long-dilations-of-differences-of-symmetric-binary-blocks.md#source-and-size-of-a-difference-set)

## A uniform bound on the number of neighbors in one coset

Fix an integer $k$ with $1/k<\epsilon/2$ and put $J=2^{8(k+4)}$. Suppose a nonzero center has at least $J$ neighbors in a single coset of a subgroup of size at most $R$. Write $a=W(\alpha)$ and $z_j=a+\sigma_j\alpha^j$ for the native values of the selected neighbors, where $`\sigma_j\in\{-1,1\}`$. These values are nonzero since their reductions lie in the coset.

Take an anchor $`z_*`$ among these neighbors. If the group of ratios $`z_j/z_*`$ has rank $d$, the distinct pairs $(z_j/a,-\sigma_j\alpha^j/a)$ solve the two-variable unit equation in a group of rank at most $d+3$. Its generators besides the ratios in the first coordinate are $`(z_*,1)`$, $(a^{-1},a^{-1})$, $(1,\alpha)$ and a sign. Distinctness follows from nontorsion of $\alpha$. The Beukers–Schlickewei bound gives at most $2^{8(d+4)}$ solutions. Therefore $d\ge k$, and some $k$ of these ratios are multiplicatively independent. [Beukers and Schlickewei, Theorem 1.1](https://doi.org/10.4064/aa-78-2-189-199)

Divide the sources by native endpoint counts in dyadic bands $U\le Y<2U$. On such a band use $R_U=(2X)^{1-\epsilon}/U$, an upper bound for $R$. If $R_U<1$ no subgroup can qualify. Otherwise put $T=\lfloor R_U^{1/k}\rfloor$. Products of the $k$ selected ratios with exponents between zero and $T$ give more than $R_U$ exponent choices, but their reductions lie in the same subgroup of size at most $R_U$. Some nonzero signed exponent vector of maximum norm at most $T$ gives product one on reduction. Clearing all denominators gives a nonzero algebraic integer divisible by a place above $p$, since the selected native ratios are independent.

For each native center one can enumerate all $(k+1)$ anchor and ratio indices and their signs in at most $(2n)^{k+1}$ ways. This union permits all words giving that center, including those with different individual bits. Only the nonzero cleared differences are tested. Each is the difference of products of at most $2kT$ evaluations $a\pm\alpha^j$ on each side. A representative of $a$ is an ordinary width-$`n`$ polynomial, so the log absolute norm of such a difference is $O_k(n^2(1+T))$. Thus the total prime log weight for the band, from all sources, centers, index choices and exponent vectors, is

~~~math
 X^{o(1)}U R_U^{1+1/k}
 \ \ll_k\ X^{(1-\epsilon)(1+1/k)+o(1)}U^{-1/k}
 \ =\ O_\epsilon(X^{1-\epsilon/3}).
~~~

The first bound uses at most $2U$ distinct centers per source. The saving absorbs the $O(n)$ bands. Hence a further $o(X/\ln X)$ primes suffice to remove every failure, proving the coset bound with $C_\epsilon=J$. The exceptional dyads give relative density zero among the primes.

## From one coset to every Hamming sphere

On a relative density-one set, the divisor count satisfies $\tau(p-1)=n^{\ln2+o(1)}$. The nonzero elements of order at most $R$ are contained in at most $\tau(p-1)$ subgroups of size at most $R$. For each word with nonzero endpoint, the number of one-bit neighbors with nonzero small-order endpoints is consequently at most $J\tau(p-1)$. At most two further neighbors can hit zero, since the first $n$ powers of $x$ are distinct and there are only two signs. Call the resulting bound $B=2+J\tau(p-1)$. [Typical divisor count for shifted primes](../2026-12-15/multiplicative-orders-of-almost-all-ordinary-subset-sums.md#from-cosets-to-the-order-of-an-individual-endpoint)

For $2\le t\le n/2$, sample $t$ distinct positions in order and flip them. The final word is uniform on the exact sphere. Conditional on the first $t-2$ choices, at most two choices of the penultimate position give endpoint zero, including when the current endpoint is zero. If the penultimate endpoint is nonzero, at most $B$ choices of the final position can give zero or small order. The total failure probability is therefore at most $2/(n-t+2)+B/(n-t+1)$. This is at most $(2B+4)/n$. For larger $t$ use that the sphere equals the radius-$`n-t`$ sphere about the bitwise complementary center. The one-bit bound supplies the two stated endpoint cases. Choosing $\delta=1/2-s$ and any positive $\epsilon<1-s-\theta$ gives the growth implications.

The conclusions permit almost all neighbors of every nonzero center to have large multiplicative order even when $Y=p^{o(1)}$. For a proof of uniform exponential growth using these implications one still needs to force one of the indicated multiplicative concentrations somewhere on an ordinary sphere at each remaining mark.
