# A reflected signed word with small nonzero value on the prime circle

Let $p$ be an odd prime, $y\in\mathbb F_p^\times$, and $m\ge1$. For a sign $`s\in\{-1,1\}`$ consider the attainable residues
```math
  F(y)=\sum_{j=1}^m d_j(y^{m+j}+s y^{m-j}),\qquad d_j\in\{-1,0,1\}.
  \tag{1}
```
This uses original sites $0,\ldots,2m$, with an empty central site. The coefficients at paired sites agree for $s=1$ and are opposite for $s=-1$. Write $R_{s,m}$ for the least nonzero circle distance in (1), with value $p$ if no nonzero value occurs. Put $n=\lfloor\log_2p\rfloor$ and $m=\lfloor(n-1)/2\rfloor$.

For **either sign prescribed in advance**, Lehmer's conjecture is equivalent to the following one-witness assertion. For some fixed $\epsilon>0$, on a density-one set of primes, every sufficiently large prime and every $y$ of multiplicative order above $p^{1/3}$ satisfy
```math
                              R_{s,m}(p,y)\le p^{1-\epsilon}.                \tag{2}
```
Every nonzero value below the threshold qualifies, including distance one. The proof uses the fact that at a reciprocal nontorsion algebraic unit every nonzero reflected word in the original coordinates has irrational value.

## Comparing finite supports and excluding integer equalities

Write $S_m(y)$ for ordinary width-$`m`$ binary sums. Put $C_j=y^j+s y^{-j}$, and let $A_{s,m}$ be the subset sums of $C_1,\ldots,C_m$. Since
```math
              (y-y^{-1})y^j=C_{j+1}-y^{-1}C_j ,
```
we have $|S_m|\le2|A_{s,m}|^2$ at every $y^2\ne1$. Indeed the two readings obtained by summing this identity with binary coefficients on $0\le j<m$ range over $A_{s,m}$ and a union of two translates of $A_{s,m}$. Also $|S_n|\le4|S_m|^2$ since $n-2m\le2$. The binary choices in $y^mA_{s,m}$ have signed differences exactly (1), even when $s=-1$. Consecutive points of this set on the prime circle give
```math
                  R_{s,m}\le p/|A_{s,m}|\le 2p/|S_n|^{1/4}.
                  \tag{3}
```
The default covers the singleton case. This proves the forward implication from the ordinary high-order finite-field expansion criterion, with any $\epsilon<\delta/4$ when $|S_n|\ge p^\delta$. The trace case of the support comparison is recorded separately. [Trace support and native fibers](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-of-the-reciprocal-trace-powers.md) · [Finite-field quantifiers](https://github.com/1337isnot1337/solved-conjectures/pull/1319)

If Lehmer fails, fix a nontorsion unit $\alpha$ with $H=\ln M(\alpha)<\epsilon\ln2$ and with measure below the plastic number. Smyth's theorem makes its minimal polynomial reciprocal. Write $\iota$ for the field involution taking $\alpha$ to $\alpha^{-1}$. For every word (1),
```math
                       F(\alpha)=s\alpha^{2m}\iota(F(\alpha)).
```
If $F(\alpha)$ were a nonzero rational, then $\alpha^{2m}=s$, contradicting nontorsion. There are $O_\alpha((n+1)^d M(\alpha)^n)$ different algebraic values at width $n$. For each such reflected value $z$ and integer $0<|u|\le(2X)^{1-\epsilon}$, $X=2^n$, the nonzero norm of $z-u$ has $O_\alpha(1)$ prime divisors in $[X,2X)$. Comparing them all excludes $o(X/\ln X)$ primes. On the remaining primes admitting a reduction of $\alpha$ every such reduction misses (2). Completely split primes with high-order reductions have positive density, by Chebotarev and the elementary norm count for powers of small order. This proves the converse. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [Dyadic count and high-order reductions](when-erasing-initial-powers-makes-a-small-signed-sum-detect-lehmer.md#uniform-growth-and-the-converse-sieve)

## The first reflected hit at a fixed Salem number

Fix a Salem number $1<\beta<2$ and let $h=\ln\beta$, $d=\deg\beta$, $e=d/2$ and $K^+=\mathbb Q(\beta+\beta^{-1})$. For every fixed $C>0$, on one density-one set of primes and at each reducing root $y$ of $\beta$, simultaneously for both signs and $1\le m\le C\ln p$,
```math
      \ln(p/R_{s,m})=\min(mh,\ln p)+O_{\beta,C}(\ln\ln p).
      \tag{4}
```
In particular at the original $n$ sites the exponent of the first reflected nonzero residue is $1-\tfrac12\log_2\beta$. It is $0.882883739\ldots$ at Lehmer's degree-ten number. The first $m$ at which (1) reaches distance at most $p^{1-\epsilon}$ is
```math
               \epsilon\ln p/h+O_{\beta,\epsilon}(\ln\ln p),
               \qquad 0<\epsilon<1.
```
Thus the physical width $2m+1$ needed for the reflected witness is twice the corresponding leading term for unrestricted signed words with the fixed native integer range removed. [First unrestricted hit and its width](the-first-integer-gap-between-ordinary-subset-sums-in-the-prime-circle.md#sharp-location-and-first-hitting-time-at-a-fixed-salem-number)

For the upper bound on $R_{s,m}$, the real generators $a_j=\beta^j+s\beta^{-j}$ are strictly positive for both signs. Their ordinary subset sums have real gaps bounded by a fixed constant depending only on $\beta$. Indeed $a_j-\sum_{i<j}a_i\to-\infty$ since $1<\beta<2$. When one adjoins $a_j$, the new set is the old one and its translate. Its largest gap is at most the larger of the old gap and $a_j-\sum_{i<j}a_i$. Enlarging the constant for the initial indices proves the claim. The span of the support is $\gg_\beta\beta^m$, so there are $\gg_\beta\beta^m$ distinct algebraic binary sums.

For prime transfer, each signed difference $Z=\sum_j d_j(\beta^j+s\beta^{-j})$ belongs to $K^+$ for $s=1$. For $s=-1$ use $(\beta-\beta^{-1})Z\in K^+$ instead. Both are algebraic integers. Each nonzero such integer has absolute norm in $K^+$ at most
```math
                      C_\beta\beta^m(2m)^{e-1}.
```
There is one expanding real pair; all other coordinates are bounded by a constant times $m$. For fixed $\beta$ all sufficiently large reducing primes have $y^2\ne1$. Thus if this norm bound is less than $p$, the distinct binary values remain distinct modulo $p$. For larger $m\le C\ln p$, use the shorter prefix $m'=\min(m,\lfloor(\ln p-(e+2)\ln\ln p)/h\rfloor)$ and the nesting of the de-centered binary supports. Multiplication by $y^m$ restores the physical center without changing cardinality. Spacing now gives $\ln(p/R_{s,m})\ge\min(mh,\ln p)-O_{\beta,C}(\ln\ln p)$ at every sufficiently large reducing prime.

For the other direction all signed values in (1) at $\beta$ are images of width-$`m`$ signed sums $v$ on sites $1,\ldots,m$ under $v\mapsto\beta^m(v+s\iota v)$. The number of values is $O_\beta((2m)^d\beta^m)$ by the full-field lattice bound. All are irrational or zero. Screen against $0<|u|\le X\beta^{-m}/(2n)^{d+5}$ for $X=2^n$. Their norms of difference have logarithmic size $O_{\beta,C}(n)$ because $m=O_C(n)$. Over both signs and all these $m$ the sieve excludes $O_{\beta,C}(X/n^4)$ dyadic primes. If the sieve radius is below one, use $R_{s,m}\ge1$. Together these give (4). Although the physical centers change with $m$, this two-sided estimate holds simultaneously and proves the claimed first hitting time. In fact the first-hit upper bound improves to $\epsilon\ln p/h+O_\beta(1)$ at **every** sufficiently large reducing prime for each fixed $\epsilon<1$. At that choice of $m$, the trace norm is $O_{\beta,\epsilon}(p^\epsilon(\ln p)^{e-1})<p$, so the full real count $\gg_\beta\beta^m$ transfers. The implied threshold on $p$ can depend on $\epsilon$.
