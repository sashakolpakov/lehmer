# More than linearly many multipliers with a matching

## Statement

For an $n$-bit prime $p$ and $x\in\mathbb F_p^\times$, let $A$ be the ordinary subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Write $mA$ for $m$ copies of $A$ added together. A matching at level $m$ assigns to each $y\in mA$ two points of $y+A$, all assigned points distinct across the entire graph. Equivalently, by [Hall's theorem on the doubled left side](two-disjoint-choices-after-adding-one-copy.md#a-finite-graph-question),

~~~math
       \kappa_m=\min_{\varnothing\ne Y\subseteq mA}
                         \frac{|Y+A|}{|Y|}\ \ge\ 2.
~~~

Let $h$ be the infimum of log Mahler measures of nontorsion algebraic units. All logarithms below are natural.

**Theorem.** Fix $0<a\le1$ and $0<c<1-h/\ln2$. Put $m=\lfloor cn/\ln n\rfloor$. At every sufficiently large bit length, at least a proportion $n^{-2a}$ of the primes each have at least

~~~math
          \boxed{\displaystyle
          n\exp\left(a\ln2\,\frac{\ln n}{\ln\ln n}\right)}              \tag{1}
~~~

distinct multipliers $x$ of order greater than $p^{1/3}$ with a matching at level $m$. In fact $\kappa_m$ exceeds two by a fixed positive margin on these inputs.

The [fixed-field construction](many-multipliers-attaining-the-doubling-bound.md#counting-multipliers-at-a-single-prime) gives arbitrarily large fixed multiples of $n/\ln n$ on a positive proportion of primes. Here the proportion can shrink polynomially in $n$. In exchange, the count in (1) exceeds $n$ times every fixed power of $\ln n$.

## Radical degrees and the graph

Choose a nontorsion algebraic unit $\beta$ minimizing the log measure among such units up to a sufficiently large fixed degree bound that $H=\ln M(\beta)<(1-c)\ln2$. Take constants

~~~math
                 c\ln2\lt c_1\lt c_2<\ln2-H .
~~~

Write $K=\mathbb Q(\beta)$, $d=[K:\mathbb Q]$, $P$ for the minimal polynomial of $\beta$, and put

~~~math
              X=2^n,\qquad L=\ln n,\qquad Q=\frac{n}{dL}.
~~~

We will use integers $q$ in $[c_1 Q,c_2 Q]$. For each $q$, the [primitivity and norm argument](many-multipliers-attaining-the-doubling-bound.md#a-unit-with-all-radical-degrees) makes $P(T^q)$ irreducible. Any root $\gamma$ with $\gamma^q=\beta$ has degree $dq<n$ for large $n$ and log measure $H$.

Outside $O(Xe^{-\delta n})$ rational primes for some fixed $\delta>0$, every root of every such $P(T^q)$ modulo $p$ preserves all reading equalities on the first $n$ powers with digits from $0$ to $m+1$, in both directions. Indeed, by the [count of readings separated modulo the stride](the-largest-doubling-of-repeated-ordinary-subset-sums.md#attaining-the-bound-with-growing-degree), the log number of values at $\gamma$ of words with digits of absolute value at most $2(m+2)$ is at most

~~~math
       nH+dq\ln(m+2)+O_\beta(q\ln(2+n/q))
                         \le (H+c_2+o(1))n .
~~~

Each nonzero value has nonzero integer norm with log absolute value at most $nH+dq\ln(2n(m+2))$. Exclude the prime divisors of these norms for every tested $q$. A nonzero difference reducing to zero would force divisibility of its norm, whereas zero differences are multiples of $P(T^q)$ as polynomials. Also exclude primes dividing the norms of $\beta^i-1$ for $1\le i\le X^{1/3}$. Summing the log norms costs $O_\beta(X^{2/3})$ primes, absorbed by decreasing $\delta$. Thus every reduction of $\beta$ into $\mathbb F_p$ for a remaining $n$-bit prime has order greater than $p^{1/3}$.

For such a reduction $y$, each solution of $x^q=y$ gives the desired matching. Indeed, the free rank on the first $n$ powers of $\gamma$ is $dq$. Every subset of $mA$ and its sum with $A$ correspond bijectively to the same sets formed at $\gamma$. Hence [expansion of every subset under dilation](two-disjoint-choices-after-adding-one-copy.md#expansion-of-every-subset-under-dilation) gives

~~~math
          \ln\kappa_m\ \ge\ dq\ln(1+1/(m+1))
                         \ \ge\ c_1/c-o(1)>\ln2 .                    \tag{2}
~~~

Every solution has order at least that of $y$. For the same $y$, different $q$ give disjoint sets of solutions since any difference of two tested exponents is smaller in absolute value than $p^{1/3}$.

## A common supply of divisors

Take $R$ to be the largest product of consecutive primes starting at three with

~~~math
                         R\le \exp(aL-\sqrt L).
~~~

If $z$ is the largest included prime then $\ln R=aL-\sqrt L+O(\ln L)$ and $z=aL+O_a(L/(\ln L)^3)$. Here we use the classical prime number theorem with error $O(u/(\ln u)^4)$ for $`\pi(u)-\mathop{\mathrm{Li}}(u)`$ and the corresponding bound $O(u/(\ln u)^3)$ for the error in the sum of log primes. These follow, for example, by [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3) in a fixed quadratic extension of $\mathbb Q$, summing the two classes and applying partial summation. The next prime after $z$ is $O(z)$, which bounds the unused logarithmic allowance in $R$.

Write $\tau(R)$ for its number of positive divisors. Since $R$ is squarefree, expansion of $`\mathop{\mathrm{Li}}(z)`$ to two terms gives

~~~math
 \begin{aligned}
   \ln\tau(R)
      &=(\pi(z)-1)\ln2
      \\ &=a\ln2\,\frac{L}{\ln L}
          +a(1-\ln a)\ln2\,\frac{L}{(\ln L)^2}
          +O_a\left(\frac{L}{(\ln L)^3}\right).
 \end{aligned} \tag{3}
~~~

The positive second term will cover the cost of choosing extra prime factors even at $a=1$.

## Counting prime ideals with a common radical

Let $F=K(\mu_R)$ and $E=F(\beta^{1/R})$, with $\mu_R$ the group of roots of $T^R-1$. The extension $E/K$ is Galois and $[E:K]\le R\varphi(R)\le R^2$. We count degree-one prime ideals of $K$ of norm $p\in(X/2,X]$ splitting completely in $E/K$, omitting the rational primes excluded above. Their number is

~~~math
       N=(1+o(1))\,\frac{\mathop{\mathrm{Li}}(X)-\mathop{\mathrm{Li}}(X/2)}
                              {[E:K]}.                              \tag{4}
~~~

We also need that for each prime

~~~math
              \exp(\sqrt L/6)\le\ell\le\exp(\sqrt L/2),              \tag{5}
~~~

the fraction of these ideals with $\ell\mid p-1$ is $O_K(1/\ell)$, uniformly.

Here are the effective estimates for both claims. Take $s=1$ or $s=\ell$ as in (5), and set $F_s=K(\mu_{Rs})$, $E_s=E(\mu_s)$. Apply [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3) to $E_s/K$ with identity class and abelian subgroup $`\mathop{\mathrm{Gal}}(E_s/F_s)`$, cyclic of order dividing the odd integer $R$. With $f_s=[F_s:\mathbb Q]\le dRs$ and $\mathcal Q_s$ the maximum norm of a finite character conductor for this subgroup, the parameter satisfies

~~~math
 \ln\left(|\Delta_{F_s}|\,\mathcal Q_s f_s^{f_s}\right)
       \ll_K Rs\ln(2Rs)
       \ll_K n L\exp(-\sqrt L/2)=o(n).                               \tag{6}
~~~

Indeed the root discriminant of $F_s$ is $O_K(Rs)$ by the compositum and cyclotomic discriminant bounds. As in the [local conductor estimate](../2026-12-16/exponential-decay-from-a-divisor-of-the-multiplicative-index.md#an-upper-bound-for-power-residues-of-a-growing-list-of-algebraic-units), all finite conductors divide $R^3\mathcal O_{F_s}$. Outside $R$ the unit polynomial $T^R-\beta$ has unit discriminant. At a prime $v$ over $R$, with normalized valuation also denoted by $v$, Hensel's lemma shows that every element of $1+\mathfrak p_v^{2v(R)+1}$ is locally a power of exponent $R$. Local reciprocity then gives the conductor bound since all character orders divide $R$.

Thus the lower cutoff of the theorem is met at both $w=X/2,X$, and the relative errors are $o(1)$ uniformly. Indeed the two exponential errors have negative exponents of magnitudes at least constant multiples of $\ln w/\ln(|\Delta_{F_s}|\mathcal Q_s f_s^{f_s})$ and $\sqrt{\ln w/f_s}$. The main term for the prime-ideal count through $w$ is $`\mathop{\mathrm{Li}}(w)/[E_s:K]`$, with a possible subtraction of $`\mathop{\mathrm{Li}}(w^\sigma)/[E_s:K]`$ for an exceptional real zero $\sigma$.

For $s=1$ we detail why this subtraction is negligible, using the [descent for splitting means](../2026-12-16/how-often-a-fixed-source-hits-the-intermediate-index-divisors.md#splitting-means-for-a-fixed-root). A zero outside the region of [Thorner and Zaman, Theorem 3.1](https://arxiv.org/pdf/1803.02823#page=11) already satisfies $(1-\sigma)n\to\infty$ by (6). Inside that region the zero is simple. The odd-order subgroup has only the trivial real character, so this zero belongs to $\zeta_F$. Factor this zeta function over $K$ by the Hecke characters of the abelian extension $F/K$. A nonreal character contributing the zero would force its conjugate to do so too. The fixed factor $\zeta_K$ has no zero sufficiently close to one. Thus such a zero near one must come from a quadratic character, and is a zero of $\zeta_M$ for a quadratic extension $M/K$ contained in $F$. Its only possible finite ramification lies above the odd primes dividing $R$, so it is tame at every ramified finite prime. In particular $|\Delta_M|\le|\Delta_K|^2 R^d$ and $[M:\mathbb Q]=2d$. By [Stark's bound as stated in (1.4) of Thorner and Zaman](https://arxiv.org/pdf/1803.02823#page=2),

~~~math
                    (1-\sigma)^{-1}
                   \ll_K \ln(2R)+\sqrt R=o(n).
~~~

Outside the exceptional-zero region for $\zeta_M$ the logarithmic term alone suffices. Hence $`\mathop{\mathrm{Li}}(w^\sigma)=o(\mathop{\mathrm{Li}}(w))`$ at both endpoints. Subtract the two counts and discard $O_K(\sqrt X)$ ideals of higher residue degree and $O_K(Xe^{-\delta n})$ ideals above excluded primes. This proves (4).

For $s=\ell$ only the upper estimate is needed. The field $E$ is unramified over $\mathbb Q$ at $\ell$ for large $n$, since $\ell>z$ and $K$ is fixed. Every nontrivial subfield of $\mathbb Q(\mu_\ell)$ ramifies at $\ell$, so $[E_\ell:E]=\ell-1$. A degree-one ideal counted in (4) with $\ell\mid p-1$ splits in $E_\ell/K$. The upper count at $X$ is $`O(\mathop{\mathrm{Li}}(X)/((\ell-1)[E:K]))`$ even with a possible exceptional zero. Dividing by (4) proves the claimed uniform fraction.

## Counting the matching multipliers

For each $r\mid R$ with $r\le\sqrt R$, put

~~~math
              k=\lceil 2\sqrt L\rceil,\qquad U=(Q/r)^{1/k}.
~~~

Take $t$ to be a product of $k$ distinct primes in

~~~math
                  [c_1^{1/k}U,c_2^{1/k}U].
~~~

Each such prime lies in (5) for large $n$. Indeed $\ln(Q/r)\ge L/2-O_\beta(\ln L)$ and $\ln Q<L$, while $0<c_1<c_2<1$. This interval has length comparable to $U/k$. The prime number theorem with the error used above therefore supplies at least $C U/L$ primes for a constant $C>0$ independent of $r,n$, since $\ln U$ is comparable to $\sqrt L$. Choosing unordered $k$-subsets gives at least

~~~math
        \left(\frac{C U}{kL}\right)^k
          \ \ge\ \frac{Q}{r}\exp(-O(\sqrt L\ln L))                  \tag{7}
~~~

different products $t$. All $q=rt$ are in the tested interval. They are distinct across the pairs because $r=\gcd(q,R)$.

Give a pair $(r,t)$ weight $r$. For an ideal in (4), keep the pair if $\gcd(t,p-1)=1$. By (5) and the uniform fraction estimate, for every pair the fraction of ideals where it is lost is $O_K(k\exp(-\sqrt L/6))=o(1)$. Thus on average the lost weight is $o(1)$ times the total weight. At least half the ideals retain at least half the weight for large $n$.

At each such ideal, let $y$ be the reduction of $\beta$. Splitting in $E/K$ ensures $R\mid p-1$ and $y$ lies in $(\mathbb F_p^\times)^R$. For every retained pair the equation $x^{rt}=y$ has exactly $r$ solutions, since $z\mapsto z^t$ is bijective on $\mathbb F_p^\times$. They all satisfy (2) and the solutions for different pairs are disjoint. At least half the divisors of $R$ are at most $\sqrt R$, so the number of multipliers is at least

~~~math
             \frac{Q}{4}\,\tau(R)\exp(-O(\sqrt L\ln L)).
~~~

This gives (1) by (3), as $\sqrt L\ln L=o(L/(\ln L)^2)$. There are at most $d$ ideals per rational prime. By (4) and the prime number theorem the resulting proportion of primes is $\gg_K R^{-2}\ge n^{-2a}\exp(2\sqrt L)$ up to a fixed constant, which proves the theorem.

## A sufficient estimate allowing superlinear exceptions

In particular $h>0$ is equivalent to the following assertion. For some fixed $0<c<1$ and $0<a\le1$, at infinitely many bit lengths, outside a proportion $o(n^{-2a})$ of the primes, the number of multipliers of order greater than $p^{1/3}$ admitting a matching at level $\lfloor cn/\ln n\rfloor$ is at most

~~~math
                  n\exp\left(a\ln2\,\frac{\ln n}{\ln\ln n}\right).
~~~

If $h>0$, take $1-h/\ln2<c<1$ and use the [uniform upper threshold](two-disjoint-choices-after-adding-one-copy.md#sharp-thresholds). If $h=0$, the count obtained from (3) and (7) exceeds the displayed allowance by a factor tending to infinity on at least the proportion $n^{-2a}$ of the primes. Proving the asserted upper estimate for any such pair $a,c$ remains open.
