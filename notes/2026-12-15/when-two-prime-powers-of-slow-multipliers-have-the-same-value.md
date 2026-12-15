# When two prime powers of slow multipliers have the same value

Let $n=\lceil\log_2p\rceil$ at an odd prime $p$. For $y\in\mathbb F_p^\times$ let $K_j(y)$ count the distinct sums of subsets of $1,y,\ldots,y^{j-1}$. Fix a rational $1<\lambda<\sqrt2$. Form just one set and its images under power maps,

~~~math
        B_p=\{y:K_n(y)<\lambda^n\},\qquad
        B_p^{[q]}=\{y^q:y\in B_p\}.
~~~

At $\lambda=2049/2048$, put $L_0=4.65\cdot10^{24}$. Apart from $O(X^{1/700})$ primes in each sufficiently large dyad $X=2^{n-1}<p\le2X$, the sets $B_p^{[q]}$ for **all distinct primes** $n/L_0\le q\le n$ are pairwise disjoint on residues of order at least $n$. Consequently, throughout that range,

~~~math
          y^q=z^r,\quad q\ne r,\quad \mathrm{ord}_p(y^q)\ge n
                \quad\Longrightarrow\quad
          \max(K_n(y),K_n(z))\ge(2049/2048)^n .                         \tag{1}
~~~

Only two ordinary subset-sum counts appear. The common value can have arbitrary subset sums. The proof below gives a finite list controlling such intersections on every fixed interval of positive relative indices. At shorter word widths a direct norm bound gives disjointness at every sufficiently large prime. [All-prime estimate](disjoint-large-powers-of-slow-multipliers-at-every-prime.md)

## The finite list for two prescribed indices

Fix a rational $t=a/b\in(0,1)$ in lowest terms. In each dyad take any two distinct primes $q,r$ with $q/n,r/n\to t$, for example the two largest primes up to $tn$. Restrict the common values $x$ to order $>2n^2$. When $\log\lambda<1/5$, order $\ge n$ suffices.

Write $h=\lfloor b/a\rfloor$. Over the integers enumerate the monic irreducible noncyclotomic factors of nonzero signed word differences of width at most $h+1$, after stripping initial monomials and fixing the leading sign. For each such $P$ and a root $\alpha$ compute $A=K_h(\alpha)$ and $B=K_{h+1}(\alpha)$ by polynomial remainders. Keep $P$ precisely when

~~~math
                     A^{(h+1)a-b} B^{b-ha}<\lambda^b.                  \tag{2}
~~~

**Outside a density-zero set of primes the intersection $B_p^{[q]}\cap B_p^{[r]}$ at the stated orders consists of exactly the scalar roots of the polynomials retained by (2).** A zero exponent in (2) simply omits that factor. Equality is impossible because the left side is an integer and $\lambda^b$ is a nonintegral rational. Thus this test determines the complete limiting distribution of the number of common values, including inside dyads, by counting the roots fixed by each element of the finite splitting group. The polynomial list and group depend only on $\lambda,t$.

There is an explicit degree cutoff before evaluating the counts. For a unit of degree $d$, its first $d$ powers are linearly independent over $\mathbb Q$. Thus $\log K_j(\alpha)\ge\min(j,d)\log2$. In the interpolation at $t$ this gives $f_\alpha(t)\ge\min(1,dt)\log2$, since the breakpoint $1/d$ is one of the interpolation knots. Every member passing (2) must therefore satisfy $d<(\log_2\lambda)/t$. At $\lambda=2049/2048$ this is below $3.3\cdot10^{21}$ throughout $t\ge1/L_0$. When $t$ tends to zero this cutoff grows.

For a concrete calculation take $\lambda=45/32$ and $t=1859/97172$. Here the two exponents in (2) are $1355$ and $504$. With $A=50{,}844{,}706$ and $B=67{,}376{,}948$, integer powers give

~~~math
 32^{97172} A^{1355}B^{504}
        <45^{97172}<32^{97172}(A+1)^{1355}(B+1)^{504}.
~~~

The cubic $T^3-T-1$ gives the unique minima $A,B$ at widths 52 and 53, up to sign, inversion and conjugacy. Hence (2) selects exactly the four sign and inverse polynomials of this cubic. They have disjoint roots away from finitely many primes and the same splitting field, of group $S_3$. The counts and their limiting prime proportions are

| Number of common values of order greater than $2n^2$ | 0 | 4 | 12 |
| --- | --- | --- | --- |
| Proportion of primes | $1/3$ | $1/2$ | $1/6$ |

The three-cycle, transposition and identity classes fix zero, one and three cubic roots respectively. [Certified width minima and splitting group](a-finite-degree-calculation-for-the-density-of-prime-root-indices.md#an-exact-cutoff-at-base-4532) · [Exact integer comparison](verify_prime_root_index_cutoff.py)

## Uniform lifting of two slow powers

Put $M=\lambda^n$ and $\beta=\log_2\lambda<1/2$. All exceptional counts in this section are bounded by $X^{2\beta+o(1)}$ for fixed $\lambda$. We give the sieve details since the exponent permits bases up to $\sqrt2$ even when more than one root maps to the same value. [Earlier inverse theorem for binary supports](../../research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md) · [Earlier transfer of labeled signed power relations](../../research/lehmer-mahler-measure/the-logarithmic-cutoff-for-power-relations-among-slow-binary-multipliers.md) · [Two unequal strides](../2026-12-13/the-prime-distribution-of-two-slow-powers-at-unequal-strides.md)

There is a list of $O(n^2 M)$ monic irreducible unit polynomials that covers every $y\in B_p$ in the dyad by some $P(y)=0\bmod p$. To see this, take two independent binary words of length $\ell=\lceil\beta n\rceil+2\le n$. At a slow mark their values agree with probability at least $1/M$ by Cauchy–Schwarz, while a formally identical pair costs $2^{-\ell}\le1/(4M)$. Taking $\lceil10nM\rceil$ independent pairs misses a fixed mark with probability at most $e^{-7n}$. There are at most $4X^2$ marks. Some choice therefore covers them all. Factor the nonzero differences after stripping initial monomials. Each resulting $P$ has degree at most $\ell-1$ and $H(P)=\log M(P)\le(\log\ell)/2$ by Jensen and Parseval, where $M(P)$ denotes Mahler measure.

Outside the stated exceptional primes, every covering polynomial at a slow mark has native count $K_n(\gamma)\le 2M+1$, for a complex root $\gamma$ of $P$. Otherwise select $\lceil 2M\rceil$ distinct native endpoints. If they reduce to fewer than $M$ residues, at least $M$ unordered pairs coalesce, by summing fiber sizes minus one. A prime for each such pair divides a nonzero absolute norm at most $n^{\deg P}e^{(n-1)H(P)}$. The sum of the dyadic prime incidences over all pairs is at most $O(n^{O(1)}M^2)$ per polynomial. Dividing by $M$ and summing over the list gives the asserted exceptional count. A cyclotomic $P$ gives order at most $2(\deg P)^2$ at its reductions. In the order-$`\ge n`$ version, its native order would be at least $n$. Then its first $n$ powers are distinct roots of unity, so $K_n(\gamma)\ge e^{n/5}>2M+1$ eventually. [Subset sums of distinct roots of unity](../../research/lehmer-mahler-measure/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md)

For every listed $P$ and prime $q\le n$ form the minimal polynomial of $\gamma^q$. Its degree is at most $n$ and its log measure is at most $qH(P)$. For distinct such polynomials $D,E$, the nonzero integral resultant has logarithm in absolute value bounded by

~~~math
         (\deg D)(\deg E)\log2+(\deg E)H(D)+(\deg D)H(E)
                    =O(n^2\log n).
~~~

Summing over all pairs costs $O(n^{O(1)}M^2)$ exceptional primes. Every representation $x=y^q$ with $y\in B_p$ at a remaining prime therefore gives the same minimal polynomial for the powered algebraic number. Choose one complex root $\alpha$ of that polynomial. For each representation choose a conjugate $\gamma$ of the covering root with $\gamma^q=\alpha$.

Fix $\eta>0$. Suppose a common value has two distinct indices $q,r\ge\eta n$. In the free part of the unit group of $K=\mathbb Q(\alpha)$ let $g$ be the gcd of the coordinates of $\alpha$. Write $\alpha=\zeta u^g$ there, with $u$ a nontorsion unit and $\zeta$ torsion in $K$. The absolute height power law gives $gH(u)\le H(\alpha)$, since $\deg u\le\deg\alpha$. Using $H(\alpha)\le n(\log\ell)/2$ and Voutier's bound $H(u)>2/\log^3(3\deg u)$ gives $g=O(n\log^4 n)$. Thus at most one prime $\ge\eta n$ divides $g$. For a remaining index $q$, taking the norm of $\gamma^q=\alpha$ down to $K$ shows $q\mid [K(\gamma):K]g$. It follows that $[K(\gamma):K]=q$. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

At that index, $1,\gamma,\ldots,\gamma^{q-1}$ are independent over $K$. Writing $n=qj+k$, $0\le k<q$, the native size is exactly

~~~math
                  K_n(\gamma)=K_j(\alpha)^{q-k}K_{j+1}(\alpha)^k .      \tag{3}
~~~

This size is at most $2M+1<2^n$. At least one occupied lane has a signed collision through width $\lfloor1/\eta\rfloor+1$. Thus $\alpha$ lies in a **fixed finite list** independent of $p$. For each member of this list $g$ is fixed, so eventually every index $\ge\eta n$ at this common value has the full extension degree. Consequently (3) holds for all of them.

At most $O_{\eta,\lambda}(n^{O(1)}M^2)$ further prime exclusions preserve all distinctions in (3) whenever its right side is $\le2M+1$. Indeed the anchor list is now fixed and each $q\le n$ requires at most $(2M+1)^2$ nonzero word-difference norms, of logarithm $O_{\eta,\lambda}(n^2\log n)$. Since the minimal polynomial of the full radical is $P_\alpha(T^q)$, this transfer holds at every slow root above the given scalar anchor. In particular $K_n(y)=K_n(\gamma)<M$. The modular lane product is at most the native one and at least $K_n(y)$, so they all agree. Concatenating the shorter blocks in the anchor itself gives $K_n(x)\le K_n(\alpha)\le K_n(\gamma)<M$ as well.

## Consequences for the natural width

In (1), take $\eta=1/L_0$. Every lane with nonzero multiplicity in (3) has width at most $L_0$. The native log support exceeds $\min(j,4.55\cdot10^{24})/2002$ by the width certificate and monotonicity. This exceeds $j\log\lambda$ throughout $j\le L_0$, since $\log\lambda<1/2048$ and $465\cdot2002<455\cdot2048$. The product thus exceeds $\lambda^n$. This contradicts the two slow roots. Here $2\beta<1/700$, using $\log(1+1/2048)<1/2048$ and $\log2>0.69$. The polynomial factors in the sieve fit in the exponent claimed in (1). This disjointness conclusion allows primes $q,r$ dividing $p-1$. [Uniform width certificate](an-all-prime-binary-subset-bound-through-four-septillion-positions.md)

For the prescribed indices in (2), apply (3) with $\eta=t/2$. In logarithms divided by $n$, its right side is $f_\alpha(q/n)$, the linear interpolation of $j^{-1}\log K_j(\alpha)$ at $1/j$. Since $f_\alpha$ is continuous and the list is finite, every common value eventually has a polynomial passing the strict test at $t$. Conversely, at each polynomial passing (2), nearby indices have native lane product $<M$. At a scalar root $x$, the product bounds $K_n(y)$ above for **any** $y^q=x$ by grouping exponents, whether the lane distinctions survive or not. The two roots exist whenever $q,r\nmid p-1$, meaning neither prime divides $p-1$. Brun–Titchmarsh shows that primes in either of the two excluded progressions have density zero in the dyad since $q,r\asymp n$. For each fixed nontorsion $\alpha$, the primes where a scalar reduction has order $\le 2n^2$ divide norms of $\alpha^u-1$, $u\le2n^2$, and number $O_\alpha(n^4)$. This proves the stated distribution by Chebotarev. [Interpolation and prime-index transfer](a-finite-degree-calculation-for-the-density-of-prime-root-indices.md)

Two further conclusions connect these intersections to the uniform problem. First, the largest fraction of all prime indices $q\le n$ whose images $B_p^{[q]}$ contain a single eligible residue has the same upper limit on density-one primes as the earlier exact splitting test. For fixed $\eta>0$, any common value with at least two indices $\ge\eta n$ automatically passes the splitting and anchor conditions at **every** such index, by the lifting above. A single index costs at most $1/\pi(n)$. Indices below $\eta n$ cost at most $\eta+o(1)$ of the fraction. Outside a density-zero set of primes, none of the primes in $[\eta n,n]$ divide $p-1$, by summing Brun–Titchmarsh over the range. The finite-list upper bound is unchanged if the high-order test is relaxed to $>2n^2$, or further to $\ge n$ when $\log\lambda<1/5$. The lower construction already passes the stronger order test. Taking $\eta$ down to zero gives an upper bound in prime density. A diagonal choice over $\eta=1/k$ gives a single density-one set on which the upper limit holds. More precisely the upper limit here is the least eventual upper bound after discarding a density-zero set, and each strictly smaller threshold is exceeded on a positive fraction of every large dyad when the limit is positive. [Exact cubic value and the profile at other bases](a-finite-degree-calculation-for-the-density-of-prime-root-indices.md)

Second, let $T$ be the supremum of $t\in(0,1]$ where some $f_\alpha(t)<\log\lambda$, taking $T=0$ for an empty set. The corresponding upper limit of the **second largest** index at a common value, divided by $n$ and maximized over eligible values, is exactly $T$. Assign zero when there is no pair. The same finite-list argument bounds it above. Below $T$, a strict crossing persists on an interval and (2) gives two indices as near that crossing as desired. A single index carries no such information, since any slow $y$ already supplies the image $y^q$. The uniform gap is equivalent to $T=0$ for some rational $\lambda>1$ in this range. The finite-width tests at rational $t$ give an integer generating function and a one-angle cancellation criterion for this exact zero. [Integer series and cancellation criterion](an-integer-series-for-the-last-prime-root-index.md)
