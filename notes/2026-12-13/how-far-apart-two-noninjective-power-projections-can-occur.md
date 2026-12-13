# How far apart two noninjective power projections can occur

For a prime $p$, a multiplier $x\in\mathbb F_p^\times$ and a width $b\ge2$, let $A$ be the subset sums of $1,x,\ldots,x^{b-1}$. For an integer $k\ge1$, let $E$ consist of the integer times $t$ for which the map

```math
 (a_0,\ldots,a_k)\longmapsto \sum_{j=0}^k x^{jt}a_j,\qquad a_j\in A,
```

has two different input tuples with the same output. The period $`q=\mathop{\mathrm{ord}}_p(x)`$ is allowed. Two equal binary representations of one element of $A$ count as the same input.

With $b=n=\lceil\log_2p\rceil$, the following condition is equivalent to a positive Lehmer gap. There is a fixed $k$ such that, on a set of primes of relative density one, every sufficiently large $p$ and every $x$ of order greater than $2n^2$ satisfy

```math
                  3n\in E-E.                                             \tag{1}
```

The two witnesses can occur anywhere on the multiplicative orbit. The sums here use the same consecutive powers of a single dilation. Coincidences of generator sites already give $[-n+1,n-1]\subset E$, hence all separations through $2n-2$. The condition at $3n$ is open.

## A gap between exceptional times

Suppose $x$ is a scalar reduction of a nontorsion algebraic unit $\alpha$ in the number field $K=\mathbb Q(\alpha)$ of degree $d$. Write $H=\ln M(\alpha)>0$ and set

```math
                  U=(b-1)H+d\ln\big(b(k+1)\big),\qquad Q=\ln p.
```

For any $s,t\in E$ the separation obeys one of two inequalities.

```math
             |t-s|H\le 2U,\qquad
             k^2|t-s|H+2kU\ge Q.                                       \tag{2}
```

If $1\le k\le b-1$ and $Q>6kU$, the proportion over a full period satisfies

```math
           \frac{|E\cap[0,q)|}{q}\le \frac{2kU+k^2H}{Q}.              \tag{3}
```

Every interval of $T$ consecutive integers has at most $T(2kU+k^2H)/Q+2(2U/H+1)$ exceptional times. For example, suppose $b=n$, $H\to0$, $d\ln(2n)=o(nH)$ and $k=o(1/H)$ with $k\le n-1$. Then all but an $o(1)$ fraction of the times in a period give exactly $|A|^{k+1}$ different outputs. This concerns the actual orbit even when it occupies a vanishing fraction of the nonzero residues. Earlier one-dilation bounds count ratios of short words in multiplicative intervals. Earlier many-block estimates start the dilation near the original word and insert a spacer. [Ratios of short words](how-few-consecutive-powers-are-ratios-of-short-integral-words.md) · [Widely spaced copies of a power list](../2026-12-11/how-many-ordinary-endpoints-survive-in-widely-spaced-copies-of-one-power-list.md)

## One algebraic lift for a whole interval of times

Choose one binary word for each member of $A$. For any collision between different endpoint tuples, subtract their chosen words in each coordinate and evaluate at $\alpha$. Drop zero coefficients at the two ends, shifting the powers down so that the resulting polynomial $F(Y)\in\mathbb Z[\alpha][Y]$ has nonzero constant and leading coefficients. These two coefficients remain nonzero at the marked residue, by the choice of representatives. The degree $l$ is between one and $k$ since a single surviving coefficient cannot vanish there. Every coefficient is a signed word, so in each embedding $\sigma$ of $K$ its magnitude is at most $b\max(1,|\sigma\alpha|)^{b-1}$.

Write $h$ for the absolute logarithmic Weil height. If $\gamma$ is a root of such an $F$ and $e=[K(\gamma):K]$, then

```math
                        ed\,h(\gamma)\le U.                             \tag{4}
```

Indeed, if all roots are counted with multiplicity, the sum of $`d\,h`$ over all roots is the sum of the local logarithmic Mahler measures of $F$, using local degrees. This follows by factoring $F$, multiplying the local factors $\max(1,|\gamma|)$, and applying the product formula to its leading coefficient. At finite places the local Gauss norms are at most one. At each archimedean embedding the Mahler measure is at most the coefficient one-norm, bounded by $(k+1)b\max(1,|\sigma\alpha|)^{b-1}$. The $e$ conjugates over $K$ all have the same absolute height. This proves (4).

Fix a prime extending the given reduction and a compatible embedding in an algebraic closure of the local field. At a bad time $s$, its witnessing polynomial reduces to a polynomial having $x^s$ as a root. Its leading and constant coefficients are local units, so all its roots are local units. Reducing its factorization gives a root $\beta$ reducing to $x^s$. Take the least possible relative degree $e=e(s)$ among the witnesses and such roots. Thus $1\le e\le k$.

Put $\Delta=t-s$, $w=\alpha^\Delta\beta$ and $L=K(\beta)$. For any signed-word coefficient polynomial $G$ arising from a pair of tuples as above and having degree $l\le k$,

```math
       [L:\mathbb Q]h(G(w))
           \le eU+l[L:\mathbb Q]h(w)
           \le(e+k)U+ek|\Delta|H                                      \tag{5}
```

when $G(w)\ne0$. The first inequality bounds the finite factors using integral coefficients and the infinite factors using the coefficient one-norm. The second uses (4), $d h(\alpha)=H$ and subadditivity of height under multiplication. At a collision at $t$ the local reduction of $G(w)$ vanishes. A nonzero algebraic number vanishing at a finite place above $p$ has $[L:\mathbb Q]h(G(w))\ge\ln p$. Indeed the contribution of that prime ideal to the height of its inverse is at least the logarithm of the ideal norm. Consequently, whenever

```math
         |t-s|\lt L_e,\qquad L_e=\frac{Q-(e+k)U}{ekH},                    \tag{6}
```

every collision at $t$ is already an equality at $w$. Every native equality at $w$ also reduces to a collision between the corresponding chosen tuples. Thus one lift gives every partition in this interval. For any other bad $t$ in the interval, $w$ is a root of a witness at $t$ of relative degree $e$. Apply (4) to $w$ and $\beta$ and use $w/\beta=\alpha^\Delta$ to get

```math
                   |t-s|\le R_e,\qquad R_e=2U/(eH).                    \tag{7}
```

It also follows that $e(t)\le e$. When (6) holds, $Q>kU$ and $L_j$ decreases in $j$. Therefore (6) holds in the reverse direction with $e(t)$, which gives $e(s)\le e(t)$. The relative degree is the same at the two bad times. Formula (2) follows from (5)–(7) and $e\le k$.

## Counting a period without a degree loss

Under the hypotheses of (3), $L_e>2R_e$ and $R_e\ge2$ for every $e\le k$. Join two bad times whenever their distance is less than the larger of their two radii $L_e$. In each connected component the degree is constant and each edge has length at most $R_e$. The whole component has span at most $R_e$. Otherwise, starting from one endpoint of a pair at distance greater than $R_e$, some first step of a connecting path would reach distance in $(R_e,2R_e]$, contradicting (6)–(7). Every bad time between the extreme points of a component belongs to it. The distance from its rightmost point to the leftmost point of the next component is at least $L_e$.

Consider the half-open interval from the leftmost point of one component to the leftmost point of the next. If the first component has span $v$, this interval contains at most $v+1$ bad integers in a length at least $v+L_e$. Their fraction is at most

```math
       \frac{R_e+1}{R_e+L_e}
       =\frac{2kU+ekH}{Q+(k-e)U}
       \le\frac{2kU+k^2H}{Q}.
```

These intervals give a periodic partition, proving (3). In any finite interval there are at most two incomplete pieces and each contributes at most $2U/H+1$ bad integers.

## The separation test at the original width

If Lehmer's gap is positive, there exists $a>0$ with $|S_n(x)|\ge p^a$ at every sufficiently large prime and multiplier of order greater than $2n^2$. Indeed, a sequence with $\ln|S_n(x)|=o(n)$ has dissociated rank at most $\log_2 |S_n(x)|=o(n)$. The all-prime rank bound then gives nontorsion integral units with $\ln M\to0$. Choose $k$ with $(k+1)a>1$. The pigeonhole principle makes every time bad and gives (1). [All-prime rank bound, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md)

Conversely, if the infimum is zero, fix any $k$ and choose one nontorsion unit with $0<H<\ln2/(3k^2+2k)$. Its degree is fixed as $p$ grows. A positive proportion of primes in each sufficiently large dyad split completely in its Galois closure, by Chebotarev. Discard primes in $(X,2X]$ dividing any of the nonzero norms of $\alpha^j-1$ for $j\le 2\lceil\log_2(2X)\rceil^2$. The product has logarithm $O_\alpha((\ln X)^4)$, by the same embedding bound, so the discarded count is $o(X/\ln X)$. Each remaining split prime supplies an eligible $x$. For $b=n$ we have $U=nH+O_{\alpha,k}(\ln n)$. At separation $3n$, both alternatives in (2) fail for all sufficiently large such primes. This gives a positive-proportion obstruction to (1) for every proposed $k$. The proof works with any fixed separation $\lceil(2+\epsilon)n\rceil$ in place of $3n$ by decreasing the chosen $H$. [Positive-density prime transfer for a fixed unit](../../solved-conjectures/research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#an-aligned-loss-on-a-positive-proportion-of-primes)

The same equivalence holds if (1) is replaced by $|E\cap[0,q)|\ge\delta q$ for fixed $k$ and $\delta>0$. In the converse, choose the fixed $H$ small enough for the hypotheses of (3) and for its upper bound to fall below $\delta$.

At least one witness in (1) must involve three or more signed sites, even when the two times are arbitrarily far from zero. Indeed, a collision of just two signed generator sites in different blocks implies $x^{ht}=\pm x^v$ for $1\le h\le k$ and $|v|\le n-1$. A second such collision at $t+3n$ similarly supplies $h',v'$. Squaring both identities and eliminating $t$ gives

```math
                 6nhh'\equiv 2hv'-2h'v\pmod q.
```

For fixed $k$ the order condition eventually gives $q>6nk^2+4kn$. The congruence would then be an integer equality, implying $3n\le(n-1)(1/h+1/h')$. This is impossible. Thus even a count using all two-site coincidences throughout the orbit leaves (1) unresolved.
