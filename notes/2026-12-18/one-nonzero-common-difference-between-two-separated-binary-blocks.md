# One nonzero common difference between two separated binary blocks

Let $p$ be prime, $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$. For a multiplier $z$ in any field put

~~~math
 S_j(z)=\left\{\sum_{i=0}^{j-1}a_i z^i:a_i\in\{0,1\}\right\},
 \qquad D_j(z)=S_j(z)-S_j(z).
~~~

Write $S_j,D_j$ at $x$. For a fixed integer $k\ge2$ set

~~~math
 g=\lceil(\ln n)^2\rceil,\qquad b=n+g,\qquad
 L=(k-1)n+(k-2)g,\qquad W=b+L=kn+(k-1)g.
~~~

**The test.** Find one nonzero residue in

~~~math
                        D_n\cap x^bD_L.                               \tag{1}
~~~

Equivalently, find signed words $A,B$ of lengths $n,L$ with $A(x)=x^bB(x)\ne0$. Each digit may be $-1,0,1$. The gap between the two blocks contains $g$ unused positions. Internal collisions giving zero on both sides do not count.

**Theorem.** The following assertions are equivalent.

1. For some $\delta>0$, every sufficiently large prime and every $x$ of order at least $n$ satisfy $|S_n|\ge p^\delta$.
2. For some fixed $k$, test (1) succeeds at every sufficiently large prime and every such $x$.
3. For some fixed $k$, test (1) succeeds on a set of primes of relative natural density one, at every sufficiently large prime of that set and every $x$ with $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$.

Any $k$ in assertion 3 must be at least five. For that same $k$, on a possibly smaller density-one set and at **all** orders at least $n$,

~~~math
            |D_n|\ge p^{1/k},\qquad
            |S_n|\ge p^{(1-O(e^{-ck}))/k}                              \tag{2}
~~~

for an absolute $c>0$. The binary estimate with unspecified absolute constants also holds at every sufficiently large prime. On the density-one set the explicit estimate below gives $|S_n|>p^{0.199998}$ if $k=5$ works. The existence of a fixed $k$ remains open.

The [earlier separated-block test](../2026-12-17/the-decoding-threshold-for-separated-ordinary-subset-sums.md#almost-consecutive-blocks-suffice-for-the-conjecture) asks for a bound on the probability of decoding a tuple of endpoints. Here one pair of different decompositions suffices, even if its probability is tiny. The [earlier merger bound](ordinary-growth-from-a-merger-across-an-empty-interval.md) uses a separate short-word hypothesis. The present uniform test has no such condition. Its converse uses reductions of fixed algebraic units across primes. It gives no inference from an isolated success at a single prime.

## How many common differences are forced

The following calculation works at every prime, every nonzero $x$ and every integer $g\ge0$. Define

~~~math
    Y=|S_n|,\qquad
    A=S_n+x^bS_n+\cdots+x^{(k-2)b}S_n,\qquad
    R=\max_t |S_n\cap(t-x^b A)|.
~~~

For $k=2$ take $A=S_n$. Then

~~~math
 \begin{aligned}
        R&\ge\left(Y^k/p\right)^{1/(k-1)},
        \\ |D_n\cap x^bD_L|&\ge |D_n\cap x^b(A-A)|\ge\min(p,2R-1).
 \end{aligned}                                                         \tag{3}
~~~

Indeed map $S_n^k$ into the field by sending a tuple to $\sum_{i=0}^{k-1}x^{ib}u_i$. Given its value $t$, there are at most $R$ possibilities for $u_0$. Subtract that choice and divide by $x^b$. The remaining tuple has the same form with one fewer term, and padding by zeros keeps its tail inside $A$. The last entry is determined. Thus each fiber has size at most $R^{k-1}$, proving the first bound. For a maximizing intersection $E$, the difference set $E-E$ lies in both $D_n$ and $x^b(A-A)$. Now use Cauchy–Davenport and $A\subseteq S_L$.

In particular the number of **nonzero** common differences is at least

~~~math
        \min\left(p-1,\ 2\left\lceil(Y^k/p)^{1/(k-1)}\right\rceil-2\right).
~~~

Assertion 1 gives assertion 2 for any $k>1/\delta$, with a positive power of $p$ different witnesses. Assertion 2 gives assertion 3. The theorem even holds if one requires all the internal gaps of $A$ to remain empty in the second block, by (3) and the inclusion above.

## What a single witness forces across primes

For every nontorsion algebraic unit $\alpha$, write $d=[\mathbb Q(\alpha):\mathbb Q]$, $H=\ln M(\alpha)$ and

~~~math
          b_{\pm}(\alpha)=\lim_{j\to\infty}\frac{\ln |D_j(\alpha)|}{j}
                       =\inf_{j\ge1}\frac{\ln |D_j(\alpha)|}{j}.
~~~

Concatenation gives subadditivity. Also $b_{\pm}(\alpha)\le H$. Indeed in the real space of conjugate coordinates, counting a complex pair as two real dimensions, divide coordinate $z$ by $\max(1,|z|)^{j-1}$. All the values lie in the maximum-norm ball of radius $j$. Distinct values have distance at least $e^{-(j-1)H/d}$ by the nonzero integral norm of their difference. Packing disjoint balls of half that distance gives $|D_j(\alpha)|\le(2j+1)^d e^{(j-1)H}$.

We claim that assertion 3 forces

~~~math
                 H\ge b_{\pm}(\alpha)\ge (\ln2)/k                       \tag{4}
~~~

for **every** such unit. First consider an equality $A(\alpha)=\alpha^b B(\alpha)\ne0$ of the type in (1). At a conjugate $z$ outside the unit circle, $|B(z)|\le n|z|^{-g-1}$ by the first word. At all other conjugates $|B(z)|\le L$ by the second. Thus

~~~math
             1\le |N(B(\alpha))|\le L^d e^{-(g+1)H}.
~~~

This is impossible for all sufficiently large $n$ with $\alpha,k$ fixed, since $H>0$ and $g/\ln n\to\infty$. This is the [separation argument for native blocks](../2026-12-09/how-much-spacing-separates-actual-consecutive-binary-blocks.md).

If $kH<\ln2$, all relations in (1) lift at every sufficiently large reduction of $\alpha$. A nonzero value of $A(\alpha)-\alpha^b B(\alpha)$ has absolute norm at most $W^d e^{(W-1)H}<p$, whereas a modular equality would make $p$ divide it. This proves the obstruction from the measure alone.

For the stronger claim, suppose $k b_{\pm}(\alpha)<\ln2$. In a dyad $X<p\le2X$ with $X$ a power of two, $n,W$ are fixed. For each distinct nonzero value in $D_W(\alpha)$ exclude the prime divisors in the dyad of its absolute norm. Each value costs $O_{\alpha,k}(1)$ primes since the log norm is at most $d\ln W+(W-1)H=O_{\alpha,k}(\ln X)$. The total cost is at most

~~~math
                         X^{k b_{\pm}(\alpha)/\ln2+o(1)}=o(X/\ln X).
~~~

At every remaining reduction, a signed word of width $W$ vanishing modulo $p$ vanishes at $\alpha$. No pairwise comparisons of distinct nonzero values are needed. If (1) succeeded, we would obtain the impossible native equality above, since a native zero on either side would reduce to zero too.

There is a positive proportion of primes with a reduction of this fixed unit in the order interval of assertion 3. Indeed take primes splitting completely in the normal closure of $\mathbb Q(\sqrt\alpha)$, so the reductions are squares. The finitely many possible fixed roots have orders greater than $\sqrt p$ outside a density-zero exceptional set by the [short-relation sieve](../2026-12-14/the-independent-phase-count-at-every-order-through-the-square-root-on-typical-primes.md#excluding-short-congruences-at-all-these-orders), together with the elementary small-order exclusion in the [split-prime construction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#one-prime-one-root-and-two-choices-of-width). The dyadic exclusions above have density zero. This contradicts assertion 3, proving (4). The [degree-ten Salem unit](../2026-12-17/the-decoding-threshold-for-separated-ordinary-subset-sums.md#a-fixed-number-of-blocks-for-the-original-problem) has measure less than $1.1763<2^{1/4}$, so $k\ge5$.

## Returning to ordinary binary sums

The [all-prime inverse bound (4)](counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md#transferring-the-largest-probability) gives a nontorsion unit with $H\ll (\ln |S_n|)/n$ whenever this ratio is sufficiently small and the order is at least $n$. Indeed the largest atom is at least $1/|S_n|$. Thus (4) gives assertion 1, even outside the primes used to test (1).

For the sharper density-one bounds use the [endpoint sieve](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve). On a dyad as above, outside $o(X/\ln X)$ primes, every eligible $x$ with $|S_n|\le B=(2X)^{1/k}$ has a nontorsion unit source $\alpha$ of degree at most $n$ and bounded $H$, from a list of size $X^{o(1)}$. Here $k\ge5$ puts $B$ below the sieve threshold.

For each source stop at the first $j\le n$ where $|D_j(\alpha)|>B$, or at $n$ if there is no crossing. There are at most $3B$ endpoints since each extra digit has three choices. Delete primes dividing the norms of their nonzero pairwise differences. Each difference costs $O(\ln(2n))$ dyadic primes by the bound $d\ln(2n)+nH$ on the log norm. The total cost is at most $X^{2/k+o(1)}$. If $|D_n|<p^{1/k}$, then $|S_n|\le |D_n|\le B$ and a crossing is impossible by injectivity at the stopping width. Thus reduction preserves the signed support at width $n$, contradicting $|D_n(\alpha)|\ge 2^{n/k}\ge p^{1/k}$ from (4).

Repeat the same deletion with $S_j$ in place of $D_j$. At any remaining mark with $|S_n|\le B$ the ordinary support at width $n$ is preserved. For each integer $t\ge1$ the [native collision estimate (3)](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#finding-one-label-before-preserving-every-endpoint) and Cauchy–Schwarz give

~~~math
 \begin{aligned}
 \ln |S_n|&\ge n A_t(H)\ge n A_t((\ln2)/k),
 \\ A_t(u)&=u+\frac1t\ln\frac{\vartheta(\pi^2t)}
                              {\vartheta(\pi^2t e^{-2tu})},
 \qquad \vartheta(v)=\sum_{j\in\mathbb Z}e^{-vj^2}.
 \end{aligned}                                                        \tag{5}
~~~

Indeed $A_t(u)=t^{-1}\ln(\vartheta(1/t)/\vartheta(e^{2tu}/t))$ by Gaussian summation, so it is increasing. The last lower bound in (5) holds also when $|S_n|>B$ since $A_t(u)\le u$ and $B=2^{n/k}$. Taking $t$ nearest to $k/(2\ln2)$ gives (2) from $\vartheta(v)-1\le 2/(e^v-1)$. At $k=5$ take $t=4$. Then $4\pi^2 2^{-8/5}>13$, giving $`A_4((\ln2)/5)/\ln2\ge 1/5-2/(4\ln2\,(e^{13}-1))>0.199998`$.

To retain the asymptotic binary estimate at every prime, suppose $k$ is large and put $u=(\ln |S_n|)/n$. We can assume $u<(\ln2)/k$. The [same all-prime lift](counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md#transferring-the-largest-probability) with $s=u$ supplies a source for which each residue represents at most $\exp(Cn e^{-c_0/u})$ native binary values. Indeed the [bound on the number of projections per fiber](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank) costs $O(n(1+w)e^{-2w})$ in the logarithm, and the lift gives $w\gg1/u$. Hence

~~~math
      u\ge n^{-1}\ln |S_n(\alpha)|-C e^{-c_0/u}
       \ge A_t((\ln2)/k)-C e^{-c_0 k/\ln2}.
~~~

The same choice of $t$ proves the binary part of (2) after changing the absolute constants. For bounded $k$ the positive exponent already follows from (4) and the inverse bound.

All arguments work with any prescribed nonnegative integer gap $g=o(n)$ satisfying $g/\ln n\to\infty$. The unresolved task is to rule out the zero-only intersection in (1) for one fixed number of blocks.
