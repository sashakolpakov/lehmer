# The fewest separated full words in one cyclic subset-sum collision

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ of order at least $n$. Write $A=S_n(x)$ for the ordinary subset sums of $1,x,\ldots,x^{n-1}$, $Y=|A|$, $g=(\ln Y)/n$ and $Q=\ln p$. Use whole copies of this same set as digits. Two tuples of digits at positions $e_1<\cdots<e_k$ collide when they give the same sum $\sum_i x^{e_i}a_i$ and differ in at least one **endpoint value** $a_i\in A$. Two binary descriptions of the same digit never suffice.

Put $b=\lfloor\log_2 n\rfloor$ and retain multipliers with $|S_b(x)|\le e^{b/4}$. Fix

~~~math
 G=\lceil(\ln(n+1))^3\rceil,\qquad R=n+G,\qquad
 T=\left\lfloor\exp\!\left(\frac{(\ln Y)^2}{4n}\right)\right\rfloor,
 \qquad L=\frac{\ln p}{\ln Y}.
~~~

Let $d_{\rm block}$ be the smallest number of nonzero terms in a relation

~~~math
 \sum_{i=1}^k x^{e_i}z_i=0,\qquad
 z_i\in (A-A)\setminus\{0\},\quad
 0=e_1<\cdots<e_k\le T,\quad e_{i+1}-e_i\ge R .
~~~

The offsets can be chosen after seeing the prime, multiplier and all digit values. Their selection can depend on the collision. Normalizing the first offset to zero just multiplies the equation by a unit.

**On a density-one set of primes, at every sufficiently large prime and every retained multiplier,**

~~~math
                  d_{\rm block}\in\{\lfloor L\rfloor,\ \lfloor L\rfloor+1\}.
                                                               \tag{1}
~~~

The upper bound is the pigeonhole limit in $\mathbb F_p$. Thus even allowing the colliding copies to be chosen anywhere in this range can save at most one whole digit. For fixed $g>0$ the tested span is a positive power of $p$. For **consecutive starts** $0,R,2R,\ldots$ the same two choices for the first noninjective tuple length hold at **every** sufficiently large retained prime. Along $g\to0$, even with arbitrary offsets, the lower choice in (1) requires $\{L\}\le (\ln2)/4+o(1)$, where braces denote fractional part. In the smaller window $T_0=\lfloor e^{\sqrt n}\rfloor$, it requires $\{L\}=o(1)$. [Earlier count for powers of an Euler product](packing-ordinary-subset-sums-with-a-finite-euler-product.md#the-all-prime-block-bound) · [Separation of ordinary binary intervals in a number field](../2026-12-09/how-much-spacing-separates-actual-consecutive-binary-blocks.md)

## Why complete endpoint alphabets separate

The prefix condition supplies a nontorsion algebraic unit $\alpha$ with minimal polynomial $P$ vanishing at $x$ modulo $p$, degree $d<b$ and $H=\ln M(P)\le(\ln2)/2$. The equality partition on the full binary word is exactly the one at $\alpha$. Moreover,

~~~math
 J(H)=\tfrac12(1-e^{-2H})\le g\le H+d\ln(6n)/n,\qquad
 H\gg 1/\ln^3(3b).
~~~

Indeed, factor a signed difference at the short prefix. Its marked cyclotomic factors would have degree at least $\sqrt{n/2}>b$. At the prefix the norm of every nonzero native difference is below $p$. The native largest-atom bound then gives $J(H)\le1/4$. At the full width the norm bound $n^d e^{(n-1)H}<p$ again identifies the partitions. The last lower bound follows from Voutier. As $g\to0$ one has $H\to0$ and in fact $1/g-1/H=o(1)$, by the stronger native bound $g\ge H(1-Ce^{-c/H})$ and the displayed upper estimate. [Prefix transfer and native bounds](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#what-a-short-binary-collision-supplies) · [Stronger estimate at small height](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths) · [Voutier, Corollary 2](https://arxiv.org/abs/1211.3110)

Put $D=S_n(\alpha)-S_n(\alpha)$. Conjugate-coordinate packing gives $|D|\le(10n)^d e^{(n-1)H}$. At each conjugate $a$, a difference has modulus at most $n\max(1,|a|)^{n-1}$. Partition these real intervals and complex disks into cells of diameter less than one. The product of the numbers of cells is at most the claimed bound, counting a complex place twice. Distinct algebraic integers must differ by at least one at some conjugate by their nonzero integral norm.

For any $k\le n$, a combination $\sum_i\alpha^{e_i}z_i$ with $z_i\in D\setminus\{0\}$ and the indicated spacings is nonzero, with no upper limit on the offsets. Otherwise, isolate the last digit, writing $\alpha^{-e_k}$ times the earlier sum. At an expanding conjugate of modulus $r$, its modulus there is at most $kn r^{-G-1}$ by the last gap and the degree bound $n-1$ on each block. At every other embedding, use the last digit's own bound $n$. The nonzero integral norm of $z_k$ would be at most $(kn)^d e^{-(G+1)H}<1$. The last strict inequality holds uniformly because $d=O(\ln n)$ and $H\gg(\ln(3b))^{-3}$.

For the consecutive-start version a first modular collision at length $k\le n$ must therefore satisfy

~~~math
              Q\le d\ln(kn)+((k-1)R+n-1)H .
~~~

Only the nonzero endpoint differences are included in the native sum. Every such modular difference has a nonzero native representative. The bound follows by divisibility of the norm by $p$. Uniformly this yields $k\ge Q/(nH)-o(1)$, since $G=O((\ln n)^3)$ and $1/H$ is at most polylogarithmic in $b$. Pigeonholing at $k=\lfloor L\rfloor+1$ gives the upper bound, since $Y^k>p$. This $k$ is less than $n$ for all sufficiently large retained inputs, by the lower bound on $g$. Removing any zero differences and translating the first start gives a relation on at most $k$ blocks, also admissible in both $T$ and $T_0$, since $T,T_0\gg n^2$.

## Simultaneous control of offsets chosen from the prime data

In a dyad $X=2^{n-1}<p\le2X$, there are at most $\exp(O(b^2))$ possible marked polynomials from the prefix. This follows from $d<b$, $M(P)\le\sqrt2$ and the binomial coefficient bounds. For each $P$ use its native $Y_P=|S_n(\alpha)|$ to set $T$ by the displayed formula. This agrees exactly with the observed window at a retained root. Disregard labels without the stated degree and height bounds. For one label and one $k\le n$, there are at most $|D|^k(T+1)^{k-1}$ choices of nonzero digit differences and normalized offsets. Choose one signed word representative per difference. Each permitted sum is a nonzero algebraic integer and its norm has logarithm at most $d\ln(kn)+(T+n)H\ll T+1$ for the windows under consideration. Each prime giving a modular zero divides this norm.

For each label and each $k$ satisfying

~~~math
                k\big(\ln |D|+\ln(T+1)\big)\le\ln X-\sqrt n ,
~~~

discard those prime divisors. Their total log weight over all labels and $k$ is $O(Xn\exp(O(b^2)-\sqrt n))=o(X)$. Make the same deletion for $T_0$. The resulting prime set has relative density one. Thus at a surviving mark any relation with at most $n$ nonzero digits has

~~~math
 k\ge\frac{Q-O(\sqrt n)}{nH+n g^2/4+O((\ln n)^2)}
       \ge \frac Qn\left(\frac1H-\frac14\right)-o(1).
~~~

Here $g\le H+O((\ln n)^2/n)$ and $1/H\ll\ln^3(3b)$ absorb the rounding and degree errors uniformly. For $T_0$ the term $ng^2/4$ becomes $O(\sqrt n)$ and the $1/4$ disappears. To compare with $L$, the function $1/J(H)-1/H$ is increasing on positive $H$ because its derivative is $H^{-2}-(\sinh H)^{-2}>0$. Its maximum in the permitted range is $4-2/\ln2$. Therefore

~~~math
        L-k\le 4\ln2-2+\tfrac14\ln2+o(1)<1 .
~~~

Integrality proves (1) and the consecutive-start assertion. When $g\to0$, use $1/g-1/H=o(1)$ instead to get the two fractional-part conclusions.

The same sieve gives a test directly in terms of the observed difference set. On a density-one set, uniformly for all these retained roots, every cross-block relation of span $U=e_k$ with $k\le n$ and gaps at least $R$ satisfies

~~~math
                     k\ln\big((U+1)|A-A|\big)>Q-2\sqrt n .
~~~

Indeed $|D|=|A-A|$ because even the differences of two signed words have norm at most $(2n)^d e^{(n-1)H}<p$ when nonzero. For each $P,k$ use the largest integer window satisfying the sieve inequality above, omitting windows shorter than $R$. Its log norm bound is $O((T+1)n^2)$ even if $T$ is only of order $n$. The polynomial factor is absorbed by $e^{\sqrt n}$. This single choice covers all smaller $U$ simultaneously, and $Q-\ln X\le\ln2$.

## The collision probability without a prefix filter

Use starts $0,n^2,2n^2,\ldots,(k-1)n^2$ in this section. There is an absolute $C$ and a density-one set of primes with the following property at every sufficiently large prime in the set. For $x$ of order at least $n$ and $Y\le \sqrt p\exp(-C n/\ln n)$, independently choose $k$ uniform elements of $A$ and add them at these starts. If $W_k$ and $W'_k$ are independent samples of the resulting sum, then, simultaneously for $1\le k\le n$,

~~~math
      0\le\Pr(W_k=W'_k)-Y^{-k}\le p^{-1}\exp(Cn/\ln n).
~~~

The same upper bound holds for independent **fair binary words** at each start, subtracting $\Pr(W_1=W'_1)^k$ for their within-block coincidences. The two assertions use different distributions when distinct endpoints have different numbers of binary representations.

Indeed the square-root inverse and the endpoint sieve place every such $x$ off a zero-density set at a member of a dyadic list of $\exp(O(n/\ln n))$ nontorsion units, with degree at most $n$, bounded $H$, and exactly matching one-block partitions. For the binary words the matched partitions also give the same probabilities. For a listed source $H\gg1/\ln^3(3n)$, so the gap $n^2-n$ suffices for native separation of every pair of distinct endpoint tuples by the last-block norm proof above, also for these larger degrees. For a pair of tuples with different native values its difference has a nonzero norm of log absolute value at most $d\ln(kn)+k n^2H=O(n^3)$. The prime weight of modular coincidences for this pair, at any one or more roots of this label, is bounded by that norm log. At each prime, the supremum over marked roots of the excess collision probability is bounded by the probability that *some* such root gives an extra collision. Average over the native tuple pair in either law, and sum over the labels and $k$. The total prime weight of excess probabilities on the dyad is at most $\exp(O(n/\ln n))$. Markov's inequality removes $o(X/\ln X)$ primes at the stated threshold upon enlarging $C$. [Square-root catalogue and matching the original endpoint partition](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

There is a positive conclusion from **one** collision without the prefix filter, even when all starts are chosen after inspecting the input. Fix $k\ge2$ and $0<\kappa<1/k$. On a density-one set of primes, for every eligible $x$, if there is a cross-block collision on at most $k$ nonzero differences with starts through $p^\kappa$ separated by at least $n^2$, then

~~~math
             Y\ge p^{(1/k-\kappa)/\log_2 3-o(1)} .
~~~

To see this, in the preceding catalogue restrict to labels with $Y_P\le(2X)^\delta$ at any fixed $\delta<(1/k-\kappa)/\log_2 3$. Every root with $Y\le p^\delta$ belongs to such a label off the stated exceptional set, by exact one-block transfer. The native $|D|\le Y_P^{\log_2 3}$ by the binary-to-ternary comparison, since $D$ is a translate of the double sumset. Through $T=\lceil(2X)^\kappa\rceil$, the normalized-offset counts and log norms for at most $k$ nonzero digits now cost $X^{k(\delta\log_2 3+\kappa)+o(1)}=o(X)$ over all labels. Native separation at the larger gaps excludes a zero norm. Taking $\delta$ up to the displayed exponent on successively later dyadic tails proves the bound. For instance, at most five blocks with starts through $p^{1/20}$ yield $Y\ge p^{3/(20\log_2 3)-o(1)}$ from a single equality. [Sharp binary-to-ternary comparison for arbitrary subset sums](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md#counting-the-larger-words)

Here is an exact consequence valid for **all** eligible multipliers on these primes. Write $B_k=A+x^{n^2}A+\cdots+x^{(k-1)n^2}A$. Then

~~~math
            \min\{k\ge1: |B_k|\ge p^{1/3}\}
                         =\left\lceil\frac{\ln p}{3\ln Y}\right\rceil .
~~~

If $Y\ge p^{1/3}$ the first block suffices. Otherwise the preceding estimate applies. The upper bound $|B_k|\le Y^k$ rules out earlier times. At the indicated $k\le n$, if $Y^k\le p^{2/5}$ the expected excess multiplied by $Y^{2k}$ is the integer number of distinct ordered tuple pairs with equal sums, bounded by $p^{-1/5+o(1)}<1$. Thus all $Y^k$ tuples survive. If $Y^k>p^{2/5}$, Cauchy–Schwarz gives $|B_k|\ge (p^{-2/5}+p^{-1+o(1)})^{-1}>p^{1/3}$. The same reasoning replaces $1/3$ by any fixed exponent strictly between zero and one half, using an intermediate exponent between it and one half.

## A single cross-block collision and a five-block target

It suffices for the original finite cyclic growth problem to find one fixed $k$ such that every retained multiplier has a cross-block collision with at most $k$ nonzero digits, on a density-one set of primes. One may use the entire adaptive window $T$. By (1) a hit has $\ln Y>Q/(k+1)$ at all sufficiently large retained primes in the common density-one set. If arbitrarily small log measures existed, a fixed unit of sufficiently small $H>0$ would have reductions satisfying the prefix condition and $Y\le(6n)^d e^{nH}<p^{1/(k+1)}$ at a positive proportion of primes. For instance one may take primes splitting its normal closure. Eventually $\operatorname{ord}_p(x)\ge n$ there since the norm of $\alpha^i-1$ is at most $2^d e^{iH}<p$ for $1\le i<n$. Conversely a positive uniform cyclic rate gives such a $k$ immediately by pigeonholing at consecutive starts. [Finite cyclic gap equivalence and its prime quantifiers](../2026-12-11/one-fixed-power-removes-every-bounded-arity-test-on-a-small-measure-line.md#the-equivalent-finite-field-obstruction) · [Published finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

At the shorter window $T_0$, a universal hit with $k\ge4$ would actually imply $M(\alpha)\ge 2^{1/k}$ for every nontorsion unit. Indeed a fixed unit with $0<H<(\ln2)/k<1/4$ passes the prefix filter at all its sufficiently large scalar reductions by native packing. Take the density-one sieve above intersected with its splitting primes. Its own $P$ is in the sieve for all sufficiently large dyads. This label has $\ln|D|\le nH+O_\alpha(\ln n)$ and $k\ln(T_0+1)=o(n)$, so every nonzero combination on up to $k$ blocks is excluded there. This contradicts the proposed universal hit.

For the degree-ten Lehmer number $\tau$, the first noninjective length at consecutive starts is **exactly five** at every sufficiently large scalar reduction. Even the adaptive search over all separated offsets needs exactly five on the density-one prime set. In fact $1.176<\tau<1.177$, so $4(\ln\tau+(\ln\tau)^2/4)<\ln2<5\ln\tau$. At this fixed source the number of native signed differences has log size at most $n\ln\tau+O(\ln n)$, and $g\to\ln\tau$. For the latter limit, the increasing list of distinct ordinary subset sums at the positive real conjugate has consecutive gaps at most one. Inductively the old list and its translate by $\tau^j$ retain that property since $\tau^j\le1+\sum_{i<j}\tau^i$ for $\tau\le2$. Its span is at least $\tau^{n-1}$, and the native packing bound supplies the reverse exponential rate. The full-width partition transfers at every sufficiently large reduction. The norm test rules out four consecutive blocks and the sieve rules out four arbitrary blocks because of the strict first inequality. Five blocks collide by $Y^5>p$. [Benchmark polynomial and isolating bounds](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

More generally, for a fixed Salem number $1<\lambda<2$, the first noninjective consecutive-start length at every sufficiently large scalar reduction is exactly $\lceil\ln2/\ln\lambda\rceil$. This statement does not require the prefix filter. The real gap argument and native packing give $g\to\ln\lambda$, since $H=\ln\lambda<\ln2$ protects the original binary partition. The ratio $\ln2/\ln\lambda$ cannot be an integer since $\lambda$ is a unit. At every fixed $k$ below it, spacing separates the native digits and all extra equalities have nonzero norm below $p$. Above it, pigeonholing suffices. Allowing all starts through $T_0$ gives the same exact answer on a density-one set of primes for that unit, by the normalized-offset sieve at this single label. The argument also applies when the sole exterior conjugate is a positive real Pisot unit in $(1,2)$.

This leaves a specific five-block problem. For every retained multiplier on density-one primes, can one find $2\le k\le5$, starts through $e^{\sqrt n}$ separated by at least $n+G$, and nonzero differences of ordinary $n$-site sums whose shifted sum vanishes? A proof would give the uniform lower bound $2^{1/5}$. Four blocks already fail at the benchmark.
