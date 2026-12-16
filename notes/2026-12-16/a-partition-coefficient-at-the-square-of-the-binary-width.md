# A partition coefficient at the square of the binary width

Let $p$ be an odd prime, $x\ne0$ in $\mathbb F_p$, and $n=\lceil\log_2p\rceil$. Let $Y_m$ count the distinct subset sums of $1,x,\ldots,x^{m-1}$, put $k_m=\lceil\log_2Y_m\rceil$ and take $k_0=0$. Call a positive part size $m$ available if $k_m=k_{m-1}+1$. Let $A(p,x)$ be the number of partitions of $n^2$ into available parts, with 24 colors at each size and arbitrary multiplicities:

~~~math
 A(p,x)=[q^{n^2}]\prod_{m=1}^{n^2}(1-q^m)^{-24(k_m-k_{m-1})}.
~~~

This is one integer at the specified prime and multiplier. It uses only finite cyclic subset counts. The product is the reciprocal of the normalized Euler product in the [real-cusp comparison](the-modular-discriminant-error-from-crossings-of-binary-support-sizes.md).

Write $k=k_n$. There is an absolute $C$ such that at every prime and multiplier

~~~math
 k\ln(1+\lfloor n/k\rfloor)\ \le\ \ln A(p,x)\ \le\ C\sqrt{nk}.
                                                                    \tag{1}
~~~

When $k/n\to0$, the upper bound improves to $(4\pi+o(1))\sqrt{nk}$. In particular a uniform lower bound $\ln A(p,x)\ge cn$ for any fixed $c>0$ on a collection of marks is equivalent, up to changing $c$, to a uniform positive exponential rate for the original $n$ ordinary positions there. Applying this separately to each prime preserves any exceptions allowed in the prime-counting formulation.

There is an unconditional lower bound at **every** sufficiently large prime and **every** multiplier of order at least $n$:

~~~math
 \ln A(p,x)\ \ge\
 \left(\frac{6\pi}{\sqrt{\ln2}}-o(1)\right)
 n\left(\frac{\ln\ln n}{\ln n}\right)^{3/2}.                          \tag{2}
~~~

Moreover, if the uniform Mahler gap fails, there are primes tending to infinity and multipliers of order greater than $p^{1/3}$ with $k/n\to0$ and

~~~math
                \frac{\ln A(p,x)}{4\pi\sqrt{nk}}\longrightarrow1 .     \tag{3}
~~~

The constant in the slow-input upper estimate would thus be attained asymptotically by actual prime cyclic counts. In fact a failure forces linearly many near-equalities at one exact order on a positive proportion of primes in every large dyad, as proved below. To prove a positive gap it suffices to show that, at each such order on density-one primes, the count of near-equalities is $o(n)$ for some fixed positive tolerances. The lower bound (2) still falls short of the linear bound.

There is a separate comparison for the sharp first drop. Let $D_m=[q^m](q/F_{20}(q))$ for the product that retains the ordinary score widths of 2-adic valuation at most 20, starting at width 4096. The benchmark is optimal if and only if $D_{n^2}\ge A(p,x)$ along some sequence of primes tending to infinity and marks of order at least $n$. Indeed, at the benchmark all part sizes are available for $D_m$, so the inequality holds for every mark. After a drop only a finite number $s$ of part sizes are available for $D_m$. Bounding each of the $24s$ multiplicities by $m$ gives $D_m\le(m+1)^{24s}$, while (2) exceeds every fixed power of $n$. Thus even a polynomial factor of slack in this one-sided comparison preserves the implication. The comparison for the actual scores is unproved. [Score definition and finite-part dichotomy](which-binary-digits-of-the-minimum-score-recover-the-modular-discriminant.md)

## Counting partitions from the first crossings

Each $k_m-k_{m-1}$ is zero or one. Size one is available. For the first $k$ available sizes choose independently between zero and $\lfloor n/k\rfloor$ copies in the first color. Their total weight is at most $n^2$. Fill the remaining weight with ones of a second color. The first-color counts recover all the choices, proving the lower part of (1).

Put $K(u)=-\ln(1-e^{-u})$ for $u>0$. For any $t>0$ evaluation at $q=e^{-t}$ gives

~~~math
 \ln A(p,x)\le n^2t
   +24\sum_{j=1}^k K(jt)+24k\sum_{r\ge1}K(rnt).                       \tag{4}
~~~

Indeed $k_m\le\lceil m/n\rceil k$ by concatenating binary blocks, and $k_m\le\min(m,k)$ for $m\le n$. A measure placing one point at each of $1,\ldots,k$ and $k$ points at each positive multiple of $n$ therefore dominates the actual crossing count on every initial interval. Summing the positive decreasing kernel gives (4). The last sum is at most $\pi^2/(6nt)$ by its integral. For $t=2\pi\sqrt{k/n}/n$ the first sum is $O(k(1+\ln(n/k)))$, since $jt\le2\pi$ and $\sum_{j\le k}\ln(k/j)\le k$. The other two terms total at most $4\pi\sqrt{nk}$. This proves the upper estimates.

## A finite comparison with ordinary colored partitions

Suppose $0<b\le1$ and $k_m\ge bm$ through a width $T$. Put $L=\lceil1/b\rceil$, $s=\lfloor n^2/L\rfloor$ and $B=\lfloor T/L\rfloor$. The $j$th available size is at most $Lj$ for $1\le j\le B$. In every 24-colored partition with total weight at most $s$ and maximum part at most $B$, replace each $j$ by that $j$th size and retain its color. This is injective and gives total weight at most $n^2$. The actual coefficients are nondecreasing since one can append a one of a fixed color. Consequently $A(p,x)$ is at least the number of these bounded partitions divided by $n^2+1$.

If $s\to\infty$ and $B/\sqrt{s}\to\infty$, the logarithm of this bounded partition count is $(4\pi+o(1))\sqrt{s}$. Here is a proof allowing both parameters to vary. For $u\downarrow0$ with $Bu\to\infty$, the logarithm of the product evaluated at $e^{-u}$ is

~~~math
    24\sum_{j\le B}K(ju)=(4\pi^2+o(1))/u.
~~~

The Riemann sum converges by monotonicity and integrability. Under the probability measure proportional to $e^{-u\,\mathrm{weight}}$, the multiplicities are independent geometric random variables. The mean weight is $(4\pi^2+o(1))/u^2$ by integrating $v/(e^v-1)$. Its variance is $O(u^{-3})$ by summing $24j^2e^{-ju}/(1-e^{-ju})^2$. Fix $\delta>0$ small and use $u=(2\pi+\delta)/\sqrt{s}$. With probability tending to one the weight lies within $\delta/10$ times its mean of the mean and is below $s$, by Chebyshev's inequality. Undoing the weight on this interval gives the lower bound $(4\pi-O(\delta)-o(1))\sqrt{s}$ on the logarithm. Let $\delta$ decrease to zero. Evaluation at $u=2\pi/\sqrt{s}$ gives the matching upper bound. The constant $4\pi$ here comes from the 24 factors of the reciprocal discriminant. [Classical discriminant product](https://dlmf.nist.gov/27.14.vi)

## The uniform lower bound in the cyclic group

Write $v=(\ln\ln n/\ln n)^3$, $g=(\ln Y_n)/n$. If $g\ge\sqrt v/\sqrt{\ln\ln n}$, the first bound of (1) gives $\ln A/(n\sqrt v)\to\infty$ uniformly in this range. For example when $k/n\le1/2$ its lower bound is at least $k\ln(n/k)$, and $k/n\ge g/\ln2$. On $k/n\ge1/e$ the cruder bound $k\ln2$ already suffices.

In the remaining range $g=o(\sqrt v)$. The all-prime inverse and transfer theorem supplies a marked nontorsion unit with irreducible polynomial $P$, degree $d\le n$, and $H=\ln M(P)\le g+O(g^3)$. The entire partition by binary word value lifts simultaneously through width $T=\lfloor(\ln p)/(2g)\rfloor$. Indeed $g=o(\ln\ln n/\ln n)$ satisfies the theorem with room to spare. At its native unit the logarithm of the support is at least $m(1-e^{-2H})/2$ at every width $m$. Also $H\ge(9/4-o(1))v$ by Louboutin's bound, using $d\le n$ and eventual monotonicity of $(\ln\ln d/\ln d)^3$; the bounded degrees with small measure form a finite family. [Simultaneous modular transfer](../2026-12-15/the-first-extra-collision-and-the-growth-of-a-slow-prime-word.md#lifting-the-signed-differences) · [All-width native inequality](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md) · [Degree bound and the constant of Louboutin](https://arxiv.org/pdf/1211.3110#page=2)

Thus for any fixed $0<\epsilon<9/4$ we may take $b=(9/4-\epsilon)v/\ln2$ in the preceding partition comparison at all sufficiently large primes in this range. We have $L\sim1/b$, $\sqrt{s}\sim n\sqrt b$ and $B/\sqrt{s}\sim T\sqrt b/n\to\infty$. Division by $n^2+1$ loses only $O(\ln n)$ in the logarithm. Taking the lower limit and then $\epsilon\downarrow0$ proves (2).

## Necessity of the upper constant on a sequence

If the gap fails, take nontorsion algebraic units with $H=\ln M(P)\downarrow0$. At each fixed unit of degree $d$, choose an arbitrarily large prime splitting $P$ with a scalar root $x$ of order $>p^{1/3}$. The prime can also lie in any prescribed relative-density-one set. Completely split primes have positive density for a fixed splitting field. The primes in a dyad $(X,2X]$ excluded by the order bound divide a product of nonzero resultants $\operatorname{Res}(P,T^j-1)$ whose logarithm is $O_P(X^{2/3})$. [Split primes at the required orders](the-modular-discriminant-error-from-crossings-of-binary-support-sizes.md#one-finite-cyclic-group-for-an-entire-prefix)

Choose these primes successively so large that $d\ln(6n/H)=o(nH)$ along the sequence. For every $m\le T=\lfloor(\ln p)/(2H)\rfloor$, a difference of two native words with different values has absolute norm at most $m^d e^{mH}<p$. Hence the reduction preserves all these counts. In particular

~~~math
       \frac{1-e^{-2H}}2\le\frac{\ln Y_n}n\le H+\frac{d\ln(6n)}n.
~~~

The upper bound comes from the native conjugate box. Thus $k/n\sim H/\ln2$ and $k_m\ge bm$ through $T$ with $b=(1-e^{-2H})/(2\ln2)\sim k/n$. Now $T\sqrt b/n\to\infty$ and $\ln n=o(n\sqrt b)$. The bounded partition comparison gives $\ln A\ge(4\pi-o(1))n\sqrt b$, and (4) gives the matching upper bound. This proves (3). Conversely a high-order sequence with $k/n\to0$ supplies nontorsion units of log measure tending to zero by the same inverse theorem, irrespective of its partition counts.

## Many near-equalities at one exact order

Fix $\delta,\eta>0$, an integer $D\ge1$ and any prescribed $\epsilon(p)\ge0$ tending to zero. If the gap fails, then on a positive lower proportion of primes in each sufficiently large dyad there is a single order $r$ satisfying

~~~math
 p^{1/2+\epsilon(p)}<r,\qquad r\mid(p-1)/D,
~~~

for which at least $c_{\delta,\eta,D}n$ distinct multipliers of that exact order obey both

~~~math
       k_n/n<\delta,\qquad
       \left|\frac{\ln A(p,x)}{4\pi\sqrt{n k_n}}-1\right|<\eta .         \tag{6}
~~~

All constants can depend on the fixed source selected in the proof. Thus a bound $o(n)$ for the largest such count at one order, for some fixed $\delta,\eta,D$ on a density-one set of primes, would suffice for a positive gap. In the forward direction the published finite-field growth theorem gives zero such marks for some fixed $\delta>0$ on density-one primes under a positive gap. [Finite-field formulation, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

Choose a nontorsion unit $\alpha$ of arbitrarily small fixed log measure $H>0$ and degree $d$, with polynomial $P$. In $K=\mathbb Q(\alpha)$ choose a homomorphism $\lambda:\mathcal O_K^\times\to\mathbb Z$ nonzero on $\alpha$, and set $u=|\lambda(\alpha)|$. This exists by the unit theorem. If $(j,u)=1$, then $P(T^j)$ is irreducible and has the same Mahler measure as $P$. Indeed a root $\gamma$ with $\gamma^j=\alpha$ generates an extension of $K$ of degree $e\le j$. Its relative norm $w$ is a unit with $w^j=\alpha^e$. Applying $\lambda$ gives $j\mid e$, so $e=j$.

For this fixed source take primes splitting completely in the normal closure of $K(\zeta_D,\alpha^{1/D})$. A positive proportion in every large dyad do so. Fix a scalar root $z$ coming from $\alpha$ there. Its order divides $(p-1)/D$. At all but a density-zero set of rational primes **every** scalar root of $P$ has order above $p^{1/2+\epsilon(p)}$. Indeed the product of the resultants with $T^i-1$ through $i\le\sqrt{2X}/\ln X$ has log magnitude $O_P(X/(\ln X)^2)$ in $X<p<2X$. All smaller orders are excluded outside $o(X/\ln X)$ primes. The remaining orders through the claimed threshold are divisors of $p-1$ in $[p^{1/2-\epsilon'(p)},p^{1/2+\epsilon'(p)}]$ with $\epsilon'(p)=\epsilon(p)+3\ln\ln p/\ln p$. Erdős and Murty's theorem on divisors of shifted primes excludes this interval on density-one primes. [Shifted-divisor theorem as stated by Järviniemi after Lemma 1.1](https://arxiv.org/pdf/2106.09813#page=1)

Put $J(H)=(1-e^{-2H})/2$. On a further density-one set of primes the following holds simultaneously for every $1\le j\le n$ coprime to $u$, every scalar root $x$ of $P(T^j)$, and every $m\le T=\lfloor(\ln X)/(2H)\rfloor$:

~~~math
             Y_m(x)^{-1}\le e^{-mJ(H)}+X^{-3/4}.                        \tag{7}
~~~

To see this, choose the difference $F$ of two independent fair $m$-bit words. Its probability of vanishing at the native root $\gamma$ is at most $e^{-mJ(H)}$ by the native largest-atom estimate. All other draws have a nonzero integer resultant with $P(T^j)$ of log magnitude at most $dj\ln(2m)+mH$. Each distinct scalar root at which $F$ vanishes contributes a factor $p$, by multiplication on the power order and reduction modulo those maximal ideals. Summing the excess collision probabilities over dyadic primes and scalar roots thus costs only $(dj\ln(2m)+mH)/\ln X$ per pair $(j,m)$. The total over all pairs is polynomial in $\ln X$ for this fixed source. Outside $O_P(X^{3/4}(\ln X)^{O(1)})$ primes each excess is at most $X^{-3/4}$. The collision probability bounds $1/Y_m$ from above. This proves (7). In this whole range $mJ(H)\le(\ln X)/2$, so for any fixed $0<\rho<1$ and all sufficiently large $X$, $k_m\ge bm$ with $b=(1-\rho)J(H)/\ln2$.

There is also an upper estimate when $j\le a n$, with $a>0$ small and fixed after $\alpha$. At a modular solution $x^j=z$, separate the positions into the $j$ classes modulo $j$. Each evaluates into a scaled copy of a native support at $\alpha$ of its own length $v_i\le\lceil n/j\rceil$. The box estimate $\ln Y_{v_i}(\alpha)\le v_i H+d\ln(6v_i)$ gives

~~~math
        \ln Y_n(x)\le nH +dj\ln(6\lceil n/j\rceil)\le(1+\rho)nH
~~~

by taking $a$ sufficiently small. Therefore $b\le k_n/n\le(1+\rho)H/\ln2+O(1/n)$ simultaneously at these roots.

To justify choosing the constants in (6), first take a sequence of sources with $H_i\downarrow0$, and $\rho_i\downarrow0$. For source $i$, apply the bounded partition comparison using $b_i=(1-\rho_i)J(H_i)/\ln2$. In the successive limits of large dyads and then $i\to\infty$, we have $s\to\infty$ and $B/\sqrt{s}\asymp1/\sqrt{H_i}\to\infty$. The proof of the partition bound applies along every diagonal with sufficiently large dyads. Uniformly at the indicated roots it gives $\ln A\ge(4\pi-o(1))\sqrt{n k_n}$ since $b_i/(k_n/n)\to1$. The matching upper estimate follows from (4). Equivalently, for the fixed tolerances one sufficiently late fixed source works throughout all sufficiently large dyads: otherwise select successive failing dyads for infinitely many sources, contradicting the diagonal estimate.

Finally, on a positive proportion of the selected split primes there are $\gg n$ integers $j\le an$ coprime to both $u$ and $p-1$. For detail, first exclude all primes up to a large fixed $R$, including every prime divisor of $u$, from $j$. This leaves a proportion $c_R=\prod_{\ell\le R}(1-1/\ell)\gg1/\ln R$ with $O_R(1)$ counting error. The dyadic prime mean of $\sum_{\ell\mid p-1,\,\ell>R}1/\ell$ is $O(1/R)+o(1)$ by Brun–Titchmarsh through $\sqrt X$; the terms above $\sqrt X$ contribute $O(1/\sqrt X)$ pointwise. Choose $R$ so that the proportion with this sum $>c_R/4$ is smaller than half the split-prime proportion. The larger prime divisors of $p-1$ then eliminate at most $(an)c_R/4$ choices. For each remaining $j$, the unique $j$th root $x$ of $z$ has the same order $r$. These roots are distinct because $r>an$ and $z$ is a generator of its order-$r$ subgroup. This proves the claimed linear multiplicity at one order. [Brun–Titchmarsh sieve for inverse powers at the same order](../2026-12-09/testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md#many-multipliers-of-the-same-high-order)

### Orders above a fixed power and sparse exclusions

Using the earlier finite-list theorem, (6) can also be restricted simultaneously to $r>p^{1-\xi}$ for any fixed $0<\xi<1$ and to multipliers having **no signed return of any prescribed fixed weight or less** on the original word. The divisibility $r\mid(p-1)/D$ is retained. For example it suffices to bound the number of marks satisfying (6) by $o(n)$ at each exact order $r>p^{0.99}$ dividing $(p-1)/4$, after discarding every mark with a signed return on six or fewer sites.

Indeed under failure, the finite-list theorem supplies, for any fixed height cutoff, finitely many sources below it with no prescribed bounded-weight native return of **any** span. A positive lower proportion of primes in every large dyad carry at least one of their reductions at order $>p^{1-\xi/2}$. The primes may also be required to split in $\mathbb Q(\zeta_D)$: the finite-list argument permits a prescribed splitting field, and choosing the powers that avoid the sparse relations preserves the fields and ranks of conjugates in that argument. Raise these finitely many sources and marks to the power $D$. Their log measures increase by at most a factor $D$, the sparse exclusion persists, and the new orders exceed $p^{1-\xi/2}/D>p^{1-\xi}$ and divide $(p-1)/D$. [Sparse exclusions and high-order reductions](../2026-12-09/slow-binary-multipliers-without-sparse-relations-of-any-native-width.md#many-generators-at-one-prime-and-one-order) · [Finite-list theorem with a prescribed splitting field](../2026-12-09/testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md#a-direct-proof-with-a-finite-list-also-at-completely-split-primes)

Use this finite list in the proof of (7), taking the union of its density-zero exceptional sets and the product of the finitely many integers $u$. The cutoff $a$ for the inverse exponents can be chosen for the entire fixed list, and the prime sieve retains a fixed positive fraction of the integers through $an$. At a $j$th root $\gamma$ of a retained source $\alpha$ with $(j,u)=1$, grouping a proposed return by exponents modulo $j$ would give a nonzero signed return of at most the same weight at $\alpha$, by independence of $1,\ldots,\gamma^{j-1}$ over $\mathbb Q(\alpha)$. Hence every one of the fixed-weight difference polynomials has nonzero norm. If the bound on the weight is $w$, there are $O_w(n^w)$ such polynomials. At $j\le n$ each has log norm $O_{\alpha,w}(n)$, so excluding all their dyadic prime divisors for the entire list and every $j$ still costs only a polynomial in $\ln X$. This adds the sparse exclusion at every one of the common-order multipliers from (6). In passing to smaller height cutoffs all estimates are first taken on each fixed finite list. The lower bound on the order uses the cited high-order theorem; the preceding square-root interval has the separate shifted-divisor proof.

## The coefficient at reductions of a fixed Salem number

Fix a Salem number $\beta$ below the plastic number (the real root of $T^3-T-1$), and put $d=\deg\beta$, $h=\log_2\beta$, $a=(d-2)/\ln2$. For any root $x$ of its minimal polynomial modulo $p$, as $p$ tends to infinity,

~~~math
 \begin{aligned}
 \ln A(p,x)&=n\Phi(h)+12a(\ln n)^2+O_\beta(\ln n),\\
 \Phi(v)&=\min_{t>0}\left(t+24v\int_0^{1/v}-\ln(1-e^{-tu})\,du\right).
 \end{aligned}                                                        \tag{5}
~~~

In particular at every sufficiently large reducing prime the degree is two plus the nearest integer to

~~~math
       \frac{\ln2}{12(\ln n)^2}
           \left(\ln A(p,x)-n\Phi(k_n/n)\right).
~~~

Both inputs are finite group counts at the given prime. The onset depends on $\beta$.

Indeed the fixed-source estimate gives
$k_{\lfloor z\rfloor}=\min(hz+a\ln(1+z),n)+O_\beta(1)$ uniformly for $z\ge0$. In particular $k_n=hn+O_\beta(\ln n)$ since $h<1$. The minimum in (5) occurs at the unique solution $t>0$ of $24h\int_0^{1/h}u/(e^{tu}-1)\,du=1$, since the left side decreases continuously from infinity to zero. The same equation and its strictly negative $t$ derivative show that $\Phi$ is locally differentiable for positive $h$. [Prime-field support estimate and square-log cusp term](the-modular-discriminant-error-from-crossings-of-binary-support-sizes.md#the-cusp-term-from-the-conjugates-on-the-unit-circle)

Let $Z$ be the partition series with all available sizes. Its coefficients through degree $n^2$ agree with the finite product defining $A(p,x)$. At the minimizing $t$, integration by parts gives

~~~math
 \ln Z(e^{-t/n})=
 24\int_0^\infty k_{\lfloor z\rfloor}
                        \frac{t/n}{e^{tz/n}-1}\,dz.
~~~

Inserting $\min(hz,n)$ gives $24nh\int_0^{1/h}K(tu)\,du$. Up to a fixed $c n$ with $0<c<1/h$, the remaining count on $z\ge1$ is $a\ln(1+z)+O_\beta(1)$. The kernel there is $1/z+O_\beta(1/n)$. Its integral gives $12a(\ln n)^2+O_\beta(\ln n)$ after multiplying by 24. Below one the actual count is zero and the linear term has bounded integral. Above $cn$ the remaining count is uniformly $O_\beta(\ln n)$ and the kernel has bounded integral.

Under the probability law proportional to $e^{-t\,\mathrm{weight}/n}$ the total weight has mean $n^2+O_\beta(n\ln n)$. To see this, sum the decreasing function $u/(e^{tu}-1)$ at the available $u=m/n$. Replacing the cumulative count by $n\min(hu,1)$ costs $O_\beta(\ln n)$ by partial summation, since the two counts differ by at most that amount everywhere. Multiply by $24n$ and use the equation for $t$. The variance is comparable to $n^3$. Each of the $24n$ independent geometric multiplicities contributes $O_\beta(n^2)$ to the variance of the weight; a positive fraction contribute $\gg_\beta n^2$ since there are $\gg_\beta n$ available parts between $cn/2$ and $cn$. The sum of absolute third centered moments is $O_\beta(n^4)$, because $u^3e^{-tu}/(1-e^{-tu})^3$ is bounded for $u>0$.

The Berry–Esseen inequality gives normal approximation to the standardized weight with distribution-function error $O_\beta(n^{-1/2})$. Hence the interval $[n^2-n\ln n,n^2]$ has probability $\gg_\beta(\ln n)/\sqrt n$: its standardized endpoints are $O_\beta((\ln n)/\sqrt n)$ from zero and its standardized length is comparable to $(\ln n)/\sqrt n$. Undoing the weight there, and using monotonicity of the coefficients to pass from the interval to its right endpoint, costs $O_\beta(\ln n)$ in log count. The upper estimate is direct evaluation at $e^{-t/n}$. Thus $\ln A=\ln Z(e^{-t/n})+tn+O_\beta(\ln n)$, proving (5). Replacing $h$ by $k_n/n$ in its leading term also costs $O_\beta(\ln n)$ and proves the rounding statement. [Berry–Esseen inequality for independent summands, Theorem 1.1](https://www.math.uci.edu/~rvershyn/papers/berry-esseen.pdf)
