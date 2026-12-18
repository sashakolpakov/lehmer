# The lower quantile of ordinary subset sums over natural-width primes

For each $n$-bit prime $2^{n-1}<p<2^n$ and multiplier $x\in\mathbb F_p^\times$, write
~~~math
 Y_n(x)=\left|\left\{\sum_{i=0}^{n-1}\epsilon_i x^i:
                       \epsilon_i\in\{0,1\}\right\}\right|.
~~~
Let $L_n(p)$ be the minimum of $Y_n(x)$ over multipliers of order at least $n^2$. Sort these integers in increasing order, counting one entry per prime. If there are $N_n$ primes, let $Q_n(\theta)$ be entry $\lceil\theta N_n\rceil$ for $0<\theta\le1$. The statistic uses ordinary powers and cardinalities alone.

For a nontorsion algebraic unit $\alpha$ use the same definition of $Y_n(\alpha)$ in characteristic zero. Put
~~~math
 b_n=\min_\alpha Y_n(\alpha),\qquad
 b=\inf_\alpha\lim_{m\to\infty}\frac{\ln Y_m(\alpha)}m .
~~~
Concatenation gives $Y_{m+l}(\alpha)\le Y_m(\alpha)Y_l(\alpha)$, so the limit at each $\alpha$ is its infimum over widths. In particular $b_n\ge e^{bn}$. The fixed-unit packing bound $Y_n(\alpha)\le e^{n\ln M(\alpha)+O_\alpha(\ln(2n))}$ gives $b\le h=\inf_\alpha\ln M(\alpha)\le\ln\tau<0.163$, using the degree-ten benchmark $\tau$. [Native growth and packing bounds](the-exact-rate-of-small-doubling-targets-for-ordinary-prime-field-words.md#matching-upper-bound-at-every-sufficiently-large-width)

**Theorem.** If $\theta_n\to0$ and
~~~math
       \limsup_{n\to\infty}\frac{\ln(1/\theta_n)}{n}\le\ln2-2b,
       \qquad\text{then}\qquad
       \lim_{n\to\infty}\frac{\ln Q_n(\theta_n)}n=b.                    \tag{1}
~~~
Both $\theta_n=1/\ln(2n)$ and $\theta_n=2^{-n/2}$ work unconditionally. Formula (1) still holds when the lower order bound $n^2$ is replaced by any prescribed $r_n\ge\lceil3n/4\rceil$ satisfying $r_n=o(2^{n/2})$, including $r_n=n$. Thus a positive lower rate for one such finite-field quantile on one unbounded sequence implies a uniform positive Mahler-measure gap. Positivity of the rate remains open. The statistic differs from taking a median over linear readings of higher-order recurrences at each prime. [Exact minima with recurrence weights](exact-binary-minima-and-gram-ratio-bounds-from-one-arbitrary-prime.md)

## Counting primes below a native support threshold

At every sufficiently large $n$ and every integer $1\le T\le b_n/2$, the number of $n$-bit primes admitting a multiplier of order at least $\lceil3n/4\rceil$ and support at most $T$ is
~~~math
                              O\bigl(n T^2\ln(2n)\bigr).                \tag{2}
~~~
We use one sampled word difference and count how many distinct native representatives must merge. Deterministic sieves using all signed differences of a short prefix also preserve every part of a small binary partition at the primes they retain. [Deterministic representative sieve](../2026-12-12/the-entire-small-support-spectrum-in-one-prime-cycle-at-full-width.md#preserving-only-as-many-words-as-the-cutoff-needs) · [Counting mergers relative to the number of representatives](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#finding-one-label-before-preserving-every-endpoint)

Choose one witnessing multiplier at each prime being counted. Draw two independent uniform binary words of width $n$ and subtract their polynomials to get $F$. A witness $x$ satisfies $F(x)=0$ with probability at least $1/T$ by Cauchy–Schwarz, and $F$ is identically zero with probability $2^{-n}$. Since $2T\le b_n\le2^n$, the chance of a nonzero difference vanishing at a given witness is at least $1/(2T)$.

Fix a nonzero difference. Remove any initial power of the variable and normalize the leading sign. The resulting polynomial has at most $n$ irreducible factors, all monic with unit constant coefficient. Each has degree at most $n$ and log Mahler measure at most $(\ln n)/2$ by the squared coefficient norm of the signed polynomial and Jensen's inequality. At each detected witness at least one such factor $P$ vanishes modulo $p$ at $x$. A constant signed difference detects no witness.

Choose a complex root $\alpha$ of each factor with a witness. Its full width-$`n`$ native support has at least $2T$ members. For nontorsion $\alpha$ this follows from $b_n$. For a torsion $\alpha$ of order $j$, reduction gives $`\mathop{\mathrm{ord}}_p(x)\mid j`$, so at least $\min(j,n)\ge3n/4$ initial powers are distinct. The fair binary sum of $a$ distinct roots of unity has Shannon entropy above $0.2265a$, giving more than $\exp(0.2265\cdot3n/4)$ distinct endpoints. This exceeds $b_n$ for all sufficiently large $n$ by the benchmark packing bound. For the stated $n^2$ cutoff an elementary alternative excludes every cyclotomic factor: its degree would be at least $`\varphi(\mathop{\mathrm{ord}}_p x)>n`$ for large $n$, using $\varphi(r)\ge r/(1+\log_2 r)$. [Entropy of distinct roots of unity](a-discrete-gaussian-lower-bound-for-binary-sums-of-roots-of-unity.md)

Choose $2T$ words at $\alpha$ with pairwise distinct endpoints before performing any reductions. Each pair of words has a signed difference $E$ for which $\mathrm{Res}(P,E)$ is a nonzero integer. Its absolute value is at most $n^{\deg P} M(P)^{n-1}$, by multiplying the bounds for $E$ at the conjugates. Therefore each pair can coincide at a root of $P$ at only $O(\ln(2n))$ distinct $n$-bit primes. At a witnessing prime its $2T$ words take at most $T$ values, so at least $T$ unordered pairs coincide. Summing pair incidences and dividing by $T$ leaves at most $O(T\ln(2n))$ witnessing primes per factor. For each nonzero $F$ this bounds the number detected by $O(nT\ln(2n))$. Taking expectations and using the per-prime detection probability proves (2).

## The two sides of the quantile

If $b>0$, fix $0<s<b$ and apply (2) with $T=\lfloor e^{sn}\rfloor$. For large $n$ this is below $b_n/2$. The prime number theorem gives $N_n\asymp 2^n/n$. Thus the fraction with $L_n(p)\le T$ is at most $\exp[-(\ln2-2s)n+O(\ln(2n))]$, which is $o(\theta_n)$ under (1). This proves $\liminf \ln Q_n(\theta_n)/n\ge b$ by taking $s\uparrow b$. The lower bound at $b=0$ follows from $Y_n(x)\ge1$.

For the upper bound fix any nontorsion unit $\alpha$ with native rate less than $b+\epsilon$. The primes splitting in the normal closure of its field occupy a fixed positive fraction of each sufficiently large dyad, by Chebotarev's theorem. Primes at which a reduction of $\alpha$ has order less than $r_n$ divide the nonzero product of $N(\alpha^k-1)$ over $1\le k<r_n$. Its absolute logarithm is $O_\alpha(r_n^2)$, since $|N(\alpha^k-1)|\le2^{\deg\alpha} M(\alpha)^k$. Among $n$-bit primes this costs at most $O_\alpha(r_n^2/n)=o(N_n)$ primes. At each remaining split prime the reduction is an eligible ordinary multiplier, and every native equality persists. Hence $L_n(p)\le Y_n(\alpha)$ for a fixed positive proportion of primes at every sufficiently large $n$. Since $\theta_n\to0$, the quantile is at most $Y_n(\alpha)$. Taking upper limits and then decreasing $\epsilon$ proves (1). [Dyadic splitting and the order sieve](the-exact-rate-of-small-doubling-targets-for-ordinary-prime-field-words.md#matching-upper-bound-at-every-sufficiently-large-width)

## A finite certificate for the modular coefficients from one ordinary prime cycle

Fix $0<s\le\ln\tau$, with $\tau$ the degree-ten benchmark. Use the predetermined $n$-bit prime $p_n$ from the splitting rule for signed polynomials and let $u_n$ be its verified splitting prefix. Thus every monic signed host of degree $e\le u_n$ with nonzero constant coefficient splits there and all its roots have order at most $2e^2$ or at least $n^2$. We know $u_n\to\infty$. Write
~~~math
                 g_n=\min_{\mathop{\mathrm{ord}}_{p_n}(x)\ge n^2}
                          \frac1n\ln Y_n(x)
~~~
for the ordinary binary count at this prime, with no labels or recurrence weights. The following test has only finite hypotheses. [Splitting rule and its proof](the-exact-rate-of-small-doubling-targets-for-ordinary-prime-field-words.md#one-prime-chosen-before-the-target-or-multiplier)

Take positive integers $L,\ell$ with $\ell\le u_n$ and put $D=\max(1,\lfloor sL/\ln2\rfloor)$. Suppose
~~~math
       \ell(\ln2-s)>D\ln(1+2\ell),\qquad
       D\ln2+2s\ell^2<\ln p_n,\qquad
       L\ln(1+2n)\le n\ln2 .                                         \tag{*}
~~~
If $g_n\ge s$, then every odd score width through $L$ is retained at threshold $s$. Consequently the actual Euler product $V_s$ has the full nonzero residue at $q^{13^k}$ whenever $k\ge1$ and $13^k+1\le L$. Its integer coefficient there is positive throughout the longer range $13^k+1\le24\lfloor(L+1)/2\rfloor^2$. [Four residues in the original Euler product](how-closely-the-score-partition-counts-can-follow-the-modular-coefficients.md#four-residues-for-the-original-euler-product-at-powers-of-thirteen) · [Interval filled by the retained parts](how-many-nonzero-partition-counts-the-retained-score-prefix-forces.md#what-the-integer-coefficients-detect-at-powers-of-thirteen)

Indeed an omission at $m\le L$ has a witnessing unit $\alpha$ of degree $d\le D$ and log measure $H$ with $H+d\ln2/m<s$. At every width $v$ the archimedean packing estimate gives at most $(1+2v)^d e^{vH}$ native ordinary sums. The first inequality in (*) makes that count less than $2^\ell$ at width $\ell$. A difference of two words, trimmed at both ends, gives a monic signed host of degree $e<\ell$ for $\alpha$. The minimal polynomial then has a root $x$ at $p_n$. For $1\le j\le2e^2$ the nonzero integer $N(\alpha^j-1)$ has magnitude at most $2^d e^{jH}<p_n$. Evaluation at $x$ therefore excludes every such order. The splitting rule gives $`\mathop{\mathrm{ord}}_{p_n}(x)\ge n^2`$.

Reduction of native equalities gives
~~~math
            \ln Y_n(x)\le nH+d\ln(1+2n)
                     \lt ns+d(\ln(1+2n)-n\ln2/m)\le ns.
~~~
This contradicts $g_n\ge s$. The positivity range uses the $24$ copies of each odd size through $L$, whose subset sums fill the interval through their total.

For each fixed $L,s$ one can first take $\ell$ large enough for the first inequality. All the remaining conditions then hold at every sufficiently large $n$. It follows that $\limsup_n g_n>0$ on this single predetermined sequence already suffices for the gap. Conversely if $h>0$, choose a fixed digit cap $K$ large enough that the all-prime digit-box bound gives $\ln |K S_n(x)|\ge nh/2$ for all sufficiently large eligible inputs. Binary expansion bounds $|K S_n(x)|$ by $Y_n(x)^{\lceil\log_2(K+1)\rceil}$, giving $\liminf_n g_n>0$. Positivity at the predetermined primes remains open. [All-prime digit-box bound](../2026-12-17/the-exact-subset-sum-exponent-as-the-order-cutoff-varies.md#a-lower-bound-at-each-individual-prime)

## One prime for both the quantile and the splitting rule

Fix $\theta_n=1/\ln(2n)$ and the order cutoff $n^2$. Keep the primes with $L_n(p)\ge Q_n(\theta_n)$. Among those, let $p_n^\sharp$ be the least prime maximizing the signed-polynomial splitting prefix $u_n(p)$ defined in the preceding section. Then
~~~math
             u_n(p_n^\sharp)\longrightarrow\infty,\qquad
             \frac{\ln L_n(p_n^\sharp)}{n}\longrightarrow b .
~~~
Indeed the strict lower tail removes fewer than $\theta_n N_n$ primes. For each fixed degree cutoff the primes meeting the splitting and order conditions have positive lower relative density in the dyads. Thus one survives the tail removal for all sufficiently large $n$. The quantile gives the asserted lower limit for the ordinary count.

For the upper limit, take a fixed nontorsion unit $\alpha$ with ordinary support rate as close to $b$ as desired and strictly below $\ln2$. Such units exist since $b\le\ln\tau$. At some width two binary words agree at $\alpha$. Their difference, after removing its monomial factor and normalizing its leading sign, gives a fixed monic signed polynomial of degree $e\ge1$. Its roots split at the selected primes for all sufficiently large $n$. The norms of $\alpha^j-1$ for $1\le j\le2e^2$ exclude only finitely many primes. Consequently a root of its minimal polynomial has order at least $n^2$ at every sufficiently late selected prime. Reduction preserves all native word equalities, so $L_n(p_n^\sharp)\le Y_n(\alpha)$. Infimizing over the fixed sources proves the upper limit. This prime rule and the coefficient certificate use only finite-field arithmetic at each width.
