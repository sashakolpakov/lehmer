# The density of modular coefficient disagreements at the first drop

A late first drop has a fixed positive signal if the prime used to compare Fourier coefficients grows as the double logarithm of the drop index. At the critical scale the proportion of disagreements tends to $1/e$. The first prime at which half the coefficients disagree is asymptotic to $(\ln\ln M)/\ln2$, where $M$ is the drop index. This gives a criterion with a fixed error tolerance for Mahler measure, and a formula recovering the normalized first reaching width of ordinary subset sums in a prime cycle.

## A density theorem for the Lambert coefficients

Fix a prime $B$ and a constant $C\ge1$. Let $c_d$ be zero or one, equal to $\mathbf1_{B\nmid d}$ for $1\le d<M$, and zero for $d>CM$. Allow arbitrary bits in between. Put
~~~math
 a(n)=\sum_{d\mid n}d c_d,\qquad
 a_0(n)=\sum_{\substack{d\mid n\\B\nmid d}}d .
~~~
These are the positive Fourier coefficients of the Lambert series with summands $d c_d q^d/(1-q^d)$ and of the weight-two Eisenstein series $(BE_2(B\tau)-E_2(\tau))/24$, respectively. For each prime $\ell$ let $\rho_\ell$ be the natural density of $n$ with $a(n)\not\equiv a_0(n)\pmod\ell$. Take this density at fixed $M,\ell$ before varying them. If $M,\ell\to\infty$ with $\ln\ln M/\ell\to v$ for $0\le v\le\infty$, then, uniformly in the transition bits,
~~~math
                         \rho_\ell\ \longrightarrow\ e^{-v}.             \tag{1}
~~~
Use $e^{-\infty}=0$. For a fixed coefficient prime there are earlier sharp rates at seven. Here increasing the prime at a specified rate gives a positive limit independent of how late the drop occurs. [Fixed-prime comparison and the Eisenstein normalization](../2026-12-15/how-close-the-score-lambert-series-is-to-modular-forms-in-density-modulo-seven.md)

For fixed $\ell$ the benchmark coefficient is zero modulo $\ell$ on a set of density one. Indeed $a_0(n)=\sigma(n/B^{v_B(n)})$, with $\sigma$ the divisor sum. A prime $r\ne B$ dividing $n$ exactly once with $r\equiv-1\pmod\ell$ supplies the factor $1+r$. The reciprocal sum over these primes diverges. Independence at any finite set of primes gives the assertion by letting this set grow. Also $a(n)$ is periodic in $n$, with period dividing the least common multiple of the selected indices. Thus $\rho_\ell$ exists and equals the density of $a(n)\ne0\bmod\ell$. Throughout the proof divisibility by a finite set of primes is represented by independent valuations $V_r$ with $\Pr(V_r\ge b)=r^{-b}$. This follows by the Chinese remainder theorem and passage to the limit in the exponent bounds.

### Separating small and large prime factors

Write $L=\ln\ln M$, take $y$ to be the largest power of two at most $M^{1/L}$, and let $Z$ be the least power of two strictly above $CM$. Put $T=M^{1/\sqrt L}$. The part $H$ of $n$ supported on the primes below $y$ has $\mathbb E\ln H=\sum_{r<y}\ln(r)/(r-1)=O(\ln y)$. Hence $H<T$ with probability $1-o(1)$. The primes from $y$ to $Z$ that divide $n$ have the following properties with probability $1-o(1)$.

* Each appears to exponent one, by $\sum_{r\ge y}r^{-2}=o(1)$.
* Each dyadic interval $[2^j,2^{j+1})$ contains at most one of them. The probability of a pair in that interval is $O(j^{-2})$ by the prime number upper bound, and the sum over $j\ge\log_2 y$ tends to zero.
* Their number $K$ is at most $\sqrt L$. Its expectation is $\sum_{y\le r<Z}1/r=O(1+\ln L)$ by Mertens' formula.

With probability $1-o(1)$ there is also no divisor of $n$ in $(M/(2T),2CMT]$. For endpoints $u,w$ of this interval, $2u\le w\le u^2$ eventually and $\ln(w/u)/\ln u=O(L^{-1/2})$. Ford's divisor-in-an-interval bound gives a density tending to zero, since its exponent $1-(1+\ln\ln2)/\ln2$ is strictly positive. The upper counting endpoint is sent to infinity at fixed $M$. [Ford, Theorem 1(v)](https://arxiv.org/pdf/math/0401223#page=5)

Given the occupied dyadic intervals, in increasing order, let $b_i$ denote their lower endpoints and $r_i$ their primes. Form the polynomial
~~~math
 Q(z_1,\ldots,z_K)=
   \sum_{\substack{I\subseteq\{1,\ldots,K\}\\\prod_{i\in I}b_i<M}}
                      \prod_{i\in I}z_i .
~~~
On the intersection of the high-probability events just proved,
~~~math
                         a(n)=a_0(H)\,Q(r_1,\ldots,r_K).                 \tag{2}
~~~
In fact a selected subset of bins has real prime product below $2^K M< TM$, so the missing divisor interval forces this product to be at most $M/(2T)$. Multiplication by any divisor of $H$ keeps it below $M$. A subset omitted by the polynomial has prime product at least $M$, hence greater than $CM$. Every contributing divisor splits uniquely into a small part and a subset of rough primes. For large $M$, $B<y$, so eligibility below $M$ depends only on the small part. Primes beyond $Z$ cannot contribute.

Suppose first $0<v<\infty$. Conditional just on the occupied bins and on exactly one exponent-one prime in each occupied bin, all other primes of the bins being absent, their primes are independent. Within a bin the probability of choosing $r$ is proportional to $1/r$, the ratio of the exponent-one and exponent-zero probabilities. Each residue class modulo $\ell$ has conditional mass at most $2/(\ell-1)$ for large $M$. Indeed the Siegel–Walfisz prime number theorem, followed by partial summation on a full dyadic interval, gives relative error $o(1)$ for each nonzero class uniformly over the bins, as $\ell\asymp L$ and the smallest endpoint is $y$. The residue zero does not occur. [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chap-errorbounds2.html)

The polynomial $Q$ has constant term one and degree at most $K$. A nonzero polynomial of total degree $K$ at independent inputs of maximum atom $b$ has zero probability at most $Kb$ over a field. Expand in the last variable, bound the event that its leading coefficient vanishes inductively, then use the univariate root bound. Consequently $Q(r_1,\ldots,r_K)$ vanishes modulo $\ell$ with probability $o(1)$ since $\sqrt L/\ell\to0$. This estimate conditions only on the bins. The exceptional set for (2), including integers with a divisor near $M$, is subsequently charged at its unconditional probability.

### The constant from the small primes

The primes $r<y$, $r\ne B$, with $V_r=1$ and $r\equiv-1\pmod\ell$ give independent zero factors in $a_0(H)$. All further zero factors have total probability $o(1)$: for $b\ge2$, sum $r^{-b}\mathbf1_{\ell\mid\sigma(r^b)}$ over primes and exponents. The sum of $r^{-b}$ converges, and each fixed positive integer $\sigma(r^b)$ is eventually indivisible by the growing prime $\ell$.

The reciprocal sum of the primes in the indicated residue class below $y$ is
~~~math
                \frac{\ln\ln y}{\ell-1}+o(1)
                =\frac{L-\ln L+o(1)}{\ell-1}+o(1).
~~~
Indeed below $\exp(\sqrt\ell)$ even the sum over all positive integers congruent to $-1$ is $O(\ell^{-1/2})$ for large $\ell$. Above that point $\ell\le(\ln u)^2$ at running endpoint $u$, so partial summation of Siegel–Walfisz has integrated error $o(1)$. The discarded main term is $O(\ln\ell/\ell)$. Removing $B$ has no effect for large $\ell$. Replacing the reciprocal sum by the negative logarithm of the product of $1-1/r+1/r^2$ costs $o(1)$ because every such $r$ is at least $\ell-1$. Thus $\Pr(a_0(H)\ne0\bmod\ell)\to e^{-v}$. For finite $v$, (2) and the estimate for $Q$ give (1). For $v=\infty$, (2) alone gives the required upper bound even if $Q$ frequently vanishes.

For $v=0$, the same conclusion holds if $\ell\le(\ln y)^2$. Siegel–Walfisz still applies on every bin and the small-prime sum is $o(1)$ (if the splitting point exceeds $y$, its elementary bound alone suffices). If $\ell>(\ln y)^2$, the small reciprocal sum over even all candidates is $O((1+\ln y)/\ell)=o(1)$. On a bin $[u,2u)$ a residue has at most $1+u/\ell$ candidates, and the sum of reciprocals of the primes in the bin is $\gg1/\ln u$. Its maximum probability mass is therefore $O((\ln Z)(1/\ell+1/y))=o(1/\sqrt L)$. The same polynomial bound proves $\rho_\ell\to1$.

For any fixed $0<\alpha<1$ let $\ell_\alpha(M)$ be the least prime at which the mismatch density is at least $\alpha$. For all sufficiently large $M$ it exists and
~~~math
              \ell_\alpha(M)\sim\frac{\ln\ln M}{\ln(1/\alpha)}.          \tag{5}
~~~
In fact for a finite selector containing one, every coefficient is a positive integer bounded by $\sum_{d\le CM}d$, so the density is one at each prime larger than that sum. For each fixed prime the density tends to zero as $M\to\infty$: by (2) it is at most $o(1)$ plus the probability that $H$ has no exponent-one prime $r\ne B$ in the class $-1\bmod\ell$, which tends to zero. To get the lower bound in (5), any sequence of smaller primes can now be treated by subsequence extraction and (1), including $v=\infty$. For the upper bound choose a prime asymptotic to $(1+\epsilon)\ln\ln M/\ln(1/\alpha)$ and let $\epsilon\downarrow0$. This argument requires no monotonicity in the coefficient prime.

### The distribution at all powers of the coefficient prime

When $0<v<\infty$, the valuation $v_\ell(a(n))$ under natural density converges in total variation to a Poisson random variable of mean $v$. In particular its probability generating function converges, for $0\le z\le1$, to
~~~math
                               \exp(v(z-1)).
~~~
Indeed (2) has a unit factor $Q$ with probability $1-o(1)$. The prime-power contributions from exponents at least two have already been excluded with the same probability. Also, the probability of any $r<y$ with $V_r=1$ and $\ell^2\mid r+1$ is $o(1)$. To see this, the same reciprocal-sum calculation with modulus $\ell^2$ gives $(\ln\ln y)/\varphi(\ell^2)+o(1)=o(1)$. Above $\exp(\sqrt\ell)$ this modulus is at most the fourth power of the running logarithm. Below it, summing even over all candidates gives $o(1)$.

Outside these exceptions, the valuation counts the primes $r<y$ other than $B$ with $r\equiv-1\bmod\ell$ and $V_r=1$. These independent indicators have probabilities $b_r=1/r-1/r^2$, sum tending to $v$, and sum of squares tending to zero. An indicator of probability $b$ can be coupled to a Poisson variable of mean $b$ with disagreement probability $O(b^2)$, directly by comparing masses at zero and one. Couple independently and add the variables to get the asserted total-variation convergence.

## A fixed tolerance for one positive threshold

Let $1<t\le2$ be fixed. For each integer $D$ consider the monic minimal polynomials $P$ of nontorsion algebraic units with degree at least $D$. Write $P^{[m]}$ for the polynomial with roots raised to the $m$th power, retaining multiplicities, and take the coefficient one-norm. Set $G_{D,m}=\min_{\deg P\ge D}2^{\deg P}\|P^{[m]}\|_1$. Use $B=3$ and $c_m=\mathbf1_{3\nmid m,\ G_{D,m}\ge t^m}$. Choose the smallest prime $\ell_D\ge \ln\ln D$ for large $D$ and write $\rho(D,t)$ for the coefficient mismatch density at that prime. Then
~~~math
 \lim_{D\to\infty}\rho(D,t)=
 \begin{cases}
  0 &\text{if every such unit, of any degree, has measure at least }t,\\
  e^{-1} &\text{if some unit has measure below }t .
 \end{cases}                                                           \tag{3}
~~~
In the first case the density is zero for each $D$ since $M(P)^m\le\|P^{[m]}\|_1$. In the second case put $h=\inf_P\ln M(P)<\ln t$. The uniform tail estimate $\ln G_{D,m}=D\ln2+mh+o(m)$ with error uniform in $D$ gives a first missing eligible width $M_D\asymp_t D$ (the constants may depend on $h$). For the lower bound one can simply use $G_{D,m}\ge2^D$. At that missing width a winner of degree $d$ and log measure $H$ has $M_D(\ln t-H)>d\ln2$. For every $m\ge2M_D$, its score is at most $4^d e^{mH}<t^m$, so all such indices are missing. In fact $M_D/D\to\ln 2/(\ln t-h)$. The score lower bound $2^D e^{mh}$ protects all eligible widths below this multiple of $D$, and the uniform error is $o(m)$ at every width above any strictly larger multiple. The prime number theorem gives $\ell_D\sim\ln\ln D$. Apply (1) with $C=2$. The same proof for the benchmark parity selector with a degree cutoff uses $M_D\asymp D^{1/6}$ and bounded ratio of last retained to first missing index whenever the benchmark can be beaten. [Proof of the degree-tail estimate and benchmark cutoff](the-dilogarithm-at-the-first-drop-after-a-degree-cutoff.md)

In particular, a proof that $\liminf_D \rho(D,t)<1/e$ for one fixed $t>1$ would establish the positive uniform gap. The threshold and coefficient prime are specified before the score comparisons are made. The independent upper bound on the mismatch density is open.

## Recovering a finite cyclic reaching width from the same density

For $x\in\mathbb F_p^\times$ let $Y_j(x)$ be the number of distinct sums of subsets of $1,x,\ldots,x^{j-1}$. Fix $0<\delta<1$, put $n=\lceil\log_2p\rceil$, and let $w$ be the first width with $Y_w(x)\ge p^\delta$. The width exists because adjoining a nonzero translate increases every proper nonempty support. Choose the smallest prime $\ell\ge n$, independent of $x$. Use $B=3$, $k(1)=1$ and $k(d)=1+\max(0,\lfloor\ln\ln d\rfloor)$ for $d\ge2$. Define the Fourier coefficient directly from the finite cyclic counts,
~~~math
               a(j)=\sum_{\substack{d\mid j\\3\nmid d}}d\,
                                 \mathbf1_{\,Y_{k(d)}(x)<p^\delta}.
~~~
Its mismatch density from the level-three Eisenstein series satisfies
~~~math
                 \rho_\ell(p,x,\delta)=\exp(-w/n)+o(1)                  \tag{4}
~~~
as $p\to\infty$, uniformly in $x$. Indeed $w\ge\delta\log_2p$ and, for $w\ge2$, the bits are the full eligible prefix below $M=\lceil\exp(\exp(w-1))\rceil$. Here $\ln\ln M=w-1+o(1)$. On every sequence of marks one can pass to a subsequence on which $w/n$ has a limit in $[\delta,\infty]$. Since $\ell/n\to1$, (1) gives (4), including when that limit is infinite. The subsequence argument proves uniformity.

Consequently a uniform positive lower bound for this density at one fixed $\delta$ on a specified family of marks implies $w=O(n)$ there. Splitting the first $w$ positions into blocks of length at most $n$ gives $Y_n^{\lceil w/n\rceil}\ge Y_w\ge p^\delta$. Conversely, $Y_n\ge p^\delta$ gives $\rho_\ell\ge e^{-1}-o(1)$. The formula supplies an analytic normalization of the original exponential-growth target. A positive lower bound for all required high-order multipliers remains open.
