# One algebraic factor controls all digit boxes below a signed-support threshold

Let $n=\lfloor\log_2p\rfloor$, let $S_n(y)$ be the ordinary binary subset sums at $y\in\mathbb F_p^\times$, and let $E=-\ln\Pr(U(y)=V(y))$ for two independent fair $n$-bit words. For $m,r\ge1$ integers define
```math
  D_{m,r}(y)=\left\{\sum_{i\lt m}a_i y^i:\ a_i\in\mathbb Z,\ |a_i|\le r\right\}.
```
There are absolute constants $c,C>0$ and a single relative-density-one set of primes with the following property. If $`\mathop{\mathrm{ord}}_p(y)>p^{1/3}`$ and $E\le cn$, there is a monic irreducible polynomial $P$ of a nontorsion algebraic unit, with $P(y)=0\bmod p$, such that simultaneously for **all lengths and all digit caps**,
```math
 \begin{split}
 &F\in\mathbb Z[T],\quad \deg F\lt m,\quad \|F\|_\infty\le r,\quad
 F(y)=0\bmod p,\quad P\nmid F
 \\ &\hspace{15mm}\Longrightarrow\quad
 |D_{m,r}(y)|\ \ge\ p\exp\{-C[\ln(2n)+E^2/n]\}.                    \tag{1}
 \end{split}
```
Here $`\|F\|_\infty`$ is the maximum absolute coefficient. At every smaller signed support, all equalities between words with individual digits in $`\{0,\ldots,r\}`$ agree exactly with equality at a complex root of $P$. The polynomial works for every word and both parameters. The term $E^2/n$ in (1) can also be replaced by $dH$, where $d=\deg P$ and $H=\ln M(P)$. It is the unique polynomial at this multiplier in the source catalogue used below.

In particular, along any sequence of these primes with $|S_n(y)|=p^{o(1)}$, a collision of two ordinary binary words at **any** width $m$ which fails at $P$ forces
```math
          |S_m(y)|\ge p^{\log_3 2-o(1)}.                                 \tag{2}
```
Indeed $E\le\ln |S_n(y)|$, and $|D_{m,1}(y)|=|S_m(y)-S_m(y)|\le |S_m(y)|^{\log_2 3}$. More generally $|D_{m,r}(y)|\le |S_m(y)|^{\log_2(2r+1)}$ follows from the binary face count. At a slow mark this yields a region where all relations lift just from the original support $K=|S_n(y)|$: submultiplicativity gives $|S_m(y)|\le K^{\lceil m/n\rceil}$. Thus the strict inequality
```math
   \lceil m/n\rceil\log_2(2r+1)\ln K
                   < \ln p-C[\ln(2n)+E^2/n]
```
suffices at each $m,r$. Earlier results give an exact binary partition at the original width and a probabilistic comparison for fixed observations on the collision bridge. [Exact binary partition and the size of signed sumsets](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md) · [Conditional bridge comparisons](../../solved-conjectures/research/lehmer-mahler-measure/when-the-entire-binary-collision-bridge-lifts-at-the-original-width.md)

## Counting primes at the first cap of a given length

Use dyads $X=2^n\le p<2X$. First fix a polynomial $P$ in the catalogue, choose a root $\alpha$, and fix an integer threshold $1\le V<X/4$. Write $D_{m,r}(\alpha)$ for the corresponding finite set in $\mathbb Z[\alpha]$. For each fixed $m\ge1$, these sets are nested in $r$. Include $`D_{m,0}=\{0\}`$ and let $`r_*`$ be the least cap with $`|D_{m,r_*}(\alpha)|>2V`$. This cap exists and $`r_*\le V`$: the constant integers alone give $2V+1$ native values at cap $V$.

From $`D_{m,r_*-1}(\alpha)`$ choose one representative polynomial for each of its at most $2V$ nonzero elements. Screen the dyadic prime divisors of their nonzero integral norms. At every prime left, a modular zero at any root of $P$ and cap below $`r_*`$ must be native. The choice of just one representative per value suffices because the reduction $\alpha\mapsto y$ is a ring homomorphism.

Next choose $s=2V+1$ distinct elements of $`D_{m,r_*}(\alpha)`$. At a prime where the signed support at a marked root has size at most $V$, at least $s-V\ge V+1$ unordered pairs of these representatives coalesce. Indeed a fiber of size $h\ge1$ contributes $\binom h2\ge h-1$. Each pair which coalesces at even one root contributes a prime divisor of the nonzero norm of its difference. If all nonzero norms in the two tests have at most $J$ dyadic prime divisors each, there are at most
```math
                  2VJ+J\binom{2V+1}{2}/(V+1)\ \le\ 4VJ                 \tag{3}
```
exceptional primes. The pair count is summed over primes; using one offending root per prime suffices even if several roots give coincidences. Outside this set, for every marked root, all caps below $`r_*`$ have only native zeros, and all caps at least $`r_*`$ have signed support greater than $V$. Thus **one pair test and one zero test suffice at this length for every cap**, including caps larger than $p$.

## Bounding the number of lengths

Every non-torsion unit of degree $d$ has a conjugate of modulus at least $2^{1/(4d)}$, by Dimitrov's house bound. At that embedding the binary sums on the sites $0,4d,8d,\ldots,4d(n+1)$ are all distinct. In a nonzero difference the absolute value of the highest term is strictly greater than the sum of the absolute values of the earlier terms by geometric summation. Thus the native cap-one support at this length exceeds $2V$. [Dimitrov, *The Schinzel–Zassenhaus conjecture*](https://annals.math.princeton.edu/articles/22975)

The catalogue has $d\le n+1$ for all sufficiently large $n$, so $M=4(n+1)^2+1$ suffices for all its factors. At $m=M$ the first cap $`r_*`$ is one. The pair test in (3) gives $|D_{M,1}(y)|>V$, and nesting in both width and cap gives the same inequality for all $m\ge M$, $r\ge1$.

For all tests with $m\le M$, every difference of representatives has coefficients of magnitude at most $2V$. Writing $H=\ln M(P)$ for the logarithmic Mahler measure, the norm of a nonzero value obeys
```math
        \ln |N(F(\alpha))|\le d\ln(2Vm)+(m-1)H .
```
This uses $|F(z)|\le 2Vm\max(1,|z|)^{m-1}$ at each conjugate. For $d\le n+1$, $H=O(1)$ and $V<X$, division by $\ln X$ gives $J=O(n)$ uniformly. Thus all widths and caps together cost at most $O(n^3 V)$ exceptional primes per candidate.

## One source for each slow mark

The finite-rank source theorem at width $n+1=\lceil\log_2p\rceil$ supplies the deterministic catalogue. More precisely, for $1\le e\le c(n+1)+1$ the marks of fair collision cost $E\le e$ are covered by a list of at most $\exp(C_0(1+e^2/n))$ monic irreducible nontorsion unit polynomials of degree $O(e+1)$ and $H=O((e+1)/n)$. Indeed the dissociated rank $b_n$ is at most $E/\ln2$ by conditioning on the other bits, and adding one position increases the rank by at most one. The source theorem requires order at least $(\log_2p)^2$, which follows from the order hypothesis for large $p$. Shrink $c$ so all the stated catalogue bounds apply, including $d\le n+1$. [Finite-rank theorem and construction of the catalogue](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#one-native-witness-per-source)

For each integer $e$ in this range take
```math
  V_e=\left\lfloor X n^{-8}\exp[-2C_0(1+e^2/n)]\right\rfloor .
```
For small enough $c$ this grows as a fixed positive power of $X$ throughout the range. By (3) and the length cutoff, the prime exclusions over all levels and their candidates total $O(X/n^4)$. One can also discard every prime where two distinct polynomials in the union of the lists share a reduction root: the product formula gives $`\ln|\mathop{\mathrm{Res}}(P,Q)|=O(n^2)`$ for every pair, using $|z-w|\le2\max(1,|z|)\max(1,|w|)$. There are at most $n^2\exp(O(1+c^2n))$ ordered pairs. Decrease $c$ again to make their dyadic prime divisors $O(X^{1/2})$ altogether. On the remaining primes, take $e=\lceil E\rceil$ and select the unique marked polynomial in the union. Comparing $V_e$ to $p$ proves (1), increasing $C$ for the integer rounding. The dyadic exceptions are $O(X/n^2)$ even with the sampling test below, so their union has relative density zero among primes.

## The first cap with a new modular zero

For the refined threshold, group the polynomials in the union of the original catalogues by $d$ and $h=\lceil dH\rceil$. In the bounded range of measures in use, the uniform Dubickas–Konyagin estimate counts at most $\exp(C_2(1+h+\sqrt d))$ candidates of degree $d$ with $H\le h/d$. At a contributing degree, Dobrowolski's bound gives $\sqrt d=O(1+dH)$. Enlarge a constant so the count is at most $\exp(C_3(1+h))$. There are $O(n^2)$ cells. Apply the same cap and length tests in each cell at threshold $\lfloor X n^{-10}\exp(-2C_3(1+h))\rfloor$. The extra exclusions total $O(X/n^5)$ per dyad. The same uniqueness sieve applies. Consequently a nonnative zero forces signed support **strictly greater than** a threshold $V$ with
```math
               \ln(p/V)=O(\ln(2n)+dH).
```
The catalogue bounds also give $dH=O(1+E^2/n)$ for the selected polynomial. [Uniform polynomial count and absorption of the degree error](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#testing-a-largest-native-dissociated-set)

For $m\ge d$, let $R_m$ be the least cap with a polynomial vanishing modulo $p$ at $y$ and nonzero at $\alpha$. Let $\rho_m(Q)$ be the least nonnegative cap $r$ with $|D_{m,r}(\alpha)|>Q$. These are computed on the original monomials, using the coefficient maximum norm. Write $a=\lceil(p/V)^{1/d}\rceil$. Then simultaneously at every such width,
```math
      \frac{\rho_m(p)+1}{a}-1\ \le\rho_m(V)\le R_m\le 2\rho_m(p).         \tag{5}
```
The middle inequality follows since the native support dominates its modular image and a new modular zero forces that image above $V$. At cap $\rho_m(p)$, more than $p$ distinct native values give two with equal prime reduction. Subtract their representatives to get the right inequality.

For the first inequality multiply the entire native set at cap $r=\rho_m(V)$ by $a$. Add every polynomial on the first $d$ sites with digits $0,\ldots,a-1$. Their images are distinct modulo $a\mathbb Z[\alpha]$, by the integral power basis for the order $\mathbb Z[\alpha]$. The resulting $a^d|D_{m,r}(\alpha)|>p$ distinct values have cap at most $ar+a-1$. This proves (5). Taking $d\ge\ln(2n)$ makes $a$ bounded by an absolute constant. Along any slow sequence where $d/\ln(2n)\to\infty$, one has $H\to0$ and eventually $a=2$. At every $m\ge d$ on this sequence the first new modular zero has cap between $(\rho_m(p)-1)/2$ and $2\rho_m(p)$.

## Decoding the source from a single randomly sampled collision

Suppose also $K=|S_n(y)|\le\exp(c_1n)$ for a sufficiently small absolute $c_1>0$. The signed-support bound and $E\le\ln K$ put the full original binary word inside the exact region of (1). Sample a fair difference $W=U-V$ conditional on $W(y)=0$. Drop zero words. Otherwise strip its initial power of $T$, normalize the leading sign and take the monic squarefree part $Q$. Factor $Q$ over the rationals. If $p$ does not divide its discriminant then exactly one irreducible factor of $Q$ vanishes at $y$ modulo $p$. This factor is $P$ because all the binary collisions lift. The discriminator can reject a multiple-factor reading or a ramified sample.

Uniformly for every such mark at each retained prime, rejecting zero words and samples whose squarefree part has discriminant divisible by $p$ has conditional probability at most
```math
                      O\bigl(n^4/(p\Pr(W(y)=0))\bigr).                    \tag{4}
```
To see this, for each nonzero word the squarefree part has degree at most $n$ and Mahler measure at most $\sqrt n$. The Vandermonde–Hadamard bound for the discriminant gives $`\ln|\mathop{\mathrm{disc}}Q|\le n\ln n+(2n-2)\ln M(Q)=O(n\ln(2n))`$, with discriminant one for constants. The unconditioned probability of its divisibility by a dyadic prime therefore sums to $O(\ln(2n))$ over the primes for this single fixed width. Remove the $O(X\ln(2n)/n^4)$ primes where it exceeds $n^4/X$. The zero-word probability is $2^{-n}$. Dividing their sum by the observed collision probability gives (4). Independent repetitions raise the probability that all attempts are rejected to the corresponding power. This recovery identifies the common factor; the frequency of small original supports as $p$ and $y$ vary remains open.
