# The sample size as the ordinary prefix passes logarithmic width

Fix a complex radical $\beta^{q_0}=\lambda$ of a Salem number $1<\lambda<\sqrt2$. Put $K=\mathbb Q(\beta)$, $H=\log M(\beta)$ and $X=e^{mH}m^u$, where $u$ is the real dimension of the neutral places. Let $A_j$ denote the nonzero width-$`j`$ binary sums. Assume $m/\log n$ belongs to a fixed compact subinterval of $(0,\infty)$. Take $k$ independent uniform samples from $A_m$ as multiplicative directions acting on $A_n$. Put $G=1+\log^+(X/n)$.

If $X\ge c_0 n$ for fixed $c_0>0$, the sample size needed to certify an ordinary product with log multiplicity of order $n/\log n$ is of order $n/G$. More precisely, for a sufficiently small fixed $a>0$ and $k=\lfloor an/G\rfloor$, take the empirical symmetric walk $\mu$ on the sampled directions and inverses, keeping multiplicities. Put $s=\lfloor k/8\rfloor$ and let $\rho$ be its top eigenvalue on the long endpoints. With probability tending to one,
```math
               \log\frac{\rho^{2s}}{\mu^{*2s}(1)}
                               \asymp n/\log n.
```
All constants may depend on the fixed source, the compact interval, and $c_0$. If $k=o(n/G)$, the supremum over all symmetric step laws on the sampled labels and inverses and all positive integer times of the log certificate is at most $o(n/\log n)$ in probability. If $X=o(n)$ even using the entire short list is insufficient. All these assertions hold natively and at every sufficiently large degree-one reduction at $n=\lfloor\log_2p\rfloor$.

For example, at $m=\lfloor C\log n\rfloor$ the positive order $n/\log n$ for the certificate can be attained with only $\Theta(n/\log n)$ random tags if $CH>1$. At $CH=1$ the required sample size has order $n/\log\log n$ because $u>0$. At $X\asymp n$ the order is $n$. At fixed $CH<1$ the whole short list has insufficient native rank. [The case of a prefix with size proportional to $n$](how-many-random-short-multipliers-the-linear-time-test-needs.md)

## The upper bound on native rank

The balanced short-endpoint boxes give $|A_m|\asymp_K X$ and, for a prime ideal $P$ of norm $q$, the probability $\Pr(v_P(z)\ge j)\ll_K q^{-j}$ for a uniform $z\in A_m$. Also $q^{v_P(z)}\le C_KX$. In particular all short labels together have free rank at most the fixed unit rank plus $O_K(X/\log X)$. This proves the obstruction at $X=o(n)$ by the coset-rank estimate. For $k\le\sqrt n$ use the trivial rank bound $k$. For larger $k=o(n/G)$ the expected number of occupied prime coordinates is
```math
     O_K\left(\sum_{q\le C_K X}\min(1,k/q)\right)
        \ll_K \frac{k}{\log n}(1+\log^+(X/k))=o(n/\log n).
```
Here and throughout prime norms in sums are counted by prime ideals. Dyadic intervals and the prime-ideal Chebyshev estimate give the inequality. The last relation follows since $(k/n)G\to0$ and $(k/n)\log(n/k)\to0$. Markov's inequality and the fixed unit rank suffice. The coset-rank upper bound applies also at the reducing prime, where every edge on ordinary endpoints lifts. [Rank bound for product certificates](how-many-independent-multipliers-a-large-product-fiber-requires.md#what-an-arbitrary-walk-needs-at-a-reducing-prime) · [Balanced boxes at Salem radicals](the-largest-product-count-certified-by-all-ratios-from-one-prefix.md#comparing-the-graph-with-a-greatest-common-divisor-matrix)

## A positive supply of sample labels with private prime divisors

For the rest of the proof take $k=\lfloor an/G\rfloor$, and put
```math
       D=1+\log(X/k),\qquad \delta=D/\log n,\qquad A=kD/n .
```
Here $X/k$ is bigger than any fixed required constant on taking $a$ small; $\log X\asymp\log k\asymp\log n$, $k\delta\asymp n/\log n$ with constants allowed to depend on $a$, and $A\ll a(1+\log(1/a))$. In particular $A$ can be made arbitrarily small uniformly over these widths. Constants in estimates below may depend on $K$, the fixed compact interval and $c_0$, but the constants used to compare the two log costs are independent of sufficiently small $a$.

For a fixed small $b>0$, every large prime ideal of norm $q\le bX$ divides a uniform short endpoint with probability at least $c_K/q$. To see this, in the inner maximal-order box of sidelengths comparable to $X^{1/d}$, $d=[K:\mathbb Q]$, count its multiples. Any ideal of norm $q$ has a fundamental domain of diameter $O_K(q^{1/d})$, by the finite ideal classes and balancing a principal multiplier by units. The box thus contains at least $c_K X/q$ multiples if $b$ is sufficiently small. The common conductor and unit multiplier used to realize this box in $A_m$ does not remove divisibility. The upper probability bound above gives the comparison in both directions.

Consider primes in the interval $L<q\le bX$, where $L=\max(Bk,\sqrt{C_K X})$ with $B$ a sufficiently large fixed constant and with $C_K X$ the endpoint norm bound. Taking $a$ small ensures $X/k>(B/b)^2$, with an extra fixed factor if needed. The log length $\log(bX/L)$ is comparable to $D$. Dyadic intervals and the prime ideal theorem give $\sum_{L<q\le bX}1/q\asymp\delta$ (partial intervals at the ends may be discarded for the lower bound). A sampled tag has at most one prime from this range. If $p_P$ is its probability of being divisible by $P$, then $c_K/q\le p_P\le C_K/q$ and $k p_P\le C_K/B$. The expected number of these primes appearing in precisely one of the $k$ sampled labels is
```math
          \sum_{L\lt q\le bX} k p_P(1-p_P)^{k-1}\gg k\delta .
```
Changing one sample changes this count by at most two. Since $k\delta^2\to\infty$, bounded differences give at least $c_1 k\delta$ such primes with probability tending to one. Each supplies a distinct tagged occurrence whose prime is absent from all other sample labels. Fix $t=\lfloor c_1 k\delta\rfloor$ of the corresponding labels after reducing $c_1$ if necessary.

## The eigenvalue of the empirical walk

Only prime coordinates present in the sample above norm $k$ need be used. In the lower coordinates $q\le k$ take sine length parameter
```math
             L_P=\left\lceil\frac{\eta n}{k}(k/q)^{1/3}\right\rceil.
```
At occupied primes above $k$ take common parameter $`L_* = \lceil\eta n/(kD)\rceil`$, where $\eta>0$ is a sufficiently small fixed window constant. The expected sum of squared high-prime valuations per tag is $O(\delta)$ by the prime probability estimate and dyadic intervals. Each individual sum is bounded absolutely in terms of the compact interval since $\sum_{q>k}v_P(z)\le\log(C_K X)/\log k$. Hence the empirical average is also $O(\delta)$ with probability tending to one by bounded differences. On this event the sum of $\log q$ over all *occupied* larger primes is at most $O(k\delta\log X)=O(kD)$.

The total cost $\sum_P L_P\log(2q)$, using parameter $`L_*`$ for the larger primes, is consequently $O_K(\eta n+kD)$ by partial summation below $k$. At all the smaller primes a single random tag has
```math
   \mathbb E\sum_{q\le k}v_P(z)^2/L_P^2
       \ll_K (k/(\eta n))^2
                   \sum_{q\le k}(q/k)^{2/3}/q
       \ll_K (k/(\eta n))^2/\log n .
```
Each summand total for one tag is at most $O_K((\log n)^2)$ by the norm bound. The empirical average therefore differs from its expectation by at most $(\log n)^{-2}$ with probability tending to one by Hoeffding's inequality.

For these realized coordinates use balanced totally positive generators of $P J_c$, with fixed correction ideal $J_c$ in the inverse narrow ideal class. Complete them with a basis of units outside the finitely many primes in the corrections, imposing positivity at the two distinguished lifts if required. Each $z_i$ has exponents $v_P(z_i)$ in the prime generators and exponents $O_K(m)$ in that fixed basis; this follows from $\sum_P v_P(z_i)\log q=O_K(m)$, its archimedean word bounds, and the unit logarithm lattice outside the fixed primes. Give the latter basis interval lengths $\lfloor\sqrt n\rfloor$, the finite torsion uniform weight, and each interval the squared sine law. After clearing the fixed denominators, the common-scalar binary window embeds the entire product box in $A_n$ at an archimedean and integral log cost $O_K(\eta n+kD+\sqrt n)$. Choose $\eta$ first and then $a$ small enough. Pushing forward the probability and taking its square root gives a single unit vector. For a label with interval-coordinate displacements $j_P$, its overlap deficit is at most $C\sum_P j_P^2/(L_P+2)^2$ plus the fixed-unit-coordinate cost $O_K(m^2/n)$. This follows by telescoping the sine root and multiplying the overlaps before projection; projection increases affinity. [Sine vector, common scalar and fixed-generator correction](linear-time-returns-of-the-uniform-short-ratio-walk.md#keeping-the-eigenvalue-close-to-one)

The estimates on the sample give
```math
        1-\rho\ll_K (k/(\eta n))^2/\log n
                    +\delta(kD/(\eta n))^2
                    +O((\log n)^{-2}+m^2/n)
                 \ll_K \delta(A/\eta)^2+o(\delta).
```
The same Rayleigh bound holds after reduction. The small error here takes $a$ fixed before $n\to\infty$.

## The return of the same walk

In $2s$ independent signed label draws call an occurrence retained if it is the positive sign and one of the $t$ tagged labels. Before conditioning, their number $M$ is binomial with mean $(1/8+o(1))t$. Except with probability $\exp(-c t)$, it lies between $t/20$ and $t/2$. Condition on their positions and on all the other signed labels. The surviving labels are uniform and independent. Positive products of $M$ such labels identify their multiset by the tagged prime valuations, since no other sample label contains that prime.

Distinct multisets remain distinct at a reducing prime. The log norm of a nonzero difference of two positive products is at most $M(mH+O_K(\log m))+O_K(1)$ by the ordinary word bounds. This is $O(k\delta\log X)=O(kD)=O(An)<\log p$ once $a$ is chosen small. The probability of any specified multiset is at most $M!/t^M\le2^{-M}$. Hence the negative log of the actual return in either group is at least $c_2 k\delta$, with $c_2>0$ uniform in small $a$. The eigenvalue term costs at most $C_K k\delta(A/\eta)^2+o(k\delta)$. The final choice of small $a$ leaves a positive fraction of the return exponent, and $k\delta\asymp n/\log n$. The opposite bound follows from the largest product fiber. [Finite-time inequality](how-short-random-walk-returns-detect-products-with-vanishing-eigenvalues.md) · [Largest ordinary product fiber](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md)
