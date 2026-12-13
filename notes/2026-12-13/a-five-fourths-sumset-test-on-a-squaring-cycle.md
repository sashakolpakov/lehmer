# A five-fourths sumset test on a squaring cycle

## A sumset question on consecutive squarings

Put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$, and $m=\lfloor a/2\rfloor$. Write
```math
 A(z)=\left\{\sum_{i\in I}z^{2i}: I\subseteq\{0,\ldots,m-1\}\right\}
                 \quad\text{in }\mathbb F_p .
```
The empty sum is included and each residue in $A(z)$ counts once. Is there an absolute integer $L\ge1$ such that for every sufficiently large prime $p$ and every $x$ of odd squarefree order greater than $\sqrt p$, **at least one** of the $L$ elements $z=x^{2^i}$, $0\le i<L$, passes the following test?
```math
                         |A(z)+zA(z)|^4>|A(z)|^5                       \tag{S}
```
The sumset counts the distinct subset sums of all $2m$ positions. Each word splits into its even-position and odd-position words. This question is equivalent to the uniform positive weighted fraction on the original short power lists. A positive answer even on a set of primes of relative density one suffices. The exponent $5/4$ is fixed across primes and orders. At every sufficiently large prime, for any such $x$, the length of a run on which (S) fails is at most
```math
                3\log_2\!\left(\frac{\ln(3a)}{\ln\ln(9a)}\right)+O(1).
```
Equivalently, can one choose a **single fixed positive integer $J$** so that (S) holds at $x$ or at $x^{2^J}$ for every such input? A fixed $J$ working on a density-one set of primes would already give the uniform fraction. The two-endpoint estimate below gives a passing test with an explicit range of lags starting at order $\log\log a$. The degree-ten example at the end rules out $J=1$.

## Proof of the sumset criterion

For any nontorsion algebraic unit $\xi$ with logarithmic Mahler measure $h>0$, let $\Sigma_b(\xi)$ consist of all binary sums of its first $b$ powers. The following estimate holds at every width, in every reciprocal signature and also for nonreciprocal units.
```math
                     \ln|\Sigma_b(\xi)|\ge\frac b2(1-e^{-2h}).           \tag{4}
```
Here is the argument. There is a real linear functional on the real span of the power basis with values $s_j$ at $\xi^j$, with $s_0=1$ and $\sum_{j\ge1}s_j^2=1/(e^{2h}-1)$. Indeed take the finite Blaschke product $B$ at all contracting conjugates, with $B(0)=e^{-h}$ by the unit norm. The coefficients of $(1-e^{-h}B(z))/(1-e^{-2h})$ are real linear combinations of powers of the contracting conjugates by partial fractions after the leading numerator term cancels. Its constant coefficient is one and its squared coefficient sum is $1/(1-e^{-2h})$ by Parseval. For independent fair signs, read the successive signs conditional on their predecessors and on the full sum. After subtracting the known prefix and dividing by the current power, the functional gives the current sign plus independent noise of variance at most $1/(e^{2h}-1)$. Its covariance with the current sign is one, so Cauchy–Schwarz gives the posterior mean of that sign a second moment at least $1-e^{-2h}$. The entropy loss of a fair sign with conditional mean $u$ is at least $u^2/2$ in nats. Summing by the chain rule bounds the entropy of the full sum from below, and changing from signs to binary digits preserves its cardinality. [Stable functional and its exact squared norm](the-mahler-measure-from-a-ratio-of-two-prime-cycle-laplacians.md#the-stable-sequences-and-the-two-constants) · [Entropy inequality on power sites](poisson-counts-for-small-fourier-factors-of-a-prime-binary-word.md)

For $m\ge1$ the set $A(z)$ has at least two elements. If (S) fails, then $|A(z)+zA(z)|\le |A(z)|^{5/4}<|A(z)|^2$. Two ordered pairs $(u,v)$ and $(u',v')$ therefore satisfy $u+zv=u'+zv'$ with both differences nonzero. In the two original binary words witnessing the equality, the sums over the even positions differ. The signed lift through width $2m\le a$ transfers both the equality and the inequalities to a nontorsion unit $\alpha$. In particular a signed polynomial $P(\alpha^2)+\alpha Q(\alpha^2)$ vanishes with $Q(\alpha^2)\ne0$. Thus $\mathbb Q(\alpha)=\mathbb Q(\alpha^2)$. Also $|A(z)|\le2^m$, so (4) at width $2m$ and the exact transfer give
```math
          H(\alpha)\le U_*=-\tfrac12\ln(1-\tfrac54\ln2).
```
Here $H(\alpha)=\ln M(\alpha)$ and the logarithm is defined since $\ln 2<4/5$. [Signed transfer at the prescribed width](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

On a run of $b$ failures, take a root $\alpha$ of the first label. For each adjacent pair, the resultant of $f_z(T)$ and $f_{z^2}(T^2)$ vanishes because its log absolute value if nonzero would be at most $`a^2\ln2+3aU_*<\ln p`$, while it is divisible by $p$. Irreducibility gives divisibility over the integers, so the successive lifts can all be taken as $\alpha^{2^i}$. The equality of the fields at every transition gives $`2^{b-1}H(\alpha)\le U_*`$. The degree of $\alpha$ is at most $a$ by the signed collision. Voutier's lower bound therefore gives $2^{b-1}\ll(\ln(3a)/\ln\ln(9a))^3$, with an absolute constant including the finitely many small degrees. This proves the unconditional run bound.

A uniform weighted fraction $\delta>0$ implies $H(\alpha)\ge\delta\ln(3/2)$ for every nontorsion unit by the endpoint count and prime transfer. The same inequality $`2^{b-1}H(\alpha)\le U_*`$ then gives a constant upper bound on the failure run at every sufficiently large prime. [Weighted fraction and algebraic measure](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

Conversely, fix $L\ge1$ and suppose there is a nontorsion unit of logarithmic measure $0<H\le1/(10\cdot2^{L-1})$. Taking the norm over its torsion-ratio class preserves $H$ and gives a unit $\alpha$ for which every positive power generates the same field. Thus for $0\le i<L$ the unit $\xi=\alpha^{2^i}$ has logarithmic measure $0<h\le1/10$ and $H(\xi^2)=2h$. In characteristic zero $A(\xi)=\Sigma_m(\xi^2)$ and $A(\xi)+\xi A(\xi)=\Sigma_{2m}(\xi)$. The endpoint upper bound for the latter is $(12m)^{\deg\alpha}\exp(2mh)$. Equation (4) bounds the former's logarithmic size below by $m(1-e^{-4h})/2$. Hence
```math
      \limsup_{m\to\infty}
      \frac{\ln |A(\xi)+\xi A(\xi)|}{\ln |A(\xi)|}
                  \le \frac{4h}{1-e^{-4h}}<\frac54 .
```
The strict inequality follows from $1-e^{-4h}>4h-8h^2$ and $h\le1/10$. For all sufficiently large widths (S) fails simultaneously at these $L$ fixed powers. The unit $\alpha$ admits a scalar reduction of odd squarefree order $R>\sqrt p$ on a positive proportion of primes in every large dyad. Its successive squares retain this order. All the fixed-unit binary partitions through width $a$ agree with those of their reductions at all sufficiently large such primes, since a nonzero norm of a signed word has absolute value at most $a^{\deg\alpha}\exp(a2^{L-1}H)<p$. Thus every density-one set contains these failures. [Reduction at odd squarefree orders](which-exact-order-contains-the-most-inverse-power-centers-from-one-line.md) · [Class product preserving measure](a-degree-cutoff-from-the-confluent-vandermonde-determinant.md#the-arithmetic-lower-bound)

Consequently a bound $L$ in (S) even on a density-one prime set gives $H>1/(10\cdot2^{L-1})$ for every nontorsion algebraic unit. The signed-support estimate then gives an explicit uniform retained fraction, with distinct binary sums, of
```math
                   \frac{0.67}{\lceil5\cdot2^{L-1}\ln23\rceil}.
```
[Signed-support estimate at every width](how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)


## Two endpoints suffice

For absolute constants $C,c>0$, at every sufficiently large prime at least one of $x,x^{2^j}$ satisfies (S) whenever both orders are eligible and
```math
       C\left(\frac{\ln(3a)}{\ln\ln(9a)}\right)^3
                     <2^j\le c\frac{\ln p}{a}.                          \tag{5}
```
Here eligible means order at least $n$. The converse construction supplies odd squarefree orders. On one set of primes of relative density one the upper endpoint can be replaced by $p\exp(-C' a/\ln(2a))$ for an absolute constant $C'$, simultaneously for all these exponents and all eligible pairs. In particular it covers $2^j\le p/\ln p$ there.

To prove this, suppose both endpoints fail. Let $\alpha$ be the unit at $x$. The parity witness proved above gives $\mathbb Q(\alpha)=\mathbb Q(\alpha^2)$, so $-\alpha$ cannot be a conjugate of $\alpha$, since an embedding carrying $\alpha$ to $-\alpha$ would fix $\alpha^2$ and hence the entire field. For $j\ge2$ put $F=\mathbb Q(\alpha^{2^j})$. We claim $\alpha\in F(\mathrm i)$, where $\mathrm i^2=-1$. In the splitting field of $T^{2^j}-\alpha^{2^j}$ over $F$, label the roots by $w\in\mathbb Z/2^j\mathbb Z$ as $\alpha\zeta_{2^j}^w$. An automorphism fixing $F(\mathrm i)$ acts as $w\mapsto b w+t$ with $b\equiv1\bmod4$. If $t\ne0$, write $v=v_2(t)<j$. Raising the affine map to the power $2^{j-1-v}$ carries zero to $2^{j-1}$ modulo $2^j$. Indeed its translation part is $t$ times a geometric sum of $2^{j-1-v}$ terms. That sum has valuation $j-1-v$ since each factor $1+b^{2^h}$ in its repeated-doubling factorization is two modulo four. This would send $\alpha$ to $-\alpha$. Thus all automorphisms fixing $F(\mathrm i)$ fix $\alpha$. It follows that $[\mathbb Q(\alpha):F]\le2$. The case $j=1$ has degree one by the parity witness. This applies with arbitrary roots of unity in the field. [Degree loss under a smooth power, (1)](../../research/lehmer-mahler-measure/how-far-small-binary-supports-can-recur-under-smooth-powers.md#degree-loss-under-powering)

Write $w=2^j$ and let $f,g$ be the endpoint labels. If nonzero, the log absolute resultant of $f(T)$ and $g(T^w)$ is at most $`a^2\ln2+aU_*+waU_*`$. This is below $\ln p$ for $w\le c\ln(p)/a$ with a suitably small absolute $c$. Since $p$ divides the resultant, $\beta=\alpha^w$ is a root of $g$. The height identity now gives
```math
             wH(\alpha)=[\mathbb Q(\alpha):F]H(\beta)\le2U_*.
```
The degree of $\alpha$ is at most $a$, and Voutier's bound yields (5). No test was made at any intermediate vertex.

For the extension on most primes, use the catalogue of all monic unit irreducibles of degree at most $a$ and logarithmic measure at most $`U_*`$. Its size is at most $N=\exp(C_0a/\ln(2a))$. In a power-of-two prime dyad $(X,2X]$, take $W=2X\exp(-C'a/\ln(2a))$ and delete the prime divisors of all nonzero resultants for ordered catalogue pairs and all powers $w=2^j\le W$. The sum of the powers is at most $2W$. Dividing their total log bound by $\ln X$ and then by the dyadic prime count gives an exceptional proportion
```math
             \ll N^2\big(a^2\ln X/X+a W/X\big)=o(1)
```
upon choosing $C'>2C_0+3$. At the remaining primes, modular failure forces the same equality at the lifted units. Summing the exceptional counts over dyads gives relative natural density zero. [Catalogue size at a fixed measure cap](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

If the weighted fraction $\delta>0$ holds uniformly, the lower bound $H(\alpha)\ge\delta\ln(3/2)$ makes both endpoint failures impossible for **one fixed** $J$ with $`2^J>2U_*/(\delta\ln(3/2))`$, at every sufficiently large prime. Conversely, if a fixed $J$ always gives a success at one endpoint on a density-one prime set as in the question, apply the small-unit construction with $L=J+1$. It gives $H>1/(10\cdot2^J)$ for every nontorsion unit. Thus the two-endpoint question has the same uniform-fraction consequence as the run test.

## Numerical constants and a test that passes at the original multiplier

Write $v^2=1-e^{-2h}$. A sharper bound for every unit and every width is
```math
       \ln|\Sigma_b(\xi)|\ge b I(h),\qquad
       I(h)=\sum_{j\ge1}\frac{v^{2j}}{2j(2j-1)} .
```
The function $I$ is increasing and concave, with $I(0)=0$. For $s_0=\ln(7/5)$, the first four terms at $v^2=24/49$ give $I(s_0)> (4/5)(337/1000)>(4/5)s_0$. Here $\exp(337/1000)>7/5$ follows from the first five Taylor terms. Thus $I(s)>(4/5)s$ for $0<s\le s_0$. In the preceding construction, $2h\le s_0$ already forces strict failure since the limiting log size ratio is at most $2h/I(2h)<5/4$. A universal bound $L$ for the consecutive test therefore yields $H>\ln(7/5)/2^L$ for every nontorsion unit. For the two-endpoint test of lag $J$ the corresponding bound is $H>\ln(7/5)/2^{J+1}$. [Finite-width binary fiber inequality and concavity](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

There is also a sufficient order test requiring just the original multiplier. For all sufficiently large primes, if $x$ has order $r\ge n$ with $\varphi(r)\le1.03n$, then $|A(x)+xA(x)|^4>|A(x)|^5$. Indeed a failure supplies a lift of degree $d\le a$ with $I(H)\le (5/8)\ln2$. Put $h_0=\tfrac12\ln(19/5)$. The first five terms of the series at $v^2=14/19$ give $I(h_0)>(5/8)(694/1000)>(5/8)\ln2$. The last inequality follows from $\exp(694/1000)>2$, for instance by its Taylor series through degree five. Thus failure requires $H<h_0$. The cyclotomic resultant at the actual order gives
```math
               H\ge \frac{\ln p}{\varphi(r)}
                       -\frac{a\ln\|\Phi_r\|_1}{\varphi(r)} .
```
The last term is $o(1)$ uniformly over eligible orders on this schedule. The order hypothesis makes the first term at least $(100/103)\ln2-o(1)>h_0$, using $2^{200}5^{103}>19^{103}$. This contradicts the required height cap. [Cyclotomic resultant and the uniform coefficient estimate](totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md#a-resultant-at-the-actual-order)

In particular, at every sufficiently large prime, an explicit admissible range in (5) is
```math
       5.35\left(\frac{\ln a}{\ln\ln a}\right)^3
                   \le 2^j\le\frac{\ln p}{a}.
```
For degrees at most $a$ Voutier's main theorem gives $H(\alpha)>\tfrac14(\ln\ln a/\ln a)^3$ for all sufficiently large $a$. The displayed function of the degree decreases from degree 16 on, and bounded degrees have a positive minimum measure above one. The strengthened cap above gives $2^j H(\alpha)\le2H(\beta)<2h_0$ if both endpoints fail. The resultant lifts throughout the displayed upper range since $h_0<1$ and $a^2=o(\ln p)$. Finally $8h_0=4\ln(19/5)<5.35$. Thus the least power of two at or above the displayed lower cutoff already suffices. [Voutier, main theorem](https://arxiv.org/pdf/1211.3110#page=2)

One can also count failures on each squaring cycle itself. Write $j_0$ for the ceiling of the base-two logarithm of the explicit lower cutoff, and $j_1=\lfloor\log_2(\ln(p)/a)\rfloor$. In any $j_1+1$ consecutive positions on an eligible odd-order cycle, the first and last failures, if present, are separated by fewer than $j_0$ positions. Otherwise the power linking them lies in the forbidden range. Thus the proportion failing on the entire cycle is at most $j_0/(j_1+1)$, by counting all cyclic windows with multiplicity. On the density-one set from (5), the same argument permits $j_1=\lfloor\log_2(p\exp(-C'a/\ln(2a)))\rfloor$ after increasing $C'$ if necessary. These proportions tend to zero even for the worst eligible cycle. The two-endpoint problem asks for success at one of two specified positions.

## Two consecutive tests can fail

Let $\rho=1.17628081825\ldots$ be the real root above one of the reciprocal polynomial
```math
              T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1.
```
On a positive proportion of primes in each sufficiently large dyadic interval, a scalar reduction $x$ of this root has odd squarefree order above $\sqrt p$. There the tests fail at $x$ and $x^2$, and the test passes at $x^4$, for all sufficiently large such primes. In particular the consecutive formulation requires $L\ge3$, and the two-endpoint formulation requires $J\ge2$. [Polynomial and isolating interval](a-periodic-weighted-subset-of-the-degree-ten-power-list.md) · [Primes with the prescribed order](which-exact-order-contains-the-most-inverse-power-centers-from-one-line.md)

More generally take a Salem number $\lambda$ and any fixed integer $k\ge1$. Along any sequence of primes tending to infinity with a scalar reduction $z$ of $\lambda^k$, the ratio $\ln|A(z)+zA(z)|/\ln|A(z)|$ tends to
```math
                \frac{2\min(k\ln\lambda,\ln2)}
                     {\min(2k\ln\lambda,\ln2)} .                         \tag{6}
```
To verify this, at $1<u=\lambda^k\le2$ the consecutive distinct values of $\Sigma_b(u)$ have gaps at most one. Inductively the next list is the union of the old one and its translate by $u^b$. Their ranges are separated by at most one since $u^b\le1+\sum_{j<b}u^j$. The span is $(u^b-1)/(u-1)$, giving a lower bound of this order for the number of sums. The native lattice bound gives the upper bound $(6b)^{\deg u}u^{b-1}$ since only one conjugate expands and its value is $u$. If $u>2$, the leading term of a nonzero signed word dominates and the number is exactly $2^b$. Applying these estimates at $u$ and $u^2$ and transferring the binary partitions proves (6). For $\rho$, the first two ratios tend to one by $\rho^4<2$. The third tends to $8\ln\rho/\ln2>5/4$ by $\rho^{32}>32$ and $\rho^4<2<\rho^8$, which follow from the isolating interval.

Thus a positive solution with lag $J$ would in particular force every Salem number to satisfy $\lambda\ge 2^{5/(8\cdot2^J)}$. A smaller value makes both ratios strictly below $5/4$ in (6), at $k=1$ and $k=2^J$, and reductions of odd squarefree order transfer both failures.
