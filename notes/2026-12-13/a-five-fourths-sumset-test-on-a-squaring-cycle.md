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

## An annulus for every conjugate of a simultaneous failure

Fix $w=2^J$. Suppose both endpoints fail at an eligible pair $x,x^w$ at a sufficiently large prime. Let $\alpha$ be the lift at $x$, chosen as in (5) so that $\alpha^w$ is the lift at $x^w$. For **every** conjugate $u$ of $\alpha$ put $r=\max(|u|,|u|^{-1})$. The measured size of the second even-position set gives
```math
          r^{8mw}\le |A(x^w)|^5,\qquad
          2^{-5/(8w)}<|u|<2^{5/(8w)}.
```
For instance, a simultaneous failure at $x,x^4$ requires every conjugate to have modulus strictly between $2^{-5/32}$ and $2^{5/32}$.

For any complex $v$ with $|v|>1$, the binary support at width $b$ has size at least $\min(2,|v|)^b$. To see this, form the compact set of all sums $\sum_{j\ge1}e_j v^{-j}$ with binary digits. If its two first-digit pieces are disjoint, different finite words have different sums. If they meet, their union is connected. Indeed, start with the convex hull of the compact set and repeatedly take the union of its two images under the first-digit maps. These sets are nested and connected, since their two images contain the common point at every step. Their intersection is the original compact set by contraction. Project onto a line through two points realizing its diameter. The projected interval is covered by $|\Sigma_b(v)|$ sets of diameter at most $|v|^{-b}$ times the original diameter. This proves the bound at every width. [Earlier binary attractor estimate](../../research/lehmer-mahler-measure/the-exact-binary-cutoff-on-a-salem-division-line.md) · [Hata's two-map criterion in Shmerkin and Solomyak, Proposition 2.1](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/EM/expmath/volumes/15/15.4/Shmerkin.pdf#page=2)

Conjugation preserves the binary partition and reversal gives $\Sigma_b(v^{-1})=v^{1-b}\Sigma_b(v)$. Hence the full support at the second endpoint has size at least $\min(2,r^w)^{2m}$, including the trivial bound when $r=1$. Failure bounds that same size above by $|A(x^w)|^{5/4}\le2^{5m/4}$, forcing $r^w<2$ and giving the first inequality. If $r^{8w}=32$, then $(u\bar u)^{4w}$ or its inverse would equal $32$. Both are algebraic units. This excludes equality at the universal annulus boundaries. [The lag-two conclusion for signed fourth roots of Salem and Pisot units](the-lag-two-sumset-test-at-signed-fourth-roots-of-salem-numbers.md)

## Testing several conjugate moduli with one extra subset count

Fix an integer $D\ge1$ independently of $p$. Allow a third way to pass the two-endpoint test,
```math
                       |\Sigma_m(x^{wD})|=2^m.
```
For $D=2$ this is just $|A(x^w)|=2^m$, a number already computed. In this branch the first $\min(m,\lceil a/(wD)\rceil)$ positions spaced by $wD$ form a subsequence of the original list with all sums distinct. For each fixed $D$, existence of a fixed lag $w=2^J$ working with this extra alternative is again equivalent to the uniform fraction. The forward implication from the uniform fraction follows from the original test. For the converse, failure of every uniform fraction supplies power-stable units of arbitrarily small logarithmic measure. Choose one with $wH\le1/10$ and $wDH<\ln2$. The previously constructed positive-proportion prime family has failures at the first two endpoints. The native upper bound $|\Sigma_m(\alpha^{wD})|\le(6m)^{\deg\alpha}\exp(mwDH)$ ensures that the third test fails there as well for large $m$.

For a nonzero algebraic number $v$ let $L_D(v)$ denote the sum of the $D$ largest positive values of $\ln|v_i|$ among its distinct conjugates, or all positive values when there are fewer. At a failure of all three tests, let $\beta=\alpha^w$ be the second lift. Then
```math
        \max\{L_D(\beta),L_D(\beta^{-1})\}
              \le \frac{5}{8m}\ln |A(x^w)|\le\frac58\ln 2 .
```
Thus a failure can have total logarithmic measure above $(5/8)\ln2$ only if the expanding conjugates beyond the first $D$ carry at least the excess, with the same conclusion on the contracting side. The assertion concerns the distinct conjugates of the second lift. A power can identify two conjugates of the starting lift.

Here is the proof. A collision in the third test gives a nonzero signed word $P$ of width at most $m$ with $P(x^{wD})=0$. Its value at $\beta^D$ has absolute norm at most $m^{\deg\beta}\exp(mDH(\beta))<p$ for sufficiently large $p$, uniformly since $\deg\beta\le a$ and $H(\beta)<h_0$. It must vanish. For any such native collision we claim $|\Sigma_b(\beta)|\ge\exp(bL_D(\beta))$ at every width $b$.

Select the $s\le D$ expanding conjugates giving the stated sum, taking complete nonreal pairs in ties whenever possible. If $s=0$ the claim is immediate. In real coordinates use the inverse of each real expansion and the inverse complex multiplication for each pair. Include the whole complex plane for a possible last, split pair. Write $T$ for this contraction and $v$ for the digit one in every coordinate. The attractor $F$ at stride $D$ consists of sums $\sum_{j\ge0}e_jT^{Dj}v$. The reversed signed relation makes its two first-digit pieces meet. On the cyclic span of $v$ for $T^D$ the binary attractor is path connected, so take a path from zero to $v$. The full attractor contains the sum of the images of this path under $1,T,\ldots,T^{s-1}$ by splitting its digits into residue classes modulo $D$. [Hare and Sidorov, Lemma 1.7 and Corollary 1.8](https://arxiv.org/pdf/1506.08714#page=3)

The endpoint differences $v,Tv,\ldots,T^{s-1}v$ project to $s$ independent real vectors. This is the Vandermonde determinant on the selected inverse conjugates. Replace each complete conjugate pair of rows by its real and imaginary parts. If the last pair is split, at least one of the real and imaginary parts of its selected row retains nonzero determinant. Modulo the lattice spanned by the projected differences, summing the $s$ paths defines a map of $s$-tori inducing the identity on the lattice. It has degree one, so the projected attractor has positive $s$-dimensional volume. Each level-$`b`$ piece projects into a box of volume at most $C_\beta\exp(-b L_D(\beta))$, also for the rotating coordinate of a split pair. There are at most $|\Sigma_b(\beta)|$ distinct pieces. The resulting exponential lower rate implies the claimed bound at every width, since $|\Sigma_{kb}(\beta)|\le |\Sigma_b(\beta)|^k$. Reversal gives the same argument for the inverse. Applying these bounds at $b=2m$ and the failed sumset inequality proves the display. [Volume from independent paths](../../research/lehmer-mahler-measure/mixed-volumes-and-independent-blocks-of-binary-powers.md#a-volume-bound-from-paths) · [Projection for a split complex pair](../../research/lehmer-mahler-measure/how-close-the-quadratic-character-test-comes-to-the-exact-mahler-threshold.md#a-restriction-on-the-conjugates-in-the-remaining-interval)

## A bounded mean number of failures suffices

Fix $J\ge1$, write $w=2^J$, and count each $x\in\mathbb F_p^\times$ once in $N_w(p)$ if $x$ and $x^w$ both have order at least $n$ and (S) fails at both. Here the count is over all eligible orders. For every integer $K\ge1$, existence of any nontorsion algebraic unit of logarithmic measure at most $\ln(7/5)/(2wK)$ implies
```math
          \liminf_{X\to\infty}
          \frac{\sum_{X\lt p\le2X}N_w(p)}{\pi(2X)-\pi(X)}\ge K.        \tag{7}
```
Thus a finite lower limit $C$ for any fixed $w$ gives a logarithmic measure greater than $\ln(7/5)/[2w(\lfloor C\rfloor+1)]$ for every nontorsion unit. The signed-support bound converts this to a distinct-sum fraction $0.67/\lceil w(\lfloor C\rfloor+1)\ln23/\ln(7/5)\rceil$.

Indeed normalize the hypothesized unit to $\alpha$ with all positive powers generating the same field. For $i=1,\ldots,K$ take the minimal polynomials of $\alpha^i$. They are distinct since absolute heights distinguish their conjugate sets. Both $\alpha^i$ and $\alpha^{iw}$ have logarithmic measure at most $\ln(7/5)/2$, so their native sumset tests fail at every sufficiently large width as above. Every scalar root of each of the $K$ polynomials gives a paired failure for all sufficiently large primes at which it occurs, by the fixed-unit norm transfer. These scalar roots and their $`w`$th powers are eligible. If a reduction of one of the fixed units $\gamma$ had order $r\le n$, then $p$ would divide the nonzero norm of $\gamma^r-1$, whose absolute value is at most $2^{\deg\gamma}\exp(r H(\gamma))<p$ eventually. Distinct polynomials have disjoint root sets modulo all but finitely many primes. The mean number of roots of each polynomial tends to one on prime dyads, by Chebotarev and the orbit-counting formula for the transitive Galois action. Summing gives (7). [Mean scalar-root count for a fixed orbit](counting-independent-primitive-centers-in-the-prime-step-graph.md#what-each-fixed-tuple-contributes-on-reduction)

## Linearly many failures at one exact order

For each odd squarefree $R\mid p-1$ with $R>\sqrt p$, let $N_w(p,R)$ count $x$ of order exactly $R$ for which (S) fails at both $x$ and $x^w$. If any nontorsion unit has logarithmic measure at most $\ln(7/5)/(2w)$, there are constants $c,\lambda>0$ such that at a proportion at least $\lambda$ of the primes in every sufficiently large dyad,
```math
                         \max_R N_w(p,R)\ge c a.                        \tag{8}
```
Both constants can depend on the unit and $w$. Consequently it would suffice, at one fixed $w$, that the lower limit of the dyadic prime mean of $\max_R N_w(p,R)/a(p)$ is zero. Use zero for an empty maximum. This condition gives the explicit distinct-sum fraction $0.67/\lceil w\ln23/\ln(7/5)\rceil$.

Take a normalized unit $\alpha$ with degree $d$ and $0<H=H(\alpha)\le\ln(7/5)/(2w)$. Write its class in the units of $F=\mathbb Q(\alpha)$ modulo roots of unity as $u$ times a primitive lattice vector. Set $b=2u$. For $(j,b)=1$ and $\beta^j=\alpha$ one has $[F(\beta):F]=j$. Indeed if this degree is $e$, then $v=N_{F(\beta)/F}(\beta)$ satisfies $v^j=\alpha^e$. Taking classes in the free unit lattice gives $j\mid eu$, so $j\mid e$, and $e\le j$. Thus $f_\alpha(T^j)$ is irreducible. For $`k\in\{1,2,w,2w\}`$, $\alpha^k$ still generates $F$, and $(k,j)=1$ gives $F(\beta^k)=F(\beta)$ by Bézout. Hence the first $j$ powers of $\beta^k$ form a basis over $F$. If $`\ell_r(B)=\#\{0\le i<B:i\equiv r\bmod j\}`$, the exact support size at length $B$ is
```math
             |\Sigma_B(\beta^k)|=\prod_{r=0}^{j-1}
                                    |\Sigma_{\ell_r(B)}(\alpha^k)|.
```
This follows by taking independent lane coefficients in that basis.

For $k=1,w$ put $h=kH$. Since $2h\le\ln(7/5)$, the strengthened entropy inequality above gives $2h<(5/4)I(2h)$ at both values. Choose $\epsilon>0$ so that $2(h+\epsilon)<(5/4)I(2h)$ at both. Then for all sufficiently large lane lengths $l$, the endpoint bound gives $\ln|\Sigma_l(\alpha^k)|\le l(h+\epsilon)$ for $k=1,w$. In the denominator the same entropy bound gives $\ln|\Sigma_l(\alpha^{2k})|\ge lI(2h)$ at every $l$. Choose $\kappa>0$ sufficiently small that for $j\le\kappa a$ the lane lengths at width $2m$ all exceed the required cutoff once $a$ is large. Summing over lanes at widths $2m$ and $m$ proves
```math
            \ln|\Sigma_{2m}(\beta^k)|
             \le 2m(h+\epsilon)
             <\tfrac54\ln|\Sigma_m(\beta^{2k})|\qquad(k=1,w).
```

Take the positive-proportion prime family with a scalar reduction $y$ of $\alpha$ of odd squarefree order $R>\sqrt p$, with at most an $\varepsilon$ fraction of the integers in every initial interval of length at most $c_0a$ failing coprimality to $R$. This transfer applies to a fixed strict failing block of $\alpha$. Such a weighted block exists, for example at fraction $1/2$, by the fixed endpoint bound and $H\le\ln(7/5)/(2w)<\ln(3/2)/2$. Choose $\varepsilon<\varphi(b)/(2b)$, and reduce $\kappa$ if necessary to stay below $c_0$. Then $\gg_b\kappa a$ integers $j\le\kappa a$ are coprime to $bR$, by counting the integers coprime to the fixed $b$ periodically and removing the noncoprime indices for $R$. For each of them let $z_j^j=y$ inside the subgroup of order $R$. These $z_j$ all have exact order $R$ and are distinct since $j<R$ and two equal roots would give $R\mid j-j'$. [Positive-proportion inverse-index theorem](a-ramification-independent-factor-budget-for-the-squarefree-order-test.md#positive-density-primes-with-a-prescribed-set-of-inverse-indices)

All the binary partitions just used transfer at each $z_j$ simultaneously. Indeed for a signed word $P$ of width at most $2m$ and $`k\in\{1,2,w,2w\}`$, the resultant of $f_\alpha(T^j)$ and $P(T^k)$, if nonzero, has log absolute value at most $jd\ln(2m)+2mkH<\ln p$ eventually, uniformly for $j\le\kappa a$. We used $M(f_\alpha(T^j))=M(f_\alpha)$. A modular equality forces divisibility by $p$ and hence vanishing. Irreducibility gives the reverse implication at every corresponding native root. Consequently all the $z_j$ and $z_j^w$ fail (S), proving (8).

The lower bound also holds **at one anchor $y$** if only its inverse powers $z_j$ with $1\le j\le a$ and $(j,R)=1$ are counted. The element $y$ itself is a paired failure. This gives a test with a uniform upper bound at unrestricted orders. Let $K_w(p)$ be the maximum over paired-failing anchors at the indicated orders of the number of those indices giving paired failures. At all sufficiently large primes for each fixed $w$,
```math
                  K_w(p)\le C a\exp(-c w^{1/3}\ln(2w)),               \tag{9}
```
with absolute $C,c>0$. In fact, if $y$ and $y^w$ fail and $z^j=y$, every eligible $z$ has **all subset sums on its first $a$ positions distinct** whenever
```math
      Ca\exp(-c w^{1/3}\ln(2w))\lt j\le \frac{\ln p}{a\ln(2a)}.         \tag{10}
```
The order of $z$ may differ from that of $y$ here. To prove this, let $\alpha$ be a label at $y$ of degree $s\le a$ and logarithmic measure $`H\le2U_*/w`$. If $z$ has a signed collision through width $a$, its nontorsion label has degree at most $a$ and logarithmic measure at most $\tfrac12\ln a$ by the coefficient two-norm of a signed word. If nonzero, the resultant of the minimal polynomial of the lift at $z$ with $f_\alpha(T^j)$ has log absolute value at most $a^2\ln2+aH+ja(\ln a)/2<\ln p$ throughout the stated upper range for large $p$. Since it is divisible by $p$, we may choose the lifts $\beta$ at $z$ and $\alpha=\beta^j$ at $y$.

Let $F=\mathbb Q(\alpha)$ and $e=[\mathbb Q(\beta):F]\le a/s$. As in the radical construction, if the unit class of $\alpha$ is $u$ times a primitive vector represented by $\gamma\in F$, the norm identity gives $j\mid eu$. Write $h_{\rm abs}$ for absolute logarithmic height. Then $H(\alpha)=s u h_{\rm abs}(\gamma)\ge u H(\gamma)$. Voutier's bound in degrees at most $s$ gives $u\ll H(\alpha)(\ln(3s)/\ln\ln(9s))^3$. Applied to $\alpha$ it also gives $s\ge\exp(c_1w^{1/3}\ln(2w))$ for sufficiently large $w$, by inverting the same inequality with $`H(\alpha)\le2U_*/w`$. Thus
```math
             j\le\frac{a u}{s}
               \ll \frac{a H(\alpha)}{s}
                       \left(\frac{\ln(3s)}{\ln\ln(9s)}\right)^3
               \le Ca\exp(-c w^{1/3}\ln(2w)).
```
Decreasing $c$ and increasing $C$ covers bounded $w$ as well. This proves (10) and implies (9), since failure of (S) at an inverse requires a signed collision. A zero lower limit of the prime mean of $K_w(p)/a(p)$ for one fixed $w$ would already give the uniform fraction by (8) and its one-anchor construction. [Voutier's main theorem](https://arxiv.org/pdf/1211.3110#page=2) · [Inverting the small-measure degree inequality](a-linear-mean-bound-for-centers-at-orders-below-a-fixed-power-of-the-prime.md#a-uniform-saving-as-the-failure-threshold-decreases)
