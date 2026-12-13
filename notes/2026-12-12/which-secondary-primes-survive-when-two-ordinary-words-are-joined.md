# Which secondary primes survive when two ordinary words are joined

Let $\alpha$ be a nontorsion unit with $d=[K:\mathbb Q]\le\ln m$, $K=\mathbb Q(\alpha)$, and $0<H=\ln M(\alpha)\le(25/44)\ln2$. Use the order $O=\mathbb Z[\alpha]$ of index $J$ in the maximal order $\mathcal O$. Draw two independent ordinary fair binary words of width $m$ at $\alpha$. Subtract any two prescribed binary endpoints of the same width separately, obtaining $U,V$. Put
```math
                           W=U+\alpha^m V.
```
The entire experiment uses two disjoint consecutive blocks at the original multiplier. If both pins are zero, $W$ is an ordinary positive word on the joined blocks. At a faithful primary input these are also the two ordinary prime-cycle readings. The usual selector with block length $\lceil\ln n\rceil$ satisfies the degree hypothesis at $m=\lfloor n/2\rfloor$. Write $B=(m-1)H+d\ln m$. Every nonzero block difference has absolute norm at most $e^B$. [Faithful primary selection](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width)

Fix the same root at a secondary prime throughout a join. If that root already identifies $U$ with zero, it identifies $W$ with zero exactly when it identifies $V$ with zero as well, because $\alpha$ is a unit. The following gives the entire distribution of inherited marked prime powers, and an additional bound when the root can be changed at the join.

## The law of all the surviving marked prime powers

Take the common ideal divisor $G=(U,V)\mathcal O$, discarding its prime-ideal factors over rational primes dividing $J$. Replace $G$ by the unit ideal if either block is zero. Up to this negligible convention it also equals the good part of $(U,W)$ and $(V,W)$. Write $\mathcal I$ for the integral ideals supported away from $J$. For any fixed $0<\nu<1$, uniformly over the pins, the total variation distance between the law of $G$ and the probability distribution
```math
        \Pr(D=\mathfrak a)=
          \frac{(N\mathfrak a)^{-2}}{\sum_{\mathfrak b\in\mathcal I}(N\mathfrak b)^{-2}},
                          \qquad \mathfrak a\in\mathcal I,
```
is $O_\nu(d m^{-\nu}+m^{-2})$ at sufficiently large widths. The reference distribution has independent valuations with $\Pr(v_{\mathfrak p}(D)\ge k)=(N\mathfrak p)^{-2k}$. In particular
```math
 \mathbb E\ln NG=\sum_{\mathfrak p\nmid J}
            \frac{\ln N\mathfrak p}{(N\mathfrak p)^2-1}
          +O_\nu\big(d\ln(2m)m^{-\nu}+m^{-2}d\big).                    \tag{1}
```
The main term is $O(d)$. In $`\mathfrak p\nmid J`$ the divisibility convention refers to the ideal $J\mathcal O$. Changes at zero blocks affect the estimates below by exponentially small amounts. When $J=1$ the probability that no marked prime survives therefore equals $1/\zeta_K(2)$ up to the stated absolute total variation error.

Here is the uniform estimate on residue probabilities. For an integral ideal $I$ of norm $Q$, the image of $O$ in $\mathcal O/I$ has size at most $Q$. If $Q\le E=\exp(m^{(1+\nu)/2})$, the all-ideal mixing bound in the power order gives pointwise relative error $m^{-2}$ from the uniform law of that image for each of the two word readings. Shifting by a native pin preserves the bound. Indeed $1/H\ll (1+d)^2$, and $\ln E\ll mH/[d\ln(d+2)\ln m]$ for large $m$. At ideals supported away from $J$ this image is the full quotient. For $I=\mathfrak p^k$ above $q$ let $J_q=q^{v_q(J)}$. Its image has size at least $Q/J_q$, since the index of $O+I$ in $\mathcal O$ divides $J$ and is a power of $q$. [Pointwise estimate for all ideals](pointwise-mixing-in-every-ideal-quotient-at-a-moving-algebraic-unit.md)

A second bound works even at exceptional large moduli, regardless of the index $J$. For every $Q_0$ with $E^{1/d}\le Q_0\le e^B$ and any $I$ of norm at least $Q_0$, the probability to hit any prescribed residue at width $m$ is at most $Q_0^{-0.64}$. In fact for $l=\lfloor0.95\ln Q_0/H\rfloor\le m$, distinct native endpoints on the first $l$ sites remain distinct modulo $I$: each nonzero difference there has norm at most $l^d e^{(l-1)H}<Q_0$. The native maximum atom of those bits is at most $\exp[-l(1-e^{-2H})/2]$, and $(1-e^{-2H})/(2H)\ge(1-e^{-0.8})/0.8>0.688$. This gives the exponent $0.64$ after rounding. Remaining independent digits, fixed translations, and multiplication by a power of the unit preserve the bound. Uniformity follows from $B=(1+o(1))mH$ and $d\ln m=o(\ln Q_0)$. The same native atom estimate makes a zero block probability exponentially small in $mH$. [Finite atom estimate](when-one-positive-subset-vanishes-in-the-smaller-prime-cycle.md#independence-from-a-prescribed-additive-reading-of-the-bits)

For the total variation comparison take $R=m^\nu$ and reduce both words jointly at the product of good prime ideals with respective exponents $\lfloor\ln R/\ln N\mathfrak p\rfloor$. Its log norm is at most $d R\ln R$: for each integer prime power norm at most $R$ there are at most $d$ prime-ideal powers with that norm. This joint quotient is in the mixing range. Replace each of the two independent residues by a uniform one at cost $O(m^{-2})$ in total variation. By the Chinese remainder theorem their truncated common valuations now have exactly the truncated law of $D$.

At any good prime power of norm $R<Q\le E$, divisibility of both independent blocks has probability at most $(1+m^{-2})^2/Q^2$. For $E<Q\le e^B$ the second bound gives $Q^{-1.28}$ for that probability. A nonzero block has no divisors of norm above $e^B$. Summing over all overlooked powers costs $O(d/R)$ for the probability and $O(d\ln(2R)/R)$ when weighted by $\ln N\mathfrak p$. The reference law has the same tail bounds directly. For (1) the local relative error for powers $Q\le R$ is $O(m^{-2})$, and their total reference log weight is at most $d\sum_{j\ge2}(\ln j)/j^2$. The aggregate cost of removing zero blocks among these finitely many terms is negligible. This proves the comparison.

## Allowing different roots at the same rational prime

There is a uniform bound for the **rational** amount of inherited prime weight:
```math
    \mathbb E\ln\gcd(|NU|,|NW|)\ll d^2+d\ln J\ll d^2\ln(2d).           \tag{2}
```
Set the statistic to zero on $UW=0$. The same estimate holds for $V,W$ and for $U,V$. This includes ramification, different marked roots and higher residue degrees. In particular it bounds the log weight of every rational secondary prime of the first block that also qualifies somewhere on the joined word. The log norm available to that block is $(1+o(1))mH$.

For the proof fix $q$, put $w=v_q(J)$, and write $i_\mathfrak p=f_\mathfrak p v_\mathfrak p(U)$ and $j_\mathfrak p=f_\mathfrak p v_\mathfrak p(W)$ at its prime ideals, where $f_\mathfrak p$ is residue degree. The minimum of their two sums is at most $dw$ plus
```math
  \sum_{\mathfrak p,\mathfrak l\mid q}
                   \min\{(i_\mathfrak p-w)_+,(j_\mathfrak l-w)_+\}.
```
This follows by discarding at most $dw$ from either sum before using the sum of all pairwise minima. For a tail level $t\ge1$, both of the indicated prime powers then have norm at least $q^{w+t}$. If $q^{w+t}\le E^{1/d}$, both required powers also have norm at most $E$, since rounding each local exponent up costs at most its residue degree and $w+t\ge1$. The small-modulus estimate at the first power and the estimate at the second power **conditional on all of $U$** give a joint probability at most $(1+m^{-2})^2 q^{-2t}$. Indeed $W$ is then an independent word translated by $U$ and scaled by a unit. If $E^{1/d}<q^{w+t}\le e^B$, the uniform prefix estimates give $q^{-1.28(w+t)}$. Higher levels are impossible on $U\ne0$. Consequently the first range summed over $q,t$ costs $O(d^2\sum_{q}(\ln q)/(q^2-1))=O(d^2)$, while the second costs at most $d^2\sum_{j>E^{1/d}}(\ln j)/j^{1.28}=o(1)$. The discarded terms contribute $d\ln J$. Finally $`J^2\le|\mathop{\mathrm{disc}}(P)|\le d^d e^{(2d-2)H}`$.

There is a stronger conclusion for a deliberately chosen first block. Fix any nonzero attainable $u$, including a word chosen for large prime divisors. For fixed $c>0$ the probability that *any* divisor $q>e^{c mH}$ of $|N u|$ remains a divisor of $N(u+\alpha^mV)$ is at most $O_c(d\exp[-0.64c mH])$ when the threshold is at most $e^B$. There are at most $B/(cmH)=O_c(1)$ possible rational primes. At each of at most $d$ prime ideals over a candidate prime, condition on $U=u$ and use the prefix estimate on the fresh block with $Q_0=q$. If a zero output is to be discarded, the upper bound still applies. Thus even for a chosen input witness, retaining its large prime after concatenation requires selecting the second block specially. The estimates do not bound an adversarial search over both blocks by the probability of one trial.

For a finite check take the degree-ten Lehmer polynomial and its two roots $16,21$ modulo $67$. On words of width $16$ there are $978$ nonempty words vanishing at each root and $21$ vanishing at both. Among the $65535^2$ ordered pairs of nonempty blocks, a common marked zero survives concatenation for precisely $978^2+978^2-21^2=1912527$ pairs. For another $1844814$ pairs the first block and the join both have a zero modulo $67$, but only at different roots. These counts use the two-coordinate table starting at $(0,0)$ and adding its translate by $(16^i,21^i)$ at each step. For the joined word the second block's coordinates are first multiplied by $16^{16},21^{16}$ respectively.

## The cost of preserving a prescribed fraction, even with a chosen first word

Put $\kappa=I(H)/H$, where $e^{-l I(H)}$ bounds the largest fair native atom at width $l$. On the selected range $\kappa\ge0.7748$ and $\kappa\to1$ when $H\to0$. Fix **any** nonzero first endpoint $u$ of width $m$, possibly a difference from a prescribed pin. Also allow the second block to have an arbitrary prescribed pin. For a fair second block $V$ define
```math
        L=\ln\gcd(|N u|,|N(u+\alpha^m V)|),
```
setting it to zero if the new value is zero. For all $0\le s\le B$,
```math
         \Pr(L\ge s)\le \min(1,\exp[E_m-\kappa s]),\qquad
         E_m\ll d\sqrt B\ln(2B+2d)
                    +\frac{B\ln(d+1)}{\ln(2+B)}+d\ln(2m)+1=o(B).       \tag{3}
```
This counts retained rational prime powers even if different roots above a rational prime are used before and after the join. [Native exponent and selected height range](which-secondary-prime-cycles-identify-two-random-ordinary-words.md#prime-ideals-on-the-logarithmic-scale-of-the-word)

For each $q^b\parallel |Nu|$, list all nonnegative vectors of local exponents $k_\mathfrak p$ at ideals above $q$ with $\sum k_\mathfrak p\le b$. If $q^j$ with $j\le b$ divides $|NW|$ for $W\ne0$, choose one such vector below the valuations of $(W)$ with $\sum f_\mathfrak p k_\mathfrak p\ge j$. Indeed pick local factors from $(W)$ one at a time until their residue degrees total at least $j$. Each step adds at least one. On the event $L\ge s$, taking $j=v_q(\gcd(|Nu|,|NW|))$ produces an ideal divisor of $(W)$ of norm at least $e^s$ from these lists. The total number of candidates is at most
```math
                    \prod_{q^b\parallel |Nu|}\binom{b+d}{d}.
```
For $q\le\sqrt B$ the log cost is $O(d\sqrt B\ln(2B+2d))$. For larger $q$ the sum of the $b$'s is at most $2B/\ln B$, and $\binom{b+d}{d}\le(d+1)^b$ by assigning $b$ distinguishable slots to an ideal or to an unused symbol.

For any one candidate ideal of norm at least $e^s$, use
```math
       l=\max\left(0,\left\lfloor\frac{s-d\ln(2m)-1}{H}\right\rfloor\right)\le m .
```
At width $l\ge1$, every nonzero native difference has norm less than $e^s$. Hence the probability of hitting any prescribed reading modulo this candidate is at most $e^{-l I(H)}$. The unused bits can be conditioned on, and the common shift $\alpha^m$ is invertible modulo all ideals. This gives at most $\exp[-\kappa s+O(d\ln(2m)+1)]$, also when $l=0$. The union bound proves (3). Its error is $o(B)$ because $B=m^{1-o(1)}$, $d\le\ln m$, and $\kappa\le1$.

The upper exponent is sharp on any hypothetical selected family with $H\to0$. For every fixed $0<t<1$,
```math
        \frac1B\ln\sup_{u\ne0}\Pr_V(L\ge tB)\longrightarrow -t          \tag{4}
```
even if the supremum uses only ordinary positive first words and the second pin is zero. To see the lower bound, at every sufficiently large width choose one good degree-one root in the dyad $(e^{tB},2e^{tB}]$ where the fair width-$`m`$ word is pointwise close to uniform. Such a root exists by the typical-prime cutoff: $mH=(1+o(1))B$, the dyad has $e^{(t-o(1))B}$ compatible primes, and for fixed slack in $t<1$ the exceptional count is exponentially smaller. The largest native atom is $e^{-(1-o(1))B}$ by the strip estimate. Consequently the zero reading contains an ordinary nonzero native endpoint $u$. At this root, when a fresh second block also has zero reading, so does the join. This event has probability $(1+o(1))/q$. Its exact native equality $u+\alpha^m V=0$ costs at most $e^{-(1-o(1))B}=o(1/q)$. Thus the gcd contains $q>e^{tB}$ with probability at least $e^{-(t+o(1))B}$. [Uniform pointwise cutoff and native atom bound](../../solved-conjectures/research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums) · [Enough compatible dyadic primes](when-one-pair-of-binary-words-separates-two-prime-cycles.md#bounds-for-the-smallest-prime-with-the-same-word-partition)

There is a deterministic counting consequence for attempts to combine witnesses deliberately. From (3) and $L\le B$,
```math
              \ln\mathbb E_{\rm fair}e^{\kappa L}
                        \le E_m+\ln(2+B).
```
For any sampling law $\mathcal L$ on the $m$ appended bits conditional on any history determining the first block, the entropy variational inequality therefore gives
```math
           \kappa\,\mathbb E_{\mathcal L} L
                \le m\ln2-\mathcal H(\mathcal L)+E_m+\ln(2+B).            \tag{5}
```
All entropies use natural logarithms. The inequality follows by comparing $\mathcal L$ with the probability proportional to $2^{-m}e^{\kappa L}$ and using nonnegativity of relative entropy. It includes uniform sampling in an arbitrary deliberately selected family of extensions. In particular forcing $L\ge tB$ on every extension allows at most $2^m\exp[-\kappa tB+o(B)]$ possible appended binary words.

Suppose a word is constructed by successive doublings, each time adjoining a fresh block of the current length, while its bits may be correlated with the entire past. If the first block has length at least $n^\epsilon$ for fixed $\epsilon>0$ and the full width is $n$, the estimates $E_m=o(mH)$ hold uniformly at all joins for selected $d\le\sqrt{\lceil\ln n\rceil}$. Set the retained weight to zero wherever the first endpoint is zero. Sum the conditional inequalities (5). The chain rule bounds the sum of the entropy deficits of the appended blocks, including any dependence on earlier bits, by the total deficit $n\ln2-\mathcal H(\text{word})$ when the history is the previous bits and the pins are prescribed functions of those bits. It follows that
```math
    \kappa\,\mathbb E\!\sum_{\rm joins}L
              \le n\ln2-\mathcal H(\text{word})+o(nH).                  \tag{6}
```
This charges every inherited factor again at each stage where it is reused. A fixed first word is also allowed, with its unused entropy counted in the displayed upper bound. This estimate concerns inheritance under addition. Macroscopic primes arising freshly at later joins are a separate contribution.

## The cost at a typical first word is the next subset sum above the target

Now let $U$ be sampled from its fair word law. The cost of retaining an amount $tB$ is more specific than the upper exponent in (3). Assume $H\to0$, $d\ln(2d)=o(\ln m)$ and fix $0<t<1$. Fixed native pins, including two zero pins, are allowed. Let
```math
     P_t(u)=\Pr_V\{u+\alpha^mV\ne0,             \ln\gcd(|Nu|,|N(u+\alpha^mV)|)\ge tB\}
```
at $u\ne0$ and set $P_t(0)=0$. Let $X_1\ge X_2\ge\cdots$ have the Poisson–Dirichlet law with parameter one. Form the compact set $C_X$ of all subset sums of these parts, including sums of infinite sublists. Then
```math
              -B^{-1}\ln P_t(U)\ \xrightarrow{\rm law}                 D_t=\min(C_X\cap[t,1]),\qquad t\lt D_t<1\quad\text{a.s.}   \tag{7}
```
Zero conditional probability gives $+\infty$ in the random variable on the left. This value has probability tending to zero. In particular at a typical first word the retention exponent rounds the target *upward* to an attainable sum of its prime factors' log sizes. On the event $X_1>1/2$, of probability $\ln2$, $D_{1/2}=X_1$.

For the upper bound on the probability, put $`C_U=\{\ln j/B:j\mid |Nu|\}`$ at nonzero $u$. Its distance in the Hausdorff metric to the subset-sum set formed from the logs of distinct good degree-one rational primes dividing $U$ at a root is at most their missing log mass in $|Nu|$, divided by $B$: factor the remaining integer and split a divisor between the two parts. This bound tends to zero in probability. Indeed the ranked prime mass divided by $B$ has the full Poisson–Dirichlet limit in $\ell^1$ at every fixed native pin, while the total integer mass is at most one. The subset-sum map from summable nonnegative sequences to compact subsets of the line is $1$-Lipschitz from $\ell^1$ to Hausdorff distance, by using the same subset of indices. Thus $C_U$ converges in law to $C_X$. Whenever the desired retained weight exists, $L/B$ is at least the first element of $C_U$ at or above $t$. Applying (3) at that rounded level bounds $-B^{-1}\ln P_t(U)$ from below by $\kappa$ times that level minus $o(1)$; if the divisor does not exist the conditional probability is zero. [Every-pin prime-factor limit](which-large-primes-divide-one-positive-binary-word.md#prime-counts-for-a-prescribed-endpoint)

The set $C_X$ has Lebesgue measure zero almost surely. Use the uniform stick-breaking representation of Poisson–Dirichlet parts before sorting. After $k$ sticks the remaining mass $R_k$ is a product of $k$ independent uniform variables, so $k^{-1}\ln R_k\to-1$ almost surely. The $2^k$ subset sums of the first sticks, each followed by an interval of length $R_k$, cover the whole set. Moreover every individual fixed $t\in(0,1)$ misses $C_X$ almost surely: splitting off the independent first stick $v$, one has $C_X=(1-v)C'\cup(v+(1-v)C')$, with $C'$ an independent null set of the same law. The inverse images under the strictly monotone maps $v\mapsto t/(1-v)$ and $v\mapsto(t-v)/(1-v)$ of this null set have measure zero (on compact subintervals of $[0,1)$ their inverse derivatives are bounded). Also $D_t<1$ since proper finite partial sums tend to one. Consequently the map taking the first point at or above $t$ is continuous at the limiting compact set, and its value strictly exceeds $t$. [Poisson–Dirichlet and stick breaking](https://arxiv.org/abs/1401.1555)

For the reverse probability bound, uniformly with probability $1-o(1)$ over the first word the following holds for any fixed $\epsilon>0$. Every tuple of distinct good degree-one prime ideals dividing $U$, with log norms at least $\epsilon B$ and total log norm at most $(1-\epsilon)B$, has product $I$ for which the independent second word's probability of vanishing modulo $I$ is at least $1/(2NI)$. Indeed let $e_I$ be the maximum relative pointwise error of the fair word mod $I$. Its value is unchanged by the fixed native pin. The reciprocal-weighted sum of $e_I$ over the admissible tuples is $o(1)$ by the composite-conductor estimate, after covering the allowed exponent tuples by finitely many boxes inside $\sum b_i<1$. Tuple size is bounded by $1/\epsilon$. For tuples with $e_I>1/2$, the probability of dividing $U$ is at most $(1+e_I)/NI$, whose sum is $o(1)$ over that subfamily. At any of the retained tuples the probability of exact native equality $u+\alpha^mV=0$ costs at most $\exp[-(1-o(1))B]=o(1/NI)$. [Composite-conductor relative error, (3)](which-large-primes-divide-one-positive-binary-word.md#prime-counts-for-a-prescribed-endpoint)

Approximate a representation of $D_t$ by a finite sum of its positive parts. As $D_t>t$ and $D_t<1$, this gives a finite sublist with sum in $(t,1)$ arbitrarily close to $D_t$. To make the approximation probabilistic, truncate the ranked prime list at a fixed $k$ and discard parts below $\epsilon$, and require the chosen sum to lie in $(t+\epsilon,1-\epsilon)$. As $k\to\infty$ and $\epsilon\downarrow0$ the probability that such a sum lies within any fixed margin of $D_t$ tends to one, by the preceding finite approximation. Convergence of the ranked list transfers these strict finite inequalities. At a repeated rational prime use just one degree-one divisor as in that list. For each resulting tuple, divisibility of $V$ by its product forces the same rational primes to divide $W$, giving $P_t(u)\ge (1/2-o(1))/NI$. The lower and upper bounds can be compared jointly since they are functions, up to errors tending to zero in probability, of the same ranked list and its neglected mass. First take the arbitrary fixed margin small and then remove the truncation. This proves (7).

A concrete tail follows from the shape of a subset-sum gap. If $X_1\le1/2$, either there is a part in $[1/3,1/2]$, or partial sums of parts $<1/3$ first cross $1/3$ at a value in $[1/3,2/3]$. In both cases either that sum or its complement lies in $[1/2,2/3]$. Hence for every $v\in[2/3,1)$,
```math
                           \Pr(D_{1/2}>v)=-\ln v.                        \tag{8}
```
Indeed above this threshold precisely the largest part can create the gap, and the Poisson–Dirichlet upper tail of that part equals $-\ln v$ there.

Averaging the probability itself has a different limit. Under the same hypotheses, for any fixed pins,
```math
                  B^{-1}\ln\Pr_{U,V}(U\ne0,W\ne0,L\ge tB)\to -t .       \tag{9}
```
In the dyad used for (4) there are $\exp[(t-o(1))B]$ good rational primes. Select one good degree-one root at each of them. Both $U$ and $V$ have probability $(1+o(1))/q$ of vanishing at the specified root, by pointwise mixing, independently. The events $U=0$ or $W=0$ together cost $O(q^{-1}\exp[-(1-o(1))B])$ per marked prime within this joint event: use independence for $U=0$ and condition on $U$ for $W=0$. Distinct hits on a nonzero $U$ can occur at most $B/\ln q=O_t(1)$ times. Summation gives the required lower bound, and (3) gives the upper bound. The result describes reusing an existing block's prime factors. Its scale remains $B\sim mH$.

## A sequence of fresh primes that are kept at every later join

Let $r\ge1$ be fixed and take $r+1$ successive independent fair blocks, all of width $m$. Put $S_j$ for the native sum at the first $j+1$ blocks in their original positions. Fix positive numbers $h_0,\ldots,h_r$ with $A_r<1$, where $A_j=h_0+\cdots+h_j$. Put $T=mH$, $Y_i=e^{h_i T}$. Along a selected family with $H\to0$, consider the following finite event. All $S_j$ are nonzero. There are distinct rational primes $Y_i<q_i\le2Y_i$ and roots $y_i$ of $P$ there, one for each index, such that $S_j(y_i)=0\bmod q_i$ **for every $j\ge i$**. Require exact primary transfer through the full width $(r+1)m$ if the nonzero tests are made in a primary cycle. Then
```math
     \ln\Pr(\text{the entire sequence of prime readings survives})
             =-T\sum_{j=0}^{r-1} A_j+o(T).                              \tag{10}
```
In particular for equal $h_i=h<1/(r+1)$, the log probability is $-h(1+2+\cdots+r)mH+o(mH)$. Prime choices may depend on the realized blocks. When $S_{i-1}$ already vanishes at a product of chosen marked ideals of norm greater than $e^B$, no nonzero native block of the next width $m$ can keep all those readings, since it would have to vanish at that same ideal product. The shifting power of $\alpha$ is a unit.

For (10) fix a candidate tuple of marked primes and write $I_j$ for the product of the first $j+1$ marked ideals. On the given history, the new block must reach a prescribed residue modulo $I_j$, since $S_j$ is required to vanish there. Its native prefix estimate used in (3) gives conditional probability at most $\exp[-(1-o(1))A_j T]$ uniformly: $\ln NI_j=A_jT+O_r(1)<B$. The total number of candidate tuples is at most $\exp[A_rT+o(T)]$ from the dyads and at most $d$ choices of each root. Multiplying the conditional bounds and summing gives the upper bound in (10).

For the lower bound choose one root per compatible prime and form all distinct tuples from the respective dyads. Each dyad contains $\exp[(h_i-o(1))T]$ compatible rational primes by the degree-one prime estimate, and at most $r$ previously used primes must be excluded at each choice. Thus the total reciprocal product weight of the tuples is $\exp[-o(T)]$ or greater. For all but $\exp[-cT+o(T)]$ of this reciprocal weight, the fair width-$`m`$ law is within relative error $1/2$ of uniform on **every** target modulo $I_r$. Indeed on primitive conductors formed by any nonempty subset of the tuple, the reciprocal-weighted absolute Fourier error is exponentially small by the high-moment sieve. Each subset has norms in $O_r(1)$ dyads with exponents in a compact subinterval of $(0,1)$. Complete the tuples by the unused indices; their total reciprocal prime weight is at most $\exp[o(T)]$ by the elementary count of at most $d$ marked roots per prime. Fourier inversion over the nontrivial conductors gives the claimed total error and Markov gives the discard. This argument only needs the primitive sieve and the dyadic lower count, so $d\le\ln m$ suffices here. Projecting the resulting pointwise bound gives it on every $I_j$. There are therefore at least $\exp[A_rT-o(T)]$ such good tuples. [Composite-conductor sieve](which-large-primes-divide-one-positive-binary-word.md#a-large-sieve-over-products-of-secondary-primes) · [Dyadic degree-one count](when-one-pair-of-binary-words-separates-two-prime-cycles.md#bounds-for-the-smallest-prime-with-the-same-word-partition)

At each step of a good tuple the new block has probability at least $1/(2NI_j)$ to reach the required target. The chance of the exact native sum $S_j=0$ conditional on the history is at most $\exp[-(1-o(1))T]=o(1/NI_j)$. Multiplying the successive lower bounds gives $\exp[-T\sum_{j=0}^r A_j-o(T)]$ for each good tuple. The number of admissible tuples for a single realized sequence with nonzero prefixes is bounded in terms of $r,h_0,\ldots,h_r$ when one root per prime is used: $\ln|NS_j|\le (j+1)mH+d\ln((j+1)m)$ bounds the number of its rational prime divisors in the $`j`$th dyad by $O_{r,h_j}(1)$. Dividing by this multiplicity and summing over good tuples gives (10). If every appended block is itself also required to be nonzero, its additional excluded atom at each step is again negligible. This shows the exponent is attainable by actual new binary blocks.

## Keeping a first prime while gaining a prime larger than either block norm

With two independently pinned blocks as above, keep $T=mH$, assume $H\to0$, and fix exponents $b,h$ such that
```math
                    b>0,\qquad 1\lt h<2-2b .
```
There is a simultaneous event of exact exponential size
```math
       \Pr\left(\begin{gathered}
         U,V,W\ne0,\quad q_0\in(e^{bT},2e^{bT}],\quad
                         q_1\in(e^{hT},2e^{hT}]
         \\ U(y_0)=V(y_0)=W(y_0)=0\bmod q_0,\quad W(y_1)=0\bmod q_1
       \end{gathered}\right)=\exp[-bT+o(T)].                            \tag{11}
```
The event quantifies existentially over the two compatible rational primes and roots $y_i$ of the source polynomial there. Since $h>1$ and $B=(1+o(1))T$, a nonzero first or second block cannot vanish at any root over $q_1$. Thus the joined word acquires a genuinely new prime larger than either block could have supplied. The powers $T$ depend on the source through $H$.

Choose one good root at every compatible prime in the first dyad where both width-$`m`$ block laws are within relative error $1/2$ of uniform at every residue. As in (10) this gives $\exp[bT-o(T)]$ primes. Fix any such marked $q_0$, and call its two vanishing constraints $F$. Independence gives $\Pr(F)\asymp q_0^{-2}$. For every additive character of the pair of block readings modulo $q_0$, twist the full width-$`2m`$ word by its phase. The twist factors over bits, including within each strip in the high-moment sieve. Each twisted strip convolution is dominated in absolute value at every native point by its untwisted convolution. Thus each twist satisfies the same reciprocal-weighted primitive Fourier bound on the $q_1$ dyad as an ordinary width-$`2m`$ word. With $Y=e^{hT}$ this bound is $e^{o(T)}(Y^{-1}+Y e^{-2T})$. Fourier inversion of the indicators in $F$ averages it over all the twists. Dividing by $\Pr(F)$ bounds the corresponding sum for the conditional word law by
```math
              \exp\{-[\min(h,2-h)-2b]T+o(T)\}.
```
Here $2b<2-h<h$ ensures strict decay. The estimate is uniform over the selected $q_0$. The bound also holds for arbitrary fixed pins since they only translate the phase or targeted residue. [Strip high-moment estimate and twists by additive observations](which-large-primes-divide-one-positive-binary-word.md#a-large-sieve-over-products-of-secondary-primes)

Choose a single degree-one root at each compatible prime in the second dyad. Its total reciprocal weight is at least $\exp[-o(T)]$ by their dyadic count. The conditional Fourier bound gives
$\sum_{q_1}\Pr(W(y_1)=0\mid F)\ge\exp[-o(T)]$.
For the native equality, $\Pr(W=0\mid F)\le\exp[-(2-2b)T+o(T)]$ by the full-width native atom estimate. Removing this atom from every $q_1$ reading costs at most $\exp[-(2-2b-h)T+o(T)]$ in the sum. The nonzero $W$ has at most $O_h(1)$ rational prime divisors in the dyad, by its norm bound. We obtain conditional probability at least $\exp[-o(T)]$ that $W\ne0$ and some $q_1$ works. For each individual block the conditional chance of native zero is at most $\exp[-(1-b)T+o(T)]$, using independence and the single-block atom bound. Both nonzero requirements can therefore be imposed in this last probability.

Multiplying by $\Pr(F)$ and summing over the good $q_0$ yields the desired lower exponent. A realized nonzero $U$ accounts for at most $O_b(1)$ such first primes. For the upper bound use (3) at the first word, since the gcd includes $q_0>e^{bT}$. This proves (11). The nonzero joined norm is a multiple of $q_0q_1$, so it necessarily satisfies $b+h\le2+o(1)$; the range $2-2b\le h\le2-b$ is left open by this argument.
