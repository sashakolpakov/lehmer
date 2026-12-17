# Signed returns on the shifts of one prescribed binary recurrence

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$. Write $Y$ for the number of distinct ordinary binary subset sums of $1,x,\ldots,x^{n-1}$. Let $b$ be the maximum size of a subset of these positions on which all binary sums are distinct. All pointwise results below hold without an order hypothesis.

Choose **any** binary linear subspace $C\subseteq\mathbb F_2^n$ of dimension $m\ge1$. Pick a uniform nonzero mask in $C$, give each of its occupied sites an independent uniform sign, and write $D_C(t)$ for the probability that the resulting signed sum of the original powers is $t\in\mathbb F_p$. Put $q=2^m$ and $r=\lceil bm/(2n-1)\rceil$. Then
~~~math
 \frac{q/Y-1}{q-1}\le D_C(0)\le\max_t D_C(t)
                  \le \frac{q}{q-1}(3/4)^r.                            \tag{1}
~~~
In particular the single finite return bound gives
~~~math
                 Y\ge\frac{q}{1+(q-1)D_C(0)}.                           \tag{2}
~~~
Excluding every signing with sum zero on that family implies $Y\ge2^m$. The input family can include dense masks and can be selected after seeing the prime and the multiplier.

A concrete choice uses the consecutive length-$n$ windows of **one prescribed periodic binary sequence** with a primitive feedback polynomial of degree $m$. Its period is $2^m-1$. These are exactly the nonzero masks of one $m$-dimensional subspace. For $m\ge\delta n$ with any fixed $\delta>0$, an exponential upper bound on the chance of a zero signing in this family is equivalent to positive exponential growth of the ordinary support. This equivalence is uniform in the choice of the feedback polynomial. It suffices to use one such sequence per width.

For some multipliers the criterion can be verified by excluding signed zero sums only on the approximately half-full windows of the recurrence. At every prime, and every exact multiplicative order above $p^{1/2+\epsilon}$, all but a power-saving fraction of its generators simultaneously pass this test for **all** primitive recurrences of an appropriate positive linear degree. Bounds and the remaining high-order exceptions are given below. An earlier result prescribed the value of a quadratic autocorrelation of the mask in one collision. The subspace test here prescribes an entire recurrence, allows any feedback polynomial and estimates the probabilities of the signed sums. [Autocorrelation test for a largest fiber](../2026-12-15/prescribing-autocorrelations-of-individual-binary-collisions.md)

## What every mask subspace forces

Let $W(u)=\sum_i u_i x^i$ and take $U$ uniform on the whole binary cube. First take $H$ uniform on $C$, including zero. Conditional on the coset $U+C$, the words $U$ and $U+H$ are two independent uniform words in the same coset. Their endpoint laws coincide and have support at most $Y$. Thus the probability of equal endpoints is at least $1/Y$ by Cauchy–Schwarz. Conditional on $H$, their difference $W(U+H)-W(U)$ has independent fair signs precisely where $H$ is nonzero. Removing the $1/q$ probability of the identically zero mask proves the lower bound in (1).

Take $m$ pivot sites $I$ on which projection maps $C$ bijectively onto $\mathbb F_2^m$. A largest dissociated set of positions has size $b$. Translate it by each offset in $1-n,\ldots,n-1$, retaining just the sites in the word. Each remaining subset is dissociated, since a common exponent translation scales all sums by a nonzero scalar. Every element of $I$ occurs exactly $b$ times among the translates. Some translate therefore contains at least $r$ sites of $I$. On those $r$ sites the mask bits are independent fair bits before deletion of the zero mask. If $J$ of them are occupied, conditioning on the other signs bounds every atom by $2^{-J}$, since changing a sign is a binary choice with difference $2x^i$, and $p$ is odd. Averaging gives $(3/4)^r$. Conditioning on the nonzero masks proves (1).

The inequalities $2^b\le Y\le\sum_{j\le b}\binom nj$ convert this into the asserted equivalence. For the upper bound choose the lexicographically first word at each endpoint. Any set of sites on which these representatives realize all binary patterns is dissociated. Otherwise a representative containing the later of two colliding patterns could exchange it for the earlier one. Apply the Sauer–Shelah bound to the representatives. Thus $Y\ge e^{cn}$ forces $b\ge c' n$ with $c'>0$ depending only on $c$, and (1) gives exponential decay at every target. Conversely (2) gives $\ln Y\ge\min(m\ln2,-\ln D_C(0))-\ln2$, using the convention $-\ln0=+\infty$. [Shattering and translated dissociated sets](../../research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

## An arbitrary prescribed primitive polynomial

Let $\beta$ be a primitive element of $\mathbb F_q$ and form
~~~math
  h_a(j)=\operatorname{Tr}_{\mathbb F_q/\mathbb F_2}(a\beta^j),
       \qquad 0\le j<n,\quad a\in\mathbb F_q.
~~~
These masks form an $m$-dimensional binary subspace. Indeed the first $m$ powers of $\beta$ form a basis and the field trace pairing is nondegenerate. Every $a\ne0$ equals $\beta^s$, so $h_a$ is a length-$n$ window of the single sequence $\operatorname{Tr}(\beta^j)$. Distinct shifts modulo $q-1$ give different windows. The minimal polynomial of $\beta$ furnishes their common linear recurrence. If $n\ge2m$, every nonzero window has this precise minimal recurrence degree. A recurrence $F$ of degree $s<m$ would give $\operatorname{Tr}(aF(\beta)\beta^j)=0$ for $0\le j<n-s$, including $m$ consecutive tests. Nondegeneracy would imply $aF(\beta)=0$, impossible. The same subspace result works for any irreducible feedback polynomial of degree $m$, with all nonzero seeds in place of shifts when its roots have smaller order.

For an explicit count suppose that the recurrence is used on the first $km$ positions, where $k\ge2$ is an integer and $km\le n$, and extend the masks by zero in the remaining positions. Formulae (1) and (2) still use the full $Y$ and $b$. For each consecutive block of $m$ positions the map $a\mapsto h_a|_{\rm block}$ is again bijective, since multiplying $a$ by a power of $\beta$ is invertible. Fix $0<\eta<1/2$ and call a window moderate if its weight lies between $(1/2-\eta)km$ and $(1/2+\eta)km$. At most a fraction
~~~math
      \epsilon_{k,m,\eta}=2k\frac q{q-1}e^{-2\eta^2m}                  \tag{3}
~~~
of nonzero seeds have nonmoderate windows. For a uniform seed including zero, each block weight is binomial $(m,1/2)$. If the total weight leaves the displayed interval then at least one block leaves its corresponding interval. The union bound and Hoeffding's inequality prove (3) without independence across blocks.

If no moderate window admits a zero signing, then $D_C(0)\le\epsilon_{k,m,\eta}$. Inserting this in (2) gives the explicit positive lower bound
~~~math
       Y\ge\frac{2^m}{1+2k\,2^m e^{-2\eta^2m}}
         \ge\frac{e^{2\eta^2m}}{1+2k}.                                 \tag{4}
~~~
More generally, the fraction of all nonzero windows that are both moderate and admit a zero signing is at least $(q/Y-1)/(q-1)-\epsilon_{k,m,\eta}$. Thus when $m\asymp n$ and $\ln Y=o(n)$, each prescribed recurrence has at least $(1-o(1))q/Y$ different moderate windows admitting actual signed returns. Signs are unrestricted in this existence conclusion.

## At each prime and each large exact order

For all irreducible feedback polynomials of a given degree $m$ together, the total number of moderate masks is at most $2^{2m}$. Indeed there are at most $2^m$ monic candidates and at most $2^m$ masks per recurrence. For each moderate mask there are at most $2^{(1/2+\eta)km}$ signings. They are nonzero polynomials of degree below $km$. Over $\mathbb F_p$ each has fewer than $km$ roots. Consequently at most
~~~math
                   km\,2^{2m+(1/2+\eta)km}                             \tag{5}
~~~
multipliers can fail the no-signing test at even one of the specified recurrences. For one fixed recurrence replace $2m$ in the exponent by $m$. Every other multiplier satisfies (4) and, by shattering, has a proportional dissociated subsequence whenever $k$ is fixed and $m\asymp n$. This proves a full-word certificate using only signs on recurrence windows. Simple short-prefix root counts already give exponential growth for most multipliers, and (5) additionally excludes every one of these moderate full-length patterns.

For example at every exact order $R\mid(p-1)$ with $R\ge p^{1/2+\delta}$, $0<\delta<1/2$ fixed, choose $\eta=\delta/4$, $k\ge8/\delta$ fixed and $m=\lfloor n/k\rfloor$. The logarithm of (5) is at most $(1/2+\delta/2+o(1))\log p$. There are $\varphi(R)\ge R^{1-o(1)}$ generators, by the elementary product formula (if $s$ distinct primes divide $R$, then $R/\varphi(R)\le s+1\le1+\log_2 R$). Hence at least a $1-p^{-\delta/2+o(1)}$ fraction of the generators have no moderate returns for any of these recurrences, simultaneously at every such order. All but $k-1$ original positions were retained.

The pointwise estimate (2) still applies to each exceptional multiplier. Whether every eligible multiplier at the required primes has an exponential upper bound for the signed return on even one prescribed recurrence of positive linear degree remains open.

## Finitely many prescribed recurrences approximate every ordinary difference probability

Let $C_0(t)=\Pr(W(U)-W(U')=t)$ for independent uniform binary words. Here the subscript zero labels the ordinary difference law. For a primitive degree-$m$ polynomial $P$ use $D_P(t)$ for the one-sequence law above on all $n$ positions. Fix $0<\delta\le1$, $0<\alpha<1$, and any odd integer $L>4/((1-\alpha)\delta)$. Whenever $\delta n\le m\le n$ and $n$ is sufficiently large, one can prescribe $L$ primitive feedback polynomials $P_1,\ldots,P_L$ before the prime or the multiplier is chosen. Then **simultaneously** for every prime of width $n$, every multiplier and every $t\in\mathbb F_p$,
~~~math
 \left|\operatorname{median}_{1\le i\le L}D_{P_i}(t)-C_0(t)\right|
                  \le 2^{-\alpha m}.                                    \tag{6}
~~~
The list may depend on $n,m$. Each experiment ranges over the cyclic shifts of its one fixed recurrence. Computing the probabilities still entails averaging the signs on the occupied sites.

To prove (6), regard masks as elements of the group $A=\mathbb F_2^n$. Identify a Walsh frequency $v$ with $V(T)=\sum_{j<n}v_jT^j\in\mathbb F_2[T]$. The Fourier coefficient of the probability law of a nonzero trace mask is exactly
~~~math
                 \frac{q\mathbf1_{P\mid V}-1}{q-1}.                    \tag{7}
~~~
Indeed $v\cdot h_a=\operatorname{Tr}(a V(\beta))$. For $V(\beta)\ne0$ the sum of this character over all nonzero $a$ is $-1$. Formula (7) does not depend on the root of $P$ used for the recurrence.

With normalized Walsh transforms, put $f_z(u)=\mathbf1_{W(u)=z}$ and
~~~math
 S_P=\sum_z\sum_{v\ne0:P\mid V}|\widehat f_z(v)|^2.
~~~
By Parseval, the sum of all nonconstant spectral energy over the $f_z$ is $1-C_0(0)$. Each nonzero polynomial $V$ has at most $\lfloor(n-1)/m\rfloor$ distinct degree-$m$ irreducible factors. Consequently
~~~math
 \sum_{\deg P=m\ {\rm irreducible}} S_P
          \le\lfloor(n-1)/m\rfloor(1-C_0(0)),\qquad
 \max_t |D_P(t)-C_0(t)|\le\frac{q S_P+1}{q-1}.                        \tag{8}
~~~
For the second inequality, let $S_{P,t}$ be the same nonconstant sum with each square replaced by $\widehat f_z(v)\widehat f_{z+t}(v)$. Cauchy–Schwarz gives $|S_{P,t}|\le S_P$ at every target. The constant Fourier mode contributes $C_0(t)$ to the convolution with a uniform mask from the entire trace subspace. Removing the zero mask then gives $D_P(t)=[q(C_0(t)+S_{P,t})-\mathbf1_{t=0}]/(q-1)$. This proves (8), including simultaneous control over all targets.

At one input, at most $O((n/m)2^{\alpha m})$ primitive recurrences have error larger than $2^{-\alpha m}$ at even one target, by (8). The total number of primitive degree-$m$ polynomials is $\varphi(q-1)/m$, since their roots are exactly the primitive elements, in Frobenius orbits of size $m$. The elementary totient bound used above gives $\varphi(q-1)\gg q/m$, so the fraction of bad choices is at most $O(nm\,2^{-(1-\alpha)m})$. Choose $L$ independent uniform primitive polynomials. The probability that at least half of them fail at any fixed input is at most $2^L$ times that fraction to the power $L/2$. There are at most $2^{2n}$ possible prime–multiplier pairs of width $n$. The choice of $L$ makes the resulting total probability less than one for all sufficiently large $n$. Thus a single list works throughout the width. The estimate approximates the collision probability up to an exponentially small additive error, and does not itself bound that probability from above.

## One choice for all eligible prime multipliers

For every fixed $0<\delta\le1$ there is a $c_\delta>0$ such that for all sufficiently large $n$ and $\delta n\le m\le n$, a **single** primitive degree-$m$ feedback polynomial $P_{n,m}$ satisfies
~~~math
        \max_{t\in\mathbb F_p}|D_{P_{n,m}}(t)-C_0(t)|
                    \le e^{-c_\delta m}                                 \tag{9}
~~~
for every width-$n$ prime and every $x$ of order at least $n$. Here the feedback can be chosen by a finite minimization depending on the width and two fixed rate parameters. This conclusion about one sequence uses the known inverse estimate for slow geometric progressions as well as the elementary formula (7).

Specifically, for sufficiently small fixed $s>0$, a common catalogue of at most $\exp(\kappa(s)n)$ irreducible integer polynomials covers every such mark with $\ln Y\le sn$. It supplies a polynomial $Q$ at which the native partition of all binary words by their value at a complex root refines the modular partition at the mark. Each modular fiber merges at most $\exp(\eta(s)n)$ native classes of this partition. One may take $\kappa(s),\eta(s)\to0$ as $s\downarrow0$. The catalogue bounds and the maximum number merged are both needed here. [All-prime catalogue, (3), and fiber bound before (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

For each catalogue entry use its native partition in the definition of $S_P$, and denote the result by $S_P^Q$. The first estimate in (8) applies to any partition, also to the native ones. Choose a primitive $P$ minimizing $\sum_Q S_P^Q$, breaking ties lexicographically. Averaging over all primitive feedback polynomials gives
~~~math
         \sum_Q S_P^Q \ll nm\,e^{\kappa(s)n}\,2^{-m}.
~~~
The empty catalogue permits any primitive $P$. On a modular fiber the indicator is a sum of the indicators of its constituent native classes. Cauchy–Schwarz on their Walsh coefficients gives $S_P\le e^{\eta(s)n}S_P^Q$ for the corresponding catalogue entry. Choose $s$ small enough that $\kappa(s)+\eta(s)<\delta(\log2)/4$. Now (8) gives error $O(2^{-m/2})$ uniformly on these slow marks for large $n$.

On the other marks, $Y>e^{sn}$ implies $b\ge c_s n$ by shattering. For the ordinary difference law reveal one whole word and all bits of the other outside a dissociated set to obtain $\max_t C_0(t)\le 2^{-b}$. For the restricted law (1) gives $\max_tD_P(t)\le e^{-c_s' m}$ for large $n$ and a fixed $c_s'>0$. These bounds prove (9) with the same feedback. The finite minimization constructs an observable that reads the ordinary difference law to exponential accuracy. Establishing uniform decay of its zero value would still require an arithmetic bound on the signed returns.
