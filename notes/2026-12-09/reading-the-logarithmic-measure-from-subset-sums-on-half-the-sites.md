# Reading the logarithmic measure from subset sums on half the sites

Let \(1<\beta<2\) be a Salem or Pisot number. Write \(H=\ln\beta\), \(d=[\mathbb Q(\beta):\mathbb Q]\), and let \(u\) count the conjugates on the unit circle. Write \(S_J\) for the distinct sums of subsets of \(\{\beta^i:i\in J\}\), with the exponents treated as labels. We give a list of masks, each of size exactly \(\lfloor n/2\rfloor\), determined entirely by the word length \(n\). A sum of logarithmic cardinality ratios over these masks recovers \(H\) with an error of order \(O_\beta((\ln n)^2/n)\). A single mask in the list gives ordinary doubling with exponent at least an absolute constant times \(H\). Both conclusions hold in the prime field at every sufficiently large reduction of the fixed source.

## The masks and their measured rates

Put \(L=\lfloor n/4\rfloor\). For each positive integer stride \(s\), put \(m=\lceil L/s\rceil\) and retain the \(m\) positions \(n-L,n-L+s,\ldots<n\). Also retain the initial \(k=\lfloor n/2\rfloor-m\) consecutive positions. Call their union \(J_s\). For \(q=2,3,4\) let \(Y_q(J)=|(q-1)S_J|\), with \(q-1\) summands and digits \(0,\ldots,q-1\). Uniformly in \(1\le s\le L\),

\[
 \ln Y_q(J_s)=kH+L\min\{H,(\ln q)/s\}+O_\beta(\ln(2n)).                  \tag{1}
\]

Here and below \(n\) is sufficiently large in terms of the fixed source. There are at least \(n/4-O(1)\) unused sites between the two parts. To see why their endpoint sets multiply, let a purported collision have a nonzero difference \(W(\beta)\) on the last part after dividing by its starting power \(\beta^{n-L}\). Its value at the expanding real place has absolute value at most \(3\beta^{-(n-L-k)}/(\beta-1)\) by the earlier digits. At a contracting conjugate \(z\) it is at most \(3/(1-|z|)\), and at a unit-circle conjugate it is at most \(3n\). The product is less than one at large \(n\), whereas the absolute norm of any nonzero algebraic integer is at least one. Thus a collision fixes both endpoints separately. [Separation estimates for consecutive blocks](how-much-spacing-separates-actual-consecutive-binary-blocks.md)

For completeness, consider the \(m\) powers of \(b=\beta^s\) with digits \(0,\ldots,q-1\). If \(b\ge q\), the leading differing digit dominates the entire finite lower tail, giving exactly \(q^m\) endpoints. If \(b\le q\), start from the single point zero and adjoin \(q\) translated copies at each step. The points in the resulting interval have consecutive gaps at most one. Indeed the candidate gap between two successive translated hulls at step \(i\) is at most

\[
 b^i-(q-1)(b^i-1)/(b-1)\le 1.
\]

The endpoints therefore number at least \(1+(q-1)(b^m-1)/(b-1)\). In this second case \(s\le(\ln4)/H\) and is bounded for the fixed source. The expanding coordinate of every sum is \(O_\beta(b^m)\), its contracting coordinates are bounded, and its unit-circle coordinates are \(O(n)\). A box of fixed sufficiently small side lengths in all real and imaginary coordinates contains at most one power-order point, by the norm of a difference. Counting boxes gives at most \(C_\beta b^m(1+n)^u\) endpoints. These arguments apply to the initial block with stride one as well. Since \(s(m-1)<L\le sm\), replacing \(m\min\{sH,\ln q\}\) by \(L\min\{H,(\ln q)/s\}\) costs at most \(\ln q\). This proves (1).

For \(j=1,\ldots,D=\lfloor\log_2 L\rfloor\) take \(s=2^j\). The following finite estimate uses the same number of retained sites in every summand:

\[
 \left|\frac1L\sum_{j=1}^D
 \ln\frac{|3S_{J_{2^j}}|}{|S_{J_{2^j}}|}-H\right|
       \le C_\beta\frac{(\ln(2n))^2}{n}.                                   \tag{2}
\]

In fact \(f(s)=\min\{H,\ln(2)/s\}\) gives \(L[f(s/2)-f(s)]\) for the main term of each summand in (2). The end terms are \(f(1)=H\) and \(Lf(2^D)\le 2\ln 2\). For ordinary doubling choose the least dyadic \(s\ge(\ln3)/H\). The last block admits every ternary word injectively, whereas the first block has doubling ratio at least one. Thus

\[
 \liminf_{n\to\infty}
 \max_{1\le j\le D}\frac1n\ln\frac{|S_{J_{2^j}}+S_{J_{2^j}}|}{|S_{J_{2^j}}|}
 \ \ge\ \frac{\ln(3/2)}{8\ln3}\,H .                                      \tag{3}
\]

The whole list of masks is independent of \(\beta\). The maximizing scale can depend on it. These formulas also hold on replacing \(\beta\) by \(-\beta\), since changing the sign of a binary generator translates its subset-sum set, and likewise for every digit alphabet.

For every marked root \(x\bmod p\) of the minimal polynomial of the fixed \(\beta\), take \(n=\lceil\log_2 p\rceil\). Every nonzero difference of digit words here has nonzero absolute norm at most \((3n)^d\beta^{n-1}\). At all sufficiently large \(p\) this is less than \(p\), and a nonzero difference vanishing at \(x\) would have norm divisible by \(p\). This proves (1)–(3) for the actual modular endpoint counts, simultaneously on every stride. The constants and the threshold for \(p\) depend on the fixed algebraic source.

## The common Abel residue and its source-dependent finite part

At stride \(2^j\) divide the observed logarithm in (2) by \(L\), writing the result as \(G_{n,j}\). Its limit is \(g_j=f(2^{j-1})-f(2^j)\). Put \(a=\ln2\), \(k=\lfloor\log_2(a/H)\rfloor\), and \(b=2^{k+1}H-a\), so \(0<b\le a\). The rescaled count \(2^jg_j\) is zero for \(j\le k\), equals \(b\) at \(k+1\), and equals \(a\) at every later scale. Thus for \(0<r<1\) its Abel sum is

\[
 W_H(r)=\sum_{j\ge1}r^j2^jg_j
       = b r^{k+1}+\frac{a r^{k+2}}{1-r}.
\]

In particular \((1-r)W_H(r)\to\ln2\) for **every** \(H>0\) in this model. The finite part relative to the constant reference sequence is

\[
 D(H)=\lim_{r\uparrow1}\left(\frac{ar}{1-r}-W_H(r)\right)
     =a(k+1)-b
     =\ln(a/H)+O(1).                                                     \tag{9}
\]

The reference-subtracted sum counts the missing contribution at the first \(k\) scales and the deficit \(a-b\) at the next. More precisely, \(0\le D(H)-\ln(a/H)\le2a-1-\ln(2a)<0.06\). Writing \(t=2^kH/a\in(1/2,1]\), the difference is the concave function \(2a(1-t)+\ln t\), zero at both ends. A uniform upper bound for \(D(H)\) on Salem numbers in \((1,2)\) is equivalent to the Salem gap. If such numbers approach one, every fixed rescaled count eventually vanishes while the Abel residue stays equal to \(\ln2\). The onset \(k+1\) would diverge in that case, and at the moving parameter \(r=\exp(-s/k)\) one would have \((1-r)W_H(r)\to a e^{-s}\) for every fixed \(s>0\). For any individual source the unweighted sum \(\sum_jg_j=H\) from (2) converges absolutely.

The finite part can also be measured with one prescribed parameter at each prime. Take \(r_n=1-1/\sqrt{\ln n}\) at large \(n\) and \(D_n=\lfloor\log_2 L\rfloor\). At every sufficiently large reduction of each fixed source,

\[
 \frac{ar_n}{1-r_n}
       -\sum_{j=1}^{D_n}r_n^j2^jG_{n,j}\ \longrightarrow\ D(H).
\]

Indeed (1) gives \(G_{n,j}=g_j+O_\beta(\ln n/n)\) uniformly on these scales. The total error after weighting is \(O_\beta((\ln n)r_n^{D_n})\) by geometric summation at \(2r_n>1\) bounded away from one. The omitted tail is at most \(a r_n^{D_n+1}/(1-r_n)\). Both errors tend to zero. Formula (9) therefore uses finite cyclic counts with an explicit cutoff and does not require an exchange of two uncontrolled limits.

## What a uniformly chosen positive fraction retains

Here is a bound in the other direction for uniformly random masks. For any fixed \(0<\theta<1\), retain each position with probability \(\theta\), independently, to obtain \(J\). For small \(H>0\) put \(t=\lfloor\ln(1/H)/H\rfloor\) and

\[
 q_H=\Pr\!\left(\sum_{h=1}^t B_h e^{-hH}<1\right),
 \qquad B_h\ \text{independent Bernoulli}(\theta).
\]

There is an absolute \(K_H=O(\ln(1/H))\) such that, almost surely as \(n\to\infty\) at each fixed source,

\[
 \liminf\frac{\ln|S_J|}{n}\ge H-K_Hq_H,\qquad
 \limsup\frac1n\ln\frac{|S_J+S_J|}{|S_J|}\le K_Hq_H.                    \tag{4}
\]

The first inequality uses only the positive real base \(\beta=e^H\). For Bernoulli sampling,

\[
 \ln q_H=-\bigl(|\ln(1-\theta)|+o_\theta(1)\bigr)
                      \frac{\ln(1/H)}{H}\qquad (H\downarrow0).           \tag{5}
\]

This describes an upper bound on the doubling exponent if Salem numbers approach one. The existence of such a sequence is open.

To prove (4), in a given finite mask call a position \(j\ge t\) deficient if the sum of the retained powers in \([j-t,j)\) is less than \(\beta^j\). Delete its position regardless of whether it was retained. Let \(B\) be the number of deficient positions and split the remaining interval into at most \(B+1\) consecutive segments. For a segment \([a,b)\) of length greater than \(t\), its retained subset sums have successive gaps at most \(\beta^{a+t}\). The first \(t\) possible powers each have size at most this bound. For every subsequent retained site the preceding \(t\) sites in the segment already span a hull at least as long as the new power. Adding its translate preserves the bound on consecutive gaps. At the final position \(b-1\), the same preceding-window test ensures a total hull of length at least \(\beta^{b-1}\), whether that last position was retained or erased.

On this segment greedily keep subset sums, starting at zero, each strictly more than \(U=\beta^a/(\beta-1)\) above its predecessor. The successive selected gaps are at most \(U+\beta^{a+t}\), and the unselected final remainder is at most \(U\). This gives at least

\[
 \frac{\beta^{b-a}}{\beta((\beta-1)^{-1}+\beta^t)}
\]

choices. Differences between two selected sums exceed the entire binary capacity of all preceding segments, since their positions are below \(a\). Thus the choices multiply. On segments of length at most \(t\) use only zero, at a log cost of at most \(tH\) from the target \(H(b-a)\). The \(B\) individually deleted positions cost \(BH\). In particular, with

\[
 K_H=H+\max\{tH,\ln[\beta((\beta-1)^{-1}+\beta^t)]\},
 \qquad \ln |S_J|\ge nH-K_H(B+1).                                       \tag{6}
\]

At each fixed \(H\), \(B/n\to q_H\) almost surely. Partitioning the tests by position modulo \(t\) gives independence within each class and an exponential tail in \(n\) at every fixed tolerance. In particular the estimates hold with probability tending to one exponentially fast at each fixed tolerance for uniform masks of size \(\lfloor\theta n\rfloor\), by conditioning on this size at probability of order \(n^{-1/2}\). They also hold eventually almost surely along the fixed-size samples at every fixed tolerance. The global bound \(|2S_J|\le C_\beta \beta^n(1+n)^u\) gives the second inequality of (4). Faithfulness at natural-width prime reductions holds as above.

For (5), all \(t\) bits being zero gives \(q_H\ge(1-\theta)^t\). Conversely each retained weight is at least \(e^{-tH}\ge H\); deficiency requires fewer than \(1/H\) successes. This is \(o(t)\). Summing the binomial probabilities through \(o(t)\) gives at most \(\exp(t\ln(1-\theta)+o_\theta(t))\), which proves (5). Equality in (5) is for the finite-window event. The doubling exponent itself may be smaller.

In particular (2)–(3) recover growth of order \(H\) using explicit equally large subsets even in the regime where (4) gives a superexponentially small upper bound for uniform thinning at the same density. A lower bound independent of \(H\) for the required high-order multipliers on a density-one set of primes remains open. [Finite-field quantifiers, Theorem 4](https://arxiv.org/html/1810.13363v2)

## A single prescribed half of the sites for all fixed algebraic units

There is also an explicit sequence of masks \(J(n)\) of size \(\lfloor n/2\rfloor\) with the following property. For every fixed nontorsion algebraic unit \(\alpha\), put \(H=\ln M(\alpha)\), \(h=\min(1,H)\), and evaluate its subset sums on this same mask. With an absolute \(c>0\),

\[
 \frac{c h}{(1+\ln(1/h))^2}
 \ \le\ \liminf_{n\to\infty}\frac1n\ln\frac{|2S_{J(n)}|}{|S_{J(n)}|}
 \ \le\ \limsup_{n\to\infty}\frac1n\ln\frac{|2S_{J(n)}|}{|S_{J(n)}|}
 \ \le\ H.                                                               \tag{7}
\]

This includes units with many expanding complex conjugates. In particular Lehmer's conjecture is equivalent to a uniform positive lower bound on the left-hand observed rate in (7), over all nontorsion algebraic units. The upper bound follows from the usual embedding count \(|2S_{[0,n)}|\le C_\alpha(1+n)^d e^{nH}\). Nonzero algebraic numbers of Mahler measure below two are units. For fixed \(M(\alpha)<2\), (7) also holds as \(p\to\infty\) over marked primes at the natural width. The bound \((2n)^d M(\alpha)^{n-1}<p\) gives faithfulness again.

Here is the mask, using only \(n\). Use \(L=\lfloor n/4\rfloor\), and for sufficiently large \(n\) set \(B=\lfloor(\log_2 n)/4\rfloor\) and \(g=\lceil\sqrt B\rceil\). In the final \(L\) sites reserve consecutive intervals of lengths \(\lfloor L/[j(j+1)]\rfloor\), for \(1\le j\le\lfloor\log_2 B\rfloor\). Their lengths sum to at most \(L\). In interval \(j\) repeatedly perform a complete cycle through the \(m_j=\lfloor 2^{-j}B\rfloor\)-subsets of \([0,B)\) in lexicographic order. For each subset allocate \(g\) empty sites followed by \(B\) sites with that exact pattern. Use only complete cycles, leaving the remaining sites empty. Add enough consecutive sites starting at zero to bring the total to \(\lfloor n/2\rfloor\). This is possible since the patterned part occupies at most the last quarter. Small widths may use the first half.

At every fixed unit, the total support size is the product of the support sizes of the initial block and all the subsequent \(B\)-blocks, for both digit alphabets. Indeed, if two tuples agree in total, take their last differing block endpoint \(W(\alpha)\), normalized to the start of that block. It cannot be the initial block. For \(|z|>1\) at a conjugate, \(|W(z)|\le 2|z|^{-g}/(|z|-1)\) from the earlier digits. For \(|z|<1\), its own block bounds \(|W(z)|\le 2/(1-|z|)\). For \(|z|=1\) the bound is \(2B\). Thus \(1\le |N(W(\alpha))|\le C_\alpha e^{-gH} B^u\), impossible at large \(B\). This bound uses the length of the last differing block and is independent of the number of blocks.

The binary dissociated rank \(b_B(\alpha)\) of \(B\) consecutive powers is at least \(c_0 h B\) at every width, with \(c_0>0\) absolute. For a uniform \(m\)-subset of those sites, the expected log doubling ratio is at least \(c_1m\) whenever \(m\le c_2 b_B\), for absolute positive \(c_1,c_2\). The proof by deletion of disjoint coefficient relations also applies in the additive group of algebraic numbers. [Universal native rank bound](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md) · [Finite-mask expectation, (2)–(4)](how-additive-doubling-in-one-shuffled-power-list-measures-its-dissociated-rank.md)

Choose the first \(j\ge1\) with \(2^{-j}\le \min(c_0c_2,1/2)h\). This fixed \(j\) satisfies \(j\ll 1+\ln(1/h)\) and \(2^{-j}\gg h\). The total log gain in a complete cycle in its interval is exactly the sum of the finite-subset log gains, so the average per \(B\)-block is at least \(c_1m_j\). A full cycle uses at most \((B+g)2^B=o(n)\) sites. Hence the completed cycles occupy \((1+o(1))n/[4j(j+1)]\) physical sites for this fixed \(j\). Every other block has nonnegative log gain and the products above are exact. This gives (7). The order of limits fixes the unit before the width grows. The construction does not establish a uniform threshold on the width or a positive absolute exponent at the finite-field quantifiers.

## A half-size measurement at slow prime multipliers with varying algebraic lifts

There is a second choice of exactly \(\lfloor n/2\rfloor\) sites, \(I(n)\), made before the prime and multiplier are known. Write

\[
 v_n=\left(\frac{\ln\ln n}{\ln n}\right)^3,\qquad A=S_{I(n)}(x).
\]

For every \(\epsilon>0\) there is \(\eta>0\) such that, with at most \(O_\epsilon(X^\epsilon)\) exceptional primes through \(X\), the following holds simultaneously for **all** marks with \(\operatorname{ord}_p(x)\ge n v_n\), \(n=\lceil\log_2 p\rceil\), and \(\ln|S_{[0,n)}(x)|\le\eta n\):

\[
                   \ln\frac{|A+A|}{|A|}\gg\frac{n v_n}{\ln n}.           \tag{8}
\]

The implied constant is absolute. This statement allows the degree and all conjugates to vary with \(p\). The earlier shorter-mask estimate has a stronger rate at its own sampled width. Here the largeness of the mask forces a separate argument to ensure that adding the other sites preserves a gain.

Use \(L=\lfloor n/4\rfloor\). In the final \(L\) sites take the first \(m=\lfloor c L v_n\rfloor\) in an ordering that satisfies the simultaneous shuffled-prefix estimate at length \(L\), for a sufficiently small absolute \(c>0\). At each sufficiently large length such an ordering exists. Complete the mask by the first \(\lfloor n/2\rfloor-m\) consecutive sites. There are at least \(n/4-O(1)\) empty sites between the blocks. This particular sequence of orderings is an existence choice. [Simultaneous shuffle, (6)](how-additive-doubling-in-one-shuffled-power-list-measures-its-dissociated-rank.md)

Here is a short sieve for the signed alphabet that allows growing fields and arbitrary multiplicative orders. At a given width, slow full support forces a binary collision among the first \(t=\lfloor\eta n/\ln2\rfloor+1\) sites since \(2^t>e^{\eta n}\). Strip the initial zero coefficients from the difference. Its nonconstant monic irreducible factors are unit polynomials, one of which vanishes at \(x\). Pool the candidates from all such initial returns. There are at most \(t3^t\), of degrees \(d<t\) and with \(M(P)\le\sqrt t\) by Parseval, Jensen and multiplicativity. A signed word uses digits \(-1,0,1\). The signed support at \(x\) at every prefix has at most \(V=e^{2\eta n}\) members since it is a difference of two binary supports.

For each candidate \(P\), fix a complex root \(\alpha\). Stop at the first native prefix with more than \(V\) signed endpoints, or at \(n\) if there is none. At that prefix there are at most \(3V\) endpoints. From the exceptional primes exclude all divisors of the norms of differences of its distinct endpoints. Each such nonzero norm has log size at most \(d\ln(2n)+n\ln M(P)=O(n\ln(2n))\). A marked slow prime surviving this sieve cannot have a crossing, as more than \(V\) signed endpoints would also remain distinct at \(x\). Thus at width \(n\) every signed endpoint is preserved, and this also preserves the binary and ternary counts on every mask by restriction and translation. At widths up to \(\lceil\log_2 X\rceil\), the number of excluded primes is at most \(\exp(C\eta\log_2 X+O(\ln\ln(3X)))\). Choose \(\eta\) small in terms of \(\epsilon\). [Stopped-prefix norm sieve for binary supports](../../solved-conjectures/research/lehmer-mahler-measure/the-density-of-slow-multipliers-at-orders-near-the-square-root.md#a-catalogue-selected-by-measured-rank)

If \(\alpha\) is nontorsion, Dobrowolski and the bounded-degree case give \(H=\ln M(\alpha)\gg v_n\), uniformly for \(d\le n\). The native rank theorem then gives \(b_L(\alpha)\gg L v_n\). Binary faithfulness gives \(b_L(x)=b_L(\alpha)\). The last \(m\) selected sites therefore have log doubling \(\gg m\) at both marks, by the prescribed shuffle. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

Over \(\alpha\) the two blocks factor for both alphabets if \(gH>d\ln(2e(L+g))\), where \(g\) is their intervening gap. To see the degree dependence without a conjugate-separation constant, evaluate a putative nonzero difference \(W\) on the last block after shifting its initial exponent to zero. At \(|z|=\exp(y)>1\), if \(y\le1/(L+g)\) then \(e^{gy}|W(z)|\le 2eL\) by its own coefficients. For \(y>1/(L+g)\) the earlier block gives \(e^{gy}|W(z)|\le2/(e^y-1)\le2(L+g)\). At every other conjugate \(|W(z)|\le2L\). Take the norm. In particular \(d\le c' n v_n/\ln n\) implies factorization for sufficiently small absolute \(c'>0\), yielding the stronger gain \(\gg n v_n\).

The remaining nontorsion case has \(d\gg n v_n/\ln n\). The same degree bound holds if \(\alpha\) is torsion: the order \(q\) of \(x\) divides the order of \(\alpha\), so \(d\ge\varphi(q)\ge q/(1+\log_2 q)\gg n v_n/\ln n\). The elementary totient inequality follows by bounding the \(i\)-th prime divisor of \(q\) below by \(i+1\) in the product \(q/\varphi(q)\). In both cases the initial interval contains at least \(r=\min(d,\lfloor n/2\rfloor-m)\gg n v_n/\ln n\) rationally independent consecutive powers. For a binary support in a rational vector space containing such a cube as a summand, the discrete Brunn–Minkowski inequality gives \(|2A|/|A|\ge(3/2)^r\). Indeed write the native set \(A=C+T\) with \(C\) the independent cube, use \(|T|\ge |A|/2^r\), and apply \(|A+T+C|^{1/r}\ge |A|^{1/r}+|T|^{1/r}\). This gives (8) by faithfulness. Failure to decode across the physical gap thus incurs a lower bound from the degree itself. The estimate (8) is sublinear in \(n\). [Cube inequality (4)–(5)](../../solved-conjectures/research/lehmer-mahler-measure/bounded-binary-doubling-recovers-every-native-quinary-relation.md#the-degree-cost-of-doubling)

### A common finite rule for (7) and (8)

Both conclusions hold for one and the same computable mask. Put \(U=\lfloor n/8\rfloor\). Use the patterned intervals in the proof of (7) on \(U\) consecutive sites starting at \(\lceil n/2\rceil\), taking \(L=U\) in the allocation of interval lengths. In the final \(U\) sites, choose the subset \(T\) maximizing its **minimum native doubling ratio over all nonzero nontorsion algebraic numbers**, breaking ties lexicographically. Fill from zero to exactly \(\lfloor n/2\rfloor\) retained sites. The initial segment has length at least \(n/4-O(1)\) and the final tail is preceded by at least \(n/4-O(1)\) empty sites.

The optimization on \(T\) is finite. List the primitive irreducible factors, excluding the indeterminate and cyclotomic factors, of every nonzero polynomial of width \(U\) with coefficients of absolute value at most two. At each factor use exact rational remainder arithmetic for the two cardinalities. Include also the value \((3/2)^{|T|}\) for numbers without any such relation, which exist, for example at degrees greater than \(U\). These cases exhaust the possible doubling ratios on any subset of the \(U\) sites.

The optimizing tail has log doubling at least \(c U v_n\) at every nonzero nontorsion algebraic number. Indeed, at length \(U\) a single good shuffled ordering from (6) of the shuffle note also works for every native label. For a given label choose a prime admitting a marked root and preserving every nonzero word difference of coefficient height two at this finite width. There are only finitely many nonzero resultants and leading or constant coefficients to avoid, and infinitely many primes dividing values of its minimal polynomial \(P\). For the latter fact, given a product \(D\) of excluded primes, the integer \(P(a+kD P(a))/P(a)\) is one modulo \(D\) and grows unboundedly for any fixed integer \(a\) with \(P(a)\ne0\). The labeled ranks and gains thus transfer to that prime. Every nontorsion unit of degree below \(U\) has native rank \(\gg Uv_n\) by Dobrowolski and the rank bound. At degrees at least \(U\) all the sites are independent. Nonunits also have full binary rank since every trimmed binary collision has both extreme coefficients equal to \(\pm1\). One prefix of length \(\lfloor c' Uv_n\rfloor\) consequently witnesses the stated minimum, and the optimizer does at least as well.

At a fixed unit the final tail factors from the earlier sites for both alphabets by the macroscopic gap, after which the proof of (7) applies to the shorter patterned intervals. In the proof of (8), the same macroscopic gap factors the entire optimizing tail whenever \(d\le c' n v_n/\ln n\) and \(H\gg v_n\). Above that degree the initial cube still supplies the lower bound. This construction establishes computability without an efficiency bound for the search over masks and polynomial factors.

## An equivalent question in one finite cyclic group per width

The minimum used to choose the tail can itself be taken in a single finite group. For each \(U\), let \(R=2U^2\). Form a primitive squarefree polynomial \(F\) over \(\mathbb Q\) from the product of all nonzero width-\(U\) words with coefficients in \([-2,2]\) and all \(Z^e-1\), \(1\le e\le R\), discarding any factor \(Z\). Choose \(p_U\) to be the least prime \(p>\max(3,\deg F+2)\) at which \(F\bmod p\) has \(\deg F\) distinct roots in \(\mathbb F_p^\times\). This finite search terminates. For instance, a primitive integral element generating the splitting field has a minimal polynomial with roots modulo infinitely many primes by the preceding polynomial-value argument. Each root of \(F\) is a rational polynomial expression in that element. Outside finitely many denominators, discriminants and leading coefficients all those expressions specialize to distinct nonzero roots in the same prime field.

At \(p_U\) each root of \(F\) belongs to a unique primitive irreducible factor of \(F\) over \(\mathbb Q\) after reduction. The splitting test preserves their degrees and keeps distinct factors disjoint. Each word has content at most two, so its vanishing on any one of these roots is exactly divisibility by that rational factor. Any nonzero scalar outside the roots has the generic word partition. There is at least one such scalar by the size condition on \(p_U\), and its order exceeds \(R\) because all the low-order roots are included in \(F\).

The cutoff on order selects exactly the nontorsion word partitions together with the generic one. A cyclotomic factor \(\Phi_e\) of a word has \(\varphi(e)<U\), hence \(e\le 2U^2\) since \(\varphi(e)^2\ge e/2\). The latter inequality follows by multiplication over prime powers, with only \(2^1\) costing a factor \(1/2\). All other cyclotomic factors of \(F\) already divide a listed \(Z^e-1\). Their reduced roots have order at most \(R\). Every nontorsion word factor, conversely, splits at \(p_U\) and has roots disjoint from all \(Z^e-1\) through \(R\). This identifies the **entire labeled partition** on the two digit alphabets, hence all the counts on every \(T\), at once.

Using only addition in \(C_{p_U}\) and powers of a residue \(x\), set

\[
 K_U=\max_{T\subseteq[0,U)}\
       \min_{\operatorname{ord}_{p_U}(x)>2U^2}
       \frac{|S_T(x)+S_T(x)|}{|S_T(x)|}.                                 \tag{10}
\]

Then **Lehmer's conjecture is equivalent to \(\liminf_{U\to\infty}U^{-1}\ln K_U>0\)**. To prove this, let \(b_*(U)\) be the minimum binary dissociated rank over the same marks. The partition argument identifies it with the minimum over all nonzero nontorsion algebraic numbers. For large \(U\), \(b_*(U)\gg Uv_U\) as above. The simultaneous shuffle estimate and its deterministic rank cap give \(c b_*(U)\le\ln K_U\le(\ln2)b_*(U)\). The lower bound uses a single shuffled prefix of length \(\lfloor c' b_*(U)\rfloor\), shared by all marks. For the upper bound test any proposed \(T\) at a mark of smallest rank. Under Lehmer, the native rank bound gives \(b_*(U)\gg U\). In the other direction, if \(\ln K_U\ge cU\) for all sufficiently large \(U\), every fixed nontorsion unit has native full ternary support at least \(e^{cU}\). The embedding upper bound \(C_\alpha (1+U)^dM(\alpha)^U\) gives \(\ln M(\alpha)\ge c\) by taking \(U\to\infty\).

The number of sites \(|T|\) in (10) is free. The previous construction pads this optimizing tail to exactly half the physical sites when applying (7) and (8). The prime here is specially chosen by a finite splitting test and can be very large relative to \(U\). The natural-width density formulation uses a different choice of primes. For a graph interpretation at an odd prime, subtract half the sum of the generators from \(S_T\) to get a symmetric connection set. Keep a loop when this set contains zero. The number of vertices reachable from zero in exactly two steps divided by the number reachable in exactly one step is precisely the ratio in (10).

The first three primes selected by the test are \(5,2521,85765681\). At widths one through five the exact values \(K_U\) are respectively \(3/2,7/4,15/8,21/8,49/16\). At width four the two maximizers are \(\{0,1,3\}\) and its reversal. At width five the unique maximizer is \(\{0,1,3,4\}\). For the finite check enumerate all primitive noncyclotomic factors of the trimmed words with positive leading coefficient and nonzero constant coefficient. At a root \(\alpha\) of a factor with leading coefficient \(a\), the vectors \(a^{U-1}\alpha^i\) have integral coordinates in the power basis of \(a\alpha\). Enumerating their binary and ternary sums gives exact ratios, including at nonunits. [Exact verification through five sites](verify_minimum_doubling_on_one_cyclic_group.py)
