# How many sites of each sign a slow Salem relation needs

Let \(\alpha>1\) be a Salem number, \(H=\ln\alpha\). A primitive signed relation is a nonempty sum of distinct powers of \(\alpha\) with coefficients \(\pm1\) that is zero and has no proper nonempty zero subsum with those signs. Count it up to translation of the exponents and reversal of all signs. Let \(T_s(\delta)\) count these relations of size \(s\) with **more than \(\delta s\) terms of each sign**, and put \(Q_\delta=\max(1,\sup_{s\ge2} T_s(\delta)^{1/(s-1)})\).

For an absolute positive constant \(C\), along any sequence of Salem numbers with \(H\to0\), for every sufficiently small fixed \(\delta>0\),
\[
                \liminf H Q_\delta\ \ge\ 2-C\,2^{-1/\delta}.          \tag{1}
\]
In particular, for every function \(\delta(H)\downarrow0\) the lower bound is \(2-o(1)\). For a fixed positive proportion of each sign, the count therefore still needs an exponential base of order \(1/H\). One can simultaneously require every prime divisor of the gcd of the translated exponents to be at most \(Y\), for any \(Y\le 1/H\) with \(\ln Y\sim\ln(1/H)\). [Full template growth and its normalization](how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md#what-a-small-measure-forces-in-these-constants) · [Prescribed positive sums and the estimate for the excluded strides](which-primitive-templates-can-carry-the-required-growth-at-a-small-unit.md)

## The total contribution of masks admitting a skew signing

For an interval of \(n\) powers let \(Z(n,t)\) sum \(t^{|I|}\) over all signed returns of occupied support \(I\), including the empty word. Call a support skew at level \(\delta\) if it has some returning signing with at most \(\delta |I|\) negative sites. Let \(Z_{\rm skew}(n,t)\) sum the weights of **all** returning signings on such supports. The signing being counted can differ from the one certifying the condition.

Write \(R_j(y)\) for the number of representations of a positive target by \(j\) distinct powers of the radix, with integer exponents. The normalized target capacity \(C_+=\sup_{j,y} R_j(y)^{1/j}\) obeys the sharper simultaneous bound
\[
                         \sum_{j\ge1} R_j(y) C_+^{-j}\le1.
\]
Indeed the sum with weights \(z^j\) is uniformly bounded over targets for each \(0<z<1/C_+\) by a geometric series. If a finite family of representations of one target had total weight greater than one at this \(z\), concatenate arbitrarily many copies after fixed successive shifts large enough that their exponent intervals are disjoint. Every concatenation has the same new target, the resulting supports distinguish all the choices, and the weights multiply. This contradicts the uniform bound. Pass first to arbitrary finite subfamilies and then to the endpoint in \(z\). For target zero the empty positive representation has weight one. At \(\alpha=e^H\) the explicit positive-representation estimate gives \(C_+\le1+1/H\). [Positive-target recursion and explicit constant, (6)](which-primitive-templates-can-carry-the-required-growth-at-a-small-unit.md#a-uniform-additive-error-for-positive-targets)

Write \(A\) and \(B\) for the majority and minority of a skew certificate, so \(\sum A=\sum B\), with a set denoting the indicated powers. For any other returning signing of this support, split both \(A\) and \(B\) according as the sign is kept or reversed. Let these parts be \(A_0,A_1,B_0,B_1\). Subtract the two signed equalities to obtain \(\sum A_i=\sum B_i\) for both \(i=0,1\). This works in every group where multiplication by two is injective, including an odd prime cycle. Once the minority sites and their split are known, each of the two majority parts has a prescribed target. The data determine the original signing, even if its minority differs from that of the certificate. [Two-target count directly in the prime cycle](two-prescribed-positive-targets-count-every-signing-on-a-skew-support.md)

Set \(\eta=8\cdot2^{-1/\delta}\) and \(t=(1+\eta)H/2\), for sufficiently small fixed \(\delta>0\). Use \(A_*=(t C_+)^{-1}>1\) at small \(H\). If \(r=|B|\) and \(l=|A|\), then \(l\ge (1-\delta)r/\delta\), so
\[
   t^{l+r}\le(tA_*)^{l}
               \left(t A_*^{-(1-\delta)/\delta}\right)^r .
\]
The two positive target series at \(tA_*=1/C_+\) each cost at most one, even after dropping disjointness. There are \(2^r\) minority splits. Summing over the minority sites gives
\[
 \frac1{nH}\ln Z_{\rm skew}(n,t)
       \le \frac{2t}{H}(t C_+)^{(1-\delta)/\delta}.                   \tag{2}
\]
Since \(HC_+\le 1+H\), the upper limit as \(H\downarrow0\) is at most \(2\cdot2^{-1/\delta}(1+\eta)^{1/\delta}\), uniformly in \(n\). It is less than \(\eta/2\) for sufficiently small \(\delta\).

At fixed size \(m\), the coefficient of total degree \(m-r\) in the product of the two positive target series is at most \(C_+^{m-r}\), by their critical weighted sum. Thus even counting the returning **signings** on all skew supports, the count is at most
\[
           D_0^m\sum_{r\le\delta m}\binom nr(2/D_0)^r,
               \qquad D_0=1+1/H .                                    \tag{3}
\]

## Comparing with the number of all returns

For each signed return choose one decomposition into disjoint primitive relations with its actual signs. Keep the union of the pieces with at most \(\delta s\) terms of one sign. Its support is skew, since one may independently orient each retained primitive so that its smaller side is negative. Record this signed union with its **original** signs. For every other piece record its translated position and orientation. The records determine the original signed word, and the weights multiply. Dropping disjointness in the upper bound gives
\[
             \ln Z(n,t)\le\ln Z_{\rm skew}(n,t)
                               +2n\sum_{s\ge2} T_s(\delta)t^s.           \tag{4}
\]
This encoding charges sign multiplicity only once and requires no bound on the number of decompositions of a given word.

For \(t\le1/2\), a Fourier comparison of independent differences gives \(Z(n,t)\ge (1+2t)^n e^{-E_n}\), where \(E_n\) is the ordinary fair collision exponent. In every character the normalized one-site factor \((1+2t\Re\chi)/(1+2t)\) is nonnegative and dominates its value at \(t=1/2\). At fixed source the native lattice bound gives \(\limsup E_n/n\le H\). Therefore the left side of (4), divided by \(nH\), has lower limit at least \(\eta-O(H)\).

If \(H Q_\delta\le2/(1+2\eta)\) on a sequence, then \(t Q_\delta\le(1+\eta)/(1+2\eta)<1\) by a fixed margin. For any fixed cutoff \(S\), the normalized primitive sum \(H^{-1}\sum_{2\le s\le S}T_s(\delta)t^s\) tends to zero by the uniform fixed-arity unit-equation bound. Beyond that cutoff bound \(T_s(\delta)\le Q_\delta^{s-1}\) and sum the geometric series, then let \(S\to\infty\). Thus the second term on the right of (4) divided by \(nH\) vanishes. For sufficiently small \(\delta\), the right side of (2) is less than \(\eta/2\), giving a contradiction. Thus \(\liminf H Q_\delta\ge2/(1+2\eta)\), which implies (1).

For the additional gcd condition, first record the signed unions on each lane for pieces supported in one class modulo a prime \(g>Y\), assigning each such piece just once. The sum of their log partition costs is \(o(nH)\) at this \(t\), by the cited stride estimate and power stability of Salem numbers. Apply the encoding above to the remaining pieces. This proves the same lower bound after imposing the two restrictions together.

## The signs on a single observed support

A fixed sparse layer also detects the two signs together. Put \(m=2\lfloor Hn/2\rfloor\). Choose \(m\) distinct sites uniformly, give them independent uniform signs and condition on a return. Alternatively one can first require exactly \(m/2\) of each sign and then condition on a return. The two laws differ, but the conclusion holds for both. Take \(\delta_0=1/5\). There is an absolute \(c_0>0\) such that for every sufficiently small Salem \(H\), at all sufficiently large \(n\) for that source, except on conditional probability \(e^{-c_0m}\), the observed support admits **no** returning orientation with at most \(m/5\) negative sites.

Indeed the exact disjoint-layer collision bound applied at \(j=m/2\) gives return probability at least \(\exp[-m-o(m)]\) in the balanced law, taking \(n\to\infty\) first at each small \(H\). The fair exponent is at most \(nH+O_\alpha(\ln n)\). The two subtracted errors in the layer bound are \(e^{-n/8}\) and \(4\sqrt j (128j/n)^j\), both exponentially smaller for sufficiently small \(H\). In the unrestricted-sign law one may also impose balance at cost \(2^{-m}\binom{m}{m/2}=e^{-o(m)}\). [Exact layer bound, equation (1)](equal-sums-on-every-prescribed-disjoint-sparse-layer.md)

Before conditioning, divide (3) by \(2^m\binom nm\). Since \(m=Hn+O(1)\) and \(D_0^{-1}\le H\), Stirling and \(\binom nr\le(en/r)^r\) bound the log probability per occupied site above by
\[
     -1-\ln2 + \delta_0\ln(2e/\delta_0)+O(H)+o_n(1).
\]
The sum in (3) costs a further factor at most \(m+1\), already included in \(o_n(1)\), since \(r\ln(2enH/r)\) is increasing up to \(\delta_0m\). At \(\delta_0=1/5\) the positive correction is \(\ln(10e)/5<\ln 2\). Comparing with the return probability establishes the exponential conditional bound. Prescribing exact balance in the numerator costs at most the reciprocal of the unrestricted probability of balance, which is subexponential in \(m\).

In every conformal primitive decomposition on such a support, let \(a_j\) be the smaller of the two sign counts on piece \(j\). Reorient each piece separately. This gives a returning orientation with exactly \(\sum_j a_j\) negative sites. Hence \(\sum_j a_j>\delta_0m\) in **every** decomposition and for **every** returning orientation of that same support. In particular a positive fraction of its sites belong to pieces on which each sign occupies more than \(\delta_0/2\) of the piece: otherwise use \(a_j\le |W_j|/2\) on these pieces and \(a_j\le\delta_0 |W_j|/2\) on the others. This conclusion concerns the support of one actual pair of disjoint equal sums.

## Positive representations and reduction at a prime

The positive target estimate used above has an intrinsic sharp asymptotic in this setting. Let \(M_b^+(\alpha)\) be the maximum number of representations of a prescribed positive target by \(b\) distinct powers of \(\alpha\), allowing arbitrary integer exponents. Put \(C_+(\alpha)=\lim_{b\to\infty}(M_b^+)^{1/b}\). The limit is the supremum of the roots, since dictionaries for two targets concatenate after a common sufficiently large shift of the second dictionary, giving supermultiplicativity. The exact-target bound (6) gives \(C_+\le1+1/H\). In the other direction, partition the \(j\)-subsets of the first \(n\) sites by their endpoint. If that list has \(Y_n\) endpoints, then \(\binom nj\le Y_n C_+^j\) for all \(j\). Sum after multiplication by \(C_+^{-j}\). The native bound \(\limsup n^{-1}\ln Y_n\le H\) gives
\[
   C_+(\alpha)\ge (e^H-1)^{-1},\qquad
                    H C_+(\alpha)\longrightarrow 1\quad(H\to0).
\]
Here the constant concerns sums with all coefficients positive at prescribed targets. Formula (1) concerns primitive signed sums at zero and requires both signs in a positive proportion.

At a fixed Salem source with \(H<\ln2\), take \(n=\lceil\log_2 p\rceil\) at any degree-one reduction. Once \(p\) is sufficiently large for that source, every signed relation on the first \(n\) sites and every possible subsum lifts: the norm of a nonzero signed polynomial value there is at most \(n^{\deg\alpha}\exp((n-1)H)<p\). Thus both the single-support assertion and every fixed finite template witness transfer to the original prime-field powers. At a positive lower proportion of primes in each large dyad the source has a root of order greater than \(\sqrt p\); the proportion may depend on the source. Equivalently one may choose these witnesses along any density-one set of primes, taking widths large enough separately at each fixed source. The conclusions constrain how a hypothetical small Salem sequence could behave. A positive absolute lower bound on its logarithmic Mahler measure remains open. [High-order reduction count](which-primitive-templates-can-carry-the-required-growth-at-a-small-unit.md#removing-templates-supported-in-a-single-stride)

The same two-sign lower bound (1) applies directly at moving odd-prime words of the original width under the following observable and lifting hypotheses. Assume full agreement of binary endpoint partitions with a real algebraic source \(\rho=e^h>1\); let \(v=E_n(x)/n\to0\), \(h/v\to1\). Count only primitive templates fitting those very \(n\) sites, and replace \(H\) by \(v\) in (1). The bound (2) holds there at \(t=(1+\eta)v/2\), with \(v C_+\le (v/h)(1+h)=1+o(1)\). The left side of (4) has its required lower bound from the observed fair exponent \(nv\), and every fixed-arity template lifts. Thus the same cutoff proof applies directly. If the sources are power-stable and \(\ln M(\rho)\asymp v\), the cited lane estimate again allows the large-prime gcd restriction. This finite-word version uses its stated partition agreement and rate assumption.
