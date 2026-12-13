# How a short dominant relation propagates binary growth at one prime

Let \(x\ne0\) in \(\mathbb F_p\), with \(p\ge5\). Write \(S_b\) for the binary sums on \(1,x,\ldots,x^{b-1}\), \(Y_b=|S_b|\), \(g_b=\ln Y_b\), \(D_b=\ln p-g_b\), and \(v_b=g_{2b}-g_b\). Suppose a nonzero integral Laurent polynomial \(P\) vanishes at \(x\), has exponent span \(w\ge1\), and one coefficient of magnitude \(c\) exceeds the sum \(s\) of the magnitudes of the others. Constants below depend only on \(c\). There is an integer \(L\ll_c w\ln(2w)\) such that at this very mark
\[
 v_b\gg_c \frac{\min(g_b,D_b)}{1+L/b},\qquad
 g_n\gg_c \min\!\left(\ln p,\frac{n+L}{b+L}g_b\right)
                 \quad(1\le b\le n).                                  \tag{1}
\]
In particular a measured positive rate at one width \(b\ge L\) propagates up to the binary width, with a constant depending only on the specified rate and \(c\). The second conclusion uses successive squaring of a fixed larger digit alphabet. A bound by a fixed fraction of \(g_b\) for the binary gain at each doubling, taken alone, does not give that propagation. The [unrestricted sparse scalar bound (7)–(8)](how-sparse-power-sums-amplify-the-last-part-of-binary-support-growth.md) pays \(\ln(2b)\) for its dense products.

## Reducing the convolution coefficients near both ends

Multiply \(P\) by a signed monomial so that \(P=c+R\), where \(\|R\|_1=s<c\) and its exponents are in \([-w,w]\). Take the fixed alphabet of all integral digits in \([-M,M]\), with \(M=c+s\), and write \(A_b\) for its image on the first \(b\) sites. Let \(F\) be a sum of at most six signed products of two alphabet words of width \(b\). Its coefficients vanish off \([0,2b-2]\) and satisfy
\[
 |F_i|\le 6M^2\min(i+1,2b-1-i)\qquad(0\le i\le 2b-2).
\]
Use ordinary convolution on \(\mathbb Z\). Its absolutely summable inverse kernel \(K=P^{-1}=c^{-1}\sum_{h\ge0}(-R/c)^h\) has its summand of index \(h\) supported in \([-hw,hw]\) with one-norm at most \(c^{-1}(s/c)^h\). If an index \(j\) is at distance greater than \(Jw\) from \([0,2b-2]\), summands with \(h\le J\) cannot contribute to \((K*F)_j\). All contributing input coefficients in the summand of index \(h\) are within \(hw\) of the nearer end and are bounded by \(6M^2(hw+1)\). Therefore
\[
 |(K*F)_j|\le(6M^2/c)\sum_{h>J}(s/c)^h(hw+1)<1/2
\]
for \(J=\lceil C_c\ln(2w)\rceil\) with sufficiently large \(C_c\), uniformly in \(b\). Round \(K*F\) coefficientwise to nearest integers to obtain a finitely supported Laurent polynomial \(U\). The coefficients of \(F-PU=P*(K*F-U)\) are integers of magnitude at most \((c+s)/2\le M\). They occupy \([-(J+1)w,2b-2+(J+1)w]\). At \(x\) the subtracted part vanishes. All such \(F(x)\) thus lie in one fixed nonzero scalar multiple of \(A_{2b+L}\) with \(L=2(J+1)w\). This use of the triangular coefficient bound at the ends eliminates the dependence of the extra width on \(b\).

## Squaring all the dense words

For any \(U\subseteq A_b\) of size \(a\ge2\), put \(\mathcal R=(U-U)/(U-U)\) with zero denominators excluded. If \(\mathcal R\ne\mathbb F_p\), find \(r\in\mathcal R\) such that \(r+1\notin\mathcal R\) by translating by one. Then \(U+(r+1)U\) has \(a^2\) elements. Represent \(r=(g-h)/(s-t)\) with \(g,h,s,t\in U\). After multiplying the entire image by \(s-t\ne0\), each output is the sum of at most six signed products of two words in \(A_b\). If \(\mathcal R=\mathbb F_p\), average over the \(p-1\) nonzero ratios. A pair of distinct grid points differing on both coordinates collides at exactly one nonzero slope. The average collision count of ordered grid-point pairs is \(a^2[1+(a-1)^2/(p-1)]\), so some image has size at least \(a^2/[1+(a-1)^2/(p-1)]\ge\tfrac12\min(p,a^2)\). Clearing that ratio uses only four signed products. The coefficient reduction gives in both cases
\[
                   |A_{2b+L}|\ge\tfrac12\min(p,|U|^2).                \tag{2}
\]

Take \(U=A_b\) and iterate at \(b_i=2^i(b+L)-L\). Induction gives \(|A_{b_i}|\ge\min(p/2,2(|A_b|/2)^{2^i})\): once the lower bound reaches \(p/2\), monotonicity keeps it there. Since \(|A_b|\ge3\), \(\ln(|A_b|/2)\gg\ln |A_b|\ge g_b\). For \(b_i\le n<b_{i+1}\), one has \(2^i>(n+L)/(2(b+L))\). Finally \(A_n\) is a translate of the interval alphabet \([0,2M]\) per site, whose binary expansion gives \(|A_n|\le Y_n^{\lceil\log_2(2M+1)\rceil}\). This proves the second bound in (1).

For the first, take \(U=S_b\) in (2). Write \(A=A_b\), \(y=x^b\); since \(A\) is a translate of the ordinary sum of \(2M\) copies of \(S_b\), the [mixed doubling and binary-box bounds](what-one-slow-doubling-determines-about-all-binary-collisions.md#chaining-consecutive-blocks) give
\[
 |A|\le Y_b e^{O_c(v_b)},\qquad
 |A+yA|\le Y_b e^{O_c(v_b)}.
\]
Indeed \(|2S_b|\le Y_be^{2v_b}\), \(|2S_{2b}|\le Y_be^{8v_b}\); apply fixed ordinary sumset growth to each box. Since \(|A|\ge Y_b\), chaining the symmetric sets \(A,yA,\ldots,y^{i-1}A\) yields \(|A_{ib}|\le Y_b\exp(O_c(i v_b))\). Take \(i=\lceil(2b+L)/b\rceil\) in (2). After subtracting \(g_b\), this proves the first inequality up to an additive \(\ln 2\) on the right. If \(Y_b>p/2\), the next binary block fills the field and \(v_b=D_b\). Otherwise Cauchy–Davenport gives \(v_b\ge\ln(3/2)\), absorbing that constant.

## Conditions on the polynomial and the range of propagation

The same assertions hold, with constants depending only on \(B,\epsilon\), if \(P(x)=0\), \(\|P\|_1\le B\) and \(\min_{|z|=1}|P(z)|\ge\epsilon>0\). Take \(B\) integral and put \(V=1-P(T)P(T^{-1})/B^2\). On the circle its modulus is at most \(1-\epsilon^2/B^2\). If \(P\) has at most \(B\) nonzero terms, every exponent in \(V^h\) is a combination of their exponents with integer coefficients in \([-h,h]\). Parseval and Cauchy–Schwarz give
\[
 \|V^h\|_1\le(2h+1)^{B/2}(1-\epsilon^2/B^2)^h<1/2
\]
at a fixed \(h=h(B,\epsilon)\). The integral Laurent polynomial \(B^{2h}(1-V^h)\) vanishes at \(x\), has a strictly dominant constant coefficient bounded in terms of \(B,\epsilon\), and has span at most \(2hw\). Apply (1).

For an explicit partial lower bound at \(n=\lceil\log_2 p\rceil\) and \(\operatorname{ord}(x)\ge n^2\), put \(f(j)=(\ln\ln j/\ln j)^3\) for large \(j\), extended by bounded positive values at small \(j\). Then
\[
                g_n/n\gg_c f(3+\min(w,n)).                            \tag{3}
\]
For \(w\ln(2w)\le n/4\), use a seed of width \(2j\) with \(j=\lceil w\ln(2w)\rceil\). If \(Y_j>\sqrt p\), its rate is already bounded below. Otherwise the [all-prime doubling estimate (3)](what-one-slow-doubling-determines-about-all-binary-collisions.md#degree-measure-and-order) gives \(g_{2j}\ge v_j\gg j f(j)\). Indeed \(D_j/\ln(2+D_j)\gg n/\ln(2n)\gg jf(j)\), and \(\varphi(\operatorname{ord}(x))\ge\sqrt{\operatorname{ord}(x)/2}\ge n/\sqrt2\). The second bound of (1) propagates that seed to \(n\). If \(w\ln(2w)>n/4\), apply the same all-prime bound at \(j=\lfloor n/2\rfloor\), since \(f(3+\min(w,n))\asymp f(n)\) there. Fixed small widths are absorbed using \(Y_j\ge2\). In particular a short certificate with polylogarithmic span gives a lower rate of order \((\ln\ln\ln n/\ln\ln n)^3\) or better. Ordinary native norm and degree estimates can also improve a degree-dependent lower bound from a short relation. The dense-word estimate (1) propagates the actual observed support at every chosen seed scale, even without a multiplicative-order hypothesis.

The guard \(w\ln(2w)\) cannot be decreased in order for the coefficient reduction of *every* dense product into a fixed bounded alphabet and this symmetric physical window. For a native example take \(x=2^{1/w}\), \(P=T^w-2\), and the square of \(1+T+\cdots+T^{b-1}\) with \(b\ge2w\). The real value is \(\gg x^{2b}/(x-1)^2\). Digits of magnitude at most fixed \(M\) on \([-L,2b+L]\) reach at most \(Mx^{2b+L+1}/(x-1)\) in modulus; hence \(x^L\gg_M w\), which requires \(L\gg_M w\ln w\). This is a limitation on the pointwise digit reduction used in the proof.

A genuine obstruction at logarithmic prime width comes from any fixed Salem number \(\beta<2\). At every sufficiently large prime reduction of its minimal polynomial, if \(\|P\|_1\le B\) is fixed and \(w\le n\), a modular relation implies \(P(\beta)=0\): trim the initial monomial and bound the nonzero integral norm by \(B^{\deg\beta}\beta^w<p\). The neutral conjugates force \(\min_{|z|=1}|P(z)|=0\), excluding every certificate above simultaneously. Positive-density split primes have orders exceeding \(n^2\) after removing the primes dividing norms of \(\beta^j-1\) with \(j\le n^2\); their total logarithmic cost in a dyad is \(O_\beta((\ln p)^4)\). Thus the certificate condition is substantial even at high order. The [earlier one-sided shortcut](../../solved-conjectures/research/lehmer-mahler-measure/the-first-shortcut-along-the-integer-axis-of-a-prime-cycle.md) requires the dominant term to be at an extreme, whereas (1) allows an arbitrary site and uses two-sided carries.

## A common scalar from the actual word removes the circle condition

There is a second dense-product estimate for arbitrary modular relations. In particular it can be used at Salem reductions. Let \(P_1,\ldots,P_h\in\mathbb Z[T]\) be nonzero polynomials vanishing at \(x\), with initial monomials removed. Set \(B=\max_i\|P_i\|_1\), \(M=B+1\), and again let \(A_s\) be the attainable set with digits in \([-M,M]\). In the real coefficient space of the first \(s\) sites, let \(V_s\) be the real span of all monomial translates of the \(P_i\) fitting there, and write \(r_s=s-\dim V_s\). A single polynomial of degree \(w\) gives \(r_s=\min(s,w)\). The real vector space uses the actual integer polynomials; distinct residues are always counted in \(\mathbb F_p\).

For any \(s,b\ge1\), the following finite test suffices:
\[
 |A_s|>(1+100 M^3 b^2\sqrt s)^{r_s}
 \quad\Longrightarrow\quad
 |A_{2b+s-2}|\ge\tfrac12\min(p,|A_b|^2).                             \tag{4}
\]
The left side may be replaced by \(Y_s\). Whenever the test holds with \(s\le b\), the **original binary doubling** at \(b\) satisfies
\[
                   v_b\gg \min(g_b,D_b)/\ln(2B).                     \tag{5}
\]
All constants in (4)–(5) are absolute. Neither an order hypothesis nor a nonzero lower bound for the modulus of the polynomials on the circle is required.

Choose one word for each distinct endpoint of \(A_s\) and project orthogonally to \(V_s^\perp\). The projected vectors lie in the Euclidean ball of radius \(M\sqrt s\) and dimension \(r_s\). A set with mutual distances greater than \(\eta=(24M^2 b^2)^{-1}\) in this ball has size at most \((1+2M\sqrt s/\eta)^{r_s}\), by packing disjoint balls of radius \(\eta/2\). Thus two representatives differing at \(x\) have projections within \(\eta\). Their difference has an expression
\[
         Q=E+\sum_i P_i U_i,\qquad
         Q\in\mathbb Z[T],\quad Q(x)\ne0,\quad \|E\|_2\le\eta ,
\]
with real coefficient polynomials \(E,U_i\), all the products supported on \([0,s-1]\). Unused polynomials have \(U_i=0\). For every sum \(F\) of the six signed dense products in the ratio calculation, \(\|F\|_1\le6M^2b^2\) and \(\|EF\|_\infty\le1/4\).

Round the real coefficients in **all** the polynomials \(U_iF\) jointly, writing \(V_i\) for the resulting integer polynomials. The associated matrix has as columns the translated coefficient vectors of \(P_i\), each of one-norm at most \(B\). For any real input vector there is a rounding to adjacent integers whose error under this matrix has maximum norm at most \(B\). Subtract integer parts. While some variables are fractional, preserve the equations for all rows whose sum of absolute coefficients in the still-fractional columns exceeds \(B\). There are strictly fewer such rows than fractional columns, by summing the column one-norms. Move in the nullspace of the preserved rows until another fractional variable reaches zero or one. A row keeps its initial value until its remaining absolute weight is at most \(B\); from that instant its change to the final value is at most \(B\). This proves the rounding claim, including rows of weight at most \(B\) from the start. Entries outside the original supports are fixed at zero. Consequently the integer polynomial \(QF-\sum_i P_iV_i\) has coefficient magnitudes at most \(B+1/4\le M\), and occupies \([0,s+2b-3]\). On evaluation this polynomial gives exactly \(Q(x)F(x)\). The same nonzero scalar works for every dense product, before any slopes or inputs are chosen. Applying the ratio argument for \(A_b\) proves (4). Applying it instead for \(S_b\) lower-bounds \(|A_{2b+s-2}|\) by \(\min(p,Y_b^2)/2\). For \(s\le b\), that whole alphabet support is contained, up to translation, in the ordinary sum of \(2M\) copies of \(S_{4b}\). The binary-box bounds cited above give \(|S_{4b}|\le Y_b e^{9v_b}\), \(|2S_{4b}|\le Y_b e^{74v_b}\), and hence
\[
                    \ln |A_{2b+s-2}|\le g_b+C v_b\ln(2B).
\]
The small-cardinality alternatives used after (2) absorb \(\ln2\) and give (5).

## Propagation from a single tested width at arbitrary roots

There are absolute constants \(c_1,C_1>0\) such that, for the same relation list and every seed width \(b\),
\[
 \ln |A_b|>\ln2+C_1 r_b\ln(2Mb)
 \quad\Longrightarrow\quad
 g_n\ \ge\ \frac{c_1}{\ln(2B)}
           \min\left\{\ln p,\ \frac nb\ln |A_b|\right\}
                 \qquad(n\ge b).                                      \tag{6}
\]
In particular, the left side is a sufficient test with \(g_b\) in place of \(\ln |A_b|\). There is no final-width condition on the seed. Once a relation fits, \(r_s\) is nonincreasing thereafter: the chosen translates survive at width \(s+1\), and a translate of that relation with highest coordinate in the new site contributes another independent row. If no relation fits at \(b\), one has \(r_b=b\) and the hypothesis of (6) is impossible since \(|A_b|\le(2M+1)^b\).

Put \(n_0=b\) and \(n_{i+1}=2n_i+n_{\lfloor i/2\rfloor}\). Then \(2^i b\le n_i\le C2^i b\): first use \(n_i\le3^i b\), then sum \(n_{\lfloor i/2\rfloor}/2^{i+1}\) over \(i\), using \(\sqrt3<2\). Until the support reaches \(p/2\), induction yields
\[
          \ln(|A_{n_i}|/2)\ge2^i\ln(|A_b|/2).
\]
Indeed put \(j=\lfloor i/2\rfloor\) and use (4) with first width \(n_i\) and auxiliary width \(n_j\). The logarithm of its testing threshold is at most \(C r_b(\ln(2Mb)+i)\), whereas the already available \(\ln |A_{n_j}|\) is at least \(\ln2+2^j\ln(|A_b|/2)\). Taking \(C_1\) sufficiently large works simultaneously at every scale. When \(r_b=0\) the threshold in (4) is one. Squaring now gives the asserted induction, or takes the support to \(p/2\). From then on monotonicity suffices. For \(n_i\le n<n_{i+1}\) one has \(2^i\gg n/b\). Finally use \(|A_b|\ge3\) and the binary digit expansion of \(A_n\) to obtain (6).

For example, let \(n=\lceil\log_2p\rceil\), \(\operatorname{ord}_p x\ge n^2\), and let a single integral relation of degree \(w\ge1\) and coefficient one-norm at most a fixed \(B\) vanish at this mark. Then (3) holds with constant depending only on \(B\), even for repeated factors and unit-circle roots. To see this, take \(j=\lceil K_B(w+1)(\ln(3+w))^4\rceil\) with \(K_B\) sufficiently large. If \(2j\le n\), the short-width bound used for (3) gives \(g_{2j}\gg j f(j)\), also when \(Y_j>\sqrt p\). For large \(w\), \(j f(j)/(w\ln j)\to\infty\). Increasing \(K_B\) handles bounded \(w\). Apply (6) at this single seed, where \(r_{2j}=w\), and use \(f(j)\asymp f(3+w)\) with constants depending on \(B\). If \(2j>n\), \(\ln(3+\min(w,n))\asymp_B\ln(3+n)\), so the ordinary bound at half the original width suffices. In particular, if an actual slow mark has \(g_n/n\to0\), any fixed-cost certificate must have unbounded degree. More quantitatively, (6) also excludes a whole below-saturation range of observed fast shorter seeds at any family of low residual rank. This retains their measured rates even when they exceed the degree-bound scale \(f(w)\). For a fixed Salem polynomial the original circle-margin test always fails at its sufficiently large reductions, but (4)–(6) can use the polynomial itself, with its true degree and fixed coefficient cost.

The maximum in the definition of \(B\) allows the family to contain **every signed return on the first \(b\) sites of weight at most \(B\)** at the actual multiplier, with no payment for their number. For this choice, \(V_b\) is precisely the span of those returned tapes: trimming and translating preserves the return and weight on every fitting placement. If there are no such returns take \(V_b=0\). For a sequence at \(n=\lceil\log_2p\rceil\), suppose a shorter width satisfies \(g_b/(b\ln(2B))\gg g_n/n\) with ratio tending to infinity. Then necessarily
\[
              b-\dim V_b\ \gg\ (g_b-\ln2)/\ln(2Bb).                  \tag{7}
\]
Indeed the second term in the minimum in (6), even with \(g_b\) in place of the alphabet entropy, is large enough to contradict the premise after division by \(n\ln(2B)\). The first term is also large enough, since \(g_b/b\le\ln2\) and \(\ln p/n\to\ln2\). Thus the seed threshold in (6) must fail. This is a constraint on the entire space generated by cheap modular collisions at the supplied seed width; it also applies when the weight cutoff grows.
