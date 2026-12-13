# How short return directions bound the fair binary collision probability

Let \(x\in\mathbb F_p^\times\), let \(c_n(x)\) be the probability that two independent fair binary words on \(1,x,\ldots,x^{n-1}\) have the same value, and put \(E_n=-\ln c_n(x)\). On a block of \(w\le n\) sites let \(u=(1,x,\ldots,x^{w-1})\), taking arbitrary integral representatives, and let \(v_1,\ldots,v_r\in\mathbb Z^w\) be independent integer relations modulo \(p\). Set
\[
 V=\sum_i\mathbb Z v_i,\qquad L=(\operatorname{span}_{\mathbb R}V)\cap\mathbb Z^w,
 \qquad K=\{z\in L:u\cdot z=0\bmod p\}.
\]
Suppose \(K\ne L\). This can be checked by integer row reduction. All lattice duals below are taken in their own real spans. Write \(s_i>0\) for the successive Gram–Schmidt lengths of the rows in any chosen order, \(k=\lfloor n/w\rfloor\), \(\Theta_k(D)=\sum_{z\in D}e^{-\pi^2k\|z\|^2}\), and \(\vartheta(a)=\sum_{j\in\mathbb Z}e^{-\pi^2 a j^2}\). Then at every prime
\[
 \begin{split}
  p c_n(x)-1
   &\le \Theta_k(K^*)-\Theta_k(L^*)
    \le \Theta_k(V^*)-\Theta_k(L^*)\\
   &\le \prod_{i=1}^r\vartheta(k/s_i^2)-1,\qquad
 E_n\ge\ln p-\sum_{i=1}^r\ln(1+s_i/\sqrt{\pi k}).
 \end{split}                                                     \tag{1}
\]
The same first line with \(k/2\) in place of \(k\) bounds the maximum relative pointwise error of the fair endpoint law. In particular a list of relations with \(s_i\le b\) gives relative collision error \(o(1)\) if \(k/b^2\to\infty\) and \(r e^{-\pi^2 k/b^2}\to0\). These are bounds on the original binary words. In applications where \(\ln p\) is comparable to \(n\), feasibility itself requires \(p\le \det V/\det L\le\prod_i s_i\), so a short, bounded-norm saturation certificate need not exist.

## Frequencies on the integral span

The contribution of frequency zero to \(p c_n\) is exactly one. Drop the last incomplete block in the remaining nonnegative Fourier sum. Hölder, with exponent \(k\) for each of the consecutive blocks, permutes the nonzero frequencies by powers of \(x^w\). This bounds their sum by
\[
       \sum_{h\ne0}\prod_{j<w}|\cos(\pi h u_j/p)|^{2k}.
\]
For \(k=1\) there is just one block. Since \(|\cos(\pi t)|\le\exp(-\pi^2\operatorname{dist}(t,\mathbb Z)^2/2)\), a term is at most the Gaussian of the squared distance of \(hu/p\) to \(\mathbb Z^w\). Orthogonally project onto \(W=\operatorname{span}_{\mathbb R}L\). The projected integral lattice is exactly \(L^*\). Indeed every integral linear functional on the primitive lattice \(L\) extends to one on \(\mathbb Z^w\) by completing a basis. Put \(h'=\operatorname{proj}_W(hu/p)\). The \(p\) cosets \(h'+L^*\) are precisely \(K^*/L^*\). They lie in \(K^*\) by evaluation, are distinct because some integral element of \(L\) has nonzero evaluation, and \([L:K]=p\). Replacing the largest Gaussian term of each nonzero coset by its sum proves the first bound. Keeping only that largest term instead gives the smaller upper bound \(\sum_{\xi\in K^*/L^*,\,\xi\ne0}e^{-\pi^2 k\,\operatorname{dist}(\xi,L^*)^2}\).

The reversed basis dual to the \(v_i\) has Gram–Schmidt lengths \(1/s_i\) in reverse order. With all subsequent coefficients fixed, sum over the first basis coefficient along the first orthogonal coordinate and continue in order. Each translated one-dimensional Gaussian sum is at most the centered one by Poisson summation. This gives the product in (1), since \(K^*\subset V^*\) and \(0\in L^*\). Integrating the decreasing one-dimensional Gaussian on the positive half-line gives \(\vartheta(k/s^2)\le 1+s/\sqrt{\pi k}\). Fourier inversion for the endpoint itself uses the first power of the modulus at each site and gives the stated pointwise version. Any integral basis of \(K\) can be used if that lattice is known, regardless of the basis supplied by the observed returns.

## Different layouts and unequal site weights

A fractional allocation of the actual sites gives a version with several ellipsoids. Let block \(b\) specify a set of actual sites, with positive allocations \(m_{bi}\) on its sites such that the total allocation at each physical site is at most one. Take \(\lambda_b>0\) with \(\sum_b\lambda_b=1\). Use that block's own generator list \(u_b\), dividing it by any fixed nonzero field scalar if desired. Suppose it has relations and a nontrivial saturated evaluation as above, giving \(V_b,L_b,K_b\). Put \(D_b=\operatorname{diag}(m_{bi}/\lambda_b)\). Then
\[
 p c_n(x)-1\le\prod_b
 \left[
 \Theta_1\big((D_b^{-1/2}K_b)^*\big)
 -
 \Theta_1\big((D_b^{-1/2}L_b)^*\big)
 \right]^{\lambda_b}.                                            \tag{2}
\]
Since each single-site Fourier modulus is at most one, dropping the unused fractions and applying weighted Hölder on the nonzero frequencies proves the product estimate once each block is bounded. For that block transform the phase vector and ambient lattice by \(D_b^{1/2}\), and project onto the real span of \(D_b^{-1/2}L_b\). Extension of integral linear functionals gives the projected ambient lattice \((D_b^{-1/2}L_b)^*\). The same \(p\) distinct cosets and Gaussian argument prove (2). Its Gram–Schmidt estimate uses the actual lengths of \(D_b^{-1/2}v_i\). Thus disjoint translated copies of a strided mask can be used, and overlapping masks can be paid for by splitting their shared sites. No independence of the overlapping block endpoints is required.

## The measured growth and a common factor

Suppose two nonzero signed returns \(F,G\) have degrees \(f,g\) and primitive rational gcd \(D\) of degree \(d\). If \(D(x)\ne0\), the usual Bézout shifts span the multiples of \(D\) in width \(w=f+g-d\). At least one polynomial is not proportional to \(D\) in this case. The span contains \(D\), so (1) applies when \(w\le n\). It uses exactly \(g-d\) rows of type \(F\) and \(f-d\) of type \(G\). Their squared lengths before orthogonalization are their respective Hamming weights. More generally one can test any collection of fitting shifts whose rational span contains an unmarked integral polynomial. A measured \(E_n\) smaller than the last expression of (1) rules out this entire configuration. [Rounding and finite-family gcd criterion](which-multipliers-can-miss-a-residue-with-polynomially-large-digits.md)

For instance let both weights be at most \(B\to\infty\), \(w\le n=\lceil\log_2p\rceil\), and suppose \(\ln p\ge (w/2)\ln B-Cw\) for fixed \(C\). If the gcd is unmarked then \(\ln p\le(w/2)\ln B\) by the determinant condition after (1). Hence \(k\asymp\ln B\) and
\[
 E_n\ge \tfrac12w\ln k-O_C(w)
      \ge (1-o(1)){\ln\ln B\over\ln B}\ln p .                  \tag{3}
\]
The factor \(\ln\ln B\) here uses the actual information budget relative to the supporting width. A previously available short-recurrence bound gives \(E_n\gg\ln p/\ln(2B)\) for an unmarked gcd and \(w=O(n)\), without requiring proximity to this budget. It also treats a gcd with positive-measure marked factors via a longer recurrence horizon and widened digits. The projection in (1) detects the index \(p\) on the saturated span; when every integral point of that span is a return, all \(p\) projected cosets coincide and this argument cannot determine a Mahler measure. [Uniform carry estimate (1)–(2)](a-uniform-carry-bound-for-all-short-recurrences-at-one-prime.md)

There is a separate precise original-slope consequence using the known lift. At \(\operatorname{ord}_p x\ge\kappa n\) for fixed \(\kappa>0\), \(n=\lceil\log_2p\rceil\), assume \(v=E_n/n\to0\). There is a single nontorsion monic unit polynomial \(P_x\), marked at \(x\), of log measure at most \((1+o(1))v\), such that for each fixed \(c<(\ln2)/2\) and \(C<\infty\), **every** integer return \(F\) of degree \(\le Cn\) and
\[
            \ln\|F\|_1\le c\,{\ln(1/v)\over v}                 \tag{4}
\]
is divisible by \(P_x\) over the integers at all sufficiently large primes along the sequence. In particular if \(v\le c'\ln\ln n/\ln n\) with fixed \(c'<(\ln 2)/2\), the entire ordinary binary partition at width \(n\) agrees with the native partition. No dyadic prime exclusion is made.

Indeed the every-prime fair lift gives a marked nontorsion irreducible \(P_x\) with native collision exponent \(E'\le E_n+O(n\exp[-c_1\exp(c_2/v)])=(1+o(1))E_n\). The native maximum-atom estimate gives \(H(P_x)\le(1+o(1))v\). With \(d=\deg P_x\), the first \(d\) binary powers are independent, so \(d\le E'/\ln2\) once \(v\) is small (if \(d>n\) the whole word is independent). Split the native interval into \(j=\lfloor n/d\rfloor\) consecutive integral power bases. On the compact dual, Hölder bounds the collision probability by \(\big(4^{-j}\binom{2j}{j}\big)^d\). Thus \(E'\ge(d/2)\ln(n/d)-O(d)\) and \(d\le(2+o(1))nv/\ln(1/v)\). A nonzero native value of a returning \(F\) has norm at least \(p\) and at most \(\|F\|_1^d e^{(\deg F)H(P_x)}\). With (4) the latter is at most \(\exp((2c+o(1))n)<p\). This proves the full simultaneous divisibility. The rational-return norm argument and the order of the degree bound are already available; (4) records the leading coefficient given by the sharp native collision comparison and the original fair exponent. [Every-prime fair lift at orders at least a positive multiple of the width](../../solved-conjectures/research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md) · [Native degree and norm argument (3)–(4)](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#separating-a-power-return)

## Rational directions at a prime

For a concrete application of (1), let \(x=A/B\bmod p\) in lowest terms, \(p\nmid AB\), and \(b=\max(|A|,|B|)\to\infty\) with \(\ln b=o(\ln p)\). At natural width set \(w=\lfloor\ln p/\ln b\rfloor\) and \(k=\lfloor n/w\rfloor\). Then at every such mark
\[
 E_n\ge {w\over2}\ln(\pi k)-O\big(w e^{-c b/k}\big)
       \ge (\tfrac12-o(1))\,{\ln\ln b\over\ln b}\ln p .           \tag{5}
\]
The earlier all-prime estimate for rational power hits gives this order of growth up to absolute multiplicative constants, also allowing a return \(x^a=A/B\) at larger exponents. Here the factor \(1/2\) and the finite-width theta normalization come from the actual Euclidean row lengths. [Rational power hit estimate (2)](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md)

To see (5), take the \(w-1\) consecutive shifts of \(BT-A\). Their volume is \(R=(\sum_{i=0}^{w-1}|A|^{2i}|B|^{2(w-1-i)})^{1/2}\) by the bidiagonal minors. The successive lengths are the ratios of the analogous volumes, each at least \(b\). The primitive normal row has entries \(B^{w-1-i}A^i\); its coordinates are coprime. Adjoin an integral vector pairing to \(p\) with that normal. These are all modular returns, and the last orthogonal length is \(p/R\). Their determinant is exactly \(p\), so they span the full modular kernel. Since the smaller of \(|A|,|B|\) is at most \(b-1\), the geometric series gives \(R\le\sqrt b\, b^{w-1}\), whence \(p/R\ge\sqrt b\). Scalar Poisson summation gives \(\vartheta(k/s^2)=(s/\sqrt{\pi k})(1+O(e^{-s^2/k}))\) uniformly for \(s^2/k\to\infty\). Here \(k\sim\ln b/\ln2\) and all row lengths meet this condition. Their product cancels \(p\) in (1), proving (5).

## An entire binary partition at twice the elementary threshold

For fixed \(\kappa>0,\ A\ge0,\ C>0\), let \(n=\lceil\log_2p\rceil\), \(\operatorname{ord}_p x\ge\kappa n\). Suppose
\[
             v={E_n\over n}\le c\,{\ln\ln n\over\ln n},
             \qquad c<{\ln2\over 1+2A}.                              \tag{6}
\]
At every sufficiently large prime satisfying these conditions, **all** polynomials of degree at most \(Cn\) and coefficient height at most \(n^A\) vanish at \(x\) exactly when they vanish at the same native root of \(P_x\) in (4). For \(A=0\) this tests every pair of binary words simultaneously. For \(A>0\) it also tests every equality between sums of up to \(\lfloor n^A\rfloor\) ordinary words on each side. The coefficient \(\ln2\) at height one is twice the one obtained just from the coefficient one-norm in (4). We do not assert its optimality.

Here is the native norm estimate behind (6). Let \(P\) be a monic irreducible unit polynomial of degree \(d=O(n/\ln n)\), log measure \(H=O(1)\), and let \(F\) have degree at most \(Cn\), coefficient height at most one, and be nonzero at every root of \(P\). Then, uniformly in these polynomials,
\[
 \sum_{P(z)=0}\ln|F(z)|
        \le (\deg F)H+\tfrac12 d\ln n+o(n).                           \tag{7}
\]
The constant implicit in the error may depend on the fixed bounds on \(H,d\ln n/n,C\). Real or complex coefficients of \(F\) are allowed.

To control clustering, perturb each of the complex roots \(z_i\) by an independent uniform point on the circle of radius \(1/d\) centered at zero. Two applications of the circle mean identity for \(\ln|z|\) give expected log distance between the perturbed points at least \(\ln\max(|z_i-z_j|,1/d)\). Hadamard's bound applied to their Vandermonde matrix gives expected log absolute determinant at most
\(\tfrac12d\ln d+(d-1)(H+1)\), since each root's \(\ln^+\) increases by at most \(1/d\). The original determinant has absolute value at least one by the nonzero integer discriminant. Consequently
\[
       \sum_{i<j}\ln^+\!\frac{1}{d|z_i-z_j|}
                 \le \tfrac12d\ln d+(d-1)(H+1).
\]
Partition the complex plane into half-open squares of side \(1/n\). Any pair in a single square contributes at least one for all sufficiently large \(n\), since \(d/n\to0\). The occupancies of any subset of roots therefore satisfy \(\sum_C m_C^2=O(d\ln(2d))\). This holds for the reciprocal polynomial as well.

Set \(D=(\ln n)^2\). Temporarily take the \(d'\) interior roots with \(e^{-D/n}\le|z|\le1\), assigning roots on the unit circle only to this group. For each occupied square take the largest value of \(|F|\) there among these roots, denoted \(t_C\). Discs of radius \(1/n\) centered at the chosen points have bounded overlap and lie in an annulus of radial width \(O(D/n)\) extending to \(1+1/n\). The submean inequality for \(|F|^2\) and radial Parseval give
\[
              \sum_C t_C^2\ \ll_C\ nD\|F\|_2^2\ \ll_C\ n^2D .
\]
Indeed at any radius in this annulus the circle mean of \(|F|^2\) is at most \((1+1/n)^{2Cn}\|F\|_2^2\), where \(\|F\|_2\) is the coefficient norm. Weighted Jensen applied to \(t_C^2/m_C\) and to \(m_C\), with weights \(m_C/d'\), now gives for \(d'>0\)
\[
 \sum_C m_C\ln t_C
  \le {d'\over2}\ln\!\frac{\sum_C t_C^2}{d'}
       +{d'\over2}\ln\!\frac{\sum_C m_C^2}{d'}
  \le \tfrac12 d'\ln n+o(n).
\]
For the last step the additional positive terms are \(O(d'\ln\ln(3n)+d'\ln(n/d')+d'\ln(d/d'))=o(n)\), uniformly for \(d'\le d=O(n/\ln n)\). An empty group contributes zero.

For the outer collar use \(1/z\) and the reversed polynomial \(T^{\deg F}F(1/T)\), charging \((\deg F)\ln|z|\) at each exterior root. The number of roots outside both collars is at most \(2nH/D\), since the sum of the absolute radial logarithms of a unit is \(2H\). After extracting the same exterior powers, each of those roots costs at most \(\ln\|F\|_1\le\ln(Cn+1)\). Their additional cost is \(o(n)\). This proves (7).

Finally (6) and the degree estimate after (4) give \(d\le(2c+o(1))n/\ln n\) and \(H=o(1)\). Apply (7) to \(n^{-A}F\) for each nonzero native evaluation and restore the term \(Ad\ln n\). The resulting log norm is at most \(((1+2A)c+o(1))n<\ln p\). Hence no such value can vanish upon reduction, and native zero values always reduce to zero.
