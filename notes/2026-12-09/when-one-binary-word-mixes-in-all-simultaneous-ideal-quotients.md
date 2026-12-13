# When one binary word mixes in all simultaneous ideal quotients

Let \(\alpha\) be a nontorsion algebraic unit, let \(P\) be its monic minimal polynomial, \(d=\deg P\), \(H=\ln M(P)>0\) and \(O=\mathbb Z[\alpha]\). Take any ideal \(I\subset O\) of finite index \(Q\ge2\). Let \(\mu_n\) denote the law in \(O/I\) of \(\sum_{i=0}^{n-1}B_i\alpha^i\) for independent fair bits. Define
\[
 B=\prod_{\sigma}(1+|\sigma\alpha|),\quad A=\|P\|_1,\quad
 L=d+1+\left\lfloor\frac{\ln Q+(d-1)\ln B}{H}\right\rfloor,\quad
 D=(2\lfloor A/2\rfloor+1)^{d+1},\quad w=\cos(\pi/(2A))<1.
\]
The product is over every embedding, so \(B\le2^d e^H\). For all positive integers \(k\),
\[
                 \max_y|Q\mu_{kL}(y)-1|\le (1+D w^k)^L-1.             \tag{1}
\]
At a fixed source, the mixing width for relative pointwise error \(\epsilon\in(0,1/2]\) is therefore
\(O_P(\ln(2Q)[\ln\ln(3Q)+\ln(1/\epsilon)])\) at **every** ideal, including at primes where \(O\) is not maximal. This holds with conjugates on the unit circle. For simultaneous readings in any family of ideal quotients use their intersection \(I\) and take \(Q\) to be the size of the joint image. The same word supplies every reading. Dubail and Massoulié prove an \(O(\ln q\,\ln\ln q)\) total-variation upper for hyperbolic integral matrices on \((\mathbb Z/q)^d\). Their Remark 5 asks about examples requiring the extra logarithm. The fair golden example below attains it in total variation on scalar moduli. The earlier prime-cycle mixing estimate uses a lattice stability hypothesis at the supplied width. [Dubail and Massoulié, Theorem 1 and Remark 5](https://arxiv.org/pdf/2106.10079#page=2) · [Prime-cycle stability estimate, (4)](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#mixing-with-one-use-of-each-consecutive-position)

## The recurrence carries identify a character

For any additive character \(\chi\) of \(O/I\) let \(v_i\in[-1/2,1/2)\) be the centered argument of \(\chi(\alpha^i)\), in turns, for \(0\le i<L\). Record the \(L-d\) integers \(c_i=\sum_{j=0}^d P_j v_{i+j}\), where \(P_j=[T^j]P\). The values are integral because \(P(\alpha)=0\). Two characters with identical records have differences \(u_i\) of their centered arguments satisfying the rational recurrence \(P\) throughout the window, with \(|u_i|\le1\).

Write \(K=\mathbb Q(\alpha)\). The first \(d\) values uniquely determine \(y\in K\) by \(u_i=\operatorname{Tr}(y\alpha^i)\) since the trace pairing is nondegenerate. The recurrence continues this equality through \(L-1\). Modulo \(\mathbb Z\), the first \(d\) equations identify the character difference on all of \(O\). Thus \(\operatorname{Tr}(yI)\subset\mathbb Z\), and the ideal property gives \(yI\subset O^\vee\), the trace dual. Monic Lagrange interpolation gives \(O^\vee=P'(\alpha)^{-1}O\): the pairings \(\operatorname{Tr}(\alpha^i/P'(\alpha))\) are zero for \(0\le i<d-1\), one at \(i=d-1\), and integers thereafter by recurrence. The resulting power-basis pairing matrix is integral with determinant \(\pm1\).

If \(y\ne0\), put \(z=P'(\alpha)y\). Since \(zI\subset O\), its index is \(Q|N(z)|\), a positive integer. But inversion of the Vandermonde matrix on the first \(d\) moments gives
\[
 |\sigma z|=\left|\sum_{i<d} [T^i]\frac{P(T)}{T-\sigma\alpha}\ u_i\right|
        \le\prod_{\tau\ne\sigma}(1+|\tau\alpha|).
\]
The last \(d\) moments give the same bound for \(|\sigma(z\alpha^{L-d})|\). Multiplication over embeddings, taking the better bound at each place, gives
\[
                   |N(z)|\le B^{d-1} e^{-(L-d)H}<1/Q.
\]
This contradiction proves \(y=0\) and injectivity of the record. In particular only the trivial character has all carries zero.

Let \(s\) be the number of positions with \(|v_i|\ge1/(2A)\). All carries outside the \(d+1\) backward shifts of these positions vanish, and each remaining carry has magnitude at most \(A/2\). The number of characters at each \(s\) is consequently at most \(\binom Ls D^s\). Their fair Fourier products have modulus at most \(w^s\). Since multiplication by \(\alpha^L\) permutes the nontrivial characters, Hölder on the \(k\) disjoint \(L\)-blocks gives
\[
        \sum_{\chi\ne1}|\widehat\mu_{kL}(\chi)|
        \le \sum_{\chi\ne1}|\widehat\mu_L(\chi)|^k
        \le (1+D w^k)^L-1.
\]
Fourier inversion proves (1). Restoring further independent bits preserves the pointwise estimate.

## A matching scalar-modulus obstruction in total variation

Let \(\phi=(1+\sqrt5)/2,\ \phi'=(1-\sqrt5)/2\), take \(m=2s\) with \(s\) odd, and set \(\ell_s=\phi^s+(\phi')^s\), a Lucas integer. For \(m\to\infty\),
\[
 I_m=(\phi^m-1)=\ell_s O,\qquad Q_m=\ell_s^2\asymp\phi^m.
\]
The equality follows from \((\phi')^s=-\phi^{-s}\) and \(\phi\) being a unit. For some fixed \(c>0\), the total-variation distance of the fair sum in \(O/I_m\) from uniform tends to one at every width \(n\le c m\ln m\). Thus the worst scalar moduli at this fixed source require order \(\ln Q_m\,\ln\ln Q_m\), even for total variation.

Write \(e(x)=e^{2\pi i x}\) and let \(\chi_i(z)=e(\operatorname{Tr}(\phi^i z/(\phi^m-1)))\). This orbit of characters has length exactly \(m\) for all sufficiently large \(m\). Its length divides \(m\). Any smaller length \(v\) is at most \(m/2\) and would entail \(P'(\phi)(\phi^v-1)/(\phi^m-1)\in O\). Its nonzero absolute norm is \(O(\phi^{-m/2})\), impossible. In particular the \(m\) characters are distinct and nontrivial.

Put \(g(x)=(1+e(x))/2\). Over one period the mean of each \(\chi_i\) is the same number \(a_m=\prod_{j=0}^{m-1}g(h_j)\), where
\[
 h_j=\frac{\phi^j}{\phi^m-1}+\frac{(\phi')^j}{(\phi')^m-1},
 \qquad |h_j|\le C(\phi^{-(m-j)}+\phi^{-j}).
\]
Its magnitude tends to a constant \(\delta>0\). At fixed \(j\) on the left \(h_j\to-(\phi')^j\); at fixed distance \(l=m-j\ge1\) on the right \(h_j\to\phi^{-l}\). None of these limits is a half-integer modulo one. The tail of \(\sum_j-\ln|\cos(\pi h_j)|\) outside both fixed end windows is uniformly summable and tends to zero as the windows grow, by the geometric bound on \(|h_j|\). The limiting product is therefore positive.

Take \(F=\sum_{i=0}^{m-1}\chi_i\). Its uniform mean is zero and its uniform second moment is \(m\). Under the \(km\)-site fair law its mean is \(m a_m^k\). We bound its variance for \(k=O(\ln m)\). For any \(u,v\),
\[
          |g(u-v)-g(u)\overline{g(v)}|=|\sin(\pi u)\sin(\pi v)|.
\]
Telescoping the one-period products for two characters at cyclic separation \(h\) bounds the difference from \(|a_m|^2\) by \(C m\phi^{-\operatorname{dist}(h,m\mathbb Z)}\). Indeed \(|\sin(\pi h_j)|\ll\phi^{-\operatorname{dist}(j,m\mathbb Z)}\), and the two distances to the centers sum to at least their separation. Taking \(k\)-th powers costs at most a factor \(k\). The total contribution of the covariances at separation exceeding \(D_0\ln m\) is \(O(1)\) for sufficiently large absolute \(D_0\). The other \(O(m\ln m)\) ordered pairs have bounded covariance. Consequently the variance of \(F\) is \(O(m\ln m)\).

Choose \(c>0\) small enough that at \(k=\lceil c\ln m\rceil\) one has \(m^2(\delta/2)^{2k}\gg m\ln m\), with the ratio tending to infinity. The event \(|F|>\tfrac12 m|a_m|^k\) has probability tending to zero under uniform and to one under this fair law, by the two variance bounds. Convolution with further independent bits contracts total variation, so the conclusion holds at every shorter width as well.

## Consequence at the original prime width

At every sufficiently large prime admitting \(\phi\) as a reduced root \(x\), set \(n=\lceil\log_2p\rceil\). A nonzero signed difference on this window has nonzero absolute norm at most \(n^2\phi^{n-1}<p\). It follows that its native endpoint is exactly determined by its measured residue at \(x\). This gives a deterministic reading in every \(O/I\) from the same prime endpoint. Such primes with \(\operatorname{ord}_p(x)>\sqrt p\) have positive lower dyadic density. [Degree-one high-order count](the-fair-binary-rate-forced-by-the-whole-primitive-return-spectrum.md#erasures-on-the-original-coordinates)

For every joint quotient with \(\ln Q=o(n/\ln n)\), (1) now gives relative pointwise error \(o(1)\), uniformly over these quotients at any prescribed upper bound of this order. Conversely at every one of those original marks choose \(m=2s\sim C n/\ln n\), \(s\) odd and \(C\) sufficiently large. The reading in the scalar quotient \(\ell_s O\), whose log index is then \(\asymp n/\ln n\), has total-variation distance tending to one. This is a sharp change of scale over auxiliary ideal readings of the fixed golden source; its original fair entropy rate is bounded above by \(\ln\phi\) by the native support box. At fixed Lehmer's unit the all-ideal upper also holds, together with the stronger exact marginal conclusions at two dyadic places. The constants in (1) depend on the minimal polynomial; the proof does not give a uniform positive entropy rate across small-measure units. [Exact and approximate dyadic readings](what-dyadic-reductions-of-one-actual-binary-word-can-detect.md)
