# What the circle norm of the first binary return forces

Let \(\alpha\) be a nontorsion algebraic unit of degree \(d\) and logarithmic Mahler measure \(H\). Suppose the first repeated binary endpoint occurs at width \(\ell\). Normalize a shortest signed return \(W\) to have nonzero constant term, degree \(L=\ell-1\), and leading coefficient one. Put
\[
 K=\#\operatorname{supp}W,\qquad B=\max_{|z|=1}|W(z)|,\qquad
 R=L/d,\qquad \delta=R-1 .
\]
Here \(1\le R\) and \(\sqrt K\le B\le K\), by Parseval and the triangle inequality. All estimates hold for each choice of \(W\) in the first width. The coefficient-length estimate in the archive already gives \(RH\max\{K,R\ln^2(2R)\}\gg1\). The refinement below uses the actual circle norm, which can be substantially smaller than \(K\). [Arity and relative width, (1)–(5)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-signs-a-relation-of-bounded-relative-width-must-use.md) · [The two first-repeat traces](recovering-the-full-mahler-infimum-from-the-first-binary-repeat-in-a-prime-cycle.md)

## How many Frobenius tests can vanish

For any finite set \(\mathcal P\) of primes exceeding \(B\), write \(m=|\mathcal P|\). Then
\[
        m^2>\delta(m+K-2)
        \quad\Longrightarrow\quad
        RH\ \ge\ \min_{p\in\mathcal P}\frac{\ln(p/B)}p .                 \tag{1}
\]
In particular, for an absolute sufficiently large \(C\), set
\[
 h=1+\delta+\sqrt{\delta K},\qquad T=C\max\{B,h\ln(2+h)\}.
\]
One has \(RH\ge\ln(T/B)/(2T)\). The prime number theorem on \([T,2T]\) gives more than \(\delta+\sqrt{\delta K}\) primes, increasing \(C\) for bounded arguments.

Indeed a shortest relation has no nonempty proper zero subsum: one of that subsum and its nonempty zero complement omits an end of the word. Divide the positive exponents by their gcd \(g\) and write \(W(T)=f(T^g)\), \(\gamma=\alpha^g\), \(N=L/g\), \(d'=\deg\gamma\), \(H'=\ln M(\gamma)\). Then \(N/d'\le R\) and \(NH'/d'=RH\). The coefficients, indecomposability and circle norm are preserved. Write \(e_p=[\mathbb Q(\gamma):\mathbb Q(\gamma^p)]\). The joint power-degree lemma for an indecomposable relation with exponent gcd one gives \(\sum_p(e_p-1)\le K-2\). If \(f(\gamma^p)=0\) at all \(m\) primes, their distinct minimal polynomials divide \(f\). They are also distinct from the minimal polynomial of \(\gamma\), since their positive absolute Weil heights are different. The latter already occupies \(d'\) degrees, leaving
\[
        \sum_{p\in\mathcal P}\frac1{e_p}
          \le N/d'-1\le\delta,\qquad
        \sum_{p\in\mathcal P}\frac1{e_p}
          \ge\frac{m^2}{m+K-2}
\]
by Cauchy–Schwarz. This contradicts the premise in (1). [Joint power-degree lemma and its connected-tensor proof](../../solved-conjectures/research/lehmer-mahler-measure/how-many-signs-a-relation-of-bounded-relative-width-must-use.md#normalization-and-degrees-of-powers)

At a surviving prime, \(f(\gamma^p)\) belongs to \(p\mathcal O_{\mathbb Q(\gamma)}\) and is nonzero. Its norm has absolute value at least \(p^{d'}\). The maximum modulus principle on \(f\) in the disk and on its reversal outside gives \(|f(z)|\le B\max(1,|z|)^N\). Thus this norm is at most \(B^{d'}\exp(pNH')\), proving (1).

The numerical coefficient improves when few primes can fail the test. Consider any sequence with \(B\to\infty\). Then
\[
 \liminf RHB\ \ge\ 1/\mathrm e                                             \tag{2}
\]
whenever \(\delta+\sqrt{\delta K}=o(B/\ln B)\). In particular (2) holds without field assumptions when \((R-1)\ln^2(2K)\to0\), including at the minimum possible width \(\ell=d+1\). It also holds if the source is power-stable and \(R=o(B/\ln B)\), where power-stable means that all positive powers generate its full field. This includes Salem numbers since their sole expanding conjugate is the only conjugate mapping to its positive power. In the power-stable case each of the distinct minimal polynomials of \(\alpha^p\) occupies \(d\) degrees of the original word; at most \(\lfloor R-1\rfloor\) primes can vanish. As another sufficient condition, in the original width there may be several returns of circle norm at most \(B\) whose common divisor has just the one nontorsion irreducible factor \(P_\alpha\). Then at every \(p\) one of these words survives, independently of the power fields. Here \(B\) can be taken as their largest circle norm.

To prove (2), fix a small \(\varepsilon>0\). There are \(\gg_\varepsilon B/\ln B\) primes in \([(\mathrm e-\varepsilon)B,(\mathrm e+\varepsilon)B]\), more than the possible exceptions under each hypothesis. Use the best surviving norm test and let \(\varepsilon\downarrow0\). The constant \(1/\mathrm e\) is the maximum of \(\ln t/t\) for \(t>1\). No optimality over algebraic units is asserted. More generally the coefficient-count bound \(B\le K\) in (1), tested on the same interval with \(K\) in place of \(B\), gives \(\liminf RHK\ge1/\mathrm e\) whenever \(K\to\infty\) and \(R=o(K/\ln^2 K)\).

## Restricted first-repeat traces

Fix \(R_0,C_0\) and \(b>0\). In either first-repeat trace retain labels having a first word with \(R\le R_0,\ K\le C_0[\ln(2+\ell)]^b\) and \(B\le C_0\sqrt K\). For large \(a\) the restricted trace satisfies
\[
 G_{\rm res}(a)\ \ll\
 \exp\!\left[-c\,a\,
   \frac{\ln\ln\ln a}{(\ln a)^{b/2}\ln\ln a}\right].                    \tag{3}
\]
If the labels are power-stable, or if \((R-1)\ln^2(2K)\) stays bounded by a fixed constant, the sharper upper bound is \(\exp[-c a/(\ln a)^{b/2}]\). Constants may depend on the displayed fixed bounds. In particular both estimates improve on the general Dobrowolski decay for \(b<6\). Without a circle-norm restriction the earlier coefficient-count estimate gives the bound \(\exp[-c a/(\ln a)^b]\), which improves on Dobrowolski for \(b<3\).

To see (3), for large \(K\) take \(T=C_{R_0,C_0}\sqrt K\ln K\) in (1). A surviving dyadic prime gives \(H\gg\ln\ln K/(\sqrt K\ln K)\). At bounded \(K\), (1) gives a fixed positive lower bound. In either sharper case one can take \(T=C'\sqrt K\), since then \(\delta+\sqrt{\delta K}\ll\sqrt K/\ln K\) or there are at most \(R_0\) exceptions. Choose \(C'\) large relative to the constants to obtain \(H\gg 1/\sqrt K\). In the trace series, split at \(\ell=a\). Through that width substitute \(K\ll[\ln(2+a)]^b\) in the height bounds, using eventual monotonicity of the lower envelope. The larger widths cost only \(\sum_{j>a} j(3/4)^j\). For the widened digit cap the Laplace exponent is \(\min(1,H/\ln2)\); for the ordinary bits the uniform native binary support theorem bounds it below by \(0.44\min(1,H/\ln2)\). Thus the same decay rate bound holds for either trace. At each fixed cutoff there are finitely many signed words and irreducible factors, so the same prime-limit proof applies if one tests the actual first-return words and the unique noncyclotomic factor marked there, discarding the finitely many coincidences between candidate factors at the cutoff. [Prime limit and uniform tail of the original trace](recovering-the-full-mahler-infimum-from-the-first-binary-repeat-in-a-prime-cycle.md#a-uniform-tail-and-a-prime-average-at-each-fixed-first-repeat)

## A uniform bound from relative Dobrowolski

Fix \(R\le R_0\). For every shortest word as above,
\[
 RH\gg_{R_0}\frac1{\max\{B,\ln\ln(5d)\}}.                              \tag{4}
\]
If \(B/\ln\ln(5d)\to\infty\), then \(\liminf RHB\ge1/\mathrm e\). No hypothesis on the degrees of the powers of \(\alpha\) is needed.

Use the compressed root \(\gamma\) from (1). Put \(E=\mathbb Q(\gamma)\), \(L_0=E\cap\mathbb Q^{\rm ab}\), \(A=[L_0:\mathbb Q]\), \(D=[E:L_0]=d'/A\). The unconditional Theorem 1.3 of Amoroso and Delsinne, with base field \(\mathbb Q\) and an unspecified positive absolute constant, gives
\[
 h_{\rm Weil}(\gamma)\gg
      \frac{(\ln\ln(5D))^3}{D(\ln(2D))^4}.
\]
The theorem assumes a nonzero algebraic number outside the roots of unity and an abelian extension of the base field. Its constant depends only on the base field. In particular it is absolute for every \(L_0\) used here. Since \(H'=d'h_{\rm Weil}(\gamma)\), this gives \(A\ll H'(\ln(2d'))^4\), including \(D=1\). The earlier unconditional Theorem 1.1 of Amoroso and Zannier independently gives \(A\ll H'(\ln(2d'))^{13}\) under the same hypotheses. Either estimate suffices. For \(H>1\) the assertions follow directly. For \(H\le1\) we have \(H'\le RH\le R_0\) and hence \(\ln A\ll_{R_0}1+\ln\ln(5d)\). [Amoroso and Delsinne, *Diophantine Geometry*, CRM Series 4 (2007), pp. 1–24](https://iris.unito.it/handle/2318/1944871) · [Theorem 1.3, authors’ final manuscript](https://iris.unito.it/retrieve/2342a197-c1ea-4cca-9494-25db736adef5/RelativoII16.pdf#page=3) · [Amoroso and Zannier, *Annali della Scuola Normale Superiore di Pisa* 29 (2000), pp. 711–727](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/)

For any prime \(p\), the case \(e_p=p\) would split the compressed relation into zero subsums by its exponent classes modulo \(p\). At least two classes are occupied because the constant term is nonzero and the exponent gcd is one. Thus whenever \(e_p>1\), the polynomial \(T^p-\gamma^p\) is reducible over \(\mathbb Q(\gamma^p)\). The prime-degree binomial criterion gives \(\lambda\in\mathbb Q(\gamma^p)\) with \(\lambda^p=\gamma^p\). Then \(\gamma/\lambda\) has order \(p\) and lies in \(E\). For every finite set of degree-dropping primes their cyclotomic compositum lies in \(L_0\) and its degree is the product of \(p-1\) over that set. Hence at most \(\ln A/\ln(T-1)\) primes of \([T,2T]\), \(T>2\), can drop degree. Among all full-degree primes at most \(\lfloor\delta\rfloor\) can have \(f(\gamma^p)=0\), by the degree count preceding (1).

Take \(T=C_{R_0}\max\{B,\ln\ln(5d)\}\) with the constant sufficiently large. The prime number theorem on \([T,2T]\) leaves a surviving test and gives (4). On \([(\mathrm e-\varepsilon)B,(\mathrm e+\varepsilon)B]\) the number of possible exceptions is \(o(B/\ln B)\) under the stated growth hypothesis. Letting \(\varepsilon\downarrow0\) gives the coefficient \(1/\mathrm e\).

In either restricted first-repeat trace, \(R\le R_0\) and \(B\le C_0[\ln(2+\ell)]^t\) for fixed \(t>0\) now imply \(G_{\rm res}(a)\ll\exp[-c a/(\ln a)^t]\). Indeed \(d<\ell\), so the second term in the maximum in (4) is also \(O_t([\ln(2+\ell)]^t)\). The width split used for (3) applies verbatim. In particular the hypotheses of (3) alone give this bound with \(t=b/2\).
