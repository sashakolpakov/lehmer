# Periodic sublists retaining nearly all logarithmic binary growth

Let \(\alpha\) be any nontorsion algebraic unit of degree \(d\) and \(H=\ln M(\alpha)\). Write \(S_J\) for its ordinary binary sums on a set of integer sites \(J\), and \(S_n\) for the sums on \([0,n)\). For \(0<\varepsilon<1/2\) and \(0<H\le c/\ln(2/\varepsilon)\), there is a partition of the nonnegative integers into \(r\) periodic classes, each of density
\[
                         1/r\le C H\ln(2/\varepsilon).
\]
For each class \(J\), at every sufficiently large prime where the fixed unit reduces to \(x\), taking \(n=\lceil\log_2 p\rceil\) gives
\[
                |S_{J\cap[0,n)}(x)|\ge |S_n(x)|^{1-\varepsilon}.          \tag{1}
\]
The constants \(c,C>0\) are absolute. The threshold for \(p\) can depend on the source and \(\varepsilon\). The same classes work for all the reducing roots. In some regimes the ratio of the cardinalities can tend to zero despite (1).

## Factoring each class into independent lists

For any prescribed positive integer \(r\), choose \(k=re\) with \(e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]\). To obtain it, start at \(k_0=r\) and iterate \(k_{i+1}=r[\mathbb Q(\alpha):\mathbb Q(\alpha^{k_i})]\). The successive exponents divide one another, by induction using nested power fields, and are bounded by \(rd\). At stabilization \(\gamma=\alpha^k\) has logarithmic measure \(s=rH\). Partition each period of \(k\) sites into consecutive groups of size \(e\), and use the same groups in every period. A class has sites \(ki+be+j\), \(0\le j<e\), for one \(0\le b<r\). The powers \(1,\alpha,\ldots,\alpha^{e-1}\) are linearly independent over \(\mathbb Q(\gamma)\). Consequently the binary support cardinality of a class is exactly the product of the support cardinalities of its \(e\) lists of powers of \(\gamma\). [Power-field iteration and partition, proof of (7)](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#a-relative-error-bound-independent-of-the-degree)

Write \(b(\gamma)=\inf_{\ell\ge1}\ell^{-1}\ln|S_\ell(\gamma)|\), equal to the limiting rate by submultiplicativity. For absolute \(c_1,C_1>0\) at small \(s\), the binary count gives \(b(\gamma)\ge s(1-C_1 e^{-c_1/s})\), uniformly in the degree. Thus, with \(J_n=J\cap[0,n)\),
\[
 \ln |S_{J_n}|\ \ge\ |J_n|\,s(1-C_1 e^{-c_1/s}),\qquad
               \big||J_n|-n/r\big|\le e .                                 \tag{2}
\]
The first class has \(|J_n|\ge n/r\) even in the last incomplete period. Pick \(a=c_2/\ln(2/\varepsilon)\) and \(r=\lfloor a/H\rfloor\ge1\). Then \(a/2\le rH\le a\). With sufficiently small absolute \(c_2\), the relative rate loss in (2) is at most \(\varepsilon/4\). [Binary support estimate uniform in degree](../../solved-conjectures/research/lehmer-mahler-measure/feedback-signs-and-exponential-recovery-of-prescribed-factors.md)

The full count satisfies \(\ln|S_n|\le nH+d\ln(C_3n)\) by embedding-box norm packing. Every nonzero difference of two native sums has absolute norm at most \(n^d e^{(n-1)H}\), which is less than the reducing prime at its natural width for every sufficiently large \(p\) since \(H<\ln2\). This proves (1). Conversely any set of \(t\) original sites attaining (1) satisfies \(t\ln2\ge(1-\varepsilon)\ln|S_n|\). The native binary estimate at \(\alpha\) gives \(\ln|S_n|\ge nH(1-C_1e^{-c_1/H})\). Thus the minimal asymptotic density is bounded above and below by positive multiples of \(H\) for fixed \(\varepsilon\) near zero measure, in every signature.

There is a finite version for arbitrary additive quotients \(\pi\). Write \(T=n-|J_n|\), let \(Y=|\pi S_n|\), and define
\[
 \vartheta=\min\{1,\exp[\,|J_n|s(1-C_1e^{-c_1/s})-nH-d\ln(C_4 n)\,]\}.
\]
The full set plus the class set lies in the embedding box for digits \(0,1,2\) and has cardinality at most \(e^{nH}(C_4 n)^d\). The largest-fiber argument gives \(|\pi S_{J_n}|/Y\ge\vartheta\). At least \(\vartheta Y/(2-\vartheta)\) distinct endpoints extend at least \((\vartheta/2)2^T\) different bit assignments on the other sites. For moving degrees the term \(d\ln(C_4n)\) remains in this bound. At a fixed positive Salem source the separate two-stride construction replaces this loss of a fraction by a constant independent of the width. [Quotient and completion identities](how-few-sites-reach-a-positive-fraction-of-the-sums-at-a-salem-prime.md#passing-to-arbitrary-additive-images)
