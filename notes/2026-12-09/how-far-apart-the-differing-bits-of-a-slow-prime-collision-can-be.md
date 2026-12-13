# How far apart the differing bits of a slow prime collision can be

Let \(n=\lceil\log_2 p\rceil\), let \(x\in\mathbb F_p^\times\) have order greater than \(\sqrt p\), and let \(v=-n^{-1}\ln c_n(x)\), where \(c_n(x)\) is the probability that two independent ordinary fair binary words have the same endpoint. Along any sequence with \(v\to0\), the following bounds hold simultaneously for every collision in every interval of at most \(C_0 n\) sites, for each fixed \(C_0\). The displayed constants are absolute once the sequence has progressed sufficiently far.

Suppose two distinct words with the same endpoint differ at \(K\) sites. Let \(L\) be the distance from the first differing site to the last, \(g\) the smallest gap between consecutive differing sites, and \(g_e\) the larger of the two end gaps. Then
\[
       g/L\le C K v^2,\qquad g_e/L\le C K\ln(K-1)v^2.                 \tag{1}
\]
At the indicated orders a collision has \(K\ge3\). The second inequality improves the previously exponential dependence on arity in the degree-free square-root bound. For a fixed positive relative end gap, the elementary single-house bound already gives the stronger exponential lower bound on arity in \(1/v\). The gain in (1) occurs when the relative gap also tends to zero. [Earlier end-spacing and span estimates](a-mahler-gap-from-the-end-spacing-of-a-binary-return.md)

## A forced prime power at a native unit

Take any nontorsion unit \(\alpha\) of degree \(d\) and logarithmic Mahler measure \(H\). Let \(W\) be a normalized signed return of span \(L\), with \(K\) nonzero terms. A stronger version permits an auxiliary nonzero integral polynomial \(B\) with only roots of unity or zero as roots. Put \(F=BW\), remove its initial monomial, and set \(A=\max_{|z|=1}|F(z)|\), \(L_F=\deg F\) and \(\mu=L_F H/d\). Then
\[
 \frac{g}{L_F}(1-3H)_+^2\le C A H^2,\qquad
 \frac{g_e}{L_F}(1-3H)_+^2\le C A\ln(K-1) H^2.                    \tag{2}
\]
If \(A\mu\le e^{-4}\), one may replace \(A\) in both bounds by \(1\).

Indeed, every prime \(q\) satisfying \(q\mu<\ln(q/A)\) forces \(F(\alpha^q)=0\). Frobenius makes this value a multiple of \(q\) in the ring of integers. A nonzero such value has absolute norm at least \(q^d\). The circle maximum bound inside the unit circle, and the same bound for the reversed polynomial outside, give instead
\[
       |N(F(\alpha^q))|\le A^d \exp(qL_FH)<q^d.
\]
Since \(\alpha^q\) is nontorsion, \(W(\alpha^q)=0\) follows. Call such primes forced, and admit \(q=1\) as well. For the end gap reverse the word and pass to \(\alpha^{-1}\) if its larger gap is at the constant end. Reversing the filter preserves \(A,L_F,H\). Write \(\rho>1\) for the largest conjugate modulus in the chosen orientation. At every admitted \(q\), division by the leading monomial gives \(qg_e\ln\rho\le\ln(K-1)\). Using *all* gaps, the absolute sum of the lower terms is at most \(\sum_{j=1}^{K-1}\rho^{-qgj}\), so \(qg\ln\rho<\ln2\). The radial capacity inequality \((1-3H)_+^2\le10 d H\ln\rho\) now gives the two right sides in (2) with \(10/(q\mu)\) in place of \(C A\), and with the extra factor \(\ln2\) in the first. [One-sided radial capacity bound](../../solved-conjectures/research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md)

When \(A\mu>e^{-4}\), use \(q=1\). Otherwise \(A\ge1\), and Bertrand's postulate supplies a prime between \(\lceil1/\mu\rceil\) and twice this integer. It has \(1\le q\mu<3\) and \(\ln(q/A)\ge4\), so it is forced. This proves (2) with, for example, \(C=10e^4\). Taking \(B=1\) uses \(A\le K\). If the signed word consists of \(s\) constant-sign runs of consecutive nonzero coefficients, taking \(B=1-T\) gives \(A\le2s\) and \(L_F=L+1\), even when the runs have unbounded length. The term \(\ln(K-1)\) in the isolated-end estimate still refers to the original word.

## All masks at the original prime

The every-prime fair-collision inverse supplies a single marked nontorsion unit factor with \(H\le(1+o(1))v\). At every sufficiently large mark on the sequence it divides every integer return of degree \(\le C_0 n\) with coefficient length at most \(v^{-3}\). Indeed the available cutoff on the logarithm of the length is \(c\ln(1/v)/v\) for each fixed \(c<\ln(2)/2\). Translate the first differing bit to exponent zero and apply (2) to this single unit. For \(K>v^{-3}\), both right sides of (1) already exceed one. This proves (1) without a sparsity qualification on the input words. [All-return lift and explicit cutoff (4)](how-short-return-directions-bound-the-fair-binary-collision-probability.md)

Take any mask \(J\) of \(m\ge2\) sites with span \(L_0\le C_0 n\) and minimum spacing \(G\). Two distinct inputs in the same fiber have Hamming distance at least \(G/(C L_0 v^2)\). Consequently
\[
       G>CmL_0v^2\quad\Longrightarrow\quad |S_J(x)|=2^m.                \tag{3}
\]
More generally set \(t=\min(m,\lfloor G/(3 C L_0v^2)\rfloor)\). The Hamming balls of radius \(t\) about words in any one fiber are disjoint, since every pair in it would have distance greater than \(2t\). Hence with \(B_m(t)=\sum_{j=0}^t\binom mj\), every individual fair endpoint probability is at most \(1/B_m(t)\), and \(|S_J(x)|\ge B_m(t)\). All gap tests and choices of masks may be made after observing the multiplier. The conclusions concern the ordinary binary digits at their original sites.
