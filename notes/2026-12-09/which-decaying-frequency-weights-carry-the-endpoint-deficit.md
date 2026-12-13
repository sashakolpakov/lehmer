# Which decaying frequency weights carry the endpoint deficit

Fix an irreducible nontorsion algebraic unit with minimal polynomial \(P\) and \(H=\ln M(P)<\ln2\). Let \(x\) be any root modulo an odd prime and \(n=\lceil\log_2p\rceil\). Define
\[
 \chi(h)=\prod_{i<n}\frac1{2-\cos(2\pi hx^i/p)},\quad
 Z_p=\frac1p\sum_h\chi(h),\quad
 \rho(h)=\frac{\chi(h)}{p Z_p},\quad E(h)=-\ln\chi(h).
\]
Write \(b(h)=1-\cos(2\pi h/p)\). The endpoint count deficit equals \(\sum_h b(h)\rho(h)\), and tends to \(e^{g}-1>0\) along the reducing primes, where \(g\) is the limiting native resolvent rate. These weights are the Fourier eigenvalues of the product of the commuting additive resolvents on \(C_p\). They are real and positive. [Two-count identity and endpoint limit](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md)

Suppose \(g<H\). At **every** sufficiently large reducing prime, there are constants \(0<\ell_P<t_P\le 2\ln3\) and \(d_P>0\) depending on the source such that
\[
 \sum_{\substack{\ell_P n\le E(h)\le t_P n\\ b(h)\ge d_P}}
                   b(h)\rho(h)\ \ge d_P .                              \tag{1}
\]
At least \((d_P/2)p Z_p e^{\ell_P n}\) different frequencies contribute to this band. Each of their unnormalized weights is at most \(e^{-\ell_P n}\). This proves directly that an increasing number of individually vanishing terms can carry a positive part of the endpoint loss. The hypothesis \(g<H\) holds for every hyperbolic source, meaning that every conjugate has modulus different from one. The proof of strictness uses summable homoclinic orbits. [Strict pressure inequality](a-single-frequency-bound-for-two-weighted-relation-counts.md)

For sufficiently small \(H\), one can take \(t_P=C H^{-1}\exp(-B(H)L/H)\), where \(L=\ln((2+\sqrt3)/2)\) and \(B(H)\to5/\mathrm e\). At every fixed source, including those with \(g=H\), the upper cutoff alone still captures the positive mass in (1), with the lower cutoff replaced by zero. The lower cutoff in (1) is allowed to depend on \(P\).

## Bounding the two tails

For a positive integer \(s\), put \(g_s=-\lim_{N\to\infty}N^{-1}\ln Z_N[f^s]\) in the native group. The zero-return probabilities are supermultiplicative, so this limit exists. All \(g_s\le H\) by the embedding-box count for sums of \(s\) independent geometric digits per site. The pressure bound applied to \(f^s\) with total heat parameter \(sL\) gives \(g_s\to H\) as \(s\to\infty\). [Heat comparison and embedding boxes](how-flat-the-resolvent-count-is-at-interior-powers.md)

At the natural width, \(n^{-1}\ln Z_{n,p}[f^s]\to-g_s\) for each fixed positive integer \(s\). Indeed truncate the \(2sn\) independent nonnegative geometric digits used to test a collision at \(A n\), with \(A\) a sufficiently large constant depending on \(s\). The discarded probability is at most \(2sn\alpha^{An}\), \(\alpha=2-\sqrt3\). A nonzero truncated native difference has absolute norm at most \((2s A n^2)^d e^{nH}<p\) eventually, where \(d=\deg P\). Hence it cannot vanish at \(x\). The additive truncation error can be made \(o(3^{-sn/2})\), which is smaller than the return mass. Equivalently the collision includes the event that each of the \(sn\) pairs of digits is equal. This applies to all roots above all sufficiently large reducing primes.

If \(g<H\), choose \(s>1\) with \(g_s>g\) and put \(\ell_P=(g_s-g)/(2(s-1))\). Then
\[
 \rho\{E\le n\ell_P\}
 \le e^{(s-1)n\ell_P}\frac{Z_{n,p}[f^s]}{Z_p}
 =\exp[-n(g_s-g)/2+o_P(n)] .
\]
Since \(b\le2\), these weights contribute vanishing total endpoint loss. Take \(d_P=(e^g-1)/8\). The modes with \(b(h)<d_P\) contribute at most \(d_P\). The bound \(E\le n\ln3\) already gives (1), and each allowed term is at most \(2e^{-\ell_P n}/(pZ_p)\). In particular the number of contributing modes grows exponentially since \(\ln(pZ_p)/n\to\ln2-g>0\).

For the smaller upper cutoff, \(E\le\sum_{i<n}(1-\cos(2\pi h x^i/p))\). At fixed \(P\) the limsup of its \(\rho\)-mean divided by \(n\) is \(O(\exp[-B(H)L/H])\). This follows by averaging the finite-width estimate (6) in the interior-count proof, dropping the bounded number of sites at each fixed depth and then sending that depth to infinity. As \(e^g-1\asymp H\) for small \(H\), Markov's inequality shows that \(E>n t_P\) contributes at most \(d_P\) to the endpoint deficit for a sufficiently large absolute \(C\). This upper-tail step uses only the fixed-source endpoint limit. [Exponential bound at every interior power](how-flat-the-resolvent-count-is-at-interior-powers.md)

One can further divide the band in (1) into unit intervals for \(E\). Some integer \(j\in[\lfloor \ell_Pn\rfloor,\lceil t_Pn\rceil]\) then has at least \(c_P p Z_p e^j/n\) modes with \(e^{-(j+1)}<\chi(h)\le e^{-j}\) and \(b(h)\ge d_P\), with an immaterial choice of endpoint convention. These are counts in individual annuli of the resolvent product. Equation (1) supplies a fixed-source positive limit inferior. The high-order finite-group problem requires a positive lower bound independent of the source.
