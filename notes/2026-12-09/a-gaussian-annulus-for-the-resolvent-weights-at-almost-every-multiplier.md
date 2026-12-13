# A Gaussian annulus for the resolvent weights at almost every multiplier

At every odd prime \(p\) take \(n=\lceil\log_2 p\rceil\). For \(x\ne0\), let
\[
 \chi_x(h)=\prod_{i<n}f(hx^i/p),\quad f(t)=\frac1{2-\cos(2\pi t)},\quad
 E_x(h)=-\ln\chi_x(h),\quad b(h)=1-\cos(2\pi h/p).
\]
The positive numbers \(\chi_x(h)\) are eigenvalues of the product of the additive resolvents. Write \(\rho_x(h)=\chi_x(h)/\sum_k\chi_x(k)\). The actual count deficit \(1-C_n(1)/C_n(0)\) equals \(\sum_h b(h)\rho_x(h)\). Set
\[
 \alpha=2-\sqrt3,\qquad c=1/\sqrt3,\qquad
 \mu=2\ln(1+\alpha),\qquad
 \sigma^2=2\sum_{j\ge1}\alpha^{2j}/j^2>0,\qquad
 U_x(h)=\frac{E_x(h)-n\mu}{\sigma\sqrt n}.
\]
There is an exceptional set of at most \(p^{\log_2\sqrt3+o(1)}\) multipliers at each prime. Uniformly outside it, for every fixed real \(A<B\),
\[
 \sum_{A\le U_x(h)\le B} b(h)\rho_x(h)
   \longrightarrow (\sqrt3-1)\,[\Phi(B)-\Phi(A)],                        \tag{1}
\]
where \(\Phi\) is the standard normal distribution function. Under \(\rho_x\) itself, the mass of this band tends to \(\Phi(B)-\Phi(A)\).

The number \(N_x(A,B)\) of frequencies in the band satisfies
\[
 \ln N_x(A,B)=\ln p+n\ln c+n\mu+\sigma B\sqrt n+o(\sqrt n).              \tag{2}
\]
Thus the log count is determined even at the \(\sqrt n\) scale, around the exponential rate \(\ln 2-\ln\sqrt3+\mu\) per site. Every unnormalized summand \(\chi_x(h)\) in this annulus tends to zero at rate \(e^{-\mu n+O_{A,B}(\sqrt n)}\). Its total normalized endpoint contribution has the strictly positive limit (1). For instance the annulus within one standard deviation of \(n\mu\) contributes about \(68.27\%\) of the endpoint deficit. The exceptional set may contain high-order multipliers with arbitrarily small deficit.

## Counting tapes without factoring a field polynomial

For real \(s\) near one, let \(a_s(j)\) be the Fourier coefficients of \(f^s\) on the circle and put \(c_s=a_s(0)\). They are the probabilities of an integer random variable \(J_s\). Indeed \(\ln f=2\sum_{\ell\ge1}(\alpha^\ell/\ell)(\cos(2\pi\ell t)-1)\) gives a compound Poisson law for every \(s>0\). Its probabilities have a uniform exponential tail on a compact interval about one, since its moment generating function is bounded there at both signs of a fixed positive argument. In particular \(c_1=c\) and \(a_1(1)=c\alpha\). [Geometric-digit kernel](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md#counting-one-coefficient-of-an-integer-relation)

Let \(T_x(s,j)=p^{-1}\sum_h\chi_x(h)^s\cos(2\pi jh/p)\). It is the probability that \(\sum_{i<n}J_{s,i}x^i=j\bmod p\) for independent copies. The literal tape \((j,0,\ldots,0)\) has mass \(a_s(j)c_s^{n-1}\) at every mark. If another tape defines the constant polynomial \(j\) modulo \(p\), some coefficient differs from its literal value by at least \(p\), costing \(O(n e^{-c_0p})\) for \(j=0,1\). Every remaining tape minus \(j\) defines a nonzero field polynomial of degree \(<n\), so it has at most \(n-1\) roots. Hence
\[
 0\le \frac1{p-1}\sum_{x\ne0}\big[T_x(s,j)-a_s(j)c_s^{n-1}\big]
 \le\frac{n-1}{p-1}+O(n e^{-c_0p}).                                      \tag{3}
\]

Test \(s=1-\theta/\sqrt n\) at all rational \(\theta\) with numerator of absolute value at most \(\ln n\) and positive denominator at most \(\ln n\), including zero. Here \(c_s^n=c^n\exp[O(\sqrt n\ln n)]\) uniformly by smoothness. Markov's inequality in (3), at error \(c_s^n/n\), followed by a union bound for both \(j\)'s and these parameters, gives a single exceptional set of cardinality at most \(c^{-n}\exp[o(n)]=p^{\log_2\sqrt3+o(1)}\). Off that set,
\[
 T_x(s,0)=c_s^n(1+O(1/n)),\qquad
 T_x(s,0)-T_x(s,1)=c_s^n\left(1-\frac{a_s(1)}{c_s}+O(1/n)\right).
\]
The second parenthesis tends to \(1-\alpha=\sqrt3-1\) for \(s\to1\). At \(s=1\) it is the numerator for the endpoint deficit after division by \(T_x(1,0)/c^n\).

## The energy and its variance

Let \(\psi(s)=\ln c_s\). Under the circle probability measure \(f(t)\,dt/c\), the function \(V=-\ln f\) has mean \(-\psi'(1)\) and variance \(\psi''(1)\). This measure is the Poisson kernel at \(\alpha\), seen as the image of uniform \(z\) on the unit circle under \(w=(z+\alpha)/(1+\alpha z)\). Then
\[
 V=2\ln(1+\alpha)-2\ln|1+\alpha z|.
\]
The last logarithm has mean zero. Its absolutely convergent cosine series and orthogonality give precisely the \(\mu\) and \(\sigma^2\) above.

Under \(\rho_x\), the moment generating function of \((E_x-n\mu)/\sqrt n\) at each fixed rational \(\theta\) is \(e^{-\theta\mu\sqrt n}T_x(1-\theta/\sqrt n,0)/T_x(1,0)\). The bounds from (3) and the Taylor expansion of \(\psi\) give the limit \(e^{\theta^2\sigma^2/2}\). Under the probability proportional to \(b(h)\rho_x(h)\), replace \(T_x(s,0)\) in both places by \(T_x(s,0)-T_x(s,1)\). The two extra factors approach the same positive value. Rational arguments suffice since the two-sided exponential moments at any larger rational arguments bound tails and ensure uniform integrability. Any weak subsequential limit has the Gaussian moment generating function by continuity and uniqueness. This reasoning along every sequence of nonexceptional marks proves uniform convergence for the indicated fixed bands. It proves (1) after restoring the total mass \(1-\alpha+o(1)\).

Finally \(N_x(A,B)=p T_x(1,0)\sum_{A\le U_x\le B}e^{E_x(h)}\rho_x(h)\). The summand exponent is at most \(n\mu+\sigma B\sqrt n\). For any \(0<\varepsilon<B-A\), the subband \([B-\varepsilon,B]\) has limiting probability strictly positive and exponent at least \(n\mu+\sigma(B-\varepsilon)\sqrt n\). Since \(T_x(1,0)/c^n\to1\), taking the two limits in this order gives (2). The same formula holds when frequencies are counted with multiplicity \(b(h)\) as a real weight, using (1).

## Narrow annuli with a growing number of terms

Fix any widths \(w_n\to\infty\) with \(w_n=o(\sqrt n)\). For each such choice the exceptional set still has size at most \(p^{\log_2\sqrt3+o(1)}\). Uniformly over the remaining marks and over \(z\) in any fixed compact real interval, put \(J_{n,z}=[n\mu+\sigma z\sqrt n,n\mu+\sigma z\sqrt n+w_n)\). With \(\phi\) the standard normal density, one has
\[
 \sum_{E_x(h)\in J_{n,z}} b(h)\rho_x(h)
 =(\sqrt3-1)\phi(z)\,\frac{w_n}{\sigma\sqrt n}(1+o(1)).                 \tag{4}
\]
For the ordinary \(\rho_x\)-mass the formula holds with prefactor one. Thus each narrow annulus carries a vanishing share of the endpoint loss. A fixed central Gaussian band contains order \(\sqrt n/w_n\) adjacent such annuli, whose shares sum to the positive limit in (1).

Here the root-count comparison can be used at complex \(s=1+iv\). In the compound Poisson expansion the absolute Fourier coefficients are bounded by \(e^{L(|s|-1)}\) times the probabilities of the real compound Poisson law with parameter \(|s|\), where \(L=2\sum_{j\ge1}\alpha^j/j\). The majorant has uniformly exponential tails for \(|v|\le1\). By taking absolute values tape by tape, (3) now bounds the mark mean of the absolute discrepancy from \(a_s(j)c_s^{n-1}\) by
\[
 e^{n L(|s|-1)}\left(\frac{n-1}{p-1}+O(n e^{-c_0p})\right)\qquad(j=0,1).
\]
Use \(|v|\le\tau_n=w_n^{-1/2}\), a mesh of step at most \(n^{-4}\) containing zero, and an additive tolerance \(c^n n^{-5}\). Markov and a union bound discard at most \(c^{-n}\exp[O(n/w_n)]\,n^{O(1)}\) marks. For any retained mark \(T_x(1,0)=c^n(1+O(n^{-5}))\). The \(v\)-derivatives of both the actual test and the independent-circle test have modulus at most \(n\ln3\) times their respective unweighted masses \(T_x(1,0)\) and \(c^n\), since \(0\le E\le n\ln3\). Interpolation therefore gives an error \(O(n^{-3})\) for the normalized characteristic functions of the two energy laws up to standardized frequency \(\sigma\tau_n\sqrt n\). This applies also to the \(b\)-weighted laws after division by their positive masses. In the independent comparison all phases have law \(f/c\), with the first phase reweighted by \(b\) for the endpoint test.

For clarity, apply the characteristic-function smoothing inequality against the standard normal. Near zero, the difference of the two centered normalized characteristic functions is bounded by \(\min(C n^{-3}, C\sqrt n\,|t|)\), giving \(O(n^{-3}\ln n)\) in the smoothing integral. For the independent model, the one-site Taylor expansion at zero gives log characteristic function \(-t^2/(2n)+O(|t|^3/n^{3/2})\) for a single centered, standardized site evaluated at \(t/\sqrt n\). Up to \(|t|\le\sigma\tau_n\sqrt n\), its \(n\)-fold product differs from \(e^{-t^2/2}\) by \(O(n^{-1/2}|t|^3e^{-c t^2})\). One separately reweighted bounded site adds \(O(n^{-1/2}|t|e^{-ct^2})\). The smoothing inequality gives Kolmogorov error \(O((\tau_n\sqrt n)^{-1})\) in both actual laws. This is \(o(w_n/\sqrt n)\), proving (4) by taking the difference of the distribution functions at the two ends. Using one-sided limits handles any mass at a band endpoint.

Fixed-width energy bins admit a count up to constants as well. Fix any \(0<\epsilon<1-\log_2\sqrt3\) and take a small constant \(\tau>0\) with \(L(\sqrt{1+\tau^2}-1)<\epsilon\ln2\). The same proof, decreasing \(\tau\) if needed for the single-site Taylor estimate, has Kolmogorov error \(O_\epsilon(n^{-1/2})\) off at most \(p^{\log_2\sqrt3+\epsilon}\) marks for all sufficiently large primes. Fix \(|z|\le K\). In the central range, all raw energy bins of any fixed sufficiently large width \(W=W(K,\epsilon)\) therefore have tilted mass bounded above and below by positive constants times \(1/\sqrt n\), in both laws. The Gaussian mass of such a bin is bounded below by \(c_K W/\sqrt n\), which absorbs the smoothing error. Unweighting the last bin of \([n\mu+\sigma A\sqrt n,n\mu+\sigma B\sqrt n]\) gives a lower count. Partitioning the whole band backwards in width-\(W\) bins and summing the upper counts against the factors \(e^{-jW}\) gives the matching upper count. Consequently
\[
 \ln N_x(A,B)=\ln p+n\ln c+n\mu+\sigma B\sqrt n
                    -\tfrac12\ln n+O_{A,B,\epsilon}(1) .
\]
For the endpoint-weighted count the same argument applies using the second tilted law. Fixed-width bins in this result are annuli with a fixed ratio of outer to inner radius.

There is also an angular version of (1) and (2). Under \(\rho_x\), the joint limit of \(U_x(h)\) and \(h/p\bmod1\) is an independent standard normal and a phase of density \(f(t)/c\). To see it, include the targets \(|j|\le\ln n\) in the real-parameter root count (3). The polynomial factor in the number of tests leaves the exceptional exponent intact. The mixed Fourier and Laplace moments tend to \(\alpha^{|j|}e^{\theta^2\sigma^2/2}\) in the unstandardized \(\sqrt n\) convention used in the proof. Symmetry handles the sine terms, and uniqueness on the circle times the real line follows by Fourier approximation and the preceding exponential moment bounds. Therefore a fixed positive-length angular arc captures its exact Poisson-kernel share of every fixed Gaussian band. Under \(b\rho_x\) the phase density acquires the factor \(b\). The log count (2) holds even when restricted to such an arc, by the same upper-slice argument. The angle here labels an additive character.

For fixed marked algebraic sources one can also obtain positive mass in an annulus under the source-specific condition \(g(P)<\ln M(P)\). It need not be the Gaussian annulus above. A source-independent estimate on the high-order exceptional multipliers would be needed to prove Lehmer's conjecture by the count-deficit test. [Fixed-source frequency band](which-decaying-frequency-weights-carry-the-endpoint-deficit.md)
