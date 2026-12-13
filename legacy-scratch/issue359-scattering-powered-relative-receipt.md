# Taking powers of the relative scattering determinant

Internal proof receipt. Use the folded polynomial \(f_\rho\), phase \(s=\overline f_\rho/f_\rho\), Hankel operator \(\Gamma\), \(W=\Gamma\Gamma^*\), and tail projection \(Q=Q_k\) of (11) in the binary-occupancy manuscript. Write \(P=I-Q\), and take all finite-rank perturbation determinants on their natural ambient spaces. We have \(\|W\|<1\) and \(\operatorname{rank}W\le d\).

For every integer \(r\ge1\) define \(I^{[r]}=\ln\det(I-(QWQ)^r)-\ln\det(I-W^r)\). Then
\[
 0\le I_{\rho,k}-I^{[r]}\le \min(k,d)\ln r.
\]
Indeed, factor \(1-x^r=(1-x)g_r(x)\), where \(g_r(x)=1+\cdots+x^{r-1}\). The difference is the integral of \(N_W-N_{QWQ}\) against \(d\ln g_r\). Compression interlacing puts the integrand between zero and \(\min(k,d)\). The integrating measure has total mass \(\ln r\).

Set \(U=\Gamma^*\Gamma\) and \(B=P\Gamma(I-U)^{-1/2}\). The nonzero spectra of \(\Gamma^*Q\Gamma\) and \(QWQ\) agree, as do those of \(U\) and \(W\). Since \(I-\Gamma^*Q\Gamma=I-U+\Gamma^*P\Gamma\), determinant factorization and Sylvester's identity give
\[
 I_{\rho,k}=\ln\det_{\mathrm{ran}P}(I+BB^*),\qquad
 I+BB^*=P(I-W)^{-1}P|_{\mathrm{ran}P}.
\]
For each \(x\ge0\) we have \(1\le(1+x)^2/(1+x^2)\le2\). Applying this to the eigenvalues of \(BB^*\) gives
\[
 0\le2I_{\rho,k}-\ln\det(I+(BB^*)^2)\le k\ln2.
\]

The bare fourth moment of this positive port can grow quadratically at bounded normalized logarithmic determinant. For \(d\ge2\) let \(G_d(T)=T^d-\sum_{j=0}^{d-1}T^j\) and take \(k=d,\ \rho=e^{-1/d}\). Its unique positive root \(\beta_d\) lies in \((1,2)\). Indeed \((T-1)G_d=T^d(T-2)+1\). For \(1<R<\beta_d\) sufficiently close to one, \(R^d(2-R)>1\), so Rouché gives exactly \(d\) zeros of this last polynomial inside \(|z|=R\). Its only zero of modulus one is \(1\), and \(G_d(1)\ne0\). Consequently every other conjugate lies strictly inside the unit circle. A monic integral factor omitting \(\beta_d\) would have a nonzero constant of modulus less than one. Hence \(G_d\) is irreducible, \(H=\ln\beta_d<\ln2\), and \(\beta_d^a\) has degree \(d\) for every \(a\ge1\), since the distinguished conjugate has a single preimage among the roots of \(G_d\).

The Gram determinant \(D_d(G_d)\) uses the shifts \(T^jG_d,\ 0\le j<d\). Taking their consecutive differences after the first column is a unimodular basis change. The first squared norm is \(d+1\), and each other one equals \(6\). Hence \(D_d(G_d)\le(d+1)6^{d-1}\) and \(I_{\rho,d}=O(d)\) by (12). In the opposite direction, \(I-W=T(s)T(s)^*\) and \(T(s)^{-1}=T(f_\rho)T(1/\overline f_\rho)\). Its value on the constant basis vector is \(f_\rho\). Thus \(1+\|B\|^2\ge\langle(I-W)^{-1}e_0,e_0\rangle=\|f_\rho\|_2^2\). Parseval gives \(\|f_\rho\|_2^2\ge e^{-2}\|f_1\|_2^2=e^{-2-2H}(d+1)\), where folding preserves the modulus of \(G_d\) on the circle up to the factor \(e^{-H}\). It follows that \(\|B\|_{S_4}^4\gg d^2\) as \(d\to\infty\).

Cunningham's powered determinant counts zeros with a separate reference-point estimate and a fourth-moment saving from the geometry of the trapped set. Here taking powers preserves the target to an additive \(O(d)\) at \(k=d\). The example has a large individual singular value with a logarithmic cost. A trace bound for its untruncated fourth power is stronger than necessary, even for power-stable units. The example has \(H\to\ln2\) and gives no obstruction specific to arbitrarily small positive height. [Cunningham, §§3.1 and 4](https://arxiv.org/html/2602.20392v1)
