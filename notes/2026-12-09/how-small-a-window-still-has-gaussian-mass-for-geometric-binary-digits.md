# How small a window still has Gaussian mass for geometric binary digits

Let \(0<H<1\), \(L=1/H\), \(\eta=e^{-H}\), and \(a=(1-\eta^2)^{1/2}\). For independent fair signs \(\varepsilon_j\), the random variable \(Z=a\sum_{j\ge0}\eta^j\varepsilon_j\) has variance one. Let \(\varphi\) be the standard normal density and put \(P_4(u)=u^4-6u^2+3\). For each fixed \(0<c<1\) and all sufficiently large \(L\), put
\[
     E=\exp[-cL\ln L\ln\ln L].
\]
Uniformly in every bounded interval \(I\subset\mathbb R\) of length \(w>0\),
\[
 \left|\Pr(Z\in I)-\int_I\varphi(u)
                 [1-\tfrac1{12}\tanh(H) P_4(u)]\,du\right|
       \ll_c H^2 w+E[1+\ln(1+w/E)].                                  \tag{1}
\]
Thus on any fixed compact interval the relative Gaussian approximation holds as soon as \(H\to0\) and \(w/E\to\infty\). No arithmetic assumption or density of the digit law is needed. We do not assert optimality of \(E\).

For the contracting binary coordinate \(X=\sum_{j\ge0}\eta^j(1+\varepsilon_j)/2\), the standardization is \(Z=2a(X-1/[2(1-\eta)])\). For example, at a Salem number \(1/\eta<\sqrt2\), the limiting fair probability that one endpoint admits all initial \(b\) bits is the probability of the centered interval of standardized width
\[
       w=2a(2\eta^b-1)_+/(1-\eta).
\]
The physical width first tends to infinity for each fixed source and prefix. Formula (1) applies subsequently as \(H\to0\) and the displayed window shrinks. If \(w/E\to\infty\) and \(w\to0\), this probability is \((1+o(1))w/\sqrt{2\pi}\). [Fair endpoint law and the order of limits](the-fraction-of-salem-endpoints-admitting-every-prescribed-prefix.md#the-ordinary-fair-word-has-a-different-limit)

## A uniform bound beyond polynomial frequencies

Write \(F(t)=\mathbb E e^{itZ}=\prod_{j\ge0}\cos(a\eta^j t)\). For \(|t|\le1/a\), Taylor expansion, \(\sum_j a^4\eta^{4j}=\tanh H\) and \(\sum_j a^6\eta^{6j}=O(H^2)\) give
\[
 \int_{|t|\le1/a}|F(t)-e^{-t^2/2}(1-\tfrac1{12}\tanh(H)t^4)|\,dt
                      \ll H^2.                                        \tag{2}
\]
For instance, expand through degree four for \(|t|\le L^{1/20}\); the integrated error is \(O(H^2)\) using the Gaussian times \(t^6+t^8\). At larger \(|t|\le1/a\) use \(0\le F(t)\le e^{-t^2/2}\). For every \(|t|\ge1/a\), at least \((\ln2)L-O(1)\) arguments of the product have modulus in \([1/4,1/2]\), giving \(|F(t)|\le e^{-c_0L}\) with an absolute \(c_0>0\).

To go farther, fix small \(0<\theta,\epsilon<1/4\) and define
\[
 R_0=\lfloor(1-\epsilon)\log_2\ln L\rfloor,\qquad
 U=L^{(1-\theta)R_0+\theta/4}.
\]
For each full phase band \(u\le a|t|\eta^j<2u\), with \(L^{\theta/4}\le u\le U/2\) and \(a|t|\ge U\), there are \(N=(\ln2)L+O(1)\) consecutive indices. Uniformly on all such bands, for every fixed nonzero integer \(m\),
\[
       \frac1N\sum_{j\ {\rm in\ band}}e^{2im a|t|\eta^j}=o(1)
                        \qquad(L\to\infty).                            \tag{3}
\]

Here are the details allowing the number of differencings to grow. Write \(v=\ln u/\ln L\) and take \(r=\lfloor (v-\theta/4)/(1-\theta)\rfloor\le R_0\); then \(v-r(1-\theta)\in[\theta/4,1-3\theta/4)\). In each use of the van der Corput averaging inequality take shifts \(1\le h\le M=\lfloor L^\theta\rfloor\). All shifts except a proportion \(O(L^{-\theta/[32(R_0+1)]})\) exceed \(L^{\theta-\theta/[32(R_0+1)]}/2\). A difference at \(h\) preserves the geometric phase and multiplies its amplitude by \(1-\eta^h\), up to sign. After \(r\) retained shifts the amplitude at the start of the truncated band, apart from the fixed \(2|m|\), lies between \(L^{\theta/8}\) and \(L^{1-\theta/2}\). Indeed \(h/(2L)\le1-\eta^h\le h/L\), and the losses \(4^{-r}\) and \(L^{-r\theta/[32(R_0+1)]}\) fit within the lower exponent margin. Shifting endpoints trims at most \(R_0 M=o(L)\) positions. The same bounds, up to absolute factors, hold throughout this remaining interval.

For a phase \(v_0e^{-x/L}\) of this last size, the integral over \(O(L)\) consecutive sites has modulus \(O(L/v_0)\) by one integration by parts, since \(e^{-x/L}\) stays in a fixed compact subinterval of \((0,\infty)\) after restarting at the first site. Replacing the integral by the sum costs \(O(1+v_0)\) by integrating the absolute derivative. The final normalized bound is \(O_m(L^{-\theta/8})\). At each differencing, the square of the current normalized sum is bounded by \(C\) times the supremum of the retained next normalized sums plus \(O(M^{-1}+M/L+L^{-\theta/[32(R_0+1)]})\). This inequality follows by writing the sum as an average of its first \(M\) translates with zero padding, applying Cauchy–Schwarz, and grouping the diagonal and pairs at each displacement. The lengths are all comparable to \(L\). Iterating the square roots keeps the prefactor bounded by a fixed power of \(C\), and gives
\[
 O_{m,\theta}\!\left(\exp[-c_\theta\ln L/(2^{R_0}(R_0+1))]\right)
                       =o(1).
\]
This proves (3), including the bands with \(r=0\).

For \(0<z<1\), the bounded phase function \(\ln(1+z)-\ln|1+ze^{2iv}|\) is at most \(-\ln|\cos v|\), since \(|1+ze^{2iv}|^2=(1+z)^2\cos^2 v+(1-z)^2\sin^2 v\). Its Fourier series converges absolutely and has mean \(\ln(1+z)\). Applying (3) to any fixed truncation shows that for every \(\delta>0\), each full band contributes at least \((\ln2-\delta)N\) to \(-\ln|F(t)|\) for large \(L\). Choose a disjoint consecutive dyadic grid of full bands in \([L^{\theta/4},U]\). They contain at least \(L\ln(U/L^{\theta/4})-O(L+\ln U)\) sites in total. Taking \(\theta,\epsilon,\delta\) sufficiently small in terms of \(c\) proves
\[
         \sup_{|t|\ge U/a}|F(t)|\le E,\qquad
         \ln(U/a)=O(\ln L\ln\ln L).                                    \tag{4}
\]
The intermediate band \(1/a\le|t|\le U/a\) has integrated modulus \(O(e^{-c_0L/2})\).

## Removing the smoothing at the same spatial scale

For all \(v>0\), the concentration on an interval of length \(v\) satisfies \(Q_Z(v)\ll v+E\). Indeed a fixed dilation of \((\sin z/z)^2\) majorizes a positive constant on the centered test interval and has a triangular Fourier transform. This bounds its mass by \(C v\int_{|t|\le C/v}|F(t)|\,dt\); (2) and (4) give the assertion. Translating an interval by \(y\) changes its mass by at most \(2Q_Z(|y|)\). Adding an independent \(E\)-multiple of a standard normal thus changes any interval probability by \(O(E)\). The signed Gaussian approximation in (1) has uniformly bounded density and incurs the same error.

On Fourier inversion of the smoothed interval the multiplier is bounded by \(\min(w,2/|t|)e^{-E^2t^2/2}\). Its integral against the difference in (2), and over the intermediate band, is \(O(H^2w)\). In the high band (4) bounds the remaining error by \(O(E[1+\ln(1+w/E)])\), by splitting the integral at \(1/w\) and \(1/E\). Fourier inversion of \(t^4e^{-t^2/2}\) gives the stated fourth Hermite polynomial. This proves (1).

For actual finite tapes the standardized variable using the same infinite-variance normalization differs from \(Z\) by at most \(a\eta^n/(1-\eta)\ll\sqrt L e^{-nH}\) under the natural coupling. Thus (1) carries an additional absolute \(O(\sqrt L e^{-nH}+E)\) error. Standardizing by the true finite variance also changes the deterministic bound only by an absolute factor once \(nH\ge1\), since the raw series has magnitude \(O(\sqrt L)\).

## When splitting into lanes resolves all spatial scales

For any integer \(k\ge1\) the \(k\) residue classes of sites are independent and have laws \(w_r Z_{\eta^k}\), where here \(Z_\lambda\) means the variance-one signed series at contraction \(\lambda\) and \(w_r=\eta^r\sqrt{(1-\eta^2)/(1-\eta^{2k})}\). If \(k\asymp L\), then \(w_r\asymp L^{-1/2}\) uniformly when \(k/L\) stays within a fixed positive compact interval. Suppose the single lane at \(\lambda=\eta^k\) has a density of squared \(L^2\)-norm \(D_\lambda\). Using four lanes, Hölder and Plancherel give
\[
        \int_{\mathbb R}|F(t)|^{1/2}\,dt\ \ll\sqrt L\,D_\lambda .
\]
In fact the four factors \(|F_\lambda(w_rt)|^{1/2}\) have fourth powers with integrals \(2\pi D_\lambda/w_r\); the other factors are at most one. Using the uniform high bound \(e^{-c_0L}\) starting already at \(1/a\) gives absolute integrability of \(F\). Its continuous density satisfies
\[
 \sup_x\left|f_Z(x)-\varphi(x)[1-\tfrac1{12}\tanh(H)P_4(x)]\right|
              \ll H^2+\sqrt L\,D_\lambda e^{-c_0L/2}.                  \tag{5}
\]
Thus if \(\ln(1+D_\lambda)=o(L)\), the relative central approximation applies on intervals of every positive length, with error \(O(H^2)\) relative to the corrected Gaussian density on compact sets. An explicit family is \(\eta^k=1/2\), whose standardized single lane is uniform on \([-\sqrt3,\sqrt3]\). The hypothesis of (5) concerns the exact lane parameter. Closeness to \(1/2\) alone supplies no density hypothesis in this proof.
