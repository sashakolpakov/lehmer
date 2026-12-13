# Binary overlaps along affine geometric orbits

Internal proof. At any prime \(p\) and \(x\in\mathbb F_p^\times\), let \(S_n=\{\sum_{i<n}b_i x^i:b_i=0,1\}\), \(Y_n=|S_n|\), \(\mu_n\) be the fair endpoint law, \(u_n=\sum_y\mu_n(y)^2\), and \(E_n=-\ln u_n\). Thus \(E_n\le\ln Y_n\). Fix an original width \(N\ge1\). Choose \(1\le L\le m\) with \(m+L-1\le N\), put \(I=\{0,\ldots,L-1\}\), and take one of the two unit vectors on \(\mathbb F_p\)
\[
         v=1_{S_m}/\sqrt{Y_m}\quad\text{or}\quad v=\mu_m/\sqrt{u_m}.
\]
Use counting measure, \(\tau_z v(y)=v(y-z)\), and \(Uv(y)=v(x^{-1}y)\). For each integer \(b\ge1\) set
\[
 H_0(z)=\langle\tau_zv,v\rangle,\qquad H_b(z)=L^{-1}\sum_{r\in I}H_0(x^{-r}z)^b .
\]
In the two cases \(H_0(z)\) equals respectively \(|S_m\cap(S_m+z)|/Y_m\) and \(\Pr(B_m-B'_m=z)/u_m\) for independent fair endpoints. In both cases \(0\le H_b\le1,\ H_b(0)=1\). Its support is exactly \(\bigcup_{r\in I}x^r(S_m-S_m)\subset S_N-S_N\). Its total mass \(Z_b=\sum_z H_0(z)^b\le Z_1\), and \(Z_1=Y_m\) or \(e^{E_m}\), respectively.

## Exact interpolation in the exponent

For all \(s,t\in\mathbb F_p\) and every interval \(J\) of \(K\ge1\) consecutive integer exponents, \(j\mapsto H_b(x^j s-t)\) on \(J\) is the Fourier transform of a complex circle measure with variation at most
\[
                         \sqrt{(L+K-1)/L}.                              \tag{1}
\]
Take \(b=1\) first. On \(\ell^2(\mathbb Z\times\mathbb F_p)\) write vectors by slices and set \((Vw)_r=Uw_{r-1}\). Use
\[
 a_r=L^{-1/2}1_{I-J}(r)\tau_s U^r v,\qquad
 c_r=L^{-1/2}1_I(r)\tau_t U^r v .
\]
When \(j\in J\), each \(r\in I\) has \(r-j\in I-J\). Since \(U^j\tau_s=\tau_{x^j s}U^j\), we have \(\langle V^j a,c\rangle=H_1(x^j s-t)\). The spectral theorem for the unitary \(V\) bounds its coefficient measure by \(\|a\|\|c\|=\sqrt{|I-J|/L}\). For \(b>1\) replace the base Hilbert space and its vectors and unitaries by their \(b\)-fold tensor powers, leaving the index \(r\) unchanged. This raises exactly \(H_0\) to the \(b\)th power without changing either vector norm. With \(L=\lceil N/4\rceil,\ m=N-L+1\), the bound on every original-width interval is at most \(\sqrt5\), independently of \(b,N,p,x\).

## Which overlaps slow growth controls

For the support vector the power-Cayley conductance estimate gives \(\sum_{i<m}(1-H_0(x^i))\le\ln Y_m/(2\ln2)\). For the fair vector the bound is \(2E_m\). Indeed Fourier inversion identifies \(1-H_0(x^i)\) with twice the expectation of \(\sin^2(\pi h x^i/p)\) under density \(F(h)/u_m\) relative to uniform \(h\), where \(F(h)=\prod_{i<m}\cos^2(\pi h x^i/p)\). Sum using \(\sin^2\theta\le-\ln\cos^2\theta\). Nonnegativity of the relative entropy of \(F/u_m\) gives \(\mathbb E_{F/u_m}[-\ln F]\le E_m\), ignoring zero-weight frequencies.

For each exponent \(L-1\le i<m\), all \(i-r\) belong to the first \(m\) sites. Thus \(1-H_1(x^i)\) is at most the respective sum divided by \(L\), simultaneously for all these powers. Every \(z\) which is a sum of at most \(k\) signed powers from those positions, with repetitions allowed, satisfies
\[
  1-H_b(z)\le
  \begin{cases}
      bk\ln Y_m/(2L\ln2) &\text{for the support vector},\\
      2bk^2 E_m/L &\text{for the fair vector}.
  \end{cases}                                                         \tag{2}
\]
For the first inequality \(1-H_0(z)=|(S_m+z)\triangle S_m|/(2Y_m)\) is symmetric and subadditive, as is its dilation average. For the second, \(2(1-H_1(z))\) is the squared translation distance of the unit vector \(L^{-1/2}(U^rv)_{r\in I}\) in a direct sum. Use the triangle inequality there. Finally \(1-H_b\le b(1-H_1)\). [Support conductance, equation (1)](../research/lehmer-mahler-measure/the-binary-support-itself-is-a-small-cut-in-the-power-cayley-graph.md). The archive's balanced Cayley test uses a maximized additive-character sum. Equation (1) interpolates the actual overlaps in (2) along affine geometric orbits.

Take \(L=\lceil N/4\rceil,\ m=N-L+1\) as above and use the constants \(\delta=\delta(\sqrt5)\le1/4,\ F=F(\sqrt5)\) from the robust interval theorem. If an affine orbit on an odd interval of at most \(N\) exponents avoids \(\{z:\delta<H_b(z)<1-\delta\}\), its incidence record for \(H_b\ge1-\delta\) is a sum of at most \(F\) signed arithmetic-coset indicators. For an even interval drop one end and correct its value by at most \(F+1\) signed singletons. In particular this gives the actual incidence record when every visited shift either belongs to the signed sums certified by (2) with right-hand side at most \(\delta\), or lies outside \(S_N-S_N\). At most \(Z_b/\delta\) group elements have \(H_b>\delta\). [Robust finite-interval theorem](../research/lehmer-mahler-measure/how-many-integer-toeplitz-prefixes-can-encode-a-binary-endpoint.md).

Small support does not ensure this separation on every translated window. Indeed \(|H_b(xz)-H_b(z)|\le1/L\) by cancellation of the two consecutive averages, for every \(b\). If some power has \(H_b\ge1-\delta\) and \(q=\operatorname{ord}_p(x)>Z_b/\delta\), another power on the same cycle has \(H_b<\delta\), by summing there. From the high site take the first subsequent site with \(H_b\le\delta\), then the last preceding site with \(H_b\ge1-\delta\). The strictly intermediate sites number at least \((1-2\delta)L-1\) and are consecutive. For \(b=1\), both hypotheses hold eventually on every sequence with \(q>\sqrt p,\ N=\lceil\log_2p\rceil,\ \ln Y_N=o(N)\), by (2) at a central power. This run need not start at the original exponent origin. Taking tensor powers suppresses individual moderate base overlaps, but averaging can still retain a positive fraction of nearly full overlaps. Neither (1) nor the signed-sum inclusion provides separation on every affine orbit.

## Direct scalar lifts and finite carries

Suppose integers \(z_i\) on \(0\le i<N\) reduce to \(c x^i\bmod p\), \(c\ne0\). Writing \(M\) for their finite circle Fourier–Stieltjes interpolation norm, \(|z_i|\le M\). The binary integer sums lie in an interval of length \(\sum_i|z_i|\le NM\), and their reductions include all \(Y_N\) endpoints after dilation by \(c\). Thus \(M\ge(Y_N-1)/N\). If \(q\ge N\), the entries are distinct nonzero integers, giving also \(M\ge\lceil N/2\rceil\). Any common integer divisor is prime to \(p\) and division simply replaces \(c\) by a nonzero scalar.

For odd \(p\) write \(t_i(a)=[a x^i]_p/p\) using centered representatives. If the squared sums of \(t_i(a)\) and \(t_i(b)\) are each at most \(K\), then the integral carries \(c_i=t_i(a)+t_i(b)-t_i(a+b)\) belong to \(\{-1,0,1\}\). A nonzero carry requires \(|t_i(a)+t_i(b)|\ge1/2\), so there are at most \(4\sum_i(t_i(a)+t_i(b))^2\le16K\) of them. The polynomial density with these Fourier coefficients has \(L^1\) norm at most its \(L^2\) norm, at most \(4\sqrt K\). This supplies a bounded observation at fixed loss, but its entire nonzero set can already be represented by the same number of singletons.
