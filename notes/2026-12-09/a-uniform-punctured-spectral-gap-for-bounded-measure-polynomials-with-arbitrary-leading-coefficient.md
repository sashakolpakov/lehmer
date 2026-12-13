# A uniform punctured spectral gap for bounded-measure polynomials with arbitrary leading coefficient

Fix \(0<h\le K\). There are constants \(c,\epsilon,s>0\), depending only on \(h,K\), such that outside \(O_{h,K}(X^{1-\epsilon})\) primes in each large dyad \(X<p\le2X\) the following holds simultaneously. Write \(Q=\ln X\). Take any primitive irreducible integral polynomial \(P\) with nonzero endpoints, degree \(1\le d\le cQ/\ln(2Q)\), and \(h\le H=\ln M(P)\le K\). At **every** nonzero root \(x\) of \(P\bmod p\), exactly one eigenvalue, counted with algebraic multiplicity, of the zero-punctured fair difference walk
\[
                   u\longmapsto xu+B-B'\quad\text{on }\mathbb F_p
\]
has modulus \(\ge e^{-s}\). It is the Perron eigenvalue. In particular any fixed disk \(|1-\lambda|<1-e^{-s}\) contains no non-Perron eigenvalue at these roots. The statement has no multiplicative order or signed-host hypothesis. An irreducible primitive polynomial with either endpoint of magnitude at least two has \(H\ge\ln2\), so the lower height condition on the whole nonunit family is automatic with \(h=\ln2\).

The existing punctured estimates use a trace box for a monic unit or a special torus for an integer radical. For general leading coefficient \(a\) the first \(T\) powers span a lattice whose index changes by a factor \(a\) with each new site. A determinant on two windows pays for the resulting change in the archimedean box volume. [Earlier trace-box estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-scaled-punctured-spectrum-in-the-small-measure-limit.md#fourier-contraction-just-after-the-native-saturation-time) · [Earlier gap at growing integer radicals](../../solved-conjectures/research/lehmer-mahler-measure/the-punctured-resonance-gap-at-roots-of-an-odd-integer.md)

## A Gaussian test for all the true relations

Let \(\alpha\) be a root, \(E=\mathbb Q(\alpha)\), and \(\Gamma_j=\sum_{0\le i<j}\mathbb Z\alpha^i\). For \(j\ge d\) this is a full lattice in \(E\). For \(j<d\) it is free of rank \(j\). Write \(D_\sigma=\sum_{n\in\mathbb Z}e^{-n^2/(2\sigma^2)}\), and \(\psi_\sigma(u)=D_\sigma^{-1}\sum_n e^{-n^2/(2\sigma^2)}e^{2\pi inu}\). For Haar probability on the character torus of \(\Gamma_j\),
\[
 \int\prod_{i<j}\psi_\sigma(\chi(\alpha^i))\,d\chi
 \le (D_{\sigma e^{-H}}/D_\sigma)^j,\qquad
 \psi_\sigma(u)\ge e^{-2\pi^2\sigma^2\|u\|^2}.                         \tag{1}
\]
The integral is the probability that the polynomial of \(j\) independent discrete Gaussian coefficients vanishes at \(\alpha\). Gauss's lemma identifies all its integer relations with \(P\mathbb Z[T]_{<j-d}\), or with zero when \(j\le d\). In the ordered basis \(P,TP,\ldots\) every Gram–Schmidt length is at least \(e^H\): it is the minimum of \(\|P S\|_2\) over real monic polynomials \(S\) of the specified degree, and Parseval and Jensen give \(\|PS\|_2\ge M(P)M(S)\ge M(P)\). Summing first over the earliest coefficient in the triangular orthogonalization, successively, costs at most \(D_{\sigma e^{-H}}\) per basis vector. A shifted one-dimensional Gaussian sum has its maximum at integral shift by Poisson summation. Dividing by \(D_\sigma^j\) proves the upper bound, since there are at most \(j\) basis vectors. For the lower bound on \(\psi_\sigma\), apply Poisson summation, take the nearest representative of \(u\), and pair opposite translates. Their hyperbolic cosines are at least one.

Fix \(\sigma\ge1\) sufficiently large in terms of \(K\). Then \(\ln D_\sigma-\ln D_{\sigma e^{-H}}\ge .9H\) for \(0\le H\le K\), since the logarithmic derivative of \(D_v\) with respect to \(\ln v\) tends to one as \(v\to\infty\), by differentiated Poisson summation. Let
\[
 A_j(\chi)=\sum_{i<j}\|\chi(\alpha^i)\|^2,\qquad
 F_j(\chi)=\prod_{i<j}\cos^2(\pi\chi(\alpha^i)).
\]
The native fair return \(u_j(\alpha)=\int F_j\,d\chi\) is at most \(e^{-c_0 H j}\), with \(c_0>0\) depending only on \(K\). Indeed \(F_j\le e^{-4A_j}\); take an integer \(r\) with \(4r\ge2\pi^2\sigma^2\). Then \(u_j(\alpha)^r\le\int F_j^r\le\int\prod\psi_\sigma\le e^{-.9Hj}\), including \(j<d\).

## Separating the prime characters in a finite-window torus

Let \(a=|\operatorname{lc}P|\), \(H_\infty=\sum_{\tau:E\hookrightarrow\mathbb C}\ln^+|\tau\alpha|\), so \(H=H_\infty+\ln a\). For \(j\ge d\),
\[
                    [\Gamma_j:\Gamma_d]=a^{j-d}.                       \tag{2}
\]
The order of \(\alpha^i\) modulo \(\Gamma_i\) equals the least positive leading coefficient of a relation of degree \(i\). Every such coefficient is divisible by \(a\) by Gauss's lemma, and \(T^{i-d}P\) realizes \(a\) up to sign. Let \(\Delta=\left|\operatorname{disc}(1,\alpha,\ldots,\alpha^{d-1})\right|\). The polynomial discriminant and Hadamard give
\[
                 a^{-2d+2}\le\Delta\le d^d e^{(2d-2)H_\infty}.         \tag{3}
\]

Set \(T=\lceil2Q/H\rceil\), which exceeds \(2d\) for large \(X\). Consider the characters \(\chi_{p,x,l}:\alpha^i\mapsto lx^i/p\bmod1\) of \(\Gamma_T\) for \(X<p\le2X\), \(P(x)=0\), \(l\ne0\bmod p\). These are well defined since every integral relation is an integral multiple of \(P\). Distinct triples give distinct characters using the values on 1 and \(\alpha\). In trace coordinates on \(E\otimes\mathbb R\), put a box at each character with intervals at real places and disks at complex places of respective radii
\[
                  (\delta/d)\min(1,|\tau\alpha|^{-(T-1)}).
\]
Take \(\delta>0\) sufficiently small in terms of \(h,K\). Every coordinate phase on the first \(T\) powers changes by at most \(\delta\), including both embeddings of each complex pair in the trace. These boxes inject into the torus and their translates are pairwise disjoint.

To see this, an overlap represents a difference character by a vector \(y\) in twice the box. Its traces on the first \(d\) powers are rational, hence \(y\in E\) by nondegeneracy of the trace pairing. For distinct characters \(y\ne0\). Let \(v_i\) be an integral basis of \(\Gamma_{T-d+1}\), and \(w_j=\alpha^{j-1}\), \(1\le i,j\le d\). Each \(v_iw_j\) belongs to \(\Gamma_T\), so the rational matrix \(B_{ij}=\operatorname{Tr}(y v_iw_j)\) records, modulo one, the difference of the two evaluated product characters. Choose a polynomial representative for each \(v_i\) of degree below \(T-d+1\) to evaluate these products. For distinct \(p,p'\), \(pp'B\) is integral and has rank at most one at each prime after reduction, since each evaluated product matrix is an outer product. Its determinant is divisible by \((pp')^{d-1}\). For equal primes \(pB\) has rank at most two modulo \(p\), with determinant divisible by \(p^{\max(d-2,0)}\). Thus \(|\det B|\ge(4X^2)^{-1}\) in both cases: the determinant is nonzero since
\[
       |\det B|=|N_{E/\mathbb Q}(y)|\,\Delta\,a^{-(T-2d+1)} .          \tag{4}
\]
Here multiplication by \(y\) gives its norm determinant, and the basis change from \(\Gamma_d\) to \(\Gamma_{T-d+1}\) gives the index in (2). On the other hand the radii for \(2\) times the box give
\[
 4X^2|\det B|
 \le4(2\delta)^d
   \exp\bigl(2Q-TH+(2d-1)H\bigr)<1
\]
by (3), the choice of \(T\), and small enough \(\delta\). This contradiction proves disjointness. A nonzero period of the trace torus has integral \(B\), so the same calculation proves injectivity of each box.

The trace dual of \(\Gamma_d\) has covolume \(2^{-r_2}/\sqrt\Delta\) in unscaled real and complex coordinates, where \(r_2\) counts complex pairs. By (2) that of \(\Gamma_T\) is \(a^{T-d}\) times as large. The normalized volume of each box is consequently at least
\[
 (\delta/d)^d e^{-(T-1)H_\infty}\sqrt\Delta\,a^{-(T-d)}
 \ \ge\ (\delta/d)^d e^{-TH}.                                          \tag{5}
\]
The two powers of \(a\), in the separation (4) and the volume (5), account for all finite-place denominators.

## A common prime set and the punctured determinant

Call a triple bad when \(F_T(\chi_{p,x,l})>e^{-\gamma T}\), where \(\gamma>0\) will depend only on \(h,K\). Its central energy is at most \(\gamma T/4\), and throughout its box \(A_T\le(\gamma/2+2\delta^2)T\). Choose fixed \(\gamma,\delta\) so \(2\pi^2\sigma^2(\gamma/2+2\delta^2)<h/10\), as well as satisfying disjointness. By (1) the integral on the union of all bad boxes is at least their combined volume times \(e^{-hT/10}\); the full integral is at most \(e^{-.9HT}\). Using (5), the bad triple count for this \(P\) is at most \((d/\delta)^d e^{.2HT}\), hence at most \(\exp(.4Q+O_{h,K}(d\ln(2d)+1))\).

All primitive irreducibles of degree at most \(D\) and \(H\le K\) comprise at most \(\exp(O_K(D\ln(2+D)))\) polynomials, counting either sign. To verify this for arbitrary leading coefficient, choose a bounded digit alphabet \(0,\dots,B\) with \(\ln(B+1)>K+1\). Distinct native endpoints at width \(j\) differ by \(W(\alpha)\ne0\) where \(a^{\deg W}|N(W(\alpha))|\ge1\) by the integral resultant. Cover the conjugate coordinate ranges by cells of diameter strictly below \(a^{-j/d}\). Each product cell contains at most one endpoint by this norm bound, and the number of cells is at most \((C_B j)^d e^{Hj}\), counting complex pairs twice. At \(j=\lceil C_K d\ln(2+d)\rceil\), the number of words exceeds this count, so \(P\) divides a nonzero word difference. Counting these bounded-digit differences and their irreducible factors proves the assertion. With \(D\le cQ/\ln(2Q)\) sufficiently small, the union of all exceptional triples costs \(O(X^{1-\epsilon})\) primes. No relation needs to be supplied with the input polynomial.

At a remaining root every nonconstant Fourier product of \(T\) sites is at most \(e^{-\gamma T}\), also for a shifted start. Write \(v_j=u_j(x)-1/p\ge0\) for the centered finite fair returns. Through \(m=\lfloor Q/(2H)\rfloor\) the native and finite binary partitions match since each nonzero native difference has nonzero absolute resultant at most \(j^d e^{jH}<X\), after decreasing \(c\). Thus \(v_j=u_j(\alpha)-1/p\) there. Between \(m\) and \(T\) monotonicity bounds \(v_j\le e^{-c_0 h m}\). Beyond \(T\), each further block costs \(e^{-\gamma T}\), including a shift of any initial prefix.

Let \(U_\alpha(z)=\sum_j u_j(\alpha)z^j\), \(V_p(z)=\sum_j v_jz^j\). Choose a fixed \(s'>0\) below \(\min(\gamma/2,c_0h/10)\). The prefix difference on \(|z|\le e^{s'}\) costs at most \((m+1)e^{s'm}/p=o(1)\), decreasing \(s'\) below \(h\) if necessary. On \(m<j<T\) the cost is at most \(T e^{s'T-c_0hm}=o(1)\) as \(T/m\to4\). The first \(T\) weighted \(v_j\)'s therefore have a bounded sum; the whole later sum is \(o(1)\) by the geometric block ratio \(e^{-(\gamma-s')T}\). The native weighted tail is \(o(1)\) by its uniform rate. Thus \(V_p(z)=U_\alpha(z)+o(1)\) uniformly on this disk across the catalogue.

Native renewal gives \(|U_\alpha(z)|\ge1/2\) for \(|z|<1\), since its reciprocal is one minus a defective first-return generating function. The bound \(u_j(\alpha)\le e^{-c_0 h j}\) gives a uniform derivative bound on a neighborhood of the closed unit disk. Decrease \(s'\) to a positive constant so \(|U_\alpha(z)|\ge1/3\) throughout \(|z|\le e^{s'}\). The finite nonstationary matrix \(D_0\) satisfies \(\|D_0^T\|\le e^{-\gamma T}\) by its Fourier weighted permutation. The punctured cofactor is
\[
 \frac{\det(I-zK_x)}{\det(I-zD_0)}
     =p^{-1}+(1-z)V_p(z)=(1-z)U_\alpha(z)+o(1).
\]
On \(|z|=e^{s'}\) the comparison function has modulus at least \((e^{s'}-1)/3\) and exactly one interior zero. Rouché's theorem and Perron–Frobenius give the asserted count, reducing \(s'\) slightly if desired. In particular the argument supplies no uniform gap for a family with positive \(H\to0\); those families are exactly the unresolved height range.
