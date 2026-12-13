# A finite horizon for every integral interlacing functional

Take a real number \(h>0\), an integer \(k\ge1\) and an even positive measure \(\mu\) of mass \(k\) on the unit circle. Suppose the following numbers are integers for \(0\le j\le m+1\):
\[
 u_j=\int\frac{\cosh(jh)-\cos(j\theta)}{\cosh h-\cos\theta}\,d\mu(\theta).
\]
Thus \(u_0=0\) and \(u_1=k\). This is precisely the divided-difference functional on the integral Chebyshev basis through that degree, for any choice of its integer values. The nodes may be arbitrary. In particular the necessity applies to the actual Salem nodes without an assumption on their spacing.

Set \(A=\int(\cosh h-\cos\theta)^{-1}\,d\mu\) and \(a=(\cosh h-1)A\). For each fixed \(k\), uniformly over the measure and every integer vector, all sufficiently small \(h\) satisfy
\[
 hm < \log(1/a)+C_k
      \le 2\log(1/h)+O_k(1).
 \tag{1}
\]
An explicit choice is \(N=\lceil 4 e^{8\pi k}\rceil\), \(t=[1000(k+1)N^2]^{-1}\), \(C_k=\log[4/(Nt^2)]+2Nt\), with \(0<h\le t/2\). In particular the compact interlacing simplex has no point with its first \(m\) coefficients integral at leading coefficient \(k\) once \(m\) exceeds the horizon. This is an upper bound on the possible length, with no assumption that any choice attains it.

Extend the finite list evenly by \(u_{-j}=u_j\). The integer second differences \(r_j=u_{j+1}+u_{j-1}-2u_j\), \(0\le j\le m\), satisfy \(r_0=2k\) and
\[
 r_j=2a\cosh(jh)+\widehat\nu(j),\qquad
 d\nu=\frac{2(1-\cos\theta)}{\cosh h-\cos\theta}\,d\mu(\theta),
 \qquad \nu(\mathbb T)=2(k-a).
\]
Here \(k\tanh^2(h/2)\le a\le k\). The term \(a e^{-jh}\), for \(j\ge0\), is the Fourier transform of \(a\) times the Poisson probability at \(e^{-h}\). Thus \(r_j=a e^{jh}+\widehat\sigma(j)\) with \(\sigma\ge0\) and \(\|\sigma\|=2k-a\le2k\).

We give the finite block in the single-real-mode curvature argument of [Integer moments with finitely many rotating expanding conjugates, “Aligning the phases and locating a Fourier block”](../research/lehmer-mahler-measure/integer-moments-with-finitely-many-rotating-expanding-conjugates.md). Take \(q=\lfloor t/h\rfloor\), so \(t/2\le v=qh\le t\). After pushing \(\sigma\) forward under \(z\mapsto z^q\), the expanding term on this progression is \(F(x)=a e^{vx}\). Put \(x_0=v^{-1}\log(1/(Na v^2))>0\), \(b=\lfloor x_0\rfloor\). Then \(F''(x_0)=1/N\). On \([b,b+2N]\),
\[
 |F''(x)-1/N|\le (e^{2Nv}-1)/N\le4v.
\]
Taylor expansion at \(b\) gives \(|F(b+s)-F(b)-sF'(b)-s^2/(2N)|\le8N^2v\) for \(0\le s\le2N\). Therefore the matrix \((e^{2\pi iF(b+i+j)})_{0\le i,j<N}\) is entrywise within \(1/4\) of the matrix \((e^{2\pi iij/N})\) after unit diagonal multiplications on each side. Indeed \(2\pi\cdot8N^2t<1/4\).

If \(q(b+2N-2)\le m\), integrality identifies these entries with Fourier coefficients, at indices \(b+i+j\), of the convolution exponential of \(-2\pi i\) times the pushed measure. Its total variation is at most \(e^{4\pi k}\). Every character contributes a rank-one matrix with row and column vector norms \(\sqrt N\). Pairing with the diagonally modified Fourier matrix therefore has absolute value at most \(e^{4\pi k}N^{3/2}\le N^2/2\). Entrywise approximation gives real part at least \(3N^2/4\), a contradiction. Consequently \(hm < v(x_0+2N)\le\log(1/a)+C_k\), proving (1).

## The sharp order at leading coefficient one

At \(k=1\) there is an absolute \(C\) such that every feasible integer vector satisfies
\[
                         m<C/h                                                 \tag{2}
\]
for all sufficiently small \(h>0\), already on the full circle. For genuine Salem bases tending to one, the previously proved actual-node construction with \(u_j=j\) attains \(m\ge c/h\) for each fixed \(0<c<2y_0\), where \(y_0\tanh y_0=1\), eventually (choose a slightly larger constant first). Thus the maximum over all integral coefficient vectors has order \(1/h\), with absolute constants. The assertion concerns the length of a prefix.

Take \(h\le\min(t/2,1/100)\), \(b=\lceil1/h\rceil\) and \(s=6b\). Suppose \(m\ge s-1\), so all integers \(r_0,\dots,r_{s-1}\) and all \(u_0,\dots,u_s\) are available. The symmetric Toeplitz matrix \(R=(r_{|i-l|})_{0\le i,l<s}\) has diagonal two. If \(R\) were positive semidefinite, take Gram vectors \(v_i\). For each consecutive block of \(j\) vectors contained in this list, its sum has squared norm
\[
 j r_0+2\sum_{l=1}^{j-1}(j-l)r_l=2u_j,
\]
by telescoping the ordinary second differences. Split the \(s\) vectors into six consecutive blocks of size \(b\). The triangle inequality gives \(u_{6b}\le36u_b\). But the defining integral yields
\[
 A[\cosh(6bh)-1]\le u_{6b},\qquad u_b\le A[\cosh(bh)+1].
\]
This contradicts \(1\le bh\le1.01\) since \(\cosh6-1>36(\cosh1.01+1)\). Hence \(R\) has a negative eigenvalue.

A theorem of Vijayakumar states that a symmetric hollow integer matrix with an eigenvalue below \(-2\) has a principal submatrix of order at most ten with an eigenvalue below \(-2\). Apply this to \(R-2I\), obtaining a principal submatrix \(B\) of \(R\) of order at most ten with a negative eigenvalue. [Vijayakumar, Theorem 4.2](https://doi.org/10.1016/S0195-6698(87)80024-0). [Jiang, precise integer-matrix formulation and reduction](https://arxiv.org/html/2408.16860v2#S1).

Let \(a_0=1/(500\cdot20^{10})\). If \(a\le a_0\), \(R\) is entrywise within \(2a(\cosh(6.06)-1)<500a\) of the positive semidefinite Toeplitz matrix with moments \(2a+\widehat\nu(j)\). Its entries are bounded in absolute value by its diagonal two. Consequently all integer entries of \(B\) have absolute value at most two. All its eigenvalues have absolute value at most twenty. The product of its nonzero eigenvalues is, up to sign, a nonzero integer coefficient of its characteristic polynomial. Thus any negative eigenvalue is at most \(-20^{-9}\). On the other hand \(B\) is within operator norm \(<10\cdot500a_0<20^{-9}\) of a positive semidefinite principal matrix. This contradiction implies \(a>a_0\).

When \(m\ge s-1\), (1) gives \(hm<\log(1/a_0)+C_1\). For \(m<s-1\) we have \(hm<6.06\). This proves (2) with the larger of those two constants. The ten-index step uses the diagonal value two. The logarithmic bound (1) remains available at every fixed positive integral leading coefficient.
