# The Abel transform and leading resonance for two high-order generators

Use the golden-ratio family of the [same-subgroup return-law construction](how-close-the-first-return-laws-of-two-generators-with-different-binary-growth-can-be.md). For fixed \(0<\theta\le1\), each sufficiently large dyad \(X<p\le2X\) has a positive proportion of primes with the following properties. Choose the auxiliary prime \(k\sim(\log_2 X)/(2+\theta)\), put \(\phi=(1+\sqrt5)/2\), and let \(x,y\) be the constructed generators of the same subgroup of order \(>\sqrt p\). Write \(F_x(r)=\mathbb E[r^{\tau_x}]\) for the first positive return transform of the difference walk \(z\mapsto xz+B-B'\) started at zero, with independent fair bits. Let \(\rho_x\) be the spectral radius after deleting zero. For every fixed \(\sigma>0\),
\[
 \begin{aligned}
  F_x(e^{-\sigma/p})-F_y(e^{-\sigma/p})
     &=\left[\frac{2}{3(2+1/\sigma)^2}+o(1)\right]4^{-k},\\
  \rho_x-\rho_y&=\left[\frac16+o(1)\right]\frac{4^{-k}}{p}.           \tag{1}
 \end{aligned}
\]
These constants concern the physical first-return transform and the leading eigenvalue. The unpunctured matrices are similar. At \(\theta=1\), \(n=\lceil\log_2 p\rceil\), the ordinary binary endpoint counts are \(p^{(\log_2 7)/3+o(1)}\) and \(p^{1-o(1)}\), respectively, while \(4^{-k}=p^{-2/3+o(1)}\). Thus resolving a difference in the leading physical pole here requires a scale \(p^{-5/3+o(1)}\).

## The return coefficients in characteristic zero

Let \(u_j(a)\) be the return probability at time \(j\), including possible earlier visits. At the fast algebraic source \(\gamma=\phi^m>2\) every binary word is distinct, so \(u_j(\gamma)=2^{-j}\). At \(\beta=\phi^{1/k}\), the \(k\) lanes are linearly independent over \(\mathbb Q(\phi)\). The first \(2k\) powers have no binary collision. At \(\phi\) the four two-bit words are distinct. The eight three-bit words have one double endpoint and six single endpoints. Therefore, with \(0\le h\le k\),
\[
 u_2(\phi)=\tfrac14,\qquad u_3(\phi)=\tfrac5{32},\qquad
 u_{2k+h}(\beta)=4^{-k}(5/8)^h.
\]
The excess over the fast source is nonnegative at every width. Summing the excess from \(2k\) through \(3k\) gives \((2/3+o(1))4^{-k}\), since \(\sum_{h\ge0}[(5/8)^h-(1/2)^h]=2/3\). For the tail, monotonicity gives \(u_j(\beta)\le(5/32)^k\) for \(j\ge3k\). Also \(u_j(\beta)\le 2^{-j/a}\) for an absolute integer \(a\) with \(\phi^a\ge2\), by taking every \(a\)-th power in each independent lane. Use the first bound up to \(Ck\) and the second afterwards, with \(C>3a\). Thus
\[
           \sum_{j\ge0}(u_j(\beta)-2^{-j})=(2/3+o(1))4^{-k}.          \tag{2}
\]
The same asymptotic holds after weighting by \(e^{-\sigma j/p}\), since \(k=O(\ln p)\).

## Transfer to the physical resolvent

Write \(V_x(z)=\sum_{j\ge0}(u_j(x)-1/p)z^j\). The signed coefficient difference \(V_x-V_y\) approximates the difference of the two native return series in sum of absolute coefficients to \(p^{-1+o(1)}\) on the stated primes. Each of \(V_x(1),V_y(1)\) tends to 2. Indeed the separate early-time norm comparisons in the construction hold through \(J=\lceil(\ln X)^4\rceil\), centering costs \(O(J/p)\), and the remaining centered tails are exponentially small in \((\ln X)^2\). As \(4^{-k}=p^{-2/(2+\theta)+o(1)}\), these errors are \(o(4^{-k})\). The same separate limits hold at \(r=e^{-\sigma/p}\). [Original-prime estimates for the return coefficients](how-close-the-first-return-laws-of-two-generators-with-different-binary-growth-can-be.md)

The full Green series is \(U_x(r)=1/[p(1-r)]+V_x(r)\). It converges to \(1/\sigma+2\) at the test parameter, as does \(U_y(r)\). Renewal gives \(F_x-F_y=(U_x-U_y)/(U_xU_y)\). Equations (1), first line, and (2) now agree.

For the leading eigenvalue the diagonal cofactor is \(1/p+(1-z)V_x(z)\) after division by the determinant of the full walk on nonconstant modes. A block of \(T\ll(\ln p)^2\) steps contracts the nonconstant Fourier action by a factor at most \(1/2\) at the chosen orders. Thus the latter determinant is nonzero on \(|z|\le1+2/p\), and \(\sup_{|z|\le1+2/p}|V'_x(z)|=O(T^2)\) by summing the block-geometric majorant. The same holds for \(y\). The positive coefficients give a unique real root \(z_x\) of \(p(z-1)V_x(z)=1\) in \((1,1+2/p)\). The killed chain has spectral radius below one, and Perron–Frobenius identifies this first positive determinant root with \(1/\rho_x\). Consequently
\[
                    p(1-\rho_x)=1/V_x(1)+O(T^2/p).
\]
The error is \(o(4^{-k})\). Subtract the corresponding expressions at \(x,y\), use \(V_x(1)-V_y(1)=(2/3+o(1))4^{-k}\), and divide by \(V_x(1)V_y(1)\to4\). This proves the second line of (1). [Diagonal cofactor and leading pole](../../solved-conjectures/research/lehmer-mahler-measure/what-the-leading-eigenvalue-remembers-after-deleting-one-affine-state.md)

The example quantifies the precision lost by using just this pole or a bounded Abel measurement of the time distribution. A bound for non-Perron resonances in a shrinking angular window remains a separate possible source of a uniform exponential growth estimate.
