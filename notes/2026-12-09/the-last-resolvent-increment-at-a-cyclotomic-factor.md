# The last resolvent increment at a cyclotomic factor

For a monic integer polynomial \(Q\) of positive degree \(k\) and constant term \(\pm1\), write \(v_i=T^i\bmod Q\) in the integral power basis. On the dual torus with normalized Haar measure put
\[
 f(t)=(1+2\sin^2\pi t)^{-1},\qquad
 Z_n(Q)=\int\prod_{i=0}^{n-1} f(\langle v_i,h\rangle)\,dh,\qquad
 u_n(Q)=-\ln\frac{Z_n(Q)}{Z_{n-1}(Q)},\qquad Z_0=1.
\]
If \(P\mid Q\) is a monic divisor of positive degree, then \(u_n(Q)\ge u_n(P)\) at **every** width. For a fixed cyclotomic product
\[
 P=\prod_{t\in S}\Phi_t^{m_t},\qquad
 b(P)=\tfrac12\sum_{t\in S}\varphi(t)m_t^2,
\]
one has \(n u_n(P)\longrightarrow b(P)\). Consequently every monic unit polynomial divisible by this fixed \(P\) satisfies \(n u_n(Q)\ge b(P)-o_P(1)\), uniformly in its other factors. At every prime reduction of fixed multiplicative order \(t\), the finite-cycle increment at \(n=\lceil\log_2p\rceil\) satisfies \(n u_n(x)\to\varphi(t)/2\). [Finite-cycle definitions and cosine correlation inequality](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md)

## Pinning a quotient

More generally let a list in a free abelian group map to a quotient and take the same sequence of labelled sites in both groups. The quotient dual is the annihilator \(H\) of the kernel. If \(\lambda_1,\ldots,\lambda_s\) generate that kernel, tilt the ambient torus measure by
\[
 \exp\!\left(M\sum_{j=1}^s\cos(2\pi\langle\lambda_j,h\rangle)\right)
\]
before putting in the first \(n-1\) factors. Under the resulting probability the mean of the last \(f\) is nondecreasing in \(M\). Indeed \(f\) has nonnegative cosine coefficients, and all nonconstant coefficients of \(\ln f\) are nonnegative. The derivative is a sum of nonnegative cosine covariances under precisely such logarithmic tilts. The absolutely convergent series justify differentiation or uniform approximation. The pinning tilt alone is \(H\)-invariant, and the exponent takes its maximum exactly on \(H\). Compactness shows every weak limit as \(M\to\infty\) is supported there, so invariance makes the limit Haar on \(H\), also when \(H\) is finite. Reweighting by the continuous positive prefix product gives the desired quotient expectation. Taking minus the logarithm proves the inequality. [Proof of the covariance sign](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md#counting-one-coefficient-of-an-integer-relation)

## The single Gaussian integral

For this section take \(Q=P\) fixed, \(k=\deg P\), \(q=\operatorname{lcm}(S)\), and \(M=\max m_t\). Set \(G_n=\sum_{i<n}v_iv_i^{\mathsf T}\). We prove
\[
 Z_n(P)=(1+o_P(1))\,\frac{(2\pi)^{-k/2}}{\sqrt{\det G_n}},
 \qquad \det G_n\sim c_P n^{2b(P)},\quad c_P>0.                    \tag{1}
\]
First, a real recurrence sequence \(w_i=\langle v_i,h\rangle\), for real \(h\), is polynomial of degree \(<M\) on each residue class modulo \(q\), since \(P\mid(T^q-1)^M\). If its squared norm on an interval of \(L\) consecutive sites is at most \(E\), where \(L\) is sufficiently large in terms of \(P\), then on \([0,n)\) containing the interval,
\[
 \max_{i<n}|w_i|\le C_P(1+n/L)^{M-1}\sqrt{E/L}.                  \tag{2}
\]
On each residue class select \(M\) disjoint subintervals in the given interval, of lengths comparable to \(L\), separated by gaps comparable to \(L\), with constants depending on \(P\). Each contains a site of that class with absolute value at most \(C_P\sqrt{E/L}\). Lagrange interpolation on those sites proves (2).

For a torus point write \(E(h)=\sum_{i<n}\|\langle v_i,h\rangle\|_{\mathbb R/\mathbb Z}^2\). Since \(\ln(1+2\sin^2\pi a)\ge c\|a\|^2\), the part with \(E(h)>A\ln n\) contributes at most \(n^{-cA}\). Choose \(A\) large depending only on \(P\). In the remaining set all but \(O_P(\ln n)\) centered phases have absolute value at most \(\delta=1/(3\|P\|_1)\). There is a consecutive run of such phases of length \(\gg_P n/\ln n\). Each full recurrence relation on that run sums to an integer of absolute value at most \(1/3\), so it vanishes over the reals. Any \(k\) successive entries there determine a real recurrence solution on all sites. Since both end coefficients are units, extending in both directions preserves agreement modulo one with the original phases. By (2) this real solution has supremum \(O_P(n^{-1/2}(1+\ln n)^{M+1})\) on the entire window. Thus it equals the centered phases everywhere. In particular its initial \(k\) entries are the unique lift in the centered power-basis cube.

Conversely the entire real ellipsoid \(h^{\mathsf T}G_n h\le A\ln n\) lies in that cube for large \(n\), by (2) on the full window. All of its evaluations are small as well. Hence the two energy sublevel sets agree there, and over them the logarithm of the integrand is \(-2\pi^2 h^{\mathsf T}G_nh+o_P(1)\) uniformly. The total Taylor error is bounded by a constant times \(A\ln n\) times the squared maximum phase. The omitted Gaussian tail is a vanishing relative fraction after the change of variable \(G_n^{1/2}h\). The determinant estimate below makes \(n^{-cA}\) negligible as well. Integrating the Gaussian proves the first part of (1).

For the determinant, change from the power-basis coordinate sequences to the complex solutions \(i^j\zeta^i\), where \(\zeta\) ranges over all roots of \(P\) and \(0\le j<\operatorname{mult}(\zeta)\). This is a fixed invertible change of basis of the recurrence space, so it changes the Gram determinant by a fixed positive factor. Normalize each row by \(n^{-j-1/2}\). The limiting Hermitian Gram form is
\[
 \frac1q\sum_{a=0}^{q-1}\int_0^1
 \left|\sum_{\zeta,j} c_{\zeta,j}\zeta^a u^j\right|^2\,du.
\]
Riemann sums along residues give the limit. Its kernel is zero by independence of monomials in \(u\) and of the distinct characters on \(\mathbb Z/q\mathbb Z\). Undoing the normalizations gives determinant exponent \(\sum_{\zeta,j}(2j+1)=2b(P)\).

Write \(K_n=-\ln Z_n(P)\). Now \(K_n=b(P)\ln n+C_P'+o(1)\). The consecutive increments \(u_n\) decrease by the cosine correlation inequality and the invertibility of the shift. For \(0<\epsilon<1\), comparison to the average increment on either side, from \(\lfloor(1-\epsilon)n\rfloor\) to \(n\) and from \(n\) to \(\lceil(1+\epsilon)n\rceil\), bounds the lower and upper limits of \(nu_n\) between \(b(P)\ln(1+\epsilon)/\epsilon\) and \(-b(P)\ln(1-\epsilon)/\epsilon\). Letting \(\epsilon\downarrow0\) gives the stated limit.

## Every reduction of a fixed order

For \(x\in\mathbb F_p^\times\) of fixed order \(t\), reduction of \(\mathbb Z[\zeta_t]\) at \(\zeta_t\mapsto x\) gives the finite list. The Fourier coefficients of \(f\) give independent integer digits of law \((2-\sqrt3)^{|j|}/\sqrt3\), so \(Z_N\) is their zero-sum probability in the chosen group. At either \(N=n\) or \(n-1\), restricting every digit to \([-n,n]\) costs at most \(O(n(2-\sqrt3)^n)\) in probability. Every corresponding nonzero native sum has absolute norm at most \((n^2)^{\varphi(t)}<p\) eventually. Thus the native and finite probabilities agree up to this exponentially small error, uniformly over all roots of order \(t\). Both native values are of order \(n^{-\varphi(t)/2}\) by (1), so the finite ratio gives the same limit for \(n u_n\).
