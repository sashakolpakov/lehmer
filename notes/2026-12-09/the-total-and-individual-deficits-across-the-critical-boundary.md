# The total and individual deficits across the critical boundary

With \(P,H,n,x\) and \(G_N=\sum_{i<N}v_iv_i^{\mathsf T}\) as in the [endpoint profile](the-gaussian-endpoint-profile-of-a-hypothetical-small-unit.md), write \(\mu_N\) for the native frequency law of the positive resolvent product, \(D_{N,j}=\mathbb E_{\mu_N}(1-\cos\theta_j)\), and \(k_j=\lim_{N\to\infty}v_j^{\mathsf T}G_N^{-1}v_j\). For every fixed \(T\), as \(H\downarrow0\), across all unit signatures,
\[
 \sup_{0\le j\le T/H}\left|\frac{D_{n,j}}H-\frac{k_j}{2H}\right|\to0 .      \tag{1}
\]
Here one can take width to infinity at each source first. The simultaneous limit also holds when \(d\ln(2n)=o(nH)\). In either regime (1) holds for the actual prime ratios \(1-C_n(x^j)/C_n(0)\). At a Salem unit \(k_j=(1-e^{-2H})e^{-2Hj}\), so the deficit at depth \(\lfloor s/H\rfloor\) is \(H e^{-2s}+o_T(H)\) uniformly for \(0\le s\le T\). This identifies the mean at a scale where convergence in law alone can miss a small set of large phases.

## The cumulative estimate

Take the first \(m\le T/H\) rows \(L_m=(v_i^{\mathsf T})_{i<m}\), set \(K=L_mG_N^{-1}L_m^{\mathsf T}\), \(E_i=1-\cos\theta_i\), \(V_i=\ln(1+E_i)\) and \(X=\tfrac12\sum_{i<m}\sin^2\theta_i\). Write \(\varepsilon=d\ln(2N)/N\). In the moving regime \(\varepsilon=o(H)\). The same estimates apply after taking the width limit first. The endpoint determinant and packing bounds give
\[
 -\tfrac12\ln\det(I-K)=mH+O(m\varepsilon),\quad
 \ln\mathbb E_\mu e^{\sum V_i}\le mH+O(m\varepsilon).
\]
Also \(D_{N,i}\ll H+\varepsilon\), \(K_{ii}\ll H+\varepsilon\), \(\operatorname{tr}K=O_T(1)\) and \(\|(I-K)^{-1}\|=O_T(1)\). Removing the first \(m\) factors gives the displayed partition ratio. [Finite determinant and partition comparisons](removing-a-critical-boundary-layer-from-the-resolvent.md)

For \(0\le\eta\le1\), linearize the term \(\eta X\) with an independent standard normal \(b\in\mathbb R^m\); keep \((1-\eta)X\) in the integrand. Translate the native frequency law by the tangent \(\sqrt\eta\,G_N^{-1}L_m^{\mathsf T} b\). Its relative entropy cost is at most \(\eta b^{\mathsf T}K b/2\) by the second derivative bound on \(V_i\). On the block the phase shift is \(u=\sqrt\eta Kb\). Under the shift the mean of \(\sin\theta_i\) becomes \((1-D_{N,i})\sin u_i\). The mean of \(X\) increases by \(\tfrac12\sum_i(\mathbb E\cos(2\theta_i))\sin^2 u_i\), by symmetry. The entropy variational inequality, followed by Gaussian integration, gives
\[
 \ln\mathbb E_\mu e^X\ge (1-\eta)\mathbb E_\mu X
    -\tfrac12\ln\det[I-\eta K-(1-\eta)\eta K^2]-o_T(1).                  \tag{2}
\]
Here are details of the error. The quadratic exponent contributed by the translated linear term and the entropy cost is \(\eta b^{\mathsf T}K b/2\), with the approximation \(\sin u_i\simeq u_i\). The translated quadratic term supplies \((1-\eta)\eta b^{\mathsf T}K^2 b/2\). Integrate against the normal tilted by these two quadratic forms and apply Jensen to the remaining real exponent. Its covariance is \([I-\eta K-(1-\eta)\eta K^2]^{-1}\), uniformly \(O_T(1)\) because the matrix inside is at least \(I-K\). Each \(u_i\) has variance \(O_T(H+\varepsilon)\). The sum of the expected errors from \(b_i\sin u_i\) is \(O_T(m(H+\varepsilon)^{3/2})\) by Cauchy–Schwarz, using \(D_{N,i}\ll H+\varepsilon\). The errors from \(\sin^2u_i\) cost \(O_T(m(H+\varepsilon)^2)\), since \(1-\mathbb E\cos(2\theta_i)\le4D_{N,i}\). This proves (2), uniformly for all the stated \(m,\eta\).

At \(\eta=1\), (2) and \(X\le\sum V_i\) sandwich the two log moments within \(o_T(1)\). Their moments are bounded above by \(e^{T+o(1)}\). Since \(e^v-e^u\ge v-u\) for \(v\ge u\ge0\), this implies \(\mathbb E[\sum V_i-X]=o_T(1)\). Now \(V_i-\sin^2\theta_i/2=\int_0^{E_i}s^2/(1+s)\,ds\ge E_i^3/9\). Since \(\sum\mathbb E E_i=O_T(1)\), Cauchy–Schwarz gives \(\sum\mathbb E E_i^2=o_T(1)\). Thus \(\sum_{i<m}D_{N,i}=\mathbb E X+o_T(1)\).

At \(\eta=1-h\), \(0<h\le1/2\), the matrix in (2) is
\((I-K)+h K(I-K)+h^2 K^2\). Its log determinant minus \(\ln\det(I-K)\) is \(h\,\operatorname{tr}K+O_T(h^2)\) by the trace and inverse norm bounds. Divide (2) by the coefficient \(h\) of \(\mathbb E X\) after applying the upper bound on the log moment, and let \(h\downarrow0\) after the width and height limits. This proves \(\sum D_{N,i}\le\tfrac12\operatorname{tr}K+o_T(1)\). The reverse bound follows sitewise by integration by parts and Cauchy–Schwarz, which give \(D_{N,i}\ge1-(1+K_{ii})^{-1/2}\). Summing the quadratic error costs \(O_T(m(H+\varepsilon)^2)\). We have proved
\[
              \sum_{i<m}D_{N,i}=\tfrac12\sum_{i<m}k_i+o_T(1).             \tag{3}
\]
For the last replacement the finite block \(K\) dominates its infinite-width limit \(K_\infty\) in the positive semidefinite order. Their trace difference is at most \(\ln\det(I-K_\infty)-\ln\det(I-K)=O(m\varepsilon)\), by integrating the log-determinant derivative. All errors in (3) are uniform over the indicated block lengths.

## Recovering each site

The half-line deficits decrease with depth by inclusion after translating the interval. Also \(0\le k_i-k_{i+1}\le C H^2\). The rank-one inverse formula upon deleting the first site expresses this difference as the square of the infinite cross leverage of sites \(0,i+1\), divided by \(1-k_0\). The square is at most \(k_0 k_{i+1}\), and \(k_{i+1}\le k_0=1-e^{-2H}\). Therefore differences of (3) at lengths separated by \(\delta/H\) give (1) after taking \(\delta\downarrow0\).

For a finite moving frame, if \(0\le i\le j\le i+r\) then \(D_{N,j}\le D_{N-r,i}\), by placing the shorter interval inside the longer with the observed sites aligned. Average over \(j-r\le i\le j\) for \(r=\lfloor\delta/H\rfloor\) and \(j\ge r\), and use (3) at width \(N-r\). This gives the same upper bound with error \(O(\delta H)+o(H)/\delta\). For \(j<r\) use the one-sided bound \(D_{N,j}\le e^{u_{N-j}}-1\le H+o(H)\) and \(k_j=2H+O(\delta H+H^2)\). The lower bound uses \(K_{jj}\ge k_j\) and the preceding sitewise inequality directly. This proves (1) in the simultaneous regime. The covariances \(k_j\) depend on the source, while all error bounds in the argument use only \(T,H,\varepsilon\).

For a field root at the natural width, a bounded numerator shift \(a^j\) gives the same cosine expectation up to exponentially small error. Truncate each geometric digit at a sufficiently large constant times \(n\) and use the absolute norm bound \((Cn^2+1)^d e^{nH}<p\) for a nonzero difference. The tail error is negligible relative to the return mass \(3^{-n/2}\), and is also \(o(H)\) in the stated limits. The rank-one Salem computation follows by normalizing the unique stable geometric row in the limiting Gram matrix. [Endpoint Gram proof and transfer](the-gaussian-endpoint-profile-of-a-hypothetical-small-unit.md)
