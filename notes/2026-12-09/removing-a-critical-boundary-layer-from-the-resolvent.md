# Removing a critical boundary layer from the resolvent

Let \(a\) be a nontorsion algebraic unit, \(P\) its minimal polynomial, \(d=\deg P\) and \(H=\ln M(P)\). Let \(v_i\in\mathbb Z^d\) be the column of \(a^i\) in its power basis. Work on the radian torus \(\mathbb R^d/(2\pi\mathbb Z)^d\), with phase \(\theta_i=v_i^{\mathsf T}z\), and put \(f(\theta)=(2-\cos\theta)^{-1}\), \(V=-\ln f\). At width \(N\) the law \(\mu\) has density proportional to \(\prod_{i<N}f(\theta_i)\) against Haar probability. Denote its integral before normalization by \(Z_N\), and put \(G=\sum_{i<N}v_iv_i^{\mathsf T}\).

Remove \(i\) sites from the left and \(j\) from the right, so \(m=i+j\) and the remaining interval has length \(N-m\). Write \(G_0\) and \(\mu_0\) for the remaining Gram matrix and tilted law, in the same ambient coordinates. For any fixed \(T>0\), suppose \(mH\le T\). Along moving sources assume \(H\to0\) and \(\epsilon_N/H\to0\), where \(\epsilon_N=d\ln(2N)/N\). All estimates also apply on first taking \(N\to\infty\) at fixed \(P\) and then letting \(H\downarrow0\). In these regimes \(N-m\ge2d+2\) eventually. With \(\mathcal N_\circ(0,C)\) denoting the image modulo \(2\pi\mathbb Z^d\) of a centered real Gaussian of positive semidefinite covariance \(C\), one has
\[
 d_{\rm TV}\left(\mu_0,\ \mu*\mathcal N_\circ(0,G_0^{-1}-G^{-1})\right)
          \ll_T \sqrt{H+\epsilon_N/H}.                                  \tag{1}
\]
There is no restriction on the number of contracting or neutral conjugates. The estimate compares probability laws on the native torus. Its consequence for the discrete prime group is a statement about the actual weighted counts below.

## Comparing two joint laws

Let \(L\) contain the \(m\) removed rows \(v_b^{\mathsf T}\). Put \(K=LG^{-1}L^{\mathsf T}\), \(\Sigma=(I-K)^{-1}\) and \(X_b(z)=\sin\theta_b\) on these rows. Since \(G_0=G-L^{\mathsf T}L\) is positive definite, the spectrum of \(K\) is in \([0,1)\). The remaining interval is a unimodular image of an initial interval. Thus
\[
 \det\Sigma=\det G/\det G_{N-m},\qquad Z_{\rm remaining}=Z_{N-m}.
\]
We record the bounds used below. The initial Gram determinant increments decrease to \(2H\), and the last increment at any \(l\ge N/2\) is at most \(2H+O(\epsilon_N)\). This follows by Hadamard in embedding coordinates, \(\det G_l\le l^d e^{2lH}\), and averaging from \(\det G_d=1\). The increments \(-\ln(Z_l/Z_{l-1})\) decrease and their average through \(l\) is at most \(H+O(\epsilon_N)\) by the native digit packing bound. Hence
\[
 e^{2mH}\le\det\Sigma\le e^{2mH+O(m\epsilon_N)}\ll_T1,\qquad
 Z_{N-m}/Z_N\le e^{mH+O(m\epsilon_N)}.                                 \tag{2}
\]
At each observed site the leverage \(v_b^{\mathsf T}G^{-1}v_b\) is at most the endpoint leverage of a consecutive interval of length \(\lceil N/2\rceil\) having it as one end. The same comparison applies to the cosine deficit \(1-R_b=\mathbb E_\mu(1-\cos\theta_b)\) by the cosine correlation inequality. Consequently \(K_{bb}\ll H+\epsilon_N\), \(1-R_b\ll H+\epsilon_N\), and \(\operatorname{tr}K\ll_T1\). All eigenvalues of \(\Sigma\) are at least one, so (2) bounds its operator norm. [Gram increments, the native endpoint calculation and the finite degree error](the-gaussian-endpoint-profile-of-a-hypothetical-small-unit.md) · [Packing and site comparison](how-flat-the-resolvent-count-is-at-interior-powers.md)

For a real vector \(b\in\mathbb R^m\), put \(w=G^{-1}L^{\mathsf T}b\) and let \(\mu_w\) be \(\mu\) translated by \(w\). Its relative entropy satisfies
\[
  D(\mu_w\|\mu)\le\tfrac12w^{\mathsf T}G w=\tfrac12 b^{\mathsf T}Kb.
\]
Indeed \(V''\le1\) on the real line; expand each \(V(\theta_i+v_i^{\mathsf T}w)-V(\theta_i)\) at \(\theta_i\) and integrate under the even law \(\mu\). The linear term has mean zero. Also \(\mathbb E_{\mu_w}X\) at row index \(b'\) equals \(R_{b'}\sin((Kb)_{b'})\); here and below the vector of sines is indexed by the removed sites.

Consider the joint law of a standard Gaussian \(b\) and an independent torus sample \(z\sim\mu\), tilted by \(\exp(b^{\mathsf T}X(z))\). Its normalizing mass is \(M=\mathbb E_\mu \exp(|X|^2/2)\). The comparison law draws \(b\sim\mathcal N(0,\Sigma)\) and then \(z\sim\mu_w\). The relative entropy of the comparison law with respect to the tilted joint law is at most
\[
 \ln M-\tfrac12\ln\det\Sigma+
 \sum_{b'}(\Sigma K)_{b'b'}
       \left[1-R_{b'}\exp\{-\tfrac12(K\Sigma K)_{b'b'}\}\right].
                                                                    \tag{3}
\]
In fact the Gaussian relative entropy is \(\tfrac12(\operatorname{tr}(\Sigma K)-\ln\det\Sigma)\), and the mean translation entropy is at most \(\tfrac12\operatorname{tr}(K\Sigma)\). The expected linear tilt subtracts precisely the complementary term because for a centered joint Gaussian pair \((U,V)\) one has \(\mathbb E[U\sin V]=\operatorname{Cov}(U,V)e^{-\operatorname{Var}(V)/2}\). Since \(K\) commutes with \(\Sigma\), the diagonal entries of \(\Sigma K\) are nonnegative and their sum is bounded in terms of \(T\). Those of \(K\Sigma K\) are \(O_T(K_{b'b'})=O_T(H+\epsilon_N)\). Thus the last term in (3) is \(O_T(H+\epsilon_N)\).

Pointwise \(V(\theta)\ge\sin^2\theta/2\), because \(\ln(1+e)\ge e-e^2/2\) for \(e=1-\cos\theta\). It follows that \(M\le M_0:=Z_{N-m}/Z_N\). Combining (2), (3) and nonnegativity of relative entropy gives
\[
 D(\text{comparison}\|\text{tilted joint})+\ln(M_0/M)
         \ll_T H+\epsilon_N/H .
\]
The torus marginal of the tilted joint is \(e^{|X|^2/2}\mu/M\); the true deleted marginal is \(e^{\sum_{b'}V(\theta_{b'})}\mu/M_0\). By pointwise domination their variation distance is at most \(1-M/M_0\). The comparison marginal is \(\mu\) convolved with a wrapped Gaussian of covariance \(G^{-1}L^{\mathsf T}\Sigma L G^{-1}=G_0^{-1}-G^{-1}\), by the matrix inverse identity. Pinsker's inequality and projection to the torus prove (1).

## Two original prime counts at critical depths

At the natural width \(N=\lceil\log_2p\rceil\), let \(x\) be any root of \(P\) modulo \(p\). Use the weighted relation counts \(C_N\) with bilateral geometric digit probabilities proportional to \((2-\sqrt3)^{|k|}\). For integers \(k,l\), put \(u=k v_i+l v_{N-1-j}\). Uniformly for \((i+j)H\le T\) and \((|k|+|l|)\sqrt H\le T\),
\[
 \frac{C_N(k x^i+l x^{N-1-j})}{C_N(0)}
     =\exp(-u^{\mathsf T}G^{-1}u/2)+O_T(\sqrt{H+\epsilon_N/H}).         \tag{4}
\]
In particular the single count at depth \(i\) has the Gaussian profile with variance \(v_i^{\mathsf T}G^{-1}v_i\) whenever \(iH\le T\). The same statements hold at the native unit.

Apply (1) to the character with exponent vector \(u\). Its expectation under \(\mu_0\) is the corresponding two-endpoint ratio on the remaining interval. By the two-endpoint score estimate at that interval its value is \(\exp(-u^{\mathsf T}G_0^{-1}u/2)+O_T(\sqrt{H+\epsilon_N/H})\): the endpoint Gram diagonal there is \(1-e^{-2H}+O(\epsilon_N)=2H+O(H^2+\epsilon_N)\), and the off-diagonal term has exactly the normalized correlation appearing in that estimate. The longer-interval expectation is multiplied in (1) by \(\exp[-u^{\mathsf T}(G_0^{-1}-G^{-1})u/2]\). This factor is bounded away from zero in terms of \(T\), because \(u^{\mathsf T}G_0^{-1}u\le (|k|+|l|)^2 O(H)\). Division proves the native formula. [Two-endpoint estimate and its moving-width proof](the-gaussian-endpoint-profile-of-a-hypothetical-small-unit.md#a-single-limit-in-which-the-degree-may-grow)

For the field ratio truncate every independent geometric digit at absolute size \(A N\), with \(A\) a sufficiently large absolute constant. A nonzero truncated native sum minus this mixed target has absolute norm at most \((A N^2+|k|+|l|)^d e^{NH}<p\) in the moving regime. The same strict inequality holds for all large reducing primes when \(P\) is fixed with \(H<\ln2\). The truncated counts then agree exactly. The omitted probability \(O(N(2-\sqrt3)^{AN})\) divided by the minimum return mass \(3^{-N/2}\) can be made exponentially small in \(N\), uniformly in the sites and targets. This proves (4). The fixed-source-first interpretation uses the limsup of the error for each fixed \(P\), bounded by \(O_T(\sqrt H)\) for sufficiently small \(H\).

At a fixed Salem number \(a=e^H\), the only square-summable left geometric row in embedding coordinates is \((e^{-Hi})_{i\ge0}\). The other rows after unit normalization have vanishing projection on each fixed coordinate, as follows from the block Gram limit in (3) of the two-endpoint paper. Thus \(v_i^{\mathsf T}G^{-1}v_i\to(1-e^{-2H})e^{-2Hi}\). For bounded \(iH\), the exponent in (4) at \(l=0\) reads \(-Hk^2e^{-2Hi}+O_T(H)+o_P(1)\). This describes the actual count at every reducing prime in the stated order of limits.
