# How long a prefix the affine endpoint can distinguish

On \(C_p\) let \(Y_n=\sum_{i<n}B_ix^i\), with independent fair bits and \(x\ne0\). Given two independent uniform initial strings \(U,U'\) of length \(b\), choose one by a hidden fair coin and observe the endpoint after a fresh fair suffix. With the two candidates known, the optimal probability of identifying the chosen one is \((1+t_{n,b})/2\), where
\[
 t_{n,b}=\mathbb E_{u,u'}d_{\rm TV}
       \big(\mathcal L(Y_n\mid U=u),\mathcal L(Y_n\mid U=u')\big).
\]
Take fixed \(a,A,\epsilon,\kappa>0\), \(a\ln p\le n\le A\ln p\), and assume
\[
 H(Y_n)\le(1-\epsilon)\ln p,\qquad
 \varphi(\operatorname{ord}_p x)\ge\kappa\ln p .
\]
For example take \(n=\lfloor(\log_2p)/2\rfloor\) and order \(>p^\gamma\) with any fixed \(\gamma>0\). At every sufficiently large eligible prime and every \(1\le b\le n\),
\[
 t_{n,b}\ \ge\ c\min\!\left\{1,\sqrt b
                   \left(\frac{\ln\ln n}{\ln n}\right)^{3/2}\right\}.       \tag{1}
\]
In particular a block of order \((\ln n/\ln\ln n)^3\) gives a positive distinguishing advantage independent of the prime.

The quantitative statement behind (1) is that for \(t=t_{n,b}\) sufficiently small there is a primitive monic polynomial \(Q\) with unit constant coefficient, \(Q(x)=0\bmod p\), a marked noncyclotomic factor, and
\[
              \ln M(Q)+\frac{\deg Q}{n}\ \le\ C\frac{t^2}{b}.             \tag{2}
\]
Here \(M\) is the ordinary multiplicative Mahler measure including all factors with multiplicity. All constants in (1) and (2) may depend on the four fixed parameters.

## Retaining the whole quotient from the lattice filtration

Write \(L=\ln p\). For each position \(i<b\), flipping bit \(i\) translates the common suffix by \(\pm x^i\). The triangle inequality through a second independent prefix gives \(d_{\rm TV}(\nu,\nu+x^i)\le2t\) for the suffix law \(\nu\). In particular the one-bit distance \(u_1\) between the two laws conditional on bit zero alone is at most \(2t\) by convolution. Two other consequences of convexity will be used below. Extending the word decreases its mean pair distance at a fixed prefix width. Shortening the tested prefix at fixed word length also decreases it, since the two unspecified parts of the original prefixes may be averaged independently.

Use the evaluation-kernel filtration beginning at width \(2n\), at a large **fixed** slope \(w\). Choose it so that \(L/w<\min(\kappa L,n/4)\) and \(\delta=-\ln(1-\exp[-e^{2w}/(4\pi\mathrm e)])\) is smaller than the absolute constants required below. Here are the hypotheses ensuring a positive plateau. At each width \(2n\le m\le 2n+\lfloor L/w\rfloor+1\) the selected subspace has codimension at most \(L/w\). If the codimension were zero, the uniform \(s\)-digit sum would have entropy at least \(L-2m\sqrt{2A_0 e^w/s}\), with \(A_0\) absolute. Choose \(s\) the least power of two above \(K e^w\), with \(K\) large enough to make this at least \((1-\epsilon/4)L\). Adding the binary digit planes to a long ordinary word bounds the same entropy above by \(H(Y_n)+m s(\ln2)u_1\). This is at most \((1-\epsilon/2)L\) for sufficiently small \(t\), since \(s\) is fixed. The codimensions are nonincreasing through these widths, so two consecutive ones agree at a positive value \(k\). [Digit-plane upper bound](../../solved-conjectures/research/lehmer-mahler-measure/the-one-step-translate-of-a-biased-prime-cycle-walk.md) · [Filtration, covering estimate and equality case](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md) · [Letwin, Reis and Rothvoss, Theorem 1.2 and Corollary 4.4](https://arxiv.org/abs/2610.29238)

At the smaller plateau width \(m\), the minimizing lattice spans \(V=Q\,\mathbb Q[T]_{<m-k}\) for some primitive integral \(Q\) of degree at most \(k\) with \(Q(x)=0\bmod p\). In fact \(\deg Q=k\) and \(Q(0)\ne0\). If every vector of \(V\) had final coefficient zero, multiplication by \(T\) would take the minimizing lattice isometrically into the evaluation kernel at the **same** width. Its image under orthogonal projection off \(V\) must be zero. Indeed an image of rank \(j>0\) would have covolume \(>e^{wj}\) by the filtration, but is a contraction of a rank-\(j\) quotient of the minimizing lattice of covolume \(\le e^{wj}\). This would force \(TV\subset V\), contradicting the largest degree in \(V\). The same argument with division by \(T\), using \(x\ne0\), excludes all vectors having zero constant term.

Let \(Z\) be the residue of a fair word of length \(2n\) in \(\mathbb Q[T]/Q\), and \(W\) its endpoint modulo \(p\). Equality in this quotient implies equality modulo \(p\) by primitivity and Gauss's lemma. On words padded to the plateau width, the projection off \(V\) determines \(Z\). The conditional entropy estimate for the projected lattice of rank \(k\) therefore gives
\[
                             H(Z\mid W)\le k\delta.                         \tag{3}
\]
If the binary word were injective in the quotient, it would have entropy \(2n\ln2\). Its field entropy is at most \(n\ln2+n(\ln2)u_1\), by the decreasing one-bit entropy increments. This contradicts (3) for small \(t\). Thus \(Q\) divides a nonzero signed binary difference. Trim the initial zeros using \(Q(0)\ne0\). The extreme coefficients of the resulting polynomial are both units, so Gauss's lemma makes \(Q\) monic up to sign with unit constant coefficient. Some irreducible factor vanishes at \(x\). A marked cyclotomic factor would have degree at least \(\varphi(\operatorname{ord}_p x)>k\). This gives the claimed noncyclotomic factor. [Projected conditional entropy, display (5)](../../solved-conjectures/research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md)

## How much signal any unimodular quotient retains

Multiplication by \(T\) on the full real remainder space of \(Q\) has matrix \(A\), \(|\det A|=1\), and cyclic vector \(v=1\). This includes repeated irreducible factors. Let \(v_i=A^iv\), \(C_m=\sum_{i<m}v_i v_i^T\). For any \(N\le2n\) and block width \(j\) with \(N-j\ge n\), the suffix covariance is \(D/4\), where \(D=A^j C_{N-j} A^{jT}\). Put \(V_j=(v_0,\ldots,v_{j-1})\), \(G=V_j^T D^{-1}V_j\). Then
\[
       \operatorname{tr}G\ \ge\ \ln\det(I+G)
          = \ln\frac{\det C_N}{\det C_{N-j}}\ \ge\ \frac{jk\ln2}{N}.
\]
Indeed for \(m>k\) the successive determinant ratio is \(1/(1-v^T C_m^{-1}v)\), which decreases with \(m\). The inequality \(\det C_{2m}\ge2^k\det C_m\) follows by normalizing \(C_m\) to the identity and using \(1+y\ge2\sqrt y\) on the eigenvalues of the other summand. Multiplying the successive ratios shows \(\ln(\det C_m/\det C_{m-1})\ge k\ln2/m\).

One can also project onto the real stable subspace along its invariant complement. In those coordinates \(C_\infty=\sum_{i\ge0}v_i v_i^T\) is invertible by cyclicity. With \(D=A^j C_\infty A^{jT}\) in that subspace, the actual tail covariance is at most \(D/4\), and \(\ln\det(I+G)=2j\ln M(Q)\) because the stable determinant is \(1/M(Q)\). These statements include the Jordan multiplicities. [One-site Gramian calculation](../../solved-conjectures/research/lehmer-mahler-measure/how-many-disjoint-sets-can-match-the-first-binary-power.md)

For two independent candidate prefixes write \(\omega_i=B_i-B_i'\). Put \(S=\omega^T G\omega\). Projecting in the direction \(D^{-1}V_j\omega\) gives two real laws shifted by \(S\) with standard deviations at most \(\sqrt S/2\). If \(S>0\), Chebyshev places at least three quarters of the mass of either in an interval of length \(2\sqrt S\). Cover it by at most \(2+2/\sqrt S\) half-open intervals of length \(S\). The mass of any such interval is the difference of the translated distribution functions at one cut. Thus the variation distance is at least \(c\min(1,\sqrt S)\). Since the coordinates of \(\omega\) are independent, centered, of variance \(1/2\) and fourth moment \(1/2\), one has \(\mathbb E S=\operatorname{tr}G/2\) and \(\mathbb E S^2\le3(\mathbb E S)^2\). Paley–Zygmund gives \(\Pr(S\ge\operatorname{tr}G/4)\ge1/12\). Using the two observations in turn proves for the quotient experiment
\[
 t_{N,j}(Q)\ \ge\ c_1\min(1,\sqrt{jR}),\qquad
                  R=\ln M(Q)+k/n .                                       \tag{4}
\]

## Paying for the field reduction once

For any \(j\le b\), reveal \(\lfloor n/j\rfloor\) consecutive disjoint initial blocks on the \(2n\)-site tape. The sum of their conditional mutual informations about \(Z\), given \(W\) and all preceding revealed blocks, is at most (3). At some block this information is at most \(2jk\delta/n\). Given earlier bits, their known contribution can be subtracted and the remaining values rescaled by a unit in each model. The new experiment has length \(N\le2n\) with at least \(n\) unexposed sites after the tested block. To compare it in the two models, sample a quotient endpoint conditionally on the field endpoint and the preceding bits, using the same sampling rule for every candidate. Pinsker's inequality and averaging give mean variation error at most the square root of half the conditional information for one candidate. The triangle inequality charges this twice for a pair. Consequently
\[
       c_1\min(1,\sqrt{jR})\ \le\ t+2\sqrt{jk\delta/n}.                   \tag{5}
\]
Take \(j=\min(b,\lfloor n/k\rfloor)\). Then the last term is at most \(2\sqrt\delta\). With \(2\sqrt\delta<c_1/4\) and \(t<c_1/4\), (5) forces \(jR<1\). Since \(k/n\le R\), the last term can now be absorbed, giving \(jR\le (2t/c_1)^2\). If \(b>\lfloor n/k\rfloor\), then \(jk/n\ge1/2\), a contradiction. Hence \(j=b\), proving (2). Applying Dobrowolski to the marked noncyclotomic factor of degree at most \(n\), with bounded degrees handled by finiteness, gives (1). [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

## A positive operator on the original cycle

Let \(\mu_b\) be the prefix-sum law and \(f(z)=\sqrt{\Pr(x^bY_{n-b}=z)}\) use the fair suffix law. Write \(P_b f=\mu_b*f\) with counting measure on \(C_p\). The positive operator \(I-P_b^*P_b\) measures the mean squared Hellinger distance between the two conditional endpoint laws, in the convention \(d_{\rm H}^2(\mu,\nu)=1-\sum\sqrt{\mu\nu}\). With unitary Fourier normalization its energy is
\[
 \mathcal E_{n,b}=1-\|P_b f\|_2^2
 =\sum_{h\in C_p}|\widehat f(h)|^2
       \left(1-\prod_{i<b}\cos^2(\pi h x^i/p)\right).                    \tag{6}
\]
The inequality \(d_{\rm TV}\le\sqrt2\,d_{\rm H}\) and Jensen give \(\mathcal E_{n,b}\ge t_{n,b}^2/2\). Thus at the width in (1) a fixed positive fraction of this specific vector's Fourier mass lies where the product of squared cosines is bounded away from one. This vector is determined by the ordinary tail at the same multiplier.

The operator energy gives a direct upper bound on the annular variance for the randomly punctured affine walk. Let \(q_n=\sum_y\Pr(Y_n=y)^2\) and \(h_n=H(Y_n)\). Put \(I=h_n-h_{n-b}\), the mutual information about the prefix, and write \(J\) for its information density on the sampled pair of prefix and endpoint. With \(\nu_u\) the conditional endpoint law and \(\mu\) its ordinary mixture, Jensen gives
\[
 \left\langle\mathbb E_u\sqrt{\nu_u},\sqrt{\mu}\right\rangle
      =\mathbb E_{\rm joint} e^{-J/2}\ \ge e^{-I/2}.
\]
Cauchy–Schwarz bounds the squared left side above by \(1-\mathcal E_{n,b}\). The entropy increments decrease, so \(I\le b h_n/n\), and the binary information-content estimate at parameter \(-1\) gives \(q_n\le e^{-h_n/2}\). Consequently, at **every** prime and multiplier,
\[
                    q_n\le (1-\mathcal E_{n,b})^{n/(2b)} .
\]
At any admissible annular observation width \(m\ge n\), its variance is therefore at most \(Cm(1-\mathcal E_{n,b})^{n/(2b)}\). In particular a growing \(b\) also suffices for a fixed power saving if the remaining Fourier mass \(1-\mathcal E_{n,b}\) is at most \(e^{-c b}\) for some fixed \(c>0\). At a high-order mark the ordinary positive real resolvent suffices. [Binary information-content estimate (1)](concentration-and-decoding-for-two-geometrically-shifted-binary-words.md) · [Annular variance bound (5)](how-randomly-deleted-vertices-recover-binary-growth-from-an-affine-spectrum.md)

There is an exact product at a single prime. For \(0\le j\le n\) let \(K_j=\mu_j*\sqrt{\mathcal L(x^jY_{n-j})}\) and \(L_j=\|K_j\|_2^2\), so \(L_0=1\), \(L_b=1-\mathcal E_{n,b}\), and \(L_n=q_n\). When the next candidate bit is exposed, at each tail site the root mean square of the two possible square roots of probabilities is replaced by their arithmetic mean, followed by the same convolution \(\mu_j\). Thus \(K_j/\sqrt2\le K_{j+1}\le K_j\) pointwise. The product \(\prod_{j<b}(L_{j+1}/L_j)=L_b\) has every factor in \([1/2,1]\). A bound \(L_b\le e^{-cb}\) is equivalent, up to changes of positive constants, to having \(L_{j+1}/L_j\le1-\delta\) on at least \(\delta b\) indices \(j<b\) for some \(\delta>0\). This follows by summing the negative logarithms, each in \([0,\ln2]\). It specifies the finite-group contraction still needed in these tests.

The fixed-width obstruction can also be seen directly. At a fixed algebraic unit with log measure \(h>0\), the limiting mutual information about a fixed initial block of \(b\) fair bits is at most \(bh\). Indeed it is the limit of \(H(Y_N)-H(Y_{N-b})\), and the one-site increments decrease to a rate at most \(h\) by the embedding-box bound for the fixed unit. The squared Hellinger triangle inequality through the mixture, and \(2d_{\rm H}^2(P,Q)\le D_{\rm KL}(P\Vert Q)\), give \(\limsup_N\mathcal E_{N,b}\le2bh\). Here \(\mathcal E\) is defined by the mean pair distance, which also makes sense in the algebraic model. At \(n=\lfloor(\log_2p)/2\rfloor\) the full binary partition agrees at all sufficiently large reducing primes when \(h<\ln2\), by the norm bound \(n^d e^{nh}<p\) for degree \(d\). For any fixed \(0<\gamma<1/2\), a positive proportion of primes split completely in the fixed normal closure and admit a reduction of order \(>p^\gamma\), by Chebotarev and exclusion of the primes dividing the norms of \(\alpha^i-1\) for \(i\le(2X)^\gamma\) in a dyad \((X,2X]\). The excluded product has logarithm \(O_\alpha(X^{2\gamma})\). Thus a uniform positive lower bound in (6) for one **fixed** \(b\) at all these high-order marks is equivalent to a positive Lehmer gap. Estimate (1) establishes it for a growing block. [Fixed-source entropy and prime transfer](../../solved-conjectures/research/lehmer-mahler-measure/the-one-step-translate-of-a-biased-prime-cycle-walk.md)

## Identifying one prefix out of a growing list

Let \(h_N=H(Y_N)\). For a true prefix and its sampled endpoint define the information density \(J=\ln(\Pr(Y_n\mid U)/\Pr(Y_n))\), evaluating both probability masses at the observation. Its mean is \(I=h_n-h_{n-b}\). At every multiplier,
\[
             \operatorname{Var}J\le C h_n .
\]
To prove this, for any sum \(Y\) of independent fair two-point variables in an abelian group, let \(F=-\ln\Pr(Y)\). Removing bit \(B_i\) leaves a noise variable \(Z_i\) of law \(\lambda_i\). The ratio \(r_i=\lambda_i(Z_i)/\Pr(Y)\) is the likelihood ratio of the joint pair \((B_i,Y)\) relative to its product of marginals. It belongs to \([0,2]\) on the product space, with zero allowed away from the sampled joint support. On this interval \(r\ln^2 r\le C_0(r\ln r-r+1)\) by continuity, including the limiting values at zero and one. Hence the second moment of \(\ln r_i\) under the joint law is at most \(C_0 I(B_i;Y)\). Resampling bit \(i\) holds \(Z_i\) fixed, so the change of \(F\) equals the change of \(\ln r_i\). Efron–Stein gives \(\operatorname{Var}F\le2C_0\sum_i I(B_i;Y)\le 2C_0 H(Y)\), by independence of the bits and conditional entropy subadditivity. Apply this to the endpoint and the suffix and use \(h_{n-b}\le h_n\) to get the inequality for \(J\).

Draw \(K\) independent fair candidate prefixes, choose their true index uniformly, and reveal the list and the endpoint. Declare the unique index with likelihood ratio at least \(e^{I/2}\) when it exists. The true index misses the threshold with probability at most \(4C h_n/I^2\). Each rival is independent of the endpoint, and its likelihood ratio has expectation one under that product law. Thus for \(I>0\) the overall error is at most
\[
                        4C h_n/I^2+(K-1)e^{-I/2}.                         \tag{7}
\]
This includes repeated candidates.

Write \(F_n=(\ln n/\ln\ln n)^3\) for large \(n\). Under the hypotheses above, the entropy increment \(g=h_n-h_{n-1}\) satisfies \(g\gg1/F_n\). This follows also from (1) at \(b=1\), since the binary mutual information is at least half the square of the one-bit conditional variation distance. The increments decrease, so \(I\ge bg\). In fact \(h_n\le C n g\ln(2n)\) throughout. For \(t_{n,1}\) above a fixed threshold this follows from \(h_n\le n\ln2\) and Pinsker. Below it, take the marked irreducible factor from (2) at \(b=1\), of degree \(d\ll ng\) and log measure \(h\ll g\). Reduction identifies the field endpoint as a function of this algebraic endpoint. The latter has at most \((C n)^d e^{nh}\) distinct values. In each embedding of modulus \(\rho\), absolute values are at most \(n\max(1,\rho)^n\). Partition the real or complex coordinate ranges into boxes of side \(1/3\), counting both coordinates of each complex pair. Two distinct order elements cannot share one product box, by the integral norm of their difference. This proves the entropy bound.

It follows that for
\[
                   b/\sqrt{n\ln(2n)\,F_n}\ \longrightarrow\ \infty
\]
one can identify the true prefix among \(\lfloor\exp(c b/F_n)\rfloor\) independent candidates with error tending to zero, uniformly over the eligible marks, for a sufficiently small fixed \(c>0\). In particular the optimal two-candidate success tends to one in this range. The exponent and its remaining degree loss come from (1).
