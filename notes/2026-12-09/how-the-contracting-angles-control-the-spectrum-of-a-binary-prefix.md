# How the contracting angles control the spectrum of a binary prefix

For a nontorsion algebraic unit let the contracting conjugates be \(\lambda=e^{-h_\lambda+i\theta_\lambda}\), and put \(H=\sum h_\lambda=\ln M\). Give \(\theta_\lambda\) mass \(h_\lambda/H\), obtaining a probability measure \(\nu\). Divide the circle into \(m\) equal half-open cells centered at the Fourier grid angles \(2\pi l/m\). Write their masses in decreasing order as \(a_1,\ldots,a_m\), with \(A_k=\sum_{j\le k}a_j\).

Let \(\kappa_i\) be the decreasing eigenvalues of the limiting native Gram projection on the first \(m\) power sites, including zeros. Its logarithmic singular values are \(t_i=-\tfrac12\ln(1-\kappa_i)\). Normalize their cumulative mass by \(T_k=(mH)^{-1}\sum_{i\le k}t_i\). Below, cumulative sums are held at one beyond \(m\) and \(0<c_0\le mH\le C_0<\infty\). Constants depend only on this interval. There is no separation hypothesis on the roots.

For all \(1\le k,s\le m\) and integers \(L\ge1\),
\[
\begin{aligned}
 T_k&\le A_s+Ck a_{s+1},\qquad a_{m+1}=0,\\
 T_{(2L+1)s}&\ge (1-C/L)A_s,\\
 cA_k&\le T_k\le C A_k.                                                   \tag{1}
\end{aligned}
\]
Consequently, as \(m\to\infty\), **a set of \(o(m)\) modes carries all but \(o(1)\) of the logarithmic spectral mass if and only if \(o(m)\) grid cells carry all but \(o(1)\) of the angular mass**. This gives an angular criterion for the exponentially large sets of ordinary binary prefixes with pair affinity tending to one. The measurement and the width hypotheses for applying it on the original prime cycle are given in the prefix reconstruction theorem. The nonnegative finite-width Gram correction has total logarithmic cost \(O(m d\ln(2n)/n)\) at native width \(n\ge2m+2d+2\), so the same concentration criterion holds for the native finite prefix whenever that error tends to zero. [Prefix reconstruction and its spectral criterion](when-a-slow-multiplier-has-many-indistinguishable-binary-prefixes.md) · [Finite Gram comparison](what-two-random-prefixes-reveal-in-the-ordinary-subset-counts.md)

## A Fourier grid of evaluation vectors

Let \(B(z)=\prod_\lambda (|\lambda|/\lambda)(\lambda-z)/(1-\overline\lambda z)\) and \(S_m\) be the nilpotent forward shift on the first \(m\) monomials. The compression of multiplication by \(B\) there is \(B(S_m)\). In the Hardy space the orthogonal projection \(P_B\) onto the complement of \(BH^2\) is \(I-M_BM_B^*\). Its compression is precisely \(K_m=I-B(S_m)B(S_m)^*\), the limiting native prefix projection. Indeed the square-summable embedding rows are the contracting evaluation vectors, spanning the model space for the distinct native roots. The normalized Blaschke constant is \(e^{-H}\), hence the determinant of the triangular compression is \(e^{-mH}\) and \(T_m=1\). The argument below also applies to the model space for any finite multiset of disk roots. [Identification of the native projection](which-short-integer-packets-have-a-flat-resolvent-count.md)

Put \(R=e^{-1/m}\), \(z_l=R e^{2\pi i l/m}\) and \(k_z(w)=(1-\overline z w)^{-1}\). Let \(P_m\) retain the first \(m\) coefficients and let \(S_B\) be multiplication by \(w\) compressed to the model space. Invariance of \(BH^2\) under multiplication by \(w\) gives
\[
 P_B P_m k_{z_l}=(I-e^{-1}S_B^m)P_B k_{z_l},\qquad
 \|P_B k_{z_l}\|^2=\frac{1-|B(z_l)|^2}{1-R^2}.
\]
The first identity uses \(\overline z_l^m=e^{-1}\); the second follows from \(M_B^* k_z=\overline{B(z)} k_z\). The first common factor and its inverse have bounded operator norms. The columns \(P_m k_{z_l}/\sqrt m\) form a Fourier basis multiplied by the diagonal \((R^j)_{0\le j<m}\), also with uniformly bounded condition number.

For one root the squared modulus loss at \(z_l\) is exactly
\[
 g_{\lambda l}=\frac{(1-e^{-2h_\lambda})(1-R^2)}{|1-\overline\lambda z_l|^2}
 \asymp_{C_0}\frac{m h_\lambda}{1+\operatorname{dist}(l,j_\lambda)^2},
\]
where \(j_\lambda\) is its cell and distance is cyclic in grid units. This uses \(m h_\lambda\le C_0\). These losses have sum \(O_{C_0}(1)\) for each \(l\), and \(1-\prod(1-g_{\lambda l})\) lies between \(1-e^{-\sum g_{\lambda l}}\) and \(\sum g_{\lambda l}\). Hence the squared norm of each projected normalized column is comparable to the sum of the displayed grid kernels, including when \(B(z_l)=0\).

Take the divisor of \(B\) comprising just the roots in the top \(s\) cells, of total height \(H A_s\). Keeping the grid points within distance \(L\) of those cells retains at most \((2L+1)s\) columns. All other projected columns have summed squared norm at most \(C mH A_s/L\), by the tail of \(\sum_j(1+j^2)^{-1}\). Dropping those columns, then undoing the uniformly conditioned basis change, approximates the projection from the first \(m\) sites to the divisor model space with this squared Hilbert–Schmidt error, up to an absolute factor. Thus the sum of the discarded squared singular values is at most \(CmH A_s/L\). Passing to logarithmic values costs a bounded factor since every compression singular value of the triangular divisor is at least \(e^{-mH}\) by contraction and its determinant. The full model space contains its divisor model space, so the eigenvalues of the full prefix projection dominate those of the divisor individually. The divisor's total logarithmic mass is exactly \(mH A_s\). This proves the second bound in (1).

## Controlling a product with small mass in each cell

For any subproduct \(B_0\) of total height \(H_0\), set \(J=-\log B_0(S_m)\) using the finite Taylor series at zero and the real constant \(H_0\). For \(1\le j<m\), its \(j\)th subdiagonal is \(2\sum_{\lambda\mid B_0}e^{-ij\theta_\lambda}\sinh(jh_\lambda)/j\). Write \(T_m(\omega)\) for the Toeplitz moment matrix with entries \(\int e^{-i(i-j)\theta}\,d\omega(\theta)\). If the original angular mass retained in each cell is at most \(u\), then
\[
 \left\|\operatorname{Re}J - T_m\left(\sum_{\lambda\mid B_0} h_\lambda\delta_{\theta_\lambda}\right)\right\|
 \le C m^3\sum_{\lambda\mid B_0}h_\lambda^3\le C mH\,u^2.                 \tag{2}
\]
Taylor's bound for \(\sinh\) pays \(C m^2\sum h_\lambda^3\) per entry. The last inequality uses \(h_\lambda\le Hu\) and \(mH\le C_0\). For a trigonometric polynomial \(f\) from the first \(m\) monomials, its supremum squared on a cell of length \(b=2\pi/m\) is at most \(2b^{-1}\int|f|^2+2b\int|f'|^2\) on that cell. Sum over cells and use \(\|f'\|_2\le m\|f\|_2\). The Toeplitz matrix in (2) has norm at most \(C mH u\). Thus \(\|\operatorname{Re}J\|\le C mH u\), independently of the number of roots. The largest logarithmic singular loss of \(e^{-J}\) is \(\ln\|e^J\|\le\lambda_{\max}(\operatorname{Re}J)\), by differentiating \(\|e^{vJ}f\|^2\) in real \(v\).

Split the product into the top \(s\) cells and the rest. The sum of the \(k\) largest logarithmic losses is subadditive under multiplication of invertible matrices, by applying the operator norm of the \(k\)th exterior power to the inverse product. The first factor costs at most its entire logarithmic mass, \(mH A_s\). The other costs at most \(Ck mH a_{s+1}\). This proves the first inequality in (1). Take \(s=k\) for its uniform upper consequence. For the lower consequence take \(s=k\) and a fixed sufficiently large \(L\) in the grid bound. The top \(k\) terms carry at least a fraction \(1/(2L+1)\) of the top \((2L+1)k\) terms.

If \(s=o(m)\) cells suffice, choose \(L\to\infty\) with \(Ls=o(m)\). Conversely, if \(k=o(m)\) modes suffice, choose \(k\ll s=o(m)\) with \(k/s\to0\), using \(a_{s+1}\le1/(s+1)\). This proves the equivalence, including for a bounded number of significant modes.

The two probability lists even agree on the logarithmic scale of the ranks. Sample a rank \(I\) with probabilities \(a_i\), or a rank \(I'\) with probabilities \(t_i/(mH)\). For \(L\ge2\), (1) bounds either cumulative probability at rank \(k\) by the other one at rank \((2L+1)k\) plus \(C/L\), using \(s=Lk\) in the first direction. Integrating their tails on \(0\le\ln k\le\ln m\) gives
\[
 |\mathbb E\ln I-\mathbb E\ln I'|\le C\ln(2L)+C\ln(2m)/L.
\]
It also follows that \(\ln I/\ln m\) and \(\ln I'/\ln m\) have the same subsequential weak limits along corresponding sequences.

## Diffuse angular masses and individual modes

If every cell has mass at most \(C_1/m\), there is a comparison for each individual mode,
\[
 \max_{i\le m}\big|t_i/H-\lambda_i(T_m(\nu))\big|
                         \le C_{c_0,C_0,C_1} H\ln(2m).                     \tag{3}
\]
In particular all the \(t_i\) are \(O(H)\), and \(o(m)\) modes account for \(o(1)\) of the mass. To prove (3), (2) gives \(\|\operatorname{Re}J-H T_m(\nu)\|=O(H^2)\) for the full product, with \(\|\operatorname{Re}J\|=O(H)\). The analytic triangular part reconstructs \(J\) from \(\operatorname{Re}J\) at operator cost \(O(\ln(2m))\). Indeed, conjugate by the diagonal phases \(e^{int}\) and integrate against the one-sided Dirichlet kernel, of \(L^1\) norm \(O(\ln(2m))\), to select the lower diagonals, then double the strict part. The diagonal of \(J\) is real. Integrating the exact derivative gives
\[
 K_m=2\int_0^1 e^{-vJ}(\operatorname{Re}J)e^{-vJ^*}\,dv
      =2H T_m(\nu)+O_{\mathrm{op}}(H^2\ln(2m)).
\]
Eigenvalue perturbation and \(-\tfrac12\ln(1-\kappa)=\kappa/2+O(\kappa^2)\) give (3).

For a concrete lower frame bound, suppose in addition that each cell on the finer regular grid of \(L m\) cells has mass at least \(c_1/(Lm)\), with fixed \(L\ge20\). Choose a point of minimum \(|f|\) on each closed fine cell. For fine cell length \(b=2\pi/(Lm)\), the elementary bound \(\int_{\rm cell}|f|^2\le 2b\min|f|^2+2b^2\int_{\rm cell}|f'|^2\) sums to a lower bound on \(b\sum\min |f|^2\), since \(2b^2 m^2<1/2\). Hence \(T_m(\nu)\succeq c I\) and every \(t_i\ge c' H\) for sufficiently small \(H\). In this regime each actual prefix has only \(e^{o(m)}\) neighbors of affinity tending to one, natively and at faithful primes, by the affine-plane obstruction in the prefix theorem.

## Entropy of the two lists

The two **unnormalized Shannon entropies differ by a bounded amount**, independently of the width,
\[
 \left|H_{\rm Sh}((a_i))-H_{\rm Sh}((t_i/(mH)))\right|\le C_{c_0,C_0}.       \tag{4}
\]
Use a different grid radius \(L_i\ge1\) for each retained cell. In the preceding column argument the union then has size at most \(M=\sum_{i\le s}(2L_i+1)\). The points outside this union are a distance greater than \(L_i\) from cell \(i\), so their column mass for that divisor is at most \(CmH\sum_{i\le s}a_i/L_i\). Thus \(T_M\ge A_s-C\sum_{i\le s}a_i/L_i\), with the same convention when \(M\ge m\).

For a decreasing probability list \(p\) write \(P_k=\sum_{i\le k}p_i\), allowing \(P_0=0\), and put
\[
 F_p(v)=\sum_i\min(p_i,v)=\min_{0\le k\le m}(1-P_k+kv),\qquad
 \int_0^1 F_p(v)\,\frac{dv}{v}=1+H_{\rm Sh}(p).
\]
Writing \(b_i=t_i/(mH)\), take the cells with \(a_i>v\) and radii \(L_i=\lceil\sqrt{a_i/v}\rceil\). Using \(k=\min(M,m)\) bounds
\[
 F_b(v)\le\sum_{a_i\le v}a_i+C\sum_{a_i>v}\sqrt{a_i v}
        \le F_a(v)+C\sum_{a_i>v}\sqrt{a_i v}.
\]
The integrated error is at most \(2C\sum a_i=2C\). For the reverse bound take \(s=\#\{i:a_i>v/C\}\) in the first line of (1), enlarging its constant to at least one. This gives \(T_k\le A_s+kv\) for every \(k\). The empty heavy set uses the same operator bound for the entire light product. Hence \(F_b(v)\ge\sum_{a_i\le v/C}a_i\). Integration gives \(1+H_{\rm Sh}(b)\ge\sum_i a_i\ln^+(1/(Ca_i))\ge H_{\rm Sh}(a)-\ln C\), proving (4).

## Equal angular weak limits with opposite prefix spectra

Suppose a family of Salem numbers tends to one. Each can first be replaced by a positive Salem root in its own field which is no proper power there. Indeed the group of units modulo roots of unity is finitely generated and free, and the field has a real embedding so its roots of unity are \(\pm1\). Extract the full power in the unit group modulo sign. At the positive real embedding adjust the sign of its representative to make its power the given positive unit. The extracted unit generates the same field, since its power was primitive as a field generator. Its conjugates above the expanding and contracting roots are positive: the expanding one was chosen positive, and reciprocity forces the positive contracting value. For this last point, the minimal polynomial has a conjugate on the unit circle, so agrees up to scale with its reciprocal by complex conjugation and irreducibility. The remaining conjugates have modulus one. The logarithmic measure shrinks by the power taken. Thus we may work with prime-power-free positive Salem seeds.

For any odd prime \(r\), the binomial irreducibility criterion over the seed field and the tower law give the full radical with minimal polynomial \(P(T^r)\). Its angular measure is the uniform \(r\)-grid, and its normalized contracting Blaschke product is \((e^{-H}-z^r)/(1-e^{-H}z^r)\). Taking primes \(r\asymp\sqrt m\) gives a measure tending weakly to Haar, with all spectral mass on at most \(r=o(m)\) modes. Taking primes \(r\ge m\) gives the same weak angular limit and \(B(S_m)=e^{-H}I\), hence \(t_i=H\) at every site. These are actual algebraic sources conditional on the hypothetical Salem family, and their complete binary partitions transfer at sufficiently large reducing primes for each source. The angular grid in (1) resolves a distinction that their macroscopic weak limits cannot see. [Full radicals, prime transfer, and the separated lane calculation](what-two-random-prefixes-reveal-in-the-ordinary-subset-counts.md)
