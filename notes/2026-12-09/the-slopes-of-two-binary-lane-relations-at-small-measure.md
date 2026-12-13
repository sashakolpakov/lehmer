# The slopes of two binary lane relations at small measure

Let \(\gamma\) be a fixed nontorsion algebraic unit with degree \(d\), logarithmic Mahler measure \(0<s=\ln M(\gamma)\le\ln2\), and \(u\) conjugates on the unit circle, counting both members of each complex pair. Put \(K=\mathbb Q(\gamma)\). For \(0\ne\alpha\in K\), let
\[
 \Lambda_m=\{(P,Q)\in(\mathbb Z[T]_{<m})^2:P(\gamma)+\alpha Q(\gamma)=0\}
\]
in the Euclidean metric on the two coefficient lists. Every rank-\(k\) sublattice has determinant at least \(e^{ks/2}\), at **every** width. For \(m\ge d\) the rank is \(2m-d\). Its lattice slopes \(\mu_i\), in increasing order with multiplicity, satisfy
\[
 \mu_i\ge s/2,\qquad
 \sum_{i=1}^{2m-d}(\mu_i-s/2)=\frac{u}{2}\ln m+C_{\alpha,\gamma}+o(1).    \tag{1}
\]
The slopes are those of the lower convex polygon of least log determinant versus rank. In particular, for any \(\delta>0\) at most \((\tfrac u2\ln m+O_{\alpha,\gamma}(1))/\delta\) lie above \(s/2+\delta\). Their empirical distribution tends to a point mass at \(s/2\).

## The determinant floor at every width

Fix \(w<s/2\) and let \(V_m\) be the initial filtration subspace for slopes at most \(w\). The padding argument for two lanes shows that \(V_m\) has polynomial rank at most one over \(\mathbb Q(T)\). Indeed if two polynomially independent vectors occurred at one width, their simultaneous shifts would fill the low subspaces at all later widths \(j\) up to bounded codimension. The full lattice has a rationally spanning set of bounded-length relation vectors uniformly in \(j\) for the fixed source. Its projected determinant on the remaining dimensions would therefore stay bounded. But its determinant is at least \(e^{(j-d)s}\), whereas the low determinant is at most \(e^{2jw}\). The argument applies to all real \(w<s/2\). [Scalar determinant, bounded vectors, and the padding proof](sharp-two-lane-growth-from-the-mahler-measure-of-the-decimated-base.md#the-part-of-the-relation-lattice-with-slopes-below-s2)

If the common rational-function line of a nonzero \(V_m\) lives entirely in one coordinate, this coordinate consists of multiples of the minimal polynomial of \(\gamma\). Their rank-\(k\) determinant is at least \(e^{ks}\) by the scalar reflected-pivot inequality. Otherwise the projections of \(V_m\) to each separate polynomial coordinate are injective, first over \(\mathbb Q\) and then on the real span. Write a lattice basis of \(\Lambda_m\cap V_m\) in the two coordinates and let \(G_1,G_2\) be its two positive definite Gram matrices. Each has determinant at least one by integrality and Cauchy–Binet. For \(k=\dim V_m\),
\[
       \det(G_1+G_2)^{1/k}
            \ge\det(G_1)^{1/k}+\det(G_2)^{1/k}\ge2 .
\]
For the determinant inequality, conjugate by \(G_1^{-1/2}\); for the positive eigenvalues of the resulting second matrix the elementary symmetric means dominate the corresponding powers of the geometric mean. Thus the covolume of the paired basis is at least \(2^{k/2}\). Either type of line contradicts the low determinant bound \(e^{kw}\) since \(w<s/2\le(\ln2)/2\). Consequently \(V_m=0\) for every such \(w\), proving the claimed floor. It also applies to relations on any sparse set of the two lanes' physical positions by zero padding. [Scalar reflected-pivot inequality](sharp-two-lane-growth-from-the-mahler-measure-of-the-decimated-base.md#determinants-of-scalar-and-paired-relations)

## The full covolume, including neutral conjugates

For \(m\ge d\) map the two coefficient lists by evaluation to Minkowski coordinates on \(K\), using each real place and the real and imaginary parts at one place from each complex pair. Write \(B_m\) for the resulting real \(d\)-by-\(2m\) matrix. Its image on the integral lattice is exactly the embedding lattice of \(\mathbb Z[\gamma]+\alpha\mathbb Z[\gamma]\), independent of \(m\) and of finite positive covolume \(c_{\alpha,\gamma}\). In fact the first \(d\) powers generate \(\mathbb Z[\gamma]\) additively, and a fixed integer clears the denominators of \(\alpha\) in this order. The integral kernel is primitive. Orthogonally projecting \(\mathbb Z^{2m}\) off its span gives a lattice of covolume \(1/\det\Lambda_m\). The restriction of \(B_m\) multiplies \(d\)-dimensional volume by \(\sqrt{\det(B_mB_m^{\mathsf T})}\), so
\[
              \det\Lambda_m=\sqrt{\det(B_mB_m^{\mathsf T})}/c_{\alpha,\gamma}.
\]

Replace the real coordinates by the full list of complex embeddings to obtain \(E_m\); this changes the Gram determinant by a fixed positive factor. For the embeddings write \(z_i=\sigma_i(\gamma)\) and \(a_i=\sigma_i(\alpha)\). Then
\[
      (E_mE_m^*)_{ij}=(1+a_i\bar a_j)
                   \sum_{\ell=0}^{m-1}(z_i\bar z_j)^\ell .
\]
Normalize each row of \(E_m\) by \(1\) if \(|z_i|<1\), by \(m^{-1/2}\) if \(|z_i|=1\), and by \(z_i^{-(m-1)}\) if \(|z_i|>1\). The normalized Gram matrix tends to a positive definite block diagonal matrix. Within the contracting block it is the Gram matrix of the infinite geometric rows with parameters \(z_i\) and their second coordinates \(a_i z_i^\ell\). Within the expanding block reverse the order of the columns of each lane to get the same limit with parameters \(z_i^{-1}\). Both blocks are positive definite by the Vandermonde determinant on their distinct parameters within the first lane. On the neutral block diagonal entries tend to \(1+|a_i|^2\) and different rows have inner products tending to zero by the finite geometric sum. The terms linking neutral and nonneutral blocks have size \(O_{\alpha,\gamma}(m^{-1/2})\). Contracting and expanding rows have vanishing inner products because their normalized geometric sequences concentrate at opposite ends. The product of the absolute row normalizations is \(m^{-u/2}e^{-(m-1)s}\). It follows that
\[
                \ln\det\Lambda_m=(m-1)s+\frac{u}{2}\ln m+
                                C'_{\alpha,\gamma}+o(1).
\]
The sum of the slopes is the log determinant, giving (1). In the hyperbolic case \(u=0\), the total excess above the floor stays bounded as the width grows.

There is also a finite-width bound uniform in the field when \(\alpha\) is integral. In the full complex coordinate matrix the denominator in the covolume formula is the absolute determinant of the embeddings of a basis of the image lattice. This is the square root of the absolute discriminant of that integral basis lattice, at least one, since the square before taking absolute value is a nonzero integer. Each embedding row has norm at most \(\sqrt{m(1+|a_i|^2)}\max(1,|z_i|)^{m-1}\). Hadamard's inequality therefore gives, for \(m\ge d\),
\[
 0\le\sum_i(\mu_i-s/2)\le
       \frac d2\ln(2m)+\left(\frac d2-1\right)s
                            +\sum_i\ln^+|\sigma_i(\alpha)|.
\]
For a native pair \(\alpha^r=\gamma\) in the common field the final term is \(s/r\). Consequently even when this source varies with \(m\), the fraction of slopes at distance at least any fixed \(\delta>0\) from \(s/2\) tends to zero if \(d\ln(2m)=o(m)\). The constants in the sharper neutral-conjugate asymptotic above depend on the source.

## Deleted positions and periodic masks

Suppose any \(t\) of the \(2m\) coefficient positions are deleted. If the retained columns still span \(K\) over \(\mathbb Q\), their image order lattice is contained in the original image lattice and has covolume at least \(c_{\alpha,\gamma}\). Deleting columns decreases \(B_mB_m^{\mathsf T}\) in the order of positive semidefinite matrices. The covolume formula therefore bounds the determinant of the restricted kernel by the full determinant. Its rank is \(2m-t-d\), and zero padding transfers the determinant floor. In particular its total slope excess above \(s/2\) is at most
\[
                    ts/2+(u/2)\ln m+O_{\alpha,\gamma}(1).
\]
Arbitrary deletions of \(o(m)\) positions preserve the limiting point mass. In that case the retained columns span \(K\) for large \(m\), since one of the disjoint blocks of \(d\) consecutive powers in the first lane survives intact.

There is also an exact floor for any fixed number \(n\ge2\) of complete lanes with nonzero scalars \(\beta_i\in K\). For coefficient lists \(P_i\) of width \(m\), take the relation lattice defined by \(\sum_{i=1}^n\beta_i P_i(\gamma)=0\). If
\[
                  0<s\le b_n=\frac n2\ln\frac n{n-1},
\]
every rank-\(k\) relation sublattice has determinant at least \(e^{ks/n}\) at every width. For fixed source and \(m\ge d\), the total slope excess above \(s/n\) is \((u/2)\ln m+O(1)\). Thus the assertion holds for every fixed number of lanes when \(s\le1/2\).

Here are details of the induction on \(n\). One lane has the scalar determinant floor \(s\). The full \(n\)-lane kernel has rank \(nm-d\) for \(m\ge d\), and its log determinant equals \((m-1)s+(u/2)\ln m+O(1)\) by the same Gram calculation. The fixed image lattice is \(\sum_i\beta_i\mathbb Z[\gamma]\), the Gram factors are \(\sum_i\sigma_j(\beta_i)\overline{\sigma_k(\beta_i)}\), and one nonzero lane suffices for the Vandermonde proof of positive definiteness. A bounded-length spanning set consists of the fitting shifts of the minimal polynomial in each coordinate and a fixed integer spanning set for the rational relations among the reduced lists of width \(d\).

For \(w<s/n\), padding and shifting again carry the low filtration into itself. If the rational-function span \(W\subset\mathbb Q(T)^n\) of that filtration at one width \(m\) had full rank, its independent vectors and their shifts at later widths \(j\) would give at least \(n(j-m+1)\) independent rational low vectors. Projecting the bounded-length spanning set onto the remaining bounded rank would give \(\ln\det\Lambda_j\le njw+O(1)\), contrary to its leading term \(js\). Therefore \(W\) is proper.

Let \(I\) consist of all coordinate axes contained in \(W\), with \(t=|I|<n\). The projection \(W'\) to the other \(q=n-t\) coordinates contains no coordinate axis, since all the axes on \(I\) already lie in \(W\). For the low lattice the kernel of this projection is a native relation lattice on the \(t\) coordinates, or a sublattice of one. Each rank-\(h\) such kernel has determinant at least \(e^{hs/n}\) by induction, since \(b_t\ge b_n\) for \(2\le t<n\). This monotonicity follows by writing \(2b_n=\int_0^1 n/(n-x)\,dx\).

For any rank-\(l>0\) lattice in the projection, deleting any one of the \(q\) remaining coordinates is injective: its rational kernel would belong to an axis in \(W'\). In particular \(q\ge2\). The \(q\) Gram matrices of a basis after these deletions are positive definite with determinant at least one by integrality; their sum is \((q-1)G\), where \(G\) is the Gram matrix of the projected basis. Minkowski's determinant inequality gives \(\det(G)^{1/(2l)}\ge\sqrt{q/(q-1)}\ge e^{s/n}\). The orthogonal quotient of the low lattice by its kernel maps contractively and injectively to this coordinate projection. Multiplying the kernel and quotient bounds rules out any nonzero low lattice. This completes the induction. Subtracting \((nm-d)s/n\) from the full log determinant gives the stated excess.

For a periodic mask with step \(h\) and \(n\) retained residues \(a_1,\ldots,a_n\), apply this theorem at the base \(\gamma=z^h\) to the scalars \(z^{a_i}\), provided they lie in \(\mathbb Q(z^h)\) and \(\ln M(z^h)\le b_n\). The result identifies the whole limiting slope mass for this mask. For example, for a fixed \(h\) with \(\mathbb Q(z)=\mathbb Q(z^h)\), every selection of \(n\) residues has bulk slope \(h\ln M(z)/n\) under the preceding inequality.

## Reweighting one of the two lanes

Give \((P,Q)\) squared length \(\lVert P\rVert^2+e^{2\tau}\lVert Q\rVert^2\) with fixed \(\tau\in\mathbb R\). In these coordinates the ambient integral lattice has covolume \(e^{m\tau}\), and the evaluation matrix has each second-lane column multiplied by \(e^{-\tau}\). The image of the integral lattice is unchanged. Applying the kernel–image formula with this ambient covolume gives
\[
             \ln\det\Lambda_{m,\tau}=m(s+\tau)+(u/2)\ln m+O(1).
\]
For \(|\tau|\le s\), every rank-\(k\) sublattice has determinant at least \(e^{k(s+\tau)/2}\). Indeed the earlier shift argument with the weighted metric forces polynomial rank at most one below slope \((s+\tau)/2\), using its new full determinant and the same bounded spanning vectors. On a pure coordinate line the floor is \(s\) or \(s+\tau\). On a mixed line the two Gram matrices give the floor \(\tfrac12\ln(1+e^{2\tau})\), which is at least \((s+\tau)/2\) since \(e^s\le2\le e^\tau+e^{-\tau}\). Each pure floor also suffices precisely in the specified range. Thus the new single bulk slope is \((s+\tau)/2\).

For \(\tau>s\), half of the empirical slope mass tends to \(s\) and half to \(\tau\). To prove this let \(h=m-d\), \(N=2m-d\), and set \(b(k)=s\min(k,h)+\tau\max(0,k-h)\). In any rank-\(k\) sublattice the pure first-coordinate kernel has rank \(i\le h\) and determinant at least \(e^{is}\). Its orthogonal quotient contracts injectively into a second-coordinate lattice of determinant at least \(e^{(k-i)\tau}\). Therefore \(b\) is a convex lower bound for the filtration polygon \(P\). The pure first lattice and the one-lane Gram estimate give \(0\le P(h)-b(h)\le (u/2)\ln m+O(1)\); the full determinant gives the same upper bound for \(P(N)-b(N)\). All slopes up to \(h\) are at least \(s\), with total excess \(O(1+\ln m)\). Beyond \(h\), their total negative deviation from \(\tau\) is at most \(P(h)-b(h)\), since the slopes increase and \(P\ge b\). Their positive deviation is then \(O(1+\ln m)\) by the endpoint bound. This proves the asserted limit. For \(\tau<-s\) exchanging coordinates and scaling all lengths by \(e^\tau\) gives equal limiting masses at \(s+\tau\) and zero. Thus changing the relative scale of the lanes can split the bulk into two masses; their locations are again independent of the particular scalar \(\alpha\in K^\times\).

## What can be detected in the prime field

If instead \(\alpha\notin K\), the native lattice is the direct product of two scalar relation lattices. Their rank-\(k\) sublattices each have covolume at least \(e^{ks}\), and the same holds in their direct product. To see this for an arbitrary sublattice, split off its kernel under projection to the second slot and project the orthogonal quotient further to that slot; this last map is an injective contraction into a scalar sublattice. With the one-lane version of the preceding Gram estimate, the empirical slope distribution in the independent case therefore tends to a point mass at \(s\). Together with (1), this separates field-linear dependence of the two lanes. For any fixed \(\alpha\in K^\times\), the location and the macroscopic mass of the limiting slope distribution are independent of the particular relation between the two lanes.

These statements can be read from finite prime-field data. Suppose now \(s<\ln2\), \(r\ge2\) is fixed, \(y\) reduces \(\gamma\) at a degree-one prime and \(x^r=y\) in \(\mathbb F_p\). Take \(m=\lfloor(\log_2p)/r\rfloor\). Form the rational span of all two-lane returns \(P(y)+xQ(y)=0\) with both polynomials of width \(m\) and all coefficients of absolute value at most \(m\). Intersect this span with \(\mathbb Z^{2m}\). For all sufficiently large \(p\), the result is exactly the native relation lattice at the root \(\alpha\) above \(x\). Indeed the absolute norm of each nonzero such value in \(K(\alpha)\) is at most \(\exp(me s+O_{\gamma,r}(\ln m))<p\) with \(e=[K(\alpha):K]\le r\). Thus all measured returns are native. Conversely shifts of the fixed scalar minimal polynomial in each slot, together with the finitely many field-linear matching relations when \(\alpha\in K\), span the native rational relation space; their coefficients fit the stated bound at large widths. The threshold in \(p\) can depend on \(\gamma,r\). The prime data therefore give the limiting bulk slope \(s/2\) for the roots in \(K\) and \(s\) for the others. The distinction concerns a saturated span reconstructed from finite returns. [Simultaneous reduction of root and lane partitions](which-roots-of-one-decimation-give-maximal-two-lane-expansion.md#exact-detection-of-roots-lying-in-the-base-field)
