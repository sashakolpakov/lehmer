# Small-rank boundary perturbations of the native power matrix

For a squarefree monic integer polynomial P of degree d≥2 and constant term ±1, write H=log M(P), let B be multiplication by T in its ascending power basis, and set A=B^d. For a real or complex unitary U put r=min(rank(U−I),rank(U+I)). Define
$$
 L=\sqrt{\ln(2d)\,[d\ln(2d)+2(d-1)H+(d-1)/2]}.
$$
Then, putting log⁺0=0,
$$
 \log^+|\det(A-U)|\le d(H+1/2+\ln4)+r(H+1/2+\ln2+2L).                 \tag{1}
$$
Every such boundary with r=O(√d/ln(2d)) therefore costs at most exp(O(d)) at bounded H, in any expanding rank.

**A circle grid with omitted points.** For the roots z_i, fold a_i=z_i when |z_i|≤1 and a_i=1/conj(z_i) otherwise. Then |z_i−z_j|≤max(1,|z_i|)max(1,|z_j|)|1−a_i conj(a_j)|. For two roots on the same side use |a−b|≤|1−a conj(b)| on the disk. On opposite sides it is equality. The nonzero integer discriminant gives the sum over ordered i≠j of ln|1−a_i conj(a_j)| at least −2(d−1)H. For ρ=e^(−1/d) and p_k=Σ a_i^k, expand the logarithm to get
$$
 \sum_{k\ge1}\rho^k |p_k|^2/k=-\sum_{i,j}\ln|1-\rho a_i\overline{a_j}|
 \le d\ln(2d)+2(d-1)H+(d-1)/2 .
$$
Here |1−ρy|≥√ρ |1−y| for |y|≤1 and the diagonal factors are at least 1−ρ≥1/(2d). Cauchy–Schwarz and Σρ^k/k≤ln(2d) bound |Σ ln|1−ρ a_i/ω|| by L at every circle point ω. In particular ln||P||∞≤H+1/2+L by applying the same radial inequality to every factor of P.

For s=±1 write Ω={ω:ω^d=s}. If J⊂Ω has j elements, the retained product of |P(ω)| has prefactor exp((d−j)H). Replacing each retained |1−a_i/ω| by ρ^(−1/2)|1−ρ a_i/ω| costs at most exp(d/2). For each i the full smoothed product is |1−(ρa_i)^d/s|≤2; omitting the smoothed factors at J costs at most exp(jL) after multiplying over i. Thus
$$
 \prod_{\omega\notin J,\ \omega\in\Omega}|P(\omega)|
 \le \exp\{d(H+1/2+\ln2)+jL\}.                                       \tag{2}
$$
This argument allows roots on the grid.

**The block determinant.** In degree below 2d take the d shifts of P and the d columns T^(d+j)−Σ_i U_ij T^i. The absolute determinant equals |det(A−U)| by separating the quotient and remainder modulo the monic P in unimodular coordinates. Now choose s realizing r and separate W=W₀+(T^d−s)W₁ instead. The same matrix becomes
$$
 \begin{pmatrix}P(C_s)&sI-U\\ E&I\end{pmatrix}.
$$
Here C_s is the unitary cyclic shift modulo T^d−s, and E extracts the upper d coefficients of Pg for deg g<d, so ||E||≤||P||∞ by Parseval. Unitary Fourier conjugation diagonalizes P(C_s) on Ω. In the determinant of P(C_s)−(sI−U)E, expand by principal minors of the conjugated perturbation. Only subsets J with j≤r contribute. Each such minor costs at most (2||E||)^j, with the remaining diagonal product given by (2). Sum at most 2^d terms to obtain (1).

**The one-band witness.** For uniform signed permutation U and any real square matrix A, sign averaging in det(I+UA)^2 retains the squares of its principal-minor coefficients. Summing over permutations sends a fixed j-subset uniformly to every j-subset, hence Cauchy–Binet gives
$$
 \mathbb E_U|\det(A-U)|^2=\sum_{j=0}^d e_j(A^*A)/\binom dj.
$$
The two determinant averages agree since U and −U⁻¹ have the same distribution. Write D=det(I+A*A). The maximum over signed permutations is at least 2^(−d/2)√D and at most 2^(d/2)√D. For the upper bound apply the map [−U,I], of norm √2, to the d-frame [I;A]. For A=B^d, the established zonotope inequalities √D≤K_{2d} and K_{2d}/|S_{2d}|≤√D together with |S_{2d}|≤4^d show that log(K_{2d}/|S_{2d}|) differs from the maximum log boundary determinant by O(d).

For a power-stable nontorsion unit with H₀→0, the published Frobenius resultant estimate gives a power lying in any fixed positive height interval for which ln D≥(sd/2)ln2, with s ln2=ln(1/H₀)+O_interval(1). This lower bound and (1) imply that every maximizing signed boundary at that power has
$$
 \min\{\operatorname{rank}(U-I),\operatorname{rank}(U+I)\}
 \gg_{\mathrm{interval}}\frac{\sqrt d\,\ln(1/H_0)}{\ln(2d)} .
$$
The statement is conditional on a hypothetical sequence of such units. An exp(O(d)) bound for every signed permutation throughout even one fixed positive height interval remains unproved. [One-band criterion, especially (4)](../research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#congruences-between-powers-and-their-binary-zonotopes).

For a reciprocal irreducible unit β≠±1, coordinate reversal J sends v to β^(d−1)ι(v), where ι sends β to its inverse. Thus JA sends v to β⁻¹ι(v) and is an involution. Multiplication by β−β⁻¹ interchanges its rational ±1 eigenspaces, so each has dimension d/2. It follows that rank(A±J)=d/2 and det(A−U)=0 whenever min(rank(U−J),rank(U+J))<d/2. More generally, if JU is an involution with unequal eigenspace dimensions, its larger eigenspace meets the corresponding eigenspace of JA nontrivially and the determinant vanishes.
