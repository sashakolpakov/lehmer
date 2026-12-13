# The sharp worst edge count at the binary width

Let \(p\) be a prime and \(x\in\mathbb F_p^\times\) have order \(>\sqrt p\). Write \(D_x f(s)=\mathbb E f(xs+B-B')\), with two independent fair bits, and let \(K_x\) be the principal submatrix obtained by deleting the physical state zero. Define
\[
 S_x=(K_x+K_x^*)/2,\qquad
 N_n(p,x)=\#\{\lambda(S_x)\ge\cos(\pi/(n+1))\},\qquad
 L_n(p,x)=\ln(p/N_n(p,x)).
\]
The count includes multiplicities and \(L_n=+\infty\) at count zero. Write \(L_n(p)=\min_x L_n(p,x)\) over the specified orders. Define \(h_*\) as the infimum of \(\ln M(P)\) over primitive irreducible integer polynomials with a nonzero root that is not a root of unity. All logarithms are natural.

At the ordinary binary width \(n=\lceil\log_2 p\rceil\), the worst count among all the high-order multipliers of **every prime** satisfies the sharp extremal law
\[
                       \liminf_{p\to\infty}\frac{L_n(p)}{n}=h_* .       \tag{1}
\]
The same limit inferior holds on every density-one subset of primes. More generally, on every such set (including all primes), for each prescribed \(n=n(p)\to\infty\) with \(n/\ln p\to C\in[0,\infty)\), the answer is \(\min(h_*,1/C)\), interpreting \(1/0=+\infty\). If \(C h_*>1\), every eligible multiplier has exactly one eigenvalue in this band eventually. At the binary width the edge energy \(E=1-\cos(\pi/(n+1))\) therefore has \(\liminf\sqrt E\, L_n(p)=\pi h_*/\sqrt2\).

There is a quantitative inverse at the observed prime. Fix \(A,B>0\), let \(n\to\infty\), \(n\le B\ln p\), and put \(L=L_n(p,x)\). If \(N_n(p,x)\ge2\) and \(L\le An\), then at **every** such prime there is a primitive irreducible noncyclotomic \(P\) with \(P(x)=0\bmod p\), \(H=\ln M(P)\), \(d=\deg P\), and
\[
 nH+\tfrac12 d\ln n
    \ \le\ L+O_{A,B}\!\left(\frac{n}{(\ln n)^4}+d\ln\ln n\right).       \tag{2a}
\]
If \(N=N_n(p,x)\ge p^\eta\) for any fixed \(\eta>0\), one can choose \(P\) so that
\[
 nH+d\ln n
    \ \le\ L+O_{A,B}\!\left(\frac{n}{(\ln n)^4}+d\ln\ln n\right).       \tag{2b}
\]
Every equality between two original length-\(n\) binary words at \(x\) then holds exactly when it holds at a complex root of this same \(P\). In fact (2b) also holds whenever \(\ln N\ge n/(\ln n)^a\) for any fixed \(a>0\), with an implied constant depending on \(a\). At \(L=o(n)\) the recovered polynomial has \(H=o(1)\), \(d=o(n/\ln n)\) and unit endpoints. Positivity of \(h_*\) remains open.

There is an unconditional consequence stated solely in terms of the finite walk and the original binary subset sums. Write \(Y_n(p,x)=|\{\sum_{i<n}e_i x^i:e_i\in\{0,1\}\}|\). At **every prime and every nonzero multiplier**, uniformly for \(n\) sufficiently large,
\[
           N_n(p,x)\,Y_n(p,x)
                  \ \le\ p\,\exp\!\left(C\,\frac{n\ln\ln n}{\ln n}\right). \tag{2c}
\]
This inequality needs no order hypothesis. At the original binary width it bounds the product by \(p^{1+o(1)}\). For reductions of the golden ratio there are primes where both factors have positive exponents and their product is at least \(p/(\ln p)^{O(1)}\).

The archive proves an edge law at each fixed algebraic unit for the symmetric fair walk and a qualitative uniform power-saving criterion. Here the noise is the difference of two bits. The sharp coefficient at logarithmic width comes from controlling the total loss along an almost full-length segment. Bounding the volumes of successive shifted lattice bases in the window determinant supplies the degree term in (2b). [Earlier fixed-unit law and qualitative criterion](../../solved-conjectures/research/lehmer-mahler-measure/counting-eigenvalues-at-the-edge-of-the-binary-affine-walk.md)

## Energy on an almost full-length interval

In the additive Fourier basis the full operator is a weighted permutation on the map \(\xi\mapsto x\xi\), with weights \(w_\xi=\cos^2(\pi \xi/p)\). There is one stationary coordinate. On each nonzero cycle the contribution of a bond to the form of \(I-(D_x+D_x^*)/2\) is
\[
   Q_e(f)=\tfrac12(|a|^2+|b|^2)-w_\xi\Re(a\overline b).
\]
It bounds each of \((|a|-|b|)^2/2\) and \((1-w_\xi)(|a|^2+|b|^2)/2\) from below. Puncturing in physical space changes the upper eigenvalue count by at most one by interlacing.

Take \(k=\lfloor n/(\ln n)^4\rfloor\) and partition every nonzero cycle into blocks of \(k\) to \(2k\) consecutive edges. The order is larger than \(2n+10\) in the range above for large \(p\). A block is bad when \(V=\sum(1-w_\xi)\ge1/k\). If its form is \(Q\), then the smallest vertex modulus is at most \(\sqrt{kQ}\). Cauchy–Schwarz along the block gives an oscillation at most \(2\sqrt{kQ}\). Consequently \(Q\) pays \(1/(100k)\) times the sum of the two squared endpoint moduli and \(1/(100k^2)\) times the sum of squared moduli of all of its vertices, simultaneously.

A maximal good run of \(s\) edges between bad blocks thus has the usual gradient energy of the moduli and two endpoint penalties. Extend each endpoint linearly to zero over \(R=100k\) edges. The penalties pay for both extensions. The Dirichlet path inequality bounds the run's energy, including its allocated penalties, below by \(1-\cos(\pi/(s+2R))\) times its squared norm. Vertices that belong only to bad blocks have energy at least \(1/(100k^2)\) times their squared norm. Both bounds are strictly above the target gap for the bad-only vertices and for runs of length \(s<n+1-2R\).

Put \(m=n-2R\). Impose zero on every vertex in longer runs and on fully good cycles. The preceding form inequalities on the other vertices and min–max show that the nonconstant upper eigenvalue count is at most the number of imposed zeros. Each long run has \(s-m+1\) starts of \(m\) good edges, and \(s+1\le(m+1)(s-m+1)\). On fully good cycles each vertex is a start. Each such window meets at most \(m/k+2\) good blocks, so its total deficit is at most \((m/k+2)/k\). Thus
\[
 N_n(p,x)\le 1+(m+1)\#\left\{\xi\ne0:
    \sum_{i<m}\|\xi x^i/p\|^2\le C_0 n/k^2\right\}.                     \tag{3}
\]
Here \(\|z\|\) is distance to the nearest integer. We used \(\sin^2(\pi z)\ge4\|z\|^2\).

## Counting those windows at every prime

Let \(J\) count all starts, including zero, with centered phase vector of length \(m\) and Euclidean norm at most \(r=\sqrt{C_0n}/k\). Write \(A_0=\ln(p/J)\). For \(N_n\ge2\), (3) gives \(J\ge2\) and \(A_0\le L+O(\ln n)\). Henceforth suppose \(L\le An\). The rank argument below uses \(r=O((\ln n)^4/\sqrt n)\).

For \(1\le a\le m\) let \(\Gamma_a=\{z\in\mathbb Z^a:z\bmod p\in\mathbb F_p(1,x,\ldots,x^{a-1})\}\), of covolume \(p^{a-1}\). Each integer phase tape and all its length-\(a\) windows give vectors in this lattice of norm at most \(pr\). The initial windows of the \(J\) starts are distinct. If the windows span \(\mathbb R^a\), the successive minima \(\lambda_1,\ldots,\lambda_a\) in units of \(pr\) are at most one. The elementary doubling count gives \(J\le\prod_i 4/\lambda_i\). Independent vectors attaining the minima have determinant of magnitude at least \(p^{a-1}\), so \(J\le p(4r)^a\). The doubling count follows by refining the residue classes of points in the ball modulo \(2^j\Gamma_a\): at level \(j\) each class has at most \(2^{\#\{i:\lambda_i\le2^{1-j}\}}\) children, since normalized differences lie in the ball of that radius. Taking the product gives the claimed bound.

There is consequently a first deficient width \(\ell+1\), with \(1\le\ell\le A_0/\ln(1/(4r))=O_A(n/\ln n)<m/2\). Indeed at width one a nonzero start supplies rank one, whereas full rank at \(\lfloor m/2\rfloor\) would contradict \(A_0=O_A(n)\). At this first deficiency the integral window determinant supplies a primitive recurrence \(D\), a marked factor \(P\mid D\) with \(d\le\ell\), and
\[
               J\, M(D)^{m-2\ell+1}\le p(8r)^\ell .                    \tag{4a}
\]
Here one uses the determinant estimate itself, before its fixed-radius specialization. The hypotheses used for that estimate are \(2r<1\), a nonzero start, full rank at \(\ell\), deficient rank at \(\ell+1\), and \(m>2\ell\). For clarity, trim the first row relation to a recurrence of order \(s\le\ell\) on a central interval of length \(m-\ell+s\). In its integral solution lattice with the imposed congruences, select the \(k'\) successive minima at most two in units of \(pr\). The doubling count bounds \(J\) by the product of \(4/\lambda_i\) over these minima. Their shifts span a cyclic space of dimension \(w\in[k',s]\) with primitive characteristic polynomial \(D\). The recurrence reduces at \(x\) because each of these short nonzero vectors has norm \(<p\). Complete a basis of \(w\) shifted vectors, beginning with the \(k'\) unshifted ones, to \(\ell\) columns by original \(\ell\)-windows. Compare those first \(w\) columns with their shifts by \(b=m-2\ell+s-w+1\ge m-2\ell+1\) using the determinant of the pencil. Its coefficients are divisible by \(p^{\ell-1}\) since all columns lie on one modular line. Its primitive part has measure \(M(D)^b\), by the primitive resultant of \(D(T)\) and \(T^b-Y\). Hadamard on the unit circle pays \(2pr\lambda_i\) for each unshifted pencil column, \(4pr\) for other pencil columns and \(pr\) for the complementary windows. Multiplication by the doubling count and division by \(p^{\ell-1}\) yield (4a). [Full determinant proof, equations (2) and (3)](../../solved-conjectures/research/lehmer-mahler-measure/counting-nearly-lossless-affine-channels-at-a-fixed-transmission-level.md#bounding-the-count-and-the-measure-by-one-determinant)

The marked factor is nontorsion: if \(P=\Phi_s\) then \(s\le2\varphi(s)^2\le2n^2<\sqrt p\), contradicting the order of \(x\). Also \(P\ne T\). From (4a), \(H\le A+o_A(1)\), and
\[
 (m+1)H+\ell\big(\ln(1/(8r))-2H\big)\le A_0 .
\]
The coefficient of \(\ell\) is positive and equals \(\tfrac12\ln n-4\ln\ln n-O_A(1)\). Replacing \(\ell\) by \(d\) proves (2a). In particular any subsequence with bounded \(L/n\) and at least two counted eigenvalues has \(\liminf L/n\ge h_*\).

## The density of the solution lattice and the second half of the degree term

Use the same central interval and rational recurrence of order \(s\) as in (4a). Write \(\Lambda\) for its lattice of integer tapes satisfying the modular-line congruences and \(R_0=pr\) for the radius containing all \(J\) projected starts. All lattice determinants and orthogonal projections use the Euclidean norm on this central interval. Put
\[
 b_0=\min(\ell,\ln J),\qquad
 u=\frac{100(2+\ln(2\ell))R_0}{\sqrt{b_0}} .
\]
We have \(u<p\) for large \(n\), since \(J\ge2\) and \(r=O((\ln n)^4/\sqrt n)\). Among the primitive sublattices of \(\Lambda\), including the zero lattice, choose \(\Gamma\) minimizing \(\det\Gamma/u^{\operatorname{rank}\Gamma}\). A minimum exists since determinants of bounded size at each rank come from bounded exterior lattice vectors. Put \(k'=\operatorname{rank}\Gamma\). By minimality every sublattice of the orthogonal quotient \((\Lambda/\Gamma)/u\) has determinant at least one. Also for each rational subspace \(K\) of \(\operatorname{span}\Gamma\) of codimension \(h\),
\[
             \det(\operatorname{proj}_{K^\perp}\Gamma)
              =\frac{\det\Gamma}{\det(\Gamma\cap K)}\le u^h.            \tag{5}
\]
Duality of orthogonal quotients and primitive sublattices makes \((\Gamma/u)^*\) weakly stable as well. Here weak stability means all sublattice determinants are at least one.

Write \(\rho_t(L')=\sum_{z\in L'}e^{-\pi\|z\|^2/t^2}\). For a weakly stable rank-\(j\) lattice, the reverse Minkowski theorem gives \(\rho_{1/a_j}\le3/2\) at \(a_j=10(\ln j+2)\). By Poisson summation \(\rho_1\le(3/2)a_j^j\). The zero rank has mass one. If \(k'=0\), then \(\Lambda/u\) is weakly stable. Every one of the \(J\) starts contributes at least \(\exp(-\pi a_s^2R_0^2/u^2)\) at Gaussian scale \(u/a_s\). This would give \(J\le (3/2)\exp(\pi b_0/100)<J\) since \(J\ge2\). Thus \(k'\ge1\). The minimum also gives \(\det\Gamma\le u^{k'}<p^{k'}\). If every vector of \(\Gamma\) reduced to zero, all its integral exterior minors would be multiples of \(p^{k'}\), contradicting that determinant bound. Hence \(\Gamma\) contains a tape with nonzero modular scalar. [Regev and Stephens-Davidowitz, *A reverse Minkowski theorem*](https://annals.math.princeton.edu/2024/199-1/p01)

At scale \(u\) the ball is majorized by \(\exp(\pi R_0^2/u^2)\) times its Gaussian. Sum over fibers of the orthogonal quotient, using that a translated lattice has largest Gaussian mass at zero translation by Poisson. Poisson on \(\Gamma\), then weak stability on both factors, give
\[
 J\le e^{O(\ell)}\rho_u(\Gamma)\rho_u(\Lambda/\Gamma)
    \le \exp(O(\ell\ln\ln(3n)))\,\frac{u^{k'}}{\det\Gamma}.            \tag{6}
\]
This bound uses the determinant of the whole chosen sublattice. It allows the basis of that sublattice to have long vectors.

In the bilateral solution space let \(T\) denote the shift, \(V=\operatorname{span}_{\mathbb Q}\Gamma\), and \(V_j=\sum_{0\le i<j}T^i V\). The union is a cyclic invariant space of dimension \(w\le s\) for the same coordinate-functional reason as in (4a). All of it is spanned by shifts of indices at most \(w-1\). Use an integral basis of \(\Gamma\) for the first \(k'\) columns. For each further shift \(j\) adding \(h\) dimensions, put \(K=V\cap T^{-j}V_j\), and use integral lifts of a basis of the orthogonal quotient of \(\Gamma\) by \(\Gamma\cap K\). Apply the \(j\)-th shift to these chosen lifts. Complete the resulting \(w\) columns by \(\ell-w\) original \(\ell\)-windows, as before.

Compare the same two windows in the pencil, at separation \(b=m-2\ell+s-w+1\). For \(|Y|=1\), the map on the original central tape for shift \(j\) sends it to \(Y\) times its \(\ell\)-window at \(j\) minus its \(\ell\)-window at \(j+b\). Both windows lie inside the tape, so this complex-linear map has norm at most two. The first \(k'\)-column exterior norm is at most \(2^{k'}\det\Gamma\). At shift \(j\), project the output orthogonally off the preceding pencil columns. The projected map kills the complexification of \(K\) because all columns are images under the same map taking the initial \(\ell\)-window of \((Y-T^b)f\), and the earlier untransformed columns span \(V_j\). The new exterior norm after projection is therefore at most \(2^h u^h\) by (5), using the quotient covolume. The integral lifts are fixed independently of \(Y\). If the preceding columns are dependent the final determinant is zero. The complementary columns have norm at most \(R_0\).

In the original, unprojected determinant every coefficient is divisible by \(p^{\ell-1}\) exactly as in (4a). The primitive part again has measure \(M(D)^b\) for the characteristic recurrence \(D\) of this new space. It is marked at \(x\) because one tape has nonzero modular scalar. Multiplying the exterior bounds by (6) gives
\[
 J\, M(D)^{m-2\ell+1}
   \le p\,\exp(O(\ell\ln\ln(3n)))\,r^\ell b_0^{-w/2}.                 \tag{7}
\]
Indeed the factor \(u^{k'}/\det\Gamma\) in (6) cancels the first basis determinant and leaves \(u^w R_0^{\ell-w}\), with the logarithmic factors in \(u\) absorbed into the error.

Choose any marked irreducible factor of this \(D\). It has \(d\le w\), \(H=O_A(1)\) as in (4a), and the positive coefficient of \(\ell\) gives
\[
 nH+\tfrac d2(\ln n+\ln b_0)
      \le L+O_A(n/(\ln n)^4+d\ln\ln n).
\]
Here one retains \(\ell(\tfrac12\ln n-O_A(\ln\ln n))\) before replacing \(\ell\) by \(d\), so the error is charged to \(d\) only. We have \(b_0\ge\min(d,\ln J)\). When \(\ln b_0<0\) its contribution involving \(w\) is \(O(\ell)\), already absorbed. If \(\ln N\ge n/(\ln n)^a\), then \(\ln J\ge\ln N-O(\ln n)\). Hence \(d\ln(n/b_0)\ll_a d\ln\ln n+n/(\ln n)^4\). For \(b_0=\ell\) this uses \(d\ln(n/d)\ll d\ln\ln n+n/(\ln n)^4\), by splitting at \(d=n/(\ln n)^5\). This proves (2b), taking \(a=1\) eventually when \(N\ge p^\eta\) and \(n\le B\ln p\).

## The original binary subset sums

For any signed binary difference \(W\) on the original \(n\) sites, a nonzero integral resultant satisfies
\[
        \ln|\operatorname{Res}(P,W)|\le nH+d\ln\|W\|_1\le nH+d\ln n .
\]
This is the root product, with the leading coefficient included in \(M(P)\). By (2b) the right hand side is \(L+o_A(n)<\ln p\) whenever \(N\ge p^\eta\). A modular return would force \(p\) to divide the resultant. Thus \(W(x)=0\) exactly when \(P\mid W\); all length-\(n\) subset-sum equalities lift. At the ordinary binary width there are actual collisions since \(2^n>p\) for odd primes. Therefore \(P\) divides a nonzero signed polynomial with unit extreme coefficients after trimming, and its endpoints are units.

For every marked \(P\) one has
\[
                       \ln Y_n(p,x)\le nH+d\ln(Cn).                     \tag{8}
\]
Indeed conjugate values of the native sums fit in coordinate ranges of radii \(n\max(1,|\alpha_i|^{n-1})\). If \(a\) is the absolute leading coefficient of \(P\), distinct native values have differences of absolute norm at least \(a^{-(n-1)}\) by the integral resultant. Separate them by cells of real or complex diameter strictly less than \(a^{-(n-1)/d}\). Multiplying the cell counts gives (8) with an absolute \(C\), as complex pairs contribute two real coordinates. Reduction can only decrease the count.

There is also a direct finite-group proof of (2c) using the first rank deficiency and Parseval, with no Mahler estimate. If \(N=0\) or \(L\ge n\ln2\), the binary word count gives \(NY_n\le p\). If \(N=1\), this bound follows from \(Y_n\le p\). Otherwise \(J\ge2\), \(L<n\ln2\), and the common central interval in (4a) has length \(m'=m-\ell+s\). Its normalized tapes lie in the Euclidean ball of radius \(r\) in a real subspace of dimension \(s\le\ell=O(n/\ln n)\). Cover the ball by at most \((1+C r\sqrt n)^s\) balls of radius \(1/(16\sqrt n)\), by Euclidean volume comparison. In the most populated ball subtract one of the prime frequencies from all the others, retaining distinct differences. On the central interval the differences of their real tapes have Euclidean norm at most \(1/(8\sqrt n)\). Each resulting prime character therefore has phase of absolute value at most \(1/8\) on every binary subset sum of those sites, by Cauchy–Schwarz. Here the phase is computed by summing the actual lifted entries.

Write \(S\) for the distinct subset sums of the central sites in \(\mathbb F_p\). At each such difference frequency the Fourier sum of \(1_S\) has real part at least \(|S|/\sqrt2\). Orthogonality gives
\[
                  J\,|S|\ \le\ 2p(1+C r\sqrt n)^s .
\]
Restoring the \(n-m'=O(k+\ell)\) omitted binary sites costs at most \(2^{n-m'}\). Using (3), \(r\sqrt n=O((\ln n)^4)\), and \(\ell=O((L+\ln n)/\ln n)\) gives the more precise estimate
\[
 \ln Y_n\le L+O\!\left(\frac{n}{(\ln n)^4}+
                         (L+\ln n)\frac{\ln\ln n}{\ln n}+\ln n\right).
                                                                         \tag{8a}
\]
This proves (2c) with absolute constants.

For the full range of (2c), the window and rank arguments only require cycles long enough to partition. They impose no condition \(n=O(\ln p)\). For shorter nonzero cycles use the cyclic cover repeating their weights \(q=\lceil(2n+10)/\operatorname{ord}_p(x)\rceil\) times if the order is below \(2n+10\). Every original mode lifts isometrically by periodic repetition with normalization \(q^{-1/2}\). The cover has exactly \(q\) copies of each possible window start, so (3) holds with an additional factor \(q=O(n)\), costing only \(O(\ln n)\) in \(A_0\) and (8a). The stationary coordinate still contributes at most one. The tape projections to the common central interval remain distinct because multiplication by \(x\) is invertible. Thus (2c) applies even when the multiplier has small order.

## Attainment and binary growth

For a fixed nontorsion algebraic unit \(\alpha\), let \(H=\ln M(P)\) and let \(x\) be any reduction. On \(j\ge d\) consecutive powers the characters native to \(\mathbb Z[\alpha]\) whose phases have distance at most \(\delta\) to zero have Haar measure at least \(c_P\delta^d e^{-jH}\), for \(0<\delta<1/4\). Indeed the first \(d\) phases give torus coordinates in the power basis. In real lifts the recurrence has distinct conjugate roots \(\alpha_i\). Choose conjugate-symmetric expansion coefficients of magnitudes at most \(c'_P\delta\min(1,|\alpha_i|^{-j})\). The evaluations on the first \(j\) powers are all at most \(\delta\), and the real volume in the first \(d\) phases is at least the stated bound by the Vandermonde change of coordinates. Complex conjugate pairs contribute two real dimensions.

The \(p\) characters arising by reduction form a subgroup of this same torus. Average its intersection with translates of the native set of radius \(\delta/2\). Subtracting one point of a maximizing intersection shows that at least \(c_P p\delta^d e^{-jH}\) of these prime characters have all phases in the arc of radius \(\delta\). Take \(j=n+2\), \(\delta=n^{-2}\). Remove the zero character and greedily select starting positions separated so that their \(j\)-vertex paths have at least one unused intervening vertex. Each selection rules out at most \(2j+1\) starts. The first positive Dirichlet sine on each retained path has Rayleigh quotient at least \((1-O(n^{-4}))\cos(\pi/(n+3))>\cos(\pi/(n+1))\). There are no cross terms on the selected paths. Interlacing costs at most one dimension on deleting the physical state. In particular,
\[
 L_n(p,x)\le nH+O_P(\ln n)
 \quad\hbox{if}\quad \ln p-nH\gg_P \ln n
\]
whenever the implied margin is sufficiently large and the order exceeds \(2n+10\).

The nontorsion units with \(H<\ln2\) suffice to approximate \(h_*\), since every primitive polynomial with a nonunit leading or constant coefficient has \(M(P)\ge2\). Each fixed such unit has a reduction of order \(>\sqrt p\) on a positive proportion of primes in every sufficiently large dyad. This follows by splitting completely, excluding small orders by the product of the norms of \(\alpha^i-1\), and excluding the short divisor interval around \(\sqrt p\) in \(p-1\) by Ford's estimate. Thus every density-one set retains arbitrarily large such primes. [Details and divisor-interval reference](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#a-positive-proportion-at-orders-above-the-square-root)

For the deleted matrix, the vector which is one at every surviving state has Rayleigh quotient \(1-(1-D_x(0,0))/(p-1)\ge1-1/(p-1)\), by double stochasticity. Thus \(N_n\ge1\) at every mark for \(n=O(\ln p)\) and large \(p\). When \(N_n=1\), \(L=\ln p\). When \(N_n\ge2\), (2a) gives \(L/n\ge h_*-o(1)\) along any sequence where \(L/n\) is bounded. It follows that the limit inferior of the worst rate is at least \(\min(h_*,1/C)\) at every prescribed slope, without any exceptional primes. If \(Ch_*>1\), then \(N_n\ge2\) is impossible eventually, since it gives \(h_*\le L/n+o(1)\le1/C+o(1)\). The constant-vector bound supplies the reverse inequality for \(Ch_*\ge1\), including equality. For \(Ch_*<1\), the fixed-unit lower count gives the reverse inequality by taking \(H\downarrow h_*\) on the positive-density reductions of each unit. Finally \(h_*<\ln2\), for example by the golden ratio, so the saturation at \(1/C\) does not intervene at \(n=\lceil\log_2 p\rceil\). This proves (1). At the golden ratio \(\phi\), native binary sums have Fibonacci cardinality \(\exp(n\ln\phi+O(1))\). At the binary width these native equalities and inequalities persist at every sufficiently large reduction since nonzero signed differences have absolute norm \(O(\phi^n)<p\). The fixed-unit lower edge count gives \(N_n\ge p e^{-n\ln\phi}n^{-O(1)}\) on its high-order reductions, proving the claimed sharpness of the product on the scale \(\ln p\). [Fibonacci count and norm argument](../../solved-conjectures/research/lehmer-mahler-measure/counting-eigenvalues-at-the-edge-of-the-binary-affine-walk.md#a-pair-that-the-directed-spectrum-cannot-distinguish)

An unconditional lower bound applies at all primes up to \(n\le B\ln p\). On the windows of (3) the total deficit is \(O(n/k^2)=o(1)\), so the product of their weights is at least \(1-O(n/k^2)\). The average of that product over the whole field is the binary collision probability, at most the largest atom for the binary sum on \(m=n-O(k)\) sites. The all-prime lifting estimate and (3) therefore give, uniformly at the specified orders,
\[
        L_n(p,x)\gg_B n\left(\frac{\ln\ln n}{\ln n}\right)^3.
\]
This also absorbs the additive \(n/(\ln n)^4\) in (2a) and (2b) into \(o(L)\). The degree error is likewise \(o(L)\). Thus in the range of (2b) one has \(nH+d\ln n\le(1+o(1))L\). The factor multiplying \(n\) in the unconditional lower estimate still permits \(L/n\to0\). The edge rate in (1) pertains to the self-adjoint part. The complex resonances of the directed punctured walk have a separate counting problem. [All-prime binary atom bound, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-geometric-binary-fibers-at-every-prime.md)


## Consequence for the directed resonances

At \(n=\lceil\log_2 p\rceil\), an observed high multiplicity of the self-adjoint edge forces a lower count in a moving annulus of the directed \(K_x\). On each dyad \(X<p\le2X\), prescribe any \(\omega(X)>0\) tending to zero, and retain marks with \(L/n\le\omega(X)\). Outside \(O(X/(\ln X)^3)\) primes per dyad, put \(r=\sqrt{L/n}\). Along any such sequence,
\[
 \#\{\lambda(K_x)\ne\rho(K_x):r\le |1-\lambda|<2r\}
      =(1+o(1))\frac{r\ln p}{\pi H}
      \ \ge\ (1-o(1))\frac{\ln p}{\pi r}.                              \tag{9}
\]
Eigenvalues here have algebraic multiplicity. Indeed (2b) and the unconditional lower estimate yield \(H\le(1+o(1))L/n=o(r)\) and \(d\le(1+o(1))L/\ln n\). The latter fits in a prescribed degree cap \(D=o(\ln X/\ln\ln X)\), for example \(D=\lceil 4\omega(X)\ln X/\ln\ln X\rceil+1\) eventually. The polynomial is a monic unit after normalization. The disk-count sieve accepts the entire small-measure catalogue with this degree cap, since its size is at most \(\exp(O(D\ln(2+D)))\). At radii \(r\) and \(2r\) the non-Perron disk counts are therefore \((1+o(1))r\ln p/(\pi H)\) and \((2+o(1))r\ln p/(\pi H)\). Their difference gives (9). [Disk-count theorem](how-the-near-one-resonance-count-recovers-the-marked-mahler-measure.md#one-exceptional-set-for-the-physical-observation-scales) · [Extension of its catalogue to all small-measure units](what-one-slow-doubling-determines-about-all-binary-collisions.md#a-count-in-a-non-perron-annulus-from-the-observed-gain)

In particular (1) and (9) relate an observable at one real spectral threshold to the complex resonances of the original punctured walk. If \(h_*=0\), primes and high-order marks with \(L/n\to0\) can be selected to satisfy (9) on any given density-one set. To handle the order of the quantifiers, take fixed units \(P_i\) with \(H_i\to0\), then choose the prime at step \(i\) among its positive-density high-order reductions, as far out as desired. The fixed-unit lower count gives \(L/n\le 2H_i\) there. The disk-count theorem also holds for that single fixed unit on a density-one set at that step, so both disks can be counted directly with \(H_i\) once \(H_i=o(\sqrt{L/n})\). For this last inequality the all-prime inverse (2b) gives a possibly different marked factor \(P'\) with \(n\ln M(P')+d'\ln n\le (1+o(1))L\). For sufficiently large reductions of the fixed \(P_i\), it is the same factor: the integral resultant against \(P_i\) otherwise is nonzero, divisible by \(p\), and bounded by the product over differences of conjugate roots. Its log is at most \(d_i d'\ln2+d'H_i+d_i\ln M(P')=o_{P_i}(\ln p)\), since \(d'=O(n/\ln n)\). The fixed-unit lower count gives \(L/n\le H_i+O_{P_i}(\ln n/n)\), and (2b) gives \(H_i\le(1+o(1))L/n\). Choosing primes sufficiently far out at each step gives \(L/(nH_i)\to1\) on the diagonal. Consequently \(r\) also gives the exact normalized annular limit \(r\,\#\{\lambda\ne\rho:r\le|1-\lambda|<2r\}/\ln p\to1/\pi\). The uniform upper count in this annulus that would force \(h_*>0\) remains open.
