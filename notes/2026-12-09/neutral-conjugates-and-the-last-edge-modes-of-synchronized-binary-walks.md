# Neutral conjugates and the last edge modes of synchronized binary walks

Let \(P\) be the minimal polynomial of a fixed nontorsion algebraic unit, \(H=\ln M(P)>0\), and \(u\) the number of conjugates of modulus one, counting both in a complex pair. For a sufficiently large prime \(p\) and any root \(x\) of \(P\bmod p\), consider the difference walk \(D_x f(v)=\mathbb E f(xv+B-B')\), with two independent fair bits. Let \(K_x\) delete the physical state zero. Write \(N_n^\circ\) for the number of eigenvalues of \((D_x+D_x^*)/2\) on mean-zero functions at least \(\cos(\pi/(n+1))\), with multiplicity. Put
\[
                         A=p e^{-nH} n^{-3u/2}.
\]
There are constants \(c_P,C_P>0\) such that for all sufficiently large \(n,p\),
\[
 N_n^\circ\le C_P A,\qquad N_n^\circ\ge c_P A\quad\text{if }A\ge C_P.   \tag{1}
\]
In particular the mean-zero band is empty if \(A<1/C_P\). The physically punctured Hermitian matrix has between \(N_n^\circ\) and \(1+N_n^\circ\) eigenvalues in the band and at least one for \(n=O(\ln p)\). The largest integer \(n\) at which it has at least two is therefore
\[
      \frac{\ln p-\tfrac32 u\ln\ln p}{H}+O_P(1).                       \tag{2}
\]
Every sufficiently large prime admitting the given reduction is included. For a degree-\(d\) Salem number \(u=d-2\). Previous estimates for the symmetric fair walk at a fixed unit gave the leading scale and left an \(O_P(\ln n)\) error in the log count. The per-coordinate width \(n^{-3/2}\) in (1) comes from the energy of a Dirichlet sine wave close to its critical length. [Earlier fixed-unit edge estimate](../../solved-conjectures/research/lehmer-mahler-measure/counting-eigenvalues-at-the-edge-of-the-binary-affine-walk.md#counting-long-arcs-at-a-fixed-algebraic-multiplier) · [All-prime extremal law for the difference walk](the-sharp-worst-edge-count-at-the-binary-width.md)

## One common binary word evaluated at several residues

Fix distinct monic irreducible nontorsion unit polynomials \(P_g\), with logarithmic measures \(H_g\), degrees \(d_g\), and counts \(u_g\) on the unit circle. At a prime choose \(r_g\ge1\) distinct roots \(y_i\) of each \(P_g\bmod p\); the \(r_g\) are fixed. Exclude the finitely many primes dividing the discriminants and pairwise resultants. Write \(r=\sum_g r_g\). On \(\mathbb F_p^r\), use the update
\[
       v_i\longmapsto y_i v_i+B-B'\qquad(1\le i\le r)
\]
with the **same** two bits in all coordinates. Its return at time \(n\) from zero is the probability that two original binary words agree at every chosen residue. For its self-adjoint part, let \(N_n^{\rm all}\) be the count at the threshold in (1) on the invariant space of additive Fourier characters having all \(r\) coordinates nonzero. With
\[
                      A_g=p^{r_g}e^{-nH_g}n^{-3u_g/2},
\]
there are positive constants \(c,C\) depending only on the fixed data, with
\[
 \begin{split}
 N_n^{\rm all}&\le C\prod_g A_g,\\
 N_n^{\rm all}&=0\quad\text{if any }A_g<c,\\
 N_n^{\rm all}&\ge c\prod_g A_g\quad\text{if every }A_g>C.             \tag{3}
 \end{split}
\]
The one-coordinate instance of (3) is (1). Formula (3) also applies to any specified nonempty Fourier support by dropping the absent coordinates and reducing the corresponding \(r_g\). The full unpunctured spectrum is the direct sum of these sectors and the stationary coordinate. Physical deletion does not generally preserve an individual sector.

For example evaluate at \(x,x^2,\ldots,x^t\) coming from one fixed unit \(\alpha\). The minimal polynomials of the positive powers are distinct because their absolute logarithmic Weil heights are distinct. If the powers have full field degree, then \(H_j=jH\) and \(u_j=u\). As long as every factor is above its threshold, (3) gives
\[
 N_n^{\rm all}\asymp_{\alpha,t}
       p^t \exp[-nH t(t+1)/2]\,n^{-3ut/2}.                              \tag{4}
\]
This measures the triangular product on the original \(n\) time steps. The observations are \(t\) residues of the same word. They are not \(t\) independent choices at each step. If different observations are distinct conjugates with the same minimal polynomial, (3) instead charges that polynomial's measure and neutral count just once.

The real root \(\theta>1\) of \(T^3-T-1\) illustrates the individual thresholds. Its other two conjugates have modulus below one, and its nonzero powers have degree three by the tower law and the fact that they are irrational units. At \(n=\lceil\log_2p\rceil\), the \(x,x^2\) sector has order \(p^2e^{-3n\ln\theta}\) at every sufficiently large reduction. For \(x,x^2,x^3\), the sector with all three coordinates nonzero is eventually empty since \(\theta^3>2\). The product \(p^3e^{-6n\ln\theta}\) alone would still grow because \(\theta^2<2\).

## Counting phase windows at a fixed source

In Fourier coordinates the multiplier is the shift \(h_i\mapsto y_i h_i\) with weight \(w=\cos^2(\pi s)\), where the phase \(s=\sum_i h_i/p\bmod 1\). Along an orbit its successive phases are \(\sum_i h_i y_i^j/p\) modulo one. Use the centered real lifts. Choose a fixed \(\delta>0\) so small that \(\delta\|\prod_g P_g\|_1<1/2\), and call a bond good if its lifted phase has magnitude \(<\delta\). On a string of \(e\) good bonds the real lifts satisfy the recurrence \(\prod_g P_g\) on every complete stencil: each residual is integral and has magnitude below one. For \(e\ge\sum d_g\), write the real tape uniquely as
\[
                            s_j=\sum_\lambda c_\lambda\lambda^j
                        \qquad(0\le j<e),                               \tag{5}
\]
where \(\lambda\) runs over all the complex roots of the fixed product, with conjugate-symmetric coefficients. The first and last full Vandermonde blocks give
\[
                |c_\lambda|\ll \min(1,|\lambda|^{-(e-1)}).
\]
In particular stable and expanding contributions are exponentially small at distances \(\gg n\) from the respective endpoints. No whole cycle in the full-support sector is good. Otherwise all periodic lifted entries satisfy (5) bilaterally and vanish because the product has no root of unity. The distinct \(y_i\) and the modular Vandermonde matrix would force \(h_i=0\) for every \(i\).

The following packing fact will be used with different neutral radii. For a single group of \(s\ge1\) distinct roots of a fixed \(P\), consider tapes whose real coefficients at the \(d\) conjugates are bounded by
\[
         K\min(1,|\lambda|^{-(e-1)})\quad(|\lambda|\ne1),
              \qquad K b\quad(|\lambda|=1),\qquad 0<b\le 1,              \tag{6}
\]
where \(K\) is fixed. Assume the first \(d\) real entries are integral multiples of \(1/p\) and reduce after multiplication by \(p\) to \(\sum_i h_i(1,y_i,\ldots,y_i^{d-1})\). The number of nonzero residue vectors represented by these tapes is
\[
                         O_{P,K}\!\left(p^{s}e^{-eH}b^u\right).          \tag{7}
\]
If a nonzero vector is present the quantity on the right, without its implied constant, is bounded below by a positive fixed constant.

Indeed let \(v\) be the vector of the first \(d\) entries and \(T\) the integral companion map shifting them by one site. For \(v\ne0\), the determinant of \(v,Tv,\ldots,T^{d-1}v\) is nonzero by irreducibility over \(\mathbb Q\). Its absolute value is at least \(p^{-s}\), since the matrix of the multiplied columns has rank at most \(s\) modulo \(p\), giving divisibility of its determinant by \(p^{d-s}\). Diagonalization makes this determinant a fixed nonzero constant times \(\prod_\lambda c_\lambda\). The same statement applies to differences of representative tapes at distinct residues. Rescaling (6) to a bounded box therefore separates the points in supremum norm by \(\gg(p^{s}e^{-eH}b^u)^{-1/d}\), using \(d\) real coordinates including two for each complex pair. Comparison to the zero tape and elementary packing prove (7).

For the simultaneous tape (5), choose for each group an integer polynomial that vanishes on all the other groups and is the same nonzero integer on its own group. These polynomials exist by rational polynomial interpolation modulo the pairwise coprime \(P_g\), followed by clearing denominators. Applying one to the shift in (5) gives a real tape whose first \(d_g\) entries satisfy the congruence in (7), with all group frequencies multiplied by the same fixed nonzero integer. Only a bounded number of end sites are used for the filter. Thus (7) bounds the choices of each individual group for a joint tape of any sufficiently large length \(e\), even if only the total tape has been observed. For upper bounds on the whole vector the group counts multiply.

## What the Dirichlet energy forces inside a run

Write \(E_n=1-\cos(\pi/(n+1))\). Cut the Fourier cycles at bad bonds, retaining an endpoint penalty \(\kappa/2\) at each cut, where \(\kappa=\sin^2(\pi\delta)>0\). This gives a block-diagonal lower bound for the form of \(I-(D+D^*)/2\). Every internal bond has weight at least \(1-\kappa\). On a contributing path of \(e\) good edges with first eigenvalue \(\le E_n\), take a nonnegative normalized ground state \(f\). Absolute values can only decrease the form on a path. The internal energy is exactly
\[
 \tfrac12\sum_i(f_i-f_{i+1})^2+\sum_i(1-w_i)f_i f_{i+1}.
\]
Extend the endpoints linearly to zero over \(R=\lceil1/\kappa\rceil\) edges on each side to get \(G\). The endpoint penalties pay for this extension. Its Dirichlet kinetic energy is at least \((1-\cos(\pi/(e+2R)))\|G\|_2^2\), with \(\|G\|_2^2\ge1\). Consequently \(e\ge n+1-2R\).

Suppose \(e\le2n\). A vertex of maximum \(f\) has value at least \(1/\sqrt{e+1}\). Since \(\sum|\Delta G|^2\le 2E_n\ll n^{-2}\), Cauchy–Schwarz from either Dirichlet zero puts that vertex at distance \(\gg n\) from both ends of the extended path. The ramps have fixed length. Thus an internal interval of \(\gg n\) sites stays at distance \(\gg n\) from both ends and has \(f_i,f_{i+1}\gg n^{-1/2}\). On it all the nonneutral contributions in (5) are \(O(e^{-c_0n})\). If \(B^2=\sum_{|\lambda|=1}|c_\lambda|^2\), a fixed-size block of consecutive neutral evaluations has sum of squares \(\gg B^2\) by Vandermonde, uniformly in the starting index because multiplication by a unit-modulus phase preserves the coefficient norm. Summing disjoint blocks, using \(\sin^2(\pi s_i)\ge4s_i^2\) and keeping the full kinetic term, gives
\[
 E_n\ \ge\ 1-\cos(\pi/(e+2R))+c_1B^2-O(e^{-c_2 n}).
\]
When there are no neutral roots put \(B=0\). The mean value theorem now gives
\[
                    B^2\ll \frac{e-n+2R+1}{n^3}.                        \tag{8}
\]
The energy left after paying for a length-\(n\) Dirichlet wave thus controls every neutral coefficient.

For each possible run length \(n+1-2R\le e\le2n\), count runs by their first frequency vector. Apply (7) to each group with \(b\) a constant times \(\sqrt{e-n+2R+1}\,n^{-3/2}\). The number of eigenvalues below the energy threshold in one block is \(O(1+e/n)\). For this upper multiplicity bound use the linear complex form comparison with \(1-\kappa\) times the Neumann kinetic energy on the path, whose eigenvalues are \(1-\cos(j\pi/(e+1))\). For \(e>2n\), (7) with \(b=1\) gives the counting bound without using (8). Summing over \(e\) proves the upper product in (3), because \(\sum_{j\ge0}(1+j)^{\sum u_g/2}e^{-j\sum H_g}\) is finite and the tail \(e>2n\) is exponentially smaller. For each group separately, (7) and existence of the run also give \(A_g\gg1\), by bounding \((1+j)^{u_g/2}e^{-jH_g}\) on the short runs and \(n^{3u_g/2}e^{-nH_g}\) on the long ones. This proves the individual vanishing test.

## Enough disjoint near-critical sine waves

For one group, the \(p^{r_g}\) prime frequency vectors form a subgroup of the character torus of \(\mathbb Z[\alpha_g]\) by evaluation at its selected roots. Distinct vectors give distinct characters by the first \(r_g\) phases and the modular Vandermonde determinant. Write \(m=n+4\). On the first \(m\) sites take a real coefficient box as in (6), with a small fixed constant in place of \(K\), and \(b=n^{-3/2}\). Its image in the torus has Haar volume comparable to \(e^{-mH_g}n^{-3u_g/2}\). In fact the first \(d_g\) real entries give torus coordinates in the power basis, and their Vandermonde change of variables has fixed nonzero determinant. Choose the box small enough that it injects and every phase has magnitude \(<\delta/(2r)\).

A translate of a half-size box contains at least its Haar volume times \(p^{r_g}\) group points. Subtracting one of them produces at least \(c_g A_g\) group points admitting the designated small lifts. Points with a zero coordinate contribute \(O(1+A_g/p)\) by (7) on each smaller nonempty coordinate support, plus the zero vector. Thus for sufficiently large \(A_g,p\) there are \(\gg A_g\) choices with full group support. Independent choices across the groups give a set \(\mathcal B\) of \(\gg\prod A_g\) starts of \(m\) jointly good bonds.

On such a start use the positive normalized Dirichlet sine on \(m\) consecutive vertices, extended by zero elsewhere. Its Rayleigh quotient for the self-adjoint walk is at least
\[
                      \cos(\pi/(m+1))-C c^2 n^{-3},
\]
where \(c\) is the radius multiplier of the boxes. Indeed near either end the product of adjacent sine values is at most \(C\min((i+1)^2,(m-i)^2)/m^3\). The stable and expanding contributions to the phase decay geometrically from their corresponding ends, and summing their squared size against those weights costs \(O(c^2/n^3)\). The neutral contributions have pointwise squared size \(O(c^2/n^3)\), with adjacent sine products summing to at most one. Taking \(c\) sufficiently small makes this Rayleigh quotient exceed \(\cos(\pi/(n+1))\). No start can cover a whole orbit because the aggregate cycle cannot be entirely good.

There is no multiplicity loss of order \(n\) in selecting separated sine waves. Join two starts of \(\mathcal B\) if their sine paths overlap or are adjacent. For a positive shift \(1\le j\le m-\max_g d_g\) producing two starts on the same cycle, the real lifts of each individual group coincide on the overlap after shifting: their difference is integral and their moduli are \(<1/4\). There are enough consecutive sites to identify the entire real sequence for that group. The combined \(m+j\) window therefore has expanding radii at most \(C|\lambda|^{-(m+j-1)}\), the same stable bounds and the same neutral radius \(c n^{-3/2}\). By (7) the number of such pairs, at this shift, is
\[
                  O\!\left(e^{-j\sum H_g}\prod_g A_g\right).
\]
At the remaining \(O(1)\) shifts through \(m\) use \(|\mathcal B|\). This covers negative shifts by symmetry, including possible overlaps around short cycles. The graph has \(O(|\mathcal B|)\) edges, so it has an independent set of size \(\gg|\mathcal B|\) by the elementary average-degree bound. The separated test vectors have no cross terms, proving the lower bound by min–max.

For a single coordinate, interlacing after deletion of the state zero gives the asserted bounds for the physical matrix. The vector which is constant on all surviving states gives a Rayleigh quotient at least \(1-1/(p-1)\). Choosing \(n\) within a bounded distance on either side of \((\ln p-\tfrac32u\ln\ln p)/H\) makes \(A\) respectively larger than any required fixed constant or smaller than its reciprocal. Monotonicity of the threshold proves (2).

These estimates apply to fixed algebraic data. They identify exactly how the unit-circle conjugates affect the last edge modes. They provide no uniform lower bound on \(H\) as the unit varies.
