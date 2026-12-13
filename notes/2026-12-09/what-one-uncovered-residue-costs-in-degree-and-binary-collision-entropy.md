# What one uncovered residue costs in degree and binary collision entropy

Let \(Q=\ln p\) at an odd prime and let \(S_J(y)\) be the binary subset sums on \(1,y,\ldots,y^{J-1}\) in \(\mathbb F_p\). Thus \(K S_J(y)\) uses integer digits from zero through \(K\). Put
\[
 \Psi(x)=\frac{[\ln(e+x)]^{3/2}}{\sqrt{\ln(e+\ln(e+x))}}.
\]
For \(C\ge10,\ w\ge4,\ J=\lceil CQ\rceil,\ K\ge6e^w\sqrt{\ln(2J)}\), let \(Z\) count all \(y\ne0\) for which \(\varphi(\operatorname{ord}_p y)>Q/w\) and \(K S_J(y)\ne\mathbb F_p\). With absolute constants, at every sufficiently large prime,
\[
             \ln(1+Z)\ll 1+\frac{Q}{C[w+\Psi(Cw)]}.                    \tag{1}
\]
The parameters may vary with \(p\). In particular this bounds all multipliers of order above \(\sqrt p\) that miss a prescribed residue, including \(1/2\). At the natural alphabet \(K=\lceil A\sqrt{\ln(2J)}\rceil\) with a sufficiently large absolute \(A\), the exponent of \(p\) at fixed large \(C\) is \(O(\sqrt{\ln\ln C}/[C(\ln C)^{3/2}])\). The factor \(\Psi(Cw)\) comes from fair binary entropy at the recovered algebraic unit. Counting just the degrees allowed by the finite inverse would give \(O(1/(Cw))\).

## The integral lattice at the missing residue

Write \(b=\lfloor Q/w\rfloor\) and let \(J\ge4b+6\) for the following finite statements. The finite inverse under this same digit condition gives a stationary lattice of integral multiples of one primitive polynomial. More precisely there are integers \(1\le c\le b\), \(\ell\ge J-2c-1\), and a trimmed polynomial \(D\in\mathbb Z[T]\) of degree \(1\le e\le c\) such that \(D(y)=0\bmod p\). In the first \(N=\ell+e\) coefficient positions the lattice \(D\mathbb Z[T]_{<\ell}\) has covolume at most \(p e^{-wc}\) in its own span, and \(N\le J\). Indeed at the stationary transition the integral multiples fill exactly the corresponding rational subspace. Removing an initial power of \(T\) and unused end coordinates is isometric. The same inverse gives \(\ell\ln M(D)+wc\le Q\). Whenever \(Q/(J-2b-1)<\ln 2\), both endpoints are units and we choose \(D\) monic. Every marked irreducible factor \(P\mid D\) is a unit polynomial. If \(\varphi(\operatorname{ord}_p y)>b\), such a factor is nontorsion. [Stationary integral lattice and its covolume](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-share-a-larger-digit-partition-at-one-prime.md#the-common-lattice-at-a-stationary-codimension) · [Cube inverse at the square-root-logarithmic cap](the-digit-alphabet-needed-to-cover-every-multiplier-above-an-order-cutoff.md#a-cube-covering-bound-in-the-finite-inverse)

In the integral power basis of \(\mathbb Z[T]/D\), let \(B_u\) have as columns the first \(u\) powers, let \(G_u=B_u B_u^{\mathsf T}\), and write \(A\) for multiplication by \(T\). At \(u=N\), the map \(B_N:\mathbb Z^N\to\mathbb Z^e\) is surjective with exactly the preceding lattice as kernel. Its kernel covolume is therefore \(\sqrt{\det G_N}\). To see the normalization, extend an integral kernel basis by lifts of the coordinate basis of \(\mathbb Z^e\). The full basis has determinant of modulus one. The projection of the lifts off the kernel has volume \(1/\sqrt{\det G_N}\), by the Jacobian of \(B_N\) on that orthogonal complement. Consequently
\[
                   \tfrac12\ln\det G_N+wc\le Q.                        \tag{2}
\]

Write \(E_u(P)\) for minus the logarithm of the fair binary collision probability at a root of \(P\), and similarly \(E_u(y)\) at the prime mark. For \(e\le u\le N\) put \(\kappa=\tfrac12\ln(2\pi\mathrm e/3)<1\). Then
\[
 \begin{split}
  E_u(y)&\le E_u(P)\le\tfrac12\ln\det G_u+\kappa e,\\
  (N-u)\ln M(D)+E_u(P)+(w-\kappa-\tfrac12\ln 2)c&\le Q.               \tag{3}
 \end{split}
\]
For the first inequality, the modular endpoint is a function of the native value modulo \(P\), which in turn is a function of the native value modulo \(D\). The Shannon entropy of the latter dominates its collision entropy. Add independent uniform noise on the unit cube to its integer coordinate vector. This converts its Shannon entropy exactly into differential entropy. Since \(G_u\ge I\), the smoothed covariance \(G_u/4+I/12\) is bounded by \(G_u/3\). The Gaussian entropy bound proves the first line. [Entropy of a binary endpoint in the integral power basis](../../solved-conjectures/research/lehmer-mahler-measure/how-soon-even-and-odd-binary-powers-have-a-crossing-collision.md)

For the second line, the two windows of \(u\) columns starting at 0 and \(N-u\) count each physical column at most twice. Hence \(2G_N\ge G_u+A^{N-u}G_u(A^{\mathsf T})^{N-u}\). The latter determinant is at least \(\det G_u\prod_{D(z)=0}(1+|z|^{2(N-u)})\). Indeed conjugate the Gram sum by \(G_u^{-1/2}\) and use complex Schur triangularization on the matrix similar to \(A^{N-u}\). In the identity for \(\det(I+B B^*)\) as the sum of the squared moduli of all square minors, the principal minors alone give the product over eigenvalues. This applies to repeated roots and costs \(e\ln2/2\) in the log covolume for overlapping windows. With \(2u\le N\) the windows are disjoint and this cost is zero. Equations (2) and the first part of (3) finish the proof. [Two-block determinant inequality](counting-almost-unchanged-binary-collisions-without-an-order-cutoff.md#a-joint-constraint-from-two-consecutive-blocks)

At \(J=\lceil CQ\rceil,\ C\ge10\), the monicity condition holds, \(N\ge CQ-2Q/w-1\), and \(d=\deg P\le c\le Q/w\). The bound \(\ln M(P)\le2/C\) follows already from the original inverse. Take \(u=\lfloor N/2\rfloor\). The common-precision estimate gives \(E_u(P)\gg d\Psi(Cw)\) because \(u/d\gg Cw\). For bounded \(Cw\) use the first \(d\) independent powers. Equation (3) yields the simultaneous degree bound
\[
                  d\ll Q/[w+\Psi(Cw)].
\]
At every occupied degree \(d\) the Dubickas–Konyagin estimate at \(T=\exp(2/C)<2\) bounds the polynomial count by \(\exp[O(d/C+\sqrt d)]\), with uniform constants. Dobrowolski gives \(\sqrt d\ll d\ln M(P)\ll d/C\) at every occupied degree, including bounded degrees by finiteness. Applying this at the largest occupied degree absorbs also the factors for the number of degrees and the number of possible field roots per label. This proves (1). In particular, for every small fixed \(\delta>0\), outside at most \(p^\delta\) of the eligible marks the entire field is covered by \(C_\delta Q\) columns with \(C_\delta\ll\delta^{-1}/\Psi(1/\delta)\) at this cap. [Fair binary lower bound at every algebraic unit, equation (1)](fair-binary-growth-from-several-prime-directions-at-common-precision.md) · [Degree-wise catalogue with uniform constants](dissociated-original-sites-from-several-prime-directions.md#counting-small-rank-multipliers-at-a-prime-and-across-a-dyad) · [Dubickas and Konyagin, equation (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa8643.pdf#page=4)

## The additional covering time after a measured fair collision

Consider a width \(k\) with \(2Q\le k\le Q^B\) for a fixed \(B>1\), and put \(g=Q-E_k(y)=\ln(p c_k(y))\), where \(c_k(y)\) is the actual collision probability at the prime. For \(\varphi(\operatorname{ord}_p y)>Q/4\), an alphabet \(K=\lceil A_B\sqrt{\ln(2Q)}\rceil\) covers the whole field within
\[
     k+O\!\left[(1+g)
       \left(\frac{\ln(3+g)}{\ln\ln(10+g)}\right)^{\!3}\right]          \tag{4}
\]
columns. The implied constant is absolute. In particular if \(p c_k(y)\le Q^a\) for a fixed \(a>0\), only \(O_a(\ln Q\,(\ln\ln Q/\ln\ln\ln Q)^3)\) additional columns suffice. A uniform positive lower bound for the log measures of nontorsion units would reduce the extra width in (4) to \(O(1+g)\).

To see this take the candidate width \(J\) to be the ceiling of the right side of (4) with a sufficiently large absolute coefficient. Then \(J\le Q^{B+1}\) eventually, so the digit inverse applies at \(w=4\) with this \(A_B\). Its monicity criterion holds since \(k\ge2Q\). If some residue is missing, put \(u_0=\min(k,N)\), which is at least \(e\). Splitting a fair word shows \(E_{u_0}(y)\ge E_k(y)-(k-N)_+\ln2\), since in the extra columns the two tapes may be identical. The bound \(N\ge J-2c-1\) and \(J\ge k\) give \((k-N)_+\le 2c+1\). Using (2) and covariance monotonicity now yields
\[
                    (4-\kappa-2\ln2)c\le g+\ln2.
\]
In particular \(d\le c\ll1+g\), and the chosen \(J\) ensures \(N\ge k\). By (3), \((N-k)\ln M(P)\le g\). Dobrowolski's degree bound gives \(1/\ln M(P)\ll[\ln(3+g)/\ln\ln(10+g)]^3\), including bounded degrees. Thus \(J-k\le2c+1+g/\ln M(P)\), contrary to the chosen coefficient. This proves (4). The observed gap \(g\) always lies in \([0,Q]\). [Dobrowolski's height bound](https://doi.org/10.4064/aa-34-4-391-401)

## A Shannon observation on any prefix, including one Hamming layer

There is also a version with an arbitrary distribution on the observed tape. Fix an integer \(b_0\ge1\), a real \(\sigma>0\) and \(B>1\). Let a random vector \(X=(X_i)_{i<k}\) take values in \(\{0,\ldots,b_0\}^k\), with \(\operatorname{Cov}(X)\le\sigma^2 I\). Allow any \(0\le k\le Q^B\). Write \(\mathcal H_k(y)\) for the true Shannon entropy of \(\sum_{i<k}X_i y^i\), using natural logarithms, and put \(g=Q-\mathcal H_k(y)\). Take a fixed \(w\ge4\) such that
\[
 w\ \ge\ 4+4\ln(b_0+1)+
                  \max\{0,\tfrac12\ln(2\pi\mathrm e(\sigma^2+1/12))\}.
\]
At every \(y\) with \(\varphi(\operatorname{ord}_p y)>Q/w\), the original positive words with integer digit cap \(\lceil A_{B,w}\sqrt{\ln(2Q)}\rceil\) cover the prime field by
\[
             k+O_{b_0,\sigma,w}\!\left[(1+g)
                \left(\frac{\ln(3+g)}{\ln\ln(10+g)}\right)^3\right]     \tag{5}
\]
positions. Under a positive Mahler gap the cost after \(k\) is \(O_{b_0,\sigma,w}(1+g)\), with an additional dependence on the gap. Independent bounded digits satisfy the covariance condition with \(\sigma=b_0/2\). Uniform sampling on an exact Hamming layer of a binary word also qualifies, with \(\sigma=1\): for \(k\ge2\) and weight fraction \(t\), the covariance is \(t(1-t)k/(k-1)\) times the orthogonal projection off the constant direction. Thus one layer's endpoint Shannon entropy can certify the covering time. Taking independent fair bits in (5) also extends (4) to every prefix, since their Shannon deficit is at most their collision deficit.

For the argument we need the determinant estimate even when the primitive stationary \(D\) is nonmonic or has nonunit constant coefficient. Set \(a=|\operatorname{lc}(D)|\). Work in the fixed rational power basis of \(\mathbb Q[T]/(D)\), with \(L_v\) the lattice spanned by the first \(v\) powers for \(v\ge e=\deg D\). Then \([L_{v+1}:L_v]=a\): the quotient is generated by \(T^v\), and the annihilating integers are the leading coefficients of degree-\(v\) integral multiples of \(D\), together with zero. Their ideal is \(a\mathbb Z\) by primitivity and Gauss's lemma. Hence \(\operatorname{covol}(L_v)=a^{-(v-e)}\). Put
\[
      V_v=\sqrt{\det G_v}/\operatorname{covol}(L_v),\qquad
      \kappa_\sigma=\tfrac12\ln(2\pi\mathrm e(\sigma^2+1/12)).
\]
The kernel calculation in (2), using a basis of \(L_N\) as target, gives \(\ln V_N+wc\le Q\). The two-window Schur estimate gives
\[
     \ln V_N\ \ge\ \ln V_v+(N-v)\ln M(D)-\tfrac e2\ln2 .             \tag{6}
\]
Indeed the change of the two lattice covolumes supplies the term \((N-v)\ln a\), including when \(D\) has repeated factors.

The Shannon entropy of the native remainder of a \(v\)-site tape with the stipulated covariance is at most \(\ln V_v+\kappa_\sigma e\). To prove this, add uniform independent noise on a fundamental parallelepiped formed by any \(e\) linearly independent physical columns. They span a sublattice of index \(I\) in \(L_v\). Almost every resulting point has at most \(I\) possible lattice origins: each of the \(I\) cosets of that sublattice contributes at most one. The noise thus changes differential entropy relative to the discrete input entropy by at least \(\ln(I\operatorname{covol}(L_v))-\ln I\). Its covariance is bounded by \(G_v/12\), and the tape remainder has covariance bounded by \(\sigma^2 G_v\). The Gaussian entropy bound proves the assertion. Projection onto the prime endpoint can only decrease the entropy. More precisely, if two integral words agree in the rational quotient their difference is an integral multiple of the primitive \(D\), and therefore vanishes at \(y\).

For the proposed width in (5) enlarge the constant so \(J\ge4Q/w+6\). This is possible since \(\mathcal H_k(y)\le k\ln(b_0+1)\), hence \(k+g/\ln(b_0+1)\ge Q/\ln(b_0+1)\). If needed append deterministic zero digits up to \(k'=\max(k,\lceil Q/\ln(b_0+1)\rceil)\), at cost at most \(g/\ln(b_0+1)+1\). The full entropy and covariance bound persist. Use the stationary inverse at a proposed \(J\ge k'\) with sufficiently large remainder in (5); this width is polynomial in \(Q\). If a residue is missing then \(v_0=\min(k',N)\ge e\), since \(c\le Q/w\) and \(N\ge J-2c-1\). Each projected \(v_0\)-prefix retains at least \(Q-g-(k'-N)_+\ln(b_0+1)\) Shannon entropy at the prime, by subadditivity with the omitted digits, including correlated digits. The quantity \(V_v\) is nondecreasing with \(v\), since \(G_v\) increases and \(L_v\) enlarges. Equations (2) in its normalized form and the preceding entropy estimate now give
\[
      (w-\kappa_\sigma-2\ln(b_0+1))c\le g+\ln(b_0+1).
\]
Thus \(c\ll1+g\), and our choice of \(J\) ensures \(N\ge k'\). Applying (6) at \(v=k'\) gives \((N-k')\ln M(D)\le g\), because \(w>\kappa_\sigma+\frac12\ln2\). If \(M(D)\ge2\) this bounds the extra width by \(O(1+g)\). Otherwise \(D\) has unit endpoints and a marked nontorsion factor of degree at most \(c\), and Dobrowolski applies as in (4). These alternatives prove (5) without a monicity assumption on the initial lattice.
