# Full coverage at the critical width of a fixed unit

Let \(P\) be the monic minimal polynomial of a fixed nontorsion algebraic unit \(\beta\). Write \(d=\deg P\), \(H=\ln M(P)>0\), and let \(u\) be the number of conjugates of modulus one. Set \(Q=\ln X\) and take primes \(X<p<2X\). For fixed \(a>0, A\ge1, B>0\), put
\[
  K=\lceil a\sqrt{\ln(2Q)}\rceil,\qquad J_p=\lceil (\ln p)/H\rceil .
\]
Outside an \(O_{P,a,A,B}(Q^{-B})\) fraction of the dyadic primes, **every** root \(y\) of **every irreducible** \(P(T^r)\) with \(r\le Q^A\) satisfies
\[
           K S_{J_p}(y)=\mathbb F_p.                                    \tag{1}
\]
Here \(S_J(y)\) consists of the subset sums of the first \(J\) powers starting at one. There is also \(\epsilon=\epsilon(P,a)>0\) for which (1) holds at **every** sufficiently large prime in the dyad when \(r\le Q^\epsilon\). Irreducibility selects radicals whose log Mahler measure is exactly \(H\). A factor of a reducible composition can have smaller measure and therefore a later critical width. The [factor decomposition](where-radicals-of-one-unit-first-hit-the-prescribed-half.md#the-transition-at-every-irreducible-factor) gives (1) for every factor at its own critical width by applying it to one of finitely many seeds.

## A covering bound with a logarithmic loss in the radical degree

Suppose \(P(T^r)\) is irreducible, and let \(I\) be any ideal of index \(m\) in \(\mathbb Z[\gamma]\), where \(\gamma^r=\beta\). There exists a constant \(c_P\ge1\) such that, whenever \(t=\lfloor J/r\rfloor\ge d\) and \(K\ge c_P\), the nonnegative digit words at width \(J\) cover the whole quotient if
\[
 (rt)H+ur\ln t +dr\ln K
     >\ln m+\tfrac12 dr\ln\ln(2dr)+c_P r .                            \tag{2}
\]
To prove this, use the free lane decomposition \(\mathbb Z[\gamma]=\bigoplus_{j<r}\gamma^j\mathbb Z[\beta]\). In each copy of the embedding space of \(\mathbb Z[\beta]\) use real coordinates and the real and imaginary coordinates at one place in each complex pair. Write \(s_z(t)=\sum_{i<t}|z|^i\) for the radius at the embedding \(\beta\mapsto z\). The representable lattice points in this lane include every lattice point of a translated box with coordinate radii \(c K s_z(t)\), for some \(c=c(P)>0\). Indeed, a block of \(d\) real coefficient intervals has an embedding image containing a fixed product of centered intervals and discs. Adding disjoint shifted blocks gives radii comparable to \(s_z(t)\), uniformly including the incomplete final block by discarding at most \(d-1\) sites. Use half of the digit range about its center here. Any order point in the resulting translated region has an integral polynomial representative. The difference from its real representative vanishes at all conjugates, so rounding its cofactor modulo \(P\) costs at most \(\|P\|_1/2\) at each position. For sufficiently large \(K\) the resulting integer digits belong to \([0,K]\). [Fixed-seed digit boxes and cofactor rounding](which-orders-of-additive-relations-see-the-rank-of-a-growing-radical.md#counting-distinct-relations-and-forcing-full-real-rank-loss)

Scale each real coordinate by \(1/s_z(t)\) in each lane. Let \(\Lambda\) be the image of \(I\), with dimension \(N=dr\). Its determinant is
\[
 \det\Lambda=m\left(\frac{\Delta_P}{\prod_{P(z)=0}s_z(t)}\right)^r
          \le m\,[C_P e^{-tH} t^{-u}]^r ,
\]
where \(\Delta_P\) is the determinant of the fixed seed order in the chosen coordinates. The box just constructed has radius \(cK\) in the scaled maximum norm.

Multiplication by \(\gamma\) induces an operator \(S\) preserving \(\Lambda\), with irreducible rational characteristic polynomial \(P(T^r)\). For \(0\le h<N\), \(S^h\) permutes the lanes and multiplies their individual entries by powers \(\beta^i\) with \(0\le i\le d\). In the embedding coordinates these are scalar multiplications or scaled rotations, with equal scaling on the two real coordinates of a complex place. Hence \(\|(S^*)^h\|_{2\to2}\le D_P\) uniformly in \(r,t,h\). The adjoint preserves the dual lattice.

For completeness, let \(\lambda\) be the minimum of \((\det\Gamma)^{1/\operatorname{rank}\Gamma}\) over nonzero sublattices of \(\Lambda^*\). A minimizing \(\Gamma\) exists by discreteness of the exterior powers. Starting from its rational span, successively add its images under \((S^*)^h\), \(0\le h<N\). The span grows to full dimension by irreducibility. At a step that adds \(k\) new directions, the kernel on \(\Gamma\) of projection of its image off the preceding span is primitive of corank \(k\). Its determinant is at least \(\lambda^{\operatorname{rank}\Gamma-k}\), taking the zero-rank determinant to be one. The projection of \(\Gamma\) off this kernel has determinant at most \(\lambda^k\). The map to the new orthogonal quotient kills the kernel and has operator norm at most \(D_P\). It thus provides \(k\) vectors lifted from \(\Lambda^*\) of projected volume at most \((D_P\lambda)^k\). Multiplying these bounds over the steps gives \(\det\Lambda^*\le(D_P\lambda)^N\). This is the same sublattice argument as in the [rational radical bound](covering-the-prime-cycle-from-a-short-rational-quotient-of-power-sums.md#the-leading-time-at-an-irreducible-rational-radical).

Consequently every nonzero sublattice of \(D_P(\det\Lambda)^{1/N}\Lambda^*\) has determinant at least one. The covering theorem for a weakly stable dual and the expected maximum of \(N\) standard Gaussian coordinates imply
\[
  \mu_\infty(\Lambda)\le C D_P(\det\Lambda)^{1/N}\sqrt{\ln(2N)}.
\]
Under (2), increasing \(c_P\) to absorb all fixed constants, this is less than \(cK\). Each coset of \(I\) therefore meets the translated product of the lane boxes. Concatenating the independent lane words realizes it on the first \(rt\le J\) sites. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/html/2610.29238v2#S1.Thm2)

## Matching the two estimates at the endpoint

For \(J=J_p\), \(m=p\) we have \((rt)H\ge\ln p-rH\). Choose \(0<\epsilon<1/2\) so small that \(a/\sqrt{2\epsilon}>\exp((c_P+H+1)/d)\). For \(r\le Q^\epsilon\), the ratio \(K/\sqrt{\ln(2dr)}\) exceeds this last exponential for all sufficiently large \(Q\). Dropping the nonnegative neutral term in (2) proves full coverage at each individual prime.

For \(Q^\epsilon<r\le Q^A\), put \(l=\lfloor Q^{\epsilon/2}\rfloor\) and \(J_0=\lfloor Q/H\rfloor-l\). Use the [positive multiplier proof](where-radicals-of-one-unit-first-hit-the-prescribed-half.md#a-short-positive-multiplier-completes-the-cover) with this reserve. In detail choose \(D>2A+B+2\), an integer \(s>4D/\epsilon\), and \(k=\lfloor K/(2+2s)\rfloor\). For \(r\le 2Q/(d\ln K)\), the shortest lane in the \(J_0\)-site word has length tending to infinity. The independent native lane counts give log support at least
\[
 J_0H+dr\ln k-O_P(r)\ge Q-H(l+1)+dr\ln k-O_P(r)>Q .
\]
For larger \(r\), the first \(\min(dr,J_0)\) powers are independent and already give more than \(e^Q\) words. The distinct-pair resultant bound for representatives of the native values therefore still gives \(p\|\mu_y\|_2^2\le3+Q^D\) on a common set of dyadic primes of proportion \(1-O(Q^{-B})\). The \(\binom ls\) sparse positive dilators stay distinct and nonzero there after removing polynomially many additional primes, since \(l<dr\). Their number grows faster than \(Q^{2D}\). The four-word Fourier estimate in the same proof gives all residues with digits at most \((2+2s)k\le K\) and at most \(J_0+l\le J_p\) positions. This proves (1).

All constants here may depend on the fixed minimal polynomial. A bound uniform in algebraic units with \(H\) tending to zero remains open.

## A smaller alphabet at the critical width

If \(u>0\), (1) holds even with a sufficiently large **fixed** digit cap depending on \(P,A,B\). It also holds at every prime for all \(r\le c(P,a)Q\) at the originally stated cap \(a\sqrt{\ln(2Q)}\). If \(u=0\), a cap of \(C_{P,A,B}(\ln Q)^{1/3}\) suffices outside the stated exceptional proportion.

For the all-prime assertion with a neutral conjugate, (2) at the critical width asks only for
\[
        Kt^{u/d}>C_P\sqrt{\ln(2dr)},\qquad t=\lfloor J_p/r\rfloor\ge d.
\]
Choose \(c(P,a)\) small enough that the minimum \(t\) in this range pays the fixed constant. With a fixed cap, the same inequality holds throughout \(r\le \sqrt Q\) for all sufficiently large \(Q\).

For the remaining exponents we give a common choice of digit parameters. Fix a seed cap \(k_0\) large enough that for every \(t\ge d\) the native count of \(k_0\)-digit words at the seed is at least \(\exp(tH+2)\), and \(\ln(k_0+1)>3H+1\). This is possible by the two-sided fixed-seed volume estimate. Use \(l=\lfloor\sqrt{\min(r,Q)}\rfloor\) reserved sites and \(J_0=\lfloor Q/H\rfloor-l\). Whenever \(r\to\infty\), the distinct native words of cap \(k_0\) at \(J_0\) sites number at least \(e^Q\). In fact if \(r\le J_0/d\) all lane lengths are at least \(d\), giving log count \(\ge J_0H+2r>Q\). For \(r>J_0/d\) all first \(J_0\) powers are independent, so the claim follows from \(\ln(k_0+1)>3H+1\). The pair-collision estimate with \(D>2A+B+2\) still applies uniformly, since \(J_0\) may be chosen separately at each stride and the same resultant budget applies.

For \(u>0\) and \(r>\sqrt Q\), \(l\gg Q^{1/4}\). A fixed integer \(s>8D+8\) gives more than \(Q^{2D+1}\) distinct native sparse polynomials in these sites. The fixed cap \((2+2s)k_0\) pays for all four words. For \(u=0\), use (2) at every prime out to \(\ln(2dr)\le b_P K^2\) for sufficiently small fixed \(b_P>0\), restricting this application to \(r\le J_p/d\). Take the claimed cube-root cap \(K\), rounded to an integer. In the uncovered range, \(\ln l\gg_P K^2\) for all large \(Q\): if \(r>J_p/d\) this follows directly from \(\ln l\asymp\ln Q\). Put \(s=\lfloor K/(4k_0)\rfloor\). Then \((2+2s)k_0\le K\), and \(\ln\binom ls\ge s\ln(l/s)\gg_P K^3\). Choosing the prefactor in \(K\) sufficiently large gives at least \(Q^{2D+1}\) choices.

In either case take only \(\lceil Q^{2D+1}\rceil\) of these polynomials at each stride. Their differences have degree below \(dr\), coefficient sum at most \(2s\), and nonzero resultants of polynomial logarithmic size. Thus polynomially many exceptional primes suffice for the same list to remain distinct and nonzero after reduction. The Parseval estimate then proves full coverage at the stated caps. This cap reduction concerns one fixed algebraic source. Neither the constants nor the critical width are uniform over sources.
