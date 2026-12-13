# Residue classes of occupied sites in a fair binary collision

Take independent fair binary words \(B,B'\) of length \(n\) and a deterministic endpoint map \(F\). Write \(\mathcal R\) for \(F(B)=F(B')\), \(E=-\ln\Pr(\mathcal R)\), and \(\eta_j=1_{B_j\ne B'_j}\). For the ordinary power sums in a prime field, \(\eta\) is exactly the unsigned support of a random signed zero sum under the fair collision law. The following estimate controls its entire joint characteristic function. For real phases \(\theta_j\), put \(d_j=\operatorname{dist}(\theta_j,\pi\mathbb Z)\) and \(\lambda=\max_j\sin^2(d_j/2)\). Then
\[
 \left|\mathbb E\left[\exp\!\left(i\sum_j\theta_j\eta_j\right)\mid\mathcal R\right]\right|
       \le e^{2\lambda E}\prod_j\cos(d_j/2).                            \tag{1}
\]
The estimate holds at the original fair weights and on each prescribed set of coordinates by setting the other phases to zero.

## The cube operator

The kernel taking a function \(f(b')\) to its uniform average against \(e^{i\sum_j\theta_j1_{b_j\ne b'_j}}\) is a product of two-point kernels. First subtract integer multiples of \(\pi\) to obtain \(\theta'_j\in[-\pi/2,\pi/2]\). This conjugates the kernel by multiplication by one Boolean character. For the reduced phases the eigenvalues at one site on constants and on the sign character are respectively \(e^{i\theta'_j/2}\cos(d_j/2)\) and this same quantity times \(-i\tan(\theta'_j/2)\).

Put \(p=1+\max_j\tan^2(d_j/2)\), so the conjugate exponent satisfies \(1/p'=\lambda\). Beckner's complex hypercontractivity theorem on the Boolean cube gives norm at most one from \(L^p\) to \(L^{p'}\) for the Walsh multiplier with eigenvalue \((i\sqrt{p-1})^{|S|}\) on the character of a subset \(S\). The multipliers with individual parameters \(-i\tan(\theta'_j/2)\) follow by composition with real single-site noise operators of parameters in \([-1,1]\). Those operators are stochastic contractions. The case \(p=1\) gives an averaging kernel after the parity twist and follows directly. Thus the complex kernel has \(L^p\)-to-\(L^{p'}\) norm at most \(A=\prod_j\cos(d_j/2)\). [Ivanisvili and Nazarov, introduction and Beckner's conjugate-exponent theorem](https://arxiv.org/abs/1907.11359)

For a fiber of density \(\mu_y\), Hölder's inequality gives a contribution at most \(A\mu_y^{2/p}\) to the unconditioned numerator of (1). Since \(1\le 2/p\le2\), interpolation between the first and second moments of the fiber densities gives \(\sum_y\mu_y^{2/p}\le(\sum_y\mu_y^2)^{2/p-1}\). Dividing by \(\sum_y\mu_y^2=e^{-E}\) proves (1).

## The square-root scale for a prescribed mask

On any fixed mask \(J\) of size \(m\), let \(D_J=\sum_{j\in J}\eta_j\). For one common phase \(\theta\) on the mask, (1) bounds the Fourier coefficient by
\[
            \exp\!\left[-(m/2-2E)\sin^2\!\bigl(
                 \operatorname{dist}(\theta,\pi\mathbb Z)/2\bigr)\right]. \tag{2}
\]
Here \(\ln\cos u\le-\sin^2(u)/2\). For \(E\le(1/4-\epsilon)m\) and every odd integer \(q\ge3\) with \(q^2\le m\), Fourier inversion gives
\[
    \max_a\left|q\Pr(D_J\equiv a\bmod q\mid\mathcal R)-1\right|
                \le C_\epsilon e^{-c_\epsilon m/q^2}.                    \tag{3}
\]
For even \(q\), replace 1 by \(1+(-1)^a b_J\), where \(b_J=\mathbb E[(-1)^{D_J}\mid\mathcal R]\). Indeed the frequency \(\pi\) contributes that term exactly, and \(b_J\ge0\) by summing the squares of the parity-character means on the endpoint fibers. The remaining characters can be ordered by distance to \(\{0,\pi\}\) on the circle. Each successive shell has bounded multiplicity and distance at least a constant times its index divided by \(q\), so the Gaussian sum gives the displayed estimate. For a constant endpoint map the first coefficient of the ordinary binomial count has modulus \(|\cos(\pi/q)|^m\). At \(q\sim c\sqrt m\) it tends to \(e^{-\pi^2/(2c^2)}\), ruling out a universal relative error tending to zero on this scale.

For a \(k\)-row matrix \(H\) over \(\mathbb F_3\), put \(d=\min_{a\ne0}|\operatorname{supp}(aH)|\). At every nonzero row combination of positive weight the nonzero reduced phases have magnitude \(\pi/3\). Hence
\[
   \max_v\left|3^k\Pr(H\eta=v\mid\mathcal R)-1\right|
        \le (3^k-1)e^{E/2}(\sqrt3/2)^d.                                 \tag{4}
\]
When the right side is below one every specified value occurs on an actual fair collision. Both (3) and (4) concern single signed returns, which may themselves decompose into several primitive pieces.

## Fixing the first word of the collision

Let \(\mathcal F\) be one endpoint fiber of density \(e^{-K}\). For \(b\) uniform in \(\mathcal F\) hold the first word fixed, draw \(B'\) uniformly in the same fiber and denote the resulting characteristic function by \(\Phi_b\). The same operator bound, restricted to \(\mathcal F\) on the output and divided by its density on the input, gives
\[
                 \|\Phi_b\|_{L^{p'}(\mathcal F)}
                     \le e^{2K/p'}\prod_j\cos(d_j/2).
\]
For a common phase on \(m\) sites with \(\lambda=\sin^2(d/2)>0\), Markov's inequality therefore gives, for \(0<c<1/2\),
\[
   \Pr_{b\in\mathcal F}\{ |\Phi_b|>e^{-cm\lambda}\}
                   \le e^{2K-(1/2-c)m}.                                \tag{5}
\]
The exceptional probability is uniform in the nonzero distance of the phase to \(\pi\mathbb Z\). Under the original collision law the first fiber has mass \(\mu_y^2 e^E\), so the chance it has \(K>K_0\) is at most \(e^{E-K_0}\). Thus if \(E=o(m)\), (5) holds outside exponentially small exceptional probability after choosing, for example, \(K_0=m/16,c=1/4\). A union bound permits polynomially many prescribed masks of size at least \(m\) and polynomially many phase tests (in \(m\)) at the same first word. These statements use only the endpoint partition, so they describe the correlations a slow power orbit would have to accommodate without ruling out the orbit.

## A radial zero count that measures fair collision entropy

Now let the endpoint be an additive subset sum, and let \(P(z)\) count all signed zero words of even weight with weight variable \(z\), including the empty word. Let \(E_*\) be the negative logarithm of the probability of a fair collision with even weight. Appending the cardinality modulo two to the endpoint gives \(E\le E_*\le E+\ln2\) by splitting each fiber into its two parities. Write \(N(t)\) for the number of zeros of \(P\) of modulus at most \(t\), with multiplicity. Define
\[
  H(r)=\frac{1}{2\pi}\int_0^{2\pi}\ln\max\{|1+2re^{i\theta}|,|1-2re^{i\theta}|\}\,d\theta .
\]
At the fixed radius one there are absolute constants such that
\[
 \frac{E_*}{\pi}\ \le\ nH(1)-\int_0^1 N(t)\frac{dt}{t}
 \ \le\ C E_*\ln(en/E_*).                                                \tag{6}
\]
For zero entropy the bounds are interpreted by continuity. Thus even the count integrated over radii, using only zero moduli, distinguishes a uniform linear fair collision exponent from a subsequence with sublinear exponent. All statements in (6) are finite and hold also for arbitrary lists in finite abelian groups.

Put \(M(z)=\max(|1+2z|,|1-2z|)\), \(W(z)=n\ln M(z)-\ln|P(z)|\). Fourier inversion averages the full signed polynomial as a product of \(1+2z\Re\chi(v_j)\) over characters. Each factor has absolute value at most \(M(z)\) by convexity on \([-1,1]\), and averaging its values at \(z,-z\) selects the even weights. Thus \(W\ge0\) everywhere and is superharmonic in each open half-plane. On \(|z|=1/2\), (1) applied to the augmented endpoint gives
\[
             W(e^{i\theta}/2)\ge E_*|\cos\theta|.
\]
Indeed \(P(1/2)=2^n e^{-E_*}\), the normalized value on that circle is the characteristic function of the weight, and \(M(e^{i\theta}/2)=2\cos(d/2)\). Comparing with the harmonic functions \(2E_*|\Re z|\) inside the circle and \(E_*|\Re(1/z)|/2\) outside gives
\[
        W(re^{i\theta})\ge E_*\min(2r,1/(2r))|\cos\theta|.              \tag{7}
\]
Use the minimum principle separately in each half-plane. At the imaginary axis the barrier is zero, and at infinity the exterior barrier tends to zero uniformly.

Set \(D_1=(2\pi)^{-1}\int |\cos\theta| W(e^{i\theta})\,d\theta\). Formula (7) gives \(D_1\ge E_*/4\). In the unit right half-disk, the harmonic measure on the semicircle seen from \(1/2\) is the difference of the full-disk Poisson kernels with poles at \(1/2\) and \(-1/2\). Its density with respect to \(d\theta/(2\pi)\) is
\[
 \frac{(3/2)\cos\theta}{25/16-\cos^2\theta}\ge\frac{24}{25}\cos\theta.
\]
Superharmonicity and the nonnegative values on the diameter give an upper bound by \(W(1/2)=E_*\) on this harmonic integral. Evenness doubles the semicircle to yield \(D_1\le 25E_*/12\).

Jensen's formula at radius one identifies the unweighted mean of \(W\) with the middle expression of (6), since \(P(0)=1\). The mean of \(|\cos\theta|\) is \(2/\pi\), proving the lower bound by (7). For an estimate used in the upper bound, remove \(|\cos\theta|\le\epsilon\), whose length is \(O(\epsilon)\) for \(0<\epsilon\le1/2\). Off this set the mean is at most \(D_1/\epsilon\). On the removed arcs factor \(P(z)=\prod_\rho(1-z/\rho)\). Uniformly in complex \(w\), a set of angles of length \(O(\epsilon)\) has integral of \(\ln^-|1-we^{i\theta}|\) at most \(C\epsilon\ln(e/\epsilon)\), where \(\ln^-v=\max(0,-\ln v)\). Indeed for \(u\ge\ln2\) the arc where \(|1-we^{i\theta}|<e^{-u}\) has length \(O(e^{-u})\) uniformly, by the elementary chord bound. Integrate the smaller of that length and \(O(\epsilon)\) over \(u\), treating the bounded initial range directly. There are at most \(n\) roots, and \(\ln M\le\ln3\) on the circle. The dyadic argument below controls the complementary arcs and proves the upper bound in (6).

At the original prime powers this connects the desired exponential subset-sum bound directly with a deficit in the integrated zero count of a specified finite polynomial. A positive uniform lower bound on that deficit divided by \(n\), on every eligible multiplier over a density-one set of primes, still requires arithmetic information about the powers. [Finite-field quantifiers and the support-to-entropy comparison](a-two-representation-test-using-only-unsigned-masks-and-fourier-moments.md) · [Local zero law for this polynomial](the-zero-density-of-the-even-binary-collision-polynomial.md)

## Counting zeros in an annulus with a sharp boundary

For a fixed interval of radii the upper bound in (6) becomes
\[
  0\le nH(r)-J(r)\le C E_*\ln(en/E_*),\qquad
  J(r)=\sum_{P(\rho)=0}\ln^+(r/|\rho|),\quad 3/4\le r\le 3/2.         \tag{8}
\]
For any \(a,b\in[4/5,7/5]\), \(a<b\), this gives an estimate on the number of zeros inside the annulus itself:
\[
 \left|\#\{a<|\rho|\le b\}-
     \frac{2n}{\pi}\bigl(\arctan(2b)-\arctan(2a)\bigr)\right|
            \le C\sqrt{n E_*}.                                             \tag{9}
\]
The same bound covers either endpoint convention. Constants in these two formulas are independent of the jumps. The estimate is informative also for shrinking annuli whose width dominates \(\sqrt{E_*/n}\).

Here are the estimates near the two intersection points of the circle and the imaginary axis. On the right half-plane the rational function \(P(z)/(1+2z)^n\) has modulus at most one. The half-plane Poisson–Jensen formula expresses \(W(z)\) as the Poisson integral of its nonnegative boundary values plus the sum of the Green functions for its interior zeros. This follows by mapping to the unit disk, dividing out its finite Blaschke product, and applying the Poisson integral to the logarithm of the remaining rational outer factor. Zeros on the boundary, including a possible zero at the image of infinity, give only integrable logarithms, as follows also by taking radial limits in the elementary factorization.

Fix \(a_0=1/2\). For \(0<h\le1\), on the portion \(\Gamma_h\) of \(|z|=r\) where \(h\le x=\Re z\le2h\), one has uniformly
\[
                     \int_{\Gamma_h} W(z)\,|dz|\le C W(a_0).            \tag{10}
\]
Its length is \(O(h)\) uniformly in the radii of (8), including the ranges \(h\gg1\). For the Poisson kernel \(p(z,t)=x/|z-it|^2\), the assertion follows from \(p(z,t)\le1/h\) for bounded \(t\) and \(p(z,t)\ll h/t^2\) for large \(|t|\). Integrating either bound gives at most \(C p(a_0,t)\).

For a Green pole \(w\) write \(u=\Re w>0\). Its kernel is \(G(z,w)=\tfrac12\ln(1+4xu/|z-w|^2)\), with \(G(a_0,w)\gg u/(1+|w|^2)\). For \(|w|>4\) the arc integral is \(O(h^2u/|w|^2)\). For bounded \(|w|\) it suffices to prove an \(O(u)\) integral. When \(u<h/2\) the integrand is \(O(u/h)\), and when \(u>4h\) it is \(O(h/u)\). In the remaining case the integrand is at most \(\tfrac12\ln(1+Ch^2/|z-w|^2)\). A ball of radius \(v\) intersects the arc in length at most \(C\min(v,h)\), by the chord estimate on circles of these radii. Integrating the level sets of the logarithm gives \(O(h)=O(u)\). This proves the same comparison for every Green kernel and hence (10). The argument applies to both halves by evenness.

Sum (10) on dyadic arcs down to \(h\asymp E_*/n\). On the remaining arcs use the root-factor bound from (6), giving \(O(E_*\ln(en/E_*))\). For \(E_*/n\) bounded below the elementary global bound \(nH(r)\) suffices. This gives (8).

Finally, \(s\mapsto J(e^s)\) is convex, with left and right derivatives exactly the strict and inclusive zero counts at \(e^s\). For the envelope its radial derivative is
\[
              \frac{d}{ds}H(e^s)=\frac{2}{\pi}\arctan(2e^s).
\]
Indeed \(\ln M\) is harmonic in each half-plane and its Laplacian divided by \(2\pi\) on their common boundary is the line density \(2/[\pi(1+4y^2)]\). The radial derivative is the integral of that density on \([-e^s,e^s]\). The angular mean at zero is zero.

A direct count proves the stated error in (9). It also works at moving radii. Uniformly for \(0<t\le1/2\), if \(E_*\le nt\), then
\[
          N(t)=\frac{2n}{\pi}\arctan(2t)+O(\sqrt{ntE_*}).               \tag{11}
\]
The formula holds for strict counts as well. For \(E_*>nt\), Jensen at \(2t\) and the global envelope give \(N(t)\le n\ln(1+4t)/\ln2\). For a smooth fixed test \(\phi\) supported in a compact annulus of the plane, one has the linear error
\[
 \left|\sum_\rho\phi(\rho)-n\int_{\mathbb R}
                    \phi(iy)\frac{2\,dy}{\pi(1+4y^2)}\right|
                     \le C_{\phi} E_*.                                  \tag{12}
\]

For (11), \(W(\pm t)\le E_*\): the normalized value \((1+2t)^{-n}P(t)\) is the zero probability for the augmented difference walk with independent one-site characteristic factors \((1+2t\Re\chi(v'_j))/(1+2t)\), where \(v'_j=(v_j,1\bmod2)\). Every factor is nonnegative and decreases as \(t\) increases to \(1/2\). Work in coordinates \(\zeta=z/t\), with positive superharmonic function \(W(t\zeta)\) in each half-plane. On each fixed disk \(|\zeta|\le R\) two estimates hold for \(0<h\le1/2\):
\[
 \int_{|\Re\zeta|<h} W(t\zeta)\,dA(\zeta)\ll_R hE_*,
 \qquad \#\{\rho:|\rho/t|\le R,\ |\Re(\rho/t)|\ge h\}\ll_R E_*/h .
\]
The integral here is restricted to that fixed disk. Map each half-plane to the disk centered at the image of its witness \(\pm1\) by \((\zeta-1)/(\zeta+1)\) on the right and reflection on the left. In the compact physical disk the conformal Jacobian is bounded below. The strip maps inside an outer annulus of radial thickness \(O_R(h)\), and the superharmonic mean on each centered circle is at most \(E_*\). For the count, every zero in the stated region uses at least \(c_R h\) of the disk Jensen sum at the center, which is at most \(E_*\). These are the strip estimates in the local zero law evaluated at the observed fair entropy. [Details of the disk and strip estimates](the-zero-density-of-the-even-binary-collision-polynomial.md#from-two-real-values-to-the-imaginary-zero-density)

Inside the strip compare the unit disk to the rectangle \(|\Re\zeta|\le h,\ |\Im\zeta|\le1\) from above and the same rectangle with \(|\Im\zeta|\le 1-2h\) from below. Use smooth upper and lower cutoffs as in the cited strip estimates, supported in \(|\Re\zeta|\le 2h\) with transition widths comparable to \(h\) at each boundary. The Laplacians have magnitude \(O(h^{-2})\), hence the integral discrepancy for a cutoff is \(O(E_*/h)\) by integration by parts. The lower cutoff can discard zeros elsewhere in the disk; the upper one misses at most \(O(E_*/h)\) off the central strip. On the imaginary axis the comparison line measure in these coordinates has density \(2nt/[\pi(1+4t^2 y^2)]\), so smoothing the endpoints costs \(O(nth)\). This sandwiches the disk count with either boundary convention. Taking \(h\asymp\sqrt{E_*/(nt)}\) proves (11), using the elementary Jensen bound when this ratio is bounded below. At fixed radii in (9) use \(\pm1/2\) as the witnesses, the original coordinates and a fixed disk covering all radii. The same argument gives \(O(E_*/h+nh)\), hence the log-free error there. Finally the disk mean argument without the strip restriction gives \(\int_K W\,dA\ll_K E_*\) on any fixed compact set \(K\). Integrating by parts once against \(\Delta\phi\) gives (12). These estimates count the roots of the signed-return polynomial. The resolvent identity below gives their connection with the affine walk.

## A global count and a finite family of annuli

There is a single absolute \(C\) such that the cumulative count at **every** \(r>0\) has error at most \(C\sqrt{nE_*}\) from \(nF(r)\), where \(F(r)=(2/\pi)\arctan(2r)\). For this global statement expand the indicators \(f_y\) of the augmented endpoint fibers in Boolean characters and set \(A(w)=\sum_S\sum_y|\widehat f_y(S)|^2 w^{|S|}\). The two eigenvalues of the one-site matrix with diagonal 1 and off-diagonal \(2z\) are \(1+2z,1-2z\). With normalized counting measure in the Fourier coefficients, summing over equal endpoint pairs gives
\[
                  P(z)=(1+2z)^n A\left(\frac{1-2z}{1+2z}\right).
\]
Indeed a signed word of weight \(j\) has \(2^{n-j}\) ordered binary realizations, which accounts for the normalization. Parseval gives \(A(1)=1\). Its constant coefficient is \(e^{-E_*}\); its leading coefficient is the same, since the parity character is constant on each augmented fiber. All coefficients are nonnegative. Thus the angular height in the Erdős–Turán inequality is exactly \(E_*/n\), and the discrepancy of the arguments of its \(n\) roots on any arc is \(O(\sqrt{nE_*})\) in unnormalized counts. Jensen's formula applied to \(A\) and its reciprocal also gives \(\sum_{A(w)=0}|\ln|w||\le2E_*\). [Shu and Wang, Theorem 1.1](https://arxiv.org/abs/2109.11006)

Write \(w=e^{v+i\varphi}\), \(c_r=(1-4r^2)/(1+4r^2)\). The inverse change of variable sends \(w\) into the radius-\(r\) disk exactly when \(\cos\varphi\ge c_r\cosh v\). The root \(w=-1\), if present, maps to infinity and never satisfies this inequality at a finite radius. Discard at most \(2E_*/h\) roots with \(|v|>h\). For \(h\le1\) the angular threshold on the rest shifts by at most \(Ch\), uniformly in \(r\), by the square-root modulus of continuity of arccos and \(\cosh h-1=O(h^2)\). Use upper and lower arcs (empty or full when appropriate) and the angular discrepancy bound, also for endpoint atoms. The reference arc has normalized length \(\arccos(c_r)/\pi=F(r)\). Take \(h=\sqrt{E_*/n}\). At \(r=1/2\) the criterion is just \(\cos\varphi\ge0\), and the sharp discrepancy theorem gives error at most \(\sqrt{2nE_*}\) directly.

These estimates give an inverse assertion in terms of an actual missing number of roots. Write
\[
         L_n=\sup_{0<r\le1}\bigl(nF(r)-N(r)\bigr).
\]
For an absolute \(C>1\), one has
\[
 \frac{E_*}{\pi}\le L_n\bigl(1+\ln(Cn/L_n)\bigr),\qquad
                 L_n\le C\sqrt{nE_*}.                                  \tag{13}
\]
For the first inequality use (6) and integrate \(nF(r)-N(r)\) with measure \(dr/r\) up to one. Its positive part is bounded by \(\min(L_n,4nr/\pi)\), since \(N(r)\ge0\). The zero case follows by continuity. This proves both implications for uniform linear growth and the shortage in the radial counts. They concern actual multiplicities and require no passage to an infinite graph.

More concretely, for each fixed \(0<\eta\le\ln2\), there is a finite family of annuli in \(0<|z|\le1\), chosen using only \(\eta\), such that whenever \(E_*\ge\eta n\), some annulus contains at least \(c\eta n/\ln(e/\eta)\) fewer roots than its reference count \(n(F(b)-F(a))\). By (13) a disk has deficiency at least \(\kappa n\) for \(\kappa=c_0\eta/\ln(e/\eta)\) with a small absolute \(c_0\). Use a grid of mesh \(s\le\kappa/16\), for example \(s=1/\lceil16/\kappa\rceil\), and move its outer radius down to the nearest grid point. Monotonicity of \(N\) and \(F'\le4/\pi\) cost at most \(2sn\). Removing the common inner disk of radius \(s\) costs at most \(nF(s)\le2sn\) in the deficiency. This gives the claimed family. Conversely a deficiency \(\delta n\) on any annulus forces \(E_*\ge c\delta^2 n\) by the global count at its two endpoints. An absolute lower deficiency on a density-one family of primes uniformly in the high-order multiplier is the arithmetic assertion still needed for Lehmer.

For the link to the punctured affine graph, let \(D(z)\) be the matrix of the three edges \(u\mapsto xu,xu+1,xu-1\) with weights \(1,z,z\) respectively, and \(K(z)\) its principal submatrix with the vertex zero removed. The diagonal resolvent cofactor gives the exact identity of formal series
\[
  P_n(z)=[w^n]\frac12\sum_{s=\pm1}
                     \frac{\det(I-wK(sz))}{\det(I-wD(sz))}.
\]
Taking the coefficient counts closed walks of length \(n\) from zero, and averaging deletes words of odd weight. Thus the annular statistic uses zeros in the jump weight \(z\) after extracting the time coefficient. Ordinary eigenvalues of the fixed fair transition matrix are obtained by varying the time variable \(w\) at fixed jump weight. [Punctured affine resolvent at the fair weight](how-narrow-an-angular-sector-resolves-the-punctured-affine-resonances.md)

The logarithm in the first bound of (13) is necessary for general prime-field power lists. At \(x=1\) and \(n<p\) a signed word returns exactly when it has equally many plus and minus signs. Hence \(E_*=-\ln(4^{-n}\binom{2n}n)=\tfrac12\ln n+O(1)\) and
\[
 P_n(z)=\sum_j\binom n{2j}\binom{2j}j z^{2j}
       =(1-4z^2)^{n/2}\mathsf P_n((1-4z^2)^{-1/2}),
\]
where \(\mathsf P_n\) is the Legendre polynomial. Both expressions have generating series \(((1-t)^2-4z^2t^2)^{-1/2}\) in \(t\). For each positive Legendre node \(\cos\theta\) the two roots are \(\pm(i/2)\tan\theta\). The zero node for odd \(n\) contributes no finite root. The standard Legendre angle bounds put the \(j\)-th angle between \((j-1/2)\pi/(n+1/2)\) and \(j\pi/(n+1/2)\). Counting the angles below \(\arctan(2r)\) consequently gives \(|N(r)-nF(r)|\le2\) for every \(r>0\). Thus a logarithmically growing collision exponent can coexist with bounded discrepancy at every radius. The multiplicative order in this example is one. [Legendre angle bounds](https://dlmf.nist.gov/18.16.E2) · [Legendre generating function](https://dlmf.nist.gov/18.12.E11)
