# A logarithmic gain in the split-prime count from several degrees

At the designated split prime \(p_n\), let \(W_n(\delta)\) count the multipliers of order greater than \(2n^2\) whose first \(n\) powers have at most \(2^{\delta n}\) distinct binary subset sums. Put
\[
 H_* = \frac1\pi\int_0^{\pi/3}\operatorname{arcosh}(1/2+\cos t)\,dt.
\]
For every fixed \(H_*/\ln2<\delta<1\), at **every** sufficiently large width,
\[
                         W_n(\delta)\gg_\delta n^2\ln n.               \tag{1}
\]
The two-parameter construction in (2) strengthens this count to \(W_n(\delta)\gg_\delta n^3\) at the same threshold, and (3) lowers the threshold further to \(H_\triangle/\ln2\). This holds with \(H_*\le\pi/12<\ln\rho\), where \(\rho\) is the positive root of \(T^3-T-1\). In particular, for these thresholds any fixed multiple of \(n^2\) eventually undercounts the exceptional multipliers in the designated cyclic group. The proof uses a distinct degree range at each width. The prime for that width splits the entire set of relevant integer factors simultaneously. [Split-prime construction](reading-the-logarithmic-measure-from-subset-sums-on-half-the-sites.md#an-equivalent-question-in-one-finite-cyclic-group-per-width) · [Quadratic count from one fixed source](a-quadratic-count-of-slow-multipliers-in-one-split-cyclic-group.md)

## The Coxeter count above the plastic threshold

First suppose \(\delta\ln2>\ln\rho\). For every \(d\ge10\), \(d\equiv10\pmod {30}\), the Coxeter family provides an irreducible Salem polynomial of degree \(d\), with Salem number \(\lambda_d<\rho\). There is \(A=A_\delta\) such that \(\ln|S_j(\lambda_d)|\le\delta j\ln2\) for every such degree and every \(j\ge Ad\). The uniform bound follows from \(|S_j(\lambda_d)|\le[C(1+j/d)]^d\rho^j\), with an absolute \(C\). [Uniform Coxeter support estimate (2) and Gross–Hironaka–McMullen factorization](../../solved-conjectures/research/lehmer-mahler-measure/when-the-mean-number-of-small-binary-supports-exceeds-log-p.md#a-uniform-binary-count-for-the-coxeter-polynomials)

For \(b\le \lfloor n/\lceil Ad\rceil\rfloor\), every root of \(y^b=\sigma(\lambda_d)\) is slow. The binary word splits into \(b\) lanes of length at least \(Ad\), and the support of their sum is bounded above by the product of their supports. There are \(db\) different roots at this exponent, allowing all conjugates. No independence between the lanes is needed. If one root is shared between exponents \(b,b'\) and degrees \(d,d'\), then \(\sigma(\lambda_d)^{b'}=\sigma'(\lambda_{d'})^b\). Every positive power of a Salem number retains its degree. Indeed, a coincidence between powers of two conjugates could be sent by an automorphism to a coincidence at its unique largest conjugate. Hence \(d=d'\), and equality of the absolute logarithmic Weil heights gives \(b=b'\). The root was counted only once.

Every slow root has a signed return of width \(n\) because \(\delta<1\). Its minimal polynomial therefore occurs in the designated squarefree product, where all different native roots reduce to different prime-field roots at a single place. All have order \(>2n^2\) since they are nontorsion and their factors are disjoint after reduction from every \(T^e-1\) with \(e\le2n^2\). Thus the contributions \(d\sum_{b\le n/\lceil Ad\rceil} b\gg_\delta n^2/d\) add for all \(d\le n/(4A)\) in the progression. Their sum proves (1) in this range.

## A smaller threshold with the same gain

For each integer \(D\ge7\) coprime to six, consider the whole monic five-term host
\[
 S_D(T)=T^{2D}-T^{D+1}-T^D-T^{D-1}+1 .
\]
Its logarithmic Mahler measure tends to \(H_*\) along all these parameters by Lawton specialization of \(Y+Y^{-1}-X-X^{-1}-1\). The integral and its strict subplastic bound follow by Jensen in \(Y\). [The limiting measure and elementary upper estimate](../../solved-conjectures/research/lehmer-mahler-measure/small-reciprocal-measures-with-unbounded-pure-crossing-denominator.md#the-limiting-measure)

We need the lower bound \(|\operatorname{disc} S_D|\ge(cD)^{2D}\), including composite parameters. Here are the details of this use of the archived prime-parameter discriminant calculation. At \(x_j=2\pi j/D\), write \(w_j=\operatorname{arcosh}(1/2+\cos x_j)\) with the nonnegative real or nonnegative imaginary branch. The only branch points of this parametrization on the grid occur at angles \(\pm\pi/3\) in the continuous variable. The coprimality condition puts every grid point at distance \(\gg1/D\) from both, hence \(|w_j|\gg D^{-1/2}\) and \(|\sinh w_j|\asymp |w_j|\). With \(z=e^{ix_j+w/D}\), the equation becomes \(\cosh w=1/2+\cosh(ix_j+w/D)\). On the circles \(|w\mp w_j|=C/D\) the change in \(\cosh w\) from its center value is \(\gg C|w_j|/D\), whereas the change in the right side from \(1/2+\cos x_j\) is \(O(|w_j|/D)\) for large \(D\) after fixing \(C\). Rouché supplies one simple root near each sign. The two disks are disjoint, and \(|\operatorname{Im} w_j|\le2\pi/3\) separates neighboring grid cells. These are all \(2D\) roots.

At a root the derivative satisfies \(z^{1-D}S_D'(z)=D(z^D-z^{-D})-(z-z^{-1})\). The relative correction \(|(z-z^{-1})/[D(z^D-z^{-D})]|\) is \(O(D^{-1/2})\) by the parametrization, hence at most \(1/2\). The product of \(|z^D-z^{-D}|\) over the roots is \(|Q_D(1)Q_D(-3)|\), where \(Q_D(X)=C_D(X)-X-1\) and \(C_D(z+z^{-1})=z^D+z^{-D}\). This follows by pairing inverse roots and using \((z^D-z^{-D})^2=(z+z^{-1}-1)(z+z^{-1}+3)\). Because \(D\) is coprime to six, \(Q_D(1)=-1\), and \(|Q_D(-3)|=\phi^{2D}+\phi^{-2D}-2\), \(\phi=(1+\sqrt5)/2\). The product of \(|z|\) is one. Multiplying the derivative bounds proves the discriminant estimate. This argument does not use irreducibility of \(S_D\). [Full discriminant calculation and root parametrization at prime parameters](../../solved-conjectures/research/lehmer-mahler-measure/the-limiting-discriminant-of-the-five-term-prime-trace-family.md)

In the power-basis lattice of \(\mathbb Z[T]/(S_D)\), put \(m=2D\). For \(j\ge m\), add the unit basis cube to the zonotope of the first \(j\) power columns. It contains the disjoint interiors of the unit cubes based at all distinct binary endpoints in this quotient. Its volume is the sum of the absolute \(m\)-column minors. The matrix evaluating the basis at the distinct roots has determinant of modulus \(\sqrt{|\operatorname{disc} S_D|}\). Hadamard, row by row, bounds each minor by \(m^{m/2}M(S_D)^{j-1}/\sqrt{|\operatorname{disc} S_D|}\), including the extra basis columns. The full quotient therefore has at most \([C(1+j/m)]^m M(S_D)^{j-1}\) endpoints, and evaluation at any one root can only reduce their number. For \(\delta\ln2>H_*\) there is a single \(A=A_\delta\ge2\) with \(\ln|S_j(z)|\le\delta j\ln2\) for all large \(D\), all roots \(z\), and every \(j\ge AD\).

Let \(\alpha_D=e^{x_D}>1\) denote the positive dominant root. The defining equation gives \(\cosh(Dx_D)-\cosh x_D=1/2\). This has a unique positive solution, and \(Dx_D=c_*+O(D^{-2})\), \(c_*=\operatorname{arcosh}(3/2)\). Indeed monotonicity gives \(Dx_D\asymp1\); expanding \(\cosh x_D\) then gives the claim. The ellipse identity for \(z+z^{-1}\) gives \(|z|^D+|z|^{-D}\le |z|+|z|^{-1}+1\) for exterior roots; equality at maximum modulus requires \(z>1\). In particular \(\alpha_D\) is the house of its irreducible factor, whose degree \(d_D\gg D\) by Dimitrov's house lower bound \(d_D\ln\alpha_D\ge(\ln2)/4\). [Dominant-root and degree proof, valid for the selected factor](../../solved-conjectures/research/lehmer-mahler-measure/when-all-initial-powers-preserve-the-order-and-fix-only-zero.md#size-and-signature-of-the-selected-factor)

Use only \(C_0\sqrt n\le D\le n/(4A)\), with \(C_0\) a sufficiently large absolute constant. For a root \(y\) of any \(y^b=\sigma(\alpha_D)\) with \(1\le b\le\lfloor n/\lceil AD\rceil\rfloor\), let \(h>0\) be the logarithm of its house. Every embedding of the seed field extends to the radical, so \(b h=x_D\), even if the radical has less than full relative degree. Consequently
\[
                      |bD-c_*/h|\ll b/D\le n/(AD^2)<1/4 .
\]
If the same algebraic number occurred at two parameters, its house would determine the integer \(bD\) uniquely by rounding. The exact equation \(\cosh(bDh)-\cosh(bh)=1/2\) then determines \(b\) uniquely, and hence \(D\). This separates the contributing radical families even when their irreducible factors have the same degree. For the same \((D,b)\), all \(d_D b\) native roots are distinct. The lane support bound again supplies width-\(n\) signed returns for every root, so they all reduce simultaneously and distinctly in the required cyclic group. Each \(D\) contributes \(\gg_\delta n^2/D\). The reciprocal sum on this interval over integers coprime to six is \(\gg\ln n\), proving (1).

At \(\delta\ln2\le H_*\), the five-term host bound supplies no fixed positive margin to absorb \(m\ln[C(1+j/m)]\) at \(j=AD\). The selected factor's measure could be smaller than its host's, but the calculation here gives no comparable positive-density sequence of parameters with a lower limiting ceiling. A single lower-measure seed still yields the quadratic count under its own threshold hypothesis.

## Two independent exponent parameters

At the same threshold there is the stronger bound
\[
               W_n(\delta)\gg_\delta n^3\qquad(\delta\ln2>H_*).          \tag{2}
\]
Here the slow marks already occur among roots of one family of five-term polynomials, without taking any further radicals. Write
\[
 P_{D,k}(T)=T^{2D}-T^{D+k}-T^D-T^{D-k}+1,
           \qquad 1\le k\le D/2,\quad (k,D)=1 .
\]
Let \(\alpha_{D,k}=e^x>1\) solve \(\cosh(Dx)-\cosh(kx)=1/2\). The left side is strictly increasing for \(x>0\); since \(k/D\le1/2\), one has \(Dx\asymp1\) with absolute constants. At each exterior root \(z\), the ellipse estimate applied to \(z^D+z^{-D}=1+z^k+z^{-k}\) gives \(|z|^D+|z|^{-D}\le 1+|z|^k+|z|^{-k}\), so \(\alpha_{D,k}\) is the house of its factor. Dimitrov's bound gives this factor degree \(\gg D\).

There is an absolute bound for the number of these selected factors, counted over parameter pairs, sharing any given root. At the positive root the signed sum
\[
         \alpha^D+\alpha^{-D}-\alpha^k-1-\alpha^{-k}=0
\]
has no proper vanishing subsum: such a split would partition the two positive terms between its parts, whereas \(\alpha^{-D}\) is smaller than every negative term in absolute value. The same minimality holds at every conjugate \(z\). Divide the polynomial relation by its constant monomial to view \(z^{D-k},z^D,z^{D+k},z^{2D}\) as a solution to one fixed, nondegenerate, four-variable unit equation. These coordinates are in \(\langle z\rangle^4\), a group of rank four. The quantitative unit-equation theorem bounds the number of tuples by an absolute constant independent of \(z\), even when the field degree grows. Since \(z\) is nontorsion, the tuple determines \(D,k\). [Uniform count of normalized minimal relations and primary unit-equation reference](slow-binary-multipliers-without-sparse-relations-of-any-native-width.md#choosing-powers-that-avoid-every-sparse-relation)

The following binary support estimate is uniform in the new parameter. In the ring
\[
 \mathcal R=\mathbb Z[X^{\pm1},Y]/(Y^2-(1+X+X^{-1})Y+1)
\]
use a rectangle of sites \(X^iY^j\), \(0\le i<U,\ 0\le j<K\), where \(U=K^2\). Its log support is at most \((H_*+o_{K\to\infty}(1))UK\). To prove this, reduce in the monic quadratic in \(Y\). The two Laurent coefficients in the unique remainder \(A(X)+YB(X)\) are supported in \([-K,U+K)\), by the recurrence for \(Y^j\). Choose \(M\in[U+2K,U+2K+6]\) coprime to six. Imposing \(X^M=1\) is injective on all these remainders, since the interval has at most \(M\) positions. Work in the resulting free lattice of rank \(2M\) with basis \(X^i,X^iY\), \(0\le i<M\).

At each \(M\)-th root of unity \(\zeta\), the quadratic in \(Y\) has distinct roots \(y_\zeta^+,y_\zeta^-\). Repetition would require \(1+\zeta+\zeta^{-1}=\pm2\), which on the circle requires a primitive sixth root. The evaluation matrix of the displayed basis in all \(2M\) coordinates has absolute determinant
\[
 M^M\prod_{\zeta^M=1}|y_\zeta^+-y_\zeta^-|\ \ge M^M.
\]
Indeed subtract the first row at each \(\zeta\) from its mate and use two ordinary Fourier determinants; the square of the product of differences is a nonzero integer up to sign by the resultant with \(X^M-1\). Adjoin these basis columns to the rectangular frontier as in the zonotope argument above, using \(K\ge2\). Any \(2M\)-column minor is at most \(2^M\prod_{\zeta,\pm}\max(1,|y_\zeta^\pm|)^{K-1}\) by Hadamard and the determinant lower bound. The log of the number of minors is \(O(M\ln(2K))\). For each \(\zeta\) the summed positive logs of the two roots equal \(\operatorname{arcosh}(1/2+\cos(\arg\zeta))\) when \(\cos(\arg\zeta)>1/2\), and vanish otherwise. This defines a continuous periodic function of mean \(H_*\). Thus its sum over \(\zeta\) is \(M(H_*+o(1))\). Division by \(UK\) and \(M/U\to1\) prove the rectangle estimate.

For \(P_{D,k}(z)=0\), the substitution \(X=z^k, Y=z^D\) is a homomorphism on this rectangle. We tile a subset of the actual sites \([0,n)\) by disjoint translates of it. Partition the cyclic list \(0,k,2k,\ldots,(D-1)k\bmod D\) into runs of \(U\) residues, omitting fewer than \(U\). For each run start at its ordinary representative \(a\in[0,D)\). The sets
\[
       a+i k+(hK+j)D,\qquad 0\le i<U,\quad 0\le j<K,
\]
for successive \(h=0,1,\ldots\) with \((h+1)K\le \lfloor n/D\rfloor-U\), are disjoint rectangles in the original word. The representatives \(a+ik\) wrap by at most \(U\) complete \(D\)-steps; two selected rows in any run or in different runs have distinct residues. Consequently the uncovered fraction is \(O(U/D+(U+K)D/n)\). Each omitted site costs at most \(\ln2\) in log support. First choose \(K\) large in terms of the strict margin \(\delta\ln2-H_*\). Then take all \(D\in[c_\delta n,2c_\delta n]\) for a sufficiently small positive \(c_\delta\). For all sufficiently large \(n\) the uncovered fraction is small enough that the binary support bound at every root is at most \(2^{\delta n}\).

There are \(\gg_\delta n^2\) admissible coprime pairs in this range with \(1\le k\le D/2\), by \(\sum_{D\le x}\varphi(D)\sim3x^2/\pi^2\). Each contributes \(\gg_\delta n\) conjugates. The uniform bound on repetitions charges each distinct algebraic root only a bounded number of times, and the same split-prime test separates all distinct roots at once. This proves (2). It uses only a Riemann sum on the fixed two-variable polynomial; discriminants of general \(P_{D,k}\) are not required.

For comparison, the direct one-variable argument already gives \(W_n\gg_\delta n^{5/2}\) when \((D,6)=1\) and \(k\le \epsilon\sqrt D\), with sufficiently small absolute \(\epsilon\). In the cell \(x_j=2\pi j/D\), use the center \(w_j=\operatorname{arcosh}(1/2+\cos(kx_j))\). These are exactly the previous grid values in permuted order. The local perturbation is now from \(\cosh(ikx_j+(k/D)w)\), and on circles of radius \(Ck/D\) it is \(O(k|w_j|/D)\); first choose \(C\) large, then \(\epsilon\) small so that \(Ck/D\ll |w_j|\), uniformly since \(|w_j|\gg D^{-1/2}\). The left-side variation is \(\gg Ck|w_j|/D\), and the disks remain disjoint both within each cell and from neighboring cells. At each root the derivative correction is \(k(z^k-z^{-k})/[D(z^D-z^{-D})]=O(k/\sqrt D)\), which can be kept below \(1/2\); here \(|z|^k\) is bounded from the cell description. The product of \(z^D-z^{-D}\) over all roots is a nonzero integer because the monic host has constant term one. These bounds give \(|\operatorname{disc} P_{D,k}|\ge(D/2)^{2D}\). The Mahler limit in this range is uniform by Lawton since the shortest nonzero integer relation between \(k,D\) has maximum norm \(D\). The one-variable zonotope bound therefore applies at \(n\ge A_\delta D\). In this smaller range, \(|D-c_*/x|=O(k^2/D)<1/4\) for small \(\epsilon\), distinguishing \(D\) by rounding and then \(k\) by monotonicity. There are \(\gg_\delta n^{3/2}\) coprime pairs in the parameter boxes \(D\asymp_\delta n\), \((D,6)=1\), \(k\asymp_\delta\sqrt n\) satisfying these restrictions: for fixed \(k\), counting \(D\) coprime to \(6k\) in its interval has error at most \(2^{\omega(6k)}\le6k\), and \(\sum_{k\le y}\varphi(k)/k\sim (6/\pi^2)y\). Their conjugates give the stated intermediate bound.

## A cubic count below the five-term threshold

For \(c=|\cos(\theta/2)|\), let
\[
 H_\triangle=\frac1{2\pi}\int_0^{2\pi}
          \operatorname{arcosh}_+\left|c-\frac1{4c}\right|\,d\theta,
 \qquad \operatorname{arcosh}_+(s)=
 \begin{cases}\operatorname{arcosh}(s)&s>1,\\0&0\le s\le1.\end{cases}
\]
The singularity at \(c=0\) is integrable. At every sufficiently large designated split prime,
\[
 W_n(\delta)\gg_\delta n^3
       \qquad\text{whenever }H_\triangle<\delta\ln2<\ln2,
       \qquad 0<H_\triangle<H_*.                                      \tag{3}
\]
Use the seven-term Laurent polynomial
\[
 F(X,Y)=(1+X)Y+(1+X^{-1})Y^{-1}-(1+X+X^{-1}).
\]
For \(X=e^{i\theta}\ne-1\), Jensen applied to \(YF\) gives
\[
 \ln M_Y(F)=\ln|1+X|+
  \operatorname{arcosh}_+\left(\frac{|1+2\cos\theta|}{2|1+X|}\right).
\]
The second term is the integrand defining \(H_\triangle\), and the first has mean zero. In the five-term polynomial defining \(H_*\), replace \(X\) by \(-XY\), a Haar-preserving torus change. This gives \((1+X)Y+(1+X^{-1})Y^{-1}-1\). Hence \(H_*\) is the mean of \(\operatorname{arcosh}_+(1/(4c))\). Both integrands vanish for \(c\ge1/4\), and the new one is strictly smaller for \(0<c<1/4\) and positive near zero. This proves the strict comparison.

The \(U\)-by-\(K\) rectangle, \(U=K^2\), has log binary support at most \((H_\triangle+o(1))UK\) in the Laurent quotient by \(F\). Here are the changes needed at the nonmonic leading coefficient. Write \(A=1+X\), \(B=1+X+X^{-1}\), and \(V=AY\). Then
\[
          V^2-BV+A(1+X^{-1})=0.
\]
Multiply every rectangular tape by \(A^{K-1}\) and reduce in this monic quadratic. The result is a pair of Laurent coefficients in \(X\) supported in \([-3K,U+3K)\), by the recurrence for \(V^j\) and the extra factor \(A^{K-1-j}\). Choose an odd prime \(M\) with \(M-1\ge U+6K\) and \(M/U\to1\) by the prime number theorem. The reduction at a primitive \(M\)-th root \(\zeta\) is injective on those two coefficients, since \(\deg\Phi_M=M-1\). Equality of the two rectangular tapes in the specialized quadratic thus implies equality in \(\mathbb Q(X)[Y]/(YF)\). The primitive polynomial \(YF\) has content one in \(\mathbb Z[X^{\pm1}]\), since \(B(-1)=-1\), so the equality holds in the Laurent quotient as well by Gauss's lemma.

The element \(A(\zeta)\) is a unit of \(\mathbb Z[\zeta]\) because \(\Phi_M(-1)=1\). Consequently the specialized quadratic in \(Y\) after division by \(A\) is monic and integral over \(\mathbb Z[\zeta]\). Its roots are distinct at every conjugate \(\xi\) of \(\zeta\). The original discriminant is \(S^2-2S-7\), \(S=X+X^{-1}\). Its zeros in \(S\) are the conjugates \(1\pm2\sqrt2\), one outside \([-2,2]\), whereas every conjugate of \(\xi+\xi^{-1}\) is in that interval. In the free basis \(\zeta^i,\zeta^iY\), \(0\le i<M-1\), the evaluation determinant has modulus at least \(M^{M-2}\). Indeed the two cyclotomic Vandermonde determinants give \(|\operatorname{disc}\Phi_M|=M^{M-2}\), and the product of the absolute differences of the two \(Y\)-roots has square equal to the absolute norm of a nonzero algebraic integer.

The same Hadamard and zonotope argument as for (2) gives log support at most
\[
 (K-1)\sum_{\Phi_M(\xi)=0}\sum_{y:F(\xi,y)=0}\ln^+|y|+O(M\ln(2K)).
\]
Each inner sum is \(\ln M_Y(F(\xi,Y))-\ln|1+\xi|\), and the second terms add to zero by the cyclotomic unit identity. The first terms sample a continuous function, including at \(-1\) where \(YF(-1,Y)=Y\). Their mean tends to \(H_\triangle\). This proves the rectangle estimate. The residue tiling used in (2) applies unchanged to \(X=T^k,Y=T^D\) with \(D/4\le k\le D/3\) and \((D,k)=1\).

Take even \(D\in[c_\delta n,2c_\delta n]\), with \(c_\delta>0\) small enough for the rectangle estimate and the uncovered sites. The coprime \(k\) in the indicated interval are odd. At \(T=-1\) the specialization equals \(F(-1,1)=1\), and its largest power \(T^{D+k}\) has coefficient one and odd exponent. There is a real root below \(-1\) by continuity. The gap from the largest exponent to the next is \(k\), so every exterior root \(z\) satisfies \(|z|^k\le6\). After shifting off the lowest Laurent exponent the polynomial is monic with constant term one. The selected root is a nontorsion algebraic integer of house at most \(6^{1/k}\); its irreducible factor therefore has degree \(\gg k\gg_\delta n\) by Dimitrov's bound. There are \(\gg_\delta n^2\) parameter pairs. Indeed, write \(D=2v\), restrict \(k\) to the odd integers in an interval of length \(\asymp_\delta n\) and \(v\) to an interval of length \(\asymp_\delta n\) so the whole rectangle in \((k,v)\) lies inside the stated inequalities. For each odd \(k\), the number of admissible \(v\) in its interval of length \(L\) is \(L\varphi(k)/k+O(2^{\omega(k)})\). The mean of \(\varphi(k)/k\) over odd \(k\) is positive by Möbius inversion, and the summed counting errors are \(O(n\ln n)\) since \(2^{\omega(k)}\le\tau(k)\).

Only finitely many primitive parameter pairs have any nontorsion specialized root at which a proper subsum of the seven terms vanishes. To prove this, first note that \(F\) is absolutely irreducible in the Laurent ring over \(\mathbb C\). The discriminant \(S^2-2S-7\) has four simple nonzero roots in \(X\) because its two distinct \(S\)-values differ from both \(2\) and \(-2\). It is not a square in \(\mathbb C(X)\). Primitivity in \(X\) then gives the claim. For a nonempty proper subsum \(G\), the Newton polygon of \(G\) is contained in that of \(F\). If \(F\mid G\), Minkowski additivity of Newton polygons would force the quotient to have polygon \(\{0\}\): any translation of the polygon of \(F\) inside itself is zero. The quotient would be constant, impossible for a proper subsum. Thus each of the finitely many \(G\) has only finitely many common torus points with \(F\), by Bézout. A common point \((u,v)=(z^k,z^D)\) with nontorsion \(z\) satisfies \(u^D=v^k\). Occurrence at two primitive pairs forces their slopes equal, since otherwise \(u\) would be torsion. Hence the pairs coincide. Removing this finite list leaves every nontorsion conjugate of each selected root with a nondegenerate signed relation.

Finally place the constant monomial of that relation on the other side. At fixed \(z\), the remaining ordered six coordinates are in \(\langle z\rangle^6\). The quantitative unit-equation theorem bounds their number absolutely, and the coordinates include \(z^k,z^D\), determining the parameter pair. Thus \(\gg_\delta n^3\) selected native roots are distinct. Each is slow by the physical rectangle estimate, so the same simultaneous split-prime reduction proves (3).
