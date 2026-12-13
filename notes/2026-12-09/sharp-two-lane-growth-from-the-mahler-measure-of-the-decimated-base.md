# Sharp two-lane growth from the Mahler measure of the decimated base

Let \(\gamma\) be an algebraic unit with \(s=\ln M(\gamma)>2\), and let \(\alpha\in\mathbb Q(\gamma)\) be nonzero with \(\alpha\ne\pm\gamma^j\) for every integer \(j\). Write \(A=S_m(\gamma)\) for the ordinary binary sums on its first \(m\) powers. At each \(m\ge1\), uniformly in the degrees and in the field elements,
\[
 \frac1m\ln|A+\alpha A|
 \ \ge\ \ln(2+\sqrt2)-(\pi\mathrm e\,s+4)e^{-s}.                       \tag{1}
\]
Here \(\mathrm e\) is the base of the natural logarithm. A lattice of relations of small covolume can account for one rational function linking the two lanes. The remaining relations identify only a controlled number of distinct formal outputs in each native fiber.

## Determinants of scalar and paired relations

Identify a polynomial of degree \(<j\) with its coefficient vector in \(\mathbb R^j\), using Euclidean volume for lattice determinants in their actual spans. Let \(D\) be the monic minimal polynomial of \(\gamma\), of degree \(d\). Every rank-\(k\) sublattice of
\[
                    L_j=\{P\in\mathbb Z[T]_{<j}:D\mid P\}
\]
has determinant at least \(\exp(ks)\). Indeed, factor \(D(T)=\prod_\rho(T-\rho)\) over \(\mathbb C\). For each \(|\rho|<1\) replace \(T-\rho\) by \(1-\bar\rho T\). The resulting real polynomial \(D_0\) has \(|D_0(0)|=M(\gamma)\) and \(|D_0|=|D|\) on the unit circle. By Parseval, replacing \(D H_i\) by \(D_0 H_i\) preserves all inner products of a lattice basis. The quotients \(H_i\) are integral by monicity. By unimodular integer row operations on the \(H_i\), arrange their first nonzero coefficients at distinct increasing indices. The minor of the coefficient vectors \(D_0H_i\) on these pivot indices is triangular, and its diagonal entries have absolute value at least \(M(\gamma)\). Cauchy–Binet bounds the volume from below by this minor in absolute value. [Related reflected pivot estimate](how-much-of-the-common-mahler-measure-survives-one-power-of-the-sparse-return-gcd.md)

At width \(j\) let
\[
 \Lambda_j=\{(P,Q)\in(\mathbb Z[T]_{<j})^2:P(\gamma)+\alpha Q(\gamma)=0\}.
\]
For \(j\ge d\),
\[
                         \det\Lambda_j\ge e^{(j-d)s}.                     \tag{2}
\]
The first-coordinate sublattice \(\{(P,0):P\in L_j\}\) is primitive in \(\Lambda_j\) and has rank \(j-d\). Take the quotient by orthogonal projection off its span. The further projection onto the second coordinate is injective on the quotient's span, because the kernel of this coordinate projection on the original rational relation space is precisely the span of \((L_j,0)\). The image of the quotient lattice under this contraction is integral and has determinant at least one. The orthogonal quotient itself therefore has determinant at least one. Multiplying by the first-coordinate determinant proves (2).

There is also a constant \(C_{\alpha,\gamma}\ge1\) such that for every \(j\ge d\) the rational span of \(\Lambda_j\) has a spanning set of integral lattice vectors of length at most \(C_{\alpha,\gamma}\). Include all fitting shifts of \((D,0),(0,D)\). After reducing both coordinates modulo \(D\), the residual relation space is spanned by \(d\) fixed pairs \((-R_i,T^i)\), \(0\le i<d\), with \(R_i\in\mathbb Q[T]_{<d}\) chosen so that \(R_i(\gamma)=\alpha\gamma^i\). Clear their fixed denominators. These vectors suffice at every width and give the asserted length bound.

## The part of the relation lattice with slopes below \(s/2\)

Take \(1\le w<s/2\). In the Euclidean lattice filtration of \(\Lambda_j\), let \(V_j\) be the rational subspace through the last slope \(\le w\), with \(V_j=0\) if there is none. Thus \(\det(\Lambda_j\cap V_j)\le e^{w\dim V_j}\); every rank-\(k\) quotient by a primitive kernel in this low lattice, with the quotient Euclidean metric, has determinant at most \(e^{wk}\). Every nonzero rank-\(k\) sublattice of the orthogonal image \(\Gamma_j\) of \(\Lambda_j\) off \(V_j\) has determinant \(>e^{wk}\). These are the lower convex polygon filtration properties, applied in the span of \(\Lambda_j\). Both zero-padding and simultaneous multiplication by \(T\) carry \(V_j\) into \(V_{j+1}\). In fact composing either isometry on the low lattice with orthogonal projection off \(V_{j+1}\) gives a contracted image of a low-lattice quotient. A positive-rank image would violate the two determinant inequalities. [Filtration, quotients and padding](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#following-the-congruence-lattice-as-the-word-grows)

At any width \(t\), the polynomial pairs in \(V_t\) have rank at most one over \(\mathbb Q(T)\). Otherwise take two independent rational pairs in \(V_t\). For every \(j\ge t\) their shifts by \(T^i\), \(0\le i\le j-t\), are \(2(j-t+1)\) rationally independent vectors in \(V_j\). Thus \(\operatorname{rank}\Gamma_j\le2(t-1)\). For \(j\ge d\) project the bounded-length spanning set above and take a linearly independent subset spanning \(\Gamma_j\) over \(\mathbb Q\). Hadamard's inequality gives \(\det\Gamma_j\le C_{\alpha,\gamma}^{2(t-1)}\), since their integral span is a sublattice of full rank. Factoring the determinant at \(V_j\) and applying (2) gives
\[
                  e^{(j-d)s}\le C_{\alpha,\gamma}^{2(t-1)}e^{2jw}.
\]
Letting \(j\) grow for these fixed field elements contradicts \(2w<s\). This passage uses no uniform size bound on \(C_{\alpha,\gamma}\).

If \(V_m\ne0\), it contains a lattice pair \((P_0,Q_0)\) with \(Q_0(\gamma)\ne0\). Otherwise both coordinates of every lattice pair evaluate to zero. Choose a coordinate that is nonzero on the common rational-function line. Projection onto this coordinate is injective on the rational space \(V_m\) and hence on its real span. It sends the low lattice to a sublattice of \(L_m\) of the same positive rank, say \(k\). The scalar determinant bound would give \(e^{ks}\le\det(\Lambda_m\cap V_m)\le e^{kw}\). This is impossible. With such a pair put \(f=-P_0/Q_0\); then \(f(\gamma)=\alpha\), and all pairs in \(V_m\) satisfy \(P+fQ=0\) as formal identities. The function \(f\) is neither zero nor a signed Laurent monomial under the hypotheses of (1).

## Bounding each fiber

All binary pairs with one given native endpoint lie in a translate of \(\Lambda_m\). After projection off \(V_m\) they lie in a translate of \(\Gamma_m\) inside a ball of squared radius \(m/2\), by centering all \(2m\) bits at \(1/2\). When \(V_m\ne0\), two such words with the same projection have the same formal endpoint in \(S_m(T)+f(T)S_m(T)\), since their integral difference lies in \(V_m\). Thus the number of distinct formal endpoints in this fiber is at most the number of projected lattice points in the ball. When \(V_m=0\) this last number bounds the number of input words in the fiber directly.

The lattice \(e^{-w}\Gamma_m\) is weakly stable, meaning that all sublattice determinants are at least one. The weakly stable Gaussian bound, the fact that the centered translate maximizes Gaussian mass, and the scale \(\sigma^2=e^{2w}/(4\mathrm e w)\) give the following upper bound on the number of points:
\[
 \exp\!\left(\frac{\pi m}{2\sigma^2}\right)
 \left(1-\exp[-e^{2w}/(2\mathrm e\sigma^2)]\right)^{-\operatorname{rank}\Gamma_m}
 \ \le\ \exp\!\left[m(2\pi\mathrm e\,w+4)e^{-2w}\right].
\]
Here the rank is at most \(2m\) and \(-\ln(1-e^{-2w})\le2e^{-2w}\). If the ball center lies outside the affine lattice span, project it onto that span to get an upper bound. [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19) · [Projected Gaussian fiber estimate](what-a-failure-on-every-fifth-position-forces-at-the-same-prime.md#fiber-size-on-the-original-lanes)

For \(V_m\ne0\), the formal two-lane count is at least \((2+\sqrt2)^m\) by the delayed-bit inequality. Its formal output determines its native evaluation because \(Q_0(\gamma)\ne0\). For \(V_m=0\) start with the \(4^m\) input words. Dividing in either case by the fiber upper bound and letting \(w\) increase to \(s/2\) proves (1). [Formal delayed-bit inequality, (2)](the-sharp-expansion-of-two-binary-lanes-at-square-root-strides.md#an-indeterminate-and-one-rational-function)

## Consequence for varying strides at primes

Put \(m=\lfloor(\log_2 p)/r\rfloor\). The unweighted signed-host sieve costs at most \(3^{4m}(\ln(2X))^{O(1)}\) primes in a dyad \([X,2X]\) at one stride \(r\ge2\). At all remaining primes, every mark of order \(>2(rm)^2\) with a noninjective two-lane addition has a nontorsion lift \(\alpha\) preserving both lane counts and satisfying \(\mathbb Q(\alpha)=\mathbb Q(\alpha^r)\). In particular \(s=\ln M(\alpha^r)=r\ln M(\alpha)\). If its degree \(d\ge2m-1\), any two rational slope presentations have cross product of degree at most \(2m-2\), so the entire formal two-lane partition transfers from one presentation and gives the exact \((2+\sqrt2)^m\) lower bound. [Sieve and large-degree branch](the-sharp-expansion-of-two-binary-lanes-at-square-root-strides.md#transfer-from-a-prime-to-the-two-counts)

If \(d<2m-1\), the uniform form of Dobrowolski's bound gives \(s\ge c r(\ln\ln m/\ln m)^3\) for \(m\) sufficiently large, including bounded degrees by adjusting the absolute constant. Also \(\alpha\ne\pm(\alpha^r)^j\) by nontorsion. Hence whenever \(m\to\infty\) and \(r(\ln\ln m/\ln m)^3\to\infty\), every such noninjective mark satisfies
\[
      |S_m(x^r)+xS_m(x^r)|\ \ge\ (2+\sqrt2-o(1))^m .
\]
The sumset at the injective marks has exactly \(|S_m(x^r)|^2\) elements. Thus the original inequality with exponent \(\log_2(2+\sqrt2)-o(1)\) holds for every eligible mark outside the given exceptional set. A union over all admissible strides in a dyad costs only a further \(O(\ln X)\) factor times the worst sieve bound for those strides. The exact bound with no vanishing loss at these shorter strides is a separate question. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)
