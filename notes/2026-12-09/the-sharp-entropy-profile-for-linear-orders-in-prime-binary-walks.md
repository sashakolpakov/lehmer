# The sharp entropy profile for linear orders in prime binary walks

Let \(Q=\ln p\), \(L=\ln Q\), and let \(X_b(x)=\sum_{i<b}\epsilon_i x^i\) use independent fair bits in \(\mathbb F_p\). Write \(H_j\) for Rényi entropy of order \(1\le j\le\infty\), in nats. Fix \(0<\kappa<C\), \(a>0\), put \(b=\lceil QL^a\rceil\) and let \(\gamma\) be Euler's constant. At every sufficiently large prime, uniformly over multipliers of order \(\kappa Q\le t\le CQ\),
\[
 \frac{H_\infty(X_b(x))}{Q}\ \ge\
 \min\{1,\tfrac12\kappa e^{-\gamma}(a+\min(a,1))\}-o(1).                 \tag{1}
\]
For \(a\ge1\) the constant is sharp simultaneously for every \(H_j\). More precisely, the lower limit over eligible prime–multiplier pairs equals \(\min\{1,\kappa e^{-\gamma}(1+a)/2\}\). For \(a\ge3\) the same sharp result holds with just \(t\ge\kappa Q\), with no upper bound on the order. At a fixed linear cutoff the earlier cyclotomic upper exhibited the constant in this sharp range. Its corresponding lower argument used only a power basis and missed the summand \(1\). The estimates concern normalized entropy, including maximum atom \(p^{-1+o(1)}\) when the profile reaches one. [Earlier incremental estimate and primorial obstruction, (7)–(8)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md#pointwise-mixing-and-the-effect-of-a-linear-order-cutoff)

## The relation lattice of complete periods

For any integer \(r\ge1\) and \(k\ge2\), write \(d=\varphi(r)\). At a primitive complex root \(\zeta_r\), the collision entropy satisfies the absolute estimate
\[
 H_2(X_{kr}(\zeta_r))\ \ge\ \frac d2\left[\ln k+
         \sum_{\substack{\ell\mid r\ \mathrm{prime}\\ \ell\le k}}
                         \frac{\ln\ell}{\ell-1}-O(1)\right].             \tag{2}
\]
Take first a squarefree period \(s\) all of whose prime factors are at most \(k\), and put \(d_s=\varphi(s)\). Its coefficient grid is \(E=\bigotimes_{\ell\mid s}\mathbb Z^{\ell}\). Evaluation on one period is the integral quotient by the all-ones vector in each factor, followed by tensor product. Indeed the tensor product of the quotients has rank \(d_s\), and its image contains all powers by CRT. Within each one-prime quotient any \(\ell-1\) of the \(\ell\) coordinate vectors form a basis. The order of the grid sites in a complete period does not affect the return probability.

Write \(K\subset E\) for the relation lattice. To construct a basis order the primes increasingly. The block for \(\ell\) contains tensor products with an ordinary coordinate vector from the first \(q-1\) coordinates at every earlier prime \(q\), the all-ones vector at \(\ell\), and any standard coordinate vector at each later prime. In a single factor the all-ones vector together with its first \(q-1\) coordinate vectors gives an integral basis. Expanding the earlier factors successively shows that the blocks, followed by the products of the first \(q-1\) coordinate vectors everywhere, form a unimodular basis of \(E\). The latter products map to a basis of the quotient. Thus the blocks form an integral basis of \(K\). Each vector of the \(\ell\)-block has Euclidean norm \(\sqrt\ell\), so its Gram–Schmidt length is at most \(\sqrt\ell\). Its block has size \((s/\ell)\prod_{q<\ell,q\mid s}(1-1/q)\).

Also
\[
                 \det K=\prod_{\ell\mid s}\ell^{d_s/[2(\ell-1)]}.
\]
In fact the integer lattice in \(K^\perp\) is the tensor product of the one-prime sum-zero lattices, since the integer array on the first \(\ell-1\) coordinates at each prime determines all remaining entries by the zero-sum equations. The basis of coordinate differences at \(\ell\) has Gram determinant \(\ell\). The tensor determinant rule gives the product above, and a primitive sublattice of the unimodular integer lattice has the same covolume as its integral orthogonal complement.

The difference of two independent \(k\)-bit binomials has mass \(4^{-k}\binom{2k}{k+j}\) at \(j\). Its central mass is at most \((\pi k)^{-1/2}e^{O(1/k)}\) by Stirling. For \(j\ge1\), a successive ratio is \((k-j+1)/(k+j)\le\exp[-(2j-1)/(k+1/2)]\), by \(\ln[(1-u)/(1+u)]\le-2u\). Put \(v=k+1/2\). Summing the product majorant on \(K\) and applying Poisson summation on its span gives
\[
  \Pr(X_{ks}=X_{ks}')\le e^{O(s/k)}(\pi v)^{-d_s/2}(\det K)^{-1}
                  \sum_{z\in K^*}e^{-\pi^2v\|z\|^2}.
\]
The Gaussian sum on a lattice is at most the product of its one-dimensional Gaussian masses on the Gram–Schmidt lengths of any basis. This follows by summing the integer coefficients in reverse order and bounding each translated one-dimensional mass by its unshifted value, by Poisson summation. Use the reversed dual of the block basis, whose Gram–Schmidt lengths are reciprocals of the primal lengths. The cost in log mass for each \(\ell\)-block coordinate is \(O(e^{-c k/\ell})\). For \(\ell\le\sqrt k\) all of these together cost \(O(se^{-c\sqrt k})=O(d_s)\), since \(s/d_s\ll\ln(2k)\) by Mertens. For \(\sqrt k<\ell\le k\) their total number, by the block sizes, is
\[
 d_s\left[\prod_{\sqrt k<\ell\le k,\ \ell\mid s}(1-1/\ell)^{-1}-1\right]=O(d_s).
\]
This proves (2) on the small-prime grid, including \(s=1\) by the central binomial bound directly.

For a general period let \(s\) be the product of its distinct prime divisors at most \(k\). For every other prime keep only its basis coordinates. Prime powers cause no loss because the one-period grid at \(\ell^v\) is a direct sum of \(\ell^{v-1}\) independent \(\ell\)-site blocks: group the powers by their exponent modulo \(\ell^{v-1}\) and use the relative power basis over \(\mathbb Q(\zeta_\ell)\). Taking all these tensor products leaves \(d/d_s\) copies with independent digits in independent direct summands. The omitted digits are independent additive noise and do not decrease collision entropy. This proves (2).

## Transfer at one prime

Use the [evaluation-lattice filtration and stable-window conclusion](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md#from-an-unusually-small-increment-to-a-native-word) at a fixed large slope \(w\). Start at \(T=\lfloor b/(10(\ln L)^2)\rfloor\). The filtration gives one of the following outcomes by width \(T+\lfloor Q/w\rfloor+1\). All constants depending on fixed \(w\) may be kept fixed while \(p\) tends to infinity.

* At some such width \(B\) the minimizing lattice has full rank. Then the Fourier estimate in (7) of the earlier proof applies to \(j\) disjoint consecutive copies of that width with absolute error relative to uniform at most \((1-e^{-c_w j})^{-B}-1\). Since \(b/B\asymp(\ln L)^2\), the logarithm of one plus this error is \(o(Q)\). Extra bits cannot increase the maximum atom.
* Otherwise a positive plateau supplies a primitive polynomial \(D_0\) of degree at most \(Q/w\) whose multiples contain the minimizing subspace, and a marked irreducible factor \(P\) with \(P(x)=0\bmod p\). For either full fair word of length \(T\), its modular collision probability is at most its native one at \(P\) multiplied by \(\exp(\delta_w Q)\), with \(\delta_w\to0\). This is exactly the projected-atom comparison: the projected evaluation kernel has rank at most \(Q/w\), each of its rank-\(i\) sublattices has covolume greater than \(e^{wi}\), and the projected Fourier tilt charges its Gaussian mass, at most \((1-\exp[-e^{2w}/(4\pi e)])^{-Q/w}\). Only these properties of the plateau enter that comparison. [Relative projected-atom bound, (3)–(4)](../../solved-conjectures/research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md#bounding-each-projected-atom-relative-to-the-zero-atom)

For \(t\le CQ\), the polynomial \(T_0^t-1\), in a formal variable \(T_0\), has width at most \(T\) and coefficient norm \(\sqrt2<e^w\). Its projection in the projected kernel is necessarily zero. Thus \(P\mid T_0^t-1\); since \(p>t\) and \(x\) has exact order \(t\), necessarily \(P=\Phi_t\). Under the broader hypothesis \(t\ge\kappa Q\) at \(a\ge3\), the same conclusion follows for any positive plateau. A nonunit gives injective binary words. Every nontorsion monic unit of degree at most \(Q/w\) has native fair Shannon entropy \(\gg T(\ln L/L)^3\) by Dobrowolski and the native fair-entropy bound; this is \(\gg Q\ln L\). Either option contradicts the native Shannon upper \((1+\delta_w)Q\) on a positive plateau from (4) of the earlier work. For any remaining cyclotomic order \(r\) the degree bound gives \(r\ll Q\ln\ln(3Q)<p\), hence \(r=t\). In all positive-plateau cases under consideration \(\kappa Q\le t\ll Q\ln L\), and \(k=\lfloor T/t\rfloor\) satisfies \(\ln k=(a+o(1))\ln\ln t\) uniformly.

To apply (2), put \(Y=\ln t\). The product of the factors \(1-1/\ell\) for \(\ell\mid t,\ell>Y\) is \(1-O(1/\ln Y)\), since there are at most \((\ln t)/\ln Y\) such prime factors. Drop their nonnegative contributions to the sum in (2). In the remaining product times bracket one can insert all primes \(\ell\le Y\) at a cost bounded in absolute units of \(d\) for the constant error in (2): for the main expression inserting \(\ell\le k\) changes the normalized bracket \(J\) to \((1-1/\ell)J+\ln\ell/\ell\le J\) because \(J\ge\ln k\); inserting \(\ell>k\) simply reduces the product. For precision, first apply this monotonicity to the main expression and then subtract \(O(d)\). When \(d/t=O(1/\ln Y)\) this subtraction is \(o(t)\); when \(d/t\gg1/\ln Y\) with unbounded implied ratio the bare \(d(\ln k-O(1))/2\) already exceeds any fixed multiple of \(t\). Mertens' product and \(\sum_{\ell\le u}\ln\ell/(\ell-1)=\ln u+O(1)\) therefore give \(H_2(X_T(\zeta_t))\ge(e^{-\gamma}/2-o(1))t[a+\min(a,1)]\). For \(2T\le b\), Cauchy–Schwarz in the convolution of two consecutive independent \(T\)-site words gives \(H_\infty(X_b(x))\ge H_2(X_T(x))\). First let \(p\) tend to infinity and then \(w\) tend to infinity. This proves (1).

For attainment take primorials \(t\to\infty\) and \(X=e^{t/\kappa}/2\). The quoted Siegel–Walfisz argument supplies primes in \([X,2X]\) admitting a multiplier of order exactly \(t\); here \(t\ge\kappa Q\) and \(t/Q\to\kappa\). The covariance and discriminant estimate (8) of the earlier work gives \(H_1(X_b(x))/Q\le\kappa e^{-\gamma}(1+a)/2+o(1)\). Together with the ambient upper \(Q\) and monotonicity of Rényi entropy this proves the sharpness assertions. These linear-order examples do not satisfy the original squared-logarithmic order cutoff.

## The exact profile after any diverging number of logarithmic windows

For \(b=\lceil Qf(Q)\rceil\), suppose \(f(Q)\to\infty\) and \(\ln f(Q)/\ln\ln Q\to a\in[0,\infty)\). On the same band \(\kappa Q\le t\le CQ\) the sharp lower limit, simultaneously for all orders of Rényi entropy from one to infinity, is
\[
                  \min\{1,\tfrac12\kappa e^{-\gamma}(1+a)\}.            \tag{3}
\]
In particular \(f\) may tend to infinity arbitrarily slowly. The improvement for \(0\le a<1\) uses the lengths within the relation basis.

Let \(Y=\ln r\), \(s=\prod_{\ell\le Y}\ell\), where all products and sums indexed by \(\ell\) or \(q\) in this section run over primes. For the \(\ell\)-block in the basis above, projection off all earlier blocks acts in each earlier \(q\)-factor by orthogonal projection away from its all-ones vector. The Gram matrix for the first \(q-1\) projected coordinate vectors is \(I-\mathbf 1\mathbf 1^{\mathsf T}/q\), with leading \(j\)-minor \(1-j/q\). Their squared Gram–Schmidt lengths are therefore \(i/(i+1)\) for \(1\le i<q\), in reverse order. The triangular tensor product of the individual QR decompositions gives the lengths on the \(\ell\)-block. For a uniformly selected basis vector in that block its squared length after Gram–Schmidt is distributed as
\[
            Z_\ell=\ell\prod_{q<\ell}\frac{I_q}{I_q+1},
       \qquad I_q\text{ independent uniform on }\{1,\ldots,q-1\}.
\]
With \(h_q=\sum_{j=1}^q1/j=\ln q+\gamma+O(1/q)\), one has
\[
 \mathbb E Z_\ell=\ell\prod_{q<\ell}\left(1-\frac{h_q-1}{q-1}\right)
                \ll (\ln(2\ell))^{1-\gamma}.
\]
Indeed \(\sum_{q<\ell}\ln q/(q-1)=\ln\ell+O(1)\), and \(\sum_{q<\ell}1/(q-1)=\ln\ln(2\ell)+O(1)\). The block occupies at most an absolute multiple of \(s/[\ell\ln(2\ell)]\) positions by Mertens' product theorem. Partial summation over the primes gives \(\sum_\ell1/[\ell(\ln(2\ell))^\gamma]<\infty\). Thus **the sum of all the squared Gram–Schmidt lengths of this integral basis of \(K\) is \(O(s)\)** uniformly in the primorial. For \(z>0\), \(\ln\sum_{j\in\mathbb Z}\exp(-\pi^2 j^2/z)\ll z\), by a Gaussian integral for \(z\ge1\) and a geometric bound for \(z<1\). The reversed dual basis and the Gaussian comparison above now give, uniformly for every \(k\ge1\),
\[
 \frac{H_2(X_{ks}(\zeta_s))}{s}
 \ \ge\ \frac{\varphi(s)}{2s}\left(\ln k+\sum_{\ell\le Y}\frac{\ln\ell}{\ell-1}\right)-O(1/k).                \tag{4}
\]

For a general period \(r\), suppress the last basis site at each prime \(\ell\mid r\) exceeding \(Y\), as above; this retains a fraction \(1-O(1/\ln Y)\) of all sites. Prime-power lanes and the surviving large-prime basis coordinates form independent copies of the small-prime core \(s_0=\prod_{\ell\le Y,\ell\mid r}\ell\). Adjoining any missing prime \(q\le Y\) produces a quotient of \(q\) independent copies of that core. Deterministic images only increase collision probability, so \(H_2(X_{kqs_0}(\zeta_{qs_0}))/(qs_0)\le H_2(X_{ks_0}(\zeta_{s_0}))/s_0\). Iterating shows that the per-site collision entropy of the general period, divided by \(r\), is at least the right side of (4) times \(1-O(1/\ln Y)\), with the additive error still \(O(1/k)\). It follows that for \(r\to\infty\), \(k\to\infty\), \(\ln k/\ln\ln r\to a\), the lower limit of \(H_2(X_{kr}(\zeta_r))/r\) is at least \(e^{-\gamma}(1+a)/2\).

At the actual prime use the preceding transfer with \(T=\lfloor b/[10(\ln(2+f(Q)))^2]\rfloor\). Then \(T/Q\to\infty\). The full-rank relative-error majorant has logarithm \(O_w(T\exp[-c_w(\ln(2+f(Q)))^2])=o(Q)\). On a positive plateau \(k=\lfloor T/t\rfloor\to\infty\) and \(\ln k/\ln\ln t\to a\) uniformly throughout the fixed linear band. Equation (4) and the same modular collision comparison give (3), with sharpness by the same primorial dyads. For larger orders the earlier \(a\ge3, f(Q)=(\ln Q)^a\) proof still applies. More generally it suffices here that \(f(Q)/(\ln(2+f(Q)))^2\) divided by \((\ln Q/\ln\ln Q)^3\) tends to infinity.
