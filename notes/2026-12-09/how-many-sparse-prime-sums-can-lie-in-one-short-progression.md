# How many sparse prime sums can lie in one short progression

Let \(F\) be the primitive irreducible integer polynomial of a nonzero nontorsion algebraic number \(\alpha\), \(d=\deg F\), \(H=\ln M(F)\), and \(F(x)=0\bmod p\) with \(x\ne0\). Let \(P\) be any translated additive progression of rank \(r\ge0\) and parameter volume \(V\) in \(\mathbb F_p\). Rank zero means one point. Suppose \(\alpha\) has at least \(r+1\) conjugates on pairwise distinct lines in the multiplicative group modulo roots of unity tensored with \(\mathbb Q\). Concretely, for two selected conjugates \(\lambda,\mu\), the only integers \(a,b\) for which \(\lambda^a\mu^b\) is a root of unity are \(a=b=0\).

Let \(B_{n,k}(x)\) be the set of all sums of at most \(k\ge1\) signed powers on sites \(0,\ldots,n-1\); repetitions are allowed. If
\[
          d\ln\big(k(r+2)(r+1)!V\big)+(n-1)H<\ln p,                   \tag{1}
\]
then
\[
        |B_{n,k}(x)\cap P|\le C_{r,k},\qquad
        C_{r,k}\le\exp\!\big(C m^5\ln(2m)\big),\quad
        m=1+k(r+1),                                                    \tag{2}
\]
for an absolute \(C\). In fact the same bound counts all ordered signed tuples hitting \(P\) with no nonempty zero subsum at \(\alpha\), including their signs and their lengths through \(k\). If \(\alpha\) has a positive real conjugate, every all-positive tuple qualifies. These bounds are uniform in all steps, translates, primes and coefficients of \(F\) satisfying the stated hypotheses.

The line condition can be tested through powers. Let \(d_*=\min_{b\ge1}[\mathbb Q(\alpha^b):\mathbb Q]\). Raising to an exponent that kills all torsion ratios of conjugates shows that \(d_*\) is the number of conjugate classes modulo torsion ratios. All conjugates have equal positive absolute logarithmic height, so a multiplicative dependence between two of them modulo torsion requires equal absolute exponents. Each multiplicative line comprises at most two of the classes, paired by inversion. Thus \(d_*>2r\) suffices. In particular sufficiently small positive \(H\) suffices for each fixed \(r\). Indeed for \(b\) realizing \(d_*\), the relative norm \(\delta\) of \(\alpha\) down to \(\mathbb Q(\alpha^b)\) has degree at most \(d_*\), is nontorsion by \(\delta^b=(\alpha^b)^{d/d_*}\), and satisfies \(\ln M(\delta)\le H\) by the height product inequality. Northcott finiteness now applies in every bounded degree.

## Counting the tuples

Choose an integer coordinate column \((1,t_1,\ldots,t_r)\) in \(P\) for each hit, whether or not it has several representations. Among any \(r+2\) hit tuples these columns admit an integral dependence of one-norm at most \((r+2)(r+1)!V\), by taking minors on a minimally dependent subset. For each tuple let \(U_i\) be its signed polynomial. The dependence with coefficients \(c_i\) has \(\sum c_i=0\) and \(\sum c_i U_i(x)=0\). Its polynomial has degree at most \(n-1\) and one-norm at most \(k(r+2)(r+1)!V\). Either this polynomial is identically zero or the resultant bound (1) forces it to vanish at \(\alpha\). Thus it vanishes at every conjugate. The vectors \((1,U_i(\lambda_1),\ldots,U_i(\lambda_{r+1}))\), over the selected conjugates, all lie in a space of dimension at most \(r+1\). This reasoning also works when there are fewer than \(r+2\) hits. The empty hit set needs no argument. [Determinant transfer for original powers](a-logarithmic-visit-bound-for-power-steps-in-every-fixed-rank-progression.md#lifting-the-coordinate-relations-on-each-interval)

There is a fixed nontrivial affine equation on these vectors. Some nonconstant coefficient is nonzero. Discard zero coefficients and fix a sign pattern of length \(l\le k\). The equation becomes
\[
        c_0+\sum_{j:\,c_j\ne0}\sum_{a=1}^l c_j\epsilon_a
                         \lambda_j^{i_a}=0 .                           \tag{3}
\]
Omit the constant term when it vanishes. For each solution, partition the labeled terms into inclusion-minimal vanishing subsums. Divide each block by a pivot term. The tuples of power ratios for a block lie in a multiplicative group of rank at most \(l\), since all of them are monomials in the \(l\) integer exponent variables with fixed bases. Fixed numeric coefficients are retained in the linear equation. The nondegenerate unit equation in \(v\) ratios has at most \((8v)^{4v^4(v+l+1)}\) solutions (in one ratio it fixes that ratio). This applies even if the orbit of the ratios has lower rank. Summing logarithms over blocks costs \(O(m^5\ln(2m))\) since the sum of the block sizes is at most \(m\) and \(l\le m\). The choices of partitions, signs and lengths cost only \(O(m\ln(2m))\) in the logarithm. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/92f49bf5-bb0c-4d6e-a1b5-1022e0f59195/Duke5.pdf#page=27)

For a tuple having no nonempty native zero subsum, no block can consist entirely of powers at one conjugate without the constant. Such a block would give \(\sum_{a\in I}\epsilon_a\lambda_j^{i_a}=0\), and hence the same relation at \(\alpha\). For every exponent term in a block we can therefore read its ratio either to the constant or to a term at a different conjugate. A ratio to a constant determines the exponent, since the base is nontorsion. Specifying \(\lambda_j^{i_a}/\lambda_h^{i_c}\) at two distinct selected lines uniquely determines both integer exponents, by multiplicative independence. This also covers \(a=c\). Thus the counted ratio data uniquely recover all exponents. For any tuple with a native zero subsum, delete that subsum. Its modular contribution vanishes too by integral divisibility by \(F\). Repetition leaves the same endpoint represented by a shorter tuple with no native zero subsum, or the empty tuple. This proves the endpoint assertion (2).

## A covering lower bound for sparse binary endpoints

Suppose \(n\le\operatorname{ord}_p(x)\). Of the \(n^k\) ordered all-positive tuples, at most \(2^k n^{k-1}\) have a nonempty native zero subsum. For each nonempty set of slots, fix all but one and solve for the last power, which is unique by nontorsion. At most \(\binom{k}{2}n^{k-1}\) tuples repeat a site. At \(n\ge2(2^k+k^2)\), at least \(n^k/2\) tuples therefore give ordinary binary sums of exactly \(k\) different sites without cancellation. Applying (2) at rank zero bounds their multiplicity at any single endpoint by \(C_{0,k}\). Hence they produce at least \(n^k/(2C_{0,k})\) distinct endpoints. Any collection of admissible rank-\(r\) progressions that covers proportion \(\tau\) of these distinct endpoints must contain at least
\[
                         \frac{\tau n^k}{2 C_{0,k}C_{r,k}}             \tag{4}
\]
progressions. In particular for fixed \(r\), \(k=o((\ln n/\ln\ln n)^{1/4})\), and fixed \(\tau>0\), this is \(n^{(1-o(1))k}\) under (1). The same covering conclusion for a fixed fraction of the whole exact-\(k\) binary layer follows from its larger total size and the uniform bound (2). The exponent range follows by dividing \(O_r(k^5\ln(2k))\) by \(k\ln n\). It still falls short of a uniform exponential bound in \(n\).

The number of multiplicative lines matters even for two positive terms. Take \(\alpha=(3+\sqrt5)/2\), an algebraic unit with two inverse conjugates and least power degree two. For \(n=2m+1\), the words on sites \(m-j,m+j\), \(1\le j\le m\), evaluate to
\[
               x^m(\alpha^j+\alpha^{-j})\pmod p .
\]
The integer traces are strictly increasing and at most \(2\alpha^m\). At every reducing prime larger than that bound they give \(m\) distinct sums in one rank-one progression of volume at most \(1+\lceil2\alpha^m\rceil\). Taking \(n\) odd of size \((\ln p)/(4\ln\alpha)+O(1)\) meets (1) for all sufficiently large such primes. This shows that merely requiring \(d_*>r\) would fail for the distinct-value bound. In this example the two conjugates are on one multiplicative line.

## A union covering the full binary support

Maintain the marked-root and distinct-line hypotheses above and (1). Let \(U\) be a union of \(J\ge1\) translated progressions of rank at most \(r\) and parameter volume at most \(V\). They may overlap. For any nonempty \(A\subseteq\mathbb F_p\), put
\[
   \tau=\frac{|A\cap U|}{|A|},\qquad
   \Phi(A)=\frac{1}{n|A|}\sum_{i<n}|(A+x^i)\setminus A|.
\]
Let \(\gamma_k\) be the probability that \(k\) independent uniform indices give an all-positive tuple with a nonempty zero subsum at \(\alpha\). Then
\[
       (1-\gamma_k)\tau\le k\Phi(A)+\frac{J C_{r,k}}{n^k},
                \qquad \gamma_k\le (2^k-1)/n.                          \tag{5}
\]
A positive real conjugate gives \(\gamma_k=0\). To prove the general bound on \(\gamma_k\), prescribe a nonempty set of slots and fix every index but one in it, as well as all other slots. Its last index is determined if it exists, since the powers of \(\alpha\) are distinct.

Start a path at any point of \(A\cap U\) and add the \(k\) independent positive steps. Give each starting point unit mass and average over the paths. The mass of paths whose step tuple has no native zero subsum is \((1-\gamma_k)|A\cap U|\). For each fixed tuple, the number of starting points whose path first exits \(A\) at step \(j\) is at most \(|(A+x^{i_j})\setminus A|\), by translating the position just before that step. Upon averaging, the total mass lost through exits is at most \(k|A|\Phi(A)\). For each final point \(z\in A\), a surviving tuple runs backwards to a start in \(U\), so its displacement belongs to \(z-U\). This is a union of at most \(J\) admissible progressions, with translates and steps reflected. By (2) at most \(J C_{r,k}\) uncancelled ordered tuples can reach this \(z\) from \(U\); each tuple fixes its own start. Summing over \(z\) proves (5). In particular the cancellation cost is paid once for the union, even if the progressions were selected after seeing \(A\).

Take \(A=S_n(x)\), the uniformly counted distinct binary endpoints, and \(h=n^{-1}\ln|A|\). Its [binary support boundary estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-binary-support-itself-is-a-small-cut-in-the-power-cayley-graph.md) gives \(\Phi(A)\le h/(2\ln2)\). Hence
\[
          J\ \ge\ \frac{n^k}{C_{r,k}}\,
                    \big[(1-\gamma_k)\tau-kh/(2\ln2)\big]_+ .         \tag{6}
\]
For fixed \(r\), \(\tau\) bounded below, \(kh=o(1)\) and
\(k=o((\ln n/\ln\ln n)^{1/4})\), this requires \(J\ge n^{(1-o(1))k}\), provided (1) holds at that same \(k\). Indeed \(\gamma_k=o(1)\) and \(\ln C_{r,k}=o(k\ln n)\). This covers a fraction of *all distinct endpoints*, with no hypothesis on the fraction coming from sparse words. Along any original-width sequence with \(n\asymp\ln p\), order at least a fixed positive multiple of \(n\), and \(h\to0\), the [all-prime marked inverse](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md) supplies a nontorsion unit with \(H=o(1)\) and \(d=o(n)\). Here the fair collision exponent is at most \(nh\), and the rank term at stride one gives the degree bound. The relative-norm argument above supplies the required conjugate lines for every fixed \(r\). In particular when \(d\ln((r+2)(r+1)!V)\le(\ln p)/4\), one can take *any* \(k\) in the preceding range also satisfying \(k\le\exp((\ln p)/(4d))\) and \(kh=o(1)\). All these restrictions permit \(k\to\infty\) arbitrarily slowly.

## Weighted spectral concentration on a union

Use counting measure on \(\mathbb F_p\) and let \(\tau_v f(z)=f(z-v)\). In slot \(j\) prescribe a sign \(\epsilon_j\) and arbitrary complex coefficients \(c_{j,i}\) on \(0\le i<n\). Define
\[
     K_j=\sum_{i<n}c_{j,i}\tau_{\epsilon_jx^i},\qquad
     D_{r,k}=\exp\!\big(C[1+(r+1)k]^5\ln(2+2(r+1)k)\big)
\]
with an absolute \(C\). The following bounds require (1) at length \(k\), with the same conjugate-line hypothesis and arbitrary union \(U\) as in (5):
\[
       \big\|1_U K_1\cdots K_k\big\|_{2\to2}
                      \le \sqrt J\,D_{r,k}\prod_{j=1}^k\|c_j\|_2 .    \tag{7}
\]
Here \(1_U\) multiplies by the indicator of the union. No normalization or positivity of the coefficients is needed.

First restrict the tuple sum to rows with no nonempty native zero subsum. For \(g\) supported on \(U\), a coordinate \(z\) of the adjoint applied to \(g\) sums over tuples with displacement in \(U-z\). Thus at most \(J C_{r,k}\) terms occur there. Cauchy–Schwarz for this sum, followed by summation over \(z\), bounds its squared norm by
\[
   J C_{r,k}\sum_{(i_j)}\prod_j |c_{j,i_j}|^2
                        \sum_z |g(z+\textstyle\sum_j\epsilon_j x^{i_j})|^2
       =J C_{r,k}\,\|g\|_2^2\prod_j\|c_j\|_2^2 ,
\]
where the unrestricted tuple sum is an upper bound. This proves the restricted version. The same proof applies to any nonempty subset of the slots with its own prescribed signs; the empty-slot operator is the identity.

For all tuples, bound the absolute value of their operator on \(f\) by the sum of nonnegative operators on \(|f|\), indexed by decompositions of the slots into disjoint inclusion-minimal native zero subsums and an uncancelled remainder. Every tuple admits such a decomposition. Each zero block of size \(l\ge2\) has zero prime displacement, by primitive integral divisibility. Dividing by its first term gives a nondegenerate unit equation in \(l-1\) powers of \(\alpha\), each at an exponent difference. The same [Amoroso–Viada bound](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27) gives at most \(\exp(C l^5\ln(2l))\) possibilities for these differences, since their group has rank at most \(l-1\) and \(\alpha\) is nontorsion. For \(l=2\) only one difference is possible. For any specified differences \(t_j\), the resulting scalar mass on the block \(I\) is at most
\[
          \sum_b\prod_{j\in I}|c_{j,b+t_j}|
           \le\prod_{j\in I}\|c_j\|_l\le\prod_{j\in I}\|c_j\|_2 ,
\]
by extending coefficients by zero and using Hölder. Multiply these scalar factors by the restricted operator bound on the remainder. The sum of the block sizes is at most \(k\), and the number of decompositions is at most \((k+1)^{k+1}\). Their costs and the bound for the remainder fit in \(D_{r,k}\), proving (7). If the slots can use either sign with independent coefficient vectors \(c_j^+,c_j^-\), expansion gives (7) with \(\|c_j^+\|_2+\|c_j^-\|_2\) in place of \(\|c_j\|_2\).

In particular let \(K\) denote a single such convolution with one prescribed sign and weights \(c_i\). For a unit vector \(f\) whose additive Fourier frequencies all satisfy \(|\widehat K|\ge a>0\), the finite Fourier transform gives \(f=K^k g\) with \(\|g\|_2\le a^{-k}\). Thus
\[
                \|1_U f\|_2^2
                  \le J D_{r,k}^2\,(\|c\|_2^2/a^2)^k .               \tag{8}
\]
For a symmetric walk with weights \(c_i/2\) at each sign the same estimate holds. In particular if \(c\) is a probability law, one can substitute the effective number \(1/\sum_i c_i^2\) of sampled sites for \(n\) in the uniform-walk spectral bound. For uniform \(c_i=1/n\), any \(a\ge n^{-1/2+\varepsilon}\) and \(k=o((\ln n/\ln\ln n)^{1/4})\) under (1) at fixed \(r\), the right side is \(J n^{-(2\varepsilon-o(1))k}\). If \(a\ge n^{-o(1)}\), a fixed fraction of the squared mass of even one such vector requires \(J\ge n^{(1-o(1))k}\). The [smaller-rank short-walk bound](how-often-a-short-power-walk-can-enter-a-progression-of-smaller-rank.md) also works when some of the required multiplicative lines coincide, with its separate conjugacy and length hypotheses.

## The directed walk killed when it exits the union

There is a different spectral exponent for the positive directed walk \(K=n^{-1}\sum_{i<n}\tau_{x^i}\). Let \(b\) be the smallest number of terms in a nonempty all-positive zero sum of native powers \(\alpha^i\) with \(0\le i<n\), allowing repetitions. Set \(b=\infty\) if no such sum exists and \(\lfloor k/\infty\rfloor=0\). Nontorsion gives \(b\ge3\): two terms summing to zero would give a power equal to \(-1\). For the spectral radius of \(K_U=1_U K1_U\), under (1) and the same conjugate-line hypothesis,
\[
          \rho(K_U)\ \le\
           (J D_{r,k})^{1/k}\,n^{-1+\lfloor k/b\rfloor/k}.            \tag{9}
\]
This is an estimate for the eigenvalues of the killed operator itself. The operator need not be self-adjoint.

Fix a final point \(z\in U\). As in (7), partition a tuple into minimal native zero blocks and one uncancelled remainder. A zero block of size \(l\) has at most \(\exp(C l^5\ln(2l))\,n\) possibilities: after the ratios determine its exponent differences, only its translation remains free. At most \(\lfloor k/b\rfloor\) such blocks occur. They have zero displacement modulo \(p\), and (2) bounds the number of possibilities for the remainder if the path is to start in \(U\), because its displacement must belong to \(z-U\). An empty remainder gives one choice. Every full tuple determines its starting point. Summing over decompositions gives at most \(J D_{r,k}n^{\lfloor k/b\rfloor}\) labeled paths reaching \(z\) from \(U\), even allowing intermediate exits. Killing can only decrease this count. Since each tuple has mass \(n^{-k}\), this bounds the row sums of \(K_U^k\). Taking the \(k\)-th root proves (9) without a normality assumption. All step indices are counted with their original multiplicities.

For fixed \(r\), suppose \(k\to\infty\), \(k=o((\ln n/\ln\ln n)^{1/4})\), \(\ln J=o(k\ln n)\), and (1) holds at that \(k\). Then
\[
              \rho(K_U)\le n^{-1+1/b+o(1)}
                               \le n^{-2/3+o(1)} .                    \tag{10}
\]
At a source with a positive real conjugate the upper bound is \(n^{-1+o(1)}\). For the slow original-width sequences discussed after (6), all the bounds in (10) apply with \(b\) taken at their marked native source as long as the stated budget on \(V\) and \(k\) holds. A polynomial number of progressions satisfies the requirement on \(J\) for every such growing \(k\). In particular a polynomial-sized subset of the prime field can be tested as a union of points at \(r=0\), requiring only one nontorsion conjugate. These conclusions concern killing on the indicated subsets, without an assertion about the unrestricted directed spectrum.

The exponent \(2/3\) in the marked-source class is sharp at the actual natural width. Use \(F(T)=T^3+T+1\), irreducible by the rational-root test. Its derivative is positive on the real line. Its real root lies between \(-1\) and \(-1/2\), so the other two roots form a conjugate pair of modulus \(|\alpha|^{-1/2}>1\), with \(0<H=-\ln|\alpha|<\ln2\). All three are nontorsion units. Take \(n=\lceil\log_2 p\rceil\) at any sufficiently large prime with a root \(x\) of \(F\). At rank zero the determinant budget (1) holds for all \(k\) in the range of (10), because \(d=3\) is fixed and \(H<\ln2\). Put
\[
 U=\{0\}\ \cup\
      \{x^t,\ x^t+x^{t+1}:0\le t<n-3\}.
\]
This uses \(O(n)\) singletons. From zero there are at least \(n-3\) labeled three-step returns staying in \(U\), obtained by taking the exponents \(t,t+1,t+3\) in that order. Consequently \((K_U^3)_{0,0}\ge(n-3)/n^3\). Repeating such loops yields \(\rho(K_U)\ge(n-3)^{1/3}/n\) even if some intermediate residues or generators coincide. Chebotarev in the fixed splitting field gives a positive proportion of split primes in every sufficiently large dyad. The [fixed-source norm and shifted-prime divisor sieve](../../solved-conjectures/research/lehmer-mahler-measure/when-periodic-signs-detect-dense-zero-subsets-of-geometric-powers.md) deletes \(o(X/\ln X)\) primes on \(X<p\le2X\) to ensure that every reducing root has order greater than \(\sqrt p\). This gives matching exponents there. The example has fixed positive measure.

More generally, a fixed source with a positive zero template of minimal finite arity \(b\) and fixed width \(w\) has the lower bound \((n-w+1)^{1/b}/n\) on \(O_b(n)\) sites. Take all intermediate points of all translates of the prescribed ordered \(b\)-step loop. When the rank-zero upper bound in (10) applies, it matches this lower exponent. For the symmetric walk with mass \(1/(2n)\) at each signed generator, the set \(\{0,x^0,\ldots,x^{n-1}\}\) always supplies \(n\) labeled two-step loops, giving \(\rho\ge1/(2\sqrt n)\). The absence of such two-step returns among the native positive directions accounts for the stronger exponent in (10).

At the slow original-width marks in (6) the same argument gives the stronger rate \(\rho(K_U)\le n^{-5/6+o(1)}\). Indeed any positive native zero of at most five terms would reduce to a nonzero integer polynomial relation of coefficient one-norm at most five and span below \(n\). The [all-prime cost-five exclusion and cost-six classification](../../solved-conjectures/research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md) would then force the fair min-entropy to be a positive fraction of \(n\), contrary to \(h\to0\). For variable \(n\asymp\ln p\) use any shorter fixed-comparability prefix \(\lceil c\ln p\rceil\le n\) with \(c>0\) fixed: its support is at most \(|S_n|\), its order cutoff holds and the relation still has span bounded by a fixed multiple of that prefix. Thus \(b\ge6\) for all sufficiently large marks on the sequence. Outside the two exceptional cost-six families in the cited classification, \(b\ge7\) gives \(\rho(K_U)\le n^{-6/7+o(1)}\) under the same union and width hypotheses. The cubic example attains the general marked-source exponent, while its positive fixed height keeps it outside this slow-sequence conclusion.
