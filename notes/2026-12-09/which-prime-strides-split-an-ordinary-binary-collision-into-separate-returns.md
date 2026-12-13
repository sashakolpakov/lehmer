# Which prime strides split an ordinary binary collision into separate returns?

Put \(n=\lfloor\log_2p\rfloor\), and let \(c_j(y)\) be the collision probability of two independent fair binary words on the first \(j\) powers of \(y\) modulo \(p\). Choose a high-order base, \(\operatorname{ord}_p(y)>p^{1/3}\), and write \(E=-\log_2 c_n(y)\). Work on sequences with \(E=o(n)\), including every hypothetical sequence with \(|S_n(y)|=p^{o(1)}\).

At a prime stride \(q\le n\), condition two words on having the same **ordinary endpoint at the original width**. Let \(P_q\) be the probability that they also have equal sums on each separate residue class of positions modulo \(q\). There is a density-one set of primes, independent of the chosen sequence of bases, on which each such base admits an integer \(1\le s\le\lceil E\rceil\) and a nontorsion algebraic unit of degree \(d\le\lceil E\rceil\) and log Mahler measure \(H>0\) with the following properties.

* At every prime \(q\mid s\), \(P_q=1\) and \(c_n(y^q)\ge(1-p^{-1+o(1)})c_n(y)\).
* At every prime \(q\nmid s(p-1)\), write \(m_i=\#\{0\le j<n:j\equiv i\pmod q\}\). Then
\[
   c_t(y^q)\le e^{-t I(qH)}+p^{-1+o(1)}\quad(1\le t\le n),\qquad
   P_q\le (1+o(1))2^E e^{-n I(qH)},                                   \tag{1}
\]
where \(I(h)=z\operatorname{arctanh}z-h\), \(z=\sqrt{1-e^{-2h}}\). This increasing function tends to \(\ln2\) as \(h\to\infty\). In particular \(qH\to\infty\) gives \(P_q=p^{-1+o(1)}\) and \(|S_n(y^q)|=p^{1-o(1)}\). Within the original tape **every individual class** of length \(m_i\to\infty\) has \(2^{(1-o(1))m_i}\) or more possible sums.

The two estimates describe which strides retain the original collisions under separation into classes. At strides with \(qH\to\infty\), testing \(P_q>1/2\) determines the prime divisors of \(s\) among the tested primes coprime to \(p-1\). No algebraic source needs to be specified in measuring \(P_q\); independence gives the exact formula
\[
                P_q=\frac{\prod_{i=0}^{q-1} c_{m_i}(y^q)}{c_n(y)}.       \tag{2}
\]
Indeed separate collisions imply the full collision. Multiplication by \(y^i\) does not change a class collision probability. These tests concern all pairs of words including identical pairs.

## A single short return labels the base and all the strides

For a dyadic interval \([X,2X)\) put \(L=\ln(2X)\) and range both input widths \(w,t\) over all positive integers up to \(2\log_2(2X)\). Take independent differences \(F,G\) of two fair pairs, of widths \(w,t\) respectively. For \(F\ne0\), trim its initial monomial and normalize its leading sign. Its remaining irreducible factors are monic with constant term a unit. Let \(F_0\) be the product of its distinct factors, with discriminant taken as one in degrees zero and one. For \(G\ne0\) form the product \(D\) of the distinct factors that do not divide \(G(T^q)\) in characteristic zero. Omit identically zero inputs from the following resultant statistic. The nonzero integer \(R=\operatorname{Res}(D,G(T^q))\), including \(R=1\) for the empty product, satisfies
\[
           \ln |R|\le (w-1)\ln t+q(t-1)(\ln w)/2 .
\]
This follows by the product over conjugates and \(M(D)\le M(F)\le\sqrt w\). The corresponding logarithmic bound for the absolute discriminant of \(F_0\) is \(O(w\ln(2w))\): use the Vandermonde determinant and Hadamard's inequality with \(M(F_0)\le\sqrt w\).

Sum \(q^{-2}\Pr(F,G\ne0,\ p\mid R)\) over all the widths and all **integers** \(1\le q\le n+2\), using the larger dyadic width to bound the range. Add \(\Pr(F\ne0,\ p\mid\operatorname{disc}F_0)\) summed over \(w\). The total of these nonnegative quantities over dyadic primes is \(O(L^3\ln(2L))\). Indeed divide each logarithmic integer bound by \(\ln X\) before averaging, then sum over \(O(L^2)\) pairs and use the harmonic sum for the \(q\)-weight. Outside \(O(X\ln(2L)/L^3)\) primes their sum for a single prime is at most \(L^6/X\).

At a retained prime choose \(w=\lceil E\rceil+1\le n\) for all sufficiently large sequence members. The probability that \(F(y)=0\) with nonzero coefficient polynomial is \(c_w(y)-2^{-w}\ge 2^{-E}/2\). Condition on this event. Some \(F\) has conditional score, summed over the remaining tests and its discriminant indicator, at most \(2^{E+1}L^6/X\). Here the score of a fixed host averages only over the probe \(G\). In particular \(p\nmid\operatorname{disc}F_0\). Choose an irreducible monic factor \(P\mid F_0\) vanishing at \(y\) modulo \(p\) and its root \(\alpha\) at a place reducing to \(y\). The degree satisfies \(d\le w-1\); a cyclotomic factor would force order \(\le2d^2\). Since \(P\bmod p\) has a simple linear factor, Hensel's lemma realizes this root in \(\mathbb Q_p\), so its field embeds in \(\mathbb Q_p\).

If \(G(y^q)=0\) and \(G(\alpha^q)\ne0\), then \(P\mid D\) and \(p\mid R\). Conversely every native zero reduces to zero. Uniformly for all these probes at the chosen base,
\[
 0\le c_t(y^q)-c_t(\alpha^q)
       \le C2^E q^2 (\ln p)^6/p =p^{-1+o(1)}.                          \tag{3}
\]
In particular this includes \(t=n,q=1\). The error divided by \(c_n(y)\) is still \(p^{-1+o(1)}\). A fixed sequence with \(E=o(n)\) meets the conditional-score requirement; the retained primes were selected prior to observing \(E\) or \(y\). [Weighted resultant estimate for the ordinary power walk](how-quickly-the-powers-of-an-arbitrary-slow-generator-recover-binary-growth.md#counting-two-independent-signed-returns)

## A degree drop and the interlacing at the original width

Let \(s\) be the gcd of all positive exponents with nonzero coefficient in \(P\). For a prime \(q\), full relative degree \([\mathbb Q(\alpha):\mathbb Q(\alpha^q)]=q\) is equivalent to \(q\mid s\): in the first direction the minimal polynomial of \(\alpha^q\) composed with \(T^q\) is a monic multiple of \(P\) of the same degree. In the other direction write \(P(T)=P_1(T^q)\); irreducibility gives the assertion.

When \(q\mid s\), the classes occupy linearly independent coordinates in the basis \(1,\alpha,\ldots,\alpha^{q-1}\) over \(\mathbb Q(\alpha^q)\). Hence \(c_n(\alpha)=\prod_i c_{m_i}(\alpha^q)\). Reduction can only increase each factor. Formula (3) at the original base and (2) give the first bound on \(P_q\). Splitting a single \(n\)-bit word at \(\alpha^q\) into consecutive blocks of lengths \(m_i\) gives \(c_n(\alpha^q)\ge\prod_i c_{m_i}(\alpha^q)=c_n(\alpha)\). Reduction and (3) give the powered collision bound.

If \(1<[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]=a<q\), the norm of \(\alpha\) down to the smaller field satisfies \((N\alpha)^q=(\alpha^q)^a\). By Bézout, \(\alpha^q\) has a \(q\)-th root in the smaller field, and its quotient with \(\alpha\) is a primitive \(q\)-th root of unity in \(\mathbb Q(\alpha)\). Reduction in \(\mathbb Q_p\) preserves its order since \(q<p\), forcing \(q\mid p-1\). Thus \(q\nmid s(p-1)\) gives equal power fields, and the height formula gives \(\ln M(\alpha^q)=qH\). The finite binary peak inequality gives \(c_t(\alpha^q)\le e^{-tI(qH)}\). Each native class collision probability is at least \(2^{-m_i}\ge 2^{-\lceil n/2\rceil}\). Consequently (3) incurs a relative factor at most \(1+p^{-1/2+o(1)}\) in each class. Their product costs \(1+o(1)\) for \(q\le n\). Now (2) proves (1). The diagonal gives \(P_q\ge 2^{-n}/c_n(y)\), proving the claimed matching exponent when \(qH\to\infty\). [Finite binary peak inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Exact compression using the original binary words

The splitting probability at divisors of \(s\) can be sharpened to **exactly one**. First \(E=o(n)\) implies \(|S_n(y)|=p^{o(1)}\). Indeed any dissociated sublist of \(b\) positions bounds the full peak by \(2^{-b}\), hence \(b\le E\). Keep the lexicographically first word of each endpoint. Every shattered set of coordinates of this family is dissociated: a collision between two patterns would let a representative containing the later pattern replace it by the earlier one. Sauer's bound therefore gives at most \(\sum_{j\le E}\binom nj=\exp(o(n))\) representatives. Adding one site at most doubles this count.

On a further density-one set of primes, the exact partition theorem applied at \(n+1=\lceil\log_2p\rceil\) now supplies an irreducible unit label \(P_0\) reproducing **all** binary equalities at this base and width. One may use any fixed positive support exponent below \(1/3\) in that theorem. In particular \(P_0\) divides the chosen returning host \(F\). Its reduction vanishes at \(y\). Since the squarefree part of \(F\) has discriminant prime to \(p\), it has only one irreducible factor over \(\mathbb Q\) vanishing there. Thus the very same \(P\) in (3) is \(P_0\). [Exact partition theorem, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#exact-partitions-and-a-disjoint-union-of-reduced-root-sets)

For every positive divisor \(a\) of \(s\), the native degree over \(\mathbb Q(\alpha^a)\) is exactly \(a\). Every original modular return lifts, splits into native returns on the \(a\) classes and hence splits at the prime. This proves \(P_a=1\) and in fact gives a bijection from the Cartesian product of the \(a\) class endpoint sets to \(S_n(y)\) by scaled addition. All these divisors can be removed at once with no loss of entropy per site in that product.

One can perform the compression before knowing \(P\). On the given tape let \(g\) be the greatest common divisor of the spacings within every inclusion-minimal signed zero subsum, with the signs kept fixed. There is at least one such subsum when \(E=o(n)\). Equivalently \(g\) is the largest stride for which the product of the class support sizes equals \(|S_n(y)|\). Every return can be split into minimal ones, proving this characterization and the exact product formula. In particular \(s\mid g\). Put \(z=y^g\). The compressed minimal subsums still have spacing gcd one, and fit among the first \(\lceil n/g\rceil\) powers of \(z\). The full width-\(n\) support at \(z\) is no larger than \(|S_n(y)|\), by splitting into consecutive blocks with the original class lengths; hence this base is slow too. Its multiplicative order is at least \(\operatorname{ord}_p(y)/n\), which exceeds the \((\log_2 p)^2\) order cutoff of exact transfer and the cyclotomic cutoff of the short-host argument. Its label must have exponent gcd one. Otherwise its nontrivial stride would split all those compressed subsums. [Intrinsic stride and original-width compression, equation (5)](../../solved-conjectures/research/lehmer-mahler-measure/compressing-the-shortest-binary-return-in-a-prime-cycle.md#compression-preserves-the-support-bound-at-the-original-width)

Consequently **every** prime \(q\nmid p-1\), \(q\le n\), at the compressed base satisfies (1) with its own \(E_z,H_z\). This removes the prime divisors of \(s\) from the exception and preserves the exact original product over classes. For example, if every such \(q\) in a tested band up to \(2Q\) has \(c_n(z^q)\ge 2^{-bn}\), \(0<b<1\), a single admissible \(q\ge Q\) gives \(H_z\le[I^{-1}(b\ln2)+o(1)]/Q\). There is no condition on the product of tested primes at this compressed base. Taking larger and larger \(Q\) still does not give a positive uniform lower bound for \(H_z\).

## How short a stride suffices uniformly?

Put \(V_n=(\ln\ln(6n)/\ln(6n))^3\). Voutier's degree bound gives \(H\ge cV_n\) for every nontorsion unit of degree at most \(n\), with an absolute \(c>0\) after including the small degrees. For any fixed \(0<\epsilon<1\), choose \(A_\epsilon\) such that \(I(cA_\epsilon)>(1-\epsilon/2)\ln2\). Take \(Q=A_\epsilon/V_n\). Outside a further density-zero set of primes, every prime \(q\in[Q,2Q]\) is coprime to \(p-1\): for a given dyad there are only two possible values of \(n\), and Brun–Titchmarsh costs \(O(X/(\ln X\ln Q))\) for either interval by summing \(1/(q-1)\). Each interval contains \((1+o(1))Q/\ln Q\) primes. Only \(\ln n/\ln Q\) of them can divide \(s\le n\). Hence at a fraction \(1-o(1)\) of its primes, uniformly at each slow base,
\[
    |S_n(y^q)|\ge p^{1-\epsilon},\qquad
    |S_{m_i}(y^q)|\ge 2^{(1-\epsilon)m_i},\qquad
    P_q\le p^{-1+\epsilon}.
\]
In this statement all powers preserve the exact order of \(y\). If \(Q=\omega(n)/V_n\), where \(\omega(n)\to\infty\) so slowly that \(Q=o(n)\), the exponents in the three estimates tend to \(1,1,-1\) respectively. One can prescribe \(\omega(n)\), for example \(\ln\ln\ln(n+e^{e^e})\). [Voutier's explicit degree bound](https://arxiv.org/abs/1211.3110) · [Brun–Titchmarsh, Theorem 3.9](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/07.0_pp_76_107_Principles_and_first_examples_of_sieve_methods.pdf#page=15)

This also gives an inverse test at smaller strides. In a prescribed prime interval \([Q,2Q]\), if the measured bad primes coprime to \(p-1\) with \(c_n(y^q)\ge 2^{-bn}\), for fixed \(0<b<1\), have product greater than \(s\) (it suffices to exceed \(\lceil E\rceil\)), one of them preserves the power field. Inequality (1) then forces \(H\le[I^{-1}(b\ln2)+o(1)]/Q\). The full-width entropy at \(y^q\) alone thus gives a quantitative upper bound for the measure of this same label at \(y\).

## Keeping all the independent classes inside the original tape

Let \(g\) be the observed exact splitting stride above, \(z=y^g\), and \(m=\lceil n/g\rceil\). Let \(u\) be the span of a shortest nonempty signed return at \(z\) on these \(m\) sites. Such a return exists by compression of an original minimal subsum. It lifts to the exact native label at \(z\); hence its degree \(d_z\) is at most \(u\). Also \(H_z=o(1)\), by (3) and the finite peak inequality at this slow base, and therefore \(u\to\infty\). Write \(V_u=(\ln\ln(6u)/\ln(6u))^3\). In particular \(H_z\ge c V_u\).

For each fixed \(0<\epsilon<1\) take \(Q=A_\epsilon/V_u\) and form the **single mask of original sites**
\[
       J(q)=\{i+gqj<n:0\le i<g,\ j\ge0\}.
\]
Uniformly at a fraction \(1-o(1)\) of the primes \(q\in[Q,2Q]\), this mask has size \((1+o(1))n/q\) and its fair collision entropy is at least \((1-\epsilon)|J(q)|\ln2\) in natural units. It therefore gives at least \(2^{(1-\epsilon)|J(q)|}\) distinct sums **within the original word**. Its width never exceeds \(n\).

Here \(Q\) may depend on the observed base. We do not discard any primes \(p\) according to this new choice. The primitive label at \(z\) has no full prime degree drops. Every intermediate drop forces a primitive \(q\)-th root of unity in its field, so the product of \(q-1\) over all these primes divides \(d_z\) by the cyclotomic degree formula. At most \(\ln u/\ln(Q-1)\) primes in the band can fail degree preservation. This is \(o(Q/\ln Q)\). At each remaining \(q\) the native log measure is \(qH_z\). All the tested sites inside a single compressed class are among the first \(m\le n\) powers of \(z\), so exact transfer at \(z\) applies to their binary words, including their probabilities. The peak estimate gives log inverse collision probability at least \(I(qH_z)\) per retained site of that class. Addition across the \(g\) original classes is injective on their endpoint sets, even after restricting their sites; their collision entropies thus add exactly. Finally \(|J(q)|=n/q+O(g)\) and \(q=O_\epsilon(V_u^{-1})=o(u)\le o(m)\). This proves the assertion while retaining all \(g\) classes in parallel.

One can keep at least a \(1-\epsilon\) fraction of the mask with **every binary word recoverable**, using the same selection of blocks in all the classes. Put \(h=\lceil\lfloor n/g\rfloor/q\rceil\). All \(g\) classes have the same first \(h\) tested positions in compressed coordinates, and \(gh/|J(q)|\to1\). At the algebraic base \(\beta=\alpha_z^q\), the binary erasure estimate gives a dissociated set \(D\subseteq\{0,\ldots,h-1\}\) of relative size at least
\[
          1-C(1+qH_z)e^{-2qH_z},\qquad qH_z\ge\ln2.
\]
Its constant is absolute. Enlarge \(A_\epsilon\) so the loss is below \(\epsilon/2\). Every equality within these \(h\) tested positions transfers exactly, since their unstrided exponents \(qj\) are below \(m\). The same \(D\) therefore works at once in all the original classes, which differ only by nonzero scalars. Their scaled addition is injective. Every word on \(\{i+gqj:0\le i<g,\ j\in D\}\) has a different endpoint. This set has at least \((1-\epsilon)|J(q)|\) sites for large \(u\), and in particular \(\gg_\epsilon n V_u\) exactly recoverable sites at the original width. Choosing \(Q=\omega(u)/V_u=o(u)\) with \(\omega(u)\to\infty\) gives a retained fraction \(1-o(1)\) inside the smaller mask. [Binary erasure estimate, (4)](../../solved-conjectures/research/lehmer-mahler-measure/certifying-ordinary-binary-growth-by-digit-tests-on-the-original-powers.md#erasing-sites-for-an-arbitrary-digit-alphabet)

The whole-block selection also works for arbitrary nonnegative weights on the original positions. Fix a degree-preserving \(q\) in the band. Choose an offset \(\ell\) uniformly modulo \(q\) in the compressed block coordinate, thus retaining blocks \(k=\ell+qj\). Every original position is sampled with probability \(1/q\). For any of the resulting finite intervals in \(j\), use a native dissociated set of density at least \(1-\delta\) in \([0,N)\) at \(\beta\), with \(\delta=C(1+qH_z)e^{-2qH_z}\). Clip a random uniformly translated window of the required length \(b\) inside this set and translate it back to \([0,b)\). Each prescribed \(j\) survives with probability at least \(1-\delta N/(N-b+1)\). Translation preserves native dissociation. Use this common set in each original class, including clipped final blocks. Exact binary transfer and independent addition apply here too. Taking \(N\to\infty\) in the finite probability simplex gives a distribution on dissociated subsets of the original positions in which **each site has inclusion probability at least \((1-\delta)/q\)**. In particular one such subset retains at least that fraction of any prescribed total weight. This bound uses only selections of entire sampled blocks, with the last block clipped at the end of the tape. [Weighted coloring criterion](a-weighted-coloring-test-for-the-original-binary-positions.md)

A refinement applies if the compressed label has only \(R\) conjugates outside the unit circle, counted with multiplicity. Write \(\rho\) for the largest modulus, so \(\ln\rho\ge H_z/R\). At every integer stride \(q\) with \(q\ln\rho\ge\ln2\), a nonzero signed word at the largest conjugate of \(\alpha_z^q\) cannot vanish because its leading term exceeds the sum of the moduli of all lower powers. All of \(J(q)\) is then dissociated by exact transfer and addition across classes. If \(R\) is bounded, \(q=\lceil R\ln2/H_z\rceil=O_R(1/V_u)\) suffices. This includes a Salem label, for which \(R=1\).

If every block of the periodic mask must be kept and **every bit on it must be recoverable**, take instead \(Q'=C\ln(2m)/V_u\) with an absolute sufficiently large \(C\). Again all but an \(o(1)\) fraction of primes \(q\in[Q',2Q']\) preserve degree, and \(q=o(m)\) since \(u\le m\). A nonzero signed polynomial on at most \(m\) consecutive powers has Mahler measure at most \(\sqrt m\), whereas \(M(\alpha_z^q)=e^{qH_z}>\sqrt m\) for the native label \(\alpha_z\). It consequently cannot vanish there. The same exact transfer and independent-class addition show that all \(2^{|J(q)|}\) binary words on this periodic mask have different endpoints modulo \(p\). Thus for this stronger conclusion the density recovered inside the original word is \(\gg V_u/\ln(2m)\). The near-full entropy conclusion has density \(\gg_\epsilon V_u\).

The short progressions now sit inside the original \(n\) positions. Each gives a uniform rate per retained position. The union contains about \(n/q\) positions, each progression contributes about \(n/(gq)\), and the conditioned coincidences in (2) quantify the dependence between different classes. A lower bound exponential in \(n\) for the full ordinary support, uniform in the base, remains open. [Sharp logarithmic threshold in bounded least power degree](prime-strides-for-sources-with-bounded-least-power-degree.md) · [Decoding class sums from the ordinary endpoint](which-interlaced-binary-class-sums-the-original-endpoint-can-decode.md)

## A consequence for the original punctured walk

Write \(r_n(y)\) for the maximum number of dissociated positions. On the same density-one prime set there is an **unconditional** bound
\[
     r_n(y)\gg nV_n,\qquad c_n(y)\le \exp(-c nV_n)
             \qquad\bigl(\operatorname{ord}_p(y)>p^{1/3}\bigr).
\]
Indeed, if the first bound failed there would be a sequence with \(r_n(y)/(nV_n)\to0\). In particular \(r_n(y)=o(n)\), and the lexicographic argument and Sauer's bound above give \(\log |S_n(y)|=o(n)\). Hence \(E=o(n)\). The common-block construction with a fixed \(\epsilon\) gives \(r_n(y)\gg nV_u\gg nV_n\), a contradiction. The second inequality follows by conditioning on the bits at all other sites.

For the original walk \(v\mapsto yv+B-B'\), let \(D\) be its transition matrix and \(K\) its principal submatrix on the nonzero states. Put \(d_j=\operatorname{Tr}(D^j)-\operatorname{Tr}(K^j)\). This counts closed walks that visit zero, with their probability weights. Marking a visit gives \(0\le d_j\le j c_j(y)\). Thus the following **original-walk** Abel sum obeys, for \(0\le a<1\),
\[
  0\le (1-a^2)\sum_{k\ge1,\ k\ {\rm odd}}\frac{a^{k-1}}k\,d_{kn}
       \le n c_n(y)\le n\exp(-c n V_n).
\]
Here \(c_{kn}\le c_n\) by conditioning on the remaining independent steps and using convolution contraction in \(\ell^2\). At \(a=0\) use only \(k=1\). The displayed loss \(V_n\to0\) remains in the exponent. Repeating a sparse sampled mask defines a different walk on positions and phases. Its normalized punctured eigenvalue count tends to uniform arclength on the unit circle as its sampling density goes to zero and its period grows, irrespective of \(y\). Its one-hole resolvent cofactor recovers the sampled collision as an individual coefficient. [Original log determinant and angular weights](opposite-angular-sectors-in-the-abel-determinant-of-the-punctured-affine-walk.md) · [Periodic sampling, annular counts and the resolvent cofactor](how-periodic-bit-sampling-changes-the-punctured-affine-spectrum.md)

There is also a boundary integral for the collision itself. With the Euclidean inner product put \(v=e_0-p^{-1}{\bf1}\) and let \(B\) be \(D\) on the orthogonal complement of the constants. The stationary term in the cofactor ratio is explicit:
\[
 \frac{\det(I-zK)}{\det(I-zD)}-\frac{1}{p(1-z)}
       =\langle v,(I-zB)^{-1}v\rangle.
\]
Dilation permutes nonzero Fourier modes and the digit difference convolution multiplies them by \(\cos^2(\pi k/p)\), so \(\|B\|=\cos^2(\pi/p)<1\). At each fixed prime the right hand side is analytic on the unit circle. In fact define the nonnegative density
\[
  f_y(\theta)=\left\|(I-B^*B)^{1/2}
                        (I-e^{i\theta}B)^{-1}v\right\|^2.
\]
Expanding the resolvent, or multiplying out the factors in
\(R+R^*-I=R^*(I-B^*B)R\) for \(R=(I-e^{i\theta}B)^{-1}\), gives
\[
   \int_0^{2\pi}f_y(\theta)\frac{d\theta}{2\pi}=1-\frac1p,\qquad
   \int_0^{2\pi}e^{-in\theta}f_y(\theta)\frac{d\theta}{2\pi}
       =c_n(y)-\frac1p\quad(n\ge1).
\]
The total mass is fixed even for a varying multiplier. The original subset bound is an estimate on an oscillatory Fourier coefficient of this density. The rank estimate above gives the upper bound \(\exp(-c nV_n)\) for that coefficient. Analyticity at each fixed prime justifies taking the Abel boundary value; a degree-independent power saving in \(p\) still requires cancellation uniformly in the prime and multiplier.
