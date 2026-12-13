# The omission fraction at the growth rate of a Salem unit

Fix a Salem number \(1<\beta<\sqrt2\) of degree \(d\), with minimal polynomial \(P\), and put \(H=\ln\beta\). At an odd prime \(p\) use \(n=\lceil\log_2p\rceil\). Write \(Y_n(x)\) for the number of distinct binary sums of the first \(n\) powers of \(x\) and \(u_n(x)\) for the minimum number of omitted sites in a signed zero sum. Consider all \(x\) of order greater than \(\sqrt p\) for which
\[
   P(x^m)=0\bmod p,\qquad 1\le m\le p^{1/4},\qquad
                  P(T^m)\text{ is irreducible over }\mathbb Q.
\]
The prime and the choice of \(x,m\) may vary. The excess in the observed support exponent is \(\Delta=\ln Y_n(x)/n-H\).

Let \(A=\mathbb F_2[T]/(\bar P)\), \(a=T\bmod\bar P\), and let \(D(j)\) be the fewest elements of the orbit \(\langle a\rangle\) summing to \(1+a+\cdots+a^{j-1}\) in \(A\), allowing the empty sum. This distance is periodic in \(j\), with period dividing the order of \(T\) modulo \((T-1)\bar P\). Write \(D_*=\max_j D(j)\).

There is a set of primes \(\mathcal G_\beta\) of natural density one on which the following holds. Whenever \(\Delta\to0\) along such marked roots, eventually \(\Delta>0\), \(K=n/m\to\infty\), and, with \(k=\lfloor K\rfloor\), \(\theta=K-k\),
\[
 \frac{u_n(x)}n\,\frac{\ln(1/\Delta)}{\Delta}
      =\frac{(1-\theta)D(k)+\theta D(k+1)}{d-2}
          +O_\beta\!\left(\frac{\ln\ln k}{\ln k}\right).                 \tag{1}
\]
In particular this calculation gives the sharp upper envelope at a specified excess. Put
\[
 U_\beta(\epsilon)=\limsup_{p\to\infty,\ p\in\mathcal G_\beta}
    \max_{\substack{x,m\ {\rm as\ above}\\ \ln Y_n(x)/n\le H+\epsilon}}
           \frac{u_n(x)}n
\]
with empty maximum zero. Then
\[
   \lim_{\epsilon\downarrow0}\frac{\ln(1/\epsilon)}{\epsilon}
                  U_\beta(\epsilon)=\frac{D_*}{d-2}.                    \tag{2}
\]
The lower bound survives intersection with any further density-one set of primes. The limit in \(p\) is taken at each fixed \(\epsilon\).

## Simultaneous control over the radical degrees

For \(s\) native sites at \(\beta\), denote the binary and signed value sets by \(S_s,B_s\), with \(S_0=B_0=\{0\}\). The native Salem support estimate gives
\[
 |S_s|\asymp_\beta e^{sH}s^{d-2},\qquad
                 |B_s|\ll_\beta e^{sH}(1+s)^{d-2}.
\]
The second bound follows by packing the Minkowski embedding box. The real expanding and contracting radii are \(O_\beta(e^{sH}),O_\beta(1)\), and the \(d-2\) remaining real coordinates have radii \(O(s)\). In particular \(\ln|S_s|>sH\) for **every** \(s\ge1\). Otherwise subdividing the list of length \(js\) into \(j\) blocks would give \(|S_{js}|\le e^{jsH}\), contrary to its lower bound as \(j\to\infty\). [Native Salem support estimate, (1)](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md)

For a native root \(\gamma^m=\beta\) of degree \(dm\), the first \(m\) powers of \(\gamma\) are independent over \(\mathbb Q(\beta)\). At width \(n=km+r\) the native support therefore has size \(S=|S_k|^{m-r}|S_{k+1}|^r\). If \(G(\gamma)\) is a nonzero signed value, its log absolute norm is at most \(dm\ln n+(n-1)H\). Thus it can vanish over at most \(O_\beta(1+m\ln n/n)\) primes in \(X<p\le2X\). The two possible widths of a dyad can be treated separately. [Norm and direct-sum argument](how-many-sites-a-pair-of-equal-sums-must-omit.md#preserving-all-binary-equalities-with-linearly-many-residue-classes)

Choose \(H<\lambda<\ln2\) and \(k_0\) such that \(|B_j|\le e^{\lambda j}\) for all \(j\ge k_0\). When \(k\ge k_0\), the number of distinct signed values across the \(m\) classes is at most \(e^{\lambda n}\). Summing the norm bounds over these values and all \(O(n)\) degrees \(m\) excludes \(X^{\lambda/\ln2+o(1)}\) primes. At every other prime, **every** binary equality at **every** such root lifts to the corresponding native root, throughout the window.

For completeness, the remaining \(m\) cannot produce a support exponent approaching \(H\) after reduction. Choose one length-\(n\) binary representative for every native endpoint. Let \(e_{p,m}\) be the maximum, over reducing roots, of the fraction of ordered pairs of representatives that are distinct but become equal. Each distinct pair contributes at most once at each of at most \(O_\beta(1+m\ln n/n)\) dyadic primes, by the same norm bound. Taking a maximum over roots costs nothing because the norm counts a prime whenever any root is affected. Therefore
\[
     \sum_{X<p\le2X} e_{p,m}\ll_\beta 1+m\ln n/n,\qquad
           (S^{-1}+e_{p,m})^{-1}\le Y_n(x)\le S .
\]
The last inequality on the left is Cauchy–Schwarz for the reduced uniform law on the chosen representatives. Summing over \(m<n\) and using threshold \(n^3/X\) shows that outside \(o(X/\ln X)\) primes, \(\ln Y_n(x)=\ln S+O(\ln n)\) simultaneously over these \(m\). Here \(S\le2^n=O(X)\). For \(n\le m\le(2X)^{1/4}\) all native endpoints are distinct. The sum of the incidence bounds over these \(m\) is \(O_\beta(X^{1/2}\ln n/n+X^{1/4})\). Using threshold \(X^{-1/2}(\ln n)^2\) gives, again off \(o(X/\ln X)\) primes, \(\ln Y_n(x)\ge(\ln X)/2-O(\ln\ln n)\). The corresponding lower rate \((\ln2)/2\) strictly exceeds \(H\).

Take the good primes on successive dyads to define \(\mathcal G_\beta\). For bounded \(1\le k<k_0\), the strict inequalities \(\ln|S_j|>jH\) give a fixed positive lower excess, since \(\ln S/n\) is a weighted average of the two native per-site rates. The same strict lower bound, depending on the cutoff, holds whenever \(k\) stays bounded. This proves that a sequence approaching \(H\) has \(k\to\infty\) and eventually the exact native partition. It also excludes negative excess uniformly for sufficiently large good primes.

## Deriving and attaining the constant

At \(\beta\) the actual minimum omissions on \(j\) sites equal \(D(j)\) for every sufficiently large \(j\). In particular parity is sufficient in this fixed-source assertion. At a faithful radical root, a signed word returns exactly when it returns on each of the \(m\) exponent classes. Hence, writing \(a_j=\ln |S_j|-jH\), one has at all sufficiently large \(k\)
\[
 \Delta=\frac{(1-\theta)a_k+\theta a_{k+1}}{k+\theta}
        =\frac{(d-2)\ln k+O_\beta(1)}{k+\theta},\qquad
 \frac{u_n(x)}n=\frac{(1-\theta)D(k)+\theta D(k+1)}{k+\theta}.
\]
These formulas give (1), since \(\ln(1/\Delta)=\ln k-\ln\ln k+O_\beta(1)\). They give the upper half of (2) by monotonicity of \(\epsilon/\ln(1/\epsilon)\) near zero. The strict-excess cutoff in the preceding section ensures this estimate is uniform in the inner limit. [Exact native parity omissions](exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md)

For the lower half choose \(k\) in a residue class maximizing \(D(k)\), sufficiently large that \(a_k/k<\epsilon\), with \(k\sim(d-2)\ln(1/\epsilon)/\epsilon\). For example, round \((d-2)[\ln(1/\epsilon)+2\ln\ln(1/\epsilon)+C_\beta]/\epsilon\) up into that class. Fix this \(k\) while \(X\to\infty\), and take the largest prime \(m\le\lfloor\log_2X\rfloor/k\). Then \(n/m=k+o(1)\) from above. For all large prime \(m\), \(P(T^m)\) is irreducible by taking norms in the free part of the unit group. A positive proportion of each sufficiently large dyad has a reduction of \(\beta\) of order greater than \(\sqrt p\), by the degree-one prime ideal count and the norm product of \(\beta^j-1\) through \(\sqrt{2X}\). Removing \(p=1\bmod m\) costs \(o(X/\ln X)\) by Brun–Titchmarsh. Take the unique \(m\)-th root of the high-order reduction in the remaining prime fields. These roots have the same order, and their normalized minima and excesses tend respectively to \(D_*/k\) and \(a_k/k<\epsilon\). This proves (2). [High-order reductions and the choice of radical prime](how-many-sites-a-pair-of-equal-sums-must-omit.md#preserving-all-binary-equalities-with-linearly-many-residue-classes)

## The constant from the two finite norm-one groups

Here is an exact calculation of \(D(j)\) for two families of reductions modulo two. Let \(q=2^r\ge16\) and assume \(A,a\) above have one of these descriptions:

* In the split case \(A=\mathbb F_q\times\mathbb F_q\) and \(a=(v,v^{-1})\) for a generator \(v\) of \(\mathbb F_q^\times\).
* In the nonsplit case \(A=\mathbb F_{q^2}\) and \(a\) generates the group of norm-one elements over \(\mathbb F_q\).

In both cases \(d=2r\). Use the involution that swaps coordinates or takes the \(q\)-th power, let \(N\) denote its norm, and put \(h=0\) in the split case and \(h=1\) in the nonsplit case. The norm-one group \(G=\langle a\rangle\) has order \(q-1+2h\). Write \(\operatorname{tr}:\mathbb F_q\to\mathbb F_2\) for the absolute trace. The numbers of width classes modulo \(|G|\) with \(D(j)=0,1,2,3\) are, respectively,
\[
  1,\qquad 2,\qquad
  q/2-2\mathbf1_{h=0}-2\mathbf1_{\,r\bmod2=h},\qquad
  |G|-3-\bigl(q/2-2\mathbf1_{h=0}-2\mathbf1_{\,r\bmod2=h}\bigr).       \tag{3}
\]
In particular \(D_*=3\) independently of the degree. The corresponding binary codes are the Melas and Zetterberg codes. The count in (3) concerns the specific syndromes of the consecutive all-ones words. [Melas covering radius](https://ijpam.eu/contents/2016-107-2/16/16.pdf) · [Zetterberg covering radii](https://arxiv.org/abs/2510.25295)

For \(t\in G\setminus\{1\}\), the value \(c=t+t^{-1}\) ranges twice over the nonzero \(c\in\mathbb F_q\) with \(\operatorname{tr}(1/c)=h\). This follows by solving \(T^2+cT+1=0\) via the binary trace criterion. A unit of norm \(b\ne0\) is a sum of two distinct elements of \(G\) exactly when \(\operatorname{tr}(1/b)=h\). Indeed \(N(t+1)=t+t^{-1}\), and \(G\) acts transitively by multiplication on each nonzero norm fiber. It takes one summand precisely when \(b=1\).

Every element \(z\) of nonzero norm \(b\ne1\) is a sum of at most three elements of \(G\). To see this directly, put \(a_0=b+1\), \(s=\sqrt b\), and vary \(g\in G\). The relative trace \(v=z\bar g+\bar z g\) realizes each nonzero \(v\) with \(\operatorname{tr}(s/v)=h\), from the quadratic with trace \(v\) and norm \(b\). Also \(N(z+g)=a_0+v\). We seek \(v\ne0,a_0\) with both \(\operatorname{tr}(s/v)=h\) and \(\operatorname{tr}(1/(v+a_0))=h\). Expanding the two trace indicators into additive characters bounds their intersection size below by \((q-7-2\sqrt q)/4>0\). Each single character sum off those two poles has absolute value at most two. For the product, substitute \(y=v/(v+a_0)\): the argument of the character is \((1+s)/a_0+(s/y+y)/a_0\). The complete Kloosterman sum on \(y\ne0\) has magnitude at most \(2\sqrt q\), and the excluded \(y=1\) costs at most one. The resulting nonzero norm is a two-summand norm, proving the claim. Repetitions in a sum cancel in characteristic two. [Weil's Kloosterman bound in finite characteristic](https://doi.org/10.1016/S0022-314X(02)00011-2)

For the actual syndrome \(z=(1+a^j)/(1+a)\), only \(j=0\bmod |G|\) yields zero. Set \(c=a+a^{-1}\). At every other \(j\), \(z\) has nonzero norm \(b=(a^j+a^{-j})/c\). It has norm one twice, at \(j=\pm1\). Writing \(w=1/(cb)\), the reachable values are precisely the nonzero \(w\) with \(\operatorname{tr}(w)=h\), each taken twice. The two-summand test adds \(\operatorname{tr}(cw)=h\). Since \(c\notin\{0,1\}\), the two trace forms are independent, yielding \(q/4\) joint solutions. Remove \(w=0\) if \(h=0\), and remove \(w=1/c\) if \(\operatorname{tr}(1)=h\) to count minimal distance two. This proves (3).

If the two subsets must have equal size, the corresponding native distance at all sufficiently large widths is the syndrome distance modulo \((T-1)\bar P\). Since \(\bar P(1)\ne0\) here, the new coordinate simply records the parity of the number of terms in a sum. Over \(2N\) widths, where \(N=|G|\) is odd, each of the \(N\) positions in (3) occurs once with each prescribed parity. Write \(e=\mathbf1_{3\mid N}=\mathbf1_{\,r\bmod2=h}\), and let \(N_2\) denote the count at distance two in (3). The balanced counts at distances zero through five are
\[
     1,\quad 2,\quad N_2+2e,\quad N-3+e,\quad N-1-N_2-2e,\quad 1-e .
\]
Indeed every nonzero nonsingle syndrome on the orbit admits a triple by the trace argument, even if it also admits a double. For every nonzero orbit syndrome \(z\), choose a unit \(g\) with \(N(z+g)\notin\{0,1\}\), then use a triple at \(z+g\) for an even representation of \(z\) of size at most four. Each of the two excluded norms fixes the relative trace of \(z\bar g\), allowing at most two \(g\). A three-term zero occurs exactly when \(e=1\), by the norm test at \(b=1\). When \(e=0\), choose two different columns with a nonunit sum, and take a triple representing that same sum. Their symmetric difference gives five terms summing to zero, since a one- or three-term zero is impossible. These observations yield the displayed counts. [Balanced syndrome theorem, (2)](exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md)

The envelope (2) is the same under this equal-size requirement. Pair the exponent classes of each of the two lengths, using opposite orientations of an optimal unbalanced word on the two members of each pair. The at most two unpaired classes can use balanced returns with at most \(d+1\) holes each. For \(m\to\infty\) the resulting difference divided by \(m\) tends to zero. For bounded \(m\) and fixed \(\epsilon\) the difference divided by \(n\) also tends to zero in the inner limit, so the same upper and lower envelope apply. The individual normalized profile in (1) can differ for bounded \(m\) under the equal-size requirement.

For Lehmer's degree-ten Salem number the polynomial modulo two factors into \(T^5+T^3+T^2+T+1\) and its reciprocal \(T^5+T^4+T^3+T^2+1\). Each divides \(T^{31}-1\) and neither vanishes at one, so its roots have order 31 and degree five. Thus the split case at \(q=32\) applies, the counts are \(1,2,14,14\), and the sharp coefficient in (2) is \(3/8\). In the balanced case the six counts over the 62 width classes are \(1,2,14,28,16,1\).

## A Cayley graph bound for smaller multiplicative orbits

In either of the two ambient algebras over \(\mathbb F_q\), take a subgroup \(J\) of the cyclic norm-one group \(G\). Write \(b=|J|\), and draw the additive Cayley graph with steps \(J\). Every nonconstant character of the additive group has adjacency eigenvalue of magnitude at most \(B=2\sqrt q\). This upper bound is independent of the index \(I=[G:J]\).

To see this, write the character as the binary absolute-trace character of a nonzero \(\mathbb F_q\)-linear form. Over the algebraic closure, its argument on the norm-one torus has the form \(c u+d'/u\) with at least one nonzero coefficient. Pull back by the \(I\)-th power map to sum over all \(G\), dividing the resulting sum by \(I\). The smooth completion of the torus is a genus-zero curve with a rational point, hence isomorphic over \(\mathbb F_q\) to the projective line. The argument \(f\) after pullback has one or two geometric poles, each of odd order \(I\). Thus the Artin–Schreier double cover \(y^2+y=f\) is geometrically connected and has genus at most \(I\) by the pole-order formula. Its rational point count differs from \(q+1\) by at most \(2I\sqrt q\). At a rational pole the unique ramified point contributes no discrepancy from the base. At a regular rational parameter the discrepancy is the character being summed. With two poles the complete boundary is ramified, giving the claimed bound after division by \(I\). The one-pole case is split, since the nonsplit boundary points are conjugate. Its genus is \((I-1)/2\) and the single regular boundary point has character value one. The resulting bound is \(((I-1)\sqrt q+1)/I\le 2\sqrt q\). [Artin–Schreier genus formula](https://dms.umontreal.ca/~mlalin/ASordinary-BDFL.pdf#page=2)

Fourier inversion and Parseval now give a concrete criterion. For any integer \(L\ge2\) satisfying
\[
                b^{L-1}>q^2 B^{\,L-2},                                  \tag{4}
\]
every element of the algebra is a sum of exactly \(L\) elements of \(J\) if repetitions are allowed. The main term in its representation count is \(b^L/q^2\), and the nonconstant characters contribute in absolute value at most \(B^{L-2}b\), since the sum of squared eigenvalues is \(q^2b\). Erasing repeated pairs gives at most \(L\) distinct powers, so \(D_*\le L\) whenever \(a\) generates \(J\). In particular \(b\ge q^{1/2+\delta}\) admits any fixed integer \(L>1+3/(2\delta)\) for all sufficiently large \(q\). A subgroup of fixed index admits \(L=5\).

The fourth moment gives a stronger criterion. A nonzero sum of two distinct torus elements determines its unordered pair uniquely. For a sum \(z\), both its geometric coordinates are nonzero, and normalizing its summands by \(z\) gives roots \(w,1+w\) of \(W^2+W+1/N(z)=0\) in geometric coordinates. In particular the zero pair sum has \(b\) ordered representations, and each of the \(b(b-1)/2\) nonzero pair sums has two. Thus the normalized fourth spectral moment equals \(3b^2-2b\). Fourier inversion now proves coverage by exactly \(L\ge4\) terms whenever
\[
                  b^L/q^2>(3b^2-2b)B^{L-4}.                               \tag{5}
\]
For \(b\ge q^{1/2+\delta}\) any fixed integer \(L>2+1/\delta\) suffices for large \(q\). Five terms suffice for index \(o(q^{1/6})\). In that index range, the cubic counted in the companion note shows more precisely that the partial sums need at most three terms. [Three-column representation counts](three-torus-columns-for-the-actual-partial-sum-syndromes.md)

This bound also works in a product of such algebras. Suppose \(A\) decomposes into factors of the indicated kinds, and the projected orbit generators have orders \(b_i\). Put \(h_i=b_i/\gcd(b_i,\operatorname{lcm}_{j\ne i}b_j)\), using one for the empty least common multiple. The single global orbit contains the product of the coordinate subgroups of orders \(h_i\): raising the generator to \(\operatorname{lcm}_{j\ne i}b_j\) gives the required subgroup on coordinate \(i\) alone. If the same \(L\) satisfies (4) or (5) at every coordinate with \(b=h_i\), choose exactly \(L\) summands coordinatewise and combine them in that product. This again gives \(D_*\le L\), regardless of the number of factors. Substituting in (2) bounds the coefficient there by \(L/(d-2)\). The condition is on the actual factorization modulo two and its orbit orders.

If the projected orders are pairwise coprime, the global orbit is the full product of the individual orbits. In each factor satisfying the positivity condition of the three-column count, every target has an even representation of size at most four and an odd one of size at most five. Choose the desired common parity, pad the shorter lists by repeated pairs, and use the Chinese remainder theorem separately at each position to combine the columns. Cancellation of repeated global columns preserves parity. Thus the actual partial-sum maximum is at most four in such a product and at most five with a prescribed parity. These bounds are independent of the number of factors.

The prime sets and the onset of the native estimates depend on the fixed Salem number. Formula (2) describes approaching its positive growth rate. A uniform positive lower bound on those rates as the source varies remains open.
