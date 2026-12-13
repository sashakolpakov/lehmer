# What one split prime certifies about dissociation at every other prime

Let \(n=\lceil\log_2p\rceil\), \(q=\operatorname{ord}_p(x)\), and \(b_n(x)\) be the largest number of the first \(n\) powers at \(x\) with all binary sums distinct. Write \(E\) for their full fair collision entropy and \(h=E/n\). At each integer \(U\), let \(b_*(U)\) be the corresponding minimum rank over all nonzero nontorsion algebraic numbers. Both \(b_*(U)\) and the common-mask minimum doubling \(K_U\) can be computed at one split prime chosen using only \(U\). For sufficiently large \(U\), \(c b_*(U)\le\ln K_U\le(\ln2)b_*(U)\). [One-prime construction and exact partition correspondence (10)](reading-the-logarithmic-measure-from-subset-sums-on-half-the-sites.md#an-equivalent-question-in-one-finite-cyclic-group-per-width)

For \(J\subseteq[0,n)\), let \(b_*(J)\) be the minimum native rank on precisely \(J\), computable at the same \(p_n\) for **all** masks from their labeled binary partitions. Write \(|J\bmod q|\) for its number of distinct exponent residues. At **every** sufficiently large prime and every nonzero \(x\), with an absolute constant, simultaneously on all masks,
\[
           b(J,x)\ \ge\ c\min(|J\bmod q|,b_*(J)).                      \tag{1}
\]
For marks of order at least \(\kappa n\), \(\kappa>0\) fixed, along every sequence with \(h\to0\), again on all masks simultaneously,
\[
 b(J,x)\ge(1/2-o(1))b_*(J),\qquad
 E_x(J)\ge (\ln2-C\exp[-c\exp(c'/h)]) b_*(J).                       \tag{2}
\]
Constants in (2) may depend on \(\kappa\). In particular the single finite quantity \(\ln K_n\) is a lower bound for the natural-width prime collision entropy up to a relative error tending doubly exponentially to zero with \(1/h\).

For a common observation, there is an ordering of \([0,n)\) and a length \(j=\lfloor c_1 b_*(n)\rfloor\) depending only on \(n\), such that the binary set \(A\) on the first \(j\) sites of this ordering satisfies
\[
                    \ln(|A+A|/|A|)\ge c_2\ln K_n                    \tag{3}
\]
at every natural-width prime with \(q\ge b_*(n)\). No prime is excluded. For smaller \(q\), the same ordering works with \(j=\lfloor c_1\min(q,b_*(n))\rfloor\) and right side \(c_2\min(q,\ln K_n)\) if this minimum exceeds a sufficiently large multiple of \(\ln n\). The statement compares two finite computations at the same width. A uniform positive lower bound for \(\ln K_n/n\) remains open.

## From one native source to the actual rank

If \(h\) is below a sufficiently small absolute constant, the [full plateau theorem (1)–(2)](../../solved-conjectures/research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md) supplies an integral monic unit polynomial \(D\) vanishing at \(x\) modulo \(p\). Choose an irreducible factor \(P\) marked at \(x\), with root \(\alpha\). The theorem's one relation space and same projection apply to all masks \(J\), simultaneously. The actual collision entropy obeys
\[
                E_x(J)\ge E_\alpha(J)-\xi |J|,
             \qquad \xi=C\exp[-c\exp(c'/h)] .
\]
Indeed native divisibility by \(D\) implies divisibility by \(P\), so the native collision probability at \(P\) dominates the one at \(D\).

At a nontorsion factor take \(I\subseteq J\) native dissociated with \(m=|I|\ge b_*(J)\). At a cyclotomic factor the order of \(\alpha\) is a multiple of \(q\). Thus its powers on \(J\) give at least \(|J\bmod q|\) distinct roots of unity, and contain a dissociated \(I\) of size \(m\ge c|J\bmod q|\). [Dissociation among distinct roots of unity](counting-subset-sums-by-the-number-of-sites-and-distinct-residues.md) In either case \(E_x(J)\ge E_x(I)\ge m(\ln2-\xi)\) and \(|S_I(x)|\ge 2^m e^{-\xi m}\). The shattering inequality \(|S_I(x)|\le\sum_{i\le b(J,x)}\binom mi\) then gives \(b(J,x)\ge (1/2-C\sqrt{\xi})m\), by the binomial lower-tail estimate. Applying the cyclotomic case to the full interval when \(q\ge\kappa n\) would give \(E\gg_\kappa n\), so (2) uses the nontorsion case.

At \(h\) above the fixed cutoff use the same shattering inequality on \([0,n)\) and \(|S_n(x)|\ge e^{nh}\) to obtain a full dissociated set of size \(b\gg n\). Its \(2n-1\) translates that meet \([0,n)\), including any empty intersections, cover every site exactly \(b\) times after clipping to the interval. Some translate meets \(J\) in \(\gg|J|\) dissociated sites. This proves (1)–(2). Finally use the [one simultaneous ordering for all marks, (6)](how-additive-doubling-in-one-shuffled-power-list-measures-its-dissociated-rank.md#one-prescribed-prefix-works-simultaneously-at-all-primes-of-sufficiently-large-rank). It supplies gain \(\gg j\) on every prefix with \(C\ln n\le j\le c b_n(x)\). Dobrowolski and the native rank theorem give \(b_*(n)\gg n(\ln\ln n/\ln n)^3\), so (1) gives (3) throughout the stated range.

In particular, on every physical progression \(v+a[0,U)\subset[0,n)\) with \(a\ne0\), (1) reads
\[
        b_U(x^a)\ge c\min(\operatorname{ord}_p(x^a),b_*(U)).
\]
Indeed multiplication by \(\alpha^v\) preserves equality and the \(a\)-th powers of all nontorsion algebraic scalars comprise the same set of scalars. If the common low-rate marked factor is nontorsion, (2) holds throughout all these progressions with \(b_*(U)\), irrespective of degree loss on taking \(a\)-th powers. There is also a multiplicative gain when independent lanes are available. For \(kU\le n\), let \(e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]\le k\). The first \(e\) residue lanes modulo \(k\) are independent over \(\mathbb Q(\alpha^k)\); choose \(b_*(U)\) native independent binary sites in each. On their union the preceding comparison gives \(E\ge(\ln2-\xi)e\,b_*(U)\). A full degree-\(k\) radical therefore amplifies the certified finite-width rank \(k\)-fold. In general this gain depends on the degree of the actual power-field extension.

## Exact independence after erasing a small fraction of a wider native alphabet

The same marked \(P\) controls an exact transfer on **every** independently specified mask. On \(J\) of size \(m\ge1\), let \(B_M\) be the logarithm of the largest number of words in \([-M,M]^J\) having one native endpoint. Here \(M\ge1\) is an integer. There is a submask \(I\subseteq J\) on which the prime digit alphabet \(0,\ldots,M\) is injective, with
\[
 \frac{|J\setminus I|}{m}
 \le C\left[\sqrt{B_M/m}+a\ln(e/a)\right],
 \qquad a=\min(1,M^2 e^{-2w}),\qquad w=\frac{(\ln2)\ln p}{8E}.        \tag{4}
\]
In particular if digits \(0,\ldots,2M\) are injective on \(J\) at \(\alpha\), then \(B_M=0\). For \(h\to0\), every \(M=o(e^w)\) then permits a \(1-o(1)\) fraction to be kept, including when \(M\) grows. The constants in (4) are absolute for the all-order plateau \(D\); the source and its projection are selected before \(J,M\).

Write \(\Pi\) for the orthogonal projection off the rational plateau subspace after padding by zeros. Equal projections give equal native evaluations at \(P\). Prime returns on \(J\) project into a lattice \(\Gamma\) of rank at most \(m\), each rank-\(k\) sublattice having determinant at least \(e^{wk}\). The stable-lattice Gaussian bound, with its scale left free, gives
\[
 \sum_{z\in\Gamma}e^{-s\|z\|^2}\le (1-e^{-c e^{2w}s})^{-m},
 \qquad s>0. 
\]
These are the projection and Gaussian estimates in the [observed-atom construction](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom), also used for the full plateau. Within one projected fiber there are at most \(e^{B_M}\) signed digit words. For \(z=\Pi W\), \(\|z\|^2\le M^2|\operatorname{supp}W|\). Therefore the *true* weight enumerator of modular returns in \([-M,M]^J\) satisfies
\[
    Z(e^{-u})\le e^{B_M}(1-e^{-c u e^{2w}/M^2})^{-m}.
\]
Keep each site independently with probability \(e^{-2u}\). Repeatedly erase the entire support of a nonzero retained modular return until the remaining positions are \(M\)-digit injective. If \(R\) sites are erased in this stage, the disjoint erased returns sum to one modular return of weight \(R\) with the same coefficient bound. Consequently \(\mathbb E e^{uR}\le Z(e^{-u})\), by summing over all words whose supports were initially retained. Together with the expected initial loss this gives an expected total loss fraction at most
\[
        2u+\frac{B_M}{mu}-\frac1u\ln(1-e^{-c u e^{2w}/M^2}).
\]
The result is trivial if the right side of (4) exceeds one. Otherwise take \(u=C_0a\ln(e/a)+\sqrt{B_M/m}\) with \(C_0\) sufficiently large. Then \(e^{-c u/a}\le a^3\), so this expectation proves (4).

## The original optimizing masks at all shorter widths

For the same low-rate factor, write \(Y_M(J,z)\) for the support size with digits \(0,\ldots,M\). The prime may merge distinct native endpoints. In any one prime fiber the projections of its words lie in a translate of \(\Gamma\) and, after recentering, a ball of radius \(M\sqrt m/2\). Equal projections give equal native endpoints. Majorize the ball indicator by \(e^{s M^2m/4} e^{-s\|z-z_0\|^2}\); translating the Gaussian cannot increase its lattice mass, by Poisson summation. The preceding Gaussian bound with \(s=C_1 e^{-2w}\ln(e/a)\) gives, when \(M^2e^{-2w}\le1\),
\[
      0\le\ln Y_M(J,\alpha)-\ln Y_M(J,x)
         \le C m\,a\ln(e/a),\qquad a=M^2e^{-2w}.                    \tag{5}
\]
This applies simultaneously on all masks and at every indicated precision. Already at \(M=2\) it transfers the **original** split-prime maximizer at every shorter width. For each \(U\) fix any optimizing \(T_U\subset[0,U)\) defining \(K_U\), with no bound on its size needed. Put \(J=v_0+a_0T_U\) on any progression \(v_0+a_0[0,U)\subset[0,n)\), \(a_0\ne0\). If the common factor is nontorsion, the native gain on this mask is at least \(\ln K_U\), since \(\alpha^{a_0}\) is nontorsion. The actual prime therefore satisfies
\[
    \ln\frac{|2S_J(x)|}{|S_J(x)|}
       \ge \ln K_U-C|T_U|(1+w)e^{-2w}.                              \tag{6}
\]
Only the wider support loss must be subtracted, since the binary denominator can only decrease. In particular at order \(q\ge\kappa n\), if an actual measurement on even one such mask loses a fraction \(\delta\) of \(\ln K_U\), \(0<\delta<1\), its original full fair collision rate satisfies
\[
               \frac En \ \ge\
      \frac{c_\kappa}{\ln\!\big(2+|T_U|/(\delta\ln K_U)\big)} .
\]
For a rate above the inverse theorem's cutoff this follows after decreasing the constant. Otherwise the source is nontorsion on decreasing the cutoff in terms of \(\kappa\), and the inequality follows from (6) and \((1+w)e^{-2w}\ll e^{-w}\). This gives a choice between successful transfer of an actual optimized gain and a larger absolute growth rate of the entire original word.

## One finite small rank forces packets at every later prime scale

Fix \(U\ge2\), set \(r=b_*(U)\), and fix \(0<\delta\le1\). On a lower proportion at least \(c/r\) of the primes in every sufficiently large dyadic interval there are
\[
          \frac{c\delta\,n}{U\ln(2r)}
     \quad\text{distinct generators of one exact order }q>\sqrt p,
     \qquad b_n(x)\le(1+\delta)n r/U .                              \tag{7}
\]
On the same primes at least \(c n/[U\ln(2U)\ln(2r)]\) generators of that order have \(\ln|S_n(x)|\le C n r/U\). Here \(c,C\) are absolute; how large the primes must be may depend on the finite input \(U,\delta\). This converts one finite low-rank label into a quantitative upper example at all later dyadic scales without assuming failure of Lehmer. By (10) of the one-prime test, the finite bound \(r\ll\ln K_U\) holds for all sufficiently large \(U\).

Choose a single algebraic number \(\alpha\) attaining the measured rank \(r\). If \(r<U\), a nonzero signed return makes it a nontorsion algebraic unit, of degree \(d\le r\) since its first \(d\) columns are independent and \(d<U\). If \(r=U\), choose \(\alpha=2\), \(d=1\). In both cases a proportion at least \(1/d\) of the primes in the dyadic limit admit a reduction \(z\) in the prime field: for the transitive Galois action on the \(d\) roots the expected number of fixed roots is one, each element fixing at most \(d\), and Chebotarev gives the assertion. Outside a zero-density set all such nonzero reductions have order \(q>\sqrt p\). Take the product of the nonzero norms of \(\alpha^j-1\) for \(j\le\sqrt X/(\ln X)^2\) to exclude small orders in an \(X\)-dyad, and use Ford's divisor-interval bound for \(p-1\) from there to \(\sqrt{2X}\). [Fixed-source order argument](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)

On a lower proportion at least \(c/d\) of all primes, these \(z\) exist and \(\gg B/\ln(2d)\) integers \(b\le B\) are coprime to \(p-1\), for each of the finitely many bounds \(B\to\infty\), \(B\le n\), used below. Indeed sieve out primes up to \(D=C_0(2d)^3\) first: at least \(\delta_D B-O_D(1)\) integers survive, with \(\delta_D=\prod_{\ell\le D}(1-1/\ell)\gg1/\ln(2d)\). Over all primes the mean of \(\sum_{\ell\mid p-1,\ D<\ell\le n}1/\ell\) is \(O(1/D)\) by Brun–Titchmarsh for these logarithmically small primes. Taking \(C_0\) large, the upper proportion of primes at which this sum exceeds \(\delta_D/2\) is less than \(1/(3d)\). On the remaining primes it costs at most \(B\delta_D/2\) candidates \(b\le B\). This step requires no independence between Frobenius and the divisors of \(p-1\).

Use \(x_b=z^{\,b^{-1}\bmod q}\). These are distinct for \(1\le b\le n<q\), all of order \(q\), and \(x_b^b=z\). Partition the \(n\) sites first modulo \(b\), then into consecutive blocks of at most \(U\) sites in each lane. There are at most \(n/U+b\) such blocks. A fully dissociated sublist restricts on each block to a native dissociated sublist at \(\alpha\), since native equalities survive reduction. Thus \(b_n(x_b)\le(n/U+b)r\). Take \(B=\lfloor\delta n/U\rfloor\) for (7).

For the support assertion it suffices to treat \(r/U\) below a small absolute constant; otherwise the binary count is already at most \(2^n\). The native rank lower bound \(r\gg U\min(1,\ln M(\alpha))\) then gives \(H=\ln M(\alpha)\ll r/U\). The integral [zonotope estimate (3)](../../solved-conjectures/research/lehmer-mahler-measure/how-long-the-full-binary-partition-lifts-at-a-slow-prime-multiplier.md#when-the-degree-and-discriminant-remove-the-logarithmic-loss), using \(|\operatorname{disc}P|\ge1\), gives \(\ln|S_l(\alpha)|\le lH+d\ln(Cl)\) for \(l\ge d\). For \(l\ge C' U\ln(2U)\), this is at most \(Cl r/U\). Take \(B=\lfloor n/[2C'U\ln(2U)]\rfloor\). Multiplying native sizes on the \(b\) lanes bounds the actual prime support and proves the claim.

In particular \(B_0=\lim_{U\to\infty} b_*(U)/U=\inf_{U\ge1}b_*(U)/U\) exists. Indeed the same single minimizing label gives \(b_*(N)\le\lceil N/U\rceil b_*(U)\) for every \(N\). For each fixed \(\epsilon>0\), (7) supplies a positive lower dyadic proportion with a linear-sized packet of generators of one order \(>\sqrt p\) and rank at most \(n(B_0+\epsilon)\), by first choosing a finite \(U\) and then \(\delta\). Conversely (1) bounds the rank of every mark of those orders below by \(c n B_0\).
