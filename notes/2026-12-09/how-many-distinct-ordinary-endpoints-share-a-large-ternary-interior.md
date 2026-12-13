# How many distinct ordinary endpoints share a large ternary interior?

Take a nonzero multiplier \(x\) at an odd prime, an arbitrary length \(n\), and write \(S_J=\{\sum_{i\in J}u_i x^i:u_i\in\{0,1\}\}\), \(S_n=S_{[0,n)}\), \(M=|S_n|\). Put \(E=-\ln\Pr(X=X')\) for independent fair binary endpoints at width \(n\). We count residues with weight one each. A single set of such residues supports a common signed box on many original sites. Every point of every box has many ordinary binary representatives, even with prescribed bits inside the box.

Fix integers \(q\ge1\), \(k=\lfloor n/q\rfloor\ge1\), \(1\le s\le k\), \(l=\lfloor k/s\rfloor\), and \(0\le t\le s\). On one interval of length \(k\) choose \(l\) consecutive disjoint cells of length \(s\). There are a set \(C\) of distinct residues and a mask \(T\) consisting of the **same** \(t\) relative positions in every cell. Put \(P_T=S_T-S_T\). For
\[
 d_s=\max\bigl(0,\lfloor s/2-\sqrt{s(E+\ln 2)/2}\rfloor\bigr),
 \qquad
 L=\frac{2^s e^{-E}}2\frac{\binom{d_s}t}{\binom st}.
\]
When \(t\le d_s\),
\[
 |C|\ge M^{1-1/q},\quad C+P_T\subset S_n,\quad
 |P_T|\ge M^{lt/(n+k-1)}.                                      \tag{1}
\]
At every \(y\in C\), every prescription of **all** \(lt\) bits on \(T\) is realized by at least \(\max(1,L)^l\) distinct ordinary words for \(y\), with the same fixed outside-cell bits for that center. For every \(a\in\{-1,0,1\}^T\), there are at least as many ordinary words for \(y+\sum a_i x^i\). The local tables and disjoint compensation cells work for the entire set of centers.

For instance let \(E=o(n)\), fix \(q\) and \(0<\zeta<1/2\), and take \(E+1\ll s=o(k)\) with \(s/(E+1)\to\infty\). Then there is a box on \((\zeta+o(1))k\) physical sites with at least \(M^{\zeta/(q+1)-o(1)}\) distinct displacements around each of \(M^{1-1/q}\) centers. Uniformly over each center, each prescribed pattern, and each signed displacement in the respective tests, the number of representatives is at least
\[
 \exp\!\left[k\left((1-\zeta)h_2\!\left(\frac{1/2-\zeta}{1-\zeta}\right)-o(1)\right)\right],       \tag{2}
\]
where \(h_2(u)=-u\ln u-(1-u)\ln(1-u)\). Taking \(q\to\infty\) sufficiently slowly instead gives \(M^{1-o(1)}\) centers, the same exponent per reserved site, and \(\ln |P_T|\ge(\zeta-o(1))\ln M/(q+1)\). These are statements about distinct centers and displacements separately. Their sums can coincide. At the natural prime width the exponents in (1) measure the observed support. The theorem allows that support to be subexponential in \(n\).

## How many representatives survive every prescribed pattern?

For a family \(F\subset\{0,1\}^s\), let \(m_F(T)\) be the smallest size of a fiber of restriction to \(T\), taking zero for a missing pattern. Compress coordinate \(i\) toward zero, moving a word with bit one down if its partner with bit zero is absent. This preserves total size and cannot increase \(m_F(T)\) for **any** \(T\). If \(i\notin T\) the counts are unchanged. If \(i\in T\), hold fixed the specified pattern on \(T\setminus\{i\}\). Among patterns on the remaining sites, the old two slices become their union and intersection, and the intersection is no larger than either old slice. Repeated compressions terminate at a downset \(B\).

For \(B\), the least frequent pattern on \(T\) is all ones: deleting the appropriate coordinates injects its completions into the completions of any other pattern. Hence
\[
 \sum_{|T|=t}m_F(T)\ \ge\ \sum_{b\in B}\binom{|b|}t.                 \tag{3}
\]
If \(|F|\ge2^s e^{-E}\), the elementary fair binomial tail bound \(\Pr(\mathrm{Bin}(s,1/2)<s/2-u)\le e^{-2u^2/s}\) shows that at least \(|F|/2\) elements of \(B\) have size at least \(d_s\). Thus one mask of size \(t\le d_s\) has \(m_F(T)\ge L\), and has positive minimum even if \(L<1\). Stirling's formula gives (2); its exponent also equals \(\ln2+\tfrac12h_2(2\zeta)-h_2(\zeta)\). The constant is sharp for the prescribed-pattern count in a single cell, even over primes: use \(x=1\), \(p>s\) and the central Hamming layer. For \(t\le\lfloor s/2\rfloor\) the all-ones pattern on any \(t\) sites has exactly \(\binom{s-t}{\lfloor s/2\rfloor-t}\) completions. The multiplier in this sharpness example has order one.

Take \(F\) to be the largest endpoint fiber in a cell. Its fair mass is at least the cell collision probability, which is at least \(e^{-E}\) by convolution with the other independent sites. Dilation by \(x\) transports the same table to every cell. Plant this endpoint in all \(l\) cells, setting any remaining bits of the chosen interval to zero. The shared-fiber deletion lemma gives a \(k\)-interval among the first \(q\) disjoint ones with \(|S_{\mathrm{complement}}|\ge M^{1-1/q}\). Indeed a uniformly sampled lexicographically first word for each distinct endpoint has entropy \(\ln M\); its restriction to each mask is still first for the restricted sum. The complements cover each index at least \(q-1\) times, so the chain rule gives the bound. Add a fixed representative of each complementary endpoint to the planted cells. This proves the count of centers. For a desired signed displacement choose the input bit zero at each positive request and one at each negative request, prescribing zero at any zero requests for definiteness. Flip precisely the requested bits. This injects the compatible representatives into the new fiber. [Shared-fiber deletion lemma](how-many-ordinary-endpoints-have-many-binary-representations.md)

To count displacements, translate the mask \(T\), normalized to lie in \([0,k)\), by each integer from \(1-k\) to \(n-1\). The resulting intersections cover each of the \(n\) sites exactly \(|T|\) times. Each restricted support is no larger than \(|S_T|\), since restricting a mask can only decrease its support and multiplication by a power of \(x\) preserves cardinalities. The same entropy chain rule gives \((n+k-1)\ln|S_T|\ge |T|\ln M\).

## A proper symmetric box on original generators

Let \(b\) be the largest number of original sites with distinct binary subset sums. In (1) one can keep a submask \(D\subset T\) with
\[
       |D|\ge c\,b\,lt/(n+k-1),\qquad |S_D-S_D|=3^{|D|},              \tag{4}
\]
for an absolute \(c>0\). Thus every center simultaneously contains a proper ternary box of that dimension, with the multiplicity conclusion of (1) at every point. Indeed a translate of a maximum binary-independent mask intersects \(T\) in at least \(b|T|/(n+k-1)\) sites by counting pairs. It remains to extract a fixed fraction with no relation of coefficient height two.

For a binary-independent list of length \(B\) in an odd-order abelian group, give each site an independent random sign. In a fixed orientation consider its zero sums using coefficients \(0,1,2\). The set \(O\) of sites used once determines the set \(J\) used twice, and conversely. This follows from binary independence after fixed sign changes and invertibility of two. The pairs form a partial matching on subsets, so Cauchy–Schwarz bounds the sum of \(u^{|O|+|J|}\) over them by \((1+u^2)^B\). Averaging signs and putting \(u=2\theta\) gives
\[
   \sum_{c:\,\sum c_i a_i=0,\ |c_i|\le2}\theta^{|\operatorname{supp}c|}
                    \le (1+4\theta^2)^B.                              \tag{5}
\]
A Bernoulli \(\theta\)-sublist consequently has expected number of height-two relations at most \(e^{4\theta^2B}\). Fix \(\theta=1/256\). For large \(B\), there is a sublist of length \(m\ge\theta B/2\) having at most \(2e^{4\theta^2B}\) such relations, by the binomial lower tail and Markov's inequality. Each fiber of its digits \(0,1,2\) has size at most this count, by subtracting one representative. Its lexicographic transversal has at least \(3^m e^{-8\theta m}/2\) words.

If the largest fully shattered mask of a ternary family has size \(v\), its cardinality is at most \(\sum_{j\le v}\binom mj2^{m-j}=3^m\Pr(\mathrm{Bin}(m,1/3)\le v)\). One proof takes the three slices in the last coordinate. Their total size is at most twice the size of their union plus the size of their triple intersection. The union has shattering dimension at most \(v\) and the triple intersection at most \(v-1\), giving the claimed recurrence. Since \(\Pr(\mathrm{Bin}(m,1/3)\le m/12)\le e^{-m/8}\) by the elementary squared-deviation bound, the transversal shatters at least \(m/12\) sites for large \(m\). A shattered mask in a lexicographic transversal has injective sums with the same alphabet: a collision would forbid its larger local pattern. Small nonempty lists are covered by decreasing the absolute constant, since any one nonzero generator has three distinct values in an odd prime group. This proves (4) for the power list. Binary independence itself excludes a zero generator in the group version.

## What a random layout reveals about the uniform measure in the chosen fiber

There is an exact cardinality-only extremal estimate in (3). Among all families of a fixed size, the smallest possible average of \(m_F(T)\) on \(t\)-site masks is attained by taking all words of the least available weights, with an arbitrary part of the last layer if needed. Indeed \(\binom jt\) increases with \(j\), so (3) is minimized there, and such a family is a downset for which (3) is equality. This also treats ties at the cutoff.

A quantitative consequence at sparse layouts is that almost all of the uniform fiber mass remains available at its natural scale under **every** prescribed pattern. Write \(e=\ln(2^s/|F|)\) for the actual deficit in a nonempty cell fiber, and \(R(T)=2^{|T|}m_F(T)/|F|\). Then \(0\le R\le1\). For a uniformly random \(t\)-site mask, \(1\le t\le s/4\),
\[
  \mathbb E_T[1-R(T)]\le C\left(t\sqrt{e/s}+t^2/s\right).             \tag{6}
\]
In particular when \(t\sqrt{(1+e)/s}\to0\), with probability tending to one all patterns have at least \((1-o(1))2^{-t}|F|\) ordinary representatives in the original fiber. The same layouts and the same counts apply at every chosen center after fixing its outside bits. With \(l\) independent cells, one can use the same sampled layout in each; the multiplicity guarantee in the product of the cells is \((R(T)2^{-t}|F|)^l\).

To see (6), let \(B\) be the downset obtained above and take a Bernoulli \(\theta\)-mask \(T\), for \(0<\theta\le1/2\). Starting with ones on \(T\), sample the other bits independently and fairly. The resulting word has product law of density \((1+\theta)/2\). For the downset its conditional probability of lying in \(B\) is exactly \(2^{|T|-s}m_B(T)\). It follows that
\[
 \mathbb E_\theta R(T)\ge
 \frac{\Pr_{(1+\theta)/2}(B)}{\Pr_{1/2}(B)}
 \ge\exp\!\left(\frac{s}2\ln(1-\theta^2)
       -\sqrt{se/2}\ln\frac{1+\theta}{1-\theta}\right).             \tag{7}
\]
For the second inequality apply Jensen to the likelihood ratio conditional on a fair word belonging to \(B\). Its mean weight deficit from \(s/2\) is at most \(\sqrt{se/2}\): exponential tilting gives for every positive \(a\) the bound \(e/a+sa/8\), by the fair binomial moment. Optimize in \(a\). For \(\theta=2t/s\), the Bernoulli mask has at least \(t\) sites with probability at least \(1/6\) by the second-moment bound at half its mean. Adding a site cannot increase \(R(T)\), since the two refined counts sum to the preceding count. Coupling uniform masks by random order and applying (7) proves (6).

## The best common layout can have exponentially small uniform probability at high order

Write \(n=\lceil\log_2 p\rceil\). Fix a nontorsion algebraic unit \(\beta\), and let \(B_j\) be its number of distinct binary endpoints at width \(j\). Suppose its logarithmic Mahler measure satisfies \(H<\ln2\). At a positive proportion of primes in every sufficiently large dyad one can choose a mark \(x\) of order \(>\sqrt p\) with the following property. For every sufficiently large **fixed** integer \(L\) the construction gives observed support exponent tending to \((\ln B_L)/(L\ln 2)\). Given \(Y\) sampled uniformly among its distinct occupied endpoints, every physically prescribed mask \(U\) satisfies
\[
 \Pr\{Y+S_U-S_U\subset S_n\}\le \exp(-c_{\beta,L}|U|),
 \qquad
 \Pr\{\text{every binary pattern on }U\text{ occurs at }Y\}
                            \le\exp(-c_{\beta,L}|U|).                 \tag{8}
\]
The same selected mark works for every mask. In particular, let a possibly randomized choice of mask of size at least \(t\) depend on \(Y\). If its success probability in either test is \(a\), the information in the choice satisfies
\[
                         I(Y;U)\ge a c_{\beta,L}t-h_2(a).             \tag{9}
\]
This counts information under the uniform law on occupied residues.

For Lehmer's degree-ten Salem number \(\beta=1.17628\ldots\), the fixed-\(L\) exponent can be chosen arbitrarily close to \(\log_2\beta=0.2342325\ldots\). There is also a sequence with exponent tending to this value exactly. For **any** prescribed \(u_n\to\infty\), \(u_n\le n\), it can be chosen so that the best uniform success probability over all common masks of size at least \(u_n\) tends to zero. In (8) the fixed constant is then replaced by one tending to zero as slowly as required. If Lehmer's conjecture fails, fixed seeds with arbitrarily small \(H>0\) give versions of (8)–(9) with arbitrarily small observed support exponents. The constants and the prime proportion may depend on the seed and \(L\).

Here are the prime and width details. In \(X<p\le2X\) put \(N=\lceil\log_2 X\rceil\). Pick an odd prime \(r\sim N/L\), independently of \(p\). We also allow \(L=L(N)\to\infty\) arbitrarily slowly. The prime number theorem suffices to make the relative error in this choice tend to zero. The native radical \(\alpha^r=\beta\) has degree \(r\) over \(K=\mathbb Q(\beta)\) for all sufficiently large prime \(r\). Indeed the class of a fixed nontorsion unit of \(K\) in its free unit group is divisible by only finitely many primes. If \(T^r-\beta\) had a proper factor of degree \(j\), the product of its roots would be in \(K\) and its \(r\)-th power would be \(\beta^j\), contradicting this by Bézout. The \(r\) independent lanes have lengths \(m_i=n/r+O(1)\), and the native endpoint count is exactly \(B=\prod_{i<r}B_{m_i}\).

For constant \(L\), all but \(o(r)\) of the lengths equal \(L\), so \(\ln B/n\to(\ln B_L)/L\). For variable \(L\) with \(L\to\infty\) and \(L=o(N)\), this ratio tends to \(\inf_{j\ge1}(\ln B_j)/j\) by submultiplicativity. To bound both the binary counts and the number of values that must be tested at primes, let \(D_j\) count the distinct values \(\sum_{i<j}c_i\beta^i\) with \(c_i\in\{-2,-1,0,1,2\}\). At a conjugate \(z\) their absolute values are at most \(2j\max(1,|z|)^{j-1}\). Enlarge these real intervals and complex disks by a fixed fundamental cell of the embedding lattice of \(\mathbb Z[\beta]\). Counting lattice points by volume, with each complex pair contributing twice to the real dimension, gives \(\ln B_j\le\ln D_j\le jH+O_\beta(\ln(2j))\). For the positive Lehmer root the native real binary sums have gaps at most one, by induction since \(1<\beta<2\). Their total range is at least \(\beta^{j-1}\), giving the matching lower exponent.

A positive proportion of the dyad has a reduction \(z\) of the fixed \(\beta\) of order \(>\sqrt p\). One can take the completely split primes of its fixed normal closure and discard the density-zero small-order exceptions by the dyadic norm and shifted-divisor estimates. Omit also \(p\equiv1\bmod r\), costing \(o(X/\ln X)\) by Brun–Titchmarsh. There is then a unique \(x\) with \(x^r=z\); these two elements have the same order. The polynomial of \(\alpha\) is the minimal polynomial of \(\beta\) at \(T^r\), so the reduction sends \(\alpha\) to \(x\). [Fixed-unit order estimate and Ford's divisor bounds](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees) · [Lehmer root example on prime dyads](how-randomly-deleted-vertices-recover-binary-growth-from-an-affine-spectrum.md)

At each of the at most two widths the number of distinct native values of height-two words at \(\alpha\) is exactly \(D=\prod_{i<r}D_{m_i}\), by independence of the lanes. For fixed \(L\), \(\ln D/n\to(\ln D_L)/L\). Thus the exact fixed-length sufficient test is \(\ln D_L<L\ln2\), which holds for all sufficiently large \(L\) when \(H<\ln2\). For growing \(L=o(N)\) the same lattice estimate gives \(\ln D\le nH+O_\beta(r\ln(2+n/r))=nH+o(n)\). Since \(\ln X=n\ln2+O(1)\), in either case \(D\le X^{1-\epsilon}\) for some fixed \(\epsilon>0\). This comparison uses a strict exponent gap.

Choose one word for each nonzero native height-two value at \(\alpha\). Two words giving the same native value have identical reductions at every marked root, since their difference is divisible in \(\mathbb Z[T]\) by the monic minimal polynomial. Each tested value has log absolute norm at most
\[
       r[K:\mathbb Q]\ln(2n)+(n-1)H.
\]
Here \(\alpha\) has the same Mahler measure as \(\beta\) because the roots over each conjugate are exactly its \(r\)-th roots. If a tested value vanishes at any marked root, the prime divides its norm. Each such value therefore excludes \(O_\beta(\ln(2n))\) dyadic primes, including when \(r\ln n\gg n\). Across both widths the number removed is \(O_\beta(X^{1-\epsilon}\ln(2n))=o(X/\ln X)\). At every remaining marked root, a height-two word vanishes precisely when its native value vanishes. This preserves every equality of ternary words with digits \(-1,0,1\), since their differences have height at most two. It also preserves every test of whether a binary endpoint plus a prescribed signed displacement belongs to \(S_n\), simultaneously over all masks and displacements: subtracting the candidate binary endpoint again gives a word of height at most two.

The lane values of a uniform distinct endpoint are now independent and uniform on their own supports. Each lane touched by \(U\) supplies one tested site, of native lane direction \(\beta^j\). Choose a real linear functional on the lane space positive at that direction. At an endpoint maximizing it, the selected bit is mandatory, and a further positive step in that direction leaves the support. This obstructs both tests in (8), including after reduction by the single-step checks. Each such lane has failure probability at least \(1/B_{m_i}\). Writing \(b=\max_i m_i\), every layout touches at least \(|U|/b\) lanes, hence the uniform bound is \(\exp[-|U|/(bB_b)]\). For fixed \(L\) we can use \(b\le L+1\). For growing \(L\), take it so slowly that \((2L+2)B_{2L+2}=o(\min(u_N,u_{N+1}))\); this proves the asserted moving version. Finally, under the product of the individual laws of \(Y\) and the adaptively chosen \(U\), success has probability at most \(e^{-c_{\beta,L}t}\). Applying binary relative-entropy data processing to the success event proves (9).

## How many distinct endpoints survive a direct deletion of sites?

On the same primes, let \(J\subset[0,n)\) be any retained set. Write \(R_i=\{j:0\le j<m_i,\ i+rj\notin J\}\) for the deleted exponents in lane \(i\), \(a_i=|R_i|\), and \(a=\sum_i a_i=n-|J|\). Write \(S_{R_i}(\beta)\) for their binary sums in the fixed seed field and \(b=\max_i m_i\). Then, simultaneously for every \(J\),
\[
 \frac{|S_J(x)|}{|S_n(x)|}
 \le \exp\!\left[-\sum_{i<r}\frac{|S_{R_i}(\beta)|-1}{B_{m_i}}\right]
 \le \exp\!\left[-\frac{1}{B_b}\sum_{i<r}\frac{a_i(a_i+1)}{2}\right]
 \le \exp(-a/B_b).                                                    \tag{10}
\]
Indeed the height-two sieve preserves the binary partition on every mask, so the ratio is the product of the corresponding native lane ratios. In a lane the full set is the sum of the retained and deleted supports. Two finite nonempty subsets \(A,B\) of the seed field satisfy \(|A+B|\ge |A|+|B|-1\), by sorting along a real linear functional injective on the relevant finite sets and following an increasing chain of sums. Thus the full lane gains at least \(|S_{R_i}(\beta)|-1\) over the retained lane. Divide by \(B_{m_i}\), multiply, and use \(1-z\le e^{-z}\).

For the middle bound, the deleted powers are distinct even up to sign because \(\beta\) is nontorsion. Choose a real linear functional giving them nonzero, pairwise distinct absolute values. Negate individual generators to make their projections positive, which translates the support. When adjoining the \(j\)-th generator in increasing order, at least \(j\) distinct projected sums exceed the previous maximum: add the new generator to the previous total, either as it stands or with one of the \(j-1\) earlier generators removed. Summing these gains proves \(|S_{R_i}(\beta)|-1\ge a_i(a_i+1)/2\).

In the moving construction, given any \(u_n\to\infty\) with \(u_n\le n\), take \(L\to\infty\) so slowly that \(B_b=o(u_n)\) at both possible dyadic widths. Equation (10) implies \(\max_{|J|\le n-u_n}|S_J(x)|/|S_n(x)|\to0\). There is a comparison on these very same primes. For Lehmer's positive Salem unit, \(R=\lfloor\ln2/\ln\beta\rfloor=4\). At \(z=x^r\), the fixed-source mask theorem with \(\eta=1/8\) gives a mask of at most \(3n/8+2\) sites retaining a fixed positive fraction of \(|S_n(z)|\). Both \(x\) and \(z\) generate the same subgroup of order \(>\sqrt p\), and both have support exponent tending to \(\log_2\beta\): at the fixed seed \(z\), every nonzero native binary difference has norm at most \(n^{[\mathbb Q(\beta):\mathbb Q]}e^{(n-1)H}<p\) for large \(p\). [Fixed-source Salem mask theorem, equation (1)](how-few-sites-reach-a-positive-fraction-of-the-sums-at-a-salem-prime.md)
