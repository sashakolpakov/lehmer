# A logarithmic visit bound for power steps in every fixed-rank progression

Let \(p\) be prime, \(x\in\mathbb F_p^\times\), and \(1\le n\le\operatorname{ord}_p(x)\). Let
\[
 P=y+\sum_{j=1}^r[0,L_j-1]_{\mathbb Z}g_j,\qquad V=\prod_{j=1}^r L_j
\]
have positive integer lengths and arbitrary generators in the prime field. For every \(r\ge1\),
\[
 \#\{0\le i<n:x^i\in P\}
       \le C_r(1+n/\ln p)\ln(2V).                                      \tag{1}
\]
One can take \(C_r\le\exp(Cr^6\ln(2r))\) for an absolute constant \(C\). The bound applies to nonproper progressions as well. At \(n\asymp\ln p\) it is optimal in the dependence on \(V\), already for intervals. For example \(x=2,\ n=\lfloor\log_2 p\rfloor\) and the interval \([1,V]\) exhibit \(1+\lfloor\log_2 V\rfloor\) visits when \(V<2^n\) at odd primes. The [earlier all-prime estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-often-powers-visit-a-fixed-rank-progression-at-every-prime.md) gives power bounds in \(\ln(2V)/n\) and \(\ln(2V)/\ln p\) for general \(r\). The [rank-one logarithmic estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-often-geometric-powers-visit-short-arithmetic-progressions.md) has an elementary proof.

## A bounded-dimensional space sees only boundedly many progressions of powers

Let \(\alpha\ne0\) be algebraic with conjugates \(\lambda_1,\ldots,\lambda_d\), and put \(v(t)=(\lambda_1^t,\ldots,\lambda_d^t)\) for \(t\in\mathbb Z\). Suppose a finite nonempty set \(J\) of indices gives vectors spanning a space of dimension \(u\le R\) over \(\overline{\mathbb Q}\). Then \(J\) is covered by at most \(K_R\) sets, each either a singleton or an arithmetic progression \(a+b\mathbb Z\), \(b>0\), with
\[
                         [\mathbb Q(\alpha^b):\mathbb Q]\le R.           \tag{2}
\]
One can take \(K_R\le \exp(C R^6\ln(2R))\), independent of the original degree. The covering sets can extend beyond \(J\).

If there are two or more indices, put \(a=\min J\) and take \(b\) to be the gcd of their differences from \(a\). In the orbit \(a+b\mathbb Z\), the full vector span has dimension equal to the number of distinct \(\lambda_i^b\), by Vandermonde and the nonzero factors \(\lambda_i^a\). This number is the degree in (2). Stop if the full span has dimension at most \(u\).

Otherwise choose \(u+1\) coordinates with distinct \(\lambda_i^b\). There is a nontrivial relation on these coordinates that vanishes on the span of the observed vectors. Discard zero coefficients. At every observed \(t=a+bk\), select a nonempty inclusion-minimal vanishing subsum of this relation. It has at least two terms. Divide by one term. On a fixed choice of the subsum and its pivot, the ratios \(((\lambda_i^b/\lambda_j^b)^k)_i\) lie in a group of rank at most one. The resulting equation has only \(O_R(1)\) nondegenerate solutions in this group, by the unit equation theorem. In one variable the solution ratio is fixed directly. Counting subsums and solutions, one may use \(2^{R+1}(8R)^{4R^4(R+2)}\) fibers per stage. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/92f49bf5-bb0c-4d6e-a1b5-1022e0f59195/Duke5.pdf#page=27) · [Earlier unit equation theorem and recurrence argument](https://arxiv.org/pdf/math/0409604)

For a fixed ratio tuple with a preimage, the allowed \(k\)'s form a coset of a subgroup of \(\mathbb Z\). It is a singleton or a proper subprogression because at least one ratio base differs from one. All the observed indices cannot lie in this fiber, by the definition of the gcd \(b\). The coordinate equalities prescribing the ratios are linear equations on \(v(t)\), with the \(\lambda_i^a\) factors restored. At least one equation fails at some observed index outside the fiber. Consequently the span of the observed vectors in this fiber has dimension strictly below \(u\). Reapply the argument separately to each nonempty fiber, always taking the gcd for its own observed indices. Branching can occur on at most \(R\) levels. Raising the displayed fiber bound to the power \(R\) proves the claim.

## Lifting the coordinate relations on each interval

Put \(Q=\ln p,\ B=\ln((r+2)(r+1)! V)\), and let \(m\) be the number of hits. We can assume \(m\ge2(r+2)\) and \(B<Q/4\), since otherwise (1) follows from \(m\le n\) or from the bounded count. Select one tuple of coordinates for every hit. Any \(r+2\) of their columns \((1,t_1,\ldots,t_r)\) have a nonzero integral relation of coefficient one-norm at most \(e^B\). Choose a minimally dependent sublist and use signed maximal minors on independent rows. Each determinant is bounded by \((r+1)!V\). This relation also annihilates the corresponding \(x^i\). It involves at least two sites since the top coordinate is one.

Some interval of \(O((r+2)n/m)\) consecutive exponents contains \(r+2\) hits, by dividing the word into \(\lfloor m/(r+2)\rfloor\) intervals. A relation there, shifted to start at zero, gives an integral polynomial vanishing at \(x\). Its coefficient bound is less than \(p\). Choose a primitive irreducible integer factor \(F\) vanishing at \(x\), with root \(\alpha\), degree \(d\ll(r+2)n/m\), and \(H=\ln M(F)\le B\). The root is nonzero. If \(dB>Q/4\), the degree bound gives \(m\ll (r+2)nB/Q\), as required. Henceforth \(dB\le Q/4\).

If \(H>0\), use consecutive intervals of length \(T=\lfloor Q/(2H)\rfloor\), shortening the last. There are at most \(1+4nH/Q\) intervals. If \(H=0\), use the full word as a single interval. For any of the determinant relations among \(r+2\) hits in one interval, let \(D\) denote its polynomial with the initial monomial removed. It vanishes at \(\alpha\). Otherwise \(p\) divides the nonzero integer \(\operatorname{Res}(F,D)\), whose magnitude is at most \(\|D\|_1^d e^{H\deg D}<p\). This also accounts for nonmonic \(F\). Hence any \(r+2\) vectors \(v(i)\) from hits in this interval are linearly dependent, and their combined span has dimension at most \(R=r+1\). Apply (2) inside the interval.

If \(H=0\), then \(\alpha\) is a root of unity of order \(j\) with \(\operatorname{ord}_p(x)\mid j\). In a positive-stride covering progression, the order of \(\alpha^b\) is at most \(2R^2\), by \(\varphi(l)\ge\sqrt{l/2}\) and (2). All powers \(\alpha^i\) on the full observed interval are distinct since \(n\le j\). Thus each such progression accounts for at most \(2R^2\) hits.

If \(H>0\), fix a positive-stride covering progression and put \(\beta=\alpha^b\). Its absolute logarithmic height satisfies
\[
 h(\beta)=bH/d\ \ge\ H/R,\qquad h(\beta)\ge c_R>0.                    \tag{3}
\]
The first follows from \(d\le b[\mathbb Q(\alpha^b):\mathbb Q]\). The second is Northcott finiteness and nontorsion in bounded degree. An elementary quantitative choice \(c_R=\exp(-C R^2)\) suffices. Indeed there are at most \(\exp(C R^2)\) algebraic numbers of degree at most \(R\) and Mahler measure at most \(e\), by bounding their polynomial coefficients by \(e2^R\). The distinct positive powers of \(\beta\) through \(\lfloor1/(R h(\beta))\rfloor\) all belong to that finite set.

If \(D(\beta)=0\) for an integer polynomial of one-norm at most \(e^B\), the gap \(g\) from its highest exponent to the next obeys \(g h(\beta)\le B\). For a leading coefficient \(a\) and sum \(S\) of the other coefficient magnitudes, comparison at expanding archimedean places bounds their contribution to \(g h(\beta)\) by \(\ln(\max(|a|,S)/|a|)\). The ultrametric inequality at the finite expanding places contributes at most \(\ln |a|\). This proves the bound. [Height-gap argument, equation (4)](../../solved-conjectures/research/lehmer-mahler-measure/how-often-powers-visit-a-fixed-rank-progression-at-every-prime.md#transfer-on-windows-adapted-to-the-height)

Measure spacings inside the covering progression in steps of \(b\). If \(r+2\) hits were pairwise spaced by at least \(\lfloor B/h(\beta)\rfloor+1\), their determinant relation would give just such a polynomial at \(\beta\), after dividing by the lowest power of \(\alpha\). Every possible highest gap would exceed \(B/h(\beta)\), a contradiction. Greedy selection therefore bounds the hit count in this progression and interval by \((r+1)(1+B/h(\beta))\). By (3) this is \(O_R(\min(B,B/H))\), since \(B\ge1\) and \(H\le B\). Multiplying by the covering count and by \(1+4nH/Q\) gives \(O_r(B+nB/Q)\). The singletons obey the same bound per interval. Absorbing the explicit rank factors into \(C_r\) proves (1).

## An independent stride at intermediate widths

Write \(\theta=m/n>0\). There are constants \(c_r>0\) and \(D_r<\infty\) such that if
\[
             m\ge D_r,\qquad B\le c_r\theta\ln p,                     \tag{5}
\]
then one integer \(j\le D_r/\theta\) has the following property. All subset sums on the **entire** stride \(0,j,2j,\ldots<n\) are distinct at \(x\). In particular \(\ln|S_n(x)|\ge(\ln2)m/D_r\). This applies also when \(n/\ln p\to0\), where the volume bound in (5) can permit a positive density of hits.

Keep the constant coordinate in the orbit vectors, writing \((1,v(i))\). Each lifted determinant relation annihilates this coordinate too. The covering argument works unchanged for this enlarged list of bases. At a nontorsion root the full dimension on a progression of stride \(b\) is then \(1+[\mathbb Q(\alpha^b):\mathbb Q]\), so its terminal power degree is at most \(r\). Under (5) the case \(dB>Q/4\) contradicts the bound on \(m\) for sufficiently small \(c_r\), and the torsion bound contradicts \(m\ge D_r\) for sufficiently large \(D_r\).

For the remaining nontorsion root, put \(h_0=H/d\). In each interval its occupancy is both \(O_r(1+B/h_0)\) and \(O_r(1+B/H)\), by the terminal spacing argument. Applying the first to the constant term and the second to the \(4nH/Q\) term in the window count gives
\[
             m\ll_r 1+B/h_0+nB/Q .
\]
Condition (5) implies \(nh_0\ll_r B/\theta\). The total number of terminal pieces is \(O_r(1+nH/Q)\), which is at most \(m/4\) by (5), after adjusting constants. If every nonsingleton piece had stride \(b>D'_r/\theta\), an interval of length \(\ell\) would account for at most one hit per piece plus \(K_{r+1}\ell\theta/D'_r\) further hits in total. Summing would give less than \(m\) hits for large \(D'_r\). We obtain a stride \(b\ll_r1/\theta\) with at least two hits and \(\deg\beta\le r\) for \(\beta=\alpha^b\).

If \(\beta\) is not an algebraic unit, no signed polynomial with extreme coefficients of magnitude one can vanish at \(\beta\). Take \(k=1\). If \(\beta\) is an algebraic unit, it has a conjugate with logarithmic modulus at least \(h(\beta)\ge c'_r>0\), by (3). Take \(1\le k\ll_r1\) making that modulus to the power \(k\) at least two. The highest nonzero coefficient then dominates lower terms of any signed word evaluated at this conjugate to power \(k\). In both cases a nonzero difference on the stride \(bk\), with its initial monomial removed, yields a polynomial in \(\beta\) of degree \(<n/b\), one-norm at most \(1+n/b\), and nonzero value. Its absolute resultant with the primitive minimal polynomial of \(\beta\) has logarithm at most
\[
 r\ln(1+n/b)+(n/b)\ln M(\beta)\ll_r (n/b)h(\beta)=nh_0 .
\]
Here \(h(\beta)\ge c'_r\), also in the nonunit case. This is less than \(Q\) under (5). The minimal polynomial of \(\beta\) vanishes at \(x^b\), since its substitution at \(T^b\) is integrally divisible by the primitive \(F\). Thus none of these differences can vanish modulo \(p\). This proves (5)'s assertion with \(j=bk\).

## Consequences for the original Cayley graph and binary sums

Give the \(2n\) labeled steps \(\pm x^i\) equal weight. For a nonempty \(A\subseteq\mathbb F_p\) write \(\Phi(A)=\sum_{i<n}|(A+x^i)\setminus A|/(n|A|)\), its one-step escape probability. For any progression as above, put \(\eta=C_r(1/n+1/\ln p)\ln(2V)\). Then
\[
          \frac{|A\cap P|}{|A|}\le \Phi(A)+\eta .                      \tag{4}
\]
The total multiplicity of translates \((A\cap P)+x^i\) inside \(A\) is at least \(n(|A\cap P|-|A|\Phi(A))\). At each point \(z\in A\) it is at most \(n\eta\), by (1) for \(z-P\). For a union of progressions the same proof gives (4) with the sum of their \(\eta\)'s and just one copy of \(\Phi(A)\).

For the symmetric averaging operator \(T\) on the same graph, \(T1_P\le\eta\) pointwise at every translate. Thus also \(T^2 1_P\le\eta\). Schur's test on the symmetric nonnegative kernel \(1_P T^2 1_P\) gives \(\|1_P T\|_{2\to2}\le\sqrt\eta\). Every unit vector in the span of eigenvectors with \(|\lambda(T)|\ge a>0\) has squared mass on \(P\) at most \(\eta/a^2\), by inverting \(T\) on that span.

In particular let \(A=S_n(x)\) be the actual set of binary endpoints and \(h=\ln |A|/n\). Its conductance is at most \(h/(2\ln 2)\). At \(n\asymp\ln p\), each rank-\(r\) progression of volume \(\le |A|^k\) (\(k\ge1\)) therefore captures at most \(O(C_r k h)\) of the distinct endpoints, with constants depending on the width comparison. If \(h\to0\), the same conclusion tends to zero for fixed \(k\) and even for ranks \(r\le c[\ln(1/h)/\ln\ln(1/h)]^{1/6}\) with a sufficiently small absolute \(c\). This holds at every prime. It leaves open the possibility of a small support spread across many different progressions. [Binary support conductance](../../solved-conjectures/research/lehmer-mahler-measure/the-binary-support-itself-is-a-small-cut-in-the-power-cayley-graph.md)

## Additive energy of the set of distinct endpoints

For the same binary support at \(n\asymp\ln p\), let \(\Lambda\) be the number of ordered quadruples in \(A^4\) with \(a+b=c+d\), divided by \(|A|^3\). With an absolute \(c>0\), as \(h\to0\),
\[
                     \Lambda\ll [\ln(1/h)]^{-c}.                       \tag{6}
\]
Thus a uniformly sampled pair of distinct-endpoint choices, drawn independently with replacement, has sum in any specified translate of \(A\) with probability at most \(\sqrt{\Lambda}\), by Cauchy–Schwarz. Also \(|A+A|\ge |A|/\Lambda\). These statements use the uniform distribution on the set of attainable values.

Write \(K=1/\Lambda\). The polynomial Balog–Szemerédi–Gowers theorem gives \(A'\subseteq A\) of size at least \(K^{-O(1)}|A|/C\) and sum-doubling constant at most \(C K^{O(1)}\). Green–Ruzsa supplies a containing proper coset progression of rank at most \(C K^{O(1)}\) and size at most \(|A|\exp(C K^{O(1)})\). If \(K\ge [\ln(1/h)]^c\), (6) already follows. Otherwise, for sufficiently small fixed \(c\), the subgroup in the progression is trivial because its size bound is below \(p\) since \(\ln |A|=nh\), \(n\asymp\ln p\), and \(1/n=O(h)\). Properness makes its volume equal to its size. Applying (4) and the explicit rank dependence in (1) gives
\[
             C^{-1}K^{-O(1)}\le O(h)+h\exp(C K^{O(1)}).
\]
Choosing \(c\) small enough makes the right side at most \(h^{1/2}\) for small \(h\), contradicting \(K<[\ln(1/h)]^c\). This proves (6). It gives an obstruction to a slow word whose distinct endpoints also have large additive energy. [Balog–Szemerédi–Gowers theorem](https://ocw.mit.edu/courses/18-225-graph-theory-and-additive-combinatorics-fall-2023/resources/lecture-25-structure-of-set-addition-v-additive-energy-and-balog-szemeredi-gowers-theorem/) · [Green and Ruzsa, Freiman's theorem](https://arxiv.org/abs/math/0505198)

The progression inside the fourfold sum and difference set of \(A'\) gives a stronger estimate. At every prime in the same regime, for sufficiently small \(h\),
\[
 \Lambda\le
    \exp\!\left[-c\left(\frac{\ln(1/h)}
                              {\ln\ln(1/h)}\right)^{1/36}\right] .       \tag{7}
\]
Put \(U=\ln(2K)\) and \(J=\ln(1/h)\). The subset \(A'\) above is nonempty and has \(|A'+A'|\le K'|A'|\) for \(K'\le \exp(CU)\). Apply Sanders' theorem in the additive group of the prime field with both input sets equal to \(A'\). It gives a proper symmetric coset progression \(M\subseteq 2A'-2A'\) of rank at most \(CU^6\) and size at least \(\exp(-CU^6\ln(2+U))|A'+A'|\). [Sanders, Theorem 1.1](https://arxiv.org/pdf/1011.0107#page=1)

Plünnecke–Ruzsa gives \(|M|\le K'^4|A'|\) and \(|A'+M|\le K'^5|A'|\). Since \(M=-M\), averaging over \(A'+M\) yields a translate \(z+M\) with \(|A'\cap(z+M)|\ge |A'||M|/|A'+M|\). Consequently
\[
                 \frac{|A\cap(z+M)|}{|A|}
                         \ge \exp(-C U^6\ln(2+U)).
\]
Suppose \(U\le c_0(J/\ln J)^{1/36}\) with a small absolute \(c_0>0\). Then \(\ln |M|\le nh+CU=o(\ln p)\) as \(h\to0\), using \(n\asymp\ln p\) and \(1/n=O(h)\). The subgroup in \(M\) is trivial, so its parameter volume is exactly \(|M|\). Combining (4) with \(C_r\le\exp(Cr^6\ln(2r))\) bounds the same fraction above by
\[
       O(h)+O\!\left((h+U/n)
                      \exp(C U^{36}\ln(2+U))\right).
\]
For small enough \(c_0\) this is at most \(e^{-J/2}\) for large \(J\), whereas \(U^6\ln(2+U)=o(J)\). This contradiction gives (7), after reducing \(c\) to absorb the factor two in \(2K\). For example the ratio \(|A+A|/|A|\) is at least the reciprocal of the right side of (7). The constants implicit in the width comparison only affect how small \(h\) needs to be.
