# What a short word for one half forces on the fair binary collision

At a prime \(p\), let \(c_m(y)\) be the collision probability of two independent uniform binary words on \(1,y,\ldots,y^{m-1}\), for \(y\in\mathbb F_p^\times\). Write \(S_m(y)\) for their endpoint support. Fix \(A,C>0\) and a nonintegral rational target \(a/b\) in lowest terms with \(b\ge2\). Put \(Q=\ln X\). Outside an \(O_{a,b,A,C}(Q^{-A})\) proportion of the primes \(X<p<2X\), the following estimate holds at once for every \(m,j\le CQ\), every integer digit cap \(1\le K\le p\), and every \(1\le w\le j\).

Let \(N_{j,w,K}(y)\) count the words on the first \(j\) sites with precisely \(w\) nonzero digits, each in \(\{1,\ldots,K\}\), that take the prescribed value. There is an exponent \(D=A+O(1)\) such that
\[
 \sum_{y\ne0}\max_{m,j,w,K}
 (c_m(y)-2^{-m})\,
 \frac{N_{j,w,K}(y)}{\binom jw K^w}
 \ll_{a,b,A,C}\frac{(\ln p)^D}{p}.                                    \tag{1}
\]
The maxima allow a different width, mask size and cap at each mark. The normalized fraction for all words with cap \(K\) is a binomial mixture of these fixed-weight fractions, so (1) holds for that fraction too. In particular, at \(n=\lceil\log_2 p\rceil\), with \(C>1/\ln2\), an actual hit of width \(j\) gives
\[
 |S_n(y)|\ \ge\ c_n(y)^{-1}
 \ \gg_{a,b,A,C}\ \frac{p}{1+(\ln p)^D(K+1)^j}.                       \tag{2}
\]
For a hit of weight \(w\), the denominator \((K+1)^j\) can be replaced by \(\binom jw K^w/N_{j,w,K}(y)\). Thus if \(c_n(y)\ge p^{-\delta}\) for fixed \(0<\delta<1\), the logarithm of this ratio at any successful layer is at least \((1-\delta)\ln p-O_{a,b,A,C}(\ln\ln p)\). The leading coefficient one applies to the actual fair collision entropy. An early prescribed value forces large support at the same multiplier on the same prime, with no order screen.

## A resultant summed before the mark is chosen

Let \(W\) be the difference of the two length-\(m\) binary words. It vanishes as a formal polynomial with probability \(2^{-m}\). Every nonzero realization has leading coefficient \(\pm1\), so each of its algebraic roots is an algebraic integer. For any integral digit polynomial \(U\), every \(U(\alpha)\) at such a root is an algebraic integer and hence differs from \(a/b\). In particular \(\operatorname{Res}(W,bU-a)\) is a nonzero integer. For \(\deg U<j\) and digits at most \(K\),
\[
 \ln|\operatorname{Res}(W,bU-a)|
 \le m\ln(1+|a|+b j K)+\tfrac j2\ln(2m).                              \tag{3}
\]
Indeed \(M(W)\le\|W\|_2\le\sqrt m\), and the triangle inequality at the roots of \(W\) gives (3). Each distinct common field root at \(p\) charges a separate factor \(p\). After leading-sign normalization, multiplication by \(bU-a\) on \(\mathbb Z[T]/W\) has absolute determinant the absolute resultant. Its cokernel surjects onto the product of the residue fields at all the distinct common maximal ideals, including those at different primes. Nonzero constant \(W\) has no such roots.

For any law on \(U\) chosen independently of \(W\) and of the dyadic prime, write \(h_U(y)=\Pr[bU(y)=a]\). Taking the expectation of (3), charging each \((p,y)\) at cost at least \(Q\), gives
\[
 \sum_{X<p<2X}\sum_{y\ne0}(c_m(y)-2^{-m})h_U(y)
 \le\frac{m\ln(1+|a|+bjK)+(j/2)\ln(2m)}{Q}.                          \tag{4}
\]
This charges all target roots on the same event. For a fixed composition law it also keeps the actual mass hitting that target.

Take \(U\) uniform on one of the layers in (1). For all \(K\le2X\) it is enough to use one larger integer cap for each integer \(h=\lceil w\ln K\rceil\): take the largest integer \(K'\) with \(w\ln K'\le h\). Then \(K\le K'\) and \((K')^w\le eK^w\). The fraction of hits at \(K\) is at most \(e\) times the fraction at \(K'\). The \(O_C(Q^5)\) choices of \((m,j,w,h)\) suffice, since \(h=O_C(Q^2)\). Each right side in (4) is \(O_{a,b,C}(Q)\), also for these rounded caps. Sum over all choices, bound the maximum for each \(y\) by this sum, and use Markov's inequality and \(\#\{X<p<2X\}\asymp X/Q\). This proves (1), for example with \(D=A+7\). The fixed target is nonzero at every sufficiently large prime, so the weight-zero term contributes nothing. Finally Cauchy–Schwarz gives (2).

If \(j=O(\ln p)\), \(w=O(1)\) and \(K=(\ln p)^{O(1)}\), one observed word already gives \(p c_n(y)=(\ln p)^{O(1)}\). The logarithmic mixing theorem then gives ordinary fair binary words of length \(O(\ln p)\) whose endpoint probabilities are all \((1+O((\ln p)^{-B}))/p\), for any prescribed \(B>0\). The constants may depend on the displayed fixed exponents. The witness may be chosen after seeing \(p,y\). [From one fair collision bound to logarithmic pointwise mixing](from-one-fair-collision-bound-to-logarithmic-pointwise-mixing.md)

## The prime exponent is attained above the square-root order

Take the target \(1/2\), \(y=2^{-1}\), \(j=2\), \(w=K=1\). The single nonzero digit at site one hits, giving layer fraction \(1/2\). At \(m=\lceil\log_2 p\rceil\) multiplication by \(2^{m-1}\) identifies the actual binary words with the consecutive integers \(0,\ldots,2^m-1\) modulo \(p\). Exactly \(2^m-p\) field residues have two representatives, so
\[
                   c_m(y)-2^{-m}=\frac{2(2^m-p)}{4^m}.
\]
Take dyads \(X=2^k\). On \(X<p<3X/2\), the last quantity is \(\asymp1/p\). The fixed-base order theorem gives \(\operatorname{ord}_p(2)>\sqrt p\) for all but a zero proportion of these primes. Thus no fixed positive power of \(p\) can be saved on the right of (1), even on high-order marks and for one short binary witness. The logarithmic factor and the sharpness of (2) at intermediate linear \(j\) are separate questions. [Erdős and Murty, On the order of \(a\) modulo \(p\)](https://mrammurty-ai.github.io/erdos-ram.pdf)

## The lower bound at every high-order mark

There is a complementary estimate at each sufficiently large prime, uniform at all \(y\) with \(\operatorname{ord}_p(y)>\sqrt p\). Take \(n=\lceil\log_2p\rceil\), \(v=-n^{-1}\ln c_n(y)\), and suppose \(v\to0\). Put \(L=\ln(1/v)\). Every integral word \(U\) of degree \(<j\) taking the value \(a/b\bmod p\) satisfies
\[
 \ln p\ \le\ (1+o(1))jv
       +O\!\left(\frac{nv\sqrt{\ln L}}{L^{3/2}}\,
                       \ln(1+|a|+b\|U\|_1)\right).                     \tag{5}
\]
In particular \(jv\ge(1-o(1))\ln p\) whenever the logarithm in the last term is \(o(L^{3/2}/(v\sqrt{\ln L}))\). At \(j=O(n)\), a word of coefficient sum \(n^{O(1)}\) implies
\[
   -\ln c_n(y)\gg
       \frac{n(\ln\ln n)^{3/2}}{\ln n\,\sqrt{\ln\ln\ln n}} .           \tag{6}
\]
The constants in (6) can depend on the two fixed bounds and the rational target.

Indeed the every-prime marked comparison gives a nontorsion unit \(\alpha\) reducing to \(y\), with log measure \(H\le v(1+o(1))\), whose native fair collision exponent at width \(n\) is at most \(nv(1+o(1))\). The independent first \(\min(d,n)\) powers at \(d=\deg\alpha\) give \(d=O(nv)\). The common-precision binary entropy estimate then gives \(d\ll nv\sqrt{\ln L}/L^{3/2}\), since \(\ln(n/d)\ge L-O(1)\). At this same unit, the nonzero norm of \(bU(\alpha)-a\) is a multiple of \(p\), and (5) follows by bounding its logarithm by \(jH+d\ln(1+|a|+b\|U\|_1)\). To invert (5) for (6), it suffices to treat \(v\le1/\sqrt{\ln n}\), since the complementary range already exceeds the claimed bound. Then \(L\ge\tfrac12\ln\ln n\) and \(jv=o(n)\). Here the degree estimate strengthens the earlier bound \(n\ln\ln n/\ln n\) for polynomial cost, which also applies at lower orders. [Every-prime marked comparison](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md) · [Native common-precision estimate (1)](fair-binary-growth-from-several-prime-directions-at-common-precision.md) · [Earlier rational-return estimate](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md)

## How many copies a dense signed relation can require

Suppose a signed return \(F\) at the mark has \(w\) nonzero coefficients and, after trimming its initial power, their indices belong to at most \(s\) arithmetic progressions of at most \(b_0\) sites with a common nonzero positive difference \(g\). Under the simple-root and short-width hypotheses of the [measure-calibrated covering theorem](the-time-for-repeated-binary-subset-sums-to-cover-the-prime-cycle.md#fewer-binary-copies-for-a-sparse-relation), its cofactor rounding can use an absolute coordinate error
\[
                           O\!\left(s^{3/2}\sqrt{b_0}\right).           \tag{7}
\]
All heights of \(F\) are at most one. In particular \(O_s(\sqrt w)\) ordinary binary copies suffice in that theorem when \(b_0=O(w)\). Neither the distance between the progressions nor \(g\) enters the error.

To see (7), partition the indices of the real cofactor by residue modulo \(g\) and then into consecutive blocks of \(b_0\) indices within each residue. One block can affect at most \(s(2b_0-1)\) output coordinates of the convolution by \(F\), since each progression contributes one interval of that many or fewer positions in its own output residue. The matrix of this block has entries bounded by one. Padding each column subset to a square matrix of side \(2sb_0\), Spencer's discrepancy theorem gives a signing with row sums \(O(\sqrt{s b_0})\). Successive binary rounding of the fractional parts, signing precisely the columns with odd numerators at each step, rounds all coefficients of the block to integers with that same order of error. At any given output site each progression involves at most two blocks in its one input residue class, so at most \(2s\) such errors add. This proves (7) and applies directly to the real cofactor in the covering theorem. The corresponding \(2\max(1,\lceil O(s^{3/2}\sqrt{b_0})\rceil)\) nonnegative binary copies absorb the symmetric digit range by a fixed translation. [Spencer, Six standard deviations suffice](https://doi.org/10.1090/S0002-9947-1985-0784009-0) · [Earlier block rounding for one interval](../../solved-conjectures/research/lehmer-mahler-measure/digit-height-for-covering-geometric-powers-and-their-local-quotients.md)

The square-root order is necessary even to hit \(1/2\) at the time \((\ln p)/H\), for an unbounded sequence of simple irreducible signed hosts whose occupied sites form one interval. For \(w=2^k\to\infty\) there are monic Littlewood polynomials \(P_w\) of degree \(w-1\), irreducible over \(\mathbb Q\), such that
\[
                       M(P_w)=(e^{-\gamma_{\rm E}/2}+o(1))\sqrt w,     \tag{8}
\]
where \(\gamma_{\rm E}\) is Euler's constant. In fact for independent uniform sign coefficients the normalized measure converges in probability to this constant. Modulo two every such polynomial equals \((T+1)^{w-1}\). With probability \(1/2\) its value at one is \(2\bmod4\), by the parity of the number of negative signs, so its translate by one is Eisenstein. Taking the intersection of these two events and normalizing the leading sign proves (8). Every nonzero signed multiple has at least \(M(P_w)^2\) terms by the coefficient two-norm bound. [Yakir, Lemma 1.3 at radius one](https://arxiv.org/pdf/2011.06234#page=2)

Fix one of these \(P_w\), put \(H=\ln M(P_w)\), and take an integer cap \(K\) with \(K+1<M(P_w)\). Choose \(\epsilon>0\) with \((1+\epsilon)\ln(K+1)<H\). At \(j=\lfloor(1+\epsilon)\ln X/H\rfloor\) there are at most \((K+1)^j=X^{1-\delta+o(1)}\) digit words for some fixed \(\delta>0\). Each nonzero integer \(\operatorname{Res}(P_w,2U-1)\) has log absolute value \(O_{w,K,\epsilon}(\ln X)\), so all but \(O_{w,K,\epsilon}(X^{1-\delta})\) primes in the dyad fail to hit \(1/2\) at any reduction of this host through width \(j\). Padding by zeros handles smaller widths. A positive proportion of dyadic primes have a root of \(P_w\), by Chebotarev for its fixed splitting field, and excluding the primes with a degree-one reduction of order at most \(\sqrt p\) costs a vanishing proportion. Its reductions are simple away from the fixed polynomial discriminant. Thus taking \(p\to\infty\) for each fixed \(w\), at actual high-order roots the half-target needs more than \((1+\epsilon/2)\ln p/H\) positions. This forces copy number at least \((e^{-\gamma_{\rm E}/2}-o(1))\sqrt w\) for a leading-time guarantee across these hosts. Their measures increase with \(w\). [Fixed-unit order sieve](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)
