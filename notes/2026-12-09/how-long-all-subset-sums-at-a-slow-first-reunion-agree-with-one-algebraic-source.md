# How long all subset sums at a slow first reunion agree with one algebraic source

Take a prime in \((X,2X]\), put \(n=\lceil\log_2p\rceil\), and write \(Y_j(x)\) for the number of binary subset sums of \(1,x,\ldots,x^{j-1}\). Let \(g=g_p(x)\) be the probability that two fair affine walks first reunite at precisely \(n\) and that their same tapes have distinct terminal values at \(-x,x^2,-x^2\). For a fixed \(0<\kappa<1/2\), consider **every** multiplier with \(g\ge X^{-\kappa}\). The [single-factor theorem](two-consecutive-first-reunions-of-binary-walks-with-three-fixed-comparisons.md#which-factor-carries-a-slow-first-return) selects an irreducible nontorsion unit polynomial \(P_x\) reducing to zero at \(x\). Its root is denoted by \(\alpha\).

Two different levels of agreement hold as the width changes.

* Let \(0<\theta<(1-\kappa)\ln2/\ln3\). Except at a proportion \(X^{-1+\max(2\kappa,\kappa+\theta\log_2 3)+o(1)}\) of the dyadic primes, every such mark has **exactly the same partition of the binary words** as \(\alpha\) up to and including the first width where \(Y_j(x)\ge X^\theta\). The algebraic and modular first crossing times agree.
* Fix \(A>0\). Except at a proportion \(O_A((\ln X)^{-A})\) of primes, all these marks, at all widths \(j\ge1\), satisfy
\[
       \frac{Y_j(\alpha)}{1+L_X Y_j(\alpha)/(Xg)}
             \ \le\ Y_j(x)\ \le\ \min(p,Y_j(\alpha)),                    \tag{1}
\]
where \(L_X=(\ln X)^{C_A}\) for a fixed constant \(C_A\). Through \(j\le n^2\), at most a fraction \(L_XY_j(\alpha)/(Xg)\) of the **distinct algebraic endpoints** share their modular residue with a different endpoint. Thus when \(g=p^{-o(1)}\), (1) gives relative error \(o(1)\) in the count through any width where either count stays below \(p^{1-\varepsilon}\), for every fixed \(\varepsilon>0\). The estimate for a small observed modular count follows by rearranging (1).

One can also stop using the **observed difference set**. Outside the same type of inverse-logarithmic exceptional set, the binary partition is exact through the first width where
\[
               |S_j(x)-S_j(x)|\ \ge\ Xg/(\ln X)^{C'_A},
                                                                        \tag{2a}
\]
where \(S_j\) is the ordinary binary endpoint set. Thus for a subpower-slow return the presence of even one spurious binary equality requires a difference set of size at least \(p^{1-o(1)}\) on these primes. This is an assertion about every pair of tapes.

In both results the factor is the same at every width, may vary with the mark and the prime, and is selected using only the original width-\(n\) event. The restriction on \(\theta\) in the first assertion pays for testing every possible equality. The second assertion counts the endpoints that could be affected by coincidences.

## Resultants after choosing one representative per algebraic value

At each passing word \(W\) choose the first marked irreducible factor in a fixed ordering. The three comparison tests eliminate every cyclotomic factor, since one of \(-u,u^2,-u^2\) is a conjugate of each root of unity \(u\). Write \(q_P(p,x)\) for the conditional probability of selecting \(P\) given passage at \(x\). Thus \(gq_P\) is the unconditioned weight with which a frozen first tape selects this label. A pair of independent first tapes choosing distinct factors charges their nonzero resultant. Summing the root-product bound for these resultants gives
\[
        \mathbb E_p\sum_x g^2(1-\max_P q_P)\ll n_{\max}^2/X,             \tag{2}
\]
with \(n_{\max}=\lceil\log_2(2X)\rceil\), as in the single-factor theorem. Thus the most frequent factor \(P_x\) has \(q_{P_x}\ge1/2\) simultaneously on the selected marks except at a fraction \(X^{-1+2\kappa+o(1)}\) of primes. A word passing in the field and assigned to \(P_x\) is also a passing first return at \(\alpha\). In particular its native ordinary collision probability \(c_n(\alpha)\) is at least \(g/2\) at these marks.

For any given irreducible factor \(P\) of a frozen first tape, choose the representatives below over \(\mathbb Q\), independently of the reducing prime and root. If a word \(V\) with coefficient magnitudes at most \(B\), of width \(j\), does not vanish at a root of \(P\), the total number of its common residue roots with \(P\) at dyadic primes is at most
\[
        [ (\deg P)\ln(Bj)+(j-1)\ln M(P)]/\ln X .                         \tag{3}
\]
Indeed each distinct residue root at a prime costs a factor of that prime in the algebraic norm. Evaluation at all the distinct roots gives independent quotient coordinates of the cokernel of multiplication by \(V\) on the power order. The archimedean product bound gives the numerator. The sum of the degrees of the factors of a frozen word is at most \(n\), and their log measures sum to at most \((\ln n)/2\). For \(j\le n^2\) and fixed \(B\), even a polynomial number of applications of (3) cost only a polynomial in \(\ln X\). There are at most two original widths in the dyad; do the accounting separately for each.

For (1), fix \(P,j\), and choose one binary representative for each of the \(Y=Y_j(\alpha_P)\) algebraic values. Draw twice independently, uniformly on the distinct values. At a reducing mark put \(\Delta_{P,j}(p,x)\) equal to the probability of a modular coincidence between *unequal* native draws. Apply (3) to their difference whenever it is nonzero natively, then average. The resulting cost has no factor of \(Y\). Summing over all \(j\le n^2\) and the factors of the frozen word, averaging that word, and dividing by the dyadic prime count gives
\[
     \mathbb E_p\sum_x g\sum_P q_P(p,x)
                 \sum_{j\le n^2}\Delta_{P,j}(p,x)\ll (\ln X)^C/X .       \tag{4}
\]
In freezing the first word one can overcount by all its marked factors. The representative rule uses only the factor and width, so it remains valid under this averaging.

By Markov's inequality the sum inside (4) is at most \(L_X/(4X)\) outside the asserted exceptional set, after increasing \(C_A\). By (2) the majority term there has weight at least \(g/2\). At each width \(j\le n^2\) the modular collision probability of the uniform representative draws is therefore at most \(1/Y+L_X/(2Xg)\). Cauchy–Schwarz gives the stated lower bound with \(L_X/2\). There are \(Y^2\Delta_{P,j}\) ordered pairs of different endpoints sharing a residue, so at most this many endpoints can participate.

For \(j>n^2\), use monotonicity. For every nontorsion factor of a width-\(n\) signed word, Dobrowolski's degree bound and the native fair atom bound give \(\ln Y_{n^2}(\alpha_P)\gg n^2(\ln\ln n/\ln n)^3\). This exceeds \(2\ln X\) uniformly for large \(X\). Hence \(Y_j(x)\ge Y_{n^2}(x)\ge Xg/L_X\), which proves (1) beyond the cutoff. [Degree and atom bounds in the prime-average proof](two-meetings-of-affine-walks-at-a-geometric-time-and-at-the-original-width.md#unconditional-decay-of-the-normalized-success-probability)

## Preserving every equality up to the observed crossing

For a factor \(P\) let \(J(P)\) be the first width with \(Y_{J(P)}(\alpha_P)\ge X^\theta\). It is at most \(n^2\) by the same degree bound, and the support there has size at most \(2X^\theta\) since one new bit at most doubles it. The cardinality comparison for a cube in an abelian group gives
\[
 \left|\left\{\sum_{i<J(P)}u_i\alpha_P^i:
                          u_i\in\{-1,0,1\}\right\}\right|
                          \le (2X^\theta)^{\log_2 3}.
\]
This is the three-digit case of the compression inequality. Shifting the digit interval preserves the size. [Subset-sum compression for wider digits](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-dissociation-controls-the-size-of-every-wider-digit-box.md)

Choose one signed representative for every nonzero value in this last set. If any nonzero native value merges with zero at a reducing mark, the representative also merges there. Thus (3) and a union bound show that the prime-mean total weight \(\sum_x g\sum_P q_P\) on failing factor-mark pairs is at most \(X^{-1+\theta\log_2 3+o(1)}\). This tests the entire difference box, including all earlier widths by zero padding. An affected majority label at any selected mark costs at least \(X^{-\kappa}/2\). Combining with (2) proves the first assertion. The modular crossing cannot precede the native one since reduction is surjective on endpoints. Exact agreement at the native crossing gives equality of the two stopping times.

For (2a), put marks with \(a/2<g\le a\) into dyadic bins in \(a\). There are \(O(\ln X)\) bins in the range of interest. Put \(T_a=Xa/(\ln X)^{C'_A}\), and fix a candidate native label \(P\). Let \(J_3\) be the first width where its native difference set has more than \(2T_a\) values. This is at most \(n^2\), and the difference set at that width has at most \(6T_a\) values. A union bound using one representative of every nonzero difference again tests all binary equalities through \(J_3\). Its contribution to the exceptional prime proportion in this bin is at most \(T_a(\ln X)^C/(Xa)\), since a failing majority label costs at least \(a/4\).

At that same width also test two uniform representatives of distinct-value labels for the signed endpoint set, drawn independently with replacement. If the observed difference set has size at most \(T_a\), Cauchy–Schwarz gives collision probability at least \(1/T_a\); its native diagonal is smaller than \(1/(2T_a)\). Thus the excess is at least \(1/(2T_a)\). The norm charge as in (4), now with digit differences bounded by two, gives another exceptional fraction at most \(T_a(\ln X)^C/(Xa)\) per bin. This uses only the single width \(J_3\), selected before reduction. Choose \(C'_A\) large enough to sum over all bins. At each remaining mark the observed difference set exceeds \(T_a\) by \(J_3\), so its first crossing of the threshold in (2a), which is at most \(T_a\), occurs at or before \(J_3\). Every binary equality is already covered to that time.

This also supplies a lower bound on the length of the exact comparison in terms of the observed probability alone. Put \(s=\ln(2/g)/n\). At the native mark a dissociated sublist (a sublist on which all binary sums are distinct) of size \(b\) gives \(c_n(\alpha)\le 2^{-b}\) by conditioning on the complementary bits. Thus \(b\le ns/\ln 2\). The same cube-compression inequality gives \(Y_n(\alpha)\le\sum_{i\le b}\binom ni\). For small \(s\) this has logarithm \(O(ns\ln(2/s))\). Splitting into consecutive length-\(n\) blocks yields
\[
       \ln Y_j(\alpha)\le\lceil j/n\rceil\ln Y_n(\alpha).
\]
Consequently along slow marks with \(s\to0\) all binary partitions agree for at least \(c_\theta n/[s\ln(2/s)]\) sites. This exceeds every fixed multiple of the original observation width. By applying the stopping argument to the signed differences of two *signed* words, the same result holds for the signed-word partition with \(\log_2 5\) in place of \(\log_2 3\) and the stopping size still measured by the ordinary binary support. In particular all signed words of width \(d=\deg P_x\) are distinct modulo \(p\) at these marks: they are distinct in the algebraic power basis and \(d\le n\).

## All orders of additive relations, selected in the prime cycle

One can test an arbitrary number of added endpoints at once. Outside \(O_A((\ln X)^{-A})\) of the primes, for **every** selected mark, every width \(j\) and every positive integer \(k\) with
\[
                 |kS_j(x)-kS_j(x)|\le Xg/(\ln X)^{D_A},                \tag{5}
\]
reduction preserves all equalities and inequalities between sums of \(k\) binary endpoints at that width. In additive-combinatorial terminology it is a Freiman isomorphism of order \(k\) on the binary endpoint set. Here \(kS\) permits repetitions and \(D_A\) is a sufficiently large fixed constant. Both the cutoff and the cardinality on the left are measurable in the prime cycle.

Indeed, for every bin \(a/2<g\le a\), set \(T_a=Xa/(\ln X)^{D_A}\). For each frozen factor \(P\) and each \(j\le n^2\), choose the **first** cap \(B\) at which the native image of \([-B,B]^j\) has size greater than \(2T_a\). The cap is at most \(\lceil T_a\rceil+1\) since the constant digit alone gives \(2B+1\) values. Over the preceding cap choose one representative for each nonzero value, at most \(2T_a\) of them. Formula (3) tests every possible zero up to that cap. At cap \(B\) itself use the two-representative probability estimate. If the image has at most \(T_a\) modular values, its excess collision probability is at least \(1/(2T_a)\). The log of the coefficient bound of each tested difference is \(O(\ln X)\), even if \(B\) is large. Both exceptional fractions cost \(T_a(\ln X)^C/(Xa)\), permitting the sums over widths and bins by the choice of \(D_A\). At the remaining primes a cap satisfying (5) must precede \(B\). A difference of sums of \(k\) endpoints runs precisely through the integer box \([-k,k]^j\), so the preceding zero tests give the assertion. For \(j>n^2\), (1) gives a larger binary support than the right side of (5), on increasing \(D_A\) beyond \(C_A+2\).

In particular put \(s=\ln(2/g)/n\) at the original width. Along any sequence of the selected marks with \(s\to0\), for **every fixed** \(c<(\ln2)^2\) the conclusion holds simultaneously for
\[
             j=n,\qquad 1\le k\le \exp(c/s).                            \tag{6}
\]
This bound can be verified entirely on the field side. If \(b_x\) is the largest dissociated sublist of the \(n\) powers, conditioning away the other bits gives \(g\le c_n(x)\le2^{-b_x}\). Hence \(b_x\le ns/\ln 2\), and cube compression gives
\[
   \ln |kS_n(x)-kS_n(x)|
      \le \ln Y_n(x)+b_x\ln(2k)
      \le O(ns\ln(2/s))+(ns/\ln2)\ln(2k).
\]
For the range in (6) this is at most \((c/\ln2+o(1))n\), whereas the logarithm of the budget in (5) is \((\ln2-o(1))n\). This proves (6). The constant is a sufficient bound from the rank and counting argument.

Formula (1) also locates a later width by which the subset sums are large. Let \(e(P)=\lim_j-j^{-1}\ln c_j(\alpha_P)\). Supermultiplicativity gives \(Y_j(\alpha_P)\ge e^{je(P)}\) at every width. Thus by \(j=\lceil\ln X/e(P_x)\rceil\) the observed support has at least \(Xg/(2L_X)\) residues. Under \(s\to0\) this is \(p^{1-o(1)}\), and this width is \((1+o(1))\ln X/\ln M(P_x)\) since \(I(H)\le e(P_x)\le H\) and \(I(H)/H\to1\). This upper bound on the time to large support allows the degree of the responsible factor to vary with the prime.

## Improving the error by counting the possible source polynomials

For a mark with \(s=\ln(2/g)/n\to0\), (1) and (5) have a stronger budget. At the width \(j=\lceil\ln p/e(P_x)\rceil\), outside the same kind of inverse-logarithmic exceptional set,
\[
              \ln\frac{p}{Y_j(x)}
                    \ll_A \frac{ns^2}{\ln(2/s)}.                        \tag{6a}
\]
In particular the loss in log cardinality at this width is \(o(\ln(1/g))\). All the additive relations in (5) are also preserved whenever the observed difference set has size at most \(p\exp[-C_A ns^2/\ln(2/s)]\), with a sufficiently large absolute-in-the-mark constant. The argument counts the possible factors once for the entire dyad.

For each degree \(d\), order the irreducible monic nontorsion unit polynomials with \(H=\ln M(P)\le1\) by increasing measure, breaking ties lexicographically. If \(r(P)\ge1\) is the index, assign the fixed weight \(\omega(P)=1/[4(d+1)^2r(P)^2]\). These weights sum to less than one. The degreewise bound of Dubickas and Konyagin gives
\[
                    \ln(1/\omega(P))\ll dH+\sqrt d+\ln(2d).
\]
Indeed their equation (5) bounds the log count through height \(H\) by \(O(dH+\sqrt d)\), uniformly for \(0\le H\le1\), with smaller degrees absorbed in the constant. [Dubickas and Konyagin, p. 328, equation (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

Here is the prime estimate for these weights, even without a first tape. Restrict to \(d\le n\), \(H\le1\). Sum (3) directly over the possible \(P\) with these weights, the reducing roots and the widths \(j\le n^2\), using uniform representative draws for each \(P,j\). Per polynomial the prime-averaged norm charge is \((\ln X)^{O(1)}/X\). Since the weights are summable, outside the stated exceptional set every individual reducing root has
\[
          \Delta_{P,j}(p,x)\le (\ln X)^{C_A}/(X\omega(P)).
\]
The same Cauchy–Schwarz argument and the same cutoff at \(n^2\) prove (1) with \(g\) replaced by \(\omega(P)\). For (5) use the label-specific budget \(T(P)=X\omega(P)/(\ln X)^{D_A}\). Labels with \(T(P)<1\) have an empty size test. At the others, the two bad-event bounds in the first-cap argument cost at most \(T(P)(\ln X)^C/X\) per label, including all widths. Summing this quantity over labels gives the claimed simultaneous conclusion, with no probability-bin loss. These estimates can be applied to every root of every polynomial in the list.

For the selected slow labels \(P_x\), (2) and the [native degree and measure bound](two-consecutive-first-reunions-of-binary-walks-with-three-fixed-comparisons.md#which-factor-carries-a-slow-first-return) give \(H\ll s\), \(d\ll ns/\ln(2/s)\). Before simplifying, the log of the reciprocal coverage fraction in (6a), and the log loss in the difference-set budget, are bounded by
\[
         O_A\!\left(\frac{ns^2}{\ln(2/s)}
                    +\sqrt{\frac{ns}{\ln(2/s)}}+\ln(2n)\right).
\]
The last two terms are lower order: \(H\ll s\), \(d\le n\), and Dobrowolski gives \(s\gg(\ln\ln n/\ln n)^3\) on every such sequence. Since \(Y_j(\alpha)\ge p\) at the specified width, this proves (6a). It bounds logarithmic coverage; a multiplicative factor of the form \(\exp[-o(\ln(1/g))]\) may still tend to zero.

## How many different continuations a slow first-return path has

The previous result allows a pathwise count on the actual residues. Split a passing signed tape into consecutive blocks of \(d\) sites and a final remainder. At a cut after revealing the history, count the signed blocks that still admit at least one completion to the specified passing first reunion, with all three comparisons. Write \(B_i\) for the number of their different next residues in the original walk of differences. When the width-\(d\) signed partition is injective these residues are in bijection with the permitted signed blocks. This count fixes the past and allows the rest of the tape to vary.

Let \(M_i\) be the total original fair probability of the permitted blocks. Include the final remainder when nonempty. Sampling successively from the original block law restricted to permitted blocks and divided by \(M_i\) defines a probability measure supported on successful tapes. Its density relative to the original law there is \(\prod_i M_i^{-1}\). Under the original law conditioned on success, for every \(u>0\) this gives
\[
     \Pr\left(\sum_i-\ln M_i>\ln(1/g)+u\mid\text{success}\right)
             \le e^{-u}.
\]
Put \(h_0=\tfrac32\ln2\). There is an explicit deficiency bound at every full block, including finite \(d\). Put \(D_i=-\ln M_i\). Under the original block law restricted to its viable set, the relative entropy with respect to the original law is \(D_i\). The number \(R\) of nonzero digits under the original law is binomial \((d,1/2)\). The entropy inequality applied to \(\lambda(d/2-R)\), using \(\ln\mathbb E e^{\lambda(d/2-R)}\le d\lambda^2/8\) and optimizing over \(\lambda>0\), gives \(\mathbb E_{\rm viable}R\ge d/2-\sqrt{dD_i/2}\). A word with \(r\) nonzero digits has original mass \(2^{-d-r}\). The Shannon entropy of the restricted law is therefore \((d+\mathbb E_{\rm viable}R)\ln2-D_i\), at most \(\ln B_i\). It follows that
\[
       (h_0d-\ln B_i)_+\le D_i+(\ln2)\sqrt{dD_i/2}.
\]
For \(k=\lfloor n/d\rfloor\) full blocks, with conditional probability at least \(1-e^{-u}\), the mean per-digit positive deficiency is thus at most \(v+(\ln2)\sqrt{v/2}\), where \(v=(\ln(1/g)+u)/(kd)\), by Cauchy–Schwarz. In particular, at a full cut with \(\ln B_i\le(h_0-\delta)d\) one pays \(D_i\ge c_\delta d\) where \(c_\delta>0\) is the solution of \(c+(\ln2)\sqrt{c/2}=\delta\). Reversing the sampling order, with the same block boundaries, gives the same statement for suffix histories and the possible preceding residues, since the multiplier is invertible and the terminal difference is zero.

Along marks with \(s\to0\) as above, the selected degree tends to infinity by the native atom bound and bounded-degree finiteness, while \(d=o(n)\) by the single-factor theorem. Hence for each fixed \(\delta>0\), with conditional probability tending to one, a fraction tending to one of the full blocks allow at least \(\exp[(h_0-\delta)d]\) actual choices both in the forward count and in the backward count with the respective one-sided histories. In particular any class of such paths spending a fixed fraction of its blocks with fewer choices incurs a fixed exponential cost in the unconditioned fair measure, if those are the viability sets for the selected event. This gives an obstruction in the prime cycle to concentrating slow first returns on a graph with few admissible continuations.

## How often a returning pair can separate and come back

At a slow mark with the exact binary partition through \(n\), consider the two **ordinary** fair walks conditioned only on meeting at \(n\). Let \(K_n\) count how many completed excursions before or at \(n\) include a step where the walks move apart. Consecutive equal digits at a common location add zero to \(K_n\). Write \(\ell\) for the first width with a repeated binary endpoint. This is the same native and modular width, since a passing word at \(n\) supplies a nonzero relation and all earlier partitions agree. There is an absolute \(C\) with
\[
      \Pr(K_n\ge k\mid\text{meet at }n)
          \le g^{-1}\big[\min(1,C\ell(\ln(2+\ell))^3 2^{-\ell})\big]^k.
                                                                         \tag{7}
\]
Indeed at the native source \(P\), write \(f_j\) for first-return probabilities, \(c_j\) for ordinary reunion probabilities and \(e=e(P)\). The probability \(q\) of ever completing one excursion after first separating is \(2\sum_{j\ge\ell}f_j\), by summing any initial run of self-loops of mass \(1/2\) each. The first \(\ell-1\) ordinary binary sites are injective. Thus for every \(j\ge\ell\), \(f_j\le c_j\le\min(2^{1-\ell},e^{-ej})\), by conditioning away those sites and by subadditivity of negative log collision. Splitting the sum at \((\ell-1)\ln2/e\) gives \(q\ll \ell 2^{-\ell}/e\). Since \(\deg P<\ell\), the degree and atom bounds cited above imply \(1/e\ll(\ln(2+\ell))^3\). After each completed excursion the differences restart from zero, so the chance of at least \(k\) such excursions is at most \(q^k\). Exact equality of the prefix partitions transfers this finite-horizon count to the original prime. Finally the ordinary terminal reunion probability is at least \(g\).

For completeness the limiting density can be identified at any fixed native source with a nonzero signed relation. Put \(a_j=e^{ej}c_j\), and \(b_j=e^{ej}f_j\). The \(b_j\) form a possibly defective interarrival distribution, since its generating function is at most one at the convergence radius of the ordinary renewal series. The \(a_j\) are its renewal hit probabilities, and \(b_1=e^e/2\). Weighting by \(e^{en}\) at a fixed terminal time preserves the conditional law of the interarrival lengths. Define \(A=1/\sum_j j b_j\) when \(\sum b_j=1\) with finite mean, and \(A=0\) otherwise. By the arithmetic renewal theorem with span one, \(a_n\to A\). In the finite-mean case the law of large numbers on the renewal process gives, on conditioning that \(n\) is hit, a limiting density \(A(1-b_1)\) of nontrivial excursions. The conditioning event has limiting probability \(A>0\). If \(A=0\), the probability of at least \(\varepsilon n\) renewals before \(n\) in the tilted process is at most \(e^{tn}(\sum_j b_j e^{-tj})^{\lceil\varepsilon n\rceil}\). For sufficiently small fixed \(t>0\) this decays exponentially by defect or infinite mean. The conditioning cost is \(a_n=e^{-o(n)}\), so the density again converges in probability to zero. Passing (7)'s native argument to arbitrarily large \(n\), now dividing by \(c_n=e^{-ne+o(n)}\), yields
\[
          A(1-b_1)\,\big(\ell\ln2-O(\ln(2+\ell))\big)\le e.
\]
This bounds the frequency of actual completed departures along long ordinary bridges at the original unit. [Arithmetic renewal theorem](https://doi.org/10.1017/S1446788700022795)

The count and the exact partition transfer allow a small-measure factor with many admissible continuations. Establishing a uniform positive growth exponent for that remaining case is open.
