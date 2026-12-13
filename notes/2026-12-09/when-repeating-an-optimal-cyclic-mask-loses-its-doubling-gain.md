# When repeating an optimal cyclic mask loses its doubling gain

Let \(S_J(\alpha)\) denote the ordinary subset sums on the power positions \(J\subset[0,n)\), and write \(qS_J\) for the sums with digits from zero through \(q\). The finite cyclic optimization \(K_n\) allows a different choice of \(J\) at each width, shared by all eligible multipliers. Its exact optimizers through five sites include \(T_4=\{0,1,3\}\) and \(T_5=\{0,1,3,4\}\), with ratios \(21/8\) and \(49/16\). Repeating either pattern at its own period gives **bounded** doubling at Lehmer's degree-ten Salem number, uniformly in the number of repetitions and even after arbitrary prime reduction. A separate limit below identifies what any finite menu of masks with arbitrary spacings can detect along a hypothetical sequence of small Salem numbers. [Finite cyclic optimization, (10)](reading-the-logarithmic-measure-from-subset-sums-on-half-the-sites.md#an-equivalent-question-in-one-finite-cyclic-group-per-width)

## Two tests on repeating patterns

Let \(\beta\in(1,2)\) be a fixed Salem number, \(H=\ln\beta\), \(u=\deg(\beta)-2\). Suppose \(J\) is obtained by repeating a nonempty pattern of period \(P\). If the largest cyclic spacing between its successive sites is \(g\) and \(\beta^g\le2\), then

\[
 \ln |S_{J\cap[0,n)}(\beta)|=nH+O_{\beta,P}(\ln(2n)),\qquad
 \ln\frac{|2S_{J\cap[0,n)}(\beta)|}{|S_{J\cap[0,n)}(\beta)|}
        =O_{\beta,P}(\ln(2n)).                                           \tag{1}
\]

Indeed the increasing retained weights \(a_i\) satisfy \(a_{i+1}\le2a_i\). Their binary sums have consecutive gaps at most \(a_1\), since \(a_{i+1}\le a_1+\sum_{h\le i}a_h\) by induction. Their smallest and largest elements are separated by a distance \(\gg_{\beta,P}\beta^n\). In the full embedding lattice the number of ternary sums is \(O_\beta(\beta^n n^u)\), by bounded contracting coordinates and unit-circle coordinates of size \(O(n)\).

The following sufficient condition improves the logarithmic cost in (1) to a constant. Allow a larger period \(P\) describing the same pattern. Split its occupied residue set into \(C\) and \(F\) with \(|F|>|C|>0\). For the binary subset sums \(D_C\) of the real powers with exponents in \(C\), put \(s_C=\sum_{i\in C}\beta^i\) and let \(g_C\) be the largest gap between successive elements of \(D_C\). Suppose

\[
                         s_C>(\beta^P-1)g_C .                            \tag{2}
\]

Then for every \(n\ge1\), with constants depending only on \(\beta\) and the pattern, the masked binary support has size comparable to \(\beta^n(1+n)^u\). In every reducing prime field it has size comparable to \(\min(p,\beta^n(1+n)^u)\). In particular the doubling ratio is bounded independently of \(n,p\).

Here are the details of (2). Choose one conjugate from each complex pair on the unit circle, denote their vector by \(z\), and use real coordinates on their product \(\mathbb C^{u/2}\). Their angles are rationally independent together with one. In a multiplicative relation up to a root of unity, apply a Galois automorphism taking a chosen \(z_j\) to \(\beta\). Only its reciprocal can go to \(\beta^{-1}\), and that reciprocal is absent. Absolute values force the exponent of \(z_j\) to be zero. Thus rotation by \(z^P\) is uniquely ergodic on the product torus. [Angular independence and signed steering](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md)

Place free signs at exponents \(Pj+i,\ i\in F\), and control signs at \(Pj+M+i,\ i\in C\), with \(M\) a large fixed multiple of \(P\). The positions are disjoint and all belong to the pattern. In descending block order the real coordinate updates by multiplication by \(b=\beta^P\) and addition of \(f+\beta^M c\), where \(|f|\le s_F=\sum_{i\in F}\beta^i\) and \(c\in 2\cdot D_C-s_C\) (scalar multiplication). This last set has endpoints \(\pm s_C\) and mesh \(2g_C\). Put \(A=\beta^M g_C\). By (2) one can arrange \((b-1)A+s_F\le\beta^M s_C\). The intervals of radius \(A\) centered at \(-\beta^M c\) cover \([-\beta^Ms_C-A,\beta^Ms_C+A]\). Thus for **every** choice of free signs, control signs keep the real state in \([-A,A]\) at every block.

On the compact coordinates a block rotates by \(R=\mathrm{diag}(z^P)\), with unit-size columns \(z^i,\ i\in F\), and \(z^{M+i},\ i\in C\). For every real unit vector \(w\) the Haar integral \(I(w)=\int|\langle w,t\rangle|\,dt\) on the product torus is strictly positive, uniformly on the unit sphere by compactness. For \(L\) consecutive blocks take \(w\) in the direction of \(R^L Z\), where \(Z\) is their initial compact state, or any such vector if it is zero. Preselect the free signs to minimize the projection onto \(w\) of their total contribution at the end. Each control sign can cost at most the absolute value of the corresponding projection. By uniform equidistribution, the net contribution to this projection is at most

\[
       -L(|F|-|C|) I(w)+o(L)
\]

uniformly in \(w\), since each column has the same Haar integral after rotation. Uniformity follows from a finite net on the unit sphere. Fix \(L\) making the bound at most \(-cL\) for some \(c>0\); choose the real-admissible controls after the free signs are prescribed. The displacement from \(R^L Z\) is bounded by a fixed \(B\), so the squared norm of the next compact state is at most \(\|Z\|^2-2cL\|Z\|+B^2\). Outside a fixed ball the norm therefore decreases by at least \(cL/2\) per group of \(L\) blocks, and a fixed larger ball is invariant at group boundaries.

Take the number \(N\) of blocks a multiple of \(L\) with \(PN=n-O_{\beta,P}(1)\) so that every shifted control fits. Starting from the inverse images of the negatives of the targets under \(b^N,R^N\), the updates approximate every real target of magnitude \(\le A b^N\) and every compact target of norm \(\le cN/4\) within fixed errors. Converting signs to bits translates the result and scales by \(1/2\). Volume comparison gives \(\gg_{\beta,P}\beta^n n^u\) different endpoints. The embedding upper bound used in (1) applies at all masks. Finally, two distinct endpoints coinciding modulo \(p\) differ by an algebraic integer of absolute norm at least \(p\). Their real coordinates are separated by \(\gg_\beta p/(1+n)^u\) because the contracting and neutral coordinates of that difference are bounded by \(O_\beta(1)\) and \(O(n)\) respectively. Division by this maximal fiber bound gives the modular assertion. Bounded initial \(n\) are absorbed in the constants.

A simple test for (2) is that \(C\) contains zero and has largest cyclic spacing \(h\) with \(\beta^h<2\). The preceding mesh induction gives \(g_C\le1\). The sum of all preceding controls in the bi-infinite repeated pattern, at times strictly below zero, equals \(s_C/(\beta^P-1)\) and is at least \(\sum_{j\ge1}\beta^{-hj}>1\). At Lehmer's degree-ten Salem number \(\beta=1.17628\ldots\) one has \(\beta^4<2\). For \(T_4\) take \(P=4\) and \(C=\{0\}\). For \(T_5\) take \(P=10\) and \(C=\{0,3,6\}\), leaving five free sites. Both pass the strict test. More generally any periodic pattern of largest cyclic spacing \(g\) passes after tripling its period if \(\beta^{3g}<2\): choose every third retained site as a control, rotating the origin to one of those sites. A fixed rotation changes the finite endpoints only by a shift and boundedly many boundary positions.

Even with fresh optimization at each long width, a nonzero exponential loss is necessary relative to independent multiplication of those short ratios. For every fixed Salem \(\beta\) and every mask, the digit-box inequality \(|2S|\le|S|^{\ln3/\ln2}\) gives

\[
 \limsup_{n\to\infty}n^{-1}\ln K_n
       \le \frac{\ln(3/2)}{\ln3}\ln\beta .                               \tag{3}
\]

Indeed \(\ln(|2S|/|S|)\le [\ln(3/2)/\ln3]\ln|2S|\); test the minimum at the native word partition of \(\beta\) and use the full ternary bound. The same bound holds with \(\ln M(\alpha)\) at any fixed nontorsion algebraic unit. Lehmer's number gives an upper rate below \(0.061\), whereas \(\ln(K_5)/5>0.22\). Thus \(K_{5k}/K_5^k\) tends to zero exponentially. The coefficient in (3) is asymptotically sharp for the maximum over masks at a single small positive Salem source: take the progression of stride \(\lceil\ln3/H\rceil\). Its ternary digits are independent and it gives rate at least \(\ln(3/2)/\lceil\ln3/H\rceil\). [Digit-alphabet inequality](../../solved-conjectures/research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md)

## Arbitrary sequences of masks

Let \(J_n\subset[0,n)\) be any sequence. Pass to a subsequence on which the frequencies of all finite binary patterns converge. The limit is a stationary probability law \(\mu\) on two-sided binary sequences; periodic extension of each finite mask changes the frequency of a fixed pattern by \(O(1/n)\) compared with counting only interior windows. Define \(a_0=\mu(\{\mathbf 0\})\), the limit as \(B\to\infty\) of the frequency of the length-\(B\) all-zero word in \(\mu\).

For real bases \(\beta=e^H\) one has the following lower bound. It also holds when counting only points separated by one in the expanding real coordinate:

\[
 \liminf_{H\downarrow0}\ \liminf_{n\to\infty}
             \frac{\ln |S_{J_n}(e^H)|}{nH}\ \ge\ 1-a_0,                 \tag{4}
\]

where the inner limit is on the chosen subsequence. For Salem or Pisot numbers \(e^H\downarrow1\), at each fixed integer \(q\ge1\) the liminf and limsup of \(\ln |qS_{J_n}|/(nH)\) both tend to \(1-a_0\). Existence of a sequence of such algebraic numbers tending to one is not assumed. Along any such sequence the normalized log doubling gain on that same subsequence tends to zero in the sense

\[
     \lim_{H\downarrow0}\limsup_{n\to\infty}
         \frac{1}{nH}\ln\frac{|2S_{J_n}(e^H)|}{|S_{J_n}(e^H)|}=0.        \tag{5}
\]

For (4) fix a block length \(B\) and a particular binary pattern \(w\) on it. Its real binary sums have diameter \(D(w)=\sum_{i<B}w_i\beta^i\) and consecutive gaps at most \(\beta^{B-1}\): adjoining one generator never creates a gap larger than the larger of the old maximal gap and that generator. Select sums greedily starting at zero, with consecutive selected values strictly more than \(V=1/(\beta-1)\) apart. The selected count is at least \(\max(1,D(w)/(V+\beta^{B-1}))\), since each selected step costs at most the denominator and the unselected final remainder is at most \(V\). Use these selections in consecutive disjoint blocks. At the last differing block starting at position \(a\), the selected difference exceeds \(\beta^a V\), while all earlier sites together can offset at most \((\beta^a-1)V\). The resulting points are separated by at least \(V\), which exceeds one for small \(H\).

Take logs and average over all \(B\) possible offsets of this disjoint block partition. Discard boundary positions. Writing \(\ln^+ y=\max(0,\ln y)\) and \(\ln^+0=0\), the limiting lower bound after division by \(nH\) is

\[
 \frac{1}{BH}\int \ln^+\!\left(
  \frac{(\beta-1)\sum_{i<B} w_i\beta^i}{1+(\beta-1)\beta^{B-1}}\right)
  \,d\mu(w).                                                             \tag{6}
\]

Fix \(s>0\), take \(B=\lfloor s/H\rfloor\) and let \(H\downarrow0\). By the pointwise ergodic theorem the density \(\bar w=\lim_B B^{-1}\sum_{i<B}w_i\) exists almost surely. Summation by parts gives \((\beta-1)\sum_{i<B}w_i\beta^i\to (e^s-1)\bar w\). The denominator tends to one, and the integrand is bounded at fixed \(s\). Now let \(s\to\infty\). The integrand divided by \(s\) tends boundedly to \(\mathbf1_{\{\bar w>0\}}\). On the invariant event \(\bar w=0\), the conditional mean of each site is zero by stationarity and the ergodic theorem. All sites on that event are therefore zero almost surely. This proves (4).

For the matching upper bound at a fixed algebraic source, divide the word into \(B\)-blocks and average over offsets again, this time using submultiplicativity of support and retaining boundary digits at an \(O_q(B)\) log cost. An empty block has log cardinality zero. Every other block has log cardinality at most \(BH+O_{\beta,q}(\ln(2B))\) by the embedding count. First let \(n\to\infty\), then \(B\to\infty\), keeping this source fixed. The resulting upper bound per \(nH\) is \(1-a_0\), for every \(H>0\) under consideration. This proves (5). Both counts transfer at \(n=\lceil\log_2p\rceil\) to sufficiently large marked primes of each fixed source with \(H<\ln2\) by the usual norm bound \((qn)^d e^{(n-1)H}<p\). In particular, when the pattern frequencies converge along all integer widths, the same conclusion applies along all such reductions.

Consequently, if Salem numbers approach one, **no fixed finite menu of mask sequences** achieves ordinary log doubling at least a constant times \(nH\) for every sufficiently large width at every sufficiently small Salem source, even when the best menu entry can be chosen after the source and width are known. Pass to one subsequence of widths with simultaneous convergence of every entry's pattern frequencies and apply (5) to the finite maximum. This concerns an \(H\)-relative upper limitation on that menu. Width-dependent menus growing without bound can achieve a fixed multiple of \(nH\) at every fixed Salem number, as in the dyadic stride construction. [Explicit half-size stride menu, (3)](reading-the-logarithmic-measure-from-subset-sums-on-half-the-sites.md#the-masks-and-their-measured-rates)
