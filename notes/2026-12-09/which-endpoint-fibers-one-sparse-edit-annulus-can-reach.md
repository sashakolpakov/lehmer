# Which endpoint fibers can one sparse edit annulus reach?

Let \(X(w)=\sum_{i<n}w_i a_i\) on the binary cube, with fiber \(F_x=X^{-1}(x)\), support size \(Y_n\), and uniform cube measure \(\mu\). In the finite prime cycle take \(a_i=y^i\). The quotient graph has one vertex per endpoint and an edge whenever some pair of representatives differs at one bit. Its paths permit a change of representative at intermediate vertices. Direct edits from a fixed word give paths in this graph.

## Simultaneous routing into every large fiber

Take every endpoint with \(\mu(F_x)\ge e^{-E}\), and choose \(z>0\). For
\[
             q=\left\lceil\sqrt{nE/2}+\sqrt{n(E+2z)/2}\right\rceil
\]
the following holds for all but an \(e^{-z}\) fraction of the starting words \(w\). Among all size-\(r\) sets \(J\) of proposed bit flips, at least a \(1-e^{-z}\) fraction have a simultaneous property: *for every one* of the chosen endpoints, the proposal \(w\oplus J\) can be placed into that fiber by at most \(q\) further edits. In particular each chosen fiber has at least
\[
        (1-e^{-z})\binom nr\bigg/\sum_{j\le q}\binom nj                    \tag{1}
\]
distinct representatives at distances between \(r-q\) and \(r+q\) from this one \(w\). The additional corrections may depend on the endpoint and the proposal. The same assertion fails on at most an \(e^{E-z}\) fraction of any one of the chosen starting fibers.

For any fixed chosen fiber, the distance to it changes by at most one when a single digit changes. The bounded-differences inequality, first on the fiber itself and then on the upper tail around the mean, bounds the mean distance by \(\sqrt{nE/2}\) and the mass at distance greater than \(q\) by \(e^{-E-2z}\). Union over at most \(e^E\) fibers. For a uniform \(w\) and an independent uniform \(r\)-set \(J\), the word \(w\oplus J\) is again uniform. Markov's inequality gives the simultaneous assertion. Each final representative accounts for at most \(\sum_{j\le q}\binom nj\) proposals, proving (1). [Concentration bound for the distance to a fiber](../../solved-conjectures/research/lehmer-mahler-measure/how-far-binary-words-must-move-inside-one-fiber.md)

If \(\ln Y_n=o(n)\), choose \(E=\ln Y_n+u\) and \(z=E+u\) with \(u\to\infty\) and \(u=o(n)\). These fibers carry at least \(1-e^{-u}\) of the endpoint probability. At any \(\sqrt{n(\ln Y_n+u)}\ll r=o(n)\), the logarithm of (1) is \((1-o(1))r\ln(n/r)\), simultaneously for every chosen target and at almost every word of each chosen starting fiber. Indeed \(q=o(r)\) implies \(q\ln(en/q)=o(r\ln(n/r))\). The requirement on \(r\) here guarantees nearly the entire logarithmic size of a sphere for *each* target.

For the converse, if \(\ln Y_n\ge cn\), some \(\delta_c n\) positions have distinct subset sums. This follows from Sauer–Shelah on least representatives, since a shattered site set has distinct sums. Conditioning on the other bits bounds every endpoint mass by \(2^{-\delta_c n}\). A quotient-graph ball of radius \(r\) has at most \(2^r\binom{n+r}{r}\) endpoints: after any sequence of moves the difference is an integral linear combination of the \(a_i\) of coefficient one-norm at most \(r\). For \(r=o(n)\) this ball has fair endpoint mass at most \(\exp(-\delta_c n\ln2+o(n))\) about *every* starting fiber.

## Site probabilities and overlaps of edits to different endpoints

Put \(\delta=e^{-z}\) and \(A=2\sqrt{2E+2z}\). For all but a \(\delta\) fraction of the starting words \(w\), and simultaneously for each chosen endpoint \(x\), there is a law of edits from \(w\) into \(F_x\). Their sizes are all in \([r-2A\sqrt n,r+2A\sqrt n]\). Writing \(v_x\in[0,1]^n\) for the successive probabilities of editing each position under this law, one has
\[
 \left\|v_x-\frac r n{\bf1}\right\|_2
             \le 2A+\frac r{\sqrt n}\sqrt{\frac{\delta}{1-\delta}}.       \tag{1a}
\]
Thus if \(E+z=o(r^2/n)\) and \(z\to\infty\), two independent routes to any two chosen targets have expected support intersection \((1+o(1))r^2/n\), uniformly even for different targets. This is the expected overlap of two unrestricted independent uniform \(r\)-sets to leading order. For any list of \(m=o(n/r)\) targets one can realize routes to them together whose total pairwise overlap is \(o(mr)\); select an outcome with overlap at most its expectation.

For a candidate word \(u\), the convex distance to \(F_x\) is the least Euclidean norm of the vector of mismatch probabilities obtained from any law on \(F_x\), comparing its random word with \(u\). Indeed such vectors form the convex hull of the mismatch indicators. Talagrand's product-measure inequality bounds the mass of words at convex distance greater than \(A\) by \(e^{E-A^2/4}\). The union over all chosen fibers costs at most \(e^E\). As in (1), for all but \(\delta\) of starting words, a proportion \(\ge1-\delta\) of the uniform \(r\)-proposals are simultaneously within convex distance \(A\) of all the fibers. [Talagrand's convex-distance inequality and convex-hull formula](https://sites.math.duke.edu/~nickcook/talagrand.pdf)

Fix such a start. For each good proposal and target choose a correcting law with mismatch vector of norm at most \(A\). Its mean correction size is at most \(A\sqrt n\). Conditioning on size at most \(2A\sqrt n\) costs a factor of at most two on each coordinate probability. Draw the proposal uniformly among the good ones, then apply the bounded correction. If \(g\) denotes the proposal's vector of site probabilities then \(\sum_i g_i=r\) and \(g_i\le r/(n(1-\delta))\). Hence \(\|g-(r/n){\bf1}\|_2^2\le (r^2/n)\delta/(1-\delta)\). The absolute change of each site probability after correction is at most its average correction probability; this correction vector has norm at most \(2A\) by convexity. This proves (1a). The overlap formula follows by taking the inner product of two target vectors.

## The relative entropy cost per proposed edit

Let \(P_\theta\) propose edits independently with probability \(\theta=r/n\in(0,1/2]\), and fix the starting word \(w\). The least relative entropy from \(P_\theta\) of any law of true edits into \(F_x\) is
\[
             b(w,x)=-\ln P_\theta\{X(w\oplus J)=x\}.
\]
It is attained by conditioning on that event, by the relative entropy chain rule. A dissociated set of \(d_0\) positions gives \(b(w,x)\ge-d_0\ln(1-\theta)\ge d_0r/n\) for *every* \(w,x\). Conditional on the other proposals, at most one pattern on the \(d_0\) positions can reach \(x\), and its probability is at most \((1-\theta)^{d_0}\). Thus if even one pair \(w,x\) has \(b(w,x)=o(r)\), the ordinary support is subexponential by Sauer–Shelah.

Conversely, for each fiber \(F_x\) of mass at least \(e^{-E}\), all but an \(e^{-z}\) fraction of its words have \(b(w,x)\le E+z\). Indeed the cube noise operator \(K\) has nonnegative Walsh eigenvalues \((1-2\theta)^{|S|}\). For the subset \(A\subset F_x\) where \(K1_{F_x}<e^{-(E+z)}\), positivity of the kernel and its spectrum give
\(\mu(A)^2\le\langle1_A,K1_A\rangle\le\langle1_A,K1_{F_x}\rangle\le e^{-(E+z)}\mu(A)\).
Consequently slow support admits total cost \(o(r)\) as soon as \(\ln Y_n+z=o(r)\), at almost every word in each heavy fiber, taking \(E=\ln Y_n+u\) with \(u\to\infty\), \(u=o(r)\). [Positive noise bound on a prescribed fiber](how-many-sparse-primitive-edits-one-colliding-pair-needs-in-every-window.md)

For different targets, all but \(e^{-z}\) of ambient starting words have \(b(w,x)\le (2E+z)/(2\theta)\) simultaneously for every heavy \(x\). For \(\theta<1/2\), the two-function reverse hypercontractive inequality at noise correlation \(1-2\theta\) gives \(\langle1_A,K1_F\rangle\ge(\mu(A)\mu(F))^{1/(2\theta)}\). A bad set of starts for a single heavy \(F\) cannot have mass at least \(e^{-E-z}\): the lower bound would then reach the chosen threshold probability while the integral of the strictly smaller transition probabilities on the bad set cannot. Union over the chosen fibers proves the assertion. At \(\theta=1/2\) the new word is independent of its start. [Mossel, O'Donnell, Regev, Steif and Sudakov, Corollary 3.3](https://arxiv.org/pdf/math/0410560#page=6)

These costs control joint observations of many actual edits. Write \(Q\) for the minimizing conditional edit law above, \(b=b(w,x)\), and let \(I\) be a uniformly drawn \(m\)-subset of the sites. Shearer's entropy inequality and the product formula for \(P_\theta\) imply
\[
    \mathbb E_I\,D(Q_I\Vert P_{\theta,I})\le mb/n,\qquad
    \mathbb E_I\,\|Q_I-P_{\theta,I}\|_{\rm TV}\le\sqrt{mb/(2n)} .
\]
The cross-entropy term averages to exactly \(m/n\) of its full value, and the entropy term averages to at least \(m/n\) of the full entropy by the chain rule. Hence when \(b=o(r)\) and \(r\to\infty\), one can choose a tester size with \(n/r\ll m\ll n/(b+1)\) provided \(b+1=o(r)\). It sees a diverging expected number of proposed flips and its entire observed edit law approaches iid Bernoulli in total variation for typical testers. The unobserved digits enforce exact equality at the prescribed endpoint.

## A coupling that preserves both uniform fiber laws

For two fibers of masses \(e^{-E_x},e^{-E_y}\), there exist jointly distributed words \(U_x,U_y\), uniform on their respective fibers, with
\[
 \mathbb E|d_H(U_x,U_y)-r|\le\sqrt{nE_x/2}+\sqrt{nE_y/2}.
\]
When \(E_j=o(n)\), the two conditional entropies obey
\[
 H(U_y\mid U_x)\ge\ln\binom nr-nh\!\left(\sqrt{E_y/(2n)}\right),\qquad
 H(U_x\mid U_y)\ge\ln\binom nr-nh\!\left(\sqrt{E_x/(2n)}\right),
                                                                            \tag{2}
\]
where \(h\) is binary entropy in nats. For arbitrary \(E_j\) replace the argument of \(h\) by its minimum with \(1/2\).

To couple a uniform fiber word \(U_j\) to an ambient uniform word \(V_j\), sample its bits successively from their true conditional probabilities \(p_i\) using independent uniforms, and use the same uniforms at threshold \(1/2\) for the ambient bits. The entropy deficit chain rule, the binary Pinsker inequality and Cauchy–Schwarz give \(\mathbb E d_H(U_j,V_j)=\sum_i\mathbb E|p_i-1/2|\le\sqrt{nE_j/2}\). Also the mean error fraction is at most \(1/2\), and \(H(V_j\mid U_j)\le H(V_j\oplus U_j)\) is at most \(n h(\mathbb E d_H(U_j,V_j)/n)\). Form a uniform pair \(V_x,V_y\) at Hamming distance exactly \(r\) by flipping \(r\) uniformly chosen positions. Draw the two fiber words independently conditional on their own ambient words using the respective coupling kernels. The triangle inequality proves the distance claim. In this chain \(H(V_y\mid U_x)\ge H(V_y\mid V_x)=\ln\binom nr\). Subtract \(H(V_y\mid U_y)\) to obtain (2); reversing the construction gives the other direction.

## A finite lower bound from the observed relation matrix

Choose any nonzero real subspace perpendicular to every signed difference \(v-w\) with \(X(v)=X(w)\). Let \(P\) denote its orthogonal projection, \(b=\operatorname{tr}P\), \(\ell=\max_iP_{ii}\). For independent fair endpoints \(X,X'\), put
\[
     A_\eta=\min\!\left(\max_i\sum_j|P_{ij}|,\,
                         \sqrt{\ell\ln(2n/\eta)}\right),\qquad 0<\eta<1.
\]
Then \(\Pr(d_Q(X,X')< b/(4A_\eta))\le 8/b+\eta\). In particular every open quotient ball of radius \(b/(8A_\eta)\) has fair endpoint mass at most \(\sqrt{8/b+\eta}\), by taking two independent samples in that ball. All inputs to this test can be computed from the finite prime-cycle fiber partition.

Indeed write \(\Delta=B-B'\) for the independent word difference. Every length-\(r\) quotient path gives a signed sum \(v\) of at most \(r\) coordinate unit vectors with \(Pv=P\Delta\): the necessary changes of representative have zero projection. Therefore
\[
              r\,\|P\Delta\|_\infty\ge
                     \langle v,P\Delta\rangle=\|P\Delta\|_2^2 .
\]
The independent difference coordinates have second and fourth moments both \(1/2\), so the squared norm has mean \(b/2\) and variance \(b/2-\tfrac14\sum_iP_{ii}^2\le b/2\). Chebyshev bounds its lower tail below \(b/4\) by \(8/b\). Each coordinate of \(P\Delta\) has moment generating function bounded by \(e^{t^2 P_{ii}/4}\), using \(\mathbb E e^{s\Delta_i}=\cosh^2(s/2)\) and \(\sum_jP_{ij}^2=P_{ii}\). The union bound and the deterministic row-one-norm bound yield \(\|P\Delta\|_\infty\le A_\eta\) except with probability \(\eta\). A subspace with \(\ell=O(b/n)\) gives a distance lower scale of order \(\sqrt{nb/\ln(2n/\eta)}\).

## A lower bound from all neutral conjugates at once

For a fixed Salem number \(\beta\), write \(s=(\deg\beta-2)/2\) and take its upper-half-plane unit conjugates \(\zeta_1,\ldots,\zeta_s\). Let \(d_Q\) denote distance in the quotient graph and let \(X\) be a fair native endpoint. For every \(t\ge0\),
\[
 \begin{aligned}
 \limsup_{n\to\infty}\ \max_{x\in S_n}\Pr(d_Q(x,X)\le t\sqrt n)
       &\le (1-e^{-4t^2})^s,\\
 \limsup_{n\to\infty}\Pr(d_Q(X,X')\le t\sqrt n)
       &\le (1-e^{-2t^2})^s
 \end{aligned}                                                            \tag{3}
\]
with independent fair endpoints in the second line. Each graph edge changes the value at every unit conjugate by a complex number of modulus one. Hence the distance is at least the maximum modulus of the differences at the \(s\) embeddings, even with arbitrary changes of representative along a path.

For the first line, the centered complex variables \(n^{-1/2}\sum_{i<n}(B_i-1/2)\zeta_j^i\) converge jointly to independent circular Gaussians of squared-modulus mean \(1/4\). Indeed in real and imaginary coordinates all averaged cross terms tend to zero by finite geometric summation, and the diagonal variances tend to \(1/8\). The frequencies \(\zeta_j\) are distinct and none is the conjugate of another. Each fixed linear projection is a sum of bounded independent centered terms divided by \(\sqrt n\), so the triangular-array central limit theorem and Cramér–Wold give the assertion. For any limiting shift, the Gaussian probability of a product of disks of radius \(t\) is maximal when each disk is centered at zero, by radial monotonicity. The bound is uniform in the starting endpoint: along any sequence of shifted centers extract a convergent subsequence if bounded; an unbounded coordinate gives zero mass along a further subsequence by tightness. The independent difference has twice the variance, proving the second line.

For the preceding finite matrix estimate one may take the row space of the real and imaginary evaluation vectors at these \(s\) conjugates. Its row Gram matrix divided by \(n\) tends to \(I_{2s}/2\) for each fixed source, while each individual column has squared norm \(s\). The projection thus has \(b=2s\) and \(\ell=(1+o(1))b/n\) at large widths for that source.

Thus for every \(0<\epsilon<1/2\), in any sequence of growing Salem degrees at sufficiently large widths for each source, a quotient ball of radius \((1/2-\epsilon)\sqrt{n\ln s}\) carries vanishing fair endpoint mass uniformly over its center. This argument takes the width limit for each source first and gives no rate uniform in the conjugate spacings. Both the distance and the entire neighbor-count statement transfer unchanged at prime reductions whenever \(n^d\beta^{n-1}<p\): every nonzero signed endpoint difference has smaller absolute norm than \(p\), so the whole fiber partition agrees. These bounds leave open whether every eligible prime multiplier has exponentially many ordinary endpoints.
