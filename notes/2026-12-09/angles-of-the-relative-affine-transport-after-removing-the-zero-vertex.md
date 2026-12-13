# Angles of the relative affine transport after removing the zero vertex

Use probability columns on \(\mathbb F_p\), with \(p\) odd and \(x\ne0\). Write \(\tau_v f(y)=f(y-v)\), \(D_c f(y)=f(c^{-1}y)\), and \(e_p(u)=\exp(2\pi i u/p)\). For an integer \(n\ge1\), let \(\mu\) be the law of the sum of independent fair bits on \(1,x,\ldots,x^{n-1}\). Put \(S=\sum_{i<n}x^i\), \(R=\mu*\widetilde\mu\), \(\widetilde\mu(y)=\mu(-y)\), and \(q=R(0)\).

The affine step is \(P=(I+\tau_1)D_x/2\). Write \(J\) for projection off the zero vertex and \(L=JPJ\). For an output translation by \(-a\), the full and punctured relative propagators are
\[
          A=\tau_{-a} P^nD_{x^{-n}},\qquad B=\tau_{-a} L^nD_{x^{-n}} .
\]
Removing the known final dilation gives \(A\) equal to convolution by the translated endpoint law. The ordinary unshifted choice is \(a=0\).

Use polar decompositions \(A=U S_A,\ B=V S_B\), with \(S_A=|A|\) and \(S_B=|B|\). Any unitary completion of the partial polar factor is allowed. Both matrices are real, so real orthogonal completions exist. In the unshifted case one can choose \(V\delta_0=\delta_0\). For a unitary \(W\) and positive weight \(D\), give an angular set \(I\) the probability \(\operatorname{tr}[\mathbf1_I(W)D]/\operatorname{tr}D\). In the full and punctured cases use \(D=S_A^2\) and \(S_B^2\), respectively. These are angles of the unitary part of the relative transport. Below we also calculate ordinary eigenvalue power sums of \(B\) under a separate condition.

## Exact full angular moments at an exposed endpoint

The Fourier convention \(\widehat f(t)=\sum_y f(y)e_p(ty)\) makes the eigenvalues of \(A\) equal to \(e_p(-ta)\widehat\mu(t)\). None vanishes because \(p\) is odd. Put \(F(t)=|\widehat\mu(t)|^2\), so \(\sum_tF(t)=p q\). Symmetry of \(\mu\) about \(S/2\) implies
\[
   \left(\frac{e_p(-ta)\widehat\mu(t)}{|\widehat\mu(t)|}\right)^2
       =e_p(t(S-2a)),\qquad
   \frac{\operatorname{tr}(U^{2k}S_A^2)}{pq}
       = \frac{R(k(S-2a))}{q}\quad(k\in\mathbb Z).                    \tag{1}
\]
Indeed \(\widehat R=F\), and \(R\) is even. Thus doubled polar angles are measured exactly by endpoint differences in the field.

Suppose \(x\) is a root modulo \(p\) of a primitive irreducible integer polynomial \(P_\alpha\) with nonzero complex root \(\alpha\), degree \(d\) and \(H=\ln M(P_\alpha)\). For an integer \(M\ge1\) assume
\[
                d\ln((M+1)n)+(n-1)H<\ln p .                           \tag{2}
\]
If a conjugate of \(\alpha\) is positive real, take \(a=0\). For a general source choose one complex embedding \(\sigma\) and one real linear functional \(l\) on \(\mathbb C\) nonzero on each \(\sigma(\alpha)^i,\ 0\le i<n\). Let \(s_i\) be the sign of this value, put \(a=\sum_{s_i=-1}x^i\). This \(a\) is an actual binary endpoint. Flipping the negative-sign bits interchanges the translated law with the fair law on \(s_i x^i\). Its full sum is \(S_a=S-2a\). All the native signed directions have strictly positive \(l\)-coordinate.

For \(1\le k\le M\), any modular difference equalling \(kS_a\) lifts to its native equality. The polynomial tested has degree at most \(n-1\) and coefficient one-norm at most \((k+1)n\); a nonzero resultant with \(P_\alpha\) has modulus below \(p\) by (2), including the leading coefficient in the nonmonic case. At the chosen embedding the native difference has \(l\)-coordinate at most \(l(\sum_i s_i\sigma(\alpha)^i)>0\), with equality only for the unique top and bottom tapes. Therefore
\[
           R(S_a)=4^{-n},\qquad R(k S_a)=0\quad (2\le k\le M).       \tag{3}
\]
For the positive real conjugate use \(l(z)=\operatorname{Re}z\) and \(s_i=1\) throughout.

## Transfer to the actual punctured polar operator

Put \(e=(n+1)/(pq)\). For \(e\le1/2\), every integer \(j\ge1\) and every unitary polar completion \(V\),
\[
 \left|\frac{\operatorname{tr}(V^j S_B^2)}{\operatorname{tr}S_B^2}
            -\frac{\operatorname{tr}(U^j S_A^2)}{pq}\right|
                      \le C(j+1)\sqrt e .                              \tag{4}
\]
Indeed inserting the \(n+1\) copies of \(J\) one at a time shows \(\operatorname{rank}(A-B)\le n+1\). Both operators are contractions, hence \(\|A-B\|_{\rm HS}\le2\sqrt{n+1}\). For Hermitian matrices the scalar absolute value is 1-Lipschitz in Hilbert–Schmidt norm: express the squared distance using the two orthonormal eigenbases and apply \((|\lambda|-|\lambda'|)^2\le(\lambda-\lambda')^2\) termwise. Apply this to the Hermitian block dilations with off-diagonal blocks \(A,A^*\) and \(B,B^*\). Their absolute values have diagonal blocks \(|A^*|,|A|\) and \(|B^*|,|B|\). Consequently
\[
 \|S_B-S_A\|_{\rm HS}\le\sqrt2\|A-B\|_{\rm HS},\qquad
 \|(V-U)S_A\|_{\rm HS}\le(1+\sqrt2)\|A-B\|_{\rm HS}.
\]
Normality of \(A\) makes \(U\) commute with \(S_A\). Telescoping \(V^j-U^j\) thus bounds \(\|(V^j-U^j)S_A\|_{\rm HS}\) by \(j\|(V-U)S_A\|_{\rm HS}\). Also
\(\|S_B^2-S_A^2\|_1\le(\|S_B\|_{\rm HS}+\|S_A\|_{\rm HS})\|S_B-S_A\|_{\rm HS}\), where the left norm is the trace norm. Since \(L^n\) is entrywise dominated by \(P^n\), \(\|S_B\|_{\rm HS}\le\|S_A\|_{\rm HS}=\sqrt{pq}\). Singular-value interlacing at rank \(n+1\), integrated over squared singular thresholds in \([0,1]\), also gives \(\operatorname{tr} S_B^2\ge(1-e)pq\). These estimates, Cauchy–Schwarz for the trace and the change of normalization prove (4).

Let \(\mathcal D_B(a)\) denote the supremum, over circle arcs, of the absolute difference between normalized arc length and the squared-mass probability for the doubled angle of \(V\) (the spectral measure of \(V^2\)). The [Erdős–Turán discrepancy inequality](https://public.websites.umich.edu/hlm/math775/ch16.pdf#page=6) applied to (1),(3),(4) gives, at the preceding actual endpoint \(a\), for every \(1\le K\le M\),
\[
     \mathcal D_B(a)\le C\big((K+1)^{-1}+4^{-n}/q+K\sqrt e\big).        \tag{5}
\]
For \(A\) the last term drops out. Thus \(M,n\to\infty\) and \(e\to0\) suffice for equidistribution after puncturing: take \(K=\min(M,\lfloor e^{-1/4}\rfloor)\), and use \(q\ge2^{-n}\). Formula (5) concerns angles modulo \(\pi\) of \(V\); a true-angle sector is specified below.

## Fair choices of translation without a native lift

At every prime define the observed flattening factor \(G_0=q/\|R\|_2^2\ge1\). Independently choose the anchor \(a\) as the endpoint of a fair input word. For each \(1\le k<p\), the map \(a\mapsto k(S-2a)\) permutes the field. Cauchy–Schwarz gives
\[
  0\le \mathbb E_a\, R(k(S-2a))/q
       \le \frac{\|\mu\|_2\|R\|_2}{q}=G_0^{-1/2}.
\]
These moments are nonnegative before averaging. Applying Erdős–Turán individually, then taking expectations, proves uniformly over the polar completions
\[
 \mathbb E_a\,\mathcal D_B(a)\le
     C\big((K+1)^{-1}+\ln(2K)/\sqrt{G_0}+K\sqrt e\big),
                  \quad 1\le K<p,\quad e\le1/2 .                      \tag{6}
\]
In particular no choice of embeddings or characteristic-zero witnesses is needed in this statement.

For concreteness put \(m=\min(n,\operatorname{ord}_p(x),\ln p)\), \(w=\ln(1/q)/m\). The [fair endpoint flattening and punctured annulus theorem, including arbitrary widths and orders](how-the-fair-affine-endpoint-spreads-its-squared-singular-mass.md) gives, for \(w\to0\),
\[
 G_0\ge G=\exp\!\big(c[\ln(1/w)/\ln\ln(1/w)]^{1/36}\big)\to\infty,
                  \qquad e=p^{-1+o(1)}.
\]
Here \(q=p^{-o(1)}\) and \(n=p^{o(1)}\) by that theorem. Also \(q\le1/2\) and \(m\le\ln p\), so \(G=p^{o(1)}\). Taking \(K=\lfloor\sqrt G\rfloor\) shows that the mean discrepancy is \(O(\ln(2G)/\sqrt G)\) at every sufficiently slow mark. Markov's inequality makes the discrepancy \(o(1)\) for a fraction \(1-o(1)\) of the original fair binary words used to select the anchor.

## A true-angle sector and a shrinking interval of singular values

For a set \(\mathcal I\) of squared singular values define the joint mass at a true-angle arc \(J_0\) by
\[
   \frac{\operatorname{tr}[\mathbf1_{J_0}(V) S_B^2
                                   \mathbf1_{\mathcal I}(S_B^2)]}
        {\operatorname{tr}S_B^2}.
\]
The trace of the product of two positive matrices is nonnegative. Summing in either variable gives the corresponding marginal despite the possible failure of the projections to commute. At the slow marks above, take \(\delta=G^{-1/3}<1/2\) and \(\mathcal I=[\delta q,1/(\delta G)]\). The cited punctured annulus estimate gives mass outside \(\mathcal I\) at most \(2\delta+2e/(\delta G)\), since \(\operatorname{tr} S_B^2\le pq\) and \(\operatorname{tr}[S_B^2\mathbf1_{\mathcal I}(S_B^2)]\ge (1-2\delta)pq-2(n+1)/(\delta G)\). The unitary output translation and input dilation preserve every squared singular value.

Choose a real orthogonal completion \(V\). For \(0<\theta<\pi/2\), let \(J_+\) be the angular sector centered at \(+\mathrm i\) of half-width \(\theta\), and \(J_-=-J_+\) the opposite sector. Complex conjugation sends \(J_+\) onto \(J_-\) and fixes the real weight \(S_B^2\mathbf1_{\mathcal I}(S_B^2)\). Their joint masses are exactly equal. Their union is the preimage, under doubling angles, of a single arc of length \(4\theta\). With matching open or closed boundaries, the joint mass in \(J_+\) is consequently
\[
    \frac{\theta}{\pi}
        +O\big(\mathcal D_B(a)+\delta+e/(\delta G)\big).               \tag{7}
\]
This holds simultaneously for all \(\theta\), and gives relative accuracy for moving sectors whenever the displayed error is \(o(\theta)\). It applies to the prescribed anchor in (5) when (2) holds, and to a fraction \(1-o(1)\) of fair anchor words in (6) at every slow mark. At the unpunctured normal convolution, the same joint statement uses its commuting spectral projections.

## The first ordinary spectral power sums

Return to the deterministic exposed endpoint in (2), including \(a=0\) when a conjugate is positive real. The matrices \(B,A\) have nonnegative entries and \(B\le A\) entrywise. In a length-\(j\) closed path, \(1\le j\le M\), the sum of the \(j\) translated word displacements vanishes modulo \(p\). The polynomial here has one-norm at most \(jn\) and degree at most \(n-1\); its native value therefore vanishes by (2). The half-plane argument forces the signed expansion of every one of the \(j\) words to be empty. Equivalently, each traversal of \(A\) must follow the same reference binary word, the word selecting precisely the sites with \(s_i=-1\). Each reference traversal has zero translated displacement, so its endpoint is its starting point.

Let \(v_0\) count the possible starting states where this one reference trajectory for \(B\) is lost to the hole. There are \(n+1\) tested physical times per traversal. At each, the vertex along the reference path is an invertible affine function of the initial state, so \(v_0\le n+1\). Repetition of the loop meets precisely the same tested vertices. Thus the ordinary complex eigenvalues of \(B\), with algebraic multiplicities, satisfy
\[
       \sum_{\lambda\in\operatorname{spec} B}\lambda^j
          =\operatorname{tr}B^j=(p-v_0)2^{-nj},
                                  \qquad 1\le j\le M .                 \tag{8}
\]
At \(a=0\) with positive real conjugate the reference word is identically zero, hence \(v_0=1\).

Finally for the unshifted \(B=L^n D_{x^{-n}}\) the orthogonal complement of \(\delta_0\) is preserved, and the absolute determinant on it equals \(2^{-n(p-1)}\) at every odd prime and every \(x\ne0\). Indeed \(D_x\) fixes zero and permutes its complement. On that complement \(J\tau_1 J\) is a truncated one-direction shift, nilpotent in the ordinary additive order \(1,\ldots,p-1\). Thus \(J(I+\tau_1)J\) has determinant one there. Each affine step contributes \(2^{-(p-1)}\) in absolute value and the final relative dilation has absolute determinant one. In particular this restriction is invertible, justifying the real completion fixing \(\delta_0\) above. The geometric mean of the ordinary nonzero eigenvalue moduli is exactly \(2^{-n}\), while (7) describes a squared-singular-mass distribution for polar directions.

## Every true-angle arc at a typical attainable anchor

For the fair choice of anchor, (6) also bounds the discrepancy of the true angle on the full circle. This holds for arbitrary unitary completions, with no conjugation argument. Put \(u(t)=\widehat\mu(t)/|\widehat\mu(t)|\). The full normalized \(j\)-th moment at anchor \(a\) is
\[
         m_j(a)=(pq)^{-1}\sum_t F(t) u(t)^j e_p(-ajt).
\]
For every \(1\le j<p\), including odd \(j\), Parseval over the translations gives
\[
        \sum_a|m_j(a)|^2
             =\frac{p\sum_t F(t)^2}{(pq)^2}=\frac1{qG_0}.
\]
Cauchy–Schwarz against the true fair anchor law \(\mu(a)\) yields \(\mathbb E_a |m_j(a)|\le G_0^{-1/2}\). Apply (4) directly at \(j\), and Erdős–Turán, to obtain the right side of (6) for the supremum over all true-angle arcs. In particular at every slow mark, except on a set of anchor tapes of fair probability \(o(1)\), every true-angle arc \(I\) inside the singular interval of (7) receives \(|I|/(2\pi)+o(1)\) of the total squared singular mass, uniformly in \(I\). The deterministic statement for the given \(+\mathrm i\) sector in (7) still applies at its specified exposed anchor.
