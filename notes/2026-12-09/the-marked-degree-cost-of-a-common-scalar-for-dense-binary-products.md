# The marked degree cost of a common scalar for dense binary products

For a nonzero real polynomial \(E\) of width \(s\) (degree at most \(s-1\)), let \(T_b(E)\) be the maximum of \(\|EAB\|_{\mathrm{coeff},\infty}\) over two independently varying sign polynomials \(A,B\) on the first \(b\) sites. Write \(\|E\|_{\mathbb T}=\max_{|z|=1}|E(z)|\). Then
\[
      \frac b8\|E\|_{\mathbb T}\le T_b(E)\le b\|E\|_{\mathbb T}
                          \qquad(1\le s\le b).                         \tag{1}
\]
For ordinary binary words the same lower bound holds with denominator 32; the upper bound is unchanged. The upper bound holds for every \(s\). This characterizes the approximation norm in the [dense-product argument (4)](how-a-short-dominant-relation-propagates-binary-growth-at-one-prime.md#a-common-scalar-from-the-actual-word-removes-the-circle-condition).

Take a primitive monic irreducible unit polynomial \(P\), its root \(\alpha\), its degree \(d\), its logarithmic Mahler measure \(H>0\), and \(\Delta=|\operatorname{disc}P|\). Suppose every relation in a selected family at a reduction \(x\) of \(\alpha\) also vanishes at \(\alpha\). If an integer tape \(Q\) satisfies \(Q(x)\ne0\) and the real residual \(E\) differs from \(Q\) by a real linear combination of translates of those relations, then
\[
              T_b(E)\ \ge\ (b/8)\exp(-(s-1)H/d)\qquad(s\le b).       \tag{2}
\]
In particular the direct bound by a fixed constant on every coefficient of every residual product needs \((s-1)H\ge d\ln b-O(d)\), regardless of the size of the integer coefficients permitted for the common scalar. This is a constraint on that step of the proof at an individual marked source.

There is a matching construction that uses only the marked degree in its logarithmic cost. Let \(G=P C\in\mathbb Z[T]\) be any supplied modular relation of degree \(w\), with \(C(x)\ne0\); the cofactor may have arbitrary multiplicities. Set \(B=\|G\|_1\), \(M=B+1\). At every prime \(p>2\sqrt\Delta\) and every such reduction, whenever \(s\ge w\) and
\[
     (s-w+1)H\ \ge\ d\ln(24M^2 b d w B)-\tfrac12\ln\Delta+\ln2,     \tag{3}
\]
there are an integer polynomial \(Q\) of degree less than \(w\), with \(Q(x)\ne0\), and a real polynomial \(E\) of width \(s\) such that \(G\mid Q-E\) in \(\mathbb R[T]\) and \(\|E\|_{\mathbb T}\le1/(24M^2b)\). In particular the coefficient budget for applying this result is the one-norm of the **supplied** relation, even when \(P\) itself has much larger coefficients. The additive cost \(w\) remains in (3). For fixed \(P,G,M\) the least width of a residual with \(T_b(E)\le1/(24M^2)\) is \((d/H)\ln b+O_{P,G,M}(1)\) as \(b\to\infty\), both natively and at all the given reductions. Here a native scalar is required to be nonzero at \(\alpha\), and inequalities (1)–(2) apply at the minimal width because (3) makes that width less than \(b\) eventually.

## Fourier coefficients and the integral norm

For the upper bound in (1), on the unit circle \(\int |AB|\le\|A\|_2\|B\|_2=b\) with normalized Haar measure. For the lower bound, allow both inputs to be the complex tape with coefficient \(e^{ij\theta}\) at site \(j\). Their product coefficient at site \(h\) is \(e^{ih\theta}\) times the triangular count of pairs \(i+j=h\). For the two coefficients of \(EAB\) at \(h=b-1,2b-1\), strip the respective phases \(e^{ih\theta}\) and add. A site \(j\) of \(E\) has respective weights \(b-j\) and \(j\), also for \(j=0\). The answer is therefore \(bE(e^{-i\theta})\). The complex test costs at most four times the maximum for real sign inputs in each output coefficient: separate real and imaginary parts in each tape and use convexity on the real cubes. Every sign tape is a difference of two binary tapes, costing at most four more for the binary lower bound.

Since \(Q(x)\ne0\), \(Q(\alpha)\) is a nonzero algebraic integer. At every conjugate \(\lambda\), \(Q(\lambda)=E(\lambda)\). The maximum modulus principle inside the unit disk, also applied to the reversed polynomial, bounds \(|E(\lambda)|\) by \(\|E\|_{\mathbb T}\max(1,|\lambda|)^{s-1}\). Multiplying over the conjugates proves (2).

## Interpolation at the marked factor only

Use the lattice of the order \(\mathbb Z[\alpha]\) in its real and complex embeddings. At a root \(\lambda\) of \(P\) set
\[
 L_\lambda(T)=\frac{P(T)}{(T-\lambda)P'(\lambda)},\qquad
 R_\lambda=\frac{|P'(\lambda)|\max(1,|\lambda|)^{s-w+1}}{24M^2 b d w B}.
\]
The radii have product, with conjugate pairs counted twice, equal to
\[
  \Delta\exp((s-w+1)H)(24M^2 b d w B)^{-d}\ge2\sqrt\Delta .
\]
Scale them down by a common factor so the product is exactly \(2\sqrt\Delta\). There is a nonzero order point \(R(\alpha)\), \(R\in\mathbb Z[T]\) of degree below \(d\), whose embeddings have moduli within the scaled radii. Indeed the real intervals and complex disks form a centrally symmetric convex body of volume \(2^{r_1}\pi^{r_2}\,2\sqrt\Delta\), whereas the covolume of the order is \(2^{-r_2}\sqrt\Delta\), with \(d=r_1+2r_2\). Minkowski's convex body theorem applies strictly. Its nonzero integral norm is at most \(2\sqrt\Delta<p\), so \(R(x)\ne0\). The same native \(R\) works at all the stipulated reductions for these widths.

Choose \(Q=CR\). In the interpolation formula
\[
 E(T)=\sum_{P(\lambda)=0}R(\lambda)\,C(T)L_\lambda(T)\,A_\lambda(T),
 \qquad
 A_\lambda(T)=
 \begin{cases}(T/\lambda)^{s-w},& |\lambda|>1,\\1,&|\lambda|\le1,
 \end{cases}
\]
conjugation gives real coefficients, the degree is at most \(s-1\), and \(Q-E\) is divisible by \(G\): after cancellation of \(C\), the difference vanishes at every simple root of \(P\). In particular repeated unmarked factors cause no loss. For every root, \(C L_\lambda=G/[(T-\lambda)P'(\lambda)]\). The coefficient one-norm of \(G/(T-\lambda)\) is at most \(wB/\max(1,|\lambda|)\). For \(|\lambda|\le1\), synthetic division downward from the leading coefficient bounds each quotient coefficient by \(B\). For \(|\lambda|>1\), divide upward from the constant term to bound each by \(B/|\lambda|\). Each summand in \(E\) consequently has circle norm at most \(1/(24M^2bd)\) by the prescribed radii. This proves (3).

## Dense-product growth at the supplied prime

Let \(A_b\) now denote the support of digits in \([-M,M]\) on the first \(b\) powers of \(x\), and \(Y_b=e^{g_b}\) the ordinary binary support. The hypotheses of (3) give
\[
             |A_{2b+s-2}|\ \ge\ \tfrac12\min(p,|A_b|^2).              \tag{4}
\]
To see this, a sum \(F\) of at most six signed products of two digit words has \(\|EF\|_{\mathrm{coeff},\infty}\le6M^2b\|E\|_{\mathbb T}\le1/4\). Writing \(Q-E=GU\), round the coefficients of \(UF\) to adjacent nearest integers. The integer polynomial \(QF-G\,\operatorname{round}(UF)\) has digits of magnitude at most \(1/4+B/2\le M\) on the stated sites and takes the value \(Q(x)F(x)\). Apply the [finite-field ratio argument (2)](how-a-short-dominant-relation-propagates-binary-growth-at-one-prime.md#squaring-all-the-dense-words). If \(s\le b\), using binary inputs in that same argument also gives \(g_{2b}-g_b\gg\min(g_b,\ln p-g_b)/\ln(2B)\) by the ordinary binary-box bound.

Here is a sufficient condition at one seed width for uniform propagation at **every** longer width of the same prime:
\[
 b\ge2w,\qquad bH\ge 8d\ln(48 M^2 b d w B)
 \quad\Longrightarrow\quad
 g_n\gg\frac1{\ln(2B)}\min\!\left(\ln p,\ \frac nb\ln|A_b|\right)
                  \qquad(n\ge b).                                      \tag{5}
\]
All implied constants are absolute. For \(t\ge b\) choose \(s(t)=w-1+\lceil H^{-1}(d\ln(24M^2t d w B)+\ln2)\rceil\), enlarged to \(w\) if necessary. These widths meet (3) since \(\Delta\ge1\). The seed conditions ensure \(s(t)\le t\) (the function \(\ln(48M^2t d w B)/t\) decreases). Iterate (4) at \(t_0=b,\ t_{i+1}=2t_i+s(t_i)\), so that \(2^i b\le t_i\le3^ib\). Now \(s(t_i)\le w+H^{-1}d[\ln(48M^2b d w B)+i\ln3]+1\). Hence \(\sum_i2^{-i-1}s(t_i)\ll b\) and \(t_i\ll2^i b\). Up to saturation at \(p/2\), \(\ln(|A_{t_i}|/2)\ge2^i\ln(|A_b|/2)\); after saturation use monotonicity. Since \(|A_b|\ge3\), and \(|A_n|\le Y_n^{\lceil\log_2(2M+1)\rceil}\) by binary digit expansion, this proves (5).

An explicit case separates the marked-degree test from packing in the residual space of the supplied polynomial. Fix any Salem unit with minimal polynomial \(P\) and \(H<\ln2\), take \(n=\lceil\log_2p\rceil\) along its sufficiently large reducing primes, and at a seed width \(b\to\infty\) with \(b\le n\) put \(a=\lfloor b/3\rfloor\) and \(G=(T^a-1)P\). Its cost is bounded independently of \(b\), and its degree \(w=a+d\) makes the full residual space have dimension \(w\). At every reduction with order \(>n\), the cofactor is nonzero. The ambient seed test \(\ln|A_b|>\ln2+C w\ln(2Mb)\) for this supplied family cannot hold, since \(|A_b|\le(2M+1)^b\). Yet (5) applies for all sufficiently large \(b\) because the marked \(P\) is fixed, even though both \(P\) and the supplied relation have unit-circle roots. Such high-order reductions exist on a positive density of primes by splitting in the fixed normal closure and omitting the prime divisors of the norms of \(\alpha^j-1\) through logarithmic \(j\). This example concerns the dimension charged to a specified family; one can also supply the smaller fixed \(P\) directly here.

For a moving marked factor, (2) explains why replacing the ambient packing estimate by collision entropy alone cannot make the single-scalar approximation work below \(sH\sim d\ln b\) when all the supplied relations lift natively. It does not constrain independent routes that estimate only typical products or encode different inputs with different scalars.

## A positive fraction of fair words has a smaller interpolation cost

Let \(E_2(b)=-\ln\sum_y\Pr(X_b=y)^2\) for the actual fair binary endpoint at the mark. Keep the hypotheses on \(P,G,C,x,p\) from (3). For \(s\ge w\) put
\[
     m=1+\lfloor(s-w)/2\rfloor,\qquad q_\lambda=\min(|\lambda|,|\lambda|^{-1}),\qquad
     K_m(q)=\sum_{j=0}^{m-1}q^{2j}.
\]
Then the following weaker condition suffices for an estimate using the measured collision entropy:
\[
  (s-w+1)H+\sum_{P(\lambda)=0}\ln K_m(q_\lambda)
    \ \ge\ d\ln(48 b d w B)-\tfrac12\ln\Delta+\ln 2
 \quad\Longrightarrow\quad
 |A_{2b+s-2}|\ge\tfrac1{32}\min(p,e^{2E_2(b)}).                      \tag{6}
\]
When \(w\le b/2\), an absolute constant \(C_0\) gives the original-width consequence
\[
 bH\ge C_0d\ln(2dwB)
 \quad\Longrightarrow\quad
 v_b\gg\frac{[\min\{\ln p,2E_2(b)\}-g_b]_+}{\ln(2B)}.               \tag{7}
\]
In particular no factor \(\ln b\) is charged to the marked degree in the sufficient condition in (7). If the collision entropy is at most half the support logarithm, (7) alone gives no gain. The doubling in (6) uses a subset of the actual fair input words; (5) retains the full support because it controls every dense product. At the coarse level of unspecified absolute constants, the condition \(bH\ge C_0d\ln(2dwB)\) with \(b\ge2w\) also implies the hypothesis of (5) for nontorsion algebraic units. Indeed [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401) gives \(\ln^+(1/H)=O(\ln(2d))\), enough to absorb \(\ln b=\ln(bH/d)+\ln d+\ln(1/H)\) by increasing the absolute constant. The more precise change in (6) concerns the actual interpolation cost at a specified auxiliary width \(s\); (8) quantifies its effect.

For the new interpolant use the same basis \(C L_\lambda\) with
\[
 A_\lambda(T)=
 \left(\frac{\sum_{j=0}^{m-1}\bar\lambda^j T^j}{\sum_{j=0}^{m-1}|\lambda|^{2j}}\right)^2,
\]
multiplying this by \((T/\lambda)^e\) at expanding roots only, where \(e=s-w-2(m-1)\in\{0,1\}\). This polynomial is one at \(T=\lambda\) and its circle one-norm, with normalized Haar measure, is exactly
\[
         [\max(1,|\lambda|)^{s-w} K_m(q_\lambda)]^{-1}
\]
by Parseval. Use embedding radii
\[
  R_\lambda=\frac{|P'(\lambda)|\max(1,|\lambda|)^{s-w+1}
                       K_m(q_\lambda)}{48 b d w B}.
\]
Under (6) their product is at least \(2\sqrt\Delta\); scale and apply Minkowski as before. This gives one \(Q(x)\ne0\) and real width-\(s\) residual \(E\equiv Q\bmod G\) with \(\|E\|_{L^1(\mathbb T)}\le1/(48b)\).

A random fair sign polynomial \(J\) of width \(b\) has \(\mathbb E|J(e^{it})|^2=b\) at every angle. With probability at least \(1/2\) it satisfies \(\int|E||J|^2\le2b\|E\|_{L^1}\). Every pair of words in this good family obeys
\[
                    \|E J_1 J_2\|_{\mathrm{coeff},\infty}
                         \le 2b\|E\|_{L^1}
\]
by weighted Cauchy–Schwarz in the coefficient integral. Thus all six-product expressions on the good words have residual at most \(1/4\), and the same nearest rounding at \(G\) gives digits bounded by \(M\). The image of this family in the measured field has at least \(e^{E_2(b)}/4\) points by Cauchy–Schwarz on its probability mass. Here the sign endpoint is an affine image of the binary endpoint with nonzero linear coefficient two. Applying the finite-field slope argument to these good endpoints proves (6), including the trivial one-point case.

For (7) choose \(s=b\). Then \(m\ge b/4\) and for \(t\ge0\),
\[
                  K_m(e^{-t})\ge\int_0^m e^{-2ut}\,du
                     \ge \frac m{1+2mt}\gg \frac b{1+bt}.
\]
The absolute logarithms of the root moduli sum to \(2H\) since \(P\) is a unit polynomial. AM–GM gives \(\prod_\lambda b/K_m(q_\lambda)\le[C(1+2bH/d)]^d\). Together with \(b-w+1\ge b/2\) and \(\Delta\ge1\), the hypothesis of (7) suffices for (6), since \(z/2\ge \ln(CdwB)+\ln(1+2z)+(\ln2)/d\) once \(z=bH/d\) is a sufficiently large absolute multiple of \(\ln(2dwB)\). Finally \(\ln |A_{3b-2}|\le g_b+O(v_b\ln(2B))\) by the binary-box bound used for (4). If \(Y_b>p/2\), \(v_b=\ln p-g_b\) by full binary coverage on the next block. Otherwise \(v_b\ge\ln(3/2)\) absorbs the fixed \(\ln32\).

For fixed \(P,G\) the one-norm interpolation scale itself is sharp, including its second term. If the marked polynomial has \(u\) unit-circle roots, the least \(s\) admitting \(Q(x)\ne0\), \(G\mid Q-E\) over the reals, and \(\|E\|_{L^1}\le1/(48b)\), is
\[
                 s=(d/H)\ln b-(u/H)\ln\ln b+O_{P,G}(1)
                          \qquad(b\to\infty).                          \tag{8}
\]
In fact each coefficient of \(E\) is at most its circle one-norm. At a conjugate \(\lambda\), the sum of its possible monomials costs at most \(\max(1,|\lambda|)^{s-1}\sum_{j<s} q_\lambda^j\). The integral norm therefore gives \((s-1)H+u\ln s\ge d\ln b-O_P(1)\). Conversely the left of (6) is \(sH+u\ln s+O_{P,G}(1)\) as \(s\to\infty\). Solving these two inequalities gives (8). This quantifies the norm used to select a common set of fair words. An arbitrary large subfamily can have different spectral weights.
