# Reading concentrated Mahler measure at arbitrary conjugate angles

Let \(\alpha\ne0\) be algebraic and let \(\mathcal S\) be a nonempty conjugation-stable set of at most \(k\) distinct conjugates outside the unit circle, for a fixed \(k\). Write \(h=\sum_{\lambda\in\mathcal S}\ln|\lambda|\). Let \(Z_n(t)\) sum \(t^{|\operatorname{supp}W|}\) over signed words on sites \(0,\ldots,n-1\) with \(W(\alpha)=0\), including the empty word. If \(h\to0\) and \(nh\to\infty\), then, uniformly for \(C\) in a fixed compact subinterval of \((0,\infty)\),
\[
 \limsup\left\{\frac{\ln Z_n(Ch)}{nh}-(2C-1)_+\right\}\le0.          \tag{1}
\]
The conjugate angles and all gaps between conjugates can vary arbitrarily. The asymptotic statement gives no explicit modulus of convergence. By reversing the coefficient word, the same statement holds for a selected set of contracting conjugates and the sum of their negative log moduli.

At an actual prime \(p\), let \(n=\lceil\log_2 p\rceil\), \(\operatorname{ord}_p(x)>\sqrt p\) and \(v=E_2(x)/n\to0\) be the ordinary fair collision rate. Take the nontorsion unit marked by the endpoint projection theorem. If a bounded number of its expanding conjugates carry total log modulus \(h\sim v\), the polynomial \(P_x(z)\) counting its even signed returns **at the prime** satisfies
\[
  \frac1{nv}\sum_{\rho:P_x(\rho)=0}\delta_{\rho/v}
       \ \longrightarrow\ \frac1\pi\,dy\ \text{on each of the lines }
                         \Re w=\pm\tfrac12.                            \tag{2}
\]
This is local weak convergence with multiplicities; the limit is zero off the two lines. In particular the proportion missing from \(r/2<|z|\le r\) tends to one at \(r=Cv\) for fixed \(C\le1/2\). The largest \(0<r\le1/2\) missing at least half its reference count is \((2/\sqrt{15}+o(1))v\). The condition holds when the total logarithmic Mahler measure is \((1+o(1))v\) and all but \(o(v)\) of that measure comes from a bounded number of conjugates. One can always include their complex conjugates, because the marked total measure is at most \((1+o(1))v\). This gives a sufficient arithmetic condition at each prime, with no requirement of full native equality. It leaves open the case in which many individually small moduli carry the measure. [Comparison at the original prime](reading-the-two-lines-of-zeros-without-exact-lifting-at-the-prime.md) · [Reference annulus and its inversion](where-the-first-extensive-zeros-appear-at-a-small-salem-number.md#the-full-zero-distribution-at-radius-proportional-to-h)

## Finding one power simultaneously for all the selected angles

It suffices to work after passage to a subsequence of any proposed counterexample. Make the number of chosen conjugates constant. Pass to limits of all the log moduli divided by \(h\), delete the zero-limit ones, and replace \(h\) by the sum for the retained list. Its ratio to the old \(h\) tends to one, its activity parameter remains in the same type of compact interval, and every original zero word vanishes at every retained conjugate. This leaves a positive lower bound for the normalized moduli, and preserves complex conjugation symmetry.

Let \(\theta_\nu\) be the vector of the retained angles in the fixed torus \(\mathbb T^j=(\mathbb R/2\pi\mathbb Z)^j\), where \(\nu\) indexes the sequence. There exist positive integers \(q_\nu\to\infty\), after a further subsequence, such that
\[
       q_\nu h_\nu\to0,\qquad
       \max_i|\arg(e^{iq_\nu\theta_{\nu,i}})|
                  =O(q_\nu h_\nu),\qquad
       \ln(1/(q_\nu h_\nu))=o(n_\nu h_\nu).                            \tag{3}
\]
To prove this, consider the closed subgroups of \(\mathbb R\times\mathbb T^j\) consisting of \((m h_\nu,m\theta_\nu)\) for \(m\in\mathbb Z\). Their distance functions in the usual translation-invariant product metric are 1-Lipschitz and bounded on compact sets by the distance to zero. Take a locally uniform convergent subsequence and let \(G\) be the zero set of the limit. Each point of \(G\) is approached by points of the corresponding groups along this entire subsequence, and each bounded convergent subsequence of group elements has its limit in \(G\). It follows that \(G\) is a closed subgroup projecting onto \(\mathbb R\): to get real coordinate \(s\), round \(s/h_\nu\) to the nearest integer and use compactness of the torus.

Lift \(G\) to its complete closed inverse image \(\widetilde G\subset\mathbb R^{j+1}\). Let \(V\) be a largest vector subspace it contains. The subgroup \(\widetilde G\cap V^\perp\) is discrete. Otherwise normalize a sequence of nonzero elements tending to zero, pass to a limiting unit vector, and approximate every real multiple of it by integer multiples of the original elements. Closedness would give another line in \(\widetilde G\) orthogonal to \(V\). Each element splits into its projection on \(V\) and a member of this discrete, hence countable, subgroup. Since the projection of \(\widetilde G\) on the first coordinate is all of \(\mathbb R\), \(V\) contains \((1,\omega)\) for some fixed \(\omega\in\mathbb R^j\).

For each fixed positive integer \(l\) the point \((1/l,\omega/l\bmod 2\pi)\) can therefore be approximated along the entire subsequence. Choose \(l\to\infty\) sufficiently slowly that the approximation error is \(o(1/l)\), \(l h_\nu\to0\), and \(\ln l=o(n_\nu h_\nu)\). The approximating integers \(q_\nu\) give (3). Constants in the angular bound may depend on the subsequence; the limiting assertion (1) follows by contradiction and hence requires no uniform angle bound on the initial data.

## Counting each coincident root at its allowable multiplicity

Suppress \(\nu\), put \(\beta=\alpha^q\), \(e=[\mathbb Q(\alpha):\mathbb Q(\beta)]\), and \(s=\min(e,j)\). The relation \(T^q-\beta\) gives \(1\le e\le q\). Every conjugate of \(\beta\) has exactly \(e\) distinct \(\alpha\)-conjugates above it, by separability and extension of embeddings. Keep the distinct values \(z=\lambda^q\) for \(\lambda\in\mathcal S\), counting each image just once, and put \(h'=\sum_z\ln|z|\). No more than \(s\) of the selected roots can have the same image, so
\[
                 qh/j\le h'\le qh,\qquad  h\le s h'/q\le jh .          \tag{4}
\]
The distinct powered list is closed under conjugation, and can have real roots even if its inputs were nonreal. After extracting a fixed cardinality its normalized real log moduli are bounded below and its principal arguments divided by \(h'\) are bounded by (3)–(4). It now satisfies the hypotheses of the [confluent real and complex block bound, (5)](several-expanding-conjugates-can-together-determine-the-annular-zero-count.md#the-block-and-its-iteration), with step \(h'\to0\).

Write \(\Phi_\alpha(n,t)=Z_n(t)/(1+2t)^n\), the zero probability of independent ternary digits. On the dual group the one-site factor is \(f_t(\theta)=1-b_t(1-\cos\theta)\), \(b_t=2t/(1+2t)\). It is nonnegative for \(t\le1/2\). Split the actual word into all \(q\) residue lanes, of lengths \(\ell_a\in\{\lfloor n/q\rfloor,\lceil n/q\rceil\}\); their factors are denoted \(F_a\). The \(q\) cyclic windows of \(s\) consecutive residues cover each lane \(s\) times. Hölder bounds \(\int\prod_a F_a\) by \(\prod_J(\int\prod_{a\in J}F_a^{q/s})^{1/q}\) over these windows. In a window the corresponding lattices of digit values form a direct sum over the integers, since the \(s\) consecutive powers are linearly independent over \(\mathbb Q(\beta)\). A wrap in the residue labels only multiplies the wrapped powers by the nonzero scalar \(\beta^{\pm1}\) in that field. Restriction of Haar characters to the direct sum gives independent Haar characters on the lanes. The same calculation can use just the additive group generated by the finitely many participating powers.

Put \(R=q/s\). For \(b_{t'}=(1-e^{-2Rb_t})/2\) one has \(f_t^R\le f_{t'}\), by \(1-y\le e^{-y}\) and the chord bound on the convex function \(u\mapsto e^{-Rb_tu}\), \(0\le u\le2\). In particular the comparison uses the law of an ordinary ternary digit also for nonintegral \(q/s\). Thus
\[
 \ln\Phi_\alpha(n,t)\ \le\ \frac{s}{q}
                      \sum_{a<q}\ln\Phi_\beta(\ell_a,t').
\]
Here \(t=Ch\), \(Rt\le Cqh\to0\), \(t'=Rt(1+O(Rt))\), and \(t'/h'\) stays in a compact subinterval of \((0,\infty)\) by (4). For each lane the normalized-probability version of the cited block estimate gives
\[
 \ln\Phi_\beta(\ell_a,t')\le
       -\ell_a\min(2t',h')
       +O\!\left(\ell_a h'\left[\frac{\ln(2+B)}B+h'\right]+B\right),
 \qquad B=\kappa\ln(1/h')
\]
with fixed positive \(\kappa\) on the extracted subsequence. Since \(\sum_a\ell_a=n\), the lesser of \(2t's/q\) and \(h's/q\) is at least \(\min(2t,h)-o(h)\) by (4). The total error after the factor \(s/q\) is \(o(nh)+O(jB)=o(nh)\), using (3). This proves (1) after unnormalizing. In particular no assumption on the degree, the ratios of angles, or preservation of the full power field was used.

For (2) the marked source has at most \(J\) distinct ordinary binary endpoints above a fixed prime endpoint with \(\ln J\ll n e^{-c/v}\). After fixing parity the same bound applies to the augmented fibers. Any biased binary collision probability increases by a factor between one and \(J\) under that merger. For \(0\le t\le1/2\) the ternary law is the difference of two independent binary tapes of a common bias, since that bias \(u\in[0,1/2]\) can be chosen with \(u(1-u)=t/(1+2t)\). Transfer (1) at \(h\sim v\). The lower bound at the prime is \(P_x(t)\ge\max(1,(1+2t)^n e^{-nv}/2)\). The required \(nv\to\infty\) follows already from the original-width collision lower bound under the order assumption. Thus \((nv)^{-1}\ln P_x(Cv)\to(2C-1)_+\) on real compact activity intervals. The original Fourier product comparison for complex activity and the three real witnesses give (2) and the annular cutoff as in the linked reference.

## A summable tail, and a full radical

The number of exterior roots can grow without bound in (2). It suffices that for every fixed \(\delta>0\), at most \(K(\delta)\) conjugates carry total log modulus at least \((1-\delta)v\) for all sufficiently late marks, with \(K(\delta)\) independent of the width. Complete the selected list under complex conjugation, at most doubling its size. Its resulting total \(h\) lies between \((1-\delta)v\) and \((1+o(1))v\) by the marked measure bound. For each fixed \(C>0\), apply (1) at the unchanged physical activity \(t=Cv\), so the new activity parameter \(Cv/h\) remains in a compact positive interval. After division by \(nv\), transfer to the prime gives \(\limsup \ln P_x(Cv)/(nv)\le(2C-1+\delta)_+\). First take the limit over marks for fixed \(\delta\), then decrease \(\delta\) to zero. The same lower comparison and complex argument prove (2), including its annular consequence.

There is a separate native extension when a concentrated source is replaced by a full radical. Let \(\gamma^a=\alpha\) with \([\mathbb Q(\gamma):\mathbb Q(\alpha)]=a\). For the first \(n\) powers of \(\gamma\), the \(a\) residue lanes are independent over \(\mathbb Q(\alpha)\), in the sense that a signed sum vanishes if and only if every lane sum vanishes at \(\alpha\). Thus \(Z_n^\gamma(t)=\prod_{i<a} Z_{\ell_i}^\alpha(t)\), with \(\ell_i\) equal to \(\lfloor n/a\rfloor\) or \(\lceil n/a\rceil\). If (1) applies to the base at log-modulus budget \(h\to0\) and \(nh/a\to\infty\), it applies to both base widths and hence to the radical at the same activity \(Ch\) and normalization \(nh\). The index \(a\) may grow. In particular a marked radical with this degree equality, \(h\sim v\), and \(nv/a\to\infty\) has the same two-line prime limit by the bounded-fiber comparison, even if its many equally sized exterior log moduli do not have a summable tail after normalization. One can equally apply the fixed-\(\delta\) argument of the preceding paragraph at the base. Independence here is used only at the native radical.
