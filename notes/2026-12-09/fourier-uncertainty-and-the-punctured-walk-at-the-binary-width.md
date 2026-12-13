# Fourier uncertainty and the punctured affine walk at the binary width

Let \(p\) be an odd prime, \(x\in\mathbb F_p^\times\), and \(1\le n\le\min(\operatorname{ord}_p(x),C\ln p)\) for a fixed \(C\). Let \(A=S_n(x)\) be the distinct sums using the first \(n\) powers with binary coefficients, \(Y=|A|\), and \(h=(\ln Y)/n\). For any nonempty set \(E\), write \(\Lambda_E=|E|^{-3}\#\{a+b=c+d:a,b,c,d\in E\}\). In the regime \(h\to0\) the all-prime progression estimate gives
\[
 \Lambda_A\le 1/G(h),\qquad
 G(h)=\exp\!\left(c\left[\frac{\ln(1/h)}{\ln\ln(1/h)}\right]^{1/36}\right).
\]
The same proof covers the stated one-sided width range. Its progression hit probability costs \(O_C(C_r\ln(2V)/n)\), since \(1/\ln p\le C/n\). The containing progression in the energy argument still has size below \(p\) since \(nh=o(\ln p)\) and \(1/n=O(h)\). This supplies the arithmetic input to the finite Fourier estimates below. The connection between additive energy and Fourier uncertainty also occurs in scattering theory. [All-prime energy estimate (7)](a-logarithmic-visit-bound-for-power-steps-in-every-fixed-rank-progression.md#additive-energy-of-the-set-of-distinct-endpoints) · [Dyatlov and Zahl](https://arxiv.org/abs/1504.06589)

## Restricting position and frequency simultaneously

Let \(\mathcal F\) be the unitary Fourier transform of \(\mathbb F_p\). Write \(1_E\) for projection onto coordinates in \(E\) when it multiplies an operator. For every nonempty frequency set \(B\), put \(D=Y|B|/p\). Then
\[
          \|1_B\mathcal F1_A\|_{2\to2}^8
                   \le D^3\Lambda_A\Lambda_B.                         \tag{1}
\]
In particular, for every test function supported on \(A\), every choice of at most \(p/Y\) frequencies receives at most the fraction \(G(h)^{-1/4}\) of its squared Fourier norm.

For \(L=1_B\mathcal F1_A\), let \(r_B(t)\) count differences of elements of \(B\) equal to \(t\). With the unnormalized Fourier sum \(a(t)=\sum_{y\in A}e^{2\pi i t y/p}\), we have
\[
 \operatorname{tr}((LL^*)^2)
   =p^{-2}\sum_t r_B(t)|a(t)|^2
   \le p^{-3/2}\sqrt{Y^3\Lambda_A |B|^3\Lambda_B}.
\]
Here \(\sum_t |a(t)|^4=pY^3\Lambda_A\). The fourth power of the largest singular value is bounded by the trace. Squaring gives (1).

For the symmetric additive walk with steps \(\pm x^i\), its normalized Laplacian has eigenvalues \(\ell_t=n^{-1}\sum_{i<n}(1-\cos(2\pi t x^i/p))\). Write \(\Phi\) for the probability that one step leaves \(A\) from a uniform start in \(A\). The Fourier probabilities \(v_t=|a(t)|^2/(pY)\) satisfy \(\sum v_t=1\), \(\sum\ell_t v_t=\Phi\), and \(\sum v_t^2=Y\Lambda_A/p\). Hence for each \(s>0\),
\[
 \frac Yp \#\{t:\ell_t\le s\}
      \ \ge\ \frac{(1-\Phi/s)_+^2}{\Lambda_A}.                        \tag{2}
\]
Indeed at least \((1-\Phi/s)_+\) of the Fourier probability lies in this band. Cauchy–Schwarz proves (2). Since \(\Phi\le h/(2\ln2)\), the band \(\ell_t\le h/\ln2\) contains at least \(pG(h)/(4Y)\) modes. [Boundary of the actual support](../../solved-conjectures/research/lehmer-mahler-measure/the-binary-support-itself-is-a-small-cut-in-the-power-cayley-graph.md)

## Singular values of the full punctured affine evolution

Use counting measure and columns for input. Let \(P\) give equal weight to the two transitions \(y\mapsto xy\) and \(y\mapsto xy+1\). Let \(Q\) project off zero and put \(K=QPQ\), with zero row and column at the deleted vertex. Let \(\mu\) be the probability law of the ordinary \(n\)-step endpoint from zero and \(q=\sum_y\mu(y)^2\) its collision probability. For \(0<\delta<1\),
\[
 \#\{j:\sigma_j(K^n)\ge\sqrt{\delta q}\}
 \ \ge\ (1-\delta)^{4/3}\frac{p}{Y}\Lambda_A^{-1/3}- (n+1).
                                                                         \tag{3}
\]
In particular this counts singular values at a threshold at least \(\sqrt{\delta/Y}\). The deletion cost is additive in the count.

The action of \(P^n\) is multiplication of the input coordinate by \(x^n\) followed by convolution with \(\mu\). Its singular values are the magnitudes of the unnormalized Fourier sums \(\widehat\mu(t)\). Let \(B=\{t:|\widehat\mu(t)|^2\ge\delta q\}\). By Parseval at least \(1-\delta\) of the Fourier mass of \(\mu/\sqrt q\) lies in \(B\). Apply (1) to this unit vector supported on \(A\), with \(\Lambda_B\le1\). This gives the first term of (3) for the ordinary chain.

For completeness, \(P^n-Q(PQ)^n\) has rank at most \(n+1\). Insert a \(Q\) in each of the \(n+1\) vertex slots of the product, telescoping the changes. Each difference factors through \(I-Q\), of rank one. Since \(Q(PQ)^n=K^n\), singular-value interlacing proves (3). This comparison uses the full punctured evolution for \(n\) steps. A count of its complex resonance eigenvalues would need additional control of the nonnormal operator.

## Accumulated angular deficit on the actual reachable balls

There is also a direct consequence for the angular count on the punctured balls. Cauchy–Schwarz for the Fourier transforms of the two indicators bounds the mixed additive energy of \(A,uA\) by \(Y^3\Lambda_A\) for every \(u\ne0\). Another application to the representation counts for \(A+uA\) gives
\[
             |A+uA|\ge Y/\Lambda_A,\qquad
             |S_{2n}(x)|\ge Y/\Lambda_A.                               \tag{4}
\]
The second assertion takes \(u=x^n\).

For each \(j\), let \(P_j\) be the one-step punctured transition from the ball reachable from \(1\) in at most \(j-1\) steps to the next ball. Write \(Y_j=|S_j(x)|\), and count its singular angles by \(N_j(t)=\#\{\sigma(P_j)\ge\cos(\pi t/2)\}\). Each ordinary run of length \(l\) in \(x S_j\) contributes at least \(1/12\) to \(\int_0^{1/2}(tY_j-N_j(t))\,dt\), after deletion as well. A proper \(S_j\) has exactly \(Y_{j+1}-Y_j\) runs. If some \(S_j\) already fills the field, the increment is zero and this integral is nonnegative at odd \(p\). Indeed on the full punctured graph its angles are \(2i/(2p-1)\) for \(1\le i<p\), so \(N_j(t)\le pt\). It follows that
\[
 \sum_{j=n}^{2n-1}\int_0^{1/2}
       \left(t-\frac{N_j(t)}{Y_j}\right)\,dt
 \ \ge\ \frac1{12}\ln\frac{Y_{2n}}{Y_n}
 \ \ge\ \frac1{12}\ln\frac1{\Lambda_A}.                              \tag{5}
\]
The first inequality sums \((Y_{j+1}-Y_j)/Y_j\ge\ln(Y_{j+1}/Y_j)\). This sector therefore accumulates a divergent deficit whenever \(h\to0\), even along a sequence where its mean deficit goes to zero. The lower bound grows at least as \(c(\ln(1/h)/\ln\ln(1/h))^{1/36}\). A positive uniform exponential growth rate would require control on the scale of the number of sites. [Exact run count and the sector integral](what-the-fourth-singular-moment-counts-on-punctured-affine-balls.md#a-count-restricted-to-one-angular-sector)

In fact this deficit accumulates on many different scales below the original width. For \(h\) small there are \(\gg\ln(1/h)\) disjoint integer bands \([b,2b)\subseteq[1,n)\) with \(b\) a power of two and \(n\sqrt h\le b\le n/2\). On each band \(h_b=(\ln Y_b)/b\le\sqrt h\), and \(n\sqrt h\to\infty\) since \(Y\ge2\). Applying (5) to each band bounds both the integrated sector deficit and the growth on that band from below. Every individual width has nonnegative sector integral. Thus
\[
 \sum_{j=1}^{n-1}\int_0^{1/2}\left(t-\frac{N_j(t)}{Y_j}\right)dt
       \ \gg\ \frac{(\ln(1/h))^{37/36}}{(\ln\ln(1/h))^{1/36}},
 \qquad
 \ln Y_n\ \gg\ \frac{(\ln(1/h))^{37/36}}{(\ln\ln(1/h))^{1/36}}.    \tag{6}
\]
For the second claim sum (4) in logarithms, using the disjoint growth intervals. This is a lower bound for the unnormalized sum at the original width. Dividing by \(n\) still allows a zero limit.

## A comparison using the actual return probabilities

Let \(\mu_t\) be the fair binary endpoint law after \(t\) ordinary affine steps, and \(q_t=\sum\mu_t^2\). This is the probability that two independent walkers from zero meet at time \(t\), or equivalently the return probability for their difference. For all \(m,t\),
\[
 \frac{q_{m+t}}{q_m}\le
 \min\!\left(1,\big[\Lambda_{S_m} (Y_m q_t)^3\big]^{1/4}\right).
                                                                         \tag{7}
\]
The same right side bounds \(\|K^t1_{S_m}\|_{2\to2}^2\).

For a probability measure \(\nu\) let \(R(z)=\sum_y\nu(y)\nu(y+z)\), \(q=R(0)\), and let \(C_\nu\) be its convolution operator. The fourth-power trace for \(C_\nu1_E\) is \(\sum_z r_E(z)R(z)^2\). Cauchy–Schwarz bounds its square by \(|E|^3\Lambda_E\sum_zR(z)^4\). Since \(0\le R(z)\le q\) and \(\sum_z R(z)=1\), the last sum is at most \(q^3\). Apply this with \(\nu=\mu_t\) and \(E=x^t S_m\), which has the same energy as \(S_m\). The norm bound follows for \(P^t1_{S_m}\) by dilation, and for \(K^t1_{S_m}\) by entrywise domination on absolute values. Acting on \(\mu_m\) with \(P^t\) proves the return bound. For example, whenever \(Y_m q_t\le1\) and the energy estimate applies at \(m\), this step reduces the meeting probability by a factor at least \(G(h_m)^{1/4}\).
