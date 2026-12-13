# Complex eigenvalues of the reflected punctured affine evolution

Let \(P\) send a point \(y\) of the odd prime field to \(xy\) or \(xy+1\) with equal weight, using columns for inputs. Write \(Q\) for projection off zero, \(K=QPQ\), and \(D_u\delta_y=\delta_{uy}\). After \(n\) steps compare the actual punctured evolution with its free dilation reversed in space. The resulting real matrix is
\[
                 B=K^n D_{-x^{-n}}.
\]
The input at \(y\) starts at \(-x^{-n}y\), then takes exactly the original \(n\) steps with the hole. Without the hole the same comparison gives the random reflection \(y\mapsto S-y\), where \(S\) has the binary endpoint law \(\mu\) on \(1,x,\ldots,x^{n-1}\). Thus this comparison fixes a particular finite graph and a particular spectrum. All eigenvalues below count algebraic multiplicity.

Put \(q=\sum_y\mu(y)^2\), \(F(t)=|\widehat\mu(t)|^2\) with the unnormalized Fourier sum, and
\[
           H=\frac{pq}{\sum_t F(t)^2},\qquad e=\frac{n+1}{p}.
\]
At the binary width \(n=\lceil\log_2 p\rceil\), if the multiplier has order at least \(\kappa n\) for a fixed \(\kappa>0\) and \(v=\ln(1/q)/n\to0\), then \(H\to\infty\) and \(e\to0\). Explicitly \(H\ge\exp(c[\ln(1/v)/\ln\ln(1/v)]^{1/36})\). The conclusions below need only \(H\to\infty\) and \(e\to0\), so they also apply in the unrestricted-width regime of the fair energy theorem. [Fair endpoint energy and its width extension](how-the-fair-affine-endpoint-spreads-its-squared-singular-mass.md)

Let \(\delta=H^{-1/3}\). Take the annulus
\[
                 \delta q\ \le |z|^2\le\ H^{-2/3}
\]
and intersect it, separately, with cones of half-angle \(\theta=\arcsin(e^{1/4})\) about the positive and negative real axes, once \(e<1\). Call the two regions \(W_+\) and \(W_-\). For **each** sign,
\[
 \frac1{pq}\sum_{\lambda_j(B)\in W_\pm}|\lambda_j(B)|^2\longrightarrow\frac12,
 \qquad
 \#\{j:\lambda_j(B)\in W_\pm\}\ge(1/4-o(1))\,p q H.                 \tag{1}
\]
In particular each eigenvalue counted has modulus at most \(H^{-1/3}\to0\). In these same regions the following complex spectral sums converge uniformly for \(0\le z\le1\):
\[
       \frac1{p q}\sum_{\lambda_j(B)\in W_\pm}
             \frac{\lambda_j(B)^2}{1-z\lambda_j(B)^2}
                     \longrightarrow\frac12.                           \tag{2}
\]
Each summand before normalization tends uniformly to zero. These are ordinary eigenvalue sums of the reflected evolution, including when the matrix has Jordan blocks.

## The comparison with a self-adjoint operator

Let \(A=P^nD_{-x^{-n}}\). Its entries are \(A_{z,y}=\mu(z+y)\), so \(A\) is self-adjoint. The constant vector gives eigenvalue one. On each two-dimensional space of Fourier frequencies \(t,-t\) with \(t\ne0\), its eigenvalues are \(\pm|\widehat\mu(t)|\), because it interchanges the two modes with conjugate coefficients. Its squared spectral mass is \(pq\), divided as \((pq+1)/2\) on the positive side and \((pq-1)/2\) on the negative side.

The difference \(E=A-B\) has nonnegative entries bounded by the entries of \(A\). Consequently \(\|E\|_{2\to2}\le1\), since \(|Ef|\le A|f|\) and \(A\) is a contraction. Inserting the \(n+1\) individual punctures in the ordinary transition gives \(\operatorname{rank} E\le n+1\). There is a sharper bound on its squared Hilbert–Schmidt norm. The ordinary two-leg loop for two binary words of endpoints \(S_1,S_2\) sends \(y\) to \(y+S_2-S_1\). If the endpoints agree, every starting point closes up. On the leg where we insert the hole, every intermediate vertex is an affine bijection of the starting point. Thus the hole excludes at most \(n+1\) starting points for that word pair. Averaging over the words gives
\[
                 \|E\|_{\rm HS}^2\le\langle E,A\rangle_{\rm HS}
                     =\operatorname{tr}(EA)\le(n+1)q .
\]
The first inequality uses \(0\le E\le A\) entrywise and the equality uses symmetry of \(A\).

There exists a pairing of the eigenvalues \(a_j\) of \(A\) with the genuine complex eigenvalues \(\lambda_j\) of \(B\) satisfying
\[
                      \sum_j |a_j-\lambda_j|^2\le 2(n+1)q.               \tag{3}
\]
Indeed, in a unitary upper triangular Schur basis \(U\) for \(B\), let \(E'=U^*EU\). Below the diagonal, \(U^*AU\) has the entries of \(E'\). Above the diagonal it has their conjugate transposes by self-adjointness. With \(N=U\operatorname{diag}(\lambda_j)U^*\), this gives
\[
           \|A-N\|_{\rm HS}^2
            =\sum_j|E'_{jj}|^2+2\sum_{i>j}|E'_{ij}|^2\le2(n+1)q.
\]
Both \(N\) and \(A\) are normal. In their two eigenbases the Hilbert–Schmidt square is the average pairing cost with doubly stochastic weights given by the squared overlaps. Decomposing those weights as a convex combination of permutations gives (3).

Also
\[
               \sum_j|\lambda_j|^4\le \operatorname{tr}((B^*B)^2)
                        \le\sum_t F(t)^2=pq/H.                         \tag{4}
\]
In the Schur basis the squared norm of the \(j\)-th column of \(B\) is at least \(|\lambda_j|^2\). The first inequality follows by summing its square and including the other entries in the Hilbert–Schmidt square of \(B^*B\). The second follows from \(0\le B\le A\) entrywise. This also gives \(\sum_j|\lambda_j|^2\le\|B\|_{\rm HS}^2\le pq\).

## Locating the mass on each side

The maps \(z\mapsto(\pm\Re z)_+\) are 1-Lipschitz. Equation (3) and Cauchy–Schwarz show that the squared sum of either positive part changes from its value at \(A\) by at most \(2pq\sqrt{2e}\). Moreover \(\sum_j (\Im\lambda_j)^2\le2(n+1)q\). Since \(F(0)=1\), we have \(pq\ge H\to\infty\). Hence each open half-plane has squared mass \((1/2+o(1))pq\), and the squared mass outside the two cones is at most \(2(n+1)q/\sin^2\theta\). The radial lower tail costs at most \(p\delta q\). The upper tail costs at most \(H^{2/3}\sum|\lambda_j|^4\le\delta p q\). Removing all three tails proves the mass assertion in (1). Cauchy–Schwarz and (4) give the count. Within either remaining cone, \(\lambda_j^2/|\lambda_j|^2\) differs from one by at most \(2\sin\theta\). The resolvent factor \((1-z\lambda_j^2)^{-1}\) differs uniformly from one by at most \(H^{-2/3}/(1-H^{-2/3})\). This proves (2) at the Abel boundary as well.

The full analytic trace can also be kept. For real \(0\le z<1\),
\[
  1-2e\ \le\ \frac{\operatorname{tr}[B^2(I-zB^2)^{-1}]}{p q}
                \ \le\ 1+\frac{z}{(1-z)H}.                             \tag{5}
\]
For the lower bound, require both legs in the preceding loop count to avoid zero. More generally for \(j\ge1\) the relative bounds are
\[
 \big(1-2j(n+1)/p\big)_+\sum_t F(t)^j
           \le\operatorname{tr}(B^{2j})\le\sum_t F(t)^j,\qquad
              0\le\operatorname{tr}(B^{2j-1})\le1 .                    \tag{6}
\]
An even sequence of random reflections composes to a translation. The words yielding the identity admit all \(p\) starting points before the hole and lose at most \(2j(n+1)\) afterward, by the same bijection at each intermediate vertex. All other words contribute zero. An odd sequence composes to a reflection with exactly one fixed point at an odd prime. The lower bound in (5) follows at \(j=1\). Every even trace is nonnegative, and for order at least four it is also bounded by (4), since all eigenvalue moduli are at most one. This proves the upper estimate in (5) by summing the Abel series. The trace tends to one after normalization if \(z\uparrow1\) with \((1-z)H\to\infty\).

Both scales in the annulus can now be read from the spectrum of \(B\). For \(n=o(p)\), its second power trace divided by \(p\) is \(q(1+O(n/p))\), and its second power trace divided by its fourth is \(H(1+O(n/p))\). In particular an estimate \(\operatorname{tr}(B^2)\le p e^{-c n}\) would force at least \((1-O(n/p))e^{cn}\) distinct binary endpoints, by Cauchy–Schwarz. This is the required order of an absolute estimate, whereas (1) and (2) locate mass relative to the measured trace.

If \(x^n=-1\) in the prime field, the input permutation is the identity and (1)–(5) apply directly to \(K^n\). At general multipliers the reflected comparison is part of the definition of \(B\). The scale \(pq\) in these formulas still depends on the unknown binary collision probability. A uniform exponential decay rate for \(q\) would imply the desired exponential lower bound on the number of distinct endpoints.

## A family where the original punctured evolution has both sectors

Let \(b=2^j\to\infty\), \(n=3b\), and choose primes \(2^{n-1}<p<2^n\) with \(p\equiv1\pmod{6b}\). For all but a vanishing proportion of these primes, every multiplier of exact order \(6b\) satisfies
\[
 q=(5/32)^b(1+o(1)),\qquad
 H=(5/4)^{b+o(b)},\qquad n=\lceil\log_2p\rceil .                      \tag{7}
\]
Here \(x^n=-1\), so the matrix in (1) and (2) is the original \(K^n\). In particular both angular sectors carry asymptotically half the squared eigenvalue mass, and each contains at least \((25/16)^{b+o(b)}\) eigenvalues. This family has multiplicative order exactly twice the width and a positive limiting collision exponent.

To verify (7), let \(\alpha\) be a complex primitive \(6b\)-th root and \(\theta=\alpha^b\). Its polynomial is \(\Phi_{6b}(T)=T^{2b}-T^b+1\), since its roots are precisely the \(2b=\varphi(6b)\) primitive roots. The powers \(1,\ldots,\alpha^{b-1}\) are independent over \(\mathbb Q(\theta)\), by the field degrees. The \(3b\) binary sites therefore split into \(b\) independent copies of the three sites \(1,\theta,\theta^2\). A one-copy endpoint for bits \(a,d,c\) has coordinate pair \((a-c,d+c)\) since \(\theta^2=\theta-1\). Seven values occur, one with multiplicity two. Their meeting probability is \(10/64=5/32\). For two independent differences the meeting probability is \(346/4096=173/2048\). For example the ordered differences between the eight words have multiplicity ten at zero, six displacements of multiplicity six, six of multiplicity two and six of multiplicity one. Squaring these multiplicities gives \(346\).

For either meeting event let \(W(T)\) be its random two- or four-word difference. Whenever \(W(\alpha)\ne0\), its nonzero integer norm has logarithmic absolute value at most \(2b\ln(2n)\), by the bound at all conjugates. Only \(O(\ln n)\) primes of the stated dyadic interval divide it. A reduction at any primitive root where this tape gives an additional meeting must divide the norm. On summing the excess probabilities over primes, with the maximum over primitive roots taken separately at each prime, the total is \(O(\ln n)\) for either experiment. The number of primes in the progression is \(\gg 2^n/n^2\) by Siegel–Walfisz. Thus outside a vanishing proportion, both excess probabilities are \(O(n^4 2^{-n})\), by Markov's inequality. [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chapter-11.html)

The ordinary finite meeting probability is therefore its arithmetic value \((5/32)^b\) up to relative \(o(1)\). The probability for two differences lies between \(1/p\) and \((173/2048)^b+O(n^4 2^{-n})=p^{-1+o(1)}\). The lower bound is Cauchy–Schwarz on the prime field. Since \(H\) is the ratio of the first probability to the second, this proves (7).
