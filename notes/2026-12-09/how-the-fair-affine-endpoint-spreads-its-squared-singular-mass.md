# How the fair affine endpoint spreads its squared singular mass

Fix \(C_0,\kappa>0\). Let \(p\) be an odd prime, \(1\le n\le C_0\ln p\), and let \(x\in\mathbb F_p^\times\) have order at least \(\kappa n\). Write \(\mu\) for the law of \(\sum_{i<n}B_i x^i\) with independent fair bits, \(q=\sum_y\mu(y)^2\) and \(v=n^{-1}\ln(1/q)\). Write \(\widetilde\mu(y)=\mu(-y)\) and \(c_*\mu\) for the image under multiplication by \(c\ne0\). For sufficiently small \(v\), at every such prime,
\[
   \sup_{c\ne0}\frac{\|\mu*c_*\mu\|_2^2}{q}
        =\frac{\|\mu*\widetilde\mu\|_2^2}{q}
        \le \frac1{G(v)},\qquad
   G(v)=\exp\!\left(c_1
        \left[\frac{\ln(1/v)}{\ln\ln(1/v)}\right]^{1/36}\right).      \tag{1}
\]
Here \(c_1>0\) is absolute and the threshold for \(v\) may depend on \(C_0,\kappa\). In particular, if \(q_j\) is the meeting probability of two ordinary affine walkers from zero at time \(j\), then \(q_{2n}\le q_n/G(v)\), by taking the dilation \(x^n\). The estimate uses the probabilities of the actual endpoints, with no restriction on the ratio of their distinct support size to \(1/q\). The companion uncertainty bound applies to every test function on the support. [All-test-function uncertainty and return comparison](fourier-uncertainty-and-the-punctured-walk-at-the-binary-width.md)

## Concentration of the fair law on a progression

Let \(T\) average the \(2n\) translations by \(\pm x^i\) on the full prime field. In the ordinary unnormalized Fourier convention put
\[
   F(\xi)=|\widehat\mu(\xi)|^2
          =\prod_{i<n}\cos^2(\pi \xi x^i/p),\qquad
   \ell(\xi)=\frac1n\sum_{i<n}(1-\cos(2\pi \xi x^i/p)).
\]
Then \(p^{-1}\sum_\xi F(\xi)=q\). Under the probability \(F(\xi)/(pq)\), the mean of \(-\ln F\) is at most \(\ln(1/q)\), by nonnegativity of relative entropy against the uniform frequency. Since \(n\ell(\xi)\le-2\ln F(\xi)\) and \(0\le\ell\le2\), Plancherel gives
\[
           \|(I-T)\mu\|_2^2\le 4vq.                                   \tag{2}
\]
For a progression \(P\) of rank \(r\ge1\), parameter volume \(V\), and any translate, the all-prime visit bound gives
\(\|1_P T\|^2\le C_{C_0,\kappa}C_r\ln(2V)/n\), with \(C_r\le\exp(Cr^6\ln(2r))\). Indeed each translated \(P\) receives at most this fraction of the steps of either sign. With \(t=\operatorname{ord}_p(x)<n\), split the word into at most \(\lceil n/t\rceil\le 1+1/\kappa\) pieces of length at most \(t\) to apply the visit theorem. Schur's test on \(1_P T^2 1_P\) gives the operator bound because the same one-step bound holds for \(T^2 1_P\). Combining it with (2) yields
\[
      \frac{1}{q}\sum_{y\in P}\mu(y)^2
          \le C_{C_0,\kappa}\left(v+C_r\frac{\ln(2V)}n\right).         \tag{3}
\]
A singleton can be written as a progression of volume one and rank one. [Visit bound and Schur estimate](a-logarithmic-visit-bound-for-power-steps-in-every-fixed-rank-progression.md)

## Extracting a subset from a large weighted energy

Put \(K=q/\|\mu*\widetilde\mu\|_2^2\ge1\) and \(U=\ln(2K)\). For
\[
       S=\{y:q/(16K)\le\mu(y)\le 8\sqrt K\,q\},\qquad
       \mu_S=\mu\,1_S ,
\]
the low part discarded has squared two-norm at most \(q/(16K)\), and the high part has one-norm at most \(1/(8\sqrt K)\). Expand the difference of the two autocorrelations as
\((\mu-\mu_S)*\widetilde\mu+\mu_S*(\widetilde\mu-\widetilde\mu_S)\). Young's inequality bounds its two-norm by \(2(1/4+1/8)\sqrt{q/K}\). Hence \(\|\mu_S*\widetilde\mu_S\|_2\ge\sqrt{q/K}/4\). If \(E(S)\) counts ordered additive quadruples, then
\[
 E(S)\ge\frac{q}{16K(8\sqrt K\,q)^4},\qquad
       \frac1{C K q}\le |S|\le\frac{16K}{q}.
\]
The lower cardinality follows from \(E(S)\le |S|^3\). In particular \(E(S)/|S|^3\ge\exp(-C U)\).

Polynomial Balog–Szemerédi–Gowers supplies a nonempty \(S'\subset S\) with \(|S'|\ge e^{-CU}/q\) and \(|S'+S'|\le e^{CU}|S'|\). By Sanders' theorem, \(2S'-2S'\) contains a proper symmetric coset progression \(M\) of rank \(\le CU^6\) and size at least \(\exp(-CU^6\ln(2+U))|S'|\). Plünnecke–Ruzsa gives \(|M|\le e^{CU}|S'|\) and \(|S'+M|\le e^{CU}|S'|\). Averaging over the latter sumset locates a translate \(P=z+M\) with \(|P\cap S'|\ge |S'||M|/|S'+M|\). Every point counted belongs to \(S\), so its squared mass is at least \((q/(16K))^2\). Consequently
\[
             \frac1q\sum_{y\in P}\mu(y)^2
                        \ge \exp(-C U^6\ln(2+U)).                       \tag{4}
\]
[Balog–Szemerédi–Gowers theorem](https://ocw.mit.edu/courses/18-225-graph-theory-and-additive-combinatorics-fall-2023/resources/lecture-25-structure-of-set-addition-v-additive-energy-and-balog-szemeredi-gowers-theorem/) · [Sanders, Theorem 1.1](https://arxiv.org/pdf/1011.0107#page=1)

Set \(J=\ln(1/v)\). Suppose \(U\le c_2(J/\ln J)^{1/36}\) for a sufficiently small absolute \(c_2>0\). Since \(q\le1/2\) for \(n\ge1\), we have \(1/n=O(v)\). The bound \(\ln |M|\le nv+CU=o(\ln p)\) forces the subgroup in \(M\) to be trivial. Its parameter volume is therefore \(|M|\). Formula (3) bounds the left side of (4) by \(O_{C_0,\kappa}(v+(v+U/n)\exp(CU^{36}\ln(2+U)))\). For the chosen \(c_2\) this is at most \(e^{-J/2}\) for sufficiently large \(J\). The lower bound (4) is \(e^{-o(J)}\), a contradiction. This proves \(K\ge G(v)\) after adjusting \(c_1\). Finally \(p^{-1}\sum_\xi F(\xi)F(c\xi)\le p^{-1}\sum_\xi F(\xi)^2\) by Cauchy–Schwarz, with equality at \(c=1,-1\), proving (1).

## An annulus and an Abel sum for the punctured walk

Let \(P_0\) denote the full affine transition \(y\mapsto xy+B\) with a fresh fair bit. Let \(J_0\) project off the vertex zero, and let \(L=J_0P_0J_0\) be the punctured transition, with a zero row and column at the deleted vertex. The squared singular values of \(P_0^n\) are exactly the \(F(\xi)\), since \(P_0^n\) first dilates then convolves with \(\mu\). Their sum is \(pq\), and (1) says that their squared sum is at most \(pq/G(v)\). For each \(0<\delta<1\), Cauchy–Schwarz on the terms \(F\ge\delta q\) gives
\[
   \#\{j:\sigma_j(L^n)\ge\sqrt{\delta q}\}
           \ge (1-\delta)^2 p q G(v)-(n+1).                           \tag{5}
\]
Indeed \(F<\delta q\) accounts for at most \(\delta p q\) mass. Inserting \(J_0\) into the \(n+1\) vertex slots gives \(\operatorname{rank}(P_0^n-L^n)\le n+1\). Singular-value interlacing costs at most this many at any one threshold. The all-test-function count in the companion is of order \(pG(h)^{1/3}/|S_n|\), where \(h=n^{-1}\ln|S_n|\). Here the test is the fair endpoint itself, \(1/q\le |S_n|\), and the energy estimate uses \(v\le h\) at the measured width.

For \(0<\delta<1/2\) the terms \(\delta q\le F\le 1/(\delta G(v))\) carry at least \((1-2\delta)pq\) of the ordinary squared singular mass. The lower tail costs at most \(\delta p q\). The upper tail costs at most \(\delta G(v)\sum F^2\le\delta p q\). The punctured count and mass on this same annulus therefore satisfy
\[
\begin{split}
 \#\{j:\delta q\le\sigma_j(L^n)^2\le1/(\delta G(v))\}
    &\ge (1-2\delta)^2 p q G(v)-2(n+1),\\
 \sum_{\delta q\le\sigma_j(L^n)^2\le1/(\delta G(v))}\sigma_j(L^n)^2
    &\ge(1-2\delta)pq-\frac{2(n+1)}{\delta G(v)}.                     \tag{6}
\end{split}
\]
For the mass comparison the function \(s\,1_{[a,b]}(s)\) has total variation at most \(2b\). Equivalently, integrate the singular counting function through the interval and use its two endpoint values. Interlacing bounds the error by \(2b(n+1)\), including atoms at the endpoints. Along any sequence \(v\to0\), \(pq=p^{1-o(1)}\) and \(n=O(\ln p)\). Taking \(\delta=G(v)^{-1/3}\) for sufficiently small \(v\) shows that squared singular values at most \(G(v)^{-2/3}\to0\) and at least \(qG(v)^{-1/3}>0\) together carry \((1-o(1))pq\) mass.

Finally write \(R=(L^n)^*L^n\). For \(0\le z<1\),
\[
  q-\frac{n+1}{p}\ \le\
   \frac1p\operatorname{tr}\big[R(I-zR)^{-1}\big]
       \ \le\ q+\frac{z}{1-z}\frac{q}{G(v)} .                         \tag{7}
\]
The unpunctured trace at \(z=0\) is \(pq\), and its decrease is at most \(n+1\) by interlacing and the unit singular norm bound. All entries of \(L^n\) are nonnegative and dominated by those of \(P_0^n\). Each trace \(\operatorname{tr}R^j\) is consequently at most \(\sum_\xi F(\xi)^j\), which for \(j\ge2\) is at most \(pq/G(v)\). Summing the convergent Abel series proves (7). In particular it is asymptotic to \(q\) after trace normalization whenever \((1-z)G(v)\to\infty\). The statistic concerns squared singular values of the actual punctured evolution.

The same two moments give a resolvent sum in which every summand goes to zero. For \(s>0\) put \(e_p=(n+1)/(pq)\). Then
\[
\begin{split}
 1-e_p-\frac{s}{G(v)}
 &\le\frac{\operatorname{tr}[R(I+sR)^{-1}]}{pq}\le1,\\
 1-e_p-\frac{s}{2G(v)}
 &\le\frac{\ln\det(I+sR)}{s\,pq}\le1 .                               \tag{8}
\end{split}
\]
For each eigenvalue \(w\ge0\) of \(R\), \(w-sw^2\le w/(1+sw)\le w\) and \(w-sw^2/2\le\ln(1+sw)/s\le w\). Apply \(\operatorname{tr}R\ge pq-(n+1)\) and \(\operatorname{tr}R^2\le pq/G(v)\). Taking \(s\to\infty\) with \(s=o(G(v))\) along a slow sequence makes both normalized sums tend to one. The individual resolvent terms are at most \(1/s\), and the individual log-determinant terms are at most \(\ln(1+s)/s\), since \(w\le1\).

## Arbitrary width and multiplicative order

For any \(n\ge1\) and any \(x\in\mathbb F_p^\times\), put \(m=\min(n,\operatorname{ord}_p(x),\ln p)\) and \(w=\ln(1/q)/m\). For sufficiently small \(w\), the fair and punctured conclusions (1), (5)–(8) hold with \(G(w)\) and the original \(n\)-step law and rank error \(n+1\). All constants in this formulation are absolute. To see this, split the \(n\) indices into blocks of length \(l=\min(n,\operatorname{ord}_p(x))\) and at most one shorter block. The visit bound gives a fraction at most \(2 C_r(1/l+1/\ln p)\ln(2V)\le 4C_r\ln(2V)/m\) in any translated progression, with no dependence on the number of full periods. The Dirichlet error (2) still costs \(4vq\le4wq\). In (3) replace \(v\) by \(w\) and divide the volume term by \(m\). The extracted progression obeys \(\ln |M|\le mw+CU\) and \(1/m=O(w)\). These are exactly the volume and rank estimates used above, since \(m\le\ln p\).

The puncture error remains negligible along every sequence \(w\to0\), even when \(n/\ln p\) is unbounded. Hölder over the \(n\) digit factors, each a permutation of the same prime grid, gives
\[
 q\le\frac1p\sum_{\xi\in\mathbb F_p}|\cos(\pi\xi/p)|^{2n}
   \le\frac1p+\frac2p\sum_{j\ge1}e^{-4n j^2/p^2}
   \le\frac1p+\frac{C}{\sqrt n}.
\]
The last sum is bounded by the integral on \([0,\infty)\) at every \(n\). Since \(\ln(1/q)=o(\ln p)\), it follows that \(q=p^{-o(1)}\) and eventually \(n\le(2C/q)^2=p^{o(1)}\). Hence \((n+1)/(pq)\to0\) in this larger range as well.
