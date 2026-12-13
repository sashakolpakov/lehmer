# What one slow doubling determines about all binary collisions

Let \(p\) be prime and \(x\in\mathbb F_p^\times\) have order \(t\). Let \(Y_j\) count the distinct subset sums of \(1,x,\ldots,x^{j-1}\). At a supplied width \(b\) measure the gain \(v=\ln(Y_{2b}/Y_b)\) and the deficit \(D=\ln(p/Y_b)\).

There are absolute positive constants \(c,C\) with the following property. Suppose \(b\) is sufficiently large, \(Y_b<p\), and
\[
                  v\le cb,\qquad D\ge C v\ln(2+v).                    \tag{1}
\]
Form the monic integer gcd \(G\) of all nonzero binary word differences of width \(2b\) vanishing at \(x\), after stripping initial powers of the variable. This collection is nonempty. Then \(G\) has unit constant term and
\[
 G(x)=0\bmod p,\qquad \deg G\le v/\ln(3/2),\qquad
 I(\ln M(G))\le 4v/b .                                                 \tag{2}
\]
Here \(M\) is multiplicative Mahler measure, \(I(0)=0\), and \(I(h)=h+O(h^2)\) near zero. At every irreducible factor of \(G\) vanishing at \(x\bmod p\), the whole partition into equal binary sums through width \(2b\) agrees with the partition in the prime field. The degree and measure bounds apply to the entire gcd, including multiplicities.

Consequently, with \(f(b)=(\ln\ln b/\ln b)^3\), at every prime, order and sufficiently large width,
\[
 \boxed{\displaystyle
 \ln(Y_{2b}/Y_b)\gg
 \min\big\{D/\ln(2+D),\ \varphi(t),\ bf(b)\big\}.}                    \tag{3}
\]
In particular \(v\gg_{B,\epsilon}bf(b)\) when \(b\le B\ln p\), \(Y_b\le p^{1-\epsilon}\), and \(t>\sqrt p\). For the deficit term, split at \(b=\sqrt{\ln p}\). The earlier estimate already covers \(b\asymp\ln p\) and gives a stronger deficit term there. Equation (1) recovers the gcd from the gain at one supplied width. Equation (3) also covers shorter widths and small orders. [Earlier logarithmic-width gain, equation (6)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md#doubling-the-width-of-the-actual-support)

## Chaining consecutive blocks

Put \(A=S_b(x)\), the set of binary sums, \(a=|A|\), \(y=x^b\), and \(K=e^v\). The following argument works in any additive abelian group with an automorphism \(y\) and an \(A\) symmetric up to translation. Write \(L_m=A+yA+\cdots+y^{m-1}A\). Plünnecke–Ruzsa with base \(yA\) gives \(|2A-A|\le K^3a\). By symmetry and Ruzsa's triangle inequality,
\[
          |A-A+yA|\le |2A-A|\,|A+yA|/a\le K^4a.
\]
The same triangle inequality gives \(|X+U+V|\le |X+U|\,|V+U-U|/|U|\). Apply it with \(X=L_{m-1}\), \(U=y^{m-1}A\), \(V=y^m A\), starting at \(m=2\). This gives
\[
                   |L_m|\le aK^{1+4(m-2)}\quad(m\ge2).               \tag{4}
\]
For \(B=L_4=S_{4b}(x)\) we also need its ordinary doubling. We have \(|2A|\le K^2a\), and the triangle inequality through \(A\) gives \(|2(A+yA)|\le |A-A+yA|^2/a\le K^8a\). Apply (4) with initial set \(2A\) and mixed doubling at most \(K^8\). Thus \(|B|\le aK^9\) and \(|2B|\le aK^{74}\). [Related estimate for arbitrary dilates, Conlon and Lim, Lemma 3.2](https://www.its.caltech.edu/~dconlon/dilates-Zp.pdf)

## An integer recurrence from a fixed digit alphabet

If \(a>p/2\), then \(v=D\) by full coverage, impossible under (1) for large \(C\). Otherwise Cauchy–Davenport gives \(v\ge\ln(3/2)\), since \(a\ge2\). The ordinary multiples of the binary box image \(B\) satisfy \(|hB|\le h^R |B|\) at every positive integer \(h\), where \(1\le R\ll v\). Indeed one can take \(R=\max(1,\lceil7\log_2(|2B|/|B|)\rceil)\). [Polynomial growth for binary box images](../../solved-conjectures/research/lehmer-mahler-measure/polynomial-growth-and-rectification-of-binary-subset-sums.md)

Fix \(s=64\) and put \(U=sB\). Choose \(L=\lceil C_0 R\ln(2+R)\rceil\) with \(C_0\) large enough that \(R\ln(2sL^2)\le L/200\). By enlarging \(C\), (1) gives \(|(sL^2)B|\le p/2\). Some \(1\le j\le L\) satisfies \(|(j+1)U|\le1.01|jU|\), since \(|(L+1)U|/|U|\le((L+1)s)^R\). Put \(E=jU\) and let \(\mu\) be uniform on \(E\). We have \(|LE|\le p/2\) and \(|LE|/|E|\le(sL^2)^R\). The \(L\)-fold convolution of \(\mu\) is supported on \(LE\). Parseval and Cauchy–Schwarz, followed by \(\sum_\xi|\widehat\mu(\xi)|^2=p/|E|\), give some nonzero \(\xi\) with
\[
       |\widehat\mu(\xi)|^{2L-2}\ge |E|/(2|LE|),\qquad
       |\widehat\mu(\xi)|>1/2 .
\]
For \(u\in U\), the translates \(E,E+u\) lie in \((j+1)U\). Their symmetric difference has size at most \(0.02|E|\). Subtracting their character sums gives \(|e^{2\pi i\xi u/p}-1|\le0.04\), so the centered lift of \(\xi u\) has magnitude at most \(p/100\).

Let \(z_i\) be the centered lift of \(\xi x^i\) for \(0\le i<4b\). Build any word with digits through \(s\) one power at a time. Its partial sums belong to \(U\), and each lifted addition is ordinary integer addition because the representative and the increment both have magnitude at most \(p/100\). Selecting all positive \(z_i\) with digit \(s\), and then all negative ones, gives
\[
                            s\sum_{i<4b}|z_i|\le p/50.                 \tag{5}
\]
Set \(k=\lceil b/3\rceil\). The \(65^k\) words on the first \(k\) positions have their endpoints in \(sB\), whose size is at most \(s^R e^{9v}2^b\). Since \(\ln(65)/3>\ln2\), decreasing \(c\) in (1) forces a nonzero relation \(Q\) of degree \(<k\) with coefficients bounded by 64. Strip its initial powers. For large \(b\) in this case \(p>64\), since \(Y_b\ge\min(p,b+1)\), so \(Q\) has positive degree. Every shifted scalar product of \(Q\) against \(z\) inside the window vanishes over the integers by (5) and divisibility by \(p\).

Extend \(z\) bilaterally over \(\mathbb Q\) by \(Q\), using its nonzero endpoints. Its primitive minimal recurrence \(J\) has degree between \(1\) and \(k-1\). Reduction of its first scalar product gives \(\xi J(x)=0\bmod p\). For every signed return \(W\) of width \(2b\), its shifted scalar products against \(z\) vanish inside the window by (5). The bilateral sequence of these scalar products satisfies \(J\) and has at least \(\deg J\) consecutive zeros, so vanishes everywhere. Therefore \(J\mid W\) over \(\mathbb Q\), also after trimming since \(J(0)\ne0\). There is at least one return, since injectivity at \(2b\) would imply \(v=b\ln2\). Every trimmed difference has extreme coefficients of magnitude one. Gauss's lemma now gives \(J\mid G\) over \(\mathbb Z\) and \(G(x)=0\bmod p\). For any marked irreducible factor \(P\mid G\), a binary word difference vanishing at \(x\) is divisible by \(P\), and divisibility by \(P\) implies vanishing at \(x\) by reduction. This proves the full partition statement. [Related recurrence argument for ordinary doubling](../../solved-conjectures/research/lehmer-mahler-measure/an-all-prime-inverse-for-binary-power-supports-with-growing-doubling.md)

## Degree, measure and order

In \(\mathbb Q[T]/G\), multiplication by \(T^b\) is an additive automorphism. The word counts at \(b,2b\) equal their measured counts in the prime field. The rational span of the second block has dimension \(r=\min(b,\deg G)\). Split its binary support as \(V+C_r\), reserving an independent binary cube \(C_r\) of dimension \(r\). The remaining support \(V\) has size at least \(a/2^r\). Writing \(A'\) for the first block in this quotient, the discrete Brunn–Minkowski inequality with this cube gives
\[
     |A'+V+C_r|^{1/r}\ge |A'|^{1/r}+|V|^{1/r}\ge(3/2)a^{1/r}.
\]
It applies across all lattice cosets, including when the cube spans a proper subspace. Thus \(v\ge r\ln(3/2)\). Since \(c<\ln(3/2)\), \(r=\deg G<b\). [Cube inequality, equation (4)](../../solved-conjectures/research/lehmer-mahler-measure/bounded-binary-doubling-recovers-every-native-quinary-relation.md#the-degree-cost-of-doubling)

In this quotient (4) holds for arbitrarily many blocks. Conversely, the finite-width binary atom bound for any monic integer polynomial with unit constant term gives at least \(\exp(mb I(\ln M(G)))\) endpoints at width \(mb\). Divide the logarithms by \(m\) and let \(m\to\infty\) to obtain (2). The atom bound applies also when \(G\) has repeated factors. [Atom bound and formula for \(I\)](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

If a marked factor is cyclotomic of index \(u\), reduction gives \(t\mid u\), whence \(\deg G\ge\varphi(u)\ge\varphi(t)\). Otherwise a marked nontorsion factor of degree \(<2b\) has logarithmic measure \(\gg f(b)\) by Dobrowolski, including bounded degrees by finiteness. Monotonicity and the expansion of \(I\) at zero give \(v\gg bf(b)\). When (1) fails, either \(v>cb\) or \(D<Cv\ln(2+v)\). In the latter case use \(v\le D\). Saturation gives \(D=v=0\). This proves (3). [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

## A count in a non-Perron annulus from the observed gain

On a dyad \(X<p\le2X\) put \(Q=\ln X\) and choose a cap \(V=V(X)=o(Q/\ln(2Q))\), with \(V\ge1\). Outside \(O(X/Q^3)\) primes the following holds simultaneously. Consider the marks satisfying (1), \(v\le V\) and \(\varphi(t)>v/\ln(3/2)\). Let \(r\to0\) with \(v/b=o(r)\). For the eigenvalues of the difference walk punctured at zero, counted with algebraic multiplicity and with the Perron root removed,
\[
 \#\{\lambda:r\le |1-\lambda|<2r\}
                 \ \ge\ \left(\frac{1}{4\pi}-o(1)\right)\frac{Qrb}{v}.
                                                                         \tag{4a}
\]
Thus the finite-group gain is itself a sufficient input for a lower annular count. The annulus is centered at one in the physical eigenvalue plane.

Here are the catalogue details needed to apply the earlier disk-count theorem. Write \(D_0=\lceil V/\ln(3/2)\rceil\). Its proof works for all monic nontorsion irreducible unit polynomials of degree at most \(D_0\) and sufficiently small fixed logarithmic measure. The signed-host condition in the dyadic sieve was used to count the family. For the larger catalogue, a degree-\(d\) unit of logarithmic measure \(H\le(\ln2)/2\) has at most \((Cj)^d e^{Hj}\) binary endpoints at width \(j\). Indeed cover each real or complex conjugate coordinate by cells of diameter less than one. A box contains at most one endpoint by the integer norm of a nonzero difference. The expanding radii of the coordinate boxes contribute \(e^{Hj}\), with a complex coordinate counted twice. At \(j=\lceil C_1 d\ln(2+d)\rceil\) the upper bound is \(<2^j\) for large absolute \(C_1\). The unit polynomial therefore divides a signed polynomial of degree \(O(d\ln(2+d))\). Counting these signed polynomials and their factors gives \(\exp(O(D_0\ln(2+D_0)))\) candidates. The existing sieve pays \(C_3(D_0+1)\ln(2Q)\) in the logarithm of its exceptional-triple estimate, with an arbitrarily large absolute \(C_3\). This absorbs the enlarged catalogue. The per-polynomial estimates use its actual degree and measure, so their error parameter remains \((D_0+1)\ln(2Q)/Q=o(1)\). [Dyadic sieve and disk count, equation (1)](how-the-near-one-resonance-count-recovers-the-marked-mahler-measure.md#one-exceptional-set-for-the-physical-observation-scales)

By (2) there is a marked factor \(P\) of degree at most \(D_0\). The totient condition excludes a cyclotomic factor and \(0<H=\ln M(P)\le(4+o(1))v/b=o(r)\) by (2) and the expansion of \(I\). The disk-count formula at radii \(r\) and \(2r\) gives respectively \((1+o(1))Qr/(\pi H)\) and \((2+o(1))Qr/(\pi H)\). Subtraction gives (4a). This lower bound does not give the uniform upper bound of order \(Qr\) that would force a positive logarithmic growth rate in this test.

There is also a positive regularized sum whose two radii are determined entirely by the observed subset counts. Put \(a_0=v/b\to0\), \(R_-=a_0^{3/4}\), \(R_+=a_0^{1/4}\), and \(s_\lambda=|1-\lambda|\). Under the same degree cap, deficit and order hypotheses,
\[
 \mathcal A=
 \frac{a_0}{Q\ln(R_+/R_-)}
 \sum_{\substack{\lambda\ne\rho\\R_-\le s_\lambda<R_+}}
        \frac{e^{-s_\lambda/R_+}}{s_\lambda}
     =(1+o(1))\frac{a_0}{\pi H}
     \ \ge\ \frac1{4\pi}-o(1).                                        \tag{4b}
\]
Each normalized summand is at most \(a_0^{1/4}/[Q\ln(R_+/R_-)]\to0\). The number of dyadic annuli between the two radii tends to infinity. The disk formula gives \(N(s)=(1+o(1))Qs/(\pi H)\) uniformly on this interval, since \(H/R_-\to0\), \(R_+\to0\), and the sieve error parameter tends to zero. Partial summation against the decreasing weight \(e^{-s/R_+}/s\) has endpoint cost \(O(Q/H)\). After division by \(Q/(\pi H)\), the main integral is \(\int_{R_-}^{R_+}e^{-s/R_+}\,ds/s=\ln(R_+/R_-)+O(1)\), with relative error \(o(1)\) from the disk estimate. This proves (4b).

Failure of Lehmer would supply such a sequence even at orders \(>\sqrt p\), with an exact limiting constant. Take nontorsion units with \(H_i\to0\). At each fixed unit, subadditivity gives a limit \(s_i=\lim_j \ln Y_j(\alpha_i)/j\). The atom bound and endpoint box estimate give \(I(H_i)\le s_i\le H_i\), so \(s_i=H_i+O(H_i^2)\). Subtracting the two convergent rates gives \(\lim_{b\to\infty}\ln(Y_{2b}(\alpha_i)/Y_b(\alpha_i))/b=s_i\). Choose \(b_i\to\infty\) so that the latter normalized gain differs from \(s_i\) by at most \(H_i^2\). Every reduction outside finitely many primes preserves its binary partition through \(2b_i\), by the nonzero norms of the finitely many unequal differences. On a positive proportion of arbitrarily large primes the unit has a reduction of order \(>\sqrt p\). Take a dyad sufficiently far out at each fixed \(i\) to meet (1), the degree cap with \(V=\sqrt Q\), and the common good-prime set. The primes may also be chosen in any prescribed set of natural density one. The observed \(a_0\) now satisfies \(a_0/H_i\to1\), and the unit's own polynomial is a marked factor of the gcd. Consequently, along this sequence,
\[
 r=\sqrt{v/b}\to0,\qquad
 \frac{r}{\ln p}\#\{\lambda\ne\rho:r\le|1-\lambda|<2r\}\longrightarrow\frac1\pi,
 \qquad \mathcal A\longrightarrow\frac1\pi.                            \tag{4c}
\]
In particular a uniform count \(o((\ln p)/r)\) at that observed radius under these tests on one density-one set would imply Lehmer. A fixed-radius formulation also suffices. Choose a sufficiently small fixed \(\delta>0\). The disk estimates at \(\delta,2\delta\) have relative errors \(O(\sqrt{\delta\ln(2/\delta)})+o(1)\) as \(H_i\to0\), giving a count \(\gg\delta Q/H_i\) in this one fixed annulus. A uniform \(O_\delta(\ln p)\) bound for it would likewise rule out the sequence. Both upper bounds remain open. [Square-root order sieve for fixed algebraic units](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#a-positive-proportion-at-orders-above-the-square-root)

For this affine walk the existing bulk-circle estimate gives \(p^{o(1)}\) outliers at orders above \(\sqrt p\); it allows a count growing faster than \(\ln p\). Dyatlov and Jin's fractal Weyl bound counts resonances of open quantum baker maps using the uncertainty principle for their arithmetic Cantor trapped sets. Applying such an argument here would require an estimate for the actual segments of multiplicative frequencies in the prime field. [Affine bulk and outlier count](../../solved-conjectures/research/lehmer-mahler-measure/the-angular-resonance-count-for-a-single-deleted-affine-state.md) · [Dyatlov and Jin](https://arxiv.org/abs/1608.02238)

## The cost of using one character

For general binary box images, the \(R\ln(2+R)\) in the character argument is necessary in order of magnitude. Fix \(0<\eta<1\), take a prime \(p\) with \(\ln p=(1-\eta)r\ln r+O(1)\), and choose \(r\) independent uniform residues \(g_i\). Let \(A\) be their set of subset sums. With probability \(1-o(1)\) all words on \(0,1,2\) are distinct, since the chance of a nonzero difference is at most \(5^r/p\). Then \(|A|=2^r\) and \(\ln(|2A|/|A|)=r\ln(3/2)\).

If any nonzero character sent all of \(A\) to centered representatives in \([-p/100,p/100]\), the partial-sum argument above would give \(\sum_i|\xi g_i|_p\le p/50\). At a prescribed \(\xi\ne0\) the vector is uniform. Counting signs and nonnegative absolute values bounds this probability by \(2^r\binom{\lfloor p/50\rfloor+r}{r}/p^r\le(C_1/r)^r\). Even after summing over \(p-1\) characters it tends to zero. Thus the deficit can have size \((1-\eta+o(1))r\ln r\) while every character fails. Removing the logarithmic loss by this method would require using the geometric progression of the generators at the character-selection step.

## A positive Abel sum for the recovered quotient

Use the same independent fair bits in the two walks \(Z\mapsto xZ+B-B'\) on \(\mathbb F_p\) and \(Z\mapsto TZ+B-B'\) on \(\mathbb Z[T]/G\). Start both at zero. Denote their first positive return times by \(\tau_p,\tau_G\), allowing infinity. Reduction is a map of paths, so \(\tau_p\le\tau_G\). Through time \(2b\) the collision partitions agree, hence \(\Pr(\tau_p\le j<\tau_G)=0\) for all \(j\le2b\). For \(0<r<1\) the difference of the first-return generating functions is exactly
\[
 \mathbb E[r^{\tau_p}]-\mathbb E[r^{\tau_G}]
       =(1-r)\sum_{j>2b}r^j\,\Pr(\tau_p\le j<\tau_G).                 \tag{6}
\]
Use \(r^\infty=0\). Every term is nonnegative and tends to zero as \(r\uparrow1\). The sum tends to the escape probability in the integral quotient. Indeed the finite walk is irreducible since after a full period it can add either zero or one, and so returns almost surely.

Suppose \(G\) has a nontorsion factor, put \(d=\deg G\), \(h=\ln M(G)\), and let \(u_j\) be the probability that the integral walk is at zero at time \(j\). Its first \(d\) powers are independent. Thus \(u_j=2^{-j}\) for \(j\le d\), while \(u_j\le\min(2^{-d},e^{-jI(h)})\) thereafter by convolution and the atom bound. The diagonal also gives \(u_j\ge2^{-j}\). Splitting the tail at \(d\ln2/I(h)\) and applying renewal gives
\[
 \sum_{j\ge0}u_j=2+O\big((d+1)2^{-d}/I(h)\big),\qquad
 \Pr(\tau_G=\infty)=\Big(\sum_{j\ge0}u_j\Big)^{-1}.                    \tag{7}
\]
Dobrowolski on one nontorsion factor gives \(1/I(h)\ll(\ln(3+d))^3\). Thus this escape mass tends to \(1/2\) uniformly as \(d\to\infty\).

Its time scale in the observed prime has a quantitative description at every order. The shortest nonzero signed return has width at least \(d+1\) by (2). The total-variation estimate compares the finite first-return law to a geometric law after its first step. On the integral side, \(\Pr(\tau_G=1)=1/2\) and (7) bounds the entire remaining finite mass. Subtract their cumulative distributions, using the coupling, to obtain uniformly for all \(j\ge1\),
\[
 \Pr(\tau_p\le j<\tau_G)=
 \frac{1-(1-1/p)(1-1/(2p))^{j-1}}{2}
       +O\big((1+d)^4 2^{-d}\big).                                    \tag{8}
\]
In particular at \(r=e^{-\sigma/p}\) and fixed \(\sigma>0\), the Abel sum in (6) equals \(1/[2(1+2\sigma)]+O_\sigma((1+d)^4 2^{-d}+1/p)\). This follows either by summing (8) or by subtracting the two first-return transforms. The nonzero limiting sum is carried by times of order \(p\). At every physical time through \(2b\) the difference is exactly zero. [All-order estimate, equation (7)](the-first-return-law-at-every-diverging-multiplicative-order.md) · [Earlier square-root order estimate](../../solved-conjectures/research/lehmer-mahler-measure/what-the-physical-first-return-channel-remembers-at-long-times.md)

## Two multipliers in the same group

The limitation of this scalar return measurement can also be seen unconditionally. Take primes \(t\to\infty\). For each \(t\), take a prime \(p\equiv1\bmod t\) with \(p>e^{t^2}\), and a multiplier \(x\) of order \(t\). Such primes exist by Dirichlet's theorem. At \(n=\lceil\log_2p\rceil\) one has
\[
  Y_n(2)=p,\qquad Y_n(x)\le(1+\lceil n/t\rceil)^t=p^{o(1)}.           \tag{9}
\]
Indeed the sums at 2 form the entire integer interval before reduction. For \(x\), one count per exponent class modulo \(t\) determines the sum, and \(n/t\to\infty\).

The shortest signed relation has width \(n\) at 2 and \(t\) at \(x\). At \(x\) the sum of all \(t\) powers vanishes. Every nonzero signed polynomial of degree \(<t-1\) is nonzero at a primitive complex \(t\)-th root \(\zeta\), since its minimal polynomial has degree \(t-1\). The absolute norm of its value is at most \(t^{t-1}<p\). Thus no such polynomial vanishes at \(x\). Both first-return distributions are within \(O((1+t)^4 2^{-t})\) of the same distribution in total variation. This controls even events selected separately at each prime.

Moreover both pairs of coupled walks, using the integral lifts \(2\) and \(\zeta\) respectively, have the same limiting Abel discrepancy \(1/[2(1+2\sigma)]\) at \(r=e^{-\sigma/p}\). At the integer 2, a walk that leaves on its first step never returns. At \(\zeta\), the first \(t-1\) powers are independent, so any first return after step one has width at least \(t\). For \(k\) complete periods, condition on the last power of each period. In each of the \(t-1\) independent directions, the sum of \(k\) independent digit differences has largest atom \(c_k=4^{-k}\binom{2k}{k}\). The probability of a return at any time between \(kt\) and \((k+1)t-1\) is at most \(c_k^{t-1}\) at each such time, by conditioning on the surplus digits as well. Since \(c_k\le1/2\) and \(\sum_{k\ge1}c_k^4<\infty\), the entire probability of a later first return is \(O(t2^{-t})\). Subtracting these integral transforms from the two finite transforms proves the claim.

The slow multiplier here has \(t<\sqrt{\ln p}\), below the order cutoff in Lehmer's finite-field criterion. The example isolates a limitation of using the physical first-return distribution or its macroscopic Abel mass to detect logarithmic-width growth. [All-order first-return comparison](the-first-return-law-at-every-diverging-multiplicative-order.md)

There is a quantitative separation **inside the eligible order range** as well. Fix a Salem number \(1<\lambda<2\) of degree \(d_0\), and put \(s=\ln\lambda/\ln2\). Given any \(\delta>0\), a positive proportion of primes in every sufficiently large dyad admit two generators \(x,y\) of the same subgroup of order \(>\sqrt p\) such that
\[
 Y_n(x)=p^{s+o(1)},\qquad Y_n(y)=p^{1-o(1)},\qquad
 \sum_{j\ge1}|\Pr(\tau_x=j)-\Pr(\tau_y=j)|<\delta .                   \tag{10}
\]
The prime proportion can depend on \(\delta,\lambda\). The unpunctured affine matrices are similar at the two generators. For Lehmer's degree-ten number the first exponent is approximately \(0.23423\).

To prove (10), take a large prime \(k\) for which \(\lambda\) is not a \(k\)-th power in \(\mathbb Q(\lambda)\). All sufficiently large \(k\) qualify by the unit theorem, since any such root would itself be a unit and \(\lambda\) has infinite order. Set \(\beta=\lambda^{1/k}>0\). If \(e=[\mathbb Q(\beta):\mathbb Q(\lambda)]<k\), then \(N(\beta)^k=\lambda^e\) and Bézout gives a \(k\)-th root in the base field. Thus \(\beta\) has degree \(kd_0\) and its logarithmic Mahler measure is \(\ln\lambda\). Its binary sums split into \(k\) independent coordinates in the basis \(1,\ldots,\beta^{k-1}\) over \(\mathbb Q(\lambda)\). Each coordinate is a binary sum at \(\lambda\), whose support grows at rate \(\ln\lambda\). Hence the same rate holds at \(\beta\).

Apply the archived same-subgroup construction to this fixed \(\beta\). It gives both cardinalities in (10) and uses as the second generator a reduction of a fixed power \(\beta^m\) with a conjugate of modulus \(>2\). At \(\beta\), every nonzero signed polynomial of degree \(<kd_0\) has nonzero value by the degree. At \(\beta^m\) it has nonzero value by dominance of its highest power in the expanding embedding. Excluding finitely many prime divisors of their norms therefore makes both shortest signed-relation widths exceed \(kd_0\). The total-variation bound relative to the *same* geometric reference law is \(O((1+kd_0)^4 2^{-kd_0})\) for each. Choose \(k\) first to make their sum \(<\delta\), and then let the prime grow. This estimates the entire time distribution, hence also every Abel transform at a real parameter in \((0,1)\). [Same-subgroup construction and native support rates](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#a-positive-proportion-at-orders-above-the-square-root) · [Total-variation estimate](the-first-return-law-at-every-diverging-multiplicative-order.md)

The factor \(f(b)\) in (3) tends to zero. A fixed positive lower bound for \(v/b\) in the logarithmic window at the large orders of the finite-field criterion would imply the required exponential growth. The positive Abel mass in (6) does not supply this bound. [Finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363)
