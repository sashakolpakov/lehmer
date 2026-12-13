# How the squaring loss grows on the radicals of one fixed unit

For \(n=2\lceil(\log_2p)/2\rceil\), write \(q=\ln p\), \(Y_n(z)=|\{\sum_{i<n}e_i z^i:e_i\in\{0,1\}\}|\), and \(D_n(z)=2\ln Y_n(z)-\ln Y_n(z^2)\). The same notation denotes native supports in characteristic zero. Fix a nontorsion algebraic unit \(\beta\) with \(\mathbb Q(\beta^2)=\mathbb Q(\beta)\), and let \(P,P_2\) be the respective minimal polynomials. At a positive odd integer \(r\) require \(P(T^r)\) and \(P_2(T^r)\) to be irreducible over \(\mathbb Q\). Only these full-degree radicals are counted. This includes all \(r\) coprime to a suitable fixed even integer by the binomial irreducibility criterion in the common number field. The distinction between an exponent \(r\) and the integer by which one powers a *fixed* source matters when the former tends to infinity.

## An exact formula on each prime with a small source

Fix \(0<\eta<1/4\), \(A>0\). Except at \(X^{4\eta+o(1)}\) primes in \(X<p\le2X\), simultaneously for all admissible \(r\le(\ln p)^A\) and all roots \(x\) of \(P(T^r)\) modulo \(p\) with \(Y_n(x)\le p^\eta\), the two binary partitions at \(x,x^2\) equal their respective native partitions. In particular \(r<n\). Write \(n=kr+b,\ 0\le b<r\). Then
\[
            D_n(x)=(r-b)D_k(\beta)+bD_{k+1}(\beta).                    \tag{1}
\]
There is no order screen or splitting hypothesis. The exceptional count is valid for each fixed seed, and for any prescribed finite collection by union.

Indeed, choose a root \(\gamma\) of \(P(T^r)\) with \(\gamma^r=\beta\). At any conjugate the native binary partition is the same. The \(r\) residue lanes for \(\gamma\) are linearly independent over \(\mathbb Q(\beta)\); for \(\gamma^2\) the same holds since it is a root of the second irreducible composition. Their respective lane multipliers are \(\beta,\beta^2\), with exactly the same lengths. This gives (1) natively at all widths, with \(D_0=0\). No linear independence of distinct modular lanes is assumed.

To transfer the identity, put \(M=\lfloor(2X)^\eta\rfloor+1\) and fix one of the bounded number of widths in the dyad. At \(\gamma\) choose representatives of the smaller of \(M\) and the full number of native values. Each difference of distinct representatives has nonzero integral norm at the source polynomial, of log absolute value at most \(r\deg(P)\ln(2n)+(n-1)\ln M(P)\), where \(M(P)\) denotes Mahler measure. Thus the union of exceptional dyadic primes over all pairs and \(r\) has size \(X^{2\eta+o(1)}\). Away from them a measured source of size at most \(p^\eta\) must have fewer than \(M\) native endpoints and all these survive distinctly. At every such candidate exponent with native support less than \(M\), the square has at most \(M^2\) native endpoints by the even-width binary projection inequality. Sieve all pairs of their representatives at the second composition; its log Mahler measure is \(2\ln M(P)\) and its degree is again \(r\deg P\). This costs \(X^{4\eta+o(1)}\) primes in total. The same sieve works for *every* reducing root. If \(r\ge n\), the independent lanes would have given \(2^n>p^\eta\) distinct native endpoints. [Two square projections](two-projections-of-the-same-binary-square-in-the-prime-field.md) · [Prime transfer on power lanes](the-powers-with-small-binary-support-at-the-plastic-number-threshold.md)

## Three different losses

Put \(s(z)=\lim_j j^{-1}\ln Y_j(z)\), \(\Delta=2s(\beta)-s(\beta^2)\), and let \(v\) count the conjugates of \(\beta\) on the unit circle, counting both members of a complex pair. Under the conditions of (1),
\[
 D_n(x)\asymp_{\beta}
 \begin{cases}
     n,&\Delta>0,\\
     r,&\Delta=0,\ v=0,\\
     r\ln(1+n/r),&\Delta=0,\ v>0 .
 \end{cases}                                                         \tag{2}
\]
In all cases the comparison constants are independent of \(n,p,r\).

For the needed lower bound at short lengths, take \(a=\lceil j/2\rceil,\ c=\lfloor j/2\rfloor\). In a torsion-free group the even and odd positions give \(Y_j(\beta)\ge Y_a(\beta^2)+Y_c(\beta^2)-1\), by ordering the power order additively; the two consecutive blocks at \(\beta^2\) give \(Y_j(\beta^2)\le Y_a(\beta^2)Y_c(\beta^2)\). Thus \(D_j(\beta)\ge\ln2\) for every \(j\ge1\) (for \(j=1\) there is equality). The fixed-unit loss theorem gives \(D_j\asymp_\beta j,\ 1,\ \ln(1+j)\), respectively, along even lengths. Passing to an adjacent odd length changes the defect by at most \(2\ln2\), since each support increases by a factor between 1 and 2. The short-length lower bound covers the remaining bounded lengths. Insert these comparisons in (1). In particular \(\ln(1+k)\asymp\ln(1+n/r)\) for \(r<n\). [Fixed-unit loss trichotomy and native volume proof](how-many-near-unit-conjugates-a-nearly-squared-binary-support-can-have.md#the-possible-loss-rates-for-a-fixed-unit)

If \(\beta\) is a positive Salem number with \(\beta^2<\sqrt2\), then the more precise formula is
\[
             D_n(x)=(\deg P-2)\,r\ln(n/r)+O_\beta(r).                  \tag{3}
\]
Both Salem bases have the same degree, and each has \(\ln Y_j(z)=j\ln z+(\deg P-2)\ln(1+j)+O_\beta(1)\) at every length. This proves (3) and gives the third case of (2), including its positive lower bound when \(n/r\) is bounded. [Native Salem binary window](when-binary-sums-at-growing-radicals-cover-every-residue.md)

For fixed \(B\), the condition \(D_n(x)\le B\ln n\) in (2) is eventually impossible in the first case. It permits only \(r=O_{\beta,B}(\ln n)\) in the second and \(r=O_{\beta,B}(1)\) in the third. Indeed \(r\ln(1+n/r)/\ln n\) tends to infinity whenever \(r\to\infty,\ r\le n\), by splitting at \(\sqrt n\). Since at most \(r\deg P\) distinct marks come from exponent \(r\), all three cases give \(o(\ln p)\) such marks at the primes above. In the third case their number is bounded independently of the prime.

## A bound on the actual fixed splitting family at every prime

In the construction from failure of a Mahler gap, first fix the seed, finitely many dyadic stages \(\beta_i\), and a squarefree splitting modulus \(E\). At a selected reduction \(z\) of the seed, take \(r=et\le a q,\ e\mid E,\ (t,p-1)=1\). Use the full compositions at every relevant stage; the original construction takes \(r\) odd and prime to all the finitely many forbidden primes. Each equation \(y^r=z\) has at most \(E\) solutions, since \(\gcd(r,p-1)\le e\). Every ensuing source \(x=y^{2^i}\) is marked at the corresponding \(P_i(T^r)\). The positive constant \(a\) in the construction can be taken to satisfy \(a\max_i\deg P_i\ln2<1/2\). This is compatible with arbitrarily large fixed multiples of \(q\) in the relative-gain construction by choosing \(E\) afterwards.

For **every** \(T(q)=o(q)\), the number of distinct measured steps in this family having \(Y_n(x)\le p^\eta,\ Y_n(x^2)>Y_n(x),\ D_n(x)\le T(q)\) is \(O_{\beta_i,E}(1+T(q))\) at every sufficiently large prime, for \(0<\eta<1/8\). For such a step the observed parameter \(\kappa'=D_n(x)/\ln Y_n(x)\) belongs to \((0,1)\). Its product with \(u=\ln Y_n(x)/q\) is at most \(T(q)/q\). The all-prime projection lift gives a marked irreducible unit \(Q\) of degree \(O(D_n(x))\) with native log support at most \(u q+o(q)\), uniformly. Its log measure is below \(\ln2\), by the \(0.44n\min(\ln M(Q),\ln2)\) native lower bound; this holds also for a cyclotomic \(Q\). For a root \(\alpha\) of \(Q\), any nonzero \(P_i(\alpha^r)\) has log absolute norm bounded by
\[
      \deg Q\ln\|P_i\|_1 + r\deg P_i\ln M(Q)
                  \le O_{\beta_i}(T(q))+q/2<q.
\]
Both polynomials vanish at the mark, so such a nonzero norm would be divisible by \(p\). Consequently \(Q=P_i(T^r)\) by irreducibility, and \(r\deg P_i\ll T(q)\). There are only \(O(1+T(q))\) exponents and a fixed number of roots and stages to charge per exponent. This proves the stated bound. It concerns the actual fixed family used for the relative-gain lower bound, before any prime averaging. The latter lower bound selects its seed, stages and splitting modulus after the relative gain is fixed. It supplies no uniformity that would turn this estimate into a logarithmic *absolute* loss on linearly many marks. [All-prime projection lift](how-the-first-projection-controls-the-degree-at-every-prime.md) · [Fixed splitting family and its quantified lower bound](two-projections-of-the-same-binary-square-in-the-prime-field.md#counting-different-steps-and-the-converse)

## Moving Salem sources with one native collision

There is an all-prime obstruction independent of the splitting fields. Suppose \(Y_n(x^2)>Y_n(x)\), \(D_n(x)\le B\ln n\), and \(F\) is *any* monic irreducible nontorsion unit polynomial marked at \(x\). If a native root of \(F\) has even one binary collision at width \(n\), then \(F\) equals the uniquely recovered polynomial \(Q\) of the radial theorem. In particular if a fixed positive fraction of the roots of \(F\) have modulus one, only \(O_{B,\rho}(1)\) such marks occur at each prime, even with a different source chosen for every mark. This includes all irreducible full radicals of Salem sources, for which the neutral fraction is \((\deg P-2)/\deg P\ge1/2\).

Indeed \(F\) divides a signed word, so \(j=\deg F<n\) and \(\ln M(F)\le\frac12\ln n\). The radial theorem gives \(d=\deg Q=O_B(\ln n)\) and \((n-1)\ln M(Q)\le q/2+O_B((\ln n)^2)\). Apply the mixed resultant bound with smoothing parameter \(2n\) to these two squarefree polynomials. For distinct \(Q,F\) this gives
\[
   \ln|\operatorname{Res}(Q,F)|
     \le j\ln M(Q)+O\big((d+\sqrt{jd})\ln(2n)\big)
     \le q/2+o_B(q)<q,
\]
contradicting their common reduction. In fact the same proof allows a native signed word of any width at most \(2n-C_B\sqrt n(\ln n)^{3/2}\), increasing \(C_B\) if necessary. Once \(F=Q\), the uniform count is the radial theorem with \(m=n\). This makes explicit why choosing an earlier prime for a larger Salem degree cannot help whenever the proposed native source has even one collision on the observed window. An arbitrary very-high-degree polynomial with no native collision there can still vanish at the same residue. [Radial estimate, reconstruction and neutral-root count](how-many-near-unit-conjugates-a-nearly-squared-binary-support-can-have.md) · [Mixed resultant, (3)–(4)](../../solved-conjectures/research/lehmer-mahler-measure/separating-the-factors-of-a-short-signed-recurrence-at-a-prime.md#a-mixed-resultant-from-two-root-sets)
