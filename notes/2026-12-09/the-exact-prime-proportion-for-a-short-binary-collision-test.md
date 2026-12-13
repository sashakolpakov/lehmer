# The exact prime proportion for a short binary collision test

Let \(2^{n-1}<p<2^n\) and use the uniform probability on the primes in this interval. For \(y\in\mathbb F_p^\times\) let \(c_j(y)\) be the probability that two independent fair binary sums on the powers \(1,y,\ldots,y^{j-1}\) agree. Fix \(1/2<\tau<1\) and let \(N_m\) count the multipliers for which \(c_{m+1}(y)>\tau c_m(y)\). There is no order restriction. The identical definition over the algebraic numbers gives a ratio \(r_u(\beta)=c_{u+1}(\beta)/c_u(\beta)\).

Choose a Haar-random element \(\sigma\) of the absolute Galois group of \(\mathbb Q\). Let \(\rho_\tau\) be the probability that \(\sigma\) fixes at least one nontorsion algebraic unit \(\beta\) with \(r_u(\beta)>\tau\) at some finite \(u\). This event is a countable union of open fixed-point events. If \(m=m(n)\to\infty\) and \(m\le c\ln\ln n\) with fixed \(c<1/\ln3\), then for every fixed \(0<a\le1/2\)
\[
 \lim_{n\to\infty}\Pr_p(N_m>m^a)
       =1-(1-\rho_\tau)e^{-\gamma_{\rm E}}a .                         \tag{1}
\]
For all \(0<a<1\) the right side is \(1-(1-\rho_\tau)F(a)\), where \(F\) is the continuous distribution function of the largest subsum at most one of a Poisson process on \((0,1]\) with intensity \(dt/t\). Equivalently, the variable \(\min(1,\ln(1+N_m)/\ln m)\) converges in distribution to the mixture with weight \(\rho_\tau\) at one and remaining weight on this Poisson subsum law. Exactly the same results hold in the iterated limit in which first the primes, then the width, tend to infinity. [Small-order law and the value of its distribution function](counting-almost-unchanged-binary-collisions-without-an-order-cutoff.md#the-distribution-function-and-explicit-prime-proportions)

The excess at \(a=1/2\) measures \(e^{-\gamma_{\rm E}}\rho_\tau/2\) exactly. A linear budget gives a second way of measuring the same number:
\[
  \lim_{b\downarrow0}\liminf_{n\to\infty}\Pr_p(N_m>bm)
     =\lim_{b\downarrow0}\limsup_{n\to\infty}\Pr_p(N_m>bm)
     =\rho_\tau .                                                       \tag{2}
\]
The existence of a \(\tau<1\) for which \(\rho_\tau=0\) is equivalent to Lehmer's conjecture. For \(\tau=0.85\) the degree-ten example gives \(\rho_\tau\ge63/160\). The value for \(\tau\) approaching one remains unknown. [Native upper and lower bounds](a-single-terminal-collision-ratio-at-each-prime.md) · [Degree-ten fixed-point count](counting-almost-unchanged-binary-collisions-without-an-order-cutoff.md#one-fixed-prime-density-target)

## The count over a random fixed field

Fix \(m\). A point satisfying the strict test is a root of a signed polynomial of degree \(m\) with nonzero leading coefficient, since two tapes with distinct terminal bits must agree. Trimming powers of the variable gives a monic unit polynomial after a possible sign change. Let \(S_m\) be the finite Galois set of nonzero algebraic points satisfying the test. At this fixed width and all sufficiently large primes, distinct roots stay distinct and every zero of every signed difference through width \(m+1\) lifts with its divisibility relations intact. One can exclude the prime divisors of the discriminants of the irreducible factors and their pairwise resultants. Thus \(N_m\) is the number of Frobenius-fixed points in \(S_m\). In particular its limiting mean at fixed width is exactly the number of Galois orbits in \(S_m\) by the orbit-counting formula. Chebotarev gives its entire fixed-width distribution as that of \(\#S_m^\sigma\).

Let \(E\) be the event defining \(\rho_\tau\) and let \(\chi(\sigma)\in\widehat{\mathbb Z}^{\times}\) be the cyclotomic character. The primes \(\ell\) at which \(\chi(\sigma)\equiv1\bmod\ell\) have almost surely a finite sum of reciprocals. Its expectation is \(\sum_\ell1/[\ell(\ell-1)]\), since the cyclotomic character is onto and has Haar pushforward. For almost every \(\sigma\in E\), choose one fixed witness \(\beta,u\). There is a finite set of primes whose exclusion from \(k\) ensures irreducibility of \(T^k-\beta\) over \(\mathbb Q(\beta)\). For instance exclude two and the primes dividing all the coordinates of the nonzero free part of \(\beta\) in the finitely generated unit group. The binomial irreducibility criterion then applies.

Remove from the allowed prime divisors of \(k\) this finite set and all \(\ell\mid\chi(\sigma)-1\). The integers using only the other primes have natural density \(d_\sigma>0\). In fact the finite sieve gives the partial Euler product, and the proportion up to \(M\) lost to the remaining primes is bounded by their tail sum of reciprocals. For every such \(k\), the action of \(\sigma\) on the \(k\)-th roots of \(\beta\) is affine on \(\mathbb Z/k\), with linear part \(\chi(\sigma)\). It fixes exactly one root since \(\chi(\sigma)-1\) is invertible there. Distinct \(k\) give distinct roots because \(\beta\) is nontorsion. Irreducibility gives \(k\) independent power lanes over \(\mathbb Q(\beta)\). At the chosen root the width-\(m\) terminal ratio equals \(r_{\lfloor m/k\rfloor}(\beta)\), as only the lane containing the last bit changes. Taking \(m/(u+1)<k\le m/u\) gives
\[
      \liminf_{m\to\infty}\frac{\#S_m^\sigma}{m}
              \ge \frac{d_\sigma}{u(u+1)}>0
             \quad\text{for almost every }\sigma\in E .                 \tag{3}
\]
Here \(u\ge1\) since \(r_0=1/2\). The positive lower bound can depend on the witness and on \(\sigma\).

On \(E^c\) only roots of unity contribute. For these roots the divisor model in the linked small-order proof applies with \(q\mid\chi-1\) in place of \(q\mid p-1\). The probability of this event is exactly \(1/\varphi(q)\) and the components of \(\chi\) at distinct primes are independent. Thus the normalized log of the number of qualifying torsion points converges to the same \(Z\) with distribution function \(F\), and their count divided by \(m\) tends to zero in probability. Indeed the divisor-gap proof excludes orders near \(m\) in probability, and the repeated terminal power includes every remaining order with totient at most \(m\). Orders of larger totient admit no signed terminal overlap at this width. [Divisor and binomial estimates](counting-almost-unchanged-binary-collisions-without-an-order-cutoff.md#the-size-of-the-contribution-from-small-orders)

The convergence to \(Z\) also holds conditional on any fixed measurable event of positive probability. To verify this, condition its indicator on \(\chi\) and approximate that bounded function in \(L^1\) by a function of finitely many prime components of \(\chi\). The valuation at each of these primes is finite almost surely. Removing their points from the normalized divisor process changes the total available log mass by \(o(1)\) almost surely. The remaining process is independent of the approximant. The limiting subsum set almost surely omits the boundary point one, so its largest subsum below one obeys the same limit after these deletions. Approximation proves the conditional claim, in particular for \(E^c\) when it has positive probability. Now (3) gives the atom on \(E\) and the conditional result gives the other part of (1). For (2) the torsion contribution divided by \(m\) vanishes in probability, and (3) exhausts \(E\) as \(b\downarrow0\).

## Transferring the result to a prescribed increasing width

All roots of trimmed signed words have modulus at most two by the monic coefficient bound. Two distinct irreducible factors of degrees at most \(m\) have nonzero resultant of absolute value at most \(4^{m^2}\), and their own discriminants satisfy the same bound. These estimates preserve the whole binary partition whenever \(p>4^{m^2}\). It is enough to take the splitting field \(L\) of the qualifying factors themselves. If the sum of their degrees is \(S\), then \(g=[L:\mathbb Q]\le\prod_P(\deg P)!\), so \(\ln g\le S\ln(2m)\). Every ramified prime divides the discriminant of at least one such factor. Consequently the logarithm of the product of the ramified primes is \(O(mS)\). The local different bound \(v_\ell(D_L)\le g(1+v_\ell(g))\) for normal extensions then gives \(\ln|D_L|\ll g(mS+\ln g)\).

For all widths we have \(S\le m3^{m+1}\), by enumerating signed words. Under the width hypothesis of (1) this gives \(mS=o(\ln n)\) and \(g,\ln|D_L|\le n^{o(1)}\). The unconditional Chebotarev estimate of Thorner and Zaman, Corollary 1.3, applies at both ends of the dyad, uniformly over conjugacy classes. Its relative error after accounting for the possible exceptional zero is \(o(1)\). For that zero either \(1-\beta_1\gg1/\ln|D_L|\) or the normal-extension exceptional-zero theorem of Heilbronn and Stark puts it in a quadratic subfield. The conductor of such a subfield is at most eight times the product of the ramified primes, hence \(n^{o(1)}\). The effective quadratic bound \(1-\beta_1\gg 1/(\sqrt f\,\ln^2(2f))\) at conductor \(f\) then gives \((1-\beta_1)\ln p\to\infty\). The exceptional term is negligible in either case. Summing the relative errors for classes gives total variation \(o(1)\) for the distribution of the fixed-point count throughout the dyad. This proves (1) and (2) for the prescribed growing widths. [Thorner and Zaman, Corollary 1.3, equation (1.4), and their use of the quadratic exceptional-zero theorem](https://arxiv.org/pdf/1803.02823) · [Stark, Theorem 3 and Lemma 10](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0023/PPN356556735_0023.pdf#page=154) · [Bordignon, quadratic zero estimate](https://arxiv.org/pdf/1809.05226#page=2)

There is a wider range at high thresholds. For \(0<\eta=1-\tau\le1/20\) set \(\Lambda_\eta=(\ln2)B(\eta)\), with \(B\) given by the two-block bound (12). The native degree and measure argument there applies directly at width \(m\) and gives a total degree of nontorsion qualifying factors at most \(\exp[(\Lambda_\eta+o(1))m]\). The possible cyclotomic orders have \(q\le2m^2\), so their total degree is polynomial in \(m\). It follows that (1) and (2) hold throughout
\[
         m\to\infty,\qquad
         \limsup_{n\to\infty}\frac{m}{\ln\ln n}<\frac{1}{\Lambda_\eta}.
\]
For example \(m=\lfloor3000\ln\ln n\rfloor\) is permitted at \(\tau=0.99\). The argument only uses that \(mS=o(\ln n)\). [Two-block counting exponent](counting-almost-unchanged-binary-collisions-without-an-order-cutoff.md#a-joint-constraint-from-two-consecutive-blocks)

At these widths, \(N_m\) can also be recovered on density-one primes from the order and at most two Perron eigenvalue readings per multiplier of the punctured affine difference walk. Use the whole-field readout through width \(m+1\) and its common invertible stride. Equation (1) therefore gives the exact prime proportion for that measurement with the precision specified in the readout theorem. [Punctured walk, eigenvalue precision and small-order branch](reading-all-short-fair-collision-profiles-from-two-punctured-eigenvalues.md#including-every-multiplicative-order)

## A wider range from the probability of fixing no qualifying root

Both prime-proportion limits (1) and (2) hold when \(m\to\infty\) and
\[
             \limsup_{n\to\infty}\frac{m}{\ln\ln n}<\frac{2}{\Lambda},
   \qquad
   \Lambda=
   \begin{cases}
      (\ln2)B(1-\tau),& 0<1-\tau\le1/20,\\
      \ln3,&1-\tau>1/20.
   \end{cases}                                                        \tag{4}
\]
Here \(B\) is the two-block exponent used above. In particular the threshold \(0.99\) permits \(m=\lfloor6000\ln\ln n\rfloor\). The proof uses the probability of seeing at least one nontorsion witness.

Consider any Galois-invariant list of roots of monic irreducible factors of signed words through width \(m+1\). Put \(D=\max(2,\text{total number of distinct roots})\). Write \(R\) for the number of fixed roots under Frobenius or Haar measure, as appropriate. For \(m=O(\ln\ln n)\), all the reductions are distinct at a common place above \(p\), by the discriminant and resultant bounds above. There is an absolute \(c_0>0\) such that, with \(k=\lfloor c_0\ln n/[m\ln(2m)]\rfloor\), every such list satisfies
\[
 \left|\Pr_p(R=0)-\Pr_{\rm Haar}(R=0)\right|
       \ll_A n^{-A}+\exp(-2k/\sqrt D)                                \tag{5}
\]
for any fixed \(A>0\) and sufficiently large \(n\).

To see this, partition the ordered \(j\)-tuples of roots into Galois orbits, allowing repetitions, \(1\le j\le k\). For each orbit take the splitting field of the at most \(j\) irreducible polynomials represented in one tuple. All tuples in the orbit belong to this field. Its degree \(g\) satisfies \(\ln g\le jm\ln(2m)\). Each polynomial \(P\) has \(M(P)\le\sqrt{m+1}\), so the discriminant bound \(|\operatorname{disc}P|\le d^d M(P)^{2d-2}\) at degree \(d\) gives a total log product of ramified primes \(O(jm\ln(2m))\). By the normal-extension different bound above, the field discriminant \(\Delta\) satisfies \(\ln|\Delta|\ll g(jm\ln(2m)+\ln g)\). Choose \(c_0\) small enough that \(g,\ln|\Delta|\), and the conductor of each quadratic subfield are all at most \(n^{1/3}\) for all large \(n\). Thorner–Zaman's Corollary 1.3 applies with any fixed error exponent at both ends of this prime dyad. A possible exceptional zero has \(1-\beta_1\gg1/\ln|\Delta|\) or descends to a quadratic subfield, where their (1.4) gives \(1-\beta_1\gg n^{-1/2}\). Thus each conjugacy class has its Haar probability with relative error \(O_A(n^{-A})\), uniformly in the tuple. The trivial field has the same conclusion. [Thorner–Zaman, Corollary 1.3 and the quadratic descent](https://arxiv.org/pdf/1803.02823)

The number of fixed tuples in an orbit is a nonnegative class function with Haar mean one. Summing its prime estimates gives
\(\left|\mathbb E_p R^j-\mathbb E_{\rm Haar} R^j\right|\ll_A n^{-A}D^j\).
Apply this to the polynomial in \(R/D\) defined by
\[
 P_k(t)=\frac{T_k\big((D+1-2Dt)/(D-1)\big)}
                   {T_k\big((D+1)/(D-1)\big)},
\]
where \(T_k(\cos u)=\cos(ku)\). Its value at zero is one. For \(1\le R\le D\) its absolute value is at most \(2e^{-2k/\sqrt D}\), since the denominator equals \(\cosh(2k\,\operatorname{artanh}(D^{-1/2}))\). The affine argument has coefficient absolute sum at most seven. The recurrence \(T_{j+1}=2xT_j-T_{j-1}\) bounds the sum of the absolute coefficients of \(P_k\) by \(15^k\). Since \(k=O(\ln n)\), increasing the fixed exponent in the moment estimate absorbs this factor. This proves (5) without choosing a prime exception set for individual root lists.

Enumerate the nontorsion witness polynomials in the definition of \(\rho_\tau\), taking one qualifying width \(u\) per polynomial. Let \(E_K\) be the event of a root among the first \(K\) witnesses and let \(\rho_K=\Pr_{\rm Haar}(E_K)\uparrow\rho_\tau\), with the enumeration stopped if it is finite. Write \(Q_m\) for the event of a nontorsion qualifying root at width \(m\). For fixed \(K\), the union list for \(E_K\cup Q_m\) has total degree at most \(\exp[(\Lambda+o(1))m]+O_K(1)\), by the signed-word count or the two-block bound. Every fixed witness belongs to a signed word of degree at most \(m\) for large \(m\). Condition (4) gives \(k/\sqrt D\to\infty\). Both events are realized by reduction because \(p>4^{m^2}\). Subtracting the two estimates for the probabilities of fixing no root gives
\[
             \Pr_p(Q_m\setminus E_K)
                    \le \rho_\tau-\rho_K+o_K(1).                       \tag{6}
\]
Indeed the Haar union lies inside the event defining \(\rho_\tau\).

For the lower comparison, fix this finite list and \(\epsilon>0\). At all but a set of dyadic primes of probability at most \(\epsilon+o(1)\), every witness \(\beta,u\) having a root \(z\bmod p\) supplies at least \(b_{K,\epsilon}m\) different qualifying multipliers for some \(b_{K,\epsilon}>0\). Choose \(Q\) beyond two and every prime excluded by the fixed binomial irreducibility tests. For fixed \(Q\), the interval \((m/(u+1),m/u]\) contains
\[
    \frac{f_Qm}{u(u+1)}+O_Q(1),\qquad
           f_Q=\prod_{\ell\le Q,\ \ell\ {\rm prime}}(1-1/\ell),
\]
integers \(h\) coprime to all primes through \(Q\). Brun–Titchmarsh bounds the expected number lost to any \(\ell>Q\) dividing both \(h\) and \(p-1\) by
\(\ll\sum_{Q<\ell\le m}(m/\ell+1)/(\ell-1)\ll m/Q+\ln\ln(3m)\), with sums over primes. Since \(f_Q\gg1/\ln(2Q)\), Markov's inequality permits a single fixed \(Q\) leaving at least half the main count for every witness outside the indicated exception. For each retained \(h\), the unique \(h\)-th root of \(z\bmod p\) has the required ratio by the independent native lanes and exact width-\(m+1\) partition. Indeed its algebraic label divides a signed word of degree at most \(m\), obtained by substituting \(T^h\) in the seed's terminal return. Distinct \(h\) give distinct field roots since \(\operatorname{ord}_p z>m\) for all large \(n\), as follows by bounding the fixed-seed norms of \(\beta^i-1\) through \(i=m\).

Finally let \(N_m^{\rm tor}\) count just the qualifying torsion roots. Its normalized logarithm has the law with limiting distribution \(F\) even conditional on the complement of \(E_K\) when this complement has positive density. One may transfer the fixed-\(K\) roots and all torsion labels together by the full splitting-field argument above: their combined degree is \(O_K(1)+O(m^4)\), since their orders are at most \(2m^2\). The conditional Haar result proved above therefore applies on the prime dyads as well. Also \(N_m^{\rm tor}/m\to0\) in probability. For fixed \(0<a<1\), the linear lower comparison makes \(N_m>m^a\) on \(E_K\) up to probability \(\epsilon+o(1)\). On its complement the count equals \(N_m^{\rm tor}\) outside the event in (6). Taking \(n\to\infty\), then \(\epsilon\downarrow0\) and \(K\to\infty\), gives (1). For any fixed \(b>0\) the upper limit of \(\Pr_p(N_m>bm)\) is at most \(\rho_\tau\) by (6) and the torsion bound. For \(0<b<b_{K,\epsilon}\) its lower limit is at least \(\rho_K-\epsilon\). These bounds give (2) in the stated order of limits.
