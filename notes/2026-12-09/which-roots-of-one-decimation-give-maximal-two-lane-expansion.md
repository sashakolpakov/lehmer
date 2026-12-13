# Which roots of one decimation give maximal two-lane expansion

Let \(r\ge3\) be fixed, \(m=\lfloor(\log_2 p)/r\rfloor\), \(x\in\mathbb F_p^\times\), \(y=x^r\), and \(A=S_m(y)=\{\sum_{i<m} e_i y^i:e_i\in\{0,1\}\}\). Every other \(r\)-th root \(x'\) of \(y\) uses the very same first-lane set \(A\). At a root where \(|A+xA|\le |A|^{1+\kappa}\), \(0<\kappa<1\), the following strengthens the common-factor conclusion of the [two-dilate test, (5)–(6)](a-two-dilate-expansion-test-on-the-original-prime-cycle.md#exceptional-multipliers-and-exceptional-primes).

Outside at most \(X^{(1+\kappa+2\log_2 3)/r+o(1)}\) primes in \([X,2X]\), simultaneously at all such \(x\) of order \(>p^{1/3}\), there is a marked unit \(\alpha\), \(K=\mathbb Q(\alpha)=\mathbb Q(\alpha^r)\), with the degree and measure bounds of that test, such that
\[
 \{x'/x:(x')^r=y,\ |A+x'A|<|A|^2\}
             \ \subseteq\ \operatorname{red}_{\mathfrak p}(\mu_r(K)).
                                                                         \tag{1}
\]
Here \(\mu_r(K)=\{z\in K:z^r=1\}\), and \(\mathfrak p\) is any prime of the ring of integers of \(K\) extending the marked specialization \(\alpha\mapsto x\). Reduction on \(\mu_r(K)\) is injective for \(p>r\); the containment can equivalently be read inside the residue field at \(\mathfrak p\), which contains \(\mathbb F_p\). Thus every twist outside the indicated group gives the maximal value \(|A|^2\). For \(r\) an odd prime, at most the original \(x\) can fail maximality when \(K\) has a real embedding or \(r-1\nmid [K:\mathbb Q]\).

Indeed, in the proof of the weighted host sieve augment the signed two-lane tests by
\[
 U_{P,V}(T)=P(T^r)^r-T^r V(T^r)^r ,
\]
with all signed polynomials \(P,V\) of degree \(<m\). The enlarged family has size at most \(2\cdot3^{2m}\), degree \(O_r(m)\), and coefficient \(\ell^1\)-norm \(O_r((2m)^r)\). Therefore the log norm of each nonzero resultant with a factor of a fixed signed host is \(O_r(m\ln(2m))\). For a prime with a failing mark admitting no marked host factor dividing every vanishing test in this enlarged family, fix one such mark. A fair difference of two independent two-lane words is nonzero and vanishes at that mark with probability at least \(2^{-(1+\kappa)m}-2^{-2m}\). For a fixed nonzero host at most \(3^{2m}(rm)^{O_r(1)}\) primes can contribute, by summing its nonzero resultants with the tests over the host's factors. Averaging again gives the stated exception count. The original tests remain in the family, so all prior conclusions about the chosen factor hold.

If \(|A+x'A|<|A|^2\), distinct input pairs give \(x'=P(y)/V(y)\) with \(V(y)\ne0\) and \(U_{P,V}(x)=0\). Thus \(\beta'=P(\alpha^r)/V(\alpha^r)\) belongs to \(K\) and satisfies \((\beta')^r=\alpha^r\). Its denominator is a unit at \(\mathfrak p\), since it reduces to \(V(y)\ne0\). It follows that \(\beta'/\alpha\in\mu_r(K)\) and its reduction equals \(x'/x\), proving (1). Distinct \(r\)-th roots stay distinct after reduction since \(T^r-1\) is separable modulo \(p\) for \(p>r\). A real place restricts field roots of unity to \(\{\pm1\}\), and any primitive \(r\)-th root for \(r\) prime has degree \(r-1\).

## Exact detection of roots lying in the base field

Fix any nontorsion algebraic unit \(\gamma\) with \(0<h=\ln M(\gamma)<\ln2\) and let \(K_0=\mathbb Q(\gamma)\). At **every** sufficiently large prime and every reducing root \(y\) of its minimal polynomial, put \(A=S_m(y)\) at the preceding width, with any fixed \(r\ge2\). Among the \(r\)-th roots \(x'\) of \(y\) in \(\mathbb F_p\), the ones for which
\[
                            |A+x'A|<|A|^2
\]
are exactly the reductions of \(\{\beta\in K_0:\beta^r=\gamma\}\). In particular the number of noninjective roots is independent of the sufficiently large prime at which this question is asked. Along this fixed source as \(p\) tends to infinity, each such root satisfies
\[
 \limsup\frac{\ln|A+x'A|}{\ln|A|}\le\frac{h}{b(\gamma)}<2,\qquad
 b(\gamma)=\inf_{\ell\ge1}\ell^{-1}\ln|S_\ell(\gamma)| .
                                                                         \tag{2}
\]
Uniformly for sufficiently small \(h>0\), the right side is at most \(1+C e^{-c/h}\) for absolute \(C,c>0\). All other roots have ratio exactly two.

For the proof choose a specialization above \(\gamma\mapsto y\) in the splitting field of \(T^r-\gamma\) over \(K_0\), into the algebraic closure of the finite field. Excluding the finitely many primes dividing \(r\) or the index of \(\mathbb Z[\gamma]\) in the maximal order, all roots are distinct upon reduction, and every member of \(K_0\) integral at the chosen prime reduces into \(\mathbb F_p\). For each root \(\beta\) write \(e=[K_0(\beta):K_0]\le r\). Every nonzero word difference on the \(r\) lanes is a value \(\sum_{i<r}\beta^i P_i(\gamma)\) with signed width-\(m\) polynomials \(P_i\). By the embedding bound its norm in \(K_0(\beta)\) has log absolute value at most \(meh+O_{\gamma,r}(\ln(2m))<\ln p\) for sufficiently large \(p\). Indeed each embedding contributes at most \(C_{\gamma,r} m\max(1,|\sigma\gamma|)^{m-1}\), and every embedding of \(K_0\) is counted \(e\) times. Thus all lane equality partitions transfer at once.

When \(\beta\notin K_0\), the two independent directions \(1,\beta\) over \(K_0\) give injectivity. When \(\beta\in K_0\), all two-lane values lie in the same field. Norm packing in the embedding box gives an upper bound \(mh+O_{\gamma,r}(\ln(2m))\) on their logarithmic count. For the denominator, \(\ln|A|\ge m b(\gamma)\), and \(b(\gamma)\ge I(h)>h/2\) by the finite peak estimate at \(h\le\ln2\). Hence the addition map fails injectivity for all sufficiently large widths and (2) follows. The uniform binary support estimate gives \(b(\gamma)\ge h(1-C_1 e^{-c_1/h})\) for small \(h\). [Peak bound and its strict comparison with \(h/2\)](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Uniform binary support rate](../../solved-conjectures/research/lehmer-mahler-measure/feedback-signs-and-exponential-recovery-of-prescribed-factors.md)

The same computation determines which **collections** of the original lanes are independent. For \(I\subseteq[0,r)\), let \(t=\dim_{K_0}\operatorname{span}\{\beta^i:i\in I\}\) and \(Q_I=\sum_{i\in I}(x')^i A\). Independent columns give \(|Q_I|\ge |A|^t\). For the upper bound choose \(t\) columns as a basis of the span and clear the fixed \(K_0\)-denominators of the other columns' coefficients. In each of the \(t\) basis coordinates the log count in its embedding box is at most \(mh+O_{\gamma,r}(\ln(2m))\), as above. Consequently
\[
 t\ \le\ \frac{\ln|Q_I|}{\ln|A|}\ \le\
 t\,\frac{h}{b(\gamma)}+O_{\gamma,r}(\ln(2m)/m).                        \tag{3}
\]
If \((r-1)(h/b(\gamma)-1)<1\), the observed equality \(|Q_I|=|A|^{|I|}\) holds at all sufficiently large primes exactly for the \(K_0\)-independent collections. This recovers the linear matroid of the \(r\) lanes and in particular the relative degree \(e\) from ordinary binary counts. Indeed when \(I\) is dependent one has \(t\le r-1\), and the upper bound is strictly smaller than \(|I|\) in logarithms to base \(|A|\). When \(b(\gamma)=h\), (3) gives convergence to the integer \(t\) for every \(I\) at any fixed \(r\). Positive Salem and Pisot sources below two satisfy this equality of rates by real gap coverage and embedding-box packing. [Single expanding embedding count](a-two-dilate-expansion-test-on-the-original-prime-cycle.md#the-exact-transition-at-a-positive-salem-or-pisot-source)

## Five generators of the same subgroup at the same prime

For a positive proportion of the primes in each sufficiently large dyadic interval there is one \(y\) with five fifth roots \(x_0,\ldots,x_4\) generating the **same subgroup of order \(>p^{1/3}\)**. For \(r=5\) and their shared \(A=S_m(y)\),
\[
   |A|=2^m,\qquad
   \frac{\ln|A+x_0 A|}{\ln|A|}\longrightarrow 5\log_2\lambda
            =1.17116\ldots,\qquad
   |A+x_j A|=|A|^2\quad(1\le j\le4),                                    \tag{4}
\]
where \(\lambda=1.1762808\ldots\) is the positive root outside the unit circle of Lehmer's reciprocal polynomial
\[
                 P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1.
\]

Write \(F=\mathbb Q(\lambda)\subset\mathbb R\) and choose a primitive fifth root of unity \(\omega\). In the first lane, \(b=\lambda^5>2\) gives distinct sums for all \(2^m\) words by leading-digit separation. For the untwisted pair of lanes the four digits in base \(b\) are \(0,1,\lambda,1+\lambda\). Since \(2<b<2+\lambda\), the gaps are at most one at every finite width, and the single expanding embedding gives the matching exponential upper bound \(b^m(Cm)^{10}\). This gives the ratio in (4). For \(1\le j\le4\) one has \(\omega^j\lambda\notin F\), while the entire first lane lies in \(F\). Hence the two native lane endpoints are jointly determined by their sum with coefficient \(\omega^j\lambda\), giving exactly \(2^{2m}\) values. [Finite gap argument, (8)](a-two-dilate-expansion-test-on-the-original-prime-cycle.md#the-exact-transition-at-a-positive-salem-or-pisot-source)

For the reduction of all five computations, work in \(F(\omega)\) of degree at most \(40\). An arbitrary two-lane difference for twist \(j\) has form \(W=P_1(\lambda^5)+\omega^j\lambda V_1(\lambda^5)\) for signed width-\(m\) polynomials \(P_1,V_1\). At every embedding its absolute value is at most \(2m\max(1,|\sigma\lambda|)^{5m}\). Each embedding of \(F\) has at most four extensions, so \(|N(W)|\le (2m)^{40}\lambda^{20m}<p\) for large \(p\), since \(4\ln\lambda<\ln2\). This gives faithful reduction for all the two-lane words at every prime in question.

To obtain equality of the orders as well, take the splitting field of \(P(T^5)\) together with the \(25\)-th roots of unity. At \(p_0=101\), \(P\) has the root \(72\), \(72^{20}=95\bmod101\), and \(101\equiv1\bmod25\). The Euclidean algorithm gives \(\gcd(P,P')=1\bmod101\), and \(P(0)=1\), so \(P(T^5)\) also has separable reduction. The prime is unramified in this splitting field and in the cyclotomic extension. Its Frobenius fixes all the \(25\)-th roots of unity. It fixes a root of \(P\) and fixes none of the five roots lying over that particular root under fifth powering, because the corresponding linear root \(72\) has no fifth root in \(\mathbb F_{101}\). These conditions concern the action on a finite set, the fibers of an equivariant map, and restriction to a normal cyclotomic subfield. They are therefore invariant under conjugation. Chebotarev gives a positive proportion in each large dyad with this same Frobenius conjugacy class. At each such prime choose a corresponding linear root \(x_0\) of \(P\), giving a marked specialization of \(F(\omega)\) with \(\omega\) mapped to a primitive fifth root. This is possible since \(p\equiv1\bmod25\) and the chosen Frobenius fixes the conjugate of \(\lambda\) and the roots of unity. Put \(y=x_0^5\).

Here \(v_5(p-1)\ge2\), and \(x_0\) is a non-fifth-power. In the cyclic group \(\mathbb F_p^\times\) it follows that \(v_5(\operatorname{ord}x_0)=v_5(p-1)\). The subgroup it generates contains all fifth roots of unity, and multiplying it by one of them preserves the order: in a generator exponent for \(x_0\), this change adds a multiple of \((p-1)/5\), divisible by five, and leaves all prime-to-five components of \(x_0\) unchanged. Finally, the low-order marked roots would force a dyadic prime to divide one of \(N_F(\lambda^j-1)\) for \(1\le j\le(2X)^{1/3}\). The sum of the log absolute norms is \(O(X^{2/3})\), using \(|N_F(\lambda^j-1)|\le 2^{10}\lambda^j\). Removing those primes preserves the positive proportion and gives (4).
