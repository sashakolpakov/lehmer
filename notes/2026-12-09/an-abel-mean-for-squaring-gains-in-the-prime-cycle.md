# An Abel mean for squaring gains in the prime cycle

At each odd prime let \(q=\ln p,\ n=2\lceil(\log_2p)/2\rceil\). For each \(x\ne0\) in the field put \(U=S_n(x), V=S_n(x^2)\), where each indexed power carries a single bit. Write \(u=\ln|U|/q,\ D=\ln(|U|^2/|V|)\), and \(b_p(x)=uD\). Given a continuous \(f:[0,1]\to[0,1]\), define
\[
 Z_p(s;f)=\sum_{x:\ |V|>|U|}f(u)e^{-s b_p(x)},\qquad
 z_k(s;f)=\underset{4^{k-1}<p\le4^k}{\operatorname{mean}} Z_p(s;f),
\]
where the mean is over odd primes and each summand uses the even width \(n=2k\). For every sufficiently large fixed real \(s\), the limits
\[
 \lim_{r\uparrow1}(1-r)\sum_{k\ge1}r^{k-1}z_k(s;f)
   =\lim_{K\to\infty}\frac1K\sum_{k=1}^K z_k(s;f)
   = L(s;f)                                                         \tag{1}
\]
exist, and \(L(s;1)>0\). Each individual width contributes zero in the Abel limit. The primes within one width have equal weight; the final averaging variable is the word length.

## The terms that survive

Sum over the monic irreducible nontorsion unit polynomials \(P\) satisfying the following conditions. They have no conjugate on the unit circle, their log measure \(H=\ln M(P)\) lies strictly between zero and \((\ln2)/2\), and at a root \(\alpha\) the characteristic-zero binary support entropy equals \(H\) at \(\alpha\) and \(2H\) at \(\alpha^2\). Entropy here means \(\lim_j j^{-1}\ln |S_j|\). For each such \(P\) the finite carry automaton gives a positive integer \(m_P\) and real nonnegative \(b_{P,k}\), periodic in \(k\) with this period, with
\[
        b_p(x)=b_{P,k}+O_P(1/k),\qquad
        u=H/\ln2+O_P(1/k)                                          \tag{2}
\]
at every root modulo each sufficiently large \(p\) of width \(2k\). Such a root always gives a strict increase. Then the answer in (1) is the convergent nonnegative series
\[
    L(s;f)=\sum_P f(H/\ln2)\,
                    \frac1{m_P}\sum_{k=1}^{m_P} e^{-s b_{P,k}}.       \tag{3}
\]
In particular a filter \(f\) has positive limiting mass exactly when \(f(H/\ln2)>0\) for at least one such polynomial. [Bounded-product characterization and tail](counting-all-strict-squaring-gains-by-the-two-observed-support-sizes.md#what-a-bounded-value-of-the-product-detects) · [Finite carry counts and periodic constants](periodic-leading-constants-for-the-binary-counts-of-a-hyperbolic-unit.md)

To justify the exchanges of limits, fix \(T\ge1\) and keep only eligible polynomials with \((\deg P)H\le C_1T\) for the absolute constant in the counting proof. This list is finite. At all sufficiently large primes every strict increase of \(b_p(x)\le T\) comes from it. All roots of its members give strict increases, including roots whose score exceeds \(T\); distinct members have disjoint root sets outside finitely many primes by their nonzero resultants. Thus the error from summing only these roots is bounded uniformly in \(p\) by \(O_s(e^{-(s-C)T})\) for large \(p\), using the counting theorem with \(s>C\). Within the finite list use (2) and the uniform continuity of \(f\). On the primes \(4^{k-1}<p\le4^k\), the mean number of roots of each fixed irreducible \(P\) tends to one: Chebotarev gives the fixed-point count in its Galois action, and that action is transitive. The ratio of the interval endpoints is fixed, so subtraction of the prime-counting asymptotics gives the same limit there. [Frobenius and the mean number of roots](https://websites.math.leidenuniv.nl/algebra/chebotarev.pdf)

Consequently \(z_k\) differs from the finite sum of periodic weights by at most \(O_s(e^{-(s-C)T})+o_T(1)\) as \(k\to\infty\). The Cesàro and normalized Abel means of a periodic sequence both equal its period mean. For the Abel mean one can sum a geometric series on each residue class. Both means annihilate a bounded error tending to zero. Letting \(T\to\infty\) proves (1) and (3) by monotonicity of the finite period sums and the uniform tail bound. In particular finiteness in (3) does not rely on summing a native infinite catalogue at a fixed width.

For strict positivity when \(f=1\), take the real root \(\rho>1\) of \(T^3-T-1\). It lies below \(\sqrt2\) and the other two roots have modulus \(\rho^{-1/2}<1\). At both \(\gamma=\rho,\rho^2\) the binary digit maps of ratio \(1/\gamma\) cover their invariant interval, so \(|S_n(\gamma)|\ge\gamma^n\). The norm-packing upper in the three embeddings is \(O_\gamma(\gamma^n)\) since there is a single expanding conjugate. Thus this polynomial supplies a positive term in (3). Its source exponent is \(\log_2\rho\). This example establishes the unfiltered positivity.

## Keeping the Salem contribution at logarithmic loss

There is a different limiting count that explicitly retains unit-circle conjugates. For continuous \(f\) as above and continuous compactly supported \(g:[0,\infty)\to\mathbb R\), take a constant \(B>\sup(\operatorname{supp}g)\) when \(g\) is nonzero. Sum only over strict increases with \(|U|\le p^{1/4}\), \(D\le B\ln n\), whose unique recovered factor is a Salem polynomial. Then
\[
 \lim_{k\to\infty}\underset{4^{k-1}<p\le4^k}{\operatorname{mean}}
       \sum_x f(u)g(D/\ln n)
   =\sum_{\substack{P\ {\rm Salem}\\1<\beta(P)<2^{1/4}}}
           f(\log_2\beta(P))\,g(\deg P-2),                            \tag{4}
\]
where \(\beta(P)\) is the expanding positive root. Only finitely many terms on the right can be nonzero. The limit is independent of the auxiliary \(B\). The annulus estimate and the degree formula first reduce the left to a finite list where \(D=(\deg P-2)\ln n+O_B(1)\) and \(u\to\log_2\beta(P)\). For every polynomial on the right having a nonzero test value one has \(\deg P-2<B\), so all its roots occur for large primes. Potential boundary members with \(\deg P-2=B\) have zero test value on a neighborhood of \(B\). Chebotarev on this finite list proves (4). [Annulus estimate and exact Salem degree formula](how-many-near-unit-conjugates-a-nearly-squared-binary-support-can-have.md)

Thus (4) counts one atom per Salem polynomial at coordinates \((\log_2\beta,\deg P-2)\), each with mass one before applying the test functions. In a neighborhood of the second coordinate eight of radius strictly less than two, the only possible atom in this window is Lehmer's degree-ten example. A Salem gap requires the first coordinates of *all* the atoms to stay bounded away from zero as the second coordinate grows. Formula (4) controls every compact range of the second coordinate; it leaves that uniform assertion open. For the full Lehmer problem the all-prime bound underlying (1) likewise allows relative losses \(D\le\kappa \ln |U|\) of order \(\ln p\).

## One convergent prime count in all Salem degrees

There is a single weight that allows all degrees at once. At \(p\), retain strict increases with \(|U|\le p^{1/4}\) in the exact recovery range \(D\le c_0 q/\ln(2q)\), for which the recovered polynomial is Salem. The inverse theorem specifies this unique factor from \(p,x\); an unrelated polynomial merely having \(x\) as a field root does not qualify it. Put \(v=D/\ln n\). For every \(a\ge0\) one has
\[
 \begin{split}
 F(a)&=\lim_{k\to\infty}
     \underset{4^{k-1}<p\le4^k}{\operatorname{mean}}\,
          \sum_{x\ {\rm retained}} \exp\big(-(v/8)^3-au\big)\\
     &=\sum_{\substack{P\ {\rm Salem}\\1<\beta(P)<2^{1/4}}}
           \exp\big(-((\deg P-2)/8)^3-a\log_2\beta(P)\big).            \tag{5}
 \end{split}
\]
The first limit is already an ordinary limit in the even width. In particular its Abel and Cesàro means have the same value. The scale eight gives Lehmer's degree-ten polynomial the weight \(e^{-1}\) at \(a=0\).

For uniform integrability, group marks by \(v\le B\), \(B\ge1\). Throughout the stipulated recovery range the radial inequality, the coefficient estimate and \(d\ll D\) hold with absolute constants. Every Salem polynomial has at least \(d/2\) roots on the unit circle, so they give
\[
   (d/2)\ln n\ll d\ln(2d)+D\sqrt d\,\ln(2d).
\]
Using \(D\le B\ln n\) and \(d\ll D\) as in the annulus proof yields \(d\ll(1+B)^2\ln^2(2+B)\) uniformly even for \(B\) varying with \(p\). Since all recovered heights are below \(\ln2\), the degreewise polynomial count bounds the number of marks in these bins by \(\exp(C(1+B)^2\ln^2(2+B))\). The constants apply for all sufficiently large primes independently of \(B\), since the initial lift uses the explicit \(D\) cutoff. Thus the contribution of \(j\le v<j+1\) in (5) is bounded by
\[
         \exp\big(C(2+j)^2\ln^2(3+j)-(j/8)^3\big).
\]
These bounds are summable and independent of both \(a\) and \(p\). Continuous cutoff functions in (4), followed by this tail estimate, prove (5). Each fixed cutoff lies in the exact recovery range for sufficiently large \(p\). [Uniform radial and coefficient estimates, (2)–(5)](how-many-near-unit-conjugates-a-nearly-squared-binary-support-can-have.md) · [Degreewise polynomial count](https://doi.org/10.4064/aa-86-4-325-342)

Writing \(h_{\rm S}=\inf_{\beta\ {\rm Salem}}\log_2\beta\), the model therefore gives
\[
                  -\lim_{a\to\infty}\frac{\ln F(a)}{a}=h_{\rm S}.     \tag{6}
\]
Indeed the sum in (5) is positive and finite at zero, and \(F(a)\le F(0)e^{-a h_{\rm S}}\). Conversely each fixed term bounds \(F(a)\) below by its positive coefficient times \(e^{-a\log_2\beta}\). Since a known Salem number is below \(2^{1/4}\), the infimum in this window is the unrestricted Salem infimum. Formula (6) isolates the required estimate: a Salem gap is equivalent to \(F(a)=O(e^{-ca})\) for some \(c>0\).

One unconditional decay bound is
\[
 F(a)\ \le\ \exp\!\left[-c a
       \left(\frac{\ln\ln a}{\ln a}\right)^{\!3}\right]
 \qquad (a\ \text{sufficiently large}).
\]
For \(d\le a\), Dobrowolski gives \(\log_2\beta\gg(\ln\ln a/\ln a)^3\) uniformly, including bounded degrees by finiteness; bound this portion by \(F(0)\) times the resulting exponential. For \(d>a\), the degreewise count is \(\exp(O(d))\) and the cubic weight bounds the sum by \(\exp(-c'a^3)\). The coefficient in the first exponent tends to zero. A fixed strictly positive coefficient for all \(a\) remains unproved.
