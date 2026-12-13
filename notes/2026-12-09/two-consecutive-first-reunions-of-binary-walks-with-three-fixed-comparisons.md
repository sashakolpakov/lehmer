# Two consecutive first reunions of binary walks with three fixed comparisons

Choose a prime uniformly among the primes in \((X,2X]\), then choose \(x\) uniformly in \(\mathbb F_p^\times\). Run two walks with update \(v\mapsto xv+B\) and independent fair bits. They start together. Require their first positive reunion to occur at an independent geometric time \(J\) of fixed parameter, and their **next** reunion to occur exactly \(n=\lceil\log_2p\rceil\) steps later. On each leg, replay its same two bit strings from a common starting point at each of the three multipliers
\[
                           -x,\quad x^2,\quad -x^2.
\]
Require unequal terminal positions at each of the three comparisons on each leg. Write \(Q_X\) for the probability of the whole event. Then
\[
                Q_X=X^{-1-e_*/\ln2+o(1)},\qquad
 e_*=\inf_\alpha e(\alpha),\quad
 e(\alpha)=\lim_{j\to\infty}-j^{-1}\ln c_j(\alpha).                 \tag{1}
\]
Here \(\alpha\) ranges over nontorsion algebraic units and \(c_j\) is the ordinary probability that two independent binary sums agree. In particular a fixed power saving over \(X^{-1}\) in this experiment is equivalent to the positive Mahler gap. The proof gives a degree-dependent bound on the cost of forbidding every intermediate reunion. All bits on both legs have their original fair law. The comparison multipliers and the second observation time are prescribed at each prime.

The same rate can be read from **one** first reunion at the prescribed width. At a single prime let \(g_p(x)\) be the probability of a first reunion at precisely \(n\) with the three unequal comparison endpoints, and take the maximum over the whole multiplicative group. Then
\[
         \mathbb E_{X<p\le2X}\max_{x\ne0}g_p(x)
                 =X^{-e_*/\ln2+o(1)}.                                   \tag{5}
\]
Moreover, except at a fraction \(O((\ln X)\ln(2+\ln X)/(Xb^2))\) of dyadic primes, **every** multiplier satisfies \(g_p(x)\le e^{-ne_*}+b\). For example \(b=X^{-1/3}\) gives an error smaller than the main exponential scale and an exceptional fraction \(X^{-1/3+o(1)}\). The last section proves this by drawing a second tape only for the estimate.

## Joining two first returns

Write a difference word as \(U(T)=\sum_{i=0}^l u_iT^i\) with independent site weights \(w(0)=1/2\), \(w(1)=w(-1)=1/4\). A nontrivial first return at a nonzero multiplier has both endpoints nonzero and no proper nonempty initial segment with zero evaluation. Either reading order gives this same test on a word with total evaluation zero. For the high-degree-first order of the affine walk, a zero partial sum is equivalent to zero evaluation of the complementary low-degree segment. Normalize the constant digit to \(+1\) by a global sign. With leading digit \(\epsilon_U\), define
\[
                 U\star V=U-\epsilon_U T^l V.
\]
The two interface digits cancel. All other digits belong to a single input. Before the shared site, each proper initial segment is a proper initial segment of \(U\). From the shared site onward, its evaluation at the marked root is that of a nonempty initial segment of \(V\) times \(-\epsilon_U\alpha^l\). Thus a splice of two first returns is a first return. For prescribed input degrees it is injective. The known prefix of \(U\) determines its erased terminal digit by evaluating at \(\alpha\); this also reconstructs \(V\).

Let \(f_j(\alpha)\) be the probability of a first positive reunion at time \(j\). Then \(f_1=1/2\). For \(j,k\ge2\), each normalized input class has half of the corresponding first-return mass. The splice replaces two specified nonzero digits by one zero, multiplying the product weight by eight. Restoring the global sign gives
\[
                     f_{j+k-1}\ \ge\ 4 f_j f_k.                         \tag{2}
\]
Define \(t(\alpha)=-\ln\sup_{l\ge1}(4f_{l+1})^{1/l}\), with value infinity if every term vanishes. Iterating (2) and using \(f_j\le c_j\) gives \(t\ge e\). In particular \(t\) is the lower limiting exponential decay rate of the first-return probabilities, allowing zero probabilities at missing lengths. If \(d=[\mathbb Q(\alpha):\mathbb Q]\), then \(f_j=0\) for \(2\le j\le d\). For \(e\le1/5\) and all sufficiently large \(d\) we have
\[
              0\le t-e\le {\ln d-\ln\ln d+O(1)\over d}.                \tag{3}
\]
Indeed the generating functions \(F(z)=\sum_{j\ge1}f_jz^j\) and \(C(z)=\sum_{j\ge0}c_jz^j\) satisfy \(C=1/(1-F)\) by decomposition at the first reunion. The convergence radius of \(C\) is \(e^e\). If \(t>e\), the bound \(f_{l+1}\le e^{-tl}/4\) makes \(F\) analytic through this radius. Positivity forces \(F(e^e)=1\), since \(F(e^e)<1\) would give a convergent geometric series at a larger positive radius. With \(u=t-e\) this implies
\[
              1-e^e/2\le(e^e/4)\frac{e^{-du}}{1-e^{-u}} .
\]
The left side is uniformly positive. First \(u<1\) for large \(d\), then \((du)e^{du}\ll d\). Inverting this increasing function proves (3). Equivalently the exponent of one uninterrupted return is within this error of the ordinary collision exponent.

## Why the three comparisons preserve the small-measure sources

Write \(H=\ln M(\alpha)\). The [native largest-atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) gives \(c_j(\alpha)\le e^{-jI(H)}\), where \(I(0)=0\) and \(I'(s)\ge e^{-2s}\). The embedding bound for support gives \(c_j(\alpha)\ge(1+2j)^{-d}e^{-(j-1)H}\). Thus \(I(H)\le e(\alpha)\le H\), and \(e_*>0\) is equivalent to a positive Mahler gap. Lehmer's degree-ten example gives \(e_*\le\ln(1.177)<(1-e^{-0.4})/2\le I(1/5)\). Consequently sources approaching the infimum can be chosen with \(0<H<1/5\). [Measure of the degree-ten example](https://annals.math.princeton.edu/wp-content/uploads/annals-v166-n2-p02.pdf)

If the squaring degree drops, the even and odd power lanes are independent coordinates over \(\mathbb Q(\alpha^2)\). Hence \(c_{2k}(\alpha)=c_k(\alpha^2)^2\), and both \(e\) and \(H\) stay the same on squaring. Repeat until \(\mathbb Q(\beta)=\mathbb Q(\beta^2)\). Now the squared unit has log measure \(2H\). Among width-\(j\) difference words \(W\) vanishing at \(\beta\), failure of the test at \(-\beta\) forces both even and odd lanes to vanish at \(\beta^2\). This has probability at most \(e^{-jI(2H)}\) by independence. Vanishing at either \(\beta^2\) or \(-\beta^2\) has the same upper bound, by symmetry of the difference digits. The fraction of native returns failing some comparison is at most
\[
         3(1+2j)^d\exp[-j(I(2H)-H)] .
\]
Here \(I(2H)\ge(1-e^{-4H})/2>(5/4)H\) for \(0<H\le1/5\), by concavity of \(1-e^{-4H}\) and the endpoint value. Thus at every sufficiently large width there is at least one word distinguishing all three controls.

There is also a single **first** return distinguishing them. Decompose such a word at its successive returns. For each test point \(z\) at least one first-return piece has nonzero evaluation there, since the original evaluation is a sum of shifted piece evaluations. Discard the zero singletons and normalize signs. Put \(g_U(z)=-\epsilon_U z^{\deg U}\). Evaluation under splicing is \(U(z)+g_U(z)V(z)\) and the new multiplier is \(g_U(z)g_V(z)\). For a positive integer \(k\) the value of \(U^{\star k}\star V\) is
\[
       U(z)\frac{1-g_U(z)^k}{1-g_U(z)}+g_U(z)^k V(z).
\]
Each control is nontorsion. If \(U(z)\ne0\), at most one \(k\) can give a zero. If \(U(z)=0\) and \(V(z)\ne0\), every \(k\) works. Successively joining the pieces therefore gives a normalized first return \(U\) passing all three tests.

## Exact lengths after passing to an odd radical

For arbitrarily large odd primes \(m\), take \(\alpha^m=\beta\) with \([\mathbb Q(\alpha):\mathbb Q(\beta)]=m\). Indeed \(\beta\) can be an \(m\)-th power in its own field for only finitely many primes, by finiteness of algebraic integers of bounded degree and height. If the binomial had a proper irreducible factor of degree \(k<m\), the relative norm of its root would have \(m\)-th power \(\beta^k\), forcing \(\beta\) to be an \(m\)-th power by Bézout. The \(m\) power lanes are independent coordinates, so \(c_{mk}(\alpha)=c_k(\beta)^m\), \(e(\alpha)=e(\beta)\), and \(H(\alpha)=H(\beta)\) by the degree-height formula. In particular the degree in (3) can increase to infinity at exactly the same ordinary exponent.

Set \(B(T)=U(T^m)\), \(L=\deg B\), and \(D(T)=(1+T^{L-1})B(T)\). The first return \(B\) still passes the three tests at \(\alpha\), by oddness of \(m\); inserted zero digits preserve its proper nonzero partial sums. Its digits adjacent to both endpoints vanish. Thus \(D\) is signed and is a first return as well. The two copies overlap in two sites. At the only cut strictly inside their overlap the sum is \(\alpha^{L-1}(1-\epsilon_B\alpha)\ne0\). On either side of that cut the first copy has yet to meet or the second copy has a nonzero proper prefix. The available first-return degrees \(L,2L-1\) are coprime.

Put \(A=B\star D\) and \(A'=D\star B\). They have the same degree and leading sign, hence the same multiplier \(g(z)\). At each control,
\[
                  A(z)-A'(z)=-B(z)z^{L-1}(1+\epsilon_B z)\ne0.
\]
The four prefixes \(A^{\star i}\star (A')^{\star(3-i)}\), \(0\le i\le3\), omitting empty factors, have equal degrees and multipliers. Their evaluations are pairwise distinct at each control, since their differences are a nonzero multiple of \((A(z)-A'(z))(1-g(z)^k)\) for some \(1\le k\le3\). For any normalized first return \(V\), splice these prefixes with \(V\). At each control at most one of the four results vanishes. At least one passes all tests. Choosing one such prefix costs only a fixed multiplicative constant in probability and adds a fixed degree. Indeed reconstruction at the fixed cut is injective, including recovery of the chosen prefix. All constants here may depend on the fixed source and radical.

Write \(f_j^{\mathrm{pass}}\) for the first-return probability with the three comparisons. For this radical,
\[
                  \lim_{j\to\infty}-j^{-1}\ln f_j^{\mathrm{pass}}(\alpha)
                     =t(\alpha).                                      \tag{4}
\]
To see the lower probability bound at every large width, choose any degree \(a\) with \(f_{a+1}>0\). The semigroup generated by \(L,2L-1\) contains all sufficiently large integers. Fix one filler degree from that semigroup in every residue class modulo \(a\), and one splice of that degree. After accounting for the fixed passing prefix and filler, fill the remaining multiple of \(a\) by independent normalized degree-\(a\) loops. Repeated use of (2) gives exponential rate at most \(-a^{-1}\ln(4f_{a+1})\) in the negative log. Take the infimum over \(a\). The reverse bound follows from \(f_j^{\mathrm{pass}}\le f_j\).

## Passing to prime cycles

A comparison-passing word cannot be marked at any cyclotomic factor. For a primitive root of unity \(u\) of order \(s\), one of \(u^2,-u^2,-u\) is a conjugate of \(u\), respectively when \(s\) is odd, \(s\equiv2\pmod4\), or \(4\mid s\). The resulting integral divisibility of the corresponding composed word holds after reduction at every prime. In particular the exclusion does not require control of \(p-1\) or of the word length.

For the upper bound in (1), keep only the passing tests on the first leg and ordinary terminal equality on the second. Freeze the first difference \(W\) of width \(j\). A passing mark belongs to a nontorsion irreducible factor \(P\mid W\). At its native root the second collision probability is at most \(e^{-ne_*}\). A second polynomial \(V\) with nonzero value there can produce an accidental common root only at primes dividing its nonzero resultant. Summing their logarithms with the number of distinct common roots at each prime costs at most \((\deg P)\ln n+(n-1)\ln M(P)\). Over the factors of \(W\), the degrees sum to at most \(j\) and the log measures sum to at most \((\ln j)/2\). Dividing by \(\ln X\) and averaging the first clock costs \(O(1)\) over all primes in the dyad, separately at each of its at most two widths. Each frozen word has at most \(j\) possible marks. The mean normalized error is thus \(O(\ln X/X)\), and choosing the uniform mark costs a further factor of order \(1/X\). [Prime-root charge for the original two-walk experiment](two-meetings-of-affine-walks-at-a-geometric-time-and-at-the-original-width.md#the-prime-average)

For the reverse bound fix a near-minimizing \(\beta\) as above and then an odd radical \(\alpha\) of sufficiently large fixed degree that (3) makes \(t(\alpha)\) as close to \(e(\beta)\) as desired. A positive fraction of dyadic primes split in its fixed normal closure. Choose a reducing root at each of them. The fixed passing first-return word \(B\) at its specified clock time has positive probability. Every nonzero evaluation of a second-leg signed word or a prefix at \(\alpha,-\alpha,\alpha^2,-\alpha^2\) has absolute integer norm at most \(n^d e^{2(n-1)H}<p\) once \(p\) is sufficiently large for the fixed source. Thus all the native first-return words counted in (4) survive at this root with every required inequality intact. Selecting the root costs at most a constant times \(X\) in the reciprocal probability. Use (4), take the prime limit, and then take the two fixed-source tolerances to zero. This proves (1).

## One first reunion at a fixed time

Freeze an independent width-\(n\) fair difference \(W\). At each passing mark \(x\) choose one of its irreducible marked factors \(P\), necessarily nontorsion. For another independently sampled width-\(n\) difference \(V\), the probability of passing at \(x\) through a native equality \(V(\alpha_P)=0\) is at most \(a_p=e^{-ne_*}\). All remaining ways to pass there require \(V(x)=0\) with \(V(\alpha_P)\ne0\). Thus at each revealed mark the latter probability is at least \((g_p(x)-a_p)_+\). The first tape reveals that mark with probability \(g_p(x)\). Applying the resultant charge above to this pair now with \(j=n\) bounds the sum of excesses at the revealed marks. In particular, with \(N=\lceil\log_2X\rceil\),
\[
   \mathbb E_{X<p\le2X}\sum_{x\ne0}g_p(x)(g_p(x)-a_p)_+
            \ll (\ln X)\ln(2+N)/X.                                      \tag{6}
\]
Indeed the summed log norms for each fixed pair of tapes are bounded by \(n\ln n+(n-1)(\ln n)/2\). A root of any one of the factors is charged only when its corresponding norm is nonzero. Divide by \(\ln X\) to count prime-root pairs, sum separately over the at most two possible widths and divide by the dyadic prime count. This proves (6) without restricting the multiplicative order of the mark.

If the maximum exceeds \(a_p+b\), the sum in (6) is at least \(b^2\). Also \((\max_x g_p(x)-a_p)_+\) is at most the square root of that sum. Taking expectations gives the upper bound in (5), since \(e_*< (\ln2)/2\). On the positive fraction of primes splitting at the selected odd radical, (4) and the same norm bound give \(\max_x g_p(x)\ge\exp[-n(t(\alpha)+o(1))]\). Taking the tolerance to zero gives the other direction of (5).

There is a direct scattering matrix element for the quantity in (5). Evolve the four differences together on \(\mathbb F_p^4\) using the **same** fresh signed digit at each step and respective multipliers \(x,-x,x^2,-x^2\). Let \(K\) be the transition matrix restricted to states whose first coordinate is nonzero, \(b\) the one-step entrance row from the origin into these states, and \(v\) the one-step exit column into states whose first coordinate is zero and whose other three coordinates are all nonzero. Then, writing \(g_{p,j}(x)\) for a passing first return at any specified width \(j\),
\[
       g_{p,j}(x)=bK^{j-2}v\quad(j\ge2),\qquad
       \sum_{j\ge2}g_{p,j}(x)z^j=z^2 b(I-zK)^{-1}v\quad(|z|<1).
\]
The boundary Fourier coefficient at order \(n\), taken radially, gives exactly \(g_p(x)\). Absolute summability follows since these are disjoint first-return events. A scalar regularization at one radius mixes different observation times; extracting this coefficient singles out the prescribed length on the actual punctured graph.

## Which factor carries a slow first return

There is a quantitative converse at the level of individual returning paths. Fix \(0<\kappa<1/2\) and \(0<\eta<1-2\kappa\). Outside a fraction \(X^{-1+2\kappa+\eta+o(1)}\) of the dyadic primes, the following holds simultaneously at every \(x\) with \(g_p(x)\ge X^{-\kappa}\). There is one fixed irreducible nontorsion unit polynomial \(P_x\) that divides the actual fair word on at least a fraction \(1-X^{-\eta}\) of its passing first returns at \(x\). Each of these is itself a native first return passing all three comparisons. In particular
\[
                 f_n^{\mathrm{pass}}(\alpha_{P_x})
                         \ge(1-X^{-\eta})g_p(x).                        \tag{7}
\]

To prove this, order the monic polynomials once and choose the first marked factor on each passing word. Let \(q_i\) be its conditional law at \(x\). For two independent passing words the conditional probability that their chosen factors differ is \(1-\sum_iq_i^2\). Distinct choices \(P\mid W,Q\mid V\) cost the nonzero resultant of \(P,Q\). Its log absolute value is at most \((\deg P)(\deg Q)\ln2+(\deg Q)\ln M(P)+(\deg P)\ln M(Q)\), by the root product. Summing over all cross-pairs of distinct factors costs at most \(n^2\ln2+n\ln n\) in log norms for a fixed pair of tapes. As in (6),
\[
         \mathbb E_p\sum_x g_p(x)^2(1-\max_i q_i)
         \le \mathbb E_p\sum_x g_p(x)^2(1-\textstyle\sum_i q_i^2)
         \ll n_{\max}^2/X ,
\]
where \(n_{\max}=\lceil\log_2(2X)\rceil\); assign zero contribution at marks with no passes. Markov's inequality proves the assertion. An initial segment or comparison that vanished natively would also vanish at the marked field root. This gives (7) directly for the most frequent factor.

For example, along such marks with \(s=-\ln g_p(x)/n\to0\), the resulting degrees \(d\) and log measures satisfy
\[
     H(P_x)\le(1+o(1))s,\qquad
     d\le(2+o(1))\,ns/\ln(1/s).
\]
For the first bound combine (7) with \(c_n(\alpha)\le e^{-n I(H)}\) and \(I(H)/H\to1\) as \(H\to0\). For the second, each full block of \(d\) powers is an integral basis of \(\mathbb Z[\alpha]\), since \(\alpha\) is a unit. Put \(k=\lfloor n/d\rfloor\ge1\). In the collision Fourier integral over its dual torus, discard the leftover factors (each at most one) and apply Hölder with exponent \(k\) to the \(k\) full blocks. Each block is a Haar change of basis, so the result is at most \((4^{-k}\binom{2k}k)^d\). It is also at most \(2^{-d}\) by the first basis block. Hence \(d/n\to0\); the central binomial bound then gives \(ns+o(1)\ge(d/2)\ln(\pi k)\). Using \(d/n\le (s+o(1/n))/\ln2\) in the logarithm gives the claimed bound. Here \(ns\) is bounded below by a positive constant for large primes since there is at least one independent fair digit. Passing at \(-\alpha\) also forces \(\mathbb Q(\alpha^2)=\mathbb Q(\alpha)\).

The explicit error in (3) tends to zero with degree. The remaining uniform question is whether the probability of a single uninterrupted fair binary return on the sources above is exponentially small with an absolute positive exponent.
