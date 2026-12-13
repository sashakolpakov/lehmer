# How often sparse binary digits can hit one target with arbitrary signs

Let \(h>0\) tend to zero. In any real normed space take deterministic vectors \(v_j\) of respective lengths \(e^{-jh}\), \(1\le j\le n\), in arbitrary directions. Take independent Bernoulli digits \(X_j\) with probability \(q=Ch\) of one, where \(C\) ranges in a fixed compact subinterval of \((0,\infty)\). Write \(B=\frac12\ln(1/h)\) and \(\nu=\min(C,1)\). Then
\[
 -\frac1{nh}\ln\sup_y\Pr\!\left(\sum_j X_jv_j=y\right)
      \ge \nu-O\!\left(\frac{\ln(2+B)}B+\frac{B}{nh}\right).            \tag{1}
\]
All constants are independent of the directions, the dimension and the deterministic target. The directions may be chosen anew at each width. This is a biased-digit version of the [block estimate for a symmetric ternary word](where-the-first-extensive-zeros-appear-at-a-small-salem-number.md#the-block-estimate-at-one-real-embedding). Counting the first two occupied positions avoids a restriction to the real line.

## The first occupied site after the later digits are given

Let \(m=\lceil B/h\rceil\), \(A=e^{mh}\), and \(S=\sum_{j=1}^m X_jv_j\). For any \(u\ge0\) and any \(x\),
\[
 \Pr(\|x-S\|\le u/A)
       \le K(1+B)(1+u)A^{-\nu}\exp(-\|x\|+u/A).                         \tag{2}
\]
On the ball multiply probabilities by the majorant \(\exp(-\|x\|+u/A+\sum_j X_j e^{-jh})\). The unrestricted exponential expectation on any tail is at most \(\exp(q\sum_j(e^{e^{-jh}}-1))=O_C(1)\). When there are at most one occupied site, the tilted mass before the exterior exponential is \(O((1+mq)(1-q)^{m-1})\). Otherwise fix the second occupied position \(k\) and all later digits. The vector from the first occupied position \(j<k\) must lie in a single ball of radius \(u/A\). Its length therefore belongs to a real interval of length \(2u/A\). Consecutive admissible lengths down to \(e^{-kh}\) are separated by at least \(h e^{-kh}\). Thus at most \(1+2u e^{kh}/(hA)\) positions can work. For each, the earlier-digit probability through site \(k\) is \(q^2(1-q)^{k-2}\); its two tilt factors are at most \(e^2\). After summing over all later digits and over \(k\), the contribution before the exterior exponential is at most
\[
 O_C(q)+O_C\!\left(\frac{u q^2}{hA}\sum_{k=1}^m e^{(1-C)kh}\right)
     \le O_C(q)+O_C\big(u(1+B)A^{-\nu}\big).
\]
Here \((1-q)^{k-2}\le O_C(1)e^{-Ckh}\), and every term of the sum is at most \(\max(1,A^{1-C})\). The no/one-site contribution is \(O_C((1+B)A^{-C})\); \(q=O_C(h)\le O_C(A^{-\nu})\). This proves (2), uniformly also at \(C=1\).

For \(f(x)=(1+\|x\|)^{-2}\), integrate (2) against \(2(1+u)^{-3}du\) up to \(A\max(1,\|x\|/2)\). On this interval the exterior exponential is at most \(e^{1-\|x\|/2}\). The remaining integral, with probability bounded by one, is at most \((1+A\max(1,\|x\|/2))^{-2}\). Hence
\[
                 \mathbb E f(A(x-S))\le K'(1+B)A^{-\nu} f(x).
\]
Split the word into consecutive blocks of \(m\) sites. Dividing each block by its leading scale gives a fresh list of vectors with these same prescribed lengths. Iterating the displayed bound on the independent blocks and using \(f(0)=1\) bounds any specified atom by \([K'(1+B)A^{-\nu}]^{\lfloor n/m\rfloor}\). Digits left over after the full blocks only average translated atoms. Since \(mh\in[B,B+h]\), taking logarithms gives (1).

## Every signing of the same Salem interval

Let \(\beta=e^h\) be a positive Salem number, \(\varepsilon_i\in\{-1,1\}\), and take the finite list \(\varepsilon_i\beta^i\) for \(0\le i<n\). Complementing the digits on the negative sites identifies its binary support with a translate of the unsigned support. In particular its support size is at most \(\exp(nh+O_\beta(\ln(n+1)))\). Its fair collision exponent \(E_n\) is identical to the one on the unsigned list. Reversing the sites and scaling by \(e^{-nh}\) gives exactly the lengths of (1). The all-zero input and the full support bound give the opposite bound for its largest Bernoulli atom. Thus for \(q=Ch\), uniformly in the signing, the negative log peak divided by \(nh\) tends to \(\min(C,1)\) in the successive limits of large width at each fixed source and then \(h\to0\).

Write \(\Phi(z)=\max_y\sum_{I:\,\sum_{i\in I}\varepsilon_i\beta^i=y}z^{|I|}\), including every positive subset in this signed list. It is \((1+z)^n\) times the largest atom at Bernoulli parameter \(z/(1+z)\). In particular, (1) with \(z=h\) gives
\[
 0\le\frac{\ln\Phi(h)}{nh}
      \le O\!\left(\frac{\ln(2+B)}B+\frac B{nh}+h\right).                \tag{3}
\]
This estimate includes the actual zero target even when it has additional positive representations. For instance the strictly positive exponential rate of the zero dictionary at a fixed negative Salem radix, established using translates of one positive relation, is consistent with (3) after the small-\(h\) limit. [Finite dictionary and the obstruction to scalar orderings](two-prescribed-positive-targets-count-every-signing-on-a-skew-support.md)

Fix small \(0<\delta<1/2\), \(\eta=16\,2^{-1/\delta}\), and \(t=(1+\eta)h/2\). Set \(a=2/(1+\eta)>1\). The [two prescribed targets estimate, (2)](two-prescribed-positive-targets-count-every-signing-on-a-skew-support.md#a-finite-prime-test-using-only-positive-subset-sums) uses at most \(\Phi(at)^2=\Phi(h)^2\) for all signings on supports admitting a skew orientation with at most \(\delta\) of their occupied sites negative. By (3), this costs \(o(nh)\) in the successive limits. The remaining normalized log cost is at most
\[
 (1+\eta)\left(\frac{1+\eta}2\right)^{(1-\delta)/\delta}
                       =(2+o_{\delta\to0}(1))2^{-1/\delta}.               \tag{4}
\]
At \(\beta\) and at \(-\beta\) this implies \(\liminf_{h\to0}h Q_\delta\ge2/(1+2\eta)\), where \(Q_\delta\) is the normalized base counting primitive templates with more than a \(\delta\) fraction of each sign. Indeed, the [primitive encoding and fair comparison](how-many-positive-and-negative-sites-a-slow-salem-relation-needs.md#comparing-with-the-number-of-all-returns) use only the actual signed group. At \(-\beta\), translation of the original exponent list still scales every term by one common nonzero scalar. The factor \((-1)^i\) gives a bijection of signed words, preserving their support and primitiveness, with those at \(\beta\). Hence the fixed-arity upper estimates for the unrestricted primitive counts also transfer. If \(h Q_\delta\le2/(1+2\eta)\), the primitive tail in that comparison divided by \(nh\) vanishes; (4) is less than \(\eta/2\) for small \(\delta\), whereas the full return polynomial costs at least \(\eta-O(h)\) in these units.

There is a finite-list version for *any* prescribed sign sequence. Let \(N_{n,s}(\varepsilon)\) count the positioned, oriented primitive returns with \(s\) occupied sites meeting the two sign-density restrictions, and put \(Q_{n,\varepsilon}=\max(1,\max_{2\le s\le n}(N_{n,s}(\varepsilon)/(2n))^{1/(s-1)})\). Then
\[
           \liminf_{h\to0}\liminf_{n\to\infty}\min_{\varepsilon}
                 h Q_{n,\varepsilon}\ \ge\ \frac{2}{1+2\eta}.             \tag{5}
\]
In the finite-list comparison the primitive sum is \(\sum_s N_{n,s}(\varepsilon)t^s\). At each fixed \(s\) its coefficient is at most \(2n\) times the uniform bound on unrestricted translated primitive templates at that arity, by undoing the site signs. After normalization by \(nh\), finitely many such terms cost \(o_{h\to0}(1)\). If \(hQ_{n,\varepsilon}\le2/(1+2\eta)\), the tail from sizes \(s>S\) is \(O_\delta((tQ_{n,\varepsilon})^S)\) in these units. This proves (5) by taking \(S\) large and then \(h\) small. No translation symmetry of the specified sign pattern is used.

For every degree-one reduction of a fixed Salem source with \(h<\ln2\), at natural width \(n=\lceil\log_2 p\rceil\) sufficiently large, a nonzero native difference of binary sums has integer norm bounded by \(n^{\deg\beta}e^{(n-1)h}<p\). The same bound applies to every signing and every subsum. Thus the finite-word estimates hold simultaneously on *every* signing at these actual prime multipliers, including \(-x\) via alternating the signs. To require order above \(\sqrt p\) at the negative reduction, apply the [degree-one order count directly to \(-\beta\)](disjoint-nonzero-binary-representations-at-minus-lehmers-number.md); negating a high-order root alone need not preserve that threshold. The small-\(h\) Salem assertions are conditional on the existence of the indicated sources. Formula (1) itself requires only the displayed lengths in one normed space. It supplies a rate from that one modulus for a complex algebraic conjugate. Comparison with the *total* logarithmic Mahler measure then requires a separate relation between that total and the chosen modulus.
