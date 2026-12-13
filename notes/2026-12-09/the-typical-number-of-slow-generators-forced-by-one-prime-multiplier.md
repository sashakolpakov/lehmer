# The typical number of slow generators forced by one prime multiplier

Let \(x\in\mathbb F_p^\times\) have order \(q\). Let \(U_q(T)\) count the unit residue classes \(k\bmod q\) such that
\[
 kv\equiv u\bmod q,\qquad 1\le u,v\le T .
\]
Take \(T\) integral. There is an absolute \(c>0\) such that for \(T_0\to\infty\), \(T_0\le\sqrt X\), outside a proportion \(O(e^{-cW})\) of primes \(X<p\le2X\),
\[
 \sup_{\substack{q\mid p-1,\ T\ge T_0\\2T^2<q}}
 \left|\frac{U_q(T)}{T^2}-\frac{1}{\zeta(2)}\frac{\varphi(q)}q\right|
 \ll e^{-cW},\qquad W=\sqrt{\ln T_0\,\ln\ln T_0}.                       \tag{1}
\]
An empty family requires no test. The [all-prime presentation count](how-many-powers-of-one-slow-multiplier-inherit-its-binary-rank.md) gives a uniform lower bound of order \(T^2/[\ln T(\ln\ln T)^2]\) and exhibits prime orders with a logarithmic loss. Formula (1) gives the coefficient at the original prime, for every order and every indicated scale at once.

At any width \(n\le q\) define \(S_n(x)\) to be the set of binary subset sums of the first \(n\) powers, starting at 1. If \(h=\ln|S_n(x)|/n\), then at least \(U_q(T)\) distinct generators \(y\) of this same order satisfy
\[
 \ln|S_n(y)|/n\le T h.                                                    \tag{2}
\]
The same assertion holds for the fair collision entropy, the Shannon entropy, and the maximal size of a dissociated sublist, compared separately with their value at \(x\).

Indeed, collinearity determines the rational slope \(u/v\) of each counted \(k\): the determinant of two presentations is divisible by \(q\) and has magnitude \(<T^2\). The involution \(k\mapsto k^{-1}\) exchanges the two halves \(u<v\) and \(u>v\). Thus at least \(U_q(T)/2\) have \(u\le v\). Divide the positions of \(y=x^k\) into their residue lanes modulo \(v\). After multiplying by a scalar the powers in any one lane are a sublist of the original \(n\) positions, since \(u\lfloor(n-1)/v\rfloor<n\). Adding the independent lanes multiplies upper bounds for support size or for the reciprocal of the fair collision, and adds bounds for entropy or rank. Reversing the physical positions gives the identical quantities at \(y^{-1}\). None of the negated exponents occur among the positive presentations since \(0<uv'+u'v\le2T^2<q\). This proves (2).

In particular one observed mark at the natural width with \(h=o(1)\) and \(q>\sqrt p\) forces (2) at \(T=\lfloor\delta/h\rfloor\) for each fixed \(\delta>0\). At a prime satisfying (1), whenever \(T\ge T_0\), the count is at least \([\varphi(q)/(q\zeta(2))-O(e^{-cW})]T^2\). One can take any diverging \(T_0\) allowed by the measured rate. The exceptional-prime bound is unconditional. A collection of exceptional starting marks concentrated on those primes is still subject to the cited all-prime estimate.

## Counting presentations with a truncated modulus

Let \(A_q(t)\) count triples \((u,v,k)\) in the definition before collinear repetitions are removed. Möbius inversion of the positive multiples of the first lattice point on each rational line gives
\[
 U_q(T)=\sum_{j\le T}\mu(j)A_q(\lfloor T/j\rfloor).
\]
The first point need not have coprime coordinates. If \(q_0\mid q\) and \((q_0,q/q_0)=1\), put \(\Delta=\sum_{\ell\mid q/q_0}1/\ell\), summed over primes. Uniformly for integral \(t\ge1\),
\[
 |A_q(t)-A_{q_0}(t)|\le2t^2\Delta,\qquad
 A_{q_0}(t)=\frac{\varphi(q_0)}{q_0}t^2+O(q_0t).                         \tag{3}
\]
For each fixed \(v\) write \(g=(v,q)\). A possible \(u\) is divisible by \(g\) and has at most \(g\) preimages, so the entire row costs at most \(t\), for either modulus. Rows with \(v\) divisible by a prime in the tail have total difference at most \(t^2\Delta\). On the other rows \(g=(v,q_0)\). Each unit solution modulo \(q_0\) extends uniquely by the Chinese remainder theorem unless \(u/g\) is divisible by a tail prime. These losses are at most \(g\sum_{\ell\mid q/q_0}\lfloor t/(g\ell)\rfloor\le t\Delta\) per row. For the second formula fix \(k\bmod q_0\) and \(v\), then count \(u\) in its residue class. This includes \(q_0=1\).

The two totient densities differ by at most \(\Delta\). Substituting (3), using \(\sum_{j\ge1}\mu(j)/j^2=1/\zeta(2)\), and allowing for floors and truncation, gives the deterministic estimate
\[
 \left|U_q(T)/T^2-\varphi(q)/(q\zeta(2))\right|
 \ll \Delta+\frac{q_0\ln(2T)}{T}.                                        \tag{4}
\]

Set \(Y=e^W\). For sufficiently large \(T_0\), \(Y\le T_0^{1/8}\). If the part of \(p-1\) supported on primes up to \(Y\), with multiplicities, exceeds \(T_0^{1/4}\), some such divisor \(d\) lies between \(T_0^{1/8}\) and \(T_0^{1/4}\). Multiply its prime factors until crossing the lower endpoint. By dyadic Brun–Titchmarsh the proportion of primes with a given such \(d\mid p-1\) is \(O(1/\varphi(d))\), since \(d\le X^{1/8}\). With \(\lambda=(\ln\ln T_0)/(4\ln Y)\) the total proportion is at most
\[
 O(1)\,T_0^{-\lambda/8}
 \prod_{\ell\le Y}\left(1+\sum_{j\ge1}\frac{\ell^{j\lambda}}{\varphi(\ell^j)}\right)
 \ll\exp[-W/32+O(Y^\lambda\ln\ln(3Y))]\ll e^{-cW}.
\]
Here \(\lambda<1/4\) eventually and \(Y^\lambda=(\ln T_0)^{1/4}\). The mean of \(\sum_{\ell\mid p-1,\ \ell>Y}1/\ell\) is \(O(1/Y+1/\sqrt X)\), by the same inequality through \(\sqrt X\) and the pointwise bound \(O(1/\sqrt X)\) beyond. Markov's inequality therefore bounds the proportion with tail exceeding \(e^{-W/2}\) by \(O(e^{-cW})\). For every remaining prime, take for \(q_0\) the part of \(q\) on primes \(\le Y\). Now (4) proves (1). [Dyadic shifted-prime divisor estimates](clearing-small-index-primes-without-losing-the-number-of-binary-generators.md)

## The lower tail of the coefficient

For any integer widths \(T=T(p)\to\infty\) with \(2T^2<p-1\), the minimum of \(U_q(T)/T^2\) over \(q\mid p-1\), \(2T^2<q\), has the same limiting distribution over prime dyads as \(U_{p-1}(T)/T^2\). This remains true if one adds \(q>\sqrt p\). Indeed \(\varphi(q)/q\ge\varphi(p-1)/(p-1)\), and the full order attains equality. Formula (1) gives convergence of their difference to zero in probability. The limiting variable and its mean are
\[
 Z=\frac1{\zeta(2)}\prod_\ell(1-1/\ell)^{B_\ell},\qquad
 \mathbb EZ=\frac1{\zeta(2)}\prod_\ell\left(1-\frac1{\ell(\ell-1)}\right),    \tag{5}
\]
where the \(B_\ell\) are independent Bernoulli variables with means \(1/(\ell-1)\). Finite sets of those divisibility events have this limiting joint law by the prime number theorem in fixed progressions and the Chinese remainder theorem. The tail has vanishing mean logarithm by the dyadic tail estimate above and its identical independent-model bound. In particular \(Z>0\) almost surely. Conditional on the infinite tail, every finite prime selection in the initial segment has a different product: the largest prime where two selections differ cannot cancel in their ratio. The largest probability of any finite selection tends to zero since \(\sum_{\ell>3}1/(\ell-1)=\infty\). Thus the distribution has no atoms.

Writing \(\gamma\) for Euler's constant, the very small coefficient has the sharp tail
\[
 \lim_{z\downarrow0} z\ln\ln\frac1{\Pr(Z<z)}=\frac{e^{-\gamma}}{\zeta(2)}.   \tag{6}
\]
To see this put \(V=\zeta(2) Z\) and fix \(0<\varepsilon<1\). At \(s\downarrow0\) require all primes through \(Y_+=\exp[(1+\varepsilon)e^{-\gamma}/s]\) to be selected. Mertens' product gives \(V<s\), and the negative logarithm of this event probability is \(O(Y_+)\) by Chebyshev's bound. For the other direction put \(k=\exp[(1-\varepsilon)e^{-\gamma}/s]\). For primes up to \(k\) bound every inverse factor by its value with \(B_\ell=1\). The remaining log moment is at most \(C\sum_{\ell>k}k/\ell^2=O(1)\). Hence
\[
 \ln\mathbb E V^{-k}\le k(\ln\ln k+\gamma+o(1))+O(1).
\]
Markov gives \(\Pr(V<s)\le\exp[k(\ln(1-\varepsilon)+o(1))]\). Sending \(\varepsilon\) to zero proves (6). The tail describes the count of these rational-power certificates. It gives an upper bound on how often an observed slow mark can force fewer actual generators by (2), without asserting that all other generators are fast.

## A lower bound at every order, including the exceptional primes

There is an absolute \(c_1>0\) such that for every \(q>2T^2\) and \(T\ge2\),
\[
 U_q(T)\ge c_1\,\frac{T^2}{\ln(2T)}.                                     \tag{7}
\]
This removes the factor \((\ln\ln T)^2\) in the denominator of the previous uniform bound. By (2), (7) also counts actual slow generators at every original prime. The construction in the [earlier arithmetic count](how-many-powers-of-one-slow-multiplier-inherit-its-binary-rank.md#keeping-the-precise-multiplicative-order) places the infimum at most \(O(T^2\ln\ln T/\ln T)\).

We record an elementary supply of integers. For all large \(T\), at least \(c_2T\) numbers \(m\le T\) are odd, squarefree, have \(\sum_{\ell\mid m}1/\ell\le C_0\), and are divisible by fewer than one quarter of the primes in every dyadic band \((Y/2,Y]\) with \(Y=2^j\ge Y_0\) and \(Y\le T\). Both constants are absolute. Indeed odd squarefree integers have positive lower density, already by deleting the multiples of the squares of odd primes from the odd numbers. The reciprocal sum has bounded mean by \(\sum_{\ell}1/\ell^2<\infty\), so \(C_0\) can be fixed large. Writing \(P_Y\) for the number of primes in a band, the mean count dividing \(m\) is at most \(2P_Y/Y\). The proportion violating the quarter restriction is at most \(8/Y\). Summing this geometric series after \(Y_0\) costs arbitrarily little. Enlarge \(Y_0\) so that \(P_Y\gg Y/\ln Y\) and \(P_Y\ge16\) throughout.

For any such \(m\) write \(m=g a\), \(g=(m,q)\). Then \(g\mid q\) is odd and squarefree and \((a,q)=1\). If \(g\) is fixed, there are at most \(T/g\) possibilities for \(m\). Whenever \(G=g\) or \(G=g\ell\mid q\) for an odd prime \(\ell\nmid g\), one has
\[
 \prod_{r\mid G,\ r\ {\rm prime}}(1-2/r)\gg1
\]
with an absolute constant, by the reciprocal bound and \(\ln(1-2/r)\ge-C/r\) for \(r\ge3\).

First consider a fixed \(g\) with at least one of the selected \(m\). Set \(Y=2^{\lfloor\log_2(T/g)\rfloor}\). If \(Y\ge Y_0\) and at least half its band primes avoid \(q\), pair each \(m=g a\) with each such prime \(\ell\) except the ones dividing \(a\). The quarter restriction leaves at least \(P_Y/4\). For each pair take the unit exponents \(k\) satisfying
\[
 \ell k\equiv a+(q/g)h\bmod q,\qquad (h,g)=1,\quad h\bmod g.
\]
There are \(\gg g\) of them. Both \(a,\ell\) are coprime to \(q\), and outside primes dividing \(g\) unit status is automatic. At each prime of the squarefree \(g\), the two unit requirements exclude at most two residues of \(h\). The positive presentation is \((u,v)=(ga,g\ell)\) inside the \(T\)-square. The reduced slope \(a/\ell\) determines both \(a,\ell\), and the exact additive order of \(\ell k-a\bmod q\) recovers \(g\), also for \(g=1\). Thus the unit exponents are distinct across every such choice. Each selected \(m\) in this case contributes \(\gg gY/\ln Y\gg T/\ln(2T)\).

Suppose instead \(Y\ge Y_0\) and at least half the band primes divide \(q\). Fix any one selected \(m\) above this \(g\). At least \(P_Y/4\) band primes divide \(q\) and do not divide \(g\). For each put \(G=g\ell\le T\) and take all unit exponents \(k=1+(q/G)h\bmod q\) with \((h,G)=1\). There are \(\gg G\) by the same two-residue bound. They have slope one, with exact additive order \(G\) of \(k-1\). Credit only the weight \(\ln\ell/\ln T\) to each such exponent for this choice of \(g,\ell\). For a fixed \(k\), \(G\) is fixed, and each possible \(\ell\mid G\) determines \(g\). Its total credit over all choices is at most \(\sum_{\ell\mid G}\ln\ell/\ln T\le1\). Meanwhile the total credit above each \(g\) is
\[
 \gg \frac{P_Y\,gY\ln Y}{\ln T}
 \gg \frac{T}{\ln T}\frac{T}{g}.
\]
This pays \(cT/\ln T\) per selected \(m\) even if all \(T/g\) possibilities occur.

Finally if \(Y<Y_0\), each such \(g\) has \(g>T/(2Y_0)\), and has at most \(2Y_0\) selected multiples. The pure fiber of order \(g\) alone gives \(\gg g\) unit exponents, distinct between different \(g\), which more than pays the required amount for large \(T\). At least one of the three cases contains a third of the \(c_2T\) selected integers, so no comparison of counts between cases is needed. Reducing the absolute constant covers bounded \(T\) and proves (7).
