# The typical time to reach one half at every prime

Put \(Q=\ln p\), and let \(K\to\infty\) be an integer digit cap such that \(\ln K=Q^{o(1)}\). For \(y\ne0\), let \(L(y)\) be the least width at which \(2^{-1}\) is obtainable by a word with digits \(0,\ldots,K\) on consecutive powers of \(y\). Let \(T(y)\) be the least width at which all residues are obtainable with those digits. For every fixed \(B>0\), at every sufficiently large prime all but \(O_B(p Q^{-B})\) multipliers satisfy
\[
 \frac{Q-(B+2)\ln Q}{\ln(K+1)}
       <L(y)\le T(y)
       \le \frac{Q}{\ln(K+1)-c_B}+O(\sqrt Q)                         \tag{1}
\]
for a constant \(c_B\). In particular both first times are \((1+o(1))\ln p/\ln(K+1)\) for these multipliers. The statement applies to the alphabet \(K=\lceil A\sqrt{\ln(2Q)}\rceil\) in the single-target criterion. No order hypothesis is needed.

There is also a pointwise consequence for a multiplier at which even one target is still missing. In the following statement assume \(K\to\infty\) with \(K=Q^{o(1)}\), as holds for that alphabet. Fix an integer \(k\ge1\) and \(C>1/\ln(k+1)\). With \(J=\lceil C Q\rceil\) and \(l=\lfloor Q/\ln Q\rfloor\), at **every** multiplier with \(K S_J(y)\ne\mathbb F_p\) the smaller digit set satisfies
\[
           |k S_{J-l}(y)|\le
             p\exp[-(1/(4k)-o(1))K\ln Q].                             \tag{2}
\]
Here \(S_j(y)\) comprises the ordinary binary subset sums on the first \(j\) powers. The number of multipliers in (2) obeys the same upper bound, with a possibly different \(o(1)\). Taking \(k=1\) tests the original binary subset sums themselves. These estimates leave open the much smaller exception count \(O(Q/\ln K)\) sufficient for Lehmer.

## Completing coverage by using a short sum of the same powers

For integers \(j\ge l\ge1\), write \(A=k S_j(y)\) and let \(M=|A|\). Choose a maximal dissociated sublist of the first \(l\) powers, with \(a\) sites. A sublist is dissociated when all of its binary sums are distinct. Every power in the \(l\)-site list has a signed representation in those \(a\) entries: adding an unselected power creates a signed relation in which it occurs. Splitting \(j\) sites into blocks of at most \(l\), and counting the coefficient possibilities in this representation, gives
\[
             a\ge \frac{\ln M}{\lceil j/l\rceil\ln(1+2kl)}.            \tag{3}
\]
In particular there are \(\binom as\) distinct nonzero dilations, each a sum of exactly \(s\) powers in the first \(l\) positions, when \(1\le s\le a\).

Let \(\mu\) be uniform on \(A\) and use the ordinary unnormalized characteristic function. Parseval gives \(\sum_\xi |\widehat\mu(\xi)|^2=p/M\). For different dilations \(e\) and fixed nonzero \(\xi\), all \(e\xi\) are different. Thus some dilation satisfies
\[
   \sum_{\xi\ne0}|\widehat\mu(\xi)|^2|\widehat\mu(e\xi)|^2
                   \le (p/M)^2/\binom as.
\]
When the right side is strictly below one, the sum of four independent samples with laws \(\mu,\mu,e\mu,e\mu\) has positive probability at every residue by Fourier inversion. Each outcome uses at most \(j+l\) positions and digits between zero and \((2+2s)k\), since \(e\) uses exactly \(s\) coefficients equal to one. This implication is deterministic at each prime and at each chosen multiplier.

For example let
\[
       a_0=\left\lfloor\frac{Q}{2\lceil j/l\rceil\ln(1+2kl)}\right\rfloor,
       \qquad V=\binom{a_0}{s}\quad (1\le s\le a_0).
\]
One has \(V<p\) since \(V\le 2^{a_0}\). If \(M>p/\sqrt V\) then \(M>\sqrt p\), so (3) gives \(a\ge a_0\) and the Fourier bound is strictly below one. A missed target at width \(j+l\) and cap \(K\ge(2+2s)k\) therefore forces \(M\le p/\sqrt V\). This step also applies to support sets where the digit representations have unequal multiplicities.

## Counting the exceptions

Let \(c_j(y)\) be the collision probability of two independent words with independent uniform digits between zero and \(k\). At a prime with \(k<p\),
\[
                     \sum_{y\ne0} c_j(y)\le p(k+1)^{-j}+j .
\]
The two words coincide in every digit with probability \((k+1)^{-j}\). Every other difference is a nonzero polynomial modulo \(p\) with at most \(j-1\) roots. Since \(c_j(y)\ge1/M\), the previous section bounds the number of multipliers missing any target by
\[
                  \frac{p}{\sqrt V}\,[p(k+1)^{-j}+j].                 \tag{4}
\]
An earlier result obtains binary pointwise mixing after a constant number of additional full blocks from a near-optimal collision probability. Here the extra width is one short window and the digits of the actual positive words pay for the dilations. [Binary Fourier mixing from a collision bound](from-one-fair-collision-bound-to-logarithmic-pointwise-mixing.md)

For (1) take \(l=\lfloor\sqrt Q\rfloor\), a fixed integer \(s>4(B+2)\), \(k=\lfloor K/(2+2s)\rfloor\) and \(j=\lceil Q/\ln(k+1)\rceil\). We have \(j\ge l\) eventually, and \(a_0\ge Q^{1/2-o(1)}\) by (3), using \(\ln K=Q^{o(1)}\). Thus (4) costs \(O_B(pQ^{-B})\) points. The resulting upper time has the stated bound by choosing \(c_B>\ln(2+2s)\) and allowing for rounding. For the lower time let \(j_-\) be the floor of the left side of (1). Each digit polynomial \(U\) of width \(j_-\) can hit \(2^{-1}\) at at most \(j_-\) multipliers: the polynomial \(2U-1\) is nonzero modulo \(p\), including for constant words since \(2K+1<p\). Summing this over the \((K+1)^{j_-}\) words costs \(O_B(pQ^{-B-1})\) points. A first hit later than that integer is strictly later than the real threshold in (1).

For (2) take \(j=J-l\), \(s=\lfloor K/(2k)\rfloor-1\). Then \(p(k+1)^{-j}=o(1)\), \(a_0\gg_{C,k} Q/(\ln Q)^2\) and \(s=Q^{o(1)}\). From \(\binom{a_0}{s}\ge(a_0/s)^s\) one gets \(\ln V\ge(1/(2k)-o(1))K\ln Q\). The pointwise bound follows, and the factor \(O(Q)\) in (4) is absorbed in the error of the exponent since \(K\to\infty\).
