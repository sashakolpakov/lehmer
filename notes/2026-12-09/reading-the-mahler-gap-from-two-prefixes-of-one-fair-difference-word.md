# Reading the Mahler gap from two prefixes of one fair difference word

Choose a prime \(p\) uniformly in \(2^{n-1}<p<2^n\) and independently draw two fair binary words. Their difference polynomial is \(W(T)=\sum_{i<n}(B_i-B_i')T^i\). For a deterministic \(k=k(n)\to\infty\) with \(k=o(n)\), let \(U\) be its prefix on the first \(k\) sites. Count a success if \(U\) is a nonzero polynomial and there is a field multiplier \(y\) such that
\[
                   U(y)=W(y)=0,\qquad \operatorname{ord}_p(y)>2k^2 .
\]
Let \(a_n\) be the probability over both the prime and the words. With \(c_j(\beta)\) the native fair collision probability at a nontorsion algebraic unit and \(e_*=\inf_\beta\lim_j-j^{-1}\ln c_j(\beta)\), one has
\[
             \lim_{n\to\infty}-\frac{\ln a_n}{n}=e_* .                 \tag{1}
\]
One obtains the same limit by drawing **just one** uniformly selected permissible root of \(U\) before reading any of the remaining bits, with no success if the list is empty. Both assertions hold also at the order cutoff \(\sqrt p\). Thus the two-prefix observable has Abel radius \(e^{e_*}\), strictly greater than one exactly when Lehmer's conjecture holds. The overlap with the characteristic-zero independent-polynomial criterion is the first polynomial's finite list of factors. The unequal prefix and suffix lengths give the exact rate at the original finite prime. [Independent-polynomial criterion](../../solved-conjectures/research/lehmer-mahler-measure/when-almost-all-signed-words-return-to-zero.md#counting-distinct-signed-words) · [Definition of the native rate, gap equivalence and prime-root norm charge](the-exponential-rate-of-the-largest-binary-collision-in-a-prime-cycle.md#two-independent-binary-differences)

### Reading a root before the suffix

Write \(W=U+T^kV\), where \(V\) is an independent fair difference of width \(N=n-k\). Freeze a nonzero \(U\), remove its initial monomial and factor over the integers. Every possible factor at a permissible root is a nontorsion monic unit factor, since a cyclotomic factor of degree below \(k\) has order at most \(2k^2\) and its roots retain their order at these primes. Writing \(P\) for one such factor, supermultiplicativity gives \(c_N(P)\le e^{-Ne_*}\). The sum of the degrees is at most \(k\). For each \(V\) with \(P\nmid V\), every additional field root of \(P\) at which \(V\) vanishes contributes \(\ln p\) to \(\ln|N(V(\beta))|\), for a root \(\beta\) of \(P\). This follows by reducing in the distinct residue ideals of the power order. The log norm is at most \((\deg P)\ln(n+1)+n\ln M(P)\). Summing over the factors of \(U\) costs at most \(k\ln(n+1)+(n/2)\ln k\), by the circle two-norm bound for the signed prefix. This bound is uniform in the frozen prefix and suffix. After division by \(\ln p\) and by the number of primes, the total cost is \(O(n^C2^{-n})\) for an absolute \(C\). Consequently
\[
                         a_n\le k e^{-(n-k)e_*}+O(n^C2^{-n}).          \tag{2}
\]

For the lower bound take any fixed nontorsion unit \(\beta\) with \(e(\beta)<\ln2\). There is a fixed nonzero signed return polynomial \(R\) at \(\beta\), since in its absence every native word would be injective. The prefix can equal this one word padded by zeros with probability at least \(c_R2^{-k}\). On a positive fraction of every sufficiently large prime dyad, \(\beta\) has a residue root \(z\) of order \(>\sqrt p\). For the smaller \(2k^2\) cutoff, ordinary Chebotarev and the norms of \(\beta^i-1\) through \(2k^2\) suffice. Given this prefix, the complete word vanishes at \(z\) whenever \(V(\beta)=0\), an event of probability \(c_{n-k}(\beta)\). Even the single-root experiment selects such a \(z\) with probability at least \(1/k\). Since \(k=o(n)\), the upper bound on the exponential cost is \(e(\beta)\). Taking fixed units arbitrarily close to \(e_*<\ln2\) and applying (2) proves (1). [High-order reduction for a fixed algebraic unit](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)

### An arbitrarily small loss from an exponential bound

Given any prescribed real function \(g(n)\to\infty\), one can choose \(k\to\infty\), \(k^2=o(n)\), so that for all sufficiently large \(n\)
\[
                        a_n\le \exp[-n/g(n)] .                          \tag{3}
\]
For example let \(k=\lfloor\min(n^{1/3},\exp(g(n)^{1/4}))\rfloor\) on the eventual range \(g(n)>1\). Dobrowolski's bound gives \(\ln M(P)\gg(\ln\ln k/\ln k)^3\) at every nontorsion factor of that prefix, with the bounded degrees included by finiteness at bounded height. The native one-step inequality then replaces \(e_*\) in (2) by \(c(\ln\ln k/\ln k)^3\) for an absolute \(c>0\). The imposed upper bound on \(\ln k\) makes this quantity much larger than \(1/g(n)\). The other cap on \(k\) makes \(n(\ln\ln k/\ln k)^3\gg\ln n\), so both the prefactor and the exceptional-prime term are absorbed. [Native one-step inequality and Dobrowolski bound](the-exponential-rate-of-the-largest-binary-collision-in-a-prime-cycle.md#two-independent-binary-differences)

The exact rate (1) holds for every choice in (3). In particular under failure of Lehmer, an Abel series of these physical return probabilities can have radius one while satisfying any one prescribed bound of the form (3) by choosing the shorter prefix accordingly. This concerns a family of observables with different prefixes.

### How far the order cutoff can be lowered

Define \(Q(k)\) as the largest order of a root of unity which is a root of some nonzero signed word on the first \(k\) sites. It is well defined for \(k\ge2\) and \(Q(k)\le2k^2\). A deterministic integer cutoff \(B_n\) with \(Q(k)\le B_n\le\sqrt{2^{n-1}}\) eventually gives (1) by the same proof. In the other direction suppose \(Q(k)=o(n)\), as holds for \(k^2=o(n)\). If \(B_n<Q(k)\) at infinitely many widths, then along those widths
\[
                          a_n(B_n)^{1/n}\longrightarrow1.               \tag{4}
\]
Indeed put \(q=Q(k)\). Force the prefix to equal one fixed width-\(k\) witness for this \(q\), at cost at most \(k\ln4\) in negative log probability. A proportion \((1+o(1))/\varphi(q)\) of primes in the dyad have \(p\equiv1\bmod q\), uniformly by Siegel–Walfisz since \(q\le2k^2\le2n^2\). Each such prime supplies a permissible root of that order; a uniformly sampled permissible prefix root hits one with probability at least \(1/k\). The suffix returns whenever its two binary words have the same numbers of ones in every residue class modulo \(q\). The probability is at least \((2+n/q)^{-q}\) by Cauchy–Schwarz on these counts. Since \(q=o(n)\), its logarithmic cost is \(o(n)\), as are the prefix and prime costs. This proves (4). Thus even infinitely sparse leakage of such orders makes the Abel radius one, independently of the Mahler gap.

There is a concrete linear obstruction. The signed polynomial \(\Phi_{30}(T)=T^8+T^7-T^5-T^4-T^3+T+1\) evaluated at \(T^j\) vanishes at a primitive \((30j)\)-th root of unity. Taking \(j=\lfloor(k-1)/8\rfloor\) gives \(Q(k)\ge(15/4)k-O(1)\). Applying the proof of (4) directly to \(q=30j\) shows that a cutoff below \(30\lfloor(k-1)/8\rfloor\) infinitely often forces radius one for every \(k=o(n)\).
