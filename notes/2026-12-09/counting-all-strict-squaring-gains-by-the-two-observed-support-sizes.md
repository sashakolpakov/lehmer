# Counting all strict squaring gains by the two observed support sizes

Let \(p\) be an odd prime, \(q=\ln p\), and \(n=2\lceil(\log_2p)/2\rceil\). For \(x\in\mathbb F_p^\times\), let \(S_n(x)\) be the set of subset sums of the indexed powers \(1,x,\ldots,x^{n-1}\). Write \(U=S_n(x)\), \(V=S_n(x^2)\), and
\[
       u=\frac{\ln |U|}{q},\qquad D=\ln\frac{|U|^2}{|V|}.
\]
For every real \(t\ge0\), every prime and all multiplicative orders combined, one has an absolute \(C\) such that
\[
     N_p(t)=\#\{x:|V|>|U|,\ uD\le t\}\ \le\ \exp(C(1+t)).             \tag{1}
\]
In particular at most \(O(\ln p)\) strict increases satisfy \(uD\le c\ln\ln p\) for an absolute \(c>0\). The test requires just the two cardinalities in the prime cycle. For fixed \(B\), this proves the logarithmic count for *every* strict increase with \(D\le B\ln n\) and \(|U|\le p^\eta\), provided \(B\eta\) is a sufficiently small absolute constant. There is no condition on the roots of a recovered polynomial.

## Small values of the product

Strict increase gives \(0<D<uq\), since \(U=A+xA,\ V=A+x^n A\) with \(A=S_{n/2}(x^2)\), and the first projection has more than \(|A|\) elements. Thus \(D^2\le tq\). First take \(t\le\ln^2(2q)\) and \(p\) sufficiently large. The all-prime exact inverse recovers a nontorsion irreducible unit polynomial \(P\) marked at \(x\), with degree \(d\ll D\) and log measure \(H<\ln2\). The original binary partition at \(x\) agrees with the partition at a complex root of \(P\). The reconstructed-height bound gives
\[
 (n-1)H\le uq+O\big(d\ln(2n)+D\sqrt d\,\ln(2d)\big).
\]
The additive error after division by \(n-1\) is \(O(q^{-1/4}\ln^3(2q))\) uniformly here. Dobrowolski's bound gives \(H\gg(\ln(2q))^{-3}\) for all these nontorsion degrees, with bounded degrees covered by finiteness. Absorbing the error yields \(H\ll u\). Hence \(dH\ll t\). [Exact inverse and reconstructed height](how-many-near-unit-conjugates-a-nearly-squared-binary-support-can-have.md) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

At each degree \(d\), Dubickas and Konyagin bound the number of polynomials with \(H\le h\) by \(\exp(O(1+dh+\sqrt d))\) for bounded \(h\). Take \(h=\min(\ln 2,Ct/d)\). Dobrowolski also gives \(H\gg1/\sqrt d\), so every occupied degree is \(O((1+t)^2)\) and its square root is \(O(1+t)\). Summing over the degrees and counting at most \(d\) field roots per polynomial gives (1). This argument counts one catalogue shared by all the support sizes. [Dubickas and Konyagin, inequality (5)](https://doi.org/10.4064/aa-86-4-325-342)

## Larger values of the product

Let \(t>\ln^2(2q)\). If \(D>a q\) for a fixed sufficiently small absolute \(a>0\), then \(t\ge uD>a^2q\) and the field size suffices. Assume \(D\le a q\). For \(u<1/8\), apply the first-projection inverse with \(\kappa=D/(uq)<1\). It gives a marked irreducible unit polynomial of degree \(d\ll D\). Each nontorsion label satisfies \(H\ll u\). [First-projection inverse, (2)](how-the-first-projection-controls-the-degree-at-every-prime.md)

For \(u\ge1/8\) we give the argument for a bounded height. The mixed-doubling estimate gives \(|kU|\le k^R|U|\) for \(R=\lceil C_0D\rceil\). Put \(w=q/(64R)\). Choose \(a\) small so that \(w>4\) and \(n\ge4\lfloor q/w\rfloor+6\). In the stationary lattice construction, if *any* prefix of width \(i\le n\) has full-rank minimizing sublattice, the largest atom of its independent uniform \(M_0\)-digit sum is at most
\[
            p^{-1}\exp(2i\sqrt{2A_0e^w/M_0}).
\]
With \(M_0=\lceil C_1 e^w\rceil\) and \(C_1\) an absolute large constant, the prefix support would have at least \(p^{3/4}\) elements. Padding by zeros puts this entire support in \((M_0-1)U\), while
\[
     \ln |(M_0-1)U|\le(q+D)/2+q/64+R\ln(2C_1)<3q/4.
\]
Here \(2\ln |U|\le q+D\), and \(a\) can be decreased after fixing \(C_1\). Thus all prefix minimizers have positive codimension. The stationary determinant inequality now supplies a primitive integral \(G\) vanishing at \(x\), with nonzero endpoints and \(1\le\deg G\le j\le64R\), satisfying
\[
                   (n-2j-1)\ln M(G)+wj\le q.
\]
Since \(n\ln2\ge q\) and \(wj>(2j+1)\ln2\), \(M(G)<2\). A monic irreducible factor marked at \(x\) has \(d\ll D\) and \(H<\ln2\ll u\). Only the full-rank exclusion above changes in the cited determinant argument. [Prefix atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Stationary determinant, (4)](the-digit-alphabet-needed-to-cover-every-multiplier-above-an-order-cutoff.md#a-cube-covering-bound-in-the-finite-inverse)

In both support ranges the nontorsion labels again satisfy \(dH\ll t\) with an absolute upper bound on \(H\). The same degreewise count applies with this upper bound. A cyclotomic factor can now occur, but its order \(s\) satisfies \(\varphi(s)=d\ll q\). Since \(s\le2\varphi(s)^2\), even the sum of the degrees of all these factors is \(O((1+q)^4)\), absorbed by (1) in the present range of \(t\). Enlarging \(C\) handles bounded primes.

## What a bounded value of the product detects

Fix \(t\). All marks counted by \(N_p(t)\) at sufficiently large primes belong to the reductions of a fixed finite set of nontorsion unit polynomials. In fact, after dropping members that occur only at bounded primes, each remaining polynomial has **no conjugate on the unit circle**, has \(1<M(P)<\sqrt2\), and satisfies
\[
        s(\alpha)=\ln M(P),\qquad s(\alpha^2)=2\ln M(P),
        \qquad s(z)=\lim_{j\to\infty}j^{-1}\ln |S_j(z)|
\]
in characteristic zero. To see this, the first part of the proof gives \(dH\ll t\), finitely many choices, and \(H\ll u\). Each fixed survivor has \(H>0\), so \(D\le t/u\) is bounded. Exact source lifting bounds the native defect above by \(D\), even before lifting at the square. Along an unbounded sequence of widths, the fixed-unit loss alternatives force the two entropy equalities and exclude even a single unit-circle conjugate. The bound \(2\ln|U|\le q+D\), divided by \(n\), yields \(2H\le\ln2\). The Mahler measure of a unit is an algebraic unit, being a signed product of conjugates, so it cannot equal \(\sqrt2\). Both native partitions are consequently faithful at every sufficiently large reduction of each survivor, by the norm bounds \(n^d M(P)^{2n}<p\). [Fixed-unit loss alternatives](how-many-near-unit-conjugates-a-nearly-squared-binary-support-can-have.md#the-possible-loss-rates-for-a-fixed-unit)

Conversely any fixed nontorsion unit with these two entropy equalities, no conjugate of modulus one, and \(M(P)<\sqrt2\), yields strict increases of bounded \(uD\) at all sufficiently large primes where it has a root. The native defect is bounded by the fixed-unit alternatives, the two growth rates are positive and distinct, and the same norm argument transfers the counts. The bound on \(uD\) in this converse can depend on the polynomial.

For \(s>C\), (1) gives a uniformly convergent counting sum. Precisely,
\[
 \sup_p\sum_{\substack{x:\ |V|>|U|\\uD>T}}e^{-s uD}
                 \ll_s e^{-(s-C)T}\qquad (T\ge0).
\]
Partition the tail into intervals of length one and apply (1) at their upper ends. Thus at any fixed absolute precision this weighted count is exhausted, at large primes, by finitely many polynomials of the preceding type.

The conjecture requires control at fixed relative loss \(D\le\kappa uq\) and a fixed small support exponent. This permits \(uD\) to grow proportionally to \(q\). More precisely, if the gap fails, the previously constructed positive-density families still have more than \(Kq\) marks in the original support window even after imposing the additional lower bound \(uD>c\ln q\), for each fixed \(K\). Indeed start with \((K+O(1))q\) marks and subtract the \(O(q)\) covered by (1). [Prime quantifiers for the relative-loss test](two-projections-of-the-same-binary-square-in-the-prime-field.md)
