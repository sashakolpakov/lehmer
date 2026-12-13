# Primitive signed returns of large arity in a cyclic prime-power group

Small binary support, high multiplicative order, exclusion of all short signed relations, and a spacing-one indecomposable return can hold simultaneously at the natural binary width in an odd cyclic group. The construction below gives the entire labeled partition. Its coefficient ring has nilpotents. The distinction is relevant to the [criterion in a prime field](a-single-radius-from-the-original-binary-partitions.md#removing-every-relation-with-a-bounded-number-of-terms), where the same four hypotheses would have consequences for Lehmer's conjecture.

Let \(M=3^N\), \(n=\lceil\log_2 M\rceil\), and choose an integer \(k\ge2\) with
\[
                 k^2\ln(2n)\le n/10.                                     \tag{1}
\]
For every sufficiently large \(N\), put \(w=\lceil N/k\rceil\). For every \(x=1+3^w a\bmod M\) with \(3\nmid a\), the following hold.

* There are \(2\cdot3^{N-w-1}\) such multipliers, all of order \(3^{N-w}\), within a factor three of \(M^{1-1/k}\).
* On the original \(n\) sites a signed difference word \(F\) vanishes at \(x\) precisely when \((T-1)^k\mid F(T)\) in \(\mathbb Z[T]\). In particular the entire binary partition is independent of the unit \(a\).
* Every nonzero signed return has at least \(2k\) occupied sites. Some indecomposable return has spacing one, where spacing is the gcd of the differences of its occupied indices. The sites of that witness lie in a window of \(O(k^2\ln(2k))\) positions, or in the original window if shorter.
* The number \(Y_n\) of distinct binary endpoints satisfies
\[
   \ln Y_n\le\sum_{i=1}^k\ln\!\left(1+\binom ni\right)
            \le \frac{k(k+1)}2\ln(2n).                                  \tag{2}
\]

To verify the partition, write \(F(T)=\sum_{i<n}c_iT^i\), \(c_i\in\{-1,0,1\}\), and \(m_j=\sum_{i<n}c_i\binom ij\). Then
\[
 F(1+3^w a)\equiv\sum_{j<k}(3^w a)^j m_j\bmod 3^N,\qquad
 |m_j|\le\binom n{j+1}\le n^k\quad (j<k).
\]
The cutoff gives \(N-(k-1)w\ge N/k-k\), and \(3^{N/k-k}>n^k\) for large \(N\) uniformly in (1). Indeed \(N\ln3>(n-1)\ln2\), while \(k^2\ln(3n)\le n/5\). The smallest available modulus among the \(k\) digits is at least \(3^{\min(w,N-(k-1)w)}=3^{N-(k-1)w}\). In a zero sum, reduce modulo \(3^w\) to obtain \(m_0=0\), then divide by \(3^w a\) in the next residue modulus using the invertibility of \(a\), and iterate. This proves \(m_j=0\) for every \(j<k\). The converse is immediate. These are precisely the first \(k\) integral Taylor coefficients at 1. For binary endpoints each \(m_j\) before taking a difference ranges from 0 to \(\binom n{j+1}\), proving (2). The order computation uses \(v_3((1+3^w a)^u-1)=w+v_3(u)\) for \(u\ge1\); cubing increases the valuation by one, while raising to any exponent coprime to three preserves it.

For a nonempty signed return the two signs occur equally often, say \(s\) times each, by \(m_0=0\). The other equations give equal power sums of the two disjoint sets of exponents in degrees 1 through \(k-1\), since the binomial polynomials are a rational basis. If \(s\le k-1\), Newton's identities give equal elementary symmetric functions through \(s\), hence identical multisets. This is impossible, and gives the arity bound \(2k\).

By (1)–(2), \(Y_n<2^n\), so a signed return exists. Choose a nonzero signed multiple of \((T-1)^k\) of least width after removing its initial monomial. Its width is at most \(n\). The same counting argument on formal Taylor coefficients at length \(m=\lceil Ck^2\ln(2k)\rceil\) gives fewer than \(2^m\) distinct vectors for large absolute \(C\), hence the other width bound. The chosen word is indecomposable: a decomposition would give two disjoint nonempty signed multiples, at least one omitting an endpoint of the full support. Its spacing is one, since a word of spacing \(g>1\) is \(T^h A(T^g)\) and its multiplicity at 1 is exactly that of \(A\), in characteristic zero. This would give a strictly shorter signed multiple. Exact agreement of the partitions preserves the witness and its indecomposability at \(x\).

For each fixed \(0<\delta<1\), take \(k=\lfloor c\sqrt{\delta n/\ln(2n)}\rfloor\) for a small absolute \(c>0\). There are then \(\gg M^{1-1/k}\) distinct multipliers of order \(\gg M^{1-1/k}>\sqrt M\), all with \(Y_n\le2^{\delta n}\), with least signed arity \(\gg\sqrt{\delta n/\ln n}\), and with an indecomposable spacing-one return. One may also let \(\delta\to0\) as long as \(\delta n/\ln n\to\infty\). This rules out an upper bound for the primitive-spacing, large-arity count from cyclicity, high order and binary entropy alone. It leaves the prime-field count open. In this example the differences between certain multiplicative roots of unity are nonunits, so the prime-field Fourier argument equating a rotational invariance with a lane constraint cannot be transported to this ring.

## Short tests that separate every high-order field multiplier

For each \(k\) there is a list of at most \(Ck^2\ln(2k)\) signed multiples of \((T-1)^k\), all of width at most \(C^2 k^4\ln^2(2k)\), such that at least one fails to vanish at **every** nonzero field element of order \(>Ck^2\ln(2k)\). The same list works over every field. Take the signed multiple \(F=\sum_{i=1}^s c_iT^{e_i}\) supplied above of width \(m\le Ck^2\ln(2k)\), with \(0=e_1<\cdots<e_s=m-1\). Use the words \(F(T^j)\) for \(1\le j\le s\). Their widths are at most \(s(m-1)+1\le m^2\). If they all vanished at \(y\), the matrix \(((y^{e_i})^j)_{1\le j,i\le s}\) would kill the sign vector. Its determinant is, up to sign, the product of the nonzero \(y^{e_i}\) and all their pairwise differences. The order hypothesis makes those bases distinct, so the matrix is invertible in every characteristic. This proves the assertion from the actual signed evaluations.

In particular, when \(C^2k^4\ln^2(2k)\le n\), the original width already contains a fixed list certifying that a high-order prime-field mark misses at least one equality of this moment partition. The certification compares these specific partitions; a different partition can still have small support and no bounded-arity return.
