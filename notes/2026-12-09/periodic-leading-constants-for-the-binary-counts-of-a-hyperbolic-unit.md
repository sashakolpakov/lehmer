# Periodic leading constants for the binary counts of a hyperbolic unit

For an algebraic unit \(\alpha\) let \(Y_n(\alpha)\) be the number of distinct values of the binary polynomials of degree below \(n\) at \(\alpha\), allowing leading zeros. Write \(s(\alpha)=\lim_n n^{-1}\ln Y_n(\alpha)\), which exists by subadditivity, and call \(\alpha\) hyperbolic if none of its conjugates has modulus one. For every such unit the sequence \(Y_n(\alpha)\) has a rational generating function computable from its minimal polynomial.

For every hyperbolic unit put \(\Lambda=\exp s(\alpha)\) and write \(M\) for its Mahler measure. Then \(\Lambda\) is a positive real algebraic integer. There exist an integer \(h\ge1\), real algebraic numbers \(c_0,\ldots,c_{h-1}\ge1\), and \(\epsilon>0\), all depending on \(\alpha\), such that
\[
            Y_n(\alpha)=\Lambda^n\big(c_{n\bmod h}+O_\alpha(e^{-\epsilon n})\big).       \tag{1}
\]
In particular a fixed label from the bounded squaring-score classification has explicit limiting scores in finitely many width classes, at every sufficiently large prime admitting a root. [Counting strict squaring gains](counting-all-strict-squaring-gains-by-the-two-observed-support-sizes.md)

## Counting one representative per endpoint

Read a pair of binary words synchronously from highest to lowest exponent. Start a carry at zero and update \(v\mapsto\alpha v+a-b\) at the digit pair \((a,b)\). If both words give the same value, the final carry is zero. At any intermediate point on such a path and any embedded root \(z\), the carry coordinate satisfies
\[
 |v(z)|\le
 \begin{cases}
    (1-|z|)^{-1},& |z|<1,\\
    (|z|-1)^{-1},& |z|>1 .
 \end{cases}
\]
The first bound sums the processed digits. For the second, solve for the carry from the remaining digits and the final value zero. The power order \(\mathbb Z[\alpha]\) is a lattice under its real embeddings and one representative of each complex pair, so this box contains only finitely many carries. A computable integer box of power-basis coefficients containing them all comes from any certified upper bound on the inverse embedding matrix and outward rational bounds on these radii. Retaining all carries in that larger box and rejecting transitions outside it gives a finite automaton for equality, with both initial and accepting state zero. Any accepted word pair gives equality by the recurrence itself. [Finite carry construction and effective bounds](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-density-of-dissociated-powers-from-a-finite-carry-graph.md)

To recognize the binary words that are **not** the least in their endpoint class, guess the bits of a second word of the same length, and store one additional three-valued state recording the lexicographic comparison. Accept exactly when the second word is smaller and the carry is zero at the end. Determinizing this finite automaton and complementing its accepting states gives precisely one word for each distinct endpoint at every width. If \(T_{ij}\) counts the labels \(0,1\) taking state \(i\) to state \(j\), the initial-state indicator \(a\) and the accepting-state indicator \(b\) give
\[
         Y_n(\alpha)=a^{\mathsf T}T^n b,\qquad
         \sum_{n\ge0}Y_n(\alpha)t^n=a^{\mathsf T}(I-tT)^{-1}b.          \tag{2}
\]
Remove states off all paths from the initial state to an accepting state. This leaves a finite nonnegative integral matrix with the same counts.

## The leading eigenvalues

Let \(K\) be the finite carry box above. A concatenated endpoint has the form \(\alpha^k h+\ell\), where \(h\) and \(\ell\) are endpoints of widths \(j\) and \(k\). Fix one representing pair \((h_0,\ell_0)\) for each such value. For every other pair representing it, the two concatenated words have equal value, so their difference \(h-h_0\) at the cut belongs to \(K\). This difference determines the pair, since \(\ell-\ell_0=-\alpha^k(h-h_0)\). Thus
\[
       |K|^{-1}Y_jY_k\ \le\ Y_{j+k}\ \le\ Y_jY_k .
\]
Iterating with blocks of length \(n\), then taking the limit in the number of blocks, gives \(\Lambda^n\le Y_n\le |K|\Lambda^n\) at every width.

Every strongly connected component of the trimmed matrix \(T\) therefore has spectral radius at most \(\Lambda\). Otherwise paths into and out of that component and the Perron–Frobenius lower bound on its return counts along multiples of its period contradict the upper bound above. At least one component has spectral radius \(\Lambda\), by the lower bound. This identifies \(\Lambda\) as an algebraic integer. The peripheral eigenvalues of each maximal component are \(\Lambda\) times roots of unity. Let \(h\) be the least common multiple of their periods. All other eigenvalues of \(T\) have modulus strictly less than \(\Lambda\). In the expansion of (2), terms from those smaller eigenvalues are \(O_\alpha(\Lambda^n e^{-\epsilon n})\) after decreasing \(\epsilon>0\) to absorb any polynomial factors. On each class \(n\bmod h\), the remaining contribution to \(Y_n/\Lambda^n\) is a polynomial in \(n\) with algebraic coefficients, by the Jordan expansion. Boundedness forces this polynomial to be constant on that class. Its limit is at least one, by the lower bound. This proves (1), including the exponential error. The finite matrix, its component periods and ordinary algebraic linear algebra compute the constants in (1).

One also has \(\Lambda\le M\). At each embedding the endpoints lie in an interval or disc of radius \(\sum_{j<n}|z|^j\ll_\alpha\max(1,|z|)^{n-1}\). Their nonzero integral differences have maximum embedding norm at least one. Packing disjoint balls of radius \(1/2\) gives \(Y_n\ll_\alpha M^n\), counting a complex radius twice in volume.

## The observed squaring score

Suppose \(\alpha\) is a nontorsion hyperbolic unit with \(1<M<\sqrt2\), \(s(\alpha)=\ln M\), and \(s(\alpha^2)=2\ln M\). Then \(M(\alpha^2)=M^2\). Indeed \(M(\alpha^2)\le M^2\) by the power-degree height identity, while the hyperbolic support upper bound at \(\alpha^2\) gives \(M(\alpha^2)\ge e^{s(\alpha^2)}=M^2\). Apply (1) to both bases, using a common multiple \(h\) of their periods and writing their respective constants as \(c_i,c'_i\). At the even natural width \(n=2\lceil(\log_2p)/2\rceil\) and any root \(x\) of the minimal polynomial modulo \(p\), put \(u=\ln Y_n(x)/\ln p\), \(D=\ln(Y_n(x)^2/Y_n(x^2))\). Then for all sufficiently large such primes
\[
 \begin{split}
     D&=\ln(c_i^2/c'_i)+O_\alpha(e^{-\epsilon n}),\\
     uD&=(\log_2 M)\ln(c_i^2/c'_i)+O_\alpha(1/n),
                    \qquad i=n\bmod h.                                  \tag{3}
 \end{split}
\]
A nonzero binary difference at either base has nonzero integral norm of absolute value at most \(n^{\deg\alpha}M^{2n}<p\) for large \(p\), since \(2\ln M<\ln2\). Hence all native counts at both bases are the actual modular counts. The first line follows from (1), and \(n=(\ln p)/\ln2+O(1)\) gives the second. For the even classes that occur, \(c_i^2/c'_i\ge4\): the even and odd lanes in characteristic zero give \(Y_n(\alpha)\ge2Y_{n/2}(\alpha^2)-1\), while consecutive halves give \(Y_n(\alpha^2)\le Y_{n/2}(\alpha^2)^2\). Let \(n\) grow in the given class. The positive rate at \(\alpha^2\) makes the two limiting cardinality exponents distinct, so these primes eventually all give strict increases.
