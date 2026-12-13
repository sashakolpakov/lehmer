# Which orders of additive relations see the rank of a growing radical?

Fix a nontorsion unit \(\alpha\) with monic minimal polynomial \(P\), degree \(d\), Mahler measure \(1<M<2\), and \(v\) conjugates on the unit circle, counting complex conjugates separately. For a prime \(2^{n-1}<p<2^n\), take \(b\ge1\) with \(P(T^b)\) irreducible and let \(y\) be **any** root modulo \(p\). Put
\[
 t=\lfloor n/b\rfloor,\qquad D=bd,\qquad
 R(t)=\left(\frac{(2/M)^t}{t^v}\right)^{1/d}.
\]
Let \(A\subset\mathbb F_p\) consist of the subset sums on \(1,y,\ldots,y^{n-1}\). Write \(f_q(A)\) for the dimension of the real vector space of functions \(f:A\to\mathbb R\) with \(f(0)=0\) that preserve all equalities between sums of \(q\) elements, with repetitions allowed. Set \(q_0=\max(2,\|P\|_\infty)\). For constants \(c,C,t_0>0\) depending only on \(P\), if \(t\ge t_0\), then at **every** prime and root as above,
\[
 \begin{aligned}
 f_q(A)&=D &&(q_0\le q\le cR(t)/\sqrt b),\\
 f_q(A)&=0 &&(q\ge C R(t)).                                            \tag{1}
 \end{aligned}
\]
Here and below \(q\) is an integer. More sharply, for each \(1\le B\le n/t_0\), outside
\[
                    O_P\!\left(2^n\ln(2n)4^{-B}\right)                   \tag{2}
\]
primes in the dyad, **simultaneously** for all these exponents \(b\ge B\) and all their field roots, the first line of (1) holds through \(q\le cR(t)\). On that range the group representing all normalized maps, even with arbitrary abelian targets, is the additive group of \(\mathbb Z[\alpha^{1/b}]\). The zero-dimensional conclusion in the second line concerns real-valued maps. These constants stay fixed as \(b,t\) vary. In particular, one can take \(B=C_A\ln n\) with at most \(O_{P,A}(2^n n^{-A})\) exceptions. For \(b\asymp n/t\) at fixed large \(t\), a fixed increase by a seed-dependent multiplicative factor in the order suffices to take the real dimension from \(bd\) to zero.

For fixed algebraic degree the archived Freiman theorem identifies both universal groups and gives the unit-circle correction in the transition. Its constants depend on the entire minimal polynomial. Here \(P(T^b)\) can have degree proportional to the original width. The proof uses heights in the original coefficient positions throughout. [Fixed-source Freiman maps](../../solved-conjectures/research/lehmer-mahler-measure/when-all-freiman-homomorphisms-of-a-power-sum-set-become-affine.md) · [Binary and quinary words in radical lanes](../../solved-conjectures/research/lehmer-mahler-measure/binary-sums-at-power-preimages-of-a-fixed-unit.md)

## Counting distinct relations and forcing full real rank loss

On a seed window of length \(j\ge d\) the real coefficient box of height one has volume comparable, in the power order, to \(M^j j^v\). This follows by grouping disjoint blocks of \(d\) powers. The first block covers a fixed product of intervals and discs in embedding coordinates. Each successive block dilates the radii by the corresponding powers of \(|\sigma\alpha|\). Adding these product boxes gives radii comparable to \(s_\sigma(j)=\sum_{i<j}|\sigma\alpha|^i\). The full box also lies in the product with these radii. For a digit height \(q\ge C_P\), the number of distinct native values with digits in \([0,q]\) is at least \(c_P q^d M^j j^v\), and the number with digits in \([-q,q]\) is at most \(C_P q^d M^j j^v\) for \(q\ge1\). For the lower bound, a lattice point in a real word box can have its real coefficients rounded at cost \(\|P\|_1/2\) in each position by rounding the cofactor after division by \(P\). A fundamental cube in the first \(d\) basis positions costs at most another unit in each position to compare translated volume with lattice count. [Digit count and rounding, (10)](how-the-original-binary-peak-controls-growth-at-every-digit-range.md#reading-the-degree-from-the-scalar-doubling-ratio-before-modular-saturation)

Write \(\gamma^b=\alpha\). Since the composition is irreducible, \(1,\gamma,\ldots,\gamma^{b-1}\) are independent over \(\mathbb Q(\alpha)\). A signed word \(F\) of width at most \(n+1\) takes native values in \(b\) independent lanes on at most \(t+1\) sites each. Consequently at height \(q\le cR(t)\) their product count is at most
\[
                (C_P q^d M^t t^v)^b\le 2^{tb}4^{-b}
\]
after decreasing \(c\). For each nonzero native value fix one representative. The absolute norm of that value has logarithm at most \(D\ln((n+1)q)+n\ln M\), since the measure of \(P(T^b)\) is \(M\). Because \(\ln(2q)=O_P(t)\), each representative removes at most \(O_P(\ln(2n))\) dyadic primes from the assertion that the native and modular zero tests agree. At a remaining prime they agree at every reduced root. Summing the count over \(b\ge B\) gives (2).

For the first line at every prime one can exploit all \(b\) embeddings above each embedding of \(\alpha\). Write \(F(T)=\sum_{i<b} T^iF_i(T^b)\). The geometric mean of the values \(|F|\) on the \(b\)-th roots of \(\sigma\alpha\) is at most their quadratic mean, which by discrete Fourier orthogonality is
\[
       \left(\sum_{i<b}|\sigma\alpha|^{2i/b}|F_i(\sigma\alpha)|^2\right)^{1/2}
            \le \sqrt b\max(1,|\sigma\alpha|) q s_\sigma(t+1).
\]
Thus \(|N F(\gamma)|\le[C_P (\sqrt b q)^d M^t t^v]^b<p\) in the stated range. Any modular zero is a native zero. Normalized maps on \(A\) correspond to homomorphisms on \(\mathbb Z^n\) that kill the true modular coefficient relations of height \(q\). Adding occupied positions one at a time uses only two-term equalities, and every height-\(q\) relation is the difference of two sums of \(q\) binary words. All fitting shifts of \(P(T^b)\) occur at height \(q_0\) and generate the native kernel by monic division. This proves both low-order conclusions. For \(2\le q<q_0\) the real dimension is still at least \(D\) whenever the same zero tests agree.

For the collapse keep only \(N=n-D+1\) positions. Every lane has at least \(t-d\) sites. At \(q\ge C R(t)\) their joint native support with digits \([0,q]\) has size at least
\[
           [c_P q^d M^{t-d}(t-d)^v]^b>2^{(t+1)b}>p
\]
by taking \(t_0\ge 2d\) sufficiently large and \(C\) sufficiently large. Some difference \(W\) is nonzero at \(\gamma\) and vanishes at \(y\). Its \(D\) shifts through \(T^{D-1}W\) fit in the original window and keep the same height. Their native values are independent over \(\mathbb Q\), being one nonzero field element times the power basis. Together with the fitting shifts of \(P(T^b)\) they have full rank \(n\) over \(\mathbb Q\), which proves the second line of (1).

## Consequence at a fixed terminal collision threshold

Write \(c_j(\alpha)\) for the fair binary collision probability and \(r_j=c_{j+1}/c_j\). Fix \(R_0<1\) with \(1/2<R_0<M^{-1}\), and fix an arbitrary finite set of Freiman orders and any \(K>0\). Choose a fixed, sufficiently large \(t\) with \(r_t(\alpha)>R_0\) and all the prescribed orders at most \(cR(t)\). Such \(t\) occur arbitrarily late since \(c_j(\alpha)\gg_P M^{-j} j^{-v}\) by the support upper bound. If a prefix threshold \(c_n(y)\ge p^{-\delta}\) is wanted, assume \(\ln M<\delta\ln2\) and increase \(t\) until the same support bound gives \(c_j(\alpha)\ge2^{-\delta'j}\) at \(j=t,t+1\) for some \(\delta'<\delta\).

A positive proportion of primes in every sufficiently large dyad then carry more than \(Kn\) distinct multipliers of order greater than \(\sqrt p\) with exactly \(r_n(y)=r_t(\alpha)>R_0\). Each has real Freiman dimension at least \(bd>dn/(t+1)\) at **all** prescribed orders, and zero at the same fixed order \(\lceil C R(t)\rceil\). Indeed the fixed-seed splitting and short-interval sieve gives the required number of roots across irreducible \(P(T^b)\) with \(n/(t+1)<b\le n/t\). Equation (2) preserves all the signed tests through width \(n+1\) at once. The terminal bit lengthens a lane of length \(t\), giving the exact common ratio. The optional prefix bound follows by multiplying the \(b\) native lane probabilities and comparing \(2^{-\delta' n}\) to \(p^{-\delta}\). The prime proportion may depend on the seed, \(t\) and \(K\). [Splitting and the count for an arbitrary fixed multiple of the width](a-single-terminal-collision-ratio-at-each-prime.md#one-native-ratio-appears-at-more-than-any-fixed-multiple-of-the-width)

Lehmer’s degree-ten unit permits \(R_0=.85\) and \(\delta=1/3\). If Lehmer’s conjecture fails the same conclusion holds at every fixed \(R_0<1\) above one half and every \(\delta>0\), by first selecting the seed. Thus requiring large real Freiman dimension at any prescribed finite collection of orders leaves the linear-count obstruction in place. The estimates give no absolute positive collision-growth rate for all high-order multipliers.
