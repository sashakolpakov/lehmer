# How many parity queries recover the original binary endpoint?

Let \(a_1,\ldots,a_n\) be nonzero elements of a field of characteristic different from two, including the original powers of any nonzero multiplier in an odd prime field. On a fair binary tape the endpoint is \(X(z)=\sum_i z_i a_i\). A query can read the parity of any subset of the original bits and can depend on every previous answer. Let \(D\) be the minimum arity of a nonempty signed return on distinct sites, taking \(D=\infty\) if there is none. Write \(1/\infty=0\).

For any randomized or deterministic adaptive algorithm reporting one endpoint, let \(\epsilon\) be its error probability and \(Q\) the number of queries it uses. For every \(0<\eta\le1\),
\[
   \Pr\{Q\le n-n/D-\eta n\}\le 2^{2\lfloor1/\eta\rfloor}\epsilon .
   \tag{1}
\]
Consequently an algorithm with error tending to zero reads at least \(n-n/D-o(n)\) parities with probability tending to one. The query family can depend on all of the site values and may use unlimited offline computations.

## The largest affine space in one fiber

Write an affine set of tapes as \(z+V\), where \(V\) is a binary vector space of dimension \(k\). Each coordinate restricts to a linear form \(\gamma_i\in V^*\). Group the sites with identical nonzero forms. Up to its constant coefficient the endpoint on this affine set is the Walsh expansion
\[
    X(z+v)=\mathrm{const}
        -\tfrac12\sum_{\gamma\ne0}
          \left(\sum_{\gamma_i=\gamma}(-1)^{z_i}a_i\right)(-1)^{\gamma(v)} .
   \tag{2}
\]
Orthogonality in the given field makes all these characters linearly independent. Thus \(X\) is constant exactly when every nonempty class in (2) is a signed return with the actual signs at \(z\). The site forms span \(V^*\). In the constant case there are at least \(k\) disjoint primitive returns at \(z\), by taking one inclusion-minimal signed subsum per nonempty class. Conversely disjoint primitive returns at \(z\) can all be flipped independently. Hence the largest dimension of an affine space through \(z\) contained in its fiber equals the maximum number of disjoint flippable primitive returns at that tape. It is at most \(\lfloor n/D\rfloor\). The [rank of all flippable primitive supports](how-many-independent-primitive-returns-one-fair-binary-word-can-flip.md) can have a different scale.

This bound on a single exact leaf is attained on genuine power lists. If \(x^2=x+1\) and \(\operatorname{ord}_p(x)>2n\), then \(D=3\) for \(n\ge3\). On each consecutive triple the two patterns selecting its top site or its lower pair give the same value. They are complements. The product of these pairs, fixing any remaining sites, is an affine space of dimension \(\lfloor n/3\rfloor\) in one fiber. A parity tree can test the defining equations of this space first and finish there on all its tapes. A separate algorithm saves one query with probability \(1/4\) on each whole triple. Two parities determine which complementary pair occurred, and a third query is needed only outside the indicated pair. Such high-order golden roots occur on a positive proportion of primes in each sufficiently large dyad at \(n=\lceil\log_2p\rceil\). [Golden root order estimate](the-fair-binary-rate-forced-by-the-whole-primitive-return-spectrum.md)

## A nonconstant affine set with small error

Let \(E\) be the distinct nonzero forms with nonzero grouped coefficient in (2), \(s=|E|\) and \(r=\dim\operatorname{span} E\). Each nonempty class with a zero grouped coefficient takes at least \(D\) sites and adds at most one dimension to the span of the surviving forms. Consequently \(r\ge k-\lfloor n/D\rfloor\).

If \(r>0\), there are at most \(2\lfloor s/r\rfloor\) directions in \(V\) whose common span has the following property. For every proposed constant answer on \(z+V\), every translate of the span contains at least one tape on which the answer is wrong.

To see this, repeatedly remove a basis of \(\operatorname{span}E\) from \(E\) until the remaining forms span a proper subspace. The removed bases \(B_1,\ldots,B_t\) are disjoint and \(t\le\lfloor s/r\rfloor\). Choose \(e\in E\) outside the remaining span. One linear functional kills the remaining span and takes value one at \(e\). On the unique basis containing \(e\), choose the functional which selects only \(e\). In every other basis, the expansion of \(e\) has at least two terms because the forms in \(E\) are distinct. Choose the coordinate functionals of two different such terms. Both take value one at \(e\), and no member of this basis passes both tests. This gives at most \(2t\) tests, whose common set of ones within \(E\) is precisely \(\{e\}\). Each test extends to a linear functional on \(V^*\), given by evaluation at a direction \(h\in V\).

For each chosen direction apply the operator \((I-\tau_h)/2\) to (2), where \(\tau_h\) translates in \(V\). It preserves exactly the characters which passed its test. The result is a nonzero multiple of the character of \(e\), everywhere nonzero. A constant on a translate of the span of the directions would have all its successive differences zero there. In particular
\[
          \sup_y\Pr_{v\in V}\{X(z+v)=y\}
                 \le 1-2^{-2\lfloor s/r\rfloor}.
   \tag{3}
\]
Fix the randomness of a query algorithm. Conditional on a nonempty leaf, the tape is uniform on an affine set of dimension at least \(n-Q\), even when queries are repeated or dependent. On each leaf counted by (1) we have \(r\ge\eta n\) and \(s\le n\). Apply (3), sum over leaves and average the algorithm's randomness. The asymptotic form follows by taking \(\eta\downarrow0\) sufficiently slowly.

## At the original prime width

Suppose \(n=\lceil C\ln p\rceil\), \(\operatorname{ord}_p(x)\ge\kappa n\) and \(n^{-1}\ln|S_n(x)|\to0\), with \(C,\kappa>0\) fixed. The all-prime exclusion of signed returns of cost at most five gives \(D\ge6\) eventually. In the absence of a relation of cost six in the two exceptional families it gives \(D\ge7\). Formula (1) therefore requires at least \((5/6-o(1))n\) queries with probability tending to one for any vanishing-error algorithm, or \((6/7-o(1))n\) under the second condition. [Cost-five exclusion and cost-six exceptions](../../solved-conjectures/research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md)

Conditional on failure of Lehmer's conjecture, for each fixed integer \(D_0\ge2\) and \(0<\delta,\nu<1\), the archived original-width construction provides a positive lower proportion of primes in every sufficiently large dyad with multipliers of one order above \(p^{1-\nu}\), no signed return of arity at most \(D_0\) and \(|S_n(x)|\le p^\delta\). Here \(n=\lceil\log_2p\rceil\). Taking successive stages with \(D_0\to\infty\) and \(\delta\to0\), the true endpoint is encodable using \(o(n)\) unrestricted bits and any algorithm that reads parities of the original tape with error \(o(1)\) requires \((1-o(1))n\) such queries with probability tending to one. The positive proportion is asserted separately at each fixed stage. This gives a limit on inferring support growth from the dimension of affine pieces in actual binary fibers. [High-order words with sparse signed returns excluded](slow-binary-multipliers-without-sparse-relations-of-any-native-width.md)

## Original sites that cannot belong to a shortest flip

First, a finite improvement at the exact dimension threshold holds for any list. If \(2\le d_0\le D\) is an integer, then
\[
     \Pr\{Q<n-\lfloor n/d_0\rfloor\}\le4^{d_0-1}\epsilon .            \tag{4}
\]
Indeed there are at least \(k-r\) distinct nonempty cancelled classes in (2) and each occupies at least \(d_0\) sites. The \(s\) surviving classes occupy at least one each. Thus \(n\ge s+d_0(k-r)\). For \(k>n/d_0\) this implies \(r>0\) and \(s/r\le n/k<d_0\). Apply (3) on every such leaf.

For genuine power lists there is a strict gain beyond that threshold at a fair tape. Fix \(C,\kappa>0\) and \(d_0\ge2\). At every sufficiently large prime with \(n\le C\ln p\), \(\operatorname{ord}_p(x)\ge\kappa n\) and \(D\ge d_0\), there is \(c=c(C,\kappa,d_0)>0\) such that
\[
    \Pr\{Q\le (1-1/d_0+c)n\}\le e^{-c n}+4^{1/c}\epsilon .          \tag{5}
\]
The constant is uniform in the multiplier. In particular the slow sequences above require strictly more than \(5n/6\) queries with probability tending to one, by a fixed positive fraction of \(n\). Outside the cost-six alternatives the same conclusion holds above \(6n/7\). For every multiplier of order \(>2n\), (5) with \(d_0=3\) applies without a slowness hypothesis.

For each site \(i\), let \(N_i\) contain \(i\) and every site sharing a primitive signed return of arity at most \(d_0\) with \(i\), over all signings. The number of sites in \(N_i\) is bounded by an integer \(A=A(C,\kappa,d_0)\). Prescribe the site \(i\) and its sign. Each completion of a primitive return represents a nonzero target with no zero subsum. Apply the prescribed-sum estimate to the at most \(d_0-1\) remaining sites, splitting each exponent interval into at most \(\lceil1/\kappa\rceil+1\) parts of length at most the order when necessary. Membership \(j\in N_i\) is symmetric in \(i,j\). [Geometric prescribed-sum bound (4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md)

For \(p>(2d_0)^A\), some nonzero \(t_i\in\mathbb F_p\) sends all \(a_j\) with \(j\in N_i\) to nonzero centered representatives of absolute value \(<p/(2d_0)\). Place the \(p\) simultaneous multiples of the tuple on a unit torus of dimension \(|N_i|\), divide each coordinate into \(2d_0\) equal half-open intervals, and subtract two multiples in the same box. Prescribe the signs of the bits on \(N_i\) so all the signed representatives are positive. Under that assignment no signed sum of at most \(d_0\) such terms is zero modulo \(p\). In particular site \(i\) belongs to no flippable primitive of that size. The specified assignment occurs with probability at least \(2^{-A}\).

Changing one fair bit can affect at most \(A\) such assignment events. By bounded differences, except with probability at most \(\exp(-c_1 n)\), the number of sites satisfying them is at least \(2^{-A-1}n\), where \(c_1>0\) depends only on \(A\). Call this set of sites \(J\). A primitive return flippable at the tape has size at least \(d_0\), and one that touches \(J\) has size at least \(d_0+1\). Charge a site in \(J\) the weight \(1-1/(d_0+1)\) and all other sites weight one. Every flippable primitive has total weight at least \(d_0\). Hence at this tape at most \(n/d_0-c_2 n\) disjoint primitive returns can be flipped, with \(c_2=2^{-A-1}/[d_0(d_0+1)]\).

At a leaf containing even one such tape, the number of cancelled nonempty classes is at most this disjoint packing number. All signs in each class change together when moving within the leaf, so the distinction between cancelled and surviving classes is independent of the tape used for (2). If \(k\ge(1/d_0-c_2/2)n\), then \(r\ge c_2 n/2\). By (3), the conditional error on this entire leaf is at least \(4^{-2/c_2}\). The union of leaves containing no such tape has probability at most \(e^{-c_1 n}\). Choosing \(c\le\min(c_1,c_2/2)\) and averaging over the query algorithm proves (5).

## Entropy after a fixed set of parity measurements

Now take the original \(n=\lceil\log_2p\rceil\) sites at any odd prime. Observe the coset of any fixed \(k\)-dimensional binary subspace \(V\), using \(n-k\) parity measurements. Let \(q_V\) be the mean over these cosets of the conditional collision probability of the original endpoint. For every \(1\le k\le n\),
\[
 q_V\le B_k:=C_1\exp\!\left[-c_1\min\left\{\sqrt{k}\ln(2k),
            \frac{k}{\lceil n/\operatorname{ord}_p(x)\rceil}\right\}\right]
 \tag{6}
\]
with absolute \(C_1,c_1>0\). In particular at order at least \(\kappa n\), every set of nonadaptive parities leaving \(k\to\infty\) free dimensions has vanishing probability of recovering the endpoint. The residual conditional Shannon entropy is at least \(-\ln q_V\), by comparing each conditional entropy to its collision entropy and applying Jensen.

Let \(Z\) be the fair tape and \(W\) independently uniform in \(V\). Conditional on the observed coset, \(Z,Z+W\) are independent uniform tapes in it. Given \(W\), their endpoint difference is a sum of independent fair signs on \(I=\operatorname{supp}W\). This supplies the exact identity
\[
              q_V=\mathbb E_W\,\Pr\left\{\sum_{i\in I}\pm x^i=0\right\}.
\]
If \(m=|I|>0\), the probability on the right is an atom of the ordinary binary sum on \(I\), since two is invertible. It is at most the square root of that word's collision probability. At least \(m/\lceil n/\operatorname{ord}_p(x)\rceil\) distinct residues occur on the mask. Apply the all-prime bound for its collision entropy. On any information set of \(V\), the \(k\) bits of \(W\) are independent and fair. Consequently \(m<k/4\) costs \(e^{-c k}\); the complementary masks give (6). [Original-site bound by mask size and distinct residues](counting-subset-sums-by-the-number-of-sites-and-distinct-residues.md)

This also limits algorithms using a small family of terminal parity spaces. Suppose a family of at most \(M\) distinct subspaces, each of dimension at least \(k\), contains the direction spaces of some leaves of an adaptive algorithm. Let each such leaf report a list of at most \(L\) possible endpoints. Then
\[
       \Pr\{\text{one of these leaves is used and its list succeeds}\}
                    \le \sqrt{ML B_k}.                                \tag{7}
\]
Fix one terminal direction \(V\). The leaves with this direction are disjoint whole cosets, of combined probability \(p_V\). On any one coset the list mass is at most the square root of \(L\) times its conditional collision probability, with both factors under the square root. Cauchy–Schwarz on the selected cosets gives a contribution at most \(\sqrt{p_V L q_V}\). Sum over \(V\) and use \(\sum p_V\le1\). Randomized choices of the query family obey the same bound if the given count holds for each fixed choice of algorithmic randomness.

At the high-order golden roots above, (6) improves to \(q_V\le [(1+2^{-1/2})/2]^k\) for all sufficiently large primes and all \(V\). At \(\phi=(1+\sqrt5)/2\), any sites of the same parity are dissociated since \(\phi^2>2\). Every signed word on the original interval is faithful after reduction at any root: its nonzero integral norm has magnitude at most \(n^2\phi^{n-1}<p\). Given \(I\), condition on all signs outside a larger of its two parity classes. At most one assignment on that class can hit zero, so the atom is at most \(2^{-m/2}\). Average using just the \(k\) independent bits on an information set. By comparison the adaptive triple algorithm uses only \((11/12+o(1))n\) queries with probability tending to one, with no error on any input. The number of queries it saves is binomial on \(\lfloor n/3\rfloor\) independent trials of success probability \(1/4\). Formula (7) at these same roots requires exponentially many distinct terminal direction spaces for any algorithm saving a positive fraction of the queries with positive probability of success on those leaves.
