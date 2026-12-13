# How additive doubling in one shuffled power list measures its dissociated rank

At an odd prime \(p\), take a nonzero \(x\) and the list \(a_i=x^i\), \(0\le i<n\). For a set \(J\) of labeled sites write \(S_J\) for its binary subset sums in \(\mathbb F_p\). Write \(b\) for the maximum number of original sites on which every binary sum is distinct. Independently of any relation between the order and \(n\), there are absolute \(c,c_0>0\) with the following property. Order the sites by a uniform permutation, write \(J_m\) for its first \(m\) sites, and define
\[
     L_m=\ln\frac{|S_{J_m}+S_{J_m}|}{|S_{J_m}|}.
\]
For all sufficiently large \(b\),
\[
  \Pr\!\left(c b\le\max_{0\le m\le n}L_m\le b\ln2\right)
                    \ge1-e^{-c b}.                                     \tag{1}
\]
The upper bound holds in every order. The lower bound already holds at the deterministic width \(m=\lfloor c_0 b\rfloor\) with the stated probability. At widths \(m=o(b)\) the estimate is more precise:
\[
  m\ln(3/2)-C m^2/b\ \le\ \mathbb E L_m\ \le\ m\ln(3/2).             \tag{2}
\]
In particular a single shuffle gives the rank to within absolute factors by counting reachable values after one pass and after two passes on each prefix. This uses the original prime throughout. The factor \(3/2\) is the ratio for a single site with no loss from identifying digit words.

## Preserving wider digits on a random set of original sites

Fix an integer \(1\le M<p\). Count all integer coefficient words \(w\in[-M,M]^n\) with \(\sum_i w_i a_i=0\), including zero, and give each weight \(t^{|\mathrm{supp}\,w|}\). Denote the total by \(Z_M(t)\). For \(0\le t\le1/(2M)\),
\[
                      Z_M(t)\le \exp(4 M^2 n^2t^2/b).                   \tag{3}
\]
To see the role of the power list, take a largest dissociated set \(D\) and its \(2n-1\) translates \((D+h)\cap[0,n)\) of exponent sites, \(1-n\le h<n\). Each original site is covered exactly \(b\) times. Every such translate remains dissociated. For each integer \(1\le j\le M\), multiplying all its values by \(j\) preserves dissociation in the prime field. Set \(V=(2n-1)/b\). If \(\xi\) is a uniform additive frequency, Hölder's inequality on this cover gives
\[
 \mathbb E_\xi\exp\!\left(s\sum_i\cos(2\pi\xi j a_i/p)\right)
                 \le \exp(s^2 Vn/2),\qquad s\ge0.
\]
Indeed express the exponential as the geometric mean over the translates of the exponential with parameter \(sV\) on each translate. On \([-1,1]\), the exponential at parameter \(sV\) is bounded by its chord \(\cosh(sV)+u\sinh(sV)\). Its product has mean \(\cosh(sV)^{|D_h|}\) on a dissociated translate \(D_h\), because every nonconstant term integrates to zero. Now use \(\cosh t\le e^{t^2/2}\).

Orthogonality expresses \(Z_M(t)\) as the average over \(\xi\) of the product of \(1+2t\sum_{j=1}^M\cos(2\pi\xi j a_i/p)\) on all sites. The factors are nonnegative and each is bounded by the exponential of its nonconstant part. Hölder over the \(M\) harmonics and the preceding estimate at \(s=2Mt\) prove (3). [The one-harmonic estimate and deletion method](../../solved-conjectures/research/lehmer-mahler-measure/randomly-selecting-geometric-powers-with-almost-no-erasures.md)

In a uniform \(m\)-subset of the sites iteratively delete the entire support of any nonzero \([-M,M]\)-relation until the remaining set has distinct sums on digits \(0,\ldots,M\). Write \(R\) for the number deleted. The deleted supports are disjoint, so their signed coefficient words add to one returning word of weight \(R\). A prescribed size-\(s\) support lies in the mask with probability at most \((m/n)^s\). Consequently, if \(m/n\le1/(4M)\),
\[
              \mathbb E 2^R\le Z_M(2m/n)\le e^{16M^2m^2/b}.            \tag{4}
\]
The same proof applies to an independent mask of density \(m/n\), allowing its actual size to vary. For fixed \(m\), the twice-used binary sites give exactly all digit words in \(\{0,1,2\}\). Thus
\[
            L_m\ge m\ln(3/2)-R\ln3\qquad(M=2).
\]
Jensen's inequality in (4) gives (2) below the stated cutoff. Above it the lower bound in (2) is trivial after enlarging \(C\), since \(b\le n\). If \(m\le c_0b\) with \(c_0\) sufficiently small, (4) and Markov give \(\Pr(R>m/8)\le e^{-c m}\). The displayed lower bound for \(L_m\) then proves the probability estimate in (1).

For completeness, the upper bounds use two discrete cube inequalities. First, \(|S_J+S_J|\le |S_J|^{\log_2 3}\), so \(L_m\le m\ln(3/2)\). Second, the binary face-count bound gives a downwards-closed family of \(|S_J|\) subsets of \(J\), each dissociated, for which \(|S_J+S_J|\le\sum_{D'}2^{|D'|}\). Since \(|D'|\le b\), this gives the universal cap in (1). [Digit-alphabet comparison (1)](../../solved-conjectures/research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md) · [Face-count bound (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-dissociation-controls-the-size-of-every-wider-digit-box.md)

## The quantifiers for the prime-field problem

One can use the following assertion as an equivalent formulation of Lehmer's conjecture. Take \(n=\lceil\log_2p\rceil\), put \(B=\max_m L_m\) for the shuffled word, and let probabilities refer only to the shuffle at the indicated multiplier. There exists \(c>0\) such that for a density-one set of primes, **each** \(x\) of order at least \(\sqrt{p/\log_2p}\) satisfies
\[
                          \Pr(B\ge cn)\ge1-e^{-cn}.                    \tag{5}
\]
A different shuffle can be used at each multiplier. One can also use the sharper exceptional-prime count: for every \(\varepsilon>0\) there is \(c_\varepsilon>0\) so that at most \(O_\varepsilon(X^\varepsilon)\) primes through \(X\) fail the corresponding test for any multiplier of order at least \(\log_2p\,\log_2\log_2\log_2p\).

Here are the implications. At a given prime, \(2^b\le |S_{[n]}|\le\sum_{i=0}^b\binom{n}{i}\). The second bound follows from Sauer–Shelah on a lexicographically least representative per endpoint: a shattered set cannot contain two different equal-sum patterns. Thus \(\ln |S_{[n]}|\ge\delta n\) forces \(b\ge c_\delta n\). Under Lehmer's conjecture, Theorem 4(c) of the finite-field formulation gives that original support bound with the stated order threshold outside \(O_\varepsilon(X^\varepsilon)\) primes for each \(\varepsilon>0\). Taking \(\varepsilon=1/2\) gives (5) by (1). Conversely, whenever the event in (5) is nonempty, the deterministic upper cap implies \(b\ln2\ge cn\) and hence \(\ln|S_{[n]}|\ge cn\). With \(\delta>0\) small in terms of \(c\), this excludes every sufficiently large \((\delta,\epsilon)\)-very bad prime satisfying (5), for every \(\epsilon>0\): at the degree \(n-1\) the binary sums already exceed \(p^\delta\). Theorem 4(b) now implies Lehmer. These are degree-at-most-\(n-1\) binary polynomials; the logarithms in the original exceptional-prime conditions are base two. [Breuillard and Varjú, definitions and Theorem 4](https://arxiv.org/html/1810.13363v2)

At every odd prime, (1) and the unconditional logarithmic-width rank bound already give \(B\gg n(\ln\ln n/\ln n)^3\) with probability at least \(1-\exp[-c n(\ln\ln n/\ln n)^3]\) when \(n=\lceil\log_2p\rceil\) and the order is at least \(n\). This falls short of (5). In the other direction, a large observed \(L_m\) is an unconditional lower bound on the absolute fair collision entropy of the **entire original list**, by (1) of the folding argument on the mask and monotonicity under convolution. At fixed small Salem sources, the unshuffled full-list doubling gain can stay bounded simultaneously over all uniform digit ranges and all reducing primes. [Every-prime rank bound](../../solved-conjectures/research/lehmer-mahler-measure/randomly-selecting-geometric-powers-with-almost-no-erasures.md#consequences-at-logarithmic-widths) · [Folding and the fixed-source distinction](how-the-original-binary-peak-controls-growth-at-every-digit-range.md)

## One prescribed prefix works simultaneously at all primes of sufficiently large rank

There are absolute constants \(A,c_*,c_3>0\) with the following property. For each sufficiently large \(n\), choose **one** uniform permutation of the \(n\) exponent sites. With probability at least \(1-n^{-10}\), the very same ordering satisfies, simultaneously at every odd prime, every nonzero multiplier, and every integer length in the indicated range,
\[
               A\ln n\le j\le c_* b
       \quad\Longrightarrow\quad L_j\ge c_3 j .                        \tag{6}
\]
In particular a dyadic-prefix scan in that ordering measures each rank \(b\ge C\ln n\) within absolute factors. The lower bound in (6) holds throughout an interval of widths.

Fix the integer \(H=256\). In this proof a block of \(m\) fresh sites succeeds if at least \(7m/8\) of them have distinct sums with every digit in \(0,\ldots,H\). Any such block in a prefix of total length \(j\le6m\) forces that entire prefix to have \(L_j\ge c_4m\). Indeed, with \(B=S_{J_j}\), one has \(|H B|\ge(H+1)^{7m/8}\), where \(H B\) is the repeated sumset. On the other hand if \(K=|B+B|/|B|\), Plünnecke's inequality gives \(|H B|\le K^H |B|\le K^H2^{6m}\). Thus \(c_4=((7/8)\ln257-6\ln2)/256>0\) works. This lets an early successful block certify ordinary binary doubling even after more sites are appended. [Plünnecke's inequality, Theorems 1.1–1.2](https://arxiv.org/abs/1101.2532)

Suppose \(u\le2m\) slots have been exposed. Conditional on them, any prescribed set of \(s\) unused sites is among the next \(m\) slots with probability at most \((m/(n-u))^s\). Use (3) for the full original list. Deleting disjoint supports of \([-H,H]\)-relations in the new block as before gives, for \(R\) the number removed and \(K_0=e^{256}\),
\[
 \mathbb E[K_0^R\mid\text{exposed slots}]
    \le Z_H(K_0m/(n-u))\le \exp(16H^2K_0^2m^2/b)
\]
provided \(u\le n/2\) and \(K_0m/(n-u)\le1/(2H)\). Take an absolute \(c_0'>0\) sufficiently small that \(m\le c_0' b\) guarantees these conditions and \(16H^2K_0^2m^2/b\le m\). Markov then bounds the probability of a failed fresh block by \(e^{-31m}\). The proof needs \(p>H\), which follows from \(2^b\le p\) at all ranks under consideration. The same conditional bound holds for every complex multiplier \(\alpha\ne0\), including torsion: average over the compact dual of the discrete additive group generated by its powers in (3). All the harmonic lists preserve dissociation there.

Fix a dyadic \(m\ge A_0\ln n\) with \(3m\le n\). Expose the first \(m\) slots. A failed first block has a nonzero integer difference polynomial on those sites with coefficients in \([-H,H]\) vanishing at the multiplier. Consider the primitive irreducible rational factors of all these nonzero word polynomials for the first mask, omitting the factor \(T\). There are at most \(n(2H+1)^m\) factors. At \(p>H\) none of their word contents can vanish, so a failed modular multiplier has a factor \(P\) with \(P(x)=0\bmod p\). Every integer word vanishing at a complex root of \(P\) is divisible by this primitive \(P\) in \(\mathbb Z[T]\), by Gauss's lemma; hence it vanishes at the marked \(x\). Thus the native binary rank of the \(n\)-site list at \(P\) is at least its modular rank.

Expose the second block of \(m\) sites. Every candidate \(P\) whose native rank is at least \(m/c_0'\) succeeds on this block except with probability at most \(e^{-31m}\) for each candidate; conjugate roots have identical word partitions. With conditional failure probability at most \(n(2H+1)^m e^{-31m}\), this succeeds for all those native factors simultaneously.

If the second block succeeds over \(P\) but fails at one of its modular roots, some \([-H,H]\)-difference \(Q\) on the second block vanishes at the modular root but is nonzero over \(P\). Otherwise the native successful submask still has every wider sum distinct at the prime. The prime divides the nonzero integer \(\mathrm{Res}(P,Q)\). There are at most \((2H+1)^m\) choices for \(Q\) on the fixed second block. Since \(P\) is a factor of a first-block word, \(M(P)\le H\sqrt m\) by Parseval and Jensen; this includes its possible nonmonic leading coefficient. Therefore
\[
        |\mathrm{Res}(P,Q)|\le(Hm)^{\deg P}M(P)^{\deg Q}\le(Hm)^{2n}.
\]
Each prime divisor has at most \(\deg P\) marked roots, by primitivity. The total number of exceptional **pairs** \((p,x)\) is at most \(C n^3\ln(Hm)(2H+1)^{2m}\), which is at most \(e^{20m}\) for large \(m\ge A_0\ln n\). This finite list depends only on the first two exposed blocks.

Expose the third block of \(m\) sites. Each remaining exceptional pair with modular rank at least \(m/c_0'\) fails on it with conditional probability at most \(e^{-31m}\). Thus the probability of any mark of that rank failing all three blocks is at most \(n(2H+1)^m e^{-31m}+e^{-11m}\). The last step tests the actual residues at primes dividing resultants.

On success, every prefix of length \(3m\le j\le\min(6m,n)\) contains a successful block for each such mark and has \(L_j\ge c_4m\). Sum the probability bounds over dyadic \(m\ge A_0\ln n\), at cost at most \(n^{-10}\) for sufficiently large absolute \(A_0\). For every \(j\) in (6), take the largest dyadic \(m\le j/3\), so \(j/6<m\le j/3\), and choose \(A,c_*\) so that \(m\ge A_0\ln n\) and \(m\le c_0' b\). This proves (6).

The result also holds for **every cyclic window** of every length in (6) in this single shuffled list. Each cyclic starting slot has the same law as the first one. A union bound over the \(n\) starting positions reduces the probability guarantee to \(1-n^{-9}\). In particular at the original binary width and order at least \(n\), every one of these windows has gain at least \(c_3j\) throughout a range extending to \(c n(\ln\ln n/\ln n)^3\), by the unconditional rank bound. This estimate allows collisions inside those windows.

The ordering can be fixed across all sufficiently large widths. Give every nonnegative exponent an independent continuous random priority and restrict the resulting total order to \([0,n)\) at each width. Its finite restrictions are uniform permutations. Since \(\sum_n n^{-9}<\infty\), almost every such priority sequence satisfies (6) eventually at every width. This proves existence of a common rule; it does not identify a specific priority sequence.

Fix any such rule. In (5) it is equivalent to require that there exist \(\theta,c>0\) such that on a density-one set of primes **at every indicated multiplier** the single prescribed mask \(J_{\lfloor\theta n\rfloor}\) satisfies
\[
       |S_{J_{\lfloor\theta n\rfloor}}+S_{J_{\lfloor\theta n\rfloor}}|
                     \ge e^{c n}|S_{J_{\lfloor\theta n\rfloor}}| .      \tag{7}
\]
Indeed a uniform binary growth exponent on those primes gives \(b\ge\delta n\) for fixed \(\delta>0\) by Sauer–Shelah. Take \(0<\theta<c_*\delta\) and apply (6). Conversely (7) gives an equally extensive lower bound for the full binary log support by the rank cap or by (1) of the carry argument. The positive constants in (7) may depend on the hypothesized uniform growth rate, and the ordering is independent of them. Proving (7) is the remaining finite-prime question.
