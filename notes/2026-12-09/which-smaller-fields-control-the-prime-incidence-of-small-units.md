# Which smaller fields control the prime incidence of small units?

Let P range over any family of distinct monic, irreducible, reciprocal, nontorsion unit polynomials of bounded Mahler measure. Assume each is reduced: distinct conjugates have nontorsion ratio. Write d=deg P, H=ln M(P). We attach to each sufficiently large P a subfield k_P of a root field. A density calculation for the full degree d then reduces to a fixed point test in degree

    [k_P:Q] ≤ 2t,                 t ≪ H² (ln(3d))²⁶.                       (1)

In all density statements g is Haar random in the absolute Galois group G_Q, A_P means g fixes a root of P, and B_P means g fixes an embedding of k_P. Each A_P is contained in B_P. For a single source, equivalently by Chebotarev, the probabilities refer to natural densities of rational primes. Unions over infinitely many sources are treated separately below.

## Counting inside a block

Use the [independent alternating factors on minimal blocks and the two signed actions](../../solved-conjectures/research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md). The d/2 inverse pairs are partitioned into t blocks of size b. In sufficiently large degree b→∞ and t<b. The two-height bound for distinct lines in the same block implies (1), as in [the block degree estimate (AC1)](../../solved-conjectures/research/lehmer-mahler-measure/alternating-composition-factors-and-the-degree-of-block-field-measures.md#a-large-alternating-factor-in-every-reduced-normal-closure). More explicitly, two roots from different lines in one block are multiplicatively independent, have heights H/d and generate a field of degree at most 4db. Use [Pontreau, Corollary I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3).

There are two actions. For independent even sign changes take k_P to be the field of a block, i.e. the fixed field of its setwise stabilizer. Its degree is t. For signs constant on each block in the intrinsic orientation, take the field of one oriented half-block, of degree 2t. The point stabilizer is contained in the stabilizer defining k_P. In the first action call each fixed block eligible. In the second action call a fixed block eligible when its two halves are preserved individually. Thus B_P means precisely that the number F of eligible blocks is at least one.

Let L be the splitting field of P. In the first action Gal(L/Q) contains the normal subgroup N=∏(U_b⋊A_b), one factor per block, where U_b is the group of even sign changes. In the second it contains as a normal subgroup the pure permutations N=∏A_b. Indeed in the oriented action the flips are constant on blocks. A lift of the pure unsigned A_b^t defines a homomorphism to the abelian group of blockwise flips modulo the sign kernel, since these permutations preserve every block. Perfectness kills that homomorphism, giving pure lifts. Conjugation by any permitted signed permutation normalizes these subgroups. In either case the quotient embeds in a group of order at most 4ᵗt!, from the block permutation and the remaining parity or sign bits. Write E=L^N.

Condition on g|E. In each eligible block the restriction of g has a uniform parity class of permutations on b letters. In the independent-sign action its signs are also uniform subject only to their parity. All these choices are independent among the blocks, since the entire conditional law is uniform on a coset of N. Put λ=1/2 for independent flips and λ=1 for coherent signs. The number Z of fixed inverse pairs in one eligible block on which neither root is flipped satisfies

    E[binom(Z,j) | g restricted to E] = λʲ/j!           for 0≤j≤b−2.         (2)

Fix j specified letters. The proportion of either permutation parity class fixing them is 1/[b(b−1)⋯(b−j+1)], because at least two letters remain. Their specified signs in an even or odd sign class have probability 2^(−j) when signs vary. This proves (2). Two adjacent Bonferroni truncations give Pr(Z=0)=e^(−λ)+O(1/(b−3)!) uniformly. The first two nonconstant terms already give Pr(Z>0)≥λ−λ²/2≥3/8. Noneligible blocks give no fixed root. Consequently

    Pr(A_P | g restricted to E) = 1−exp(−λF)+O(t/(b−3)!),
    (3/8) 1_(B_P) ≤ Pr(A_P | g restricted to E) ≤ 1_(B_P).                (3)

In particular the prime density of a degree-one root is at least 3/(16t), since the action on the at most 2t coarse embeddings is transitive. The estimate concerns genuinely low binary endpoints whenever H is small: at a root x the n-site binary log support is ≤nH+O_P(ln(2n)), and all reductions of the fixed source have order >p^(1/2+ε(p)) outside a density-zero set for every fixed nonnegative ε(p)→0. [Fixed-source word and order bounds](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md)

## Several fields can have arbitrary intersections

Group the sources in batches by b, in order of increasing b. Each batch is finite by (1) and Northcott: with an upper bound on H and a fixed b, d=2tb≪ b(ln(3d))²⁶ bounds d. Discard the finitely many small-degree sources preceding the alternating-block theorem. Increase the lower bound on b so that all retained t satisfy 4ᵗt!<|A_b|, which follows from (1) and b=d/(2t).

For each batch first reveal g on every E of that batch and on all splitting fields from the earlier batches. Conditional on this information, the marginal action on each L in the current batch is still a full coset of its own N. To see this, none of the revealed field groups contains A_b as a composition factor. For a current E use the order bound. For earlier splitting fields the normal subgroup has only A_(b') and cyclic factors with b'<b, and the quotient has order less than |A_(b')|. The same omission persists under finite Galois composita by projecting their subdirect product one coordinate at a time: the new kernel is normal in the new coordinate. The earlier groups need not be linearly disjoint.

Now N is perfect. In the sign case the commutators [U_b,A_b] generate U_b: adding an even vector supported on a pair to its translate by a three-cycle fixing one of those letters gives a pair, and all pairs are conjugate. Thus a nontrivial quotient of N has a nonabelian composition factor, necessarily A_b. The intersection of L with the revealed compositum is normal and its group omits A_b. The quotient therefore kills N. This intersection also contains E, so it equals E. This proves the conditional assertion. Several fields in the same batch may have the very same alternating factor; we only use one marginal law after the coarse data are revealed.

Call a batch active when at least one of its B_P holds. In each active batch select its first eligible source in a fixed ordering. Its conditional success probability in A_P is at least 3/8 by (3), even given every preceding failure. Reveal the full batch before processing the next one. Stopping at successive active batches gives

    Pr(at least m active batches and no root hit) ≤ (5/8)^m.               (4)

This follows by conditioning at each of the first m active times, first for a finite horizon and then by passage to the limit. The same proof starting after any fixed batch shows that infinitely many genuine root hits occur almost surely whenever infinitely many batches are active. The converse holds pointwise. This statement allows all eligible sources in the family, including many at one block size.

In particular, with Haar probability one,

    inf{H(P):A_P holds}=0    if and only if    inf{H(P):B_P holds}=0.      (5)

Use inf ∅=∞. For each positive integer j repeat the preceding argument on the subfamily H<1/j, then intersect these probability-one conclusions. If the coarse infimum is zero, every such subfamily has infinitely many hits in distinct finite batches because the sources are nontorsion. Every finite union of A_P has the Chebotarev density of that union. Therefore the Haar probability of the event in (5) lower-bounds, for every δ>0, the lower natural prime density of the existence of an x with order >p^(1/2+ε(p)) and ln|S_n(x)|<δn at n=⌈log₂p⌉. Here use finite unions with H(P)<δ and then take their increasing union; no infinite-compositum prime equidistribution is assumed.

For example, if Salem numbers with primitive action on their inverse pairs approach one, these high-order slow primes have relative density one for each fixed δ>0. In that case every sufficiently large source has t=1. Complex conjugation fixes the two real roots and flips the unit-circle pairs, hence the independent-sign action holds. The only block is always eligible, and (5) applies to the whole sequence. For general sources the frequency of (5)'s coarse fixed point condition is still unknown. This locates a collective obstruction in small subfields without giving a uniform Mahler gap.
