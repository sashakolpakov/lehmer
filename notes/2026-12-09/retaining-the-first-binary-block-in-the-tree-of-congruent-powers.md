# Retaining the first binary block in the tree of congruent powers

Let α be a nontorsion algebraic unit, d its degree, O=ℤ[α], A=S_b(α) the distinct binary endpoints on the first b consecutive sites, and v=ln(|S_{2b}(α)|/|A|). Write L=ln(b/d). At L→∞ use the grid of [congruent prime powers](fair-binary-growth-from-several-prime-directions-at-common-precision.md) at physical width b. It has m≈c√(L/ln L) distinct odd prime axes, k=8m choices per axis, and V=k^m leaves. We obtain finite-index lattices Λ_i⊂O specified below. For the uniform law on the distinct endpoints, put λ_i=max_c |A∩(c+Λ_i)|/|A|. With absolute constants,

    v + (1/V)Σ_i ln(1/λ_i) ≫ d L^{3/2}/√ln L.                            (1)

For the actual fair endpoint X_b, with Shannon entropies H_b and H_{2b}, the same construction gives

    H_{2b}−H_b + (1/V)Σ_i H(X_b mod Λ_i) ≫ d L^{3/2}/√ln L.             (2)

Every digit used to obtain the increment is in the second block. Thus a small gain at the supplied width forces anticoncentration of the first block on explicit residue classes, measured using the uniform support law in (1). A bound for v alone of order d√(L/ln L) would require more control of the residue term. Both inequalities apply to the actual prime word whenever its binary partition through 2b is faithfully represented by α. In particular this includes a marked nontorsion irreducible factor supplied by the [single-doubling inverse](what-one-slow-doubling-determines-about-all-binary-collisions.md) under its deficit and gain hypotheses. At such a prime each distinct b-site residue has exactly one native endpoint label, so the coset probabilities in (1) and (2) are defined unambiguously on the measured prime support.

## Encoding the independent first-block choices

Recall the needed pieces of the grid theorem. Each leaf i has a monic unit polynomial F_i of degree d. Its ring O_i=ℤ[T]/F_i maps by an injective additive map Θ_i to O, of full rank. The image of the residue of a common fair binary polynomial W is the actual fair endpoint on a mask of the first b sites. More explicitly, if F_i=P_{β^t}(T^e), with β=α^s, then Θ_i sends Σ_{a<e} T^a W_a(T^e) to Σ_{a<e} α^a W_a(β^t). The F_i are pairwise coprime over ℚ. Let U_i=Π_{j≠i}F_j and define

    Λ_i = α^b Θ_i((U_i mod F_i) O_i).

Multiplication by U_i is invertible over ℚ in O_i⊗ℚ, so this is a full-rank lattice. For any chosen nonempty sets A_i⊂A in respective cosets c_i+Λ_i, independent choices X_i from them have integral polynomial representatives W_i satisfying α^b Θ_i(U_i W_i mod F_i)=X_i−c_i. Choose the representatives deterministically for each possible value, with c_i chosen in the indicated coset. Then W₀=Σ_i U_i W_i reads the chosen offsets separately at the V leaves. Jointly the leaf remainders are equivalent to the root remainder, modulo Π_i F_i. Thus this root entropy for W₀ is Σ_i H(X_i).

At an internal node u, whose k child polynomials D_1,…,D_k have equal degree r_u and are congruent modulo q_u, let J_{u,j}(W) be the remainder modulo (q_u,D_1)^j. Write

    G(W) = (1/V)Σ_u k Σ_{j=1}^{k−1} H(J_{u,j}(W))/[j(j+1)].

For any integral polynomial input of finite support, the sum of the k child entropies is at least the parent entropy plus the internal-node summand above, before normalization by V. This is [equation (4) of the grid proof](fair-binary-growth-from-several-prime-directions-at-common-precision.md#one-fair-word-fills-the-required-finite-quotients). Take W₀ independent of W and apply it to W₀+W. At the root adding independent noise preserves at least the entropy of W₀. At each precision quotient the sum preserves at least the entropy of W. Adding the inequalities cancels every intermediate entropy and yields

    (1/V)Σ_i H(X_i+α^b Θ_i(W mod F_i)) ≥ (1/V)Σ_i H(X_i) + G(W).        (3)

The grid theorem supplies one fair W with G(W)≫d L^{3/2}/√ln L, entirely from the nonterminal node charges. Each output on the left of (3) lies in the actual S_{2b}. Take X_i uniform independently on largest coset fibers, whose log sizes are ln|A|+ln λ_i. This proves (1).

For (2), condition the original fair law on each possible coset c_i+Λ_i and use these laws independently for the X_i. Average (3) over independent coset choices with their actual fair masses. The right side becomes H_b−(1/V)Σ_i H(X_b mod Λ_i)+G(W). For each leaf the averaged conditional output entropy is bounded above by its unconditional entropy by concavity, and this is at most H_{2b} by adding the omitted independent sites of the second block. This proves (2).

## Cost of isolating a leaf and saturation of a previously read quotient

The divisibility condition for independent inputs comes from integral interpolation itself. If two polynomial inputs change only the ith leaf, their difference is integrally divisible by U_i, by coprimality and monicity. For each prime axis ℓ, the k−1 leaves obtained by changing only that coordinate have F_j≡F_i modulo q_ℓ=ℓ^{m+1}. These are disjoint sets of other leaves across the different axes. Therefore

    (U_i mod F_i) O_i ⊂ D_* O_i,                 D_* = Π_ℓ q_ℓ^{k−1}.

Thus scaling the *whole* leaf order by one positive integer to make independent leaf changes possible requires a multiple of D_*. On the other hand, the quotient (q_u,D_1)^j has q_u^{r_u j(j+1)/2} residue classes, by successive monic division. Its entropy bounds the exact gain in (3) at that node. The child degrees sum to Vd at each level, hence every input satisfies

    G(W) ≤ (d/2) ln D_*,                        ln D_* ≍ L^{3/2}/√ln L.  (4)

Consequently a dilation payment proportional to v times the logarithm of a common clearing integer would by itself certify at most a constant times d for v, even if all the available shared information were read.

There is also a direct limitation to subtracting the same finite readings at two widths. For an additive quotient G=(ℤ/R)^r in the grid, B complete power bases of independent fair bits give entropy deficit at most

    r ln(1+2Σ_{j≥1} exp(−4Bj²/R²)).

This is the Fourier–Hölder argument of the grid proof. Any further independent bits can increase the entropy of this quotient by at most that deficit. For a node with child degree r_u every one of its full readings J_{u,j}, j<k, is an image of ℤ[T]/(q_u^k,D_1^k), since (q_u^k,D_1^k)⊂(q_u,D_1)^j. This larger module has rank kr_u over ℤ/q_u^k. Choose the common W of length k^m d times ceil(exp(L/4)(2u)^{2(m+1)k}), where [u,2u] contains the probe primes of the grid. By taking the absolute constant in m≈c√(L/ln L) sufficiently small, the total physical width of these sites is below b/2: the grid expense in addition to exp(L/4) is exp(O(m² ln(2m))). For every node there are now at least exp(L/4) q_u^{2k} complete bases. Its individual readings have deficit at most kr_u ε_L, where ε_L=O(exp(−exp(L/4))). Summing their weights as in (3) loses at most mkd ε_L=o(d) across the whole tree. Thus (1) and (2) hold with the explicit right side

    (d/2) ln D_* − o(d).                                                  (5)

For example, if the mean log reciprocal coset mass is at most (d/2)ln D_*−ηd√(L/ln L) for fixed η>0, then v≥(η−o(1))d√(L/ln L) at the supplied width. The same finite readings in this grid are already within o(d) in total of their maximum available charge after the first half-window. Subtracting their entropies at two later widths can therefore recover only o(d).

## A source and prime check on an additive gain above height

At every native unit the [block chain and atom estimate](what-one-slow-doubling-determines-about-all-binary-collisions.md#degree-measure-and-order) give v≥b I(ln M(α))/4. Thus a sequence violating v≫d√(L/ln L) must itself have ln M(α)=o(exp(−L)√(L/ln L)). At such a sequence the grid bound at b and the [Gram determinant upper bound](../../solved-conjectures/research/lehmer-mahler-measure/how-soon-even-and-odd-binary-powers-have-a-crossing-collision.md#comparing-the-full-word-with-its-two-lanes) give

    ln(d/|disc P_α|^{1/d}) ≫ L^{3/2}/√ln L.

Indeed E_b≤b ln M(α)+(d/2)[L+ln(d/|disc P_α|^{1/d})]+O(d). This gives a separate sufficient regime at the supplied width. If the discriminant deficit is at most c L^{3/2}/√ln L for small enough absolute c, the same inequalities force b ln M(α)≫d L^{3/2}/√ln L. For ln M(α)≤1 the atom rate is bounded below by an absolute multiple of ln M(α), and for larger measure it is bounded below by a positive constant. Hence v≫d L^{3/2}/√ln L in this regime. These conclusions also hold at a prime with the stated full 2b-site lift.

A stronger, additive interpretation at the true height slope does fail even at fixed nontorsion sources. For any fixed Salem β less than the plastic number, [the native support count](../../solved-conjectures/research/lehmer-mahler-measure/how-many-binary-subset-sums-does-a-small-salem-number-have.md) gives ln|S_b(β)|=b ln β+(d−2)ln b+O_β(1). Consequently v=b ln β+O_β(1), while d√(L/ln L) diverges. This example also occurs at genuine prime reductions: take any fixed such β, 0<c<1/(2ln β), b=floor(c ln p) and a reduction x of β. A signed difference through 2b has norm at most (2b)^d exp((2b−1)ln β)<p for all large p whenever its native value is nonzero. The entire partition therefore agrees through 2b. A positive proportion of primes in every sufficiently large dyad admit such reductions of order greater than √p, by the [fixed-source order theorem](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#a-positive-proportion-at-orders-above-the-square-root). The example excludes an unbounded bonus *in addition to* b ln β. It does not decide the absolute local lower bound at moving units of small measure.

In fact both conditioning terms in (1) and (2) exceed the entire available charge (4) for this same example, at the growing grid of (5). Write H=ln β, a=ceil(ln 2/H). At every leaf, as b→∞ with β fixed,

    ln(1/λ_i) ≥ d ln D_* − O_β(1),
    H(X_b mod Λ_i) ≥ [ln 2/(aH) − o_β(1)] d ln D_*.                   (6)

The second coefficient is strictly greater than 1/2 since H<ln 2 and aH<ln 2+H. Indeed Λ_i⊂D_*O since β is a unit. Two distinct support points in one such coset have difference of absolute norm at least D_*^d. Its contracting conjugate is bounded in terms of β, and each of its d−2 neutral conjugates is bounded by b. The expanding real values in this fiber are therefore separated by at least c_β D_*^d/b^{d−2} within an interval of length O_β(β^b). The maximum coset size is at most 1+C_β β^b b^{d−2}/D_*^d. Divide by the lower support estimate and use ln D_*=O(L^{3/2})=o(b) to obtain the first line.

For the fair law choose u=floor([d ln D_*−C_β ln(2+ln D_*)]/H), with C_β sufficiently large. Then 1≤u<b and any nonzero native signed value of width u has absolute norm at most u^d exp(uH)<D_*^d. Thus distinct native values of that width remain distinct modulo D_*O and also modulo Λ_i. The sites of stride a in those u positions are binary-injective by highest-term dominance at β^a≥2. Their fair entropy modulo Λ_i is at least floor(u/a)ln 2, retained on adding the other independent sites. This proves (6), uniformly over all the leaves. The full two-block lift transfers these statements about the labeled actual endpoints and their fair probabilities to the same primes.
