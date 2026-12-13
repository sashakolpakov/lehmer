# Dissociated original sites from several prime directions

Let α be a nontorsion algebraic unit of degree d, let n≥d and put L=ln(n/d). Write b for the largest number of original sites among 1,α,…,α^{n−1} whose binary sums are all distinct. The following bounds also hold for b measured on the actual powers of x in an odd prime field when n=⌈log₂p⌉, ordₚ(x)>√p and α is a marked native factor of the original slow fair word as in the [prime comparison (4)](wide-digit-independent-sites-among-original-prime-powers.md#comparing-the-larger-digits-at-the-given-residue). As L→∞, with absolute constants,

    b/d ≥ [1/(4√(3 ln 2))−o(1)] √L.                                                      (1)

If the minimal polynomial of α has the form Q(T^u) and all positive powers of a root of Q retain its degree, then

    b/d ≥ [1/(4√ln 2)−o(1)] √L.                                         (2)

This additional hypothesis always holds if α has a real conjugate. Both estimates concern a subset of the original binary sites. The uniform positive fraction of n remains open.

## A field reduction for a cube of distinct primes

Given any 2m distinct odd primes in [r,2r], r≥3 integral, one can select m of them, and find a positive integer s, so that β=α^s and e=[ℚ(α):ℚ(β)] satisfy

    s/e ≤ (2r)^{2m−1},        ℚ(β^{t_S})=ℚ(β) for every subset S.       (3)

Here t_S is the product of the selected primes in S. First strip the maximal composition from P(T)=Q(T^u), replacing α by γ=α^u. The field degree falls by exactly u, so the ratio of the total exponent to the degree drop is still one. The minimal polynomial of γ has no further pure composition.

We record what a first degree drop requires from such a γ. Let v be a product of distinct probe primes with E=ℚ(γ)=ℚ(γ^v). If a new probe ℓ makes F=ℚ(γ^{vℓ}) a proper subfield of E, write h=[E:F]≤ℓ. The value h=ℓ is impossible. Indeed (γ^ℓ)^v lies in F. The splitting field over F of T^v−γ^{vℓ} has degree dividing vφ(v): after adjoining the v-th roots of unity, its remaining Galois group injects into those roots by the quotient of two conjugates. The prime ℓ divides neither v nor φ(v). For distinct odd primes p,ℓ in this dyad, p−1 is divisible by ℓ only if p−1=ℓ, which is impossible. Thus [F(γ^ℓ):F] divides both ℓ and a number coprime to ℓ, proving γ^ℓ∈F. Since F⊂ℚ(γ^ℓ), the polynomial of γ would then be P_{γ^ℓ}(T^ℓ), contrary to normalization.

When 1<h<ℓ, put z=γ^v and y=z^ℓ∈F. Then N_{E/F}(z)^ℓ=y^h. Bézout's identity makes y an ℓ-th power in F. Thus z is an element of F times a nontrivial ℓ-th root of unity. In particular E contains a primitive ℓ-th root of unity and F does not.

Choose a maximal subset B of the 2m probes for which powering by v=t_B preserves the field E. Every subproduct of v also preserves E. If |B|≥m choose any m members and use γ as β. Otherwise choose m primes C outside B. For each ℓ∈C the field F_ℓ=ℚ(γ^{vℓ}) is proper by maximality, hence lacks a primitive ℓ-th root by the preceding calculation. The field of γ raised to the single power v t_C lies in every one of these F_ℓ. Strip a maximal pure composition once more to obtain β; its field continues to lack a primitive ℓ-th root of unity for every ℓ∈C. No subproduct of C can now lower its degree: a first drop in that subproduct would require the missing root of unity in the starting field. The cost in s/e of the single power is at most v t_C≤(2r)^{2m−1}, and both pure-composition removals preserve that ratio. This proves (3), uniformly in d and the signature.

Under the hypothesis of (2) start directly at β=α^u with s=e=u. For the real-conjugate assertion choose the real embedding and remove a maximal pure composition. If θ is the resulting real root and F=ℚ(θ^j), each conjugate of θ over F is θ times a j-th root of unity. With h=[ℚ(θ):F], its norm is θ^h times a real root of unity, so θ^h∈F and ℚ(θ^h)=F: indeed θ has degree at most h over ℚ(θ^h)⊂F and degree h already over F. Consequently its minimal polynomial is P_{θ^h}(T^h). Maximality gives h=1 for every j.

## Information shared at each prime

For each subset S put F_S(T)=P_{β^{t_S}}(T^e). These are monic integral polynomials of degree d. The absolute logarithmic Weil height of every root of F_S is t_S h(β)/e; these positive numbers distinguish the different S. Thus the F_S are pairwise coprime. For any fresh prime ℓ in our list, F_{S∪{ℓ}} is congruent to F_S modulo ℓ. Indeed the conjugates of β^{t_Sℓ} are the ℓ-th powers of all conjugates of β^{t_S}, each once, and Frobenius fixes the elementary symmetric functions modulo ℓ. Substitution of T^e preserves the congruence.

Let W have w=2^m d independent coefficients uniform on 0,…,r−1. Each leaf observes the remainder W mod F_S. At a merge, let A and B be the products for the two child subcubes. Pairing their leaves along the new coordinate shows A≡B modulo the fresh prime ℓ. Both are monic of the same degree v. Their remainders determine the joint remainder modulo AB by coprimality and Gauss's lemma. Both determine the same variable W mod (ℓ,A), whose Shannon entropy is at least v ln r by conditioning on the coefficients at sites v,…,w−1: the first v digits vary independently and distinctly modulo ℓ. The chain rule and the common variable give

    H(W mod A)+H(W mod B) ≥ H(W mod AB)+v ln r.

At every level the sum of these v over the merges is 2^{m−1}d. At the root the product degree is w, so the root remainder is W itself. Summing all inequalities gives

    2^{−m} Σ_S H(W mod F_S) ≥ d(1+m/2) ln r.                             (4)

The true native word for leaf S uses the distinct positions s t_S floor(i/e)+(i mod e), 0≤i<w. Equality of its endpoints is exactly equality of remainders: the first e powers of α are independent over ℚ(β^{t_S})=ℚ(β). The largest site is below (s/e)t_S w since e divides w and s≥e. Thus all leaf masks fit if (s/e)Π2^m≤exp L, where Π is the product of the m selected primes. Each leaf alone is measured inside the same original n-site word.

## Extracting ordinary binary independence

At a native source the wider-box and binary Sauer bounds from the [original-site argument](wide-digit-independent-sites-among-original-prime-powers.md#extracting-the-original-positions) give

    H(W mod F_S) ≤ b ln r + b ln(ew/b)                                   (5)

when b≤w; in the logarithm in (5), e denotes Euler's number. At a slow prime one adds the error B from its [projected lattice estimate (4)](wide-digit-independent-sites-among-original-prime-powers.md#comparing-the-larger-digits-at-the-given-residue), bounded by Cw[r²exp(−W₀)+exp(−c exp W₀)] with W₀≫1/h, h the normalized collision entropy. For either conclusion we may assume b≤d√L. By the full binary Sauer bound, h≤(b/n)ln(en/b)≤C exp(−L)L^{3/2}. Hence both choices below give B=o(d), uniformly in d. The same comparison applies even when the exponent s itself is large because only the largest actual site enters the lattice restriction.

For (1) let z=√(L ln2/3), r=⌊exp z⌋ and m=⌊√(L/(3ln2))−4⌋. The prime number theorem supplies 2m distinct odd primes in this dyad for all sufficiently large L. The logarithm of the required physical interval relative to d is at most 3m ln(2r)+m ln 2≤L by this choice. The lower bound in (4), divided by d, is (1/6+o(1))L. If b<d, (5) would bound the same quantity by ln r+m ln2+1+o(1), which is too small. Thus b≥d, and (4)–(5) give b/d ≥ [(1/6+o(1))L]/[ln r+m ln2+1]. This is (1).

For (2) let z=√(L ln2), r=⌊exp z⌋ and m=⌊√(L/ln2)−4⌋. The condition s/e=1 gives m ln(4r)≤L, so all masks fit. In (4) the lower bound divided by d is (1/2+o(1))L. Comparing with (5) as above gives (2). In each case the width is spent on m prime strides and the m-level cube; the wider input digits certify distinct ordinary binary sums on a subset of the original positions.

## Counting small-rank multipliers at a prime and across a dyad

Fix C>0, let n=⌈C ln p⌉ and write b=b_n(x) for the binary rank at x∈𝔽ₚ^×. There are an absolute K and constants c_C,A_C>0 such that for every sufficiently large prime and integer 1≤B≤c_C n, the number of multipliers with b≤B and ordₚ(x)>K b is at most

    exp[A_C J(n,B)],        J(n,B)=1+B²/[n√ln(n/B)].                    (6)

At a fixed width n, this bound also counts the candidate source polynomials needed across all such primes. If the order restriction is removed, one may add Σ_{j∣p−1, j≤KB} φ(j) to (6).

Indeed the [rank-sensitive source theorem and its order cutoff](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank) associate to each eligible x a monic irreducible nontorsion unit polynomial P marked at x, with H=ln M(P)≪_C B/n and native rank R=b_n(α)≤3B. The first d powers are independent, since d=deg P≤R<n. By (1), after decreasing c_C, R/d≫√ln(n/d)≫√ln(n/B). Thus d≪B/√ln(n/B). Use all monic irreducible nontorsion unit polynomials in these degree and measure bounds as the catalogue. It also includes every such polynomial with native rank at most B: degree ≥n would make all n sites independent, and the [finite-width native density bound](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md) gives H≪B/n in the remaining degrees.

Put ln T=C′_C B/n with C′_C large enough for this catalogue. At degree j its cardinality is at most exp[O(j ln T+√j)] by the uniform Dubickas–Konyagin bound. At each contributing degree, Dobrowolski's bound gives √j≪j ln T, including bounded degrees by finiteness. If D is the largest contributing degree, summing over degrees and counting at most j roots of each polynomial modulo p costs a factor at most D², absorbed in exp[O(1+D ln T)]. This proves (6), since D ln T≪_C B²/[n√ln(n/B)]. [Dubickas–Konyagin, equation (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

For X<p≤2X put n₋=⌈C ln X⌉ and take 1≤B≤c_C n₋. The union of the catalogues over the O_C(1) possible widths has size at most exp[A′_C J(n₋,B)]. Discard at most

    3^{B+1} exp[A′_C J(n₋,B)]                                           (7)

primes, increasing A′_C if necessary. At each remaining prime and every x of order greater than KB, b_n(x)≤B holds exactly when x is a root of a monic irreducible nontorsion unit P with b_n(α)≤B. At every such root the native and modular ranks agree.

For each width and catalogue member choose min(R,B+1) sites in one native dissociated set of size R. Each nonzero signed word on these sites has nonzero integral norm with logarithm at most d ln(B+1)+(n−1)H. Thus each word excludes at most O_C(J(n₋,B)) dyadic primes, by division by ln X and ln(B+1)≤B. There are fewer than 3^{B+1} words per polynomial. This proves (7). Outside the exclusions, at each root x of a catalogue member these sites give b_n(x)≥min(R,B+1), while reduction gives b_n(x)≤R. If b_n(x)≤B and ordₚ(x)>KB, the per-prime lift supplies such a member. This proves the equivalence and equality of ranks. [One native witness per source](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#one-native-witness-per-source)
