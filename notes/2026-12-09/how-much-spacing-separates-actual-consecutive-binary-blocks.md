# How much spacing separates actual consecutive binary blocks?

Let P be the minimal polynomial of a nontorsion algebraic unit α. Let d=deg P, H=ln M(P)>0, and let u be the number of conjugates on the unit circle, counting both members of a nonreal conjugate pair. Put

    A(P)=Σ_{z conjugate to α, |z|≠1} ln⁺(1/|1−|z||).
    A(P) ≤ 8d[ln(6d)+H].                                                (1)

Take any collection of k nonempty binary blocks on disjoint consecutive intervals with at least g unused sites between neighbors. The lengths after the first are at most b; the length of the first is unrestricted. When k=1 all decoding assertions are immediate. For k≥2, the sum determines **all distinct block endpoints** over the native order, for every choice of bits, as soon as either inequality holds:

    gH > u ln b+A(P),     or     gH > d ln(e(b+g)).                       (2)

In particular one sufficient integer gap is O(1+(d/H)ln(2+b+d/H)). When u=0, a gap O(1+(d/H)ln(2d)+d) suffices even for blocks of unbounded length. These are deterministic placements. The argument is a separation-by-gaps argument in the sense of [Lenstra, Section 2](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1999a/art.pdf#page=4). Related antecedents in the archive separate a first complete power basis from an arbitrary tail or use norm bounds on spaced basis blocks. [Guard after a full basis](../../solved-conjectures/research/lehmer-mahler-measure/shifted-binary-blocks-and-a-single-guard-after-the-full-power-basis.md#one-gap-separates-every-later-word-from-the-first-cube) · [Separated basis blocks](../../solved-conjectures/research/lehmer-mahler-measure/independent-binary-bit-masks-after-a-full-power-basis.md).

## The norm across the actual unused positions

Write two sums equal and take their last differing block endpoint. If it is the first block the equality is impossible. Otherwise let W be the nonzero signed difference of the last differing block, with its starting power divided out. Each earlier physical coefficient has absolute value at most one. At a conjugate z with r=|z|>1, the entire earlier prefix, even with all intervening gaps filled, therefore gives

    |W(z)| ≤ Σ_{j≥g+1} r^(−j) = r^(−g)/(r−1).

For r<1 its own block gives |W(z)|≤1/(1−r); for r=1 it gives |W(z)|≤b. The integer norm of W is nonzero, so 1≤|Norm W|≤exp[−gH+A(P)] b^u. For the second estimate in (2), at r=e^v>1 the finite block also gives |W(z)|≤b exp((b−1)v). If v≤1/(b+g), then exp(gv)|W(z)|≤eb. If v>1/(b+g), the earlier prefix gives exp(gv)|W(z)|≤1/(e^v−1)≤b+g. At every other place |W(z)|≤b. This proves the second alternative and the stated sufficient integer gap by taking a sufficiently large absolute constant. The same reasoning applies with unused sites within a block.

To verify (1), let P* be the monic reciprocal of P. Take the squarefree monic polynomial F=P if P=P*, and F=PP* otherwise. Its degree D is at most 2d, and ln M(F)≤2H. Its roots off the unit circle form disjoint pairs (z,w) with |z|=r>1 and w=1/conj(z). Put Δ=|z−w|=r−1/r. For 1<r≤2, both r−1 and 1−1/r are at least Δ/3. For r>2 their capped inverse gaps are at most two. Thus the product of the capped inverse radial gaps of P is at most 3^D times the square of the product of 1/Δ over pairs with Δ<1.

In the Vandermonde matrix of F, for each of these m disjoint pairs replace v(z)=(1,z,…,z^(D−1)) by (v(z)−v(w))/(z−w), retaining v(w). The changed row has Euclidean norm at most D^(3/2)r^(D−1) by the divided-difference identity. An unchanged row v(t) has norm at most √D max(1,|t|)^(D−1). Hadamard's inequality and the nonzero integer discriminant of F give

    ∏_{Δ<1} Δ^(−1) ≤ D^(D/2+m) M(F)^(D−1).

Here m≤D/2. Combining the two inequalities gives (1). This is the disjoint-pair Vandermonde argument behind the Davenport–Mahler separation bound.

## Fair words and the cost of reading the sum at the actual prime

For the native Shannon statement one can replace the first bound in (2) by

    gH > A(P)+u ln(4√(bt)),                  t≥1.                       (3)

Write J for the union of the physical sites. For u>0, at each neutral conjugate require the centered value of each later normalized block endpoint to have modulus at most 2√(bt). The real and imaginary parts are sums of independent centered fair bits, each with squared range bounded by one per site. Hoeffding's inequality and a union bound show that the probability of any failure is at most η=min(1,4(k−1)u exp(−4t)). When u=0 put η=0. Differences of two tuples meeting all these requirements now cost at most 4√(bt) at every neutral conjugate of their last differing block. The proof of (2) therefore separates all such tuples. The native conditional entropy of the endpoint tuple given its total is at most h_bin(η)+η |J| ln2 when η≤1/2. Indeed the decoder is correct on an event of probability at least 1−η, and the tuple has at most 2^|J| possible values. In particular for fixed source and fixed k, with two or more equal length-b blocks, taking t=2 ln(2b) gives native conditional entropy o(1) at gaps with gH>(u/2)ln b+O_P(ln ln(3b)). This last conclusion is a sufficient bound for decoding the fair law.

For the direct prime consequence let N=ceil(log₂ p), x∈F_p^× have order >√p, and h=−ln Pr(X_N=X_N′)/N for independent original fair words. Assume h is below the absolute smallness threshold of the archived all-mask comparison. Its integral plateau D has D(x)=0, unit leading and constant coefficients, and degree d_D. At least one irreducible factor P vanishes at x. It is nontorsion at sufficiently large p: a cyclotomic factor marked by x would have degree at least √(ord_p(x)/2), larger than d_D≤O(N). Use any such P in (2) or (3), and place the union J inside [0,N). For the total on J the archived projections give, with ε(h)=exp[−c exp(c′/h)],

    0≤E₂(total at D)−E₂(total at x)≤C min(d_D,|J|) ε(h),
    H(total at D | total at x)≤C min(d_D,|J|) ε(h).                    (4)

Here E₂ denotes minus log collision probability and the D-value is the integral polynomial remainder modulo D. For the first line this is the explicit masked comparison. For the second, apply the ordinary-word conditional entropy proof to the same restricted projection: the rank is at most min(d_D,|J|), each fair summand has its original coefficient, and the projected return lattice inherits the same bounds on all subdeterminants. [All-mask estimate (3)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md#paying-for-the-degree-of-the-selected-polynomial) · [Ordinary-word decoding (5)](../../solved-conjectures/research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md#decoding-the-native-value-of-an-ordinary-word).

The D-total determines the P-total, and the P-endpoints determine the modular endpoints. Under (2), the P-total determines its endpoint tuple. Hence the conditional Shannon entropy of the modular tuple given the modular total is bounded by the one error in (4). For collision entropy, the D-total refines the P-total, so

    E₂(modular total) ≥ Σ_i E₂(modular block i)−C min(d_D,|J|) ε(h).     (5)

Indeed the native P-total has exactly additive collision entropy and every native block refines its modular block. The number of blocks does not multiply the comparison error. Under (3), add the native error h_bin(η)+η|J| ln2 to the Shannon bound: the chain rule first reveals the D-total, and conditioning on it is at least as informative as conditioning on the P-total. The error in (4) need not tend to zero for an unrestricted moving degree. Divided by N it is at most C(d_D/N)ε(h). The deterministic spacing still consumes physical positions. No degree-independent positive rate follows.

## A sharp obstruction from two disjoint Salem blocks

Fix a Salem number 1<β<√2, of degree d and u=d−2. Its ordinary binary support satisfies |S_n(β)|≍_β β^n n^u. If the addition map on S_n(β)×β^(n+g)S_n(β) is injective, its image lies inside S_(2n+g)(β). Provided g≤n, the cardinality estimates therefore force

    g ln β ≥ u ln n−O_β(1).

For g>n the same lower bound is automatic at large n. The first inequality in (2) is sufficient for every g above u ln n/ln β+O_β(1). Thus the least integer gap giving *zero-error* addition of the two endpoint sets equals u ln n/ln β+O_β(1), without needing monotonicity in g. This lower bound concerns the full support; it does not give the same coefficient for a typical fair tuple. [Native and prime support estimate (1)](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md).

There is also an obstruction for the actual fair law at every fixed spacing. Fix an integer G≥0, and choose a finite n₀ large enough that none of g=0,…,G gives injectivity at width n₀. For each such g select two binary pattern pairs, one on each side of that gap, with the same combined sum and different endpoint tuples. Their individual block differences are nonzero algebraic integers. Outside finitely many primes, their norms are not divisible by p, so these endpoint tuples stay distinct at every root reduction of β even though the combined sums still agree.

In any two longer blocks of lengths at least n₀ use the selected pair on the last n₀ positions of the first and first n₀ positions of the second. They are a common translate in the exponent of the original witness, so its nonzero endpoint differences persist. Reveal all other bits and the class of the observed local pattern, putting the two witness patterns together and leaving all others as singletons. On the doubleton, which has probability 2^(1−2n₀), the summed scalar is constant and the endpoint tuple has two equiprobable values. Even with this additional information, the decoding error is at least 2^(−2n₀) and the conditional entropy at least 2^(1−2n₀)ln2. The bounds therefore hold without revealing it. These statements hold simultaneously for all g≤G, including at N=ceil(log₂p) with both block lengths growing. The fixed-field splitting and order sieve give a positive prime density with a root of order >√p. [Fixed-source high-order reduction sieve](../../solved-conjectures/research/lehmer-mahler-measure/when-small-strongly-connected-affine-graphs-lift-to-characteristic-zero.md#the-exact-limit-at-fixed-reductions-and-over-high-order-marks).

Consequently a fixed degree-only spacing cap cannot make the absolute loss tend to zero on every such high-order reduction. The constant obstruction depends on β and G and can be small; it supplies no positive lower bound for the loss per site.
