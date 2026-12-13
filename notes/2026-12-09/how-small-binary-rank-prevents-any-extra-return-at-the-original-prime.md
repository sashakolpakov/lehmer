# How small binary rank prevents any extra return at the original prime

Fix C>0 and write Q=ln p, n=⌈C Q⌉ at an odd prime. Let b be the largest number of original sites among 1,x,…,x^{n−1} whose binary sums are distinct in 𝔽ₚ. Take ordₚ(x)>K b for the absolute K of the rank-sensitive source theorem. The constants below use c₀=1/(4√(3 ln 2)). Along any sequence with n→∞ and

    ξ = limsup b ln n/[n√ln ln n] < 2c₀/C,                               (1)

there is a monic nontorsion irreducible unit P marked at x, with log Mahler measure H≪_C b/n. For each 0<η<1−Cξ/(2c₀), eventually every signed word of width at most ⌊ηQ/H⌋ vanishes at x if and only if it vanishes at a root α of P. All binary endpoint partitions, on any subset of these sites, agree exactly. Since H→0 this includes the original n sites and a growing number of consecutive length-n blocks. For ξ=0 one can take widths (1−o(1))Q/H. These statements hold at every prime satisfying the order and rank assumptions.

More generally, for a fixed κ≥0 and word digits 0,…,⌊n^κ⌋ the same conclusion holds at every fixed 0<η<1−C(κ+1/2)ξ/c₀ whenever that upper endpoint is positive. This includes binary digits at κ=0. In particular the rank cutoff for equality on the original binary window has increased by a factor of order √ln ln n over the direct n/ln n criterion. [Previous rank criterion and its hypotheses](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md)

## Measuring the degree at the given mark

When b=o(n), the [rank-sensitive lift and its order cutoff](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank) supply P, H≪_C b/n and d=deg P≤3b. On some width at least n the rank construction has a rational low space consisting of polynomials vanishing at α. The modular relation lattice projected off that space has every rank-j sublattice of covolume at least exp(w₀j), with w₀≫_C n/b. Thus the proof of the [prime-direction rank bound (1)](dissociated-original-sites-from-several-prime-directions.md) transfers directly to this same P, at n=⌈C ln p⌉ and ordₚ(x)>K b. In detail, write L=ln(n/d)→∞. If b>d√L the claimed bound b/d≥(c₀−o(1))√L already holds. Otherwise w₀≫_C exp(L)/√L. Each original mask from the cube has w=2^m d sites with m=O(√L), and digits 0,…,r−1 with ln r=O(√L). The [projection bound (4)](wide-digit-independent-sites-among-original-prime-powers.md#comparing-the-larger-digits-at-the-given-residue) adds at most O(w[r²exp(−w₀)+exp(−c exp w₀)])=o(d) to the log of the modular support when bounding the native entropy. It uses only the stated lattice covolumes and native vanishing of the low space. The compression and the cube's lower bound therefore give (1) of the cited rank proof with b measured at x, avoiding any change of constant from passage to the native rank. Since d≤3b, this gives

    d ≤ (1/c₀+o_C(1)) b/√ln(n/b).                                       (2)

## Comparing every word by its norm

For integer F of degree below m and coefficient absolute values ≤A, with F(α)≠0, the [reflected resultant bound (3)](../../solved-conjectures/research/lehmer-mahler-measure/exact-word-relations-from-a-reflected-resultant-bound.md#evaluating-a-bounded-word-on-a-full-conjugacy-class) gives

    ln|Norm F(α)| ≤ (m−1)H + d ln A + (d/2)ln m
                    + (d/2)ln[C₁(1+(m/d)(ln(2m)+H))].                   (3)

A modular return at x with nonzero native value forces p to divide this nonzero integer, by the map ℤ[α]→𝔽ₚ taking α to x. Native zero always reduces to zero.

Condition (1) implies ln(n/b)≥(1−o(1))ln ln n. Hence (2) gives limsup d ln n/n≤ξ/c₀, including ξ=0. In particular d=O_C(n/ln n). Dobrowolski's bound in degrees d≤n gives H≫[ln ln(5n)/ln(2n)]³, with bounded degrees included by finiteness. For m=⌊ηQ/H⌋ we have m≪_C n(ln n)³, m/n→∞, and ln m=(1+o(1))ln n. The last term in (3) is o_C(n): by monotonicity of y ln(1+Z/y) it is O_C((n/ln n)ln ln n) throughout this degree and width range. For A=⌊n^κ⌋ it follows that

    limsup ln|Norm F(α)|/Q ≤ η+C(κ+1/2)ξ/c₀,

uniformly over the indicated words of nonzero native value. The strict inequality defining η rules out p as a divisor. Taking differences of pairs of words proves the full partition statement; for ξ=0 the uniform o(1) remainder in (3) allows η tending to one sufficiently slowly. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

The known all-prime rank lower bound is compatible with the scale (1). Indeed b bounds the native rank from above by 3b at the chosen source, and the [finite native rank density](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md) and Dobrowolski give b≫_C n[ln ln(5n)/ln(2n)]³. The ratio of n√ln ln n/ln n to this lower scale tends to infinity. An infinite sequence satisfying (1) would have H→0, hence would disprove Lehmer's conjecture. Existence of such a sequence is open.

## Every sublinear rank gives a test for sparse differences

Only assume b=o(n) and ordₚ(x)>Kb. Keep the same marked source and fix 0<η<1. Every signed word W of span m≤ηQ/H that vanishes modulo p but not at α must have weight t satisfying

    ln t ≥ (1−η)(c₀−o_C(1)) (Q/b)√ln(n/b).                              (4)

Indeed, after stripping initial zeros, |W(z)|≤t max(1,|z|)^{m−1} at every conjugate z, and p divides the nonzero integer norm. Thus d ln t≥Q−(m−1)H≥(1−η)Q. Equation (2) gives (4). All masks of smaller cardinality have their entire binary partitions preserved, irrespective of their placement within that span. The span allowance grows at least as fast as a constant times n²/b. The factor √ln(n/b) in the logarithm of the allowed weight grows even at ranks above the full-window threshold (1).

At ξ=0 there is also a conclusion for every width N. Writing μ_N for the actual prime fair binary sum and H_q for its Rényi entropy, one has uniformly over all N≥0 and 0≤q≤∞,

    H_q(μ_N)/Q = min(NH/Q,1)+o(1).

Indeed (2) gives d ln n=o(Q), while the height estimates give H→0 and ln(5+5Q/H)=(1+o(1))ln n. These are the inputs to the [full prime-cycle entropy profile](../../solved-conjectures/research/lehmer-mahler-measure/from-one-heavy-binary-fiber-to-the-entire-prime-cycle-entropy-profile.md#following-the-same-source-to-later-widths). Its embedding-box bound puts the support entropy at most NH+o(Q) up to width Q/H. The finite-width native maximum-atom estimate and the faithful window already proved put the minimum entropy at least (1−o(1))min(NH,Q). Convolution and the upper bound Q cover subsequent widths. This extends the rank range for the known profile; entropy Q−o(Q) describes the size of the law on a logarithmic scale.
