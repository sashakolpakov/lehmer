# How a sparse slow mask constrains its common algebraic factor

Take N=⌈log₂p⌉ at a sufficiently large prime, x of multiplicative order at least N, and m≥1 selected sites J⊂[0,N). For fair bits put h=−m⁻¹ln Pr(S_J=S′_J), where the two words are independent. There are absolute positive constants such that when h is sufficiently small there is a marked monic irreducible nontorsion unit polynomial P, with P(x)=0 modulo p and

    H=ln M(P)≤C h,       d=deg P ≤ C hN [H h m+√H ln(2/H)].             (1)

The bound for d/(hN) tends to zero when Hhm tends to zero. The height H of the marked factor matters here: every slow high-order mask already has m≳h^(−2)ln²(2/h). Thus substituting only H≤Ch in (1) gives no unconditional degree improvement. The argument also gives signed moves at the original sites, all divisible by this P. It imposes no condition on h ln m. [Span-independent mask bound](a-span-independent-fair-entropy-bound-for-sparse-power-masks.md)

## Transferring one mask to a short native relation

The entropy cover at L=N gives H_Sh([0,N))≤(4N−2)h, so the full peak and collision exponents divided by N are at most 4h. The all-mask comparison at that full endpoint supplies one marked nontorsion P of log measure H≤Ch. For a complex root α write E₂^α(J) for its negative log collision probability. The projected-lattice estimate in the same comparison gives

    E₂^α(J) ≤ (h+ε_h)m,       0≤ε_h≤C exp(−c exp(c/h)).                 (2)

Indeed its parameter w=(ln 2)(ln p)/(8Nu), where u is the full peak exponent divided by N, satisfies w≥c/h. Each original modular collision is tested on the same m positions. The factor from the projected lattice on those positions is at most (1−exp[−exp(2w)/(4πe)])^(−m). Native equality implies equality at x since P is monic and vanishes at x. These facts work at every prime in the stated order range. [Entropy cover, (1)](fair-collision-growth-on-every-mask-in-the-multiplicative-order-band.md) · [Full source and all-mask projection estimate](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#the-prime-and-the-original-endpoint-probabilities)

Put e=(h+ε_h)m; hm≥ln 2 by conditioning on all but one bit. Partition the N sites into intervals of length at most W=⌈8(h+ε_h)N/ln 2⌉, using ⌈N/W⌉ intervals. For small h, W≤N and one interval contains at least mW/(2N)≥4e/ln 2 selected sites. Choose any ⌊e/ln 2⌋+1 of them. If their binary words were all different at α, the negative log collision on those sites would exceed e, contradicting (2) by monotonicity under adding independent sites. Thus there exists a nonzero signed polynomial vanishing at α with sites in this interval and in J, of coefficient length S≤C hm and exponent width n₀≤C hN. The same two words collide at x. In particular P divides the signed difference, including after trimming the first zero coefficients.

For a nontorsion algebraic unit, the signed minimum-weight estimate gives 1≤C R H max(S,R ln²(2R)), where R=n₀/d≥1. With u=d/(C₀hN)≤1 and C₀ chosen large enough, R≤1/u. Thus either u≤C H h m or u≤C√H ln(2/u). In the second case either u≤√H or ln(2/u)≤ln(2/√H). This proves (1). In particular, if the marked factor uses a fraction u of the scale hN, with u larger than a sufficiently large constant times √H ln(2/H), the mask must have at least c u/(hH) sites. [Signed minimum-weight estimate, (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-signs-a-relation-of-bounded-relative-width-must-use.md)

## Disjoint sparse moves about the same binary word

There is a single native fiber F on J of density at least exp(−e), because a collision probability is at most the largest atom. It is contained in one original modular fiber. Partition J into b nonempty blocks of any specified sizes m_i. Write V(l,t)=Σ_{j=0}^{min(l,t)} binom(l,j). For any integers t_i≥1, all but a fraction at most

    exp(e) Σ_{i=1}^b V(m_i,t_i)^(−1)                                   (3)

of the words v∈F admit, in every block i simultaneously, a different word of F obtained by changing at most 2t_i bits of v in that block. For fixed outside bits the words in F with no such neighbor have pairwise distance greater than 2t_i, so disjoint Hamming balls bound their number by 2^(m_i)/V(m_i,t_i). Sum over outside assignments, divide by |F| and then sum the failure probabilities over the blocks. For each successful v pick one move per block. Because each move has zero endpoint at α and the affected sites are disjoint, all 2^b choices together stay inside F. Thus these original words realize the whole Cartesian product with the same reference value, at the prime and at every root of P. This conclusion is useful when the right side of (3) is less than one. It counts independent choices on the disjoint supports. [Earlier sphere packing within one fiber](../../solved-conjectures/research/lehmer-mahler-measure/how-far-binary-words-must-move-inside-one-fiber.md#independent-relations-at-a-smaller-move-size)
