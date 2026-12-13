# How much entropy the complete parity rings can supply

Let α be an algebraic unit of degree d, let H be its logarithmic Mahler measure, and put β_j=α^{2^j}. Write δ_j=deg β_j, e_j=d/δ_j, r_j=2^j/e_j, P_j the monic minimal polynomial, and

    D_j=|disc P_j|^{1/δ_j},       g_j=ln(δ_j/D_j).

At a square the degree either stays the same or halves. In the first case r doubles and e stays fixed. In the second r stays fixed and e doubles. There are only finitely many degree drops, and each effective dyadic r therefore occurs immediately before exactly one same-degree square. Choose any endpoint J, put R=r_J and M=2dR, and charge only the same-degree squares j<J. At such a j let y=β_j², L=Z[y], S=L∩β_jL, Q_j=L/S. Let E_j denote the fair collision entropy of the sum of r_j independent binary words on the same w_j=M/2^{j+1}=dR/(e_j r_j) powers of y in Q_j. All widths here are integers. The previous microscopic estimate certifies at least S_R/3 above the exact terminal term for one original word, where S_R=Σ_j e_j E_j. We bound the capacity of this particular test, regardless of how the binary words mix in the rings.

## Exact capacity and stopping at an intermediate stride

For every J, including intervening degree drops,

    2 Σ_{j<J, δ_{j+1}=δ_j} e_j ln|Q_j| = d(g₀−g_J).                    (1)

At equal degree |Q_j|=[Z[β_j]:Z[β_j²]] because multiplication by β_j identifies L/S with Z[β_j]/L. Discriminants of these two integral bases differ by the square of their index. Thus d(g_j−g_{j+1})=2e_j ln|Q_j|. At a degree drop the two monic polynomials P_j(T) and P_{j+1}(T²) coincide, and

    |disc P_j|=2^{δ_j}|disc P_{j+1}|².

This follows by evaluating the derivative 2T P′_{j+1}(T²) on all roots and using the unit constant. Thus D_j=2D_{j+1} and g_j=g_{j+1} even if the square loses degree. Summing proves (1). The Vandermonde determinant and Hadamard give |disc P_j|≤δ_j^{δ_j} exp[2(δ_j−1)H(P_j)]: the column at a root z has norm at most √δ_j max(1,|z|)^{δ_j−1}. Each powered conjugate occurs e_j times, so H(P_j)=r_j H. In particular g_j≥−2r_j H.

For a dyadic s with 1≤s≤R, stop at the first j≤J with r_j=s, taking j=0 when s=1. The charged levels before this time are precisely the ones with effective r<s. Any subsequent degree drops at s leave g unchanged, so taking the last occurrence of s before a same-degree square gives the same capacity if no further level is charged. By (1) and the determinant bound,

    Σ_{r<s} e_j E_j ≤ Σ_{r<s} e_j ln|Q_j| ≤ d(g₀/2+sH).                (2)

Here r indexes its unique charged level, not a repeated field drop.

## The tail and a bounded effective stride

Write b(r)=−ln[4^{−r} binom(2r,r)]. Two independent sums of r fair words have equal raw stacked digit at every site with probability exp[−w_j b(r)]. Hence E_j≤w_j b(r), and b(r)≤C ln(2r) follows since the central binomial probability is the largest among 2r+1 probabilities. The physical widths satisfy e_j w_j/M=1/(2r). Consequently

    S_R/M = (1/2) Σ_{r<R} E_j/(r w_j),
    (1/M) Σ_{s≤r<R} e_j E_j ≤ C ln(2s)/s.                              (3)

The latter sum is over dyadic r=2^a s and uses Σ_{a≥0} 2^{−a}(ln(2s)+a ln2)≪ln(2s). Combining (2) and (3) yields, for every allowed s,

    S_R/(dR) ≤ g₀/(2R) + sH/R + C ln(2s)/s.                            (4)

If R→∞ and H is bounded, choose a dyadic s comparable to √(R ln(2R)). Then S_R/(dR)≤max(0,g₀)/(2R)+O((1+H)√(ln(2R)/R)). Thus S_R=o(M) whenever max(0,g₀)=o(R), including every fixed algebraic unit at every growing width of this form. Conversely a positive lower bound on S_R/M along a bounded-height family with R→∞ requires liminf g₀/R>0. The exact terminal term also costs at most 2d b(R), by taking all stacked signed digits zero. In this regime that term is o(M) as well. This conclusion concerns the lower certificate in terms of finite-ring entropies, not an upper bound on the true affinities or the true entropy of a binary word.

Let W_j denote one fair w_j-site word in Q_j. Convolution monotonicity and the event that two independent copies collide separately in each of r stacks give E(W_j)≤E_j≤r E(W_j). Consequently, for a sequence with R→∞, liminf S_R/M>0 if and only if there is a fixed finite set of dyadic effective strides for which liminf max_r E(W_j)/w_j>0. Indeed choose s in (3) large in terms of an assumed aggregate lower bound; on the finitely many r<s the identity (3) forces one of the single-word rates to be bounded below. Conversely on a fixed finite set of strides, r is bounded and E_j≥E(W_j), so a positive maximum yields a positive aggregate. One can likewise use limsup, selecting a subsequence and a single fixed r in the forward implication. None of these conclusions requires the physical power 2^j to be bounded: the field index e_j can grow.
