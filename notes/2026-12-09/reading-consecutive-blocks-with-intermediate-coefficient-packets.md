# Counting block sums when intermediate coefficient packets are present

Let D>a≥1 and q≥1 be integers. Write L(T,Y)=Σ_{i=0}^q A_i(T)Y^i, where the integer coefficient polynomials have degrees at most a, A_q is monic and nonconstant with nonzero constant coefficient, and the A_i have no common nonconstant divisor. Intermediate A_i may be zero. Assume F(T)=L(T,T^D) is irreducible and monic with unit constant coefficient, of degree d=qD+deg A_q. Let α be a root. For k≥q, take w≥1 with w+(k−q)a≤D. Write S_w(A_q) for the remainders of length-w binary words modulo A_q, and H_w(A_q) for their Shannon entropy under independent fair digits. Then

    |S_(kD)(α)| ≥ 2^(qw) |S_w(A_q)|^(k−q),
    H_(kD)(α) ≥ qw ln 2+(k−q)H_w(A_q).                                  (1)

The same support bound for a finite alphabet of rational digits of size J uses J^(qw) and that alphabet's residue count. The entropy bound for independent identically distributed digits from such an alphabet uses their entropy in place of ln 2. The selected sites are the first w positions of each consecutive D-site block.

## Divisibility before specializing

For a difference of tuples form W(T,Y)=Σ_{i<k} U_i(T)Y^i with deg U_i<w. Eliminate each high power of Y by multiplying by A_q and subtracting a multiple of L. After at most k−q eliminations A_q^(k−q) W modulo L has a representative R=Σ_{i<q} V_i(T)Y^i with deg V_i≤w−1+(k−q)a. Each step increases coefficient degrees by at most a, including any unused multiplications by A_q. If W(α,α^D)=0 then R(α,α^D)=0. The exponent intervals for V_i(T)T^(iD) are disjoint and lie below qD≤d. Thus all V_i vanish. It follows that L divides W over Q(T)[Y], and also over Q[T,Y] by Gauss's lemma since L is primitive in Q[T][Y]. The leading nonzero Y-coefficient of W is therefore divisible by A_q with all multiplicities.

In the last k−q rows choose one representative per residue modulo A_q. In the first q allow all words. If two chosen tuples had equal endpoints and differed on a later row, their highest differing coefficient would be divisible by A_q, which the choice excludes. Differences confined to the first q rows already have scalar degree below d. This proves the support bound. For independent digits the scalar sum determines the last-row residue by the same highest-coefficient test. Conditioning further on its entire polynomial leaves the independent earlier sum, with the same w admissible. Iterate down to the first q unrestricted rows and then add all omitted independent sites to prove the entropy bound.

## Consequence for a moving polynomial

If d→∞ and q a ln(2d)/D→0, then for every fixed B>0,

    ln M(F) ≥ min(ln M(A_q),B)−o(1).                                     (2)

Choose k/(q ln(2d))→∞ slowly enough that ka/D→0. Then w=D−(k−q)a has w/D→1, and we can have k≤D/a, hence ln(kD)=O(ln d). The bounded-alphabet Gaussian estimate in [the two-packet argument](reading-consecutive-blocks-through-a-polynomial-relation.md#comparison-with-the-full-measure-of-a-moving-seed) gives at least exp(w[min(ln M(A_q),B)−ε]) residues for a fixed alphabet depending only on ε,B. The embedding box for the original length-kD support in that alphabet gives logarithm at most kD ln M(F)+d ln(C_ε,B kD). Divide by kD in (1), use d≤(q+1)D, and then let ε decrease. This proves (2). In particular it forces M(A_q)→1 on any such sequence with M(F)→1. If A_q has a nonreciprocal irreducible factor throughout, Smyth's theorem gives liminf M(F)≥1.324717… .

With a nonreciprocal irreducible leading-packet factor a finite positive gap already follows if q a ln(2d)≤cD for sufficiently small absolute c. Take k=⌈K q ln(2d)⌉, w≥D/2, and use the uniform fair binary lower bound for that factor from the two-packet argument. The intermediate packets and all their coefficients can vary. This exclusion still needs narrow packets and information about the leading packet.
