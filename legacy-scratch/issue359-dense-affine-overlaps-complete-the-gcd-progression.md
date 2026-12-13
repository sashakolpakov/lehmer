# Dense large overlaps complete their exponent progression

Internal. Fix a nonempty set A in the additive group of a finite field, a nonzero multiplier x, and integers L,b≥1. Let I=[0,L−1]∩ℤ, define ψ(z)=(|A∩(A+z)|/|A|)^b and H(z)=L⁻¹Σ_{r∈I} ψ(x^(−r)z). Its mass Z=Σ_z H(z) is at most |A|. For s,t in the field write z_j=x^j s−t. All assertions hold at any prime, with no information about the overlaps at the unobserved sites.

## Completion from measurements

Let B be a finite set of at least two exponents, a=min B, a+w=max B, g=gcd(B−a), d=w/g and θ=(|B|−1)/d. If H(z_i)≥1−ε on B, then simultaneously for every j in [a,a+w] congruent to a modulo g,
   
    1−H(z_j) ≤ 2w/L + (8/θ+3) ε.                         (1)

First normalize a=0 by replacing s with x^a s. For a target J in the indicated progression write

    J=Σ_{i=1}^r (u_i−v_i),   u_i,v_i∈B,   2r+1≤8/θ+3.  (2)

Indeed P=B/g contains 0 and d. For d≥2, its image S in ℤ/d has size θd, and S−S generates the group. Take a shortest path of length l from 0 to J/g mod d with steps in S−S. The translates v+S at every second vertex v are disjoint, since an intersection makes the two vertices adjacent or equal. Thus (floor(l/2)+1)θ≤1 and l<2/θ. Lift its l differences to P−P. Their sum differs from J/g∈[0,d] by at most (l+1)d and is congruent to it. At most l+1 copies of ±(d−0) correct the difference. Multiplying by g yields r≤2l+1 and (2). For d=1 each of the two targets is expressed using at most one pair.

Reorder these pairs so every partial sum p_i=Σ_{h≤i}(u_h−v_h) lies in [−w,w]. At a positive sum take a nonpositive remaining step, and at a nonpositive sum take a nonnegative remaining step. If the desired sign is unavailable, take the rest monotonically to the final total J∈[0,w]. When the desired sign is available the new sum stays between −w and w. Set p_0=0. The exact identity in the field is
   
    z_J = Σ_{i=1}^r [x^{p_{i−1}}z_{u_i}−x^{p_i}z_{v_i}] + x^{p_r}z_0.     (3)

The s terms in each bracket cancel, leaving (x^{p_i}−x^{p_{i−1}})t, and the boundary term completes the telescope. Thus (3) uses at most 8/θ+3 signed dilates of seed values, each with a shift between −w and w.

The deficit D₀=1−ψ is a symmetric, subadditive translation length by the symmetric difference of A^b and its diagonal translate. Restrict the slices r₀∈I first to those with w≤r₀≤L−1−w. Every r₀−p_i belongs to I. In the sum over these slices, each of the terms in (3) costs at most Lε by the original measurement at its seed. The remaining ≤2w slices each cost at most one, proving (1).

## Protected signed sums in the original binary word

Let S_m be the binary subset sums of 1,x,…,x^{m−1}, and Y_m=|S_m|. Set A=S_m, L=ceil(N/4), m=N−L+1, and h=ln Y_N/N. In the array of exponents [a,a+w], suppose that at each i∈B the residue z_i is a sum of at most k signed powers from the protected interval [L−1+w,m−1−w]. Repetitions are permitted. Then for all j∈[a,a+w]∩(a+gℤ), (3) gives an exact representation by at most k(8/θ+3) signed powers from [L−1,m−1]. In particular, if ε=bk ln Y_m/(2L ln 2), then

    1−H(z_j) ≤ (8/θ+3) ε,       ε ≤ (2bk/ln 2) h.                        (4)

The power-Cayley support inequality is Σ_{i<m}(1−|A∩(A+x^i)|/Y_m)≤ln Y_m/(2 ln 2); see the original support cut paper. On averaging a central single generator, every exponent i−r is in [0,m−1], so its deficit for b=1 is at most ln Y_m/(2L ln 2). Subadditivity of the averaged deficit and 1−t^b≤b(1−t) for 0≤t≤1 prove (4). The protection in (4) is used only for the dilations in (3), and charges no boundary fraction even when w is a fixed fraction of N.

In particular, if any one j on the completed progression has 1−H(z_j)≥η>3ε, then θ≤8ε/(η−3ε). For general measured seeds (1) gives θ≤8ε/(η−2w/L−3ε) whenever the denominator is positive. If s≠0 and the multiplicative order of x exceeds w, all d+1 completed shifts are distinct; their mass contributes at least (d+1)·max(0,1−(8/θ+3)ε) under (4). A collection of separately completed sets of shifts with multiplicity at most M contributes the sum of these lower bounds divided by M, bounded above by Z≤Y_m. A single such array has d+1≤N when w<N. The proof controls intermediate values at the original width, and an exponential support lower would require a further supply of genuinely distinct completed residues.

Predecessors: issue359-affine-orbit-observation-of-the-original-binary-support.md and issue359-two-large-affine-overlaps-force-an-exponent-period.md. Support inequality: research/lehmer-mahler-measure/the-binary-support-itself-is-a-small-cut-in-the-power-cayley-graph.md.
