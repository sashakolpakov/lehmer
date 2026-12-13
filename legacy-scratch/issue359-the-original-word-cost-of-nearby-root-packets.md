# Original-word cost of packets of distinct nearby roots

Let P be a monic integer unit polynomial of positive degree d, with roots counted with multiplicity. For a nonzero root z write ξ_z=arg z−i ln|z| on the complex cylinder modulo 2π. For real θ let distance to ξ_z be the least Euclidean distance over its lifts. There are absolute constants D and c>0 with the following properties.

At a prescribed integer n≥1 consider any collection of disjoint submultisets of the roots, of sizes k_a≥1. Suppose the roots of packet a have log lifts of distance ≤k_a/(Dn) from a real center θ_a. The centers may coincide. Write K=Σ_a k_a²; as the packets are disjoint, Σ_a k_a≤d. If the collection is nonempty, then for the original fair word and every integer 0≤t≤n,

    E_{t+1}(P)−E_t(P) ≥ c K/(K+t),                                    (1)
    E_n(P) ≥ c K ln(1+n/K).

Thus a native slow word with E=E_n(P) and E/n sufficiently small requires K≪E/ln(2+n/E), even for entirely squarefree P. No mutual scale separation of the packets is required.

## Density in complex logarithmic coordinates

For integer t≥d use any predictor B(Z)=1+Σ_{j=1}^t b_jZ^j divisible by P. Set ε=Σ|b_j|². Let A be the sufficiently large absolute constant in the local-boundary proof and choose D≥4A. For each θ let J_t(θ) be the greatest 1≤k≤d such that the disk of radius k/(At) around θ on the logarithmic cylinder contains at least k zeros of P. Put J_t=0 if the set is empty. Then

    ∫ J_t(θ) dθ/(2π) ≤ C ε,       ∫ J_t(θ) dθ/(2π) ≤ C s_t.             (2)

Indeed, where J_t=k>0, choose any k of these zeros, keeping their allowed multiplicities. The lifts around θ exist uniquely since k≤d≤t and A>1. For F(v)=B(exp(iv)) the convex hull of the lifts with θ is within k/(At) of θ. The complex bandlimited derivative bound (2) in the local-boundary proof, followed by the confluent divided-difference inequality and the bound k/(At) on each distance, gives |F(θ)|≤exp(−2k) M|F−1|(θ), independently of the particular chosen zeros. Consequently

    J_t ≤ (M|F−1|)² + |F|²−1−ln|F|².

Jensen at B(0)=1 and the L² maximal theorem give the first bound in (2). The minimum ε is s_t by the power-basis Gram identity. This proves the second bound. [Local derivative and Jensen estimates](issue359-all-multiplicities-from-local-boundary-values.md).

For d≤t≤n give the a-th center an arc of radius k_a/(Dt). At θ let k be the sum of sizes of all packets whose arcs contain θ. All their roots are within distance 2k/(Dt)≤k/(At) of θ. Their multiplicities can be added since the packets are disjoint. Thus J_t(θ)≥k. The arc radii are ≤1/D<π, so integrating yields ∫J_t≥K/(πDt). By (2), s_t≥c′K/t. The native one-bit improvement E_{t+1}−E_t≳min(1,s_t) now gives (1). For t<d the increment equals ln2 by linear independence. Summing and inverting the increasing function K ln(1+n/K) gives the asserted slow-word restriction. This proof uses proximity at the original n, so a packet satisfying the hypothesis remains valid at every smaller t≥d.

For example partition the circle into adjacent cells of length at most b/n, where 1≤b≤n. Count only roots in the strip |ln|z||≤b/n. In each cell let l_i be its count. Every cell with l_i≥2Db is an admissible packet by taking its midpoint. Therefore, in the slow regime,

    Σ_i l_i² ≤ 2Db d + C E/ln(2+n/E).                                 (3)

The estimate holds for every such partition and every b. It detects microscopic clusters while allowing low-frequency angular discrepancy between disjoint sparse cells. No weighted-discriminant or unconditional resultant bound follows from (3) alone.
