# A slow common binary host with an extensive coprime resultant

For y→∞ put N=∏_{√y<p≤y}p, with the product over primes, and d=φ(N). Define

    P(T)=Φ_N(T),    U(T)=∏_{p|N} Φ_{N/p}(T),    C(T)=P(T)U(T²).

All these are squarefree monic integral units of logarithmic Mahler measure zero. For sufficiently large y the integer N is odd. For each prime divisor p, substitution T↦T² in Φ_{N/p} gives the product Φ_{N/p}(T)Φ_{2N/p}(T). All these orders are distinct from one another, N and 2N. Therefore C divides T^{2N}−1 but contains no opposite factor Φ_{2N}. Moreover U is the monic gcd of the even and odd components of C: an extra common factor would give a nonconstant factor V(T²) of the irreducible P, forcing P equal to its opposite. This gives the exact parity factorization with a signed common host T^{2N}−1.

For p|N let m=N/p. Since p does not divide m, Φ_{mp}(T)Φ_m(T)=Φ_m(T^p). Evaluate the derivative at a primitive m-th root ξ to get Φ_{mp}(ξ)=pξ^{p−1}Φ_m′(ξ^p)/Φ_m′(ξ). Multiplying absolute values over the primitive m-th roots gives p^{φ(m)}. Squaring permutes all primitive N-th roots, so multiplicativity yields

    ln|Res(P,U(T²))|=Σ_{p|N} φ(N/p) ln p=d Σ_{p|N} (ln p)/(p−1).       (1)

This is the single-prime-ratio case of the cyclotomic resultant formula. [Louboutin, Resultants of cyclotomic polynomials](https://doi.org/10.5486/pmd.1997.1721).

Mertens' product theorem on the interval (√y,y] gives d/N=∏(1−1/p)→1/2 and Σ_{p|N}1/(p−1)→ln2. Partial summation from the prime number theorem gives Σ_{p|N}(ln p)/(p−1)∼(ln y)/2. Hence deg U∼d ln2, deg C∼d(1+2ln2), and (1) is asymptotic to N ln y/4. Choose R a power of two with ln y≤R<2 ln y and M=2dR; then (1) is comparable to M.

In Z[T]/C all powers repeat with period 2N. The endpoint of an actual fair M-site word is determined by its 2N column sums in residue classes modulo 2N. Every class has at most ⌈M/(2N)⌉ sites. Thus E_M(C)≤ln |support|≤2N ln(2+M/(2N))=O(N ln ln y)=o(M). The ordinary rank lower bound E_M(C)≳deg C ln(1+M/deg C), or the all-root bound with m₂(C)=deg C, gives also E_M(C)≳N ln ln y. The original collision rate is consequently of order ln ln y/ln y while the coprime resultant in (1) costs order M. The standard cyclotomic discriminant formula gives ln[d/|disc P|^{1/d}]=ln(d/N)+Σ_{p|N}(ln p)/(p−1)∼(ln y)/2, so the source also satisfies the proportional source-deficit condition g₀=O(R).

For the true parity ring of P, if β is a primitive N-th root then β=(β²)^{(N+1)/2}; hence L=Z[β²]=Z[β] and βL=L. Its finite quotient L/(L∩βL) is the zero ring. Thus this construction eliminates an upper bound ln|Res|=o(M) based only on an actual slow common word, squarefree roots and this coprime even–odd structure. P is torsion, the full parity quotient has cardinality one, and C is a prescribed common host with no assertion that a canonical inverse procedure selects it.
