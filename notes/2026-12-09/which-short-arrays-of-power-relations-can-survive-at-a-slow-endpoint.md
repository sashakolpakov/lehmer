# Which short arrays of power relations can survive at a slow endpoint

Let α be a nontorsion algebraic unit of degree d and let E_n be minus the log collision probability of the fair binary word on its first n powers. Fix a stride D and positive integers k,w with w≤D and (k−1)D+w≤n. Let G∈ℤ[T,Y] be primitive and irreducible with G(α,αᴰ)=0, a=deg_T G<D, and b=deg_Y G≥1. Suppose

    b(w−1)+a(k−1)<d.                                                       (1)

On the original positions J={i+jD:0≤i<w, 0≤j<k}, all integral endpoint relations are exactly the multiples of G in the coefficient rectangle. Thus the rational rank is wk−(w−a)₊(k−b)₊. With B(b)=[ln ln(5b)/ln(2b)]³, absolute constants give

    E_n ≥ E₂(J) ≥ c wk min(1,m(G)) ≥ c′ wk B(b).                          (2)

Here m(G) is logarithmic Mahler measure on the two-torus. The other factors of G(T,Tᴰ) are arbitrary. The two-row argument in the companion work obtained an absolute gain from a rational transition at a small reciprocal unit. The rectangle estimate for a complete squarefree section used all its roots. Here the relation may involve any number of rows and only the one chosen irreducible factor at the original endpoint is used. [Two-row rank and entropy estimates](reading-consecutive-blocks-through-a-polynomial-relation.md#rank-of-two-separated-intervals-at-a-small-reciprocal-unit) · [Lattice of the complete squarefree section](the-full-mahler-measure-of-moving-intermediate-packets.md#the-exact-lattice-on-a-rectangle-of-original-exponents)

## Detecting the component

Represent an integral word difference by W(T,Y) with partial degrees ≤w−1,k−1. If W(α,αᴰ)=0, the Y-resultant Res(G,W) vanishes at T=α. The Sylvester determinant bounds its T-degree by b(w−1)+a(k−1), independent of coefficient sizes. Hence it vanishes identically by (1). This includes W of Y-degree zero, with resultant W(T)^b. Irreducibility of G over ℚ(T) and Gauss's lemma for the primitive integral polynomial show G divides W in ℤ[T,Y]. The converse follows by evaluation. Since both partial degrees add under multiplication, the monomial translates of G fitting in the rectangle form an integral basis of the relation lattice, of rank R=(w−a)₊(k−b)₊.

Put σ²=1/2 and Θ(u)=Σ_{j∈ℤ}exp(−j²/(2u²)). On the compact dual of the native additive group each fair-word difference contributes cos²(πt) at its site character t. This is at most exp(−π²‖t‖²) by integration of tan, which is at most the Fourier transform of the normalized one-dimensional integer Gaussian at parameter σ. For the latter bound use Poisson summation and pair the positive and negative translates around the representative |t|≤1/2, using cosh≥1. Multiplying these nonnegative factors and integrating bounds the binary return by the Gaussian return, which equals Θ(σ)^(−wk) times the Gaussian mass of the integral relation lattice.

Order its translate basis lexicographically first in Y and then in T. Each Gram–Schmidt residual has form GV where V has highest lexicographic coefficient one. Jensen first in Y and then in T gives m(V)≥0 even for real coefficients. Parseval and Jensen give residual length at least exp(m(G)). Gaussian summation in the successive coefficients of this basis bounds the lattice mass by Θ(σ exp(−m(G)))^R: in each orthogonal direction use its residual length and that a shifted one-dimensional Gaussian sum has maximum at zero. Therefore

    E₂(J) ≥ wk ln Θ(σ)−R ln Θ(σ exp(−m(G))).                             (3)

Since R≤wk, the right side is at least c wk min(1,m(G)); the log ratio of the theta functions increases with m(G) and has strictly positive derivative at zero. Adding unused independent sites can only decrease return probability. [Gram–Schmidt calculation](the-full-mahler-measure-of-moving-intermediate-packets.md#gramschmidt-lengths-and-a-finite-alphabet) · [Fair-word Gaussian comparison](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

An extended cyclotomic nonmonomial G would furnish a root of unity α^(u+Dv) for a primitive pair (u,v), v≠0. Since α is nontorsion, u+Dv=0, so α^(u+Dv)=1 and the cyclotomic index must be one. This would give Y−Tᴰ up to a Laurent unit, of T-width D. A monomial cannot vanish. The partial-degree theorem of Amoroso and Zannier now gives m(G)≥c B(b) for a mixed factor since its smaller partial degree is at most b. A pure Y factor satisfies the same estimate by Dobrowolski. The function B is bounded above and inf_{1≤t≤b}B(t)≥c B(b) by eventual monotonicity. This proves (2). [Amoroso–Zannier, Corollary 1.2 bis](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf#page=17)

## A rank test at all the specified strides

For example take n=kD, 1≤b≤d/2, D≥d/(2b), 0≤a<min(d,D) and a(k−1)≤d/2. If

    E_n/n < c₀ [d/(bD)] B(b),                                            (4)

then the (a+1)(b+1) powers with exponents i+jD, 0≤i≤a and 0≤j≤b, are linearly independent over ℚ. A dependence yields, after clearing denominators, a primitive integral irreducible factor vanishing at (α,αᴰ). A pure T factor is excluded by a<d. Its partial degrees are bounded by a,b; choose w=⌊d/(2b)⌋≥d/(4b) so that (1) holds. Estimate (2) contradicts (4) for sufficiently small absolute c₀. This conclusion holds simultaneously at every qualifying stride. The tested array may extend beyond the original word when b≥k; the rectangle proving (2) always lies inside it.

At N=⌈log₂p⌉ and a mark of order at least κN, write h=E_N(x)/N. For small h and sufficiently large p the observed-atom lift supplies one nontorsion marked unit for all subsets. On every mask of m sites in the N-site word the prime collision exponent is at least the corresponding native one minus ε_h m, where ε_h≤C exp[−c exp(c′/h)] with constants depending on κ. Thus any relation satisfying (1) on a rectangle inside these original sites forces E_N(x)≥wk(c′B(b)−ε_h). Conversely one can apply (4) with n=N=kD and h+ε_h on its left. On any certified independent sites themselves inside N the modular collision exponent is at least (ln2−ε_h) times their number. The argument gives a linear growth test when a suitable relation is available. It leaves open whether every potential slow source admits such a relation on an appropriate stride. [Original all-mask transfer](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#the-prime-and-the-original-endpoint-probabilities)
