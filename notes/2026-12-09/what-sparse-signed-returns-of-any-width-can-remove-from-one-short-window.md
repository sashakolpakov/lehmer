# What sparse signed returns of any width can remove from one short window

Let α be a nonzero algebraic number, let Hⱼ be the Shannon entropy in nats of its fair binary word on the first j sites, and let gₘ=Hₘ−Hₘ₋₁ and h∞=lim Hⱼ/j. Suppose at least one nonzero signed polynomial of width at most m vanishes at α. Normalize nonzero signed returns by shifting their first term to degree zero and making them monic. Their constant coefficients are then ±1. Let Dₘ be the monic rational gcd of the returns of width at most m. For w≥1 let Dₘ,𝑤 be the gcd of Dₘ with all signed returns at α of weight at most w, allowing every width. Both are monic integral unit polynomials. Let I(s) be the increasing concave native atom exponent for logarithmic Mahler measure s≥0, with I(0)=0. Then

    I(log M(Dₘ/Dₘ,𝑤)) ≤ 2^{w−1}[1+w(w−1)] (gₘ−h∞).                  (1)

For example, any factor missed by a sparse signed return, together with the lost multiplicities, is charged only once across all such returns in (1). If the support at width m has at most exp(hm) elements, one may use h−h∞ on the right. The width of a later return and the degree of its cofactor do not enter the constant. A cyclotomic cofactor has zero charge.

## A switch on disjoint translates of its occupied sites

For any monic unit divisor C of Dₘ write h(α,C) for the limiting fair Shannon entropy per site of the joint endpoint at α and modulo C. All these endpoints arise by applying powers of one invertible linear map, so their consecutive entropy increments decrease to their rates. The proof is that the first bit contributes the increment, and further independent digits can only reduce the information it supplies. The pair (α,Dₘ) gives the same binary partitions as α through width m, since Dₘ divides every such return. Thus h(α,Dₘ)≤gₘ. Every joint rate here is at least h∞.

Take any signed return W at α, of weight t and width ℓ. Put C′=gcd(C,W) and G=C/C′. Then

    h(α,C)−h(α,C′) ≥ [2^{1−t}/(1+t(t−1))] h(G),                      (2)

where h(G) is the limiting fair Shannon entropy per site modulo G. Put h(1)=0. In a long binary word of length N≥ℓ choose shifts j between 0 and N−ℓ for which the occupied sites of TʲW are pairwise disjoint. Each location conflicts with at most t(t−1) other shifts, so a greedy choice gives at least (N−ℓ+1)/(1+t(t−1)) locations.

On each chosen translate reveal whether its bits on the occupied sites are one of the two masks specified by the signs of W. Reveal their actual values when they are neither mask, and also reveal all bits outside the chosen translates of the occupied sites. Conditional on this information, the active locations J, each active with probability 2^{1−t}, have independent fair orientations. The endpoint at α and modulo C′ is fixed. The remaining randomness of the endpoint modulo C is exactly the binary sum of TʲW modulo C over j∈J, up to addition of a fixed value. Its equality partition equals that of the powers Tʲ modulo G, since C divides WA if and only if G divides A. This applies to every multiplicity in C.

For an arbitrary finite mask J of nonnegative exponents, its fair Shannon entropy modulo G is at least |J|h(G). Indeed, add its bits in increasing order. At each occupied site j the marginal increment is at least the marginal with all earlier sites present, by the data processing inequality for independent additive noise. That full marginal is at least h(G). Averaging over the revealed bits proves a lower bound of 2^{1−t}(N−ℓ+1)h(G)/(1+t(t−1)) on the original conditional entropy. Divide by N and pass to infinity at fixed W to obtain (2).

## Charging all missed factors jointly

Starting with C=Dₘ, successively choose returns W of weight ≤w whenever replacing C by gcd(C,W) changes C. The procedure stops after at most deg Dₘ strict changes, at Dₘ,𝑤. The chosen returns can have arbitrary finite widths. Sum (2) over this finite chain. The factors G telescope multiplicatively to Dₘ/Dₘ,𝑤. The native atom bound gives h(G)≥I(log M(G)) also with repeated roots. Concavity, nonnegativity and I(0)=0 give Σ I(sᵢ)≥I(Σ sᵢ), proving (1). In particular, for fixed w, if the entropy rate defect gₘ−h∞ tends to zero, log M(Dₘ/Dₘ,𝑤) tends to zero uniformly even if the degrees and the widths of the discriminating signed words grow. The inequality requires positive slack to charge a positive Mahler measure and permits the short gcd to be the minimal polynomial already.

[Sharp native atom exponent](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Integral generators detected at a new width](which-new-signed-relations-can-first-appear-after-a-slow-binary-window.md)
