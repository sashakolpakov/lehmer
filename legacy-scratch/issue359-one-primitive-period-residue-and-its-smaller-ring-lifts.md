# A primitive residue of controlled size and its smaller local ring lifts

Let α be a nontorsion algebraic unit of degree d with 0<H=ln M(α)≤1, and O=Z[α]. There are absolute C,c>0 such that for A≥1, Q≥1, and X=⌈C(AQ+d/H)⌉, at least cX orders t in [X,2X] have φ(t)>AQ and occur as the order of α at a residue field k of O with
```math
                 \ln |k|\le 2XH+d\ln2 \ll AHQ+d.                 \tag{1}
```
Different orders give different maximal ideals. In particular this bound does not require d ln d=o(Q). A field need not have residue degree one. The finite-field conclusion is the existence of a field of *at most* the stated log size.

## The imprimitive contribution

Let R_t=|N(Φ_t(α))|, a positive integer. Since Φ_t divides T^t−1, ln R_t≤tH+d ln2. The bounded-period index estimate gives Σ_{X≤t≤2X}ln R_t=HΣ_{X≤t≤2X}φ(t)+O(d(1+H)X). The summatory totient estimate therefore gives a lower bound c₀HX² if HX≥C₀d. Also Σ_{n≤2X}n/φ(n)≤2X∏_ℓ(1+1/[ℓ(ℓ−1)]), by expanding n/φ(n) over its squarefree divisors. Thus only O(AQ) orders in the dyad have φ(t)≤AQ. [Bounded-period index, (1)](../research/lehmer-mahler-measure/how-much-of-a-binary-word-survives-all-bounded-period-reductions.md)

Temporarily factor norms in the maximal order of K=Q(α). At a prime ideal P above ℓ use v(ℓ)=1, e the ramification index, f the residue degree, and t₀ the order of the image of α. A contribution to ln R_t at P must have t=t₀ℓ^a. For a≥1 put y=α^{t₀ℓ^{a−1}}−1. The cyclotomic factorization gives
```math
 v(\Phi_{t_0\ell^a}(\alpha))=v((1+y)^\ell-1)-v(y).
```
All factors corresponding to a proper prime-to-ℓ divisor of t₀ are local units. Unless v(y)=1/(ℓ−1), the binomial theorem gives the difference exactly min(1,(ℓ−1)v(y))≤1, since the lowest term is unique. At equality the valuation may jump further. Valuations of successive y strictly increase, so equality can occur at most once per P. When it occurs at a, all earlier steps had smaller valuations and each multiplied the valuation by ℓ. It follows that v(α^{t₀}−1)=1/φ(ℓ^a), implying φ(ℓ^a)|e. Also t₀≤ℓ^f−1.

Call an order critical if some such equality occurs in the indicated dyad. We now bound the number of critical orders by Cd, counting supplying pairs (ℓ,P) with multiplicities permitted. For ℓ≤sqrt(2X) first consider ℓ^a≤sqrt X. Then t₀≥sqrt X, and ef≥(ℓ−1)ln X/(2 lnℓ). Since Σ_{P|ℓ}ef=d, their total is at most
```math
     \frac{2d}{\ln X}\sum_{\ell\le\sqrt{2X}}\frac{\ln\ell}{\ell-1}\ll d .
```
Here and below sums indexed by ℓ run over rational primes. This elementary prime-sum estimate follows by partial summation from the Chebyshev bound. For ℓ≤sqrt(2X) with ℓ^a>sqrt X, use e≥φ(ℓ^a)>sqrt X/2, giving O(d) pairs after summing over the at most sqrt(2X) primes. Finally if ℓ>sqrt(2X), then a=1 and ℓ−1≤e≤d. Since X≥d, Chebyshev and partial summation give Σ_{sqrt(2X)<ℓ≤d+1}1/(ℓ−1)=O(1). Again there are O(d) pairs. These estimates include ℓ=2 and arbitrary ramification.

Outside all critical orders, the total log norm contribution from a≥1 across the dyad is O(dX). For a fixed prime ideal above ℓ≤2X there are at most two eligible exponents a since successive orders differ by a factor ℓ≥2. Each contributes at most ef lnℓ, because our valuation is normalized at ℓ. Sum first over P and then over ℓ, using Σ_{ℓ≤2X}lnℓ≪X.

Pay for the entire norms of the O(AQ+d) small-totient and critical orders at cost O((AQ+d)(2XH+d)). Subtract also the O(dX) imprimitive contribution. Taking the absolute C in X sufficiently large leaves at least c₀HX²/2 of primitive contribution on orders with φ(t)>AQ. The upper bound 2XH+d ln2 per order then leaves at least cX distinct orders. At a selected primitive P the residual order really is t. Contract P to O to get the generated residue field k=F_ℓ[α mod P], which can be smaller than the maximal-order residue. Its log size is at most ln R_t by the inclusion Φ_t(α)O⊂P∩O. This proves (1).

## Thickening the same residue in the power order

Let q=P∩O and σ=ln|k|. For every integer b≥1, O has a q-primary quotient U of cardinality |k|^b. Indeed, O_q is a Noetherian local domain of dimension one; its maximal ideal is nonzero. Every graded piece q^j O_q/q^{j+1}O_q is nonzero by Nakayama and has finite k-dimension. Thus O/q^j has arbitrarily large finite composition length and its only simple quotient module is k. A composition series of this O-module furnishes an ideal with quotient of any preceding integer length. Such U is generated as a ring by its marked unit u, and the multiplicative order of u is divisible by t. Since φ is monotone under divisibility, φ(ord_U u)≥φ(t)>AQ. The same eligibility holds at the sole residue field of U.

If σ<Q, take b=⌈Q/σ⌉−1. Then U is strictly smaller than exp(Q) and
```math
     Q-C'(AHQ+d)\le Q-\sigma\le\ln|U|<Q ,
     \qquad \varphi(\operatorname{ord}_U u)>A\ln |U| .          \tag{2}
```
These lifts are arbitrary quotients of the native order. Containment of the original modular kernel, or of a prescribed conductor, is not required: the transfer proceeds through the native word.

Under a smaller-ring fair-entropy induction E_{⌈log₂|V|⌉}(v)≥c_{<p}ln |V| for all eligible monogenic rings V of size less than p=e^Q, take the marked irreducible source at an original high-order x∈F_p. If E_m(x)+Δ≥E_m(α) with m=⌈log₂p⌉ as supplied by the every-prime plateau comparison, reducing a native prefix into U and appending independent bits gives
```math
             E_m(x)+\Delta\ge c_{<p}\,[Q-C'(AHQ+d)] .           \tag{3}
```
Require C'(AH+d/Q)<1 for the informative descent. On a slow source H≪h, d≪mh/ln(2+1/h), so the relative loss in log size is O_A(h). Under the signed norm condition d ln m+(m−1)H<Q, Δ=0 and the analogous support comparison holds. Repeated multiplicative losses in (3) are not summable by this argument, and the lower bound concerns smaller rings, not just smaller fields. [Every-prime comparison](../research/lehmer-mahler-measure/how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md#paying-for-the-degree-of-the-selected-polynomial)
