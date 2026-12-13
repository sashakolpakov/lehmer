# What one slow choice of binary positions forces at every prime

Take a prime p, a nonzero residue x, N=⌈log₂ p⌉, and a nonempty set J of m positions among the first N. Let Q be the collision probability of two independent fair binary sums on J and put h=−ln(Q)/m. There are absolute positive constants c,C with the following property for sufficiently large p.

If h ln(2m)≤c, a signed difference supported on a subset of J in an interval of length at most C hN has, after translation, a monic irreducible factor P with

    P(x)=0 mod p,     1≤d=deg P≤C hN,     s=ln M(P)≤C h.                (1)

The factor has unit constant term. At every root α of P and for every signed polynomial W on the original N sites with at most m nonzero terms,

    W(x)=0 mod p   if and only if   W(α)=0.                             (2)

Thus the same P recovers the partition into equal endpoints on every mask having ≤m sites. If h ln(2N)≤c the full N-site binary partition is recovered as well.

## Finding a short relation on the given positions

Convolving all other digits with one fair bit gives Q≤1/2. Hence hm≥ln 2 and hN≥ln 2. Choose n=⌈4hN/ln 2⌉. The smallness assumption gives n≤N for large N and h<ln 2/4. Split the N sites into ⌈N/n⌉ intervals. One intersection with J has j≥m/⌈N/n⌉ sites, whence j ln 2>hm. If its words were distinct its collision probability would be 2^(−j)<Q, whereas adding independent bits can only decrease collision probability. This supplies a nonzero signed difference from those j positions evaluating to zero at x. Translate its first occupied position to zero. The resulting polynomial W has degree <n and both extreme coefficients are units.

At least one monic irreducible factor P vanishes at x. The bound M(P)≤M(W)≤‖W‖₂≤√m gives s≤(ln m)/2. Also d<n≤C hN. The argument works for any such factor of this return.

## Using the factor on a longer interval

For a signed polynomial U on at most m sites in [0,L), a nonzero U(α) has integral norm of log absolute value at most d ln(2m)+(L−1)s. Multiply |U(λ)|≤m max(1,|λ|)^(L−1) over the conjugates. If the bound is below ln p, a modular zero would force the nonzero norm to be divisible by p. Conversely P divides every native return. Translating the positions preserves these equalities.

Take L=⌊c₀N/(1+s)⌋ for a sufficiently small fixed c₀>0. This tends uniformly to infinity since s≤(ln m)/2. By d≤C hN and h ln(2m)≤c the preceding log norm is below ln p, since ln p>(N−1)ln 2. At a nontorsion unit of log measure s the native maximum atom on j arbitrary positions is at most exp[−j I(s)], with I(s)≥c₁ min(1,s). This bounds collision probability as well. For v=√(1−exp(−2s)), the function I(s)=v arctanh(v)−s is increasing and I(s)/s→1 at zero. The bound is trivial at s=0. [Arbitrary-mask estimate](../../solved-conjectures/research/lehmer-mahler-measure/independent-alphabets-in-consecutive-binary-blocks.md) · [Gaussian proof](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md)

Apply the estimate on the densest intersection of J with the ⌈N/L⌉ intervals and use exact norm transfer. This gives h≥c₂ min(1,s)/(1+s). If s≥1 it gives h≥c₃/ln(2m), contradicting the hypothesis for sufficiently small c. Thus s<1 and s≤C h. Using this and d≤C hN in the norm bound with L=N gives (2). Under h ln(2N)≤c the same estimate with ln(2N) bounds the norm for every signed difference on all N sites.

## Size of the remaining loss

For every sufficiently large prime, every x of order greater than 2N², and every mask J, this recovers

    ln |{∑_{j∈J} e_j x^j : e_j∈{0,1}}| ≥ −ln Q ≥ c₄ |J| B(N),
    B(N)=[ln ln(5N)/ln(2N)]³.                                         (4)

If h ln(2m)>c then h>c/ln(2N), which dominates B(N) for large N. Otherwise (1) applies. If P=Φ_k then φ(k)=d≤N, ord_p(x) divides k, and k≤2φ(k)² by prime factorization. This contradicts the order assumption. Dobrowolski gives s≥c₅ B(N), which with (1) proves (4). Cauchy–Schwarz gives the support bound. On an empty mask both logarithms are zero. [Dobrowolski](https://doi.org/10.4064/aa-34-4-391-401)

An earlier all-prime theorem gives (4) already at ord_p(x)≥N. The conclusion here is the short factor determined by an individual slow mask and the exact equality test (2). All conclusions (1) and (2) also apply if the input h is defined as the logarithm of the number of distinct sums divided by m, since that quantity is at least the collision rate used in the proof. The estimates permit the measure of P to tend to one with increasing degree. [Earlier arbitrary-mask theorem](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md)

For fixed q, a nontorsion P obtained in (1) when h is sufficiently small cannot acquire q+1 narrow coefficient blocks by multiplication by cyclotomic factors unless P divides each block separately. The width criterion is W≤c_q D/ln(2D) at spacing D. This applies to any such cyclotomic multiple, whose log measure equals s. [Divisibility of the separate blocks](when-every-coefficient-block-must-vanish-separately.md)
