# Shannon entropy averaged over directions

Let X,Y be independent, finitely supported random variables in the complex field. The result also holds in a prime field of size p if the product of their support sizes is at most 2p. Write M_X and M_Y for their largest atoms. For a set Ω of R distinct nonzero scalars, with entropies in nats,

    (1/R) Σ_{s∈Ω} H(X+sY) ≥ (H(X)+H(Y)+ln R)/2 − C[1+ln(1+R M_X M_Y)].     (1)

The loss is absolute when R M_X M_Y is bounded by an absolute constant. The input laws can have arbitrarily many different atom sizes.

## Uniform layers

For a finite probability law μ, choose a positive real threshold t with density a(t), where a(t) is the number of atoms of mass strictly greater than t. Conditional on t, sample uniformly from those a(t) atoms. Integration gives the law μ. The random positive size a satisfies E(1/a)=max μ. Put I=⌊ln a⌋. All eligible sets conditional on I are nested, so their union contains at most exp(I+1) atoms. Consequently H(X)≤H(I)+EI+1. Sample Y by the same construction independently, with size b and index B=⌊ln b⌋.

Let s be uniform on Ω and independent, and write Z=(s,X+sY). Conditional on the two thresholds, the two inputs are uniform on sets of sizes a,b. The weighted projection estimate applied to these sets gives

    Σ_z Pr(Z=z | t,t′)² ≤ 1/(Rab) + C/(R^(3/2)√(ab)) ≤ C₁/(RS),
    S=min(ab,√(Rab)).

In the prime field the support hypothesis also holds for each pair of threshold sets. Both incidence inputs and their common weighted consequence are detailed in [the disjoint-block estimate](how-much-a-disjoint-shifted-copy-of-the-original-word-adds.md).

Choose 0<c≤min(1,1/C₁), take an independent uniform U on (0,1), and set J=⌈cRS U²⌉. Conditional on a,b its atom probabilities decrease in the order 1,2,…, including the last partially filled bin. Its first k atoms have total mass min(1,√(k/(cRS))). Cauchy–Schwarz bounds the mass of any k output atoms conditional on the thresholds by this same quantity. Integrating proves that the decreasing law of J majorizes the law of Z, padding either list with zeros. Hence H(Z)≥H(J) by Schur concavity of Shannon entropy.

## Recovering the size of the layers

Conditional on a,b the continuous variable cRS U² has differential entropy ln(cRS)+ln 2−1. Rounding into intervals of length one can only increase this value, because conditional differential entropy in each such interval is at most zero. Thus H(J|a,b)≥E ln(RS)−C. Also E|ln J−ln(RS)|≤C since J≥cRS U², J≤cRS+1, RS≥1 and E(−ln U)=1.

Put K=⌊(I+B)/2⌋. Independence gives H(I+B)≥max(H(I),H(B)), and at most one parity bit is lost in K. Put D=(ln R−ln(ab))₊. Jensen gives ED≤ln(1+R E(1/a) E(1/b))=ln(1+R M_X M_Y). The identity

    ln(RS)=(3/2)ln R+(1/2)ln(ab)−D/2

shows that the integer T=K−⌊ln J−(3/2)ln R⌋ satisfies E|T|≤C+ED/2. Comparing its law to the law proportional to exp(−|t|) on the integers gives H(K|J)≤H(T)≤C+ED/2. Since K is a function of the sizes,

    H(J) ≥ H(J|a,b)+H(K)−H(K|J)
         ≥ (3/2)ln R + (1/2)E ln(ab) + (H(I)+H(B))/2 − C − ED.

Use the upper bounds for the two input entropies and subtract the slope entropy ln R from H(Z). This proves (1).

## Binary words

Write H_n for the Shannon entropy of the sum of n independent fair bits multiplying powers 1,x,…,x^(n−1). Take disjoint blocks of lengths n,m and slopes x^n,…,x^(n+R−1), requiring the order of x to be at least R. Each two-block distribution extends to the same word of length n+m+R−1 by adding independent digits. In the complex field for infinite-order x, M_n≤C/√n. In the prime field M_n≤1/p+C/√n. The linked note proves these Fourier bounds. Thus for R≤√(nm) and, in the prime field, n+m≤⌈log₂ p⌉,

    H_(n+m+R−1) ≥ (H_n+H_m+ln R)/2−C.

For n=m this removes the former O(ln ln(3R)) loss from one averaging step. Iteration still permits sublinear entropy as a function of the physical word length.
