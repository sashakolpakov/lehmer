# How many large order-matrix eigenvalues can come from low-measure generators?

Set $q=\ln p$, $m=\lfloor\sqrt q\rfloor$ and $t=\lceil q/8\rceil$. At an exact order $s>\sqrt p$ use the real symmetric two-lag matrix $W_s$ on all retained generators. A retained $z$ has at most $e^{m/2}$ binary subset sums on its first $m$ powers, and has a marked nontorsion algebraic unit of degree at most $m$ and logarithmic Mahler measure $H_z<\ln 2$. Write $n_s(\delta)$ for the number of eigenvalues strictly above $p^{1/2-\delta}$, counting multiplicity. The matrix can be constructed from the field residues and the measured frequency sets. [Matrix definition and two-lag field classification](the-large-eigenvalues-at-one-order-from-two-consecutive-dilations.md)

## An upper bound as the threshold approaches the square-root scale

Let $Q=\ln X$, $D=\lceil\sqrt{\ln(2X)}\rceil$ and prescribe any $0<\delta=\delta_X\to0$ for the dyads $X<p\le2X$. For absolute $c,C>0$, put

    D₀ = exp(c δ^(−1/3) ln(1/δ)).

Apart from $o(X/\ln X)$ primes in each dyad, simultaneously over all orders in the indicated range,

    n_s(δ) ≪ D/√D₀        for   √p < s ≤ p^(1−C δ^(1/12)).               (1)

If $D_0>D$ the count is zero there. In fact, outside the same exceptional set one also has

    Σ_s n_s(δ) ≪ (D/√D₀) τ_{≤D/D₀}(p−1)                                 (2)

over these orders, where the divisor count is truncated at $D/D_0$. The exceptional sets can depend on the prescribed sequence. Taking the union of the good parts of consecutive dyads gives a prime set of relative natural density one.

Here is the passage from the spectrum to the arithmetic count. On the common good set of the two-lag theorem with $A=3$, entries in incompatible fields have logarithm $O(D\ln(2Q))$. Within a compatible class their logarithms equal $q/2-(t+1)\max(H_i,H_j)+O(D\ln(2Q))$. The total number of indices is at most $D3^{D+1}$, by counting signed prefix relations and their roots. Delete the indices with $H_i\le16\delta$. In the remaining compatible entries the margin $(t+1)\max(H_i,H_j)-\delta q$ is at least $q\max(H_i,H_j)/16$. Dobrowolski's bound gives uniformly

    H_i ≥ c₁ [ln ln(3D)/ln(3D)]³.

This margin dominates $D\ln(2Q)$ and the logarithm of the dimension, independently of how quickly $\delta$ tends to zero. The remaining principal matrix has absolute row sums below the eigenvalue threshold. Interlacing bounds $n_s(\delta)$ by the number of deleted indices at that order.

Use the finite catalogue of all conjugates of all irreducible monic unit factors in signed words of width at most $D$, retaining only nontorsion labels of measure $H\le16\delta$. Its cardinality is $\exp(O(D))$. At each prime choose a common reduction place on the algebraic closure and use the labels reducing there. For a label $\beta$, let $u$ be its least positive power degree. The norm to its power-stable field has degree $u$ and the same logarithmic Mahler measure. Applying Dobrowolski there and decreasing $c$ gives $u\ge D_0$. This already proves the assertion when $D_0>D$. [Stable field and norm](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#passing-to-a-power-stable-field)

Otherwise put $T=\lfloor\kappa\delta^{-1/12}\rfloor$, with $\kappa>0$ a small absolute constant. The nonempty catalogue implies $T=O((\ln(2D))^{1/4})$ by the Dobrowolski bound. We give the prime-exclusion estimate because the original binary-rank catalogue on a longer word is not assumed here. If $T$ multiplicatively independent catalogue units reduce into one subgroup of size at most $Y=(2X)^{1-4/T}$, take $V=\lceil Y^{1/T}\rceil$. Two distinct vectors in $\{0,\ldots,V\}^T$ give the same residue product. For any fixed tuple and nonzero difference of vectors, the product minus one is a nonzero algebraic integer in a field of degree at most $D^T$. Its logarithmic absolute norm is at most $D^T(\ln2+16\delta T V)$, also for negative exponents since the labels are units. Counting its dyadic prime divisors, summing over tuples and vectors, and taking logarithms bounds the number of exceptional primes by

    exp((1+1/T)(1−4/T) ln(2X) + O(T[D+ln(2D)+ln(2T)])).

Here $T^2(D+\ln(2D)+\ln(2T))=o(Q)$. Hence for large $X$ this count is at most $X\exp(-Q/T)$ and is $o(X/\ln X)$. On the remaining primes the subgroup labels have rank less than $T$. This counting permits the subgroup and its order to depend on the prime.

For clarity the [growing-rank packing for units of small Mahler measure](how-many-slow-generators-can-share-an-order-or-a-multiplicative-pattern.md#tracking-how-many-independent-units-are-allowed) only needs degree $\le D$, measure $\le16\delta$, and rank $\le T$ at this step. In a dyadic stable-degree band $v\le u<2v$ it gives at most

    exp(O(T⁴[ln(2T)+ln ln(3v)])) ≤ v^(1/4)

possible reduced seeds, with torsion phases included. The absolute constants absorb 16. The last inequality follows first at $v=D_0$ on decreasing $\kappa$, and thereafter by monotonic decrease of the ratio of the bracket to $\ln v$. Every mark from one seed $z$ satisfies $y^e=z$ for some $1\le e\le D/v$. For fixed order $s$, one has $\gcd(e,s)=s/\operatorname{ord}(z)=a$. For each $e/a$ the value $y^a$ is prescribed in the subgroup of order $s/a$, and has at most $a$ preimages in the order-$s$ subgroup. A seed therefore gives at most $D/v$ different marks of that order. Summing the geometric series in $v$ gives $O(D D_0^{-3/4})$, which implies (1) upon taking $C$ with $C\delta^{1/12}\ge4/T$.

For (2) apply the [large-prime-divisor cover of all low orders](counting-slow-multipliers-over-all-orders-below-a-power-of-the-prime.md#a-range-of-orders-approaching-the-full-group), increasing $C$ so that $C\delta^{1/12}\ge10/T$. Its hypotheses are $T\to\infty$ and $T=O(Q^{1/12})$, verified above. Outside another $o(X/\ln X)$ primes the orders under consideration lie in at most $2^{T^2+O(1)}$ subgroups of size at most $Y$. Across all orders, one seed in the band costs at most $(D/v)\tau_{\le D/D_0}(p-1)$ marks by summing $\gcd(e,p-1)$ over $e\le D/v$. Since $2^{T^2+O(1)}\le D_0^{1/4}$ for small enough $\delta$, summing the preceding band bound gives (2).

The earlier arithmetic estimates assumed a bound on dissociated rank on a word of length comparable to $\ln p$. Here the spectral cutoff imposes a measure bound; the signed word of length $m$ supplies the complete catalogue and its degree bound. Equation (1) is $o(m)$ below its order cutoff. It leaves open the fixed-$\delta$ test at orders arbitrarily close to $p$ in the exponent.

## Distinct heights in one compatible field give distinct large eigenvalues

On the same two-lag good set fix $0<\delta\le\delta_{\max}<1/2$, allowing $\delta$ to depend on the dyad. Put $w=\delta q/(t+1)$ and $e=C_0m\ln(2q)/q$, with $C_0$ sufficiently large. In a given order write $G_s(v)$ for the number of pairs (compatible marked-field class, distinct Mahler measure $H\le v$) among its generators. Let $A_s(v)$ be the number of such generators of measure $\le v$ modulo inversion and sign, using only transformations that stay at this exact order. Then

    G_s(w−e) ≤ n_s(δ) ≤ A_s(w+e).                                         (3)

Take counts with a negative cutoff to be zero. The upper uses the exact symmetries: replacing $x$ by $x^{-1}$ scales $B_x$ by $x^{t-1}$, and replacing $x$ by $-x$ leaves $B_x$ unchanged. These operations preserve the binary subset-sum count by reversing sites or complementing the odd bits. Since $C_x(v)=C_x(v^{-1})=C_x(-v)$, equivalent generators have identical rows and columns of $W_s$. Inversion or sign also preserves the marked Mahler measure: the reversed polynomial or the substitution $T\mapsto -T$ gives the corresponding label. Omitting zero eigenvalues, this matrix is the compression to one index per orbit with entries multiplied by the square roots of the two orbit sizes, each size at most four. Delete the compressed indices with $H\le w+e$. The two-lag entry estimates and the dimension bound give absolute row sums below $p^{1/2-\delta}$ on what remains. This proves the upper in (3).

For sufficiently large $d$, the retained units of a compatible degree-$d$ field all belong, modulo roots of unity, to the same rational line of its unit lattice. Indeed the product of two of their absolute heights would be at most $(\ln2/d)^2$, violating the lower bound for two independent units once $d$ is large. Write them as $\zeta\eta^k$ on its primitive line. Distinct measures differ by at least $d h(\eta)$, which is $\gg[\ln\ln(3m)/\ln(3m)]^3$ by Dobrowolski, also when $\deg\eta<d$. In bounded degrees there are only finitely many such units, so distinct measures there are separated by an absolute positive constant. [Compatible unit lines and the cited Amoroso–Viada bound](when-two-square-root-sized-frequency-sets-detect-the-same-number-field.md#size-of-one-compatible-family-and-the-diagonal-obstruction)

Take one index for each pair counted by $G_s(w-e)$ and write $D_i=W_{ii}$. On this principal matrix divide the $(i,j)$ entry by $\sqrt{D_iD_j}$. Within one compatible class the resulting off-diagonal logarithm is at most

    −(t+1)|H_i−H_j|/2 + O(m ln(2q)).

The height separation dominates the error and the logarithm of the entire matrix dimension. Across different classes the numerator is $\exp(O(m\ln(2q)))$, whereas $D_i\ge\exp(q/2-(t+1)\ln2-O(m\ln(2q)))$. Thus the normalized matrix is bounded below, as a quadratic form, by $(1-o(1))I$ by the row-sum bound. Undoing the positive diagonal scaling gives a lower bound $(1-o(1))\min_i D_i$ for every eigenvalue of the selected matrix. All are above the threshold when $H_i\le w-e$. Interlacing proves (3).

This lower bound describes an obstruction even at prime orders: off-diagonal correlation inside one field cannot remove the separate eigenvalues contributed by different heights. For more precision, suppose $\gcd(s,|\mu(K)|)\le2$ for each relevant marked field. Equal measures within a sufficiently large-degree class force its two units to differ, after a possible inversion, by a root of unity. The reduced phase belongs to the order-$s$ group, and the reduction is injective on $\mu(K)$ since $|\mu(K)|\le2d^2<p$. The phase is consequently $1$ or $-1$. This proves $G_s(v)=A_s(v)+O(1)$ under the stated condition; bounded degrees cost $O(1)$ indices by Northcott. In particular the condition holds for prime $s>\sqrt p$. In that range (3) counts the small-measure generators modulo exact symmetries, up to the displayed height margin and the bounded-degree term. No sparseness of those generators at near-full orders follows from sign cancellation in this matrix.
