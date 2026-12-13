# Primes avoiding every polynomial on a fixed small-measure list

There is an absolute $`h_*>0`$ with the following property. Let $`\mathcal F`$ be any fixed finite family of minimal polynomials of nontorsion algebraic units of logarithmic Mahler measure at most $`h_*`$. A positive natural density of primes have **no root of any polynomial in $`\mathcal F`$** in the prime field. The conclusion allows intersections among the splitting fields. In particular, no such finite product has a root modulo every prime.

More precisely replace each unit by the primitive generator of its rational multiplicative line in its stable power field, and discard duplicate Galois orbits of lines. Let $`t_i`$ be the number of minimal nonsingleton permutation blocks on the conjugate lines of the $`i`$th remaining unit. The density just asserted is at least $`4^{-\sum_i t_i}`$. There is also a lower bound depending only on the number of remaining source orbits. The empty family has density one.

## A simultaneous derangement of the conjugate lines

We use the following finite group statement. Suppose a finite group $`G`$ acts on finitely many sets $`\Omega_i`$, with image $`H_i`$ in each action. Each set has a preserved partition into $`t_i`$ blocks of size $`b_i\ge7`$ with $`t_i\lt b_i`$. Assume

```math
                 A_{b_i}^{\,t_i}\ \le H_i\ \le S_{b_i}\wr S_{t_i},
```

where each alternating factor acts naturally on its own block and fixes all other blocks pointwise. At least a fraction $`4^{-\sum_i t_i}`$ of $`G`$ fixes no point on any of the sets.

Pass to the joint image and induct on the distinct block sizes. Let $`B`$ be the largest size. Map $`G`$ to all actions of smaller block size together with the permutations of the blocks (as sets) of each size-$`B`$ action. Denote the kernel by $`K`$. The quotient has no section isomorphic to $`A_B`$. Indeed every factor in the target is a symmetric group of degree below $`B`$ or a subgroup of a wreath product for which both the block size and the block count are below $`B`$. Every subgroup of a symmetric group of degree below $`B`$ has order less than $`|A_B|`$. The property of having no $`A_B`$ section is preserved by extensions, subgroups and finite products, by intersection with the normal subgroup and projection to the quotient.

In a size-$`B`$ action the image of $`K`$ fixes each block as a set and contains every individual $`A_B`$ factor. Otherwise the simplicity of that factor would put a copy of it in a quotient of $`G/K`$. Hence the last term $`K_\infty`$ of the derived series of $`K`$ projects onto every alternating factor and into the product of these factors. It is a direct product of diagonal copies of $`A_B`$ on disjoint groups of blocks, by the subdirect-product lemma for nonabelian simple groups. Two coordinate blocks in one diagonal group carry naturally equivalent actions of this copy: their action maps differ by an automorphism of $`A_B`$, and at $`B\ge7`$ all such automorphisms are induced by permutations of the letters. The equivariant bijection between two such blocks is unique because the centralizer of the natural alternating group is trivial. [Diagonal subgroups and equivariant bijections for alternating blocks](../../solved-conjectures/research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md#ruling-out-linked-alternating-factors)

Condition on a coset of $`K_\infty`$ whose elements already have no fixed point in the smaller actions. A representative $`g`$ permutes the diagonal factors by conjugation and the blocks by their given actions. A block moved by $`g`$ remains moved throughout the coset. If $`g`$ preserves a block, it normalizes the unique diagonal factor acting on it. On any two preserved blocks of that same factor, $`g`$ induces the same permutation under their equivariant identification: the two permutations realize the same automorphism of the diagonal factor and its centralizer on a block is trivial.

Multiplying $`g`$ by a uniform element of one such factor therefore selects a uniform permutation in one parity coset on every preserved block in that diagonal group, with identical permutations after identification. In either parity coset of $`S_B`$, at least a quarter of the permutations are fixed-point-free. To see this, inclusion-exclusion through order three gives total derangement proportion at least $`1/3`$. The difference between the numbers of even and odd derangements is $`(-1)^{B-1}(B-1)`$, by signed inclusion-exclusion (the signed sum on at least two unfixed letters vanishes). Thus either parity proportion is at least $`1/3-(B-1)/B!\ge1/4`$. The choices on the different diagonal factors are independent. This bounds the conditional proportion of simultaneous derangements on the size-$`B`$ actions below by $`4^{-\sum_{b_i=B}t_i}`$. The inductive bound for the smaller joint image now proves the group statement.

## A density floor independent of the degrees

Let $`m`$ be the number of the transitive actions. Define $`f_0=1`$ and $`f_{j+1}=f_j4^{-1/f_j}`$. The proportion of simultaneous derangements is at least $`f_m>0`$, regardless of the degrees or the block counts. When $`\min_i b_i>\max_i t_i`$, it is at least $`4^{-m}`$.

For this refinement let $`J_B(g)`$ be the number of blocks preserved by $`g`$ in all actions of size $`B`$, and let $`m_B`$ count these actions. In the coset argument, only diagonal factors containing a preserved block impose a restriction. Their number is at most $`J_B(g)`$, which is constant on each coset of $`K_\infty`$. If the proportion already clearing all smaller actions is $`u`$, the new proportion is therefore at least

```math
 \mathbb E[\mathbf 1_{\rm smaller\ clear}\,4^{-J_B}]
 \ge u\,4^{-\mathbb E[J_B\mid\mathrm{smaller\ clear}]}
 \ge u\,4^{-m_B/u}.
```

Indeed every block action is transitive, so its mean number of fixed blocks is one by Burnside's lemma. For $`F_a(u)=u4^{-a/u}`$, the function increases in $`u`$ and satisfies $`F_{a+b}(u)\ge F_b(F_a(u))`$ for $`a,b\ge0`$. Iterating through all block sizes proves the bound $`f_m`$.

If every block size exceeds every block count, take the kernel of the action on all sets of blocks at once. Its quotient has no section isomorphic to any of the selected alternating groups, by the same order comparison. The terminal derived subgroup is a direct product of diagonal copies among the isomorphic simple factors. With $`J`$ counting all preserved blocks, the coset estimate and Jensen now give $`\mathbb E4^{-J}\ge4^{-m}`$. In particular a succession of fixed finite catalogues whose prime-root densities tend to one must involve an unbounded number of distinct source orbits. In the stated common size range, a root density at least $`1-\eta`$ requires $`m\ge\ln(1/\eta)/\ln4`$.

## Application to prime reductions

For a nontorsion unit $`\alpha`$, choose $`m`$ divisible by the orders of all roots of unity occurring as ratios of its conjugates. In $`K=\mathbb Q(\alpha^m)`$ the rational line of $`\alpha`$ in the multiplicative group modulo torsion has a primitive unit representative $`u`$. Every positive power of $`u`$ generates $`K`$, and $`0\lt\ln M(u)\le\ln M(\alpha)`$ by taking the relative norm of $`\alpha`$ to $`K`$. Moreover $`K\subseteq\mathbb Q(\alpha)`$. [Stable power field and norm descent](../../solved-conjectures/research/lehmer-mahler-measure/counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md#the-smallest-measure-and-degree-on-one-line)

For a fixed measure ceiling, such as two, the independent-alternating-block theorem applies to all sufficiently large degrees of these reduced units. The block count is bounded by a fixed power of the logarithm of the degree, and the block size is at least the degree divided by twice that block count. Thus $`b_i\ge7`$ and $`t_i\lt b_i`$ at all sufficiently large degrees. There are only finitely many nontorsion units under that measure ceiling with smaller degree. Choose $`h_*>0`$ below their minimum positive log measure and below $`\ln 2`$. [Independent alternating actions on conjugate lines](../../solved-conjectures/research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md)

Apply the group statement to the joint Galois action on the conjugate lines of all the selected primitive units. In the full compositum of the original splitting fields its simultaneous derangements occupy the same fraction by uniformity on a quotient. This condition is stable under conjugation. Chebotarev's theorem gives this fraction as a natural prime density. After omitting the finitely many ramified primes and those dividing the discriminants of the given polynomials, a root of an original polynomial in the prime field would mean that Frobenius fixes some conjugate of $`\alpha`$. It then fixes the conjugate subfield $`K`$ pointwise and thereby one of the primitive unit's conjugate lines. This contradicts the chosen Frobenius condition. [Chebotarev and Frobenius fixed points](../../solved-conjectures/research/lehmer-mahler-measure/which-prime-field-cayley-graphs-have-polynomially-small-gaps.md#what-uniform-spectral-estimate-would-settle-lehmer)

### Prescribing a residue class or a solvable Frobenius condition

Let $`E/\mathbb Q`$ be any fixed finite solvable Galois extension. One may prescribe any Frobenius conjugacy class in $`E`$ and still avoid the finite family on positive relative density. In the group induction, include the action on $`E`$ in the initial quotient and condition on any one element there. A solvable group has no nonabelian simple section, so the normal subgroups used to clear each successive block size can still be chosen inside the kernel on $`E`$. Their coset argument gives relative fraction at least $`4^{-\sum_i t_i}`$ for every prescribed element. Taking the union over its conjugacy class and applying Chebotarev proves the assertion. In particular the simultaneous avoidance holds inside every fixed reduced arithmetic progression.

There is also a statement about one absolute Galois automorphism. Prescribe any automorphism of the maximal solvable extension of $`\mathbb Q`$. For each finite subextension that is Galois over $`\mathbb Q`$, agreement with this prescription is a closed condition in the absolute Galois group. Being a derangement on any one of the small-measure conjugate-line sets is also closed. Every finite subfamily of conditions can be met by the preceding argument, and compactness gives a single absolute automorphism meeting all of them. Its fixed field contains no nontorsion unit of logarithmic Mahler measure at most $`h_*`$, since fixing such a unit would fix its corresponding conjugate line. This compactness statement gives existence of an automorphism; prime densities above concern finite families.

## One sequence of primes for all the eligible cyclic graphs

Choose a fixed $`C>1`$ with $`(\ln2)/C\lt h_*`$. At width $`n=\lfloor C\log_2 p\rfloor`$, use the additive Cayley graph on the signed first $`n`$ powers of $`y`$ with the normalized Laplacian. For each fixed $`e>0`$ its spectral gap at any multiplier of order at least $`(\log_2p)^2`$ is greater than $`p^{-e}`$ simultaneously on a positive natural density of primes. Indeed the all-prime gap criterion detects every such failure by a root of a member of the fixed finite list

```math
  \{P:\ P\text{ a monic nontorsion irreducible unit polynomial},\quad
                    C\log_2 M(P)+(e/2)\deg P\le1\}.
```

Every listed polynomial meets the small-measure condition. Applying simultaneous avoidance gives the assertion, with the density bound from the first paragraph for this particular list. [All-prime classification, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/which-prime-field-cayley-graphs-have-polynomially-small-gaps.md)

In particular there is one increasing sequence of primes $`p_j`$ for which all these graphs have gap at least $`p_j^{-o(1)}`$ and positive-step diameter at most $`p_j^{o(1)}`$. Select $`p_j`$ beyond the finite thresholds from the positive-density set for $`e=1/j`$. The primes can at the same time be chosen in any prescribed invertible profinite residue, in the sense that for each fixed modulus they eventually lie in its prescribed class: impose the corresponding class modulo $`j!`$ at stage $`j`$. For the directed diameter, make the positive-step averaging operator lazy. Its nontrivial eigenvalues have modulus at most $`\exp(-\lambda/4)`$ when the signed normalized spectral gap is $`\lambda`$. Fourier inversion puts positive mass on every target after $`O((\ln p)/\lambda)`$ steps. The density above is for each fixed $`e`$; the sequence chosen diagonally has no asserted positive density.

For every fixed $`0\lt\delta\le1/C`$ and $`\varepsilon>0`$, these same primes eventually have no $`(\delta,\varepsilon)`$-very bad witness. The order threshold $`\sqrt{p/\log_2p}`$ of such a witness exceeds the graph cutoff for large $`p`$. At degree $`n-1\le(\log_2p)/\delta`$, set $`K=\lfloor 2^{\varepsilon(n-1)}\rfloor`$. The simultaneous positive-step diameter is eventually at most $`K`$, so each residue has a representation with all coefficients from zero through $`K`$. The allowed value set then has $`p>p^\delta`$ elements. This conclusion holds for fixed parameters on the diagonal sequence. Lehmer's equivalent density-one criterion remains open. [Definition of very bad primes and fixed-parameter density](../../solved-conjectures/research/lehmer-mahler-measure/the-density-of-very-bad-primes-at-fixed-parameters.md)


### The gap exponent at every multiplicative order

The same diagonal sequence has the following more precise description. Uniformly over **all** $`y\in\mathbb F_{p_j}^\times`$, with $`q=\mathrm{ord}_{p_j}(y)`$ and $`n=\lfloor C\log_2p_j\rfloor`$,

```math
 \frac{\ln^+(1/\lambda(p_j,y,n))}{\ln p_j}
       =\frac{2}{\varphi(q)}+o(1),\qquad
 \frac{\ln D_+(p_j,y,n)}{\ln p_j}
       =\frac{1}{\varphi(q)}+o(1).
```

In particular arbitrarily slowly growing multiplicative orders already give subpower positive-step diameter along these primes. For each fixed $`e>0`$, the bounded-recurrence argument preceding the gap classification applies at every order before excluding cyclotomic polynomials. It places any frequency with gap at most $`p^{-e}`$ at a root of a marked irreducible polynomial satisfying the same degree-and-measure inequality as above, now allowing cyclotomic factors. Its degree is at most $`2/e`$. For all sufficiently large $`j`$, the nested noncyclotomic lists with exponent $`1/j`$ already include every noncyclotomic member at exponent $`e`$, and $`p_j`$ avoids their roots. The finitely many remaining polynomials have the form $`\Phi_m`$, $`\varphi(m)\le2/e`$. Once $`p_j`$ exceeds their conductors, their prime-field roots have order exactly $`m`$. This proves the upper gap exponent at each fixed order and makes the exponent tend to zero whenever $`q\to\infty`$. [Bounded recurrence and degree bound, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/which-prime-field-cayley-graphs-have-polynomially-small-gaps.md#from-a-low-eigenvalue-to-a-bounded-recurrence)

Conversely at any fixed $`q`$ use $`P=\Phi_q`$ in the trace-dual box argument. All $`\varphi(q)`$ conjugates have modulus one, and therefore that bound gives $`\lambda(p,y,n)\ll_q p^{-2/\varphi(q)}`$ at every sufficiently large prime with an order-$`q`$ generator. The fixed-order and growing-order statements imply the uniform formula by taking a constant-order or growing-order subsequence of any purported exceptions. Finally the signed gap and the positive-step diameter obey $`c/\sqrt{n\lambda}\le D_+\le C' n\ln(2p)/\sqrt\lambda`$ without an order restriction. Their normalized logarithms differ by the indicated factor two up to $`O(\ln\ln p/\ln p)`$. [Trace-dual construction](../../solved-conjectures/research/lehmer-mahler-measure/which-prime-field-cayley-graphs-have-polynomially-small-gaps.md#constructing-the-low-character-at-every-reduction-of-a-listed-polynomial) · [Diameter bounds](../../solved-conjectures/research/lehmer-mahler-measure/which-prime-field-cayley-graphs-have-polynomially-small-gaps.md#the-largest-possible-diameter-exponent)

For each fixed tolerance $`\eta>0`$, the primes where both displayed errors are at most $`\eta`$ also have positive lower density. Use the fixed finite avoidance list at $`e=\eta/4`$. Outside the finitely many orders with $`\varphi(q)\le2/e`$, both gap exponents compared in the first formula are then at most $`e`$. For the finite remaining orders the preceding fixed-order estimates apply at every sufficiently large prime: any other bounded nontorsion factor in a fixed threshold test has nonzero resultant with $`\Phi_q`$. The diameter comparison transfers the same tolerance for all sufficiently large primes. The lower density here can depend on $`\eta`$.
