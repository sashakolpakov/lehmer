# An upper bound from the unfinished primitive parts at a cut

Let $`\alpha`$ be a nontorsion algebraic unit. Read the occupied sites of a signed power word in increasing exponent order. In a primitive factorization, each part stays open from its first site until it returns to zero. Any earlier nonempty prefix of the part has nonzero sum.

For each embedding let $`\rho=|\sigma\alpha|`$. Write $`t`$ for the number of embeddings with $`\rho\ne1`$, counting complex embeddings individually, and $`u`$ for the number with $`\rho=1`$. Define

```math
 A=\left(\prod_{\rho\ne1}|\rho-1|^{-1}\right)^{1/t},
 \qquad w(z)=\left(\prod_{\rho\ne1}|\sigma z|\right)^{1/t}.
```

At a cut before exponent $`j`$, each open part $`B`$ has an integral, nonzero partial value $`z_B=\alpha^{-j}\sum_{i\in B,\ i<j}\epsilon_i\alpha^i`$. For every extendable partial factorization,

```math
                          \sum_{B\ {\rm open}}w(z_B)\le A.
```

Indeed, at an expanding embedding the sum of the magnitudes over all open parts is at most $`\sum_{l\ge1}\rho^{-l}=1/(\rho-1)`$ from their disjoint prefix sites. At a contracting embedding choose any one common completion. Every partial is the negative of its remaining suffix, so disjoint suffix sites give $`\sum_{l\ge0}\rho^l=1/(1-\rho)`$. Generalized Hölder gives the displayed inequality. Multiplication by a power of $`\alpha`$ preserves $`w`$ because the product of the hyperbolic moduli is one.

For a fixed word with $`m`$ occupied sites, write $`S_{B,r}`$ for the raw prefix sum on the first $`r`$ sites of part $`B`$. For every $`k`$,

```math
 \sum_{\pi:\,|\pi|=k}
   \ \prod_{B\in\pi}\prod_{r=1}^{|B|-1}\frac{w(S_{B,r})}{A}
 \ \le\ \binom{m}{k}.
```

Fix the set of $`k`$ sites where parts open. At any such site the new part is forced. At each remaining site the factorization chooses an open part. Give each such choice weight $`w(z_B)/A`$, counting only histories extendable with the chosen opening sites. The sum of outgoing weights is at most one. A part closes exactly when the updated sum is zero, so no further closing choice is necessary. Multiplying the weights and summing over completed histories gives at most one for this opening set. Shift invariance of $`w`$ replaces each cut value by its raw prefix sum. Summation over the opening sets proves the formula.

When $`u=0`$, each open part has $`w(z_B)=|N(z_B)|^{1/t}\ge1`$. Thus there are at most $`\lfloor A\rfloor`$ open parts at every cut. Scanning the word allows at most $`1+\lfloor A\rfloor`$ choices per occupied site, giving the unconditional upper bound $`(1+\lfloor A\rfloor)^m`$ for one fixed word. It depends on the conjugates of the unit.

For $`u>0`$ one still has an upper bound for any factorizations with all part sizes at most $`S`$. Put $`H=\ln M(\alpha)>0`$ and $`B_0=\sum_{\rho\ne1}-\ln(1-\exp(-|\ln\rho|))`$. If $`b`$ parts are open at a cut then

```math
                Hb\le B_0+u\ln(S/2) \qquad (b>0).
```

For an open part let $`l`$ be the distance from the cut index to its last prefix site, and $`r`$ the distance to its first suffix site. All $`l`$ are distinct positive integers, and all $`r`$ are distinct nonnegative integers. At an expanding embedding its cut value has magnitude at most $`\rho^{-l}/(1-\rho^{-1})`$. At a contracting embedding the bound is $`\rho^r/(1-\rho)`$. At a neutral embedding both left and right sums give bounds by their respective numbers of sites, hence the smaller is at most $`S/2`$. The product of all the nonzero integer norms is at least one. Its logarithm is at most $`b(B_0+u\ln(S/2))-H\sum(l+r)`$, since the log moduli on the two hyperbolic sides each have absolute total $`H`$. The distinctness gives $`\sum(l+r)\ge b^2`$. This proves the assertion and yields the corresponding exponential counting bound by the same scan.

The [constant-factor lower bound](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md) implies that at least one cut must have at least $`1/(22h)-1`$ open parts on a hypothetical slow sequence of its templates. In fact, for any fixed word, if $`b_i(\pi)`$ counts the parts open before its $`i`$-th site, then $`\sum_\pi\prod_i(1+b_i(\pi))^{-1}\le1`$ by the same tree argument. For every $`0<\eta<1`$, all but a fraction $`\eta`$ of its factorizations therefore satisfy $`\sum_i\ln(1+b_i(\pi))\ge\ln Z(W)+\ln\eta`$. The outstanding problem is a uniform upper estimate for the unweighted count at consecutive powers, including units with neutral conjugates.
