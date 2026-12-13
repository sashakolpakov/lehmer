# Embedding several integer columns in one ordinary binary window

Let $`x\in\mathbb F_p^\times`$, $`S_n(x)=\{\sum_{i=0}^{n-1}e_ix^i:e_i\in\{0,1\}\}`$, and let $`K_n(x)`$ be the reciprocal collision probability of two independent fair words. Set $`r=\lfloor\log_2K_n(x)\rfloor`$. Write $`A_j(T)=\sum_{i=0}^d a_{ij}T^i`$ for finitely many integer polynomials, and put $`B=\max_i\sum_j|a_{ij}|`$. If

```math
                (d+1)Br+d\lt n,                                         \tag{1}
```

then a translate of the entire subset-sum set of $`A_1(x),\ldots,A_m(x)`$ is contained in $`S_n(x)`$. In fact each $`A_j(x)`$ has a signed representation on strictly positive sites below $`n`$, and the supports of these representations are pairwise disjoint. The translation accounts for reversing the selected bit at each negative site.

## A common positive-site representation of one

A list is dissociated if all its binary sums are distinct. Every dissociated sublist of the $`n`$ powers has size at most $`r`$. Indeed, conditional on the other bits, every fiber has probability at most $`2^{-v}`$ for a dissociated sublist of size $`v`$. Averaging bounds the largest atom, hence the collision probability, by the same number.

For $`q=d+1`$ use the list $`x^{qk}`$, $`0\le k\le Br`$. Sweep indices from largest to smallest, retaining each one that maintains dissociation. Remove the retained indices. Repeat this sweep $`B`$ times on the remaining list. The total number removed is at most $`Br`$, so an index $`k_0`$ survives. At the moment it was considered in each sweep, it created a signed relation involving itself and indices already retained in that sweep. Its coefficient in the relation is $`\pm1`$, since the retained indices are dissociated. Divide through by $`\pm x^{qk_0}`$. This yields $`B`$ signed representations $`H_\ell(x)=1`$, with pairwise disjoint supports on positive multiples of $`q`$ at most $`qBr`$. This descending order ensures positive sites. [Disjoint dissociated sublists for a single integer relation](../../solved-conjectures/research/lehmer-mahler-measure/turning-a-bounded-integer-return-into-one-signed-binary-collision.md#converting-integer-coefficients-to-signed-digits)

For a fixed row $`i`$, allocate distinct indices $`\ell`$ to the $`\sum_j|a_{ij}|`$ required copies of the summand $`x^i`$, using signed words $`\mathrm{sgn}(a_{ij})x^iH_\ell(x)`$. This gives disjoint supports within that row. Distinct rows lie in different residues modulo $`q`$. Consequently the signed representation of each column is supported on sites disjoint from all other columns and (1) gives the stated width. Add the sum of all powers on its negative sites across all columns as one fixed translation. Each negative bit is then on exactly when the corresponding column bit is off. The assertion is immediate if $`B=0`$.

For $`d=0`$ this shows, at every mark with $`2r<n`$, that the residue two already has a signed representation on the positive sites $`1,\ldots,2r`$ by summing two disjoint copies of one. More generally every fixed integer matrix admits this disjoint representation whenever $`r/n\to0`$ along a sequence, for all sufficiently large members.

## The quadratic transform

Take the columns $`A_j(T)=(T^2-2)^j`$ for $`0\le j<m`$ and $`d=2m-2`$. The largest absolute row sum becomes

```math
 B_m=\max_{0\le i\lt m}\sum_{j=i}^{m-1} 2^{j-i}\binom{j}{i}
          \asymp\frac{3^m}{\sqrt m}.                                  \tag{2}
```

For each $`j`$, the row entries in that column divided by $`3^j`$ form the mass function of $`\mathrm{Bin}(j,1/3)`$. Its maximum is comparable to $`1/\sqrt{j+1}`$ by Stirling's formula. The final column gives the lower bound. Summing the individual maxima gives the upper bound since $`\sum_{j<m}3^j/\sqrt{j+1}\ll3^m/\sqrt m`$. Thus (1) gives a translated copy of all transformed $`m`$-bit endpoints inside the original $`n`$-bit cube whenever $`C r\sqrt m\,3^m+2m\le n`$ with a suitable absolute $`C`$. This applies at every prime regardless of the transformed collision count. If $`r=o(n)`$, widths as large as $`(1-o(1))\log_3(n/r)`$ can be guaranteed when $`n/r\to\infty`$. The scale here is one and the signed column representation allows binary recoding with one fixed choice of output positions per input bit. [Sharp limits on affine copies at negative Salem sources](how-much-of-the-quadratic-trace-cube-fits-in-a-negative-salem-base.md)
