# Binary subset sums at roots of doubling in prime cycles

In the additive group of $`\mathbb F_p`$, let $`S_n(x)`$ consist of the subset sums of $`1,x,\ldots,x^{n-1}`$. If $`p`$ is odd and $`x^m=2`$ or $`x^m=-2`$, then at **every** width

```math
 \min(n,\log_2 p)-Cm\ \le\ \log_2|S_n(x)|\ \le\ \min(n,\log_2 p).       \tag{1}
```

Every residue occurs by width $`\log_2 p+\tfrac m2\log_2\log(2m)+O(m)`$. All constants are absolute and the inner log is natural. Thus a multiplier with a power equal to $`\pm2`$ at an exponent $`m=o(\log p)`$ achieves the full exponential rate at logarithmic word lengths. Inversion gives the same counts for powers equal to $`\pm1/2`$, by reversing each word and multiplying by $`x^{1-n}`$. The unrestricted finite-cycle question includes multipliers with no such short power. [The minimum over admissible multipliers](the-smallest-geometric-subset-sum-in-a-prime-cycle.md)

More generally take $`R=\mathbb Z[T]/(T^m-b)`$, $`b=2`$ or $`-2`$, and an ideal $`I`$ of finite index $`Q\ge2`$. Both bounds hold with $`Q`$ in place of $`p`$ for binary words evaluated at $`T\bmod I`$. In particular, evaluating one word at $`r`$ distinct roots of the same binomial modulo $`p`$ covers $`\mathbb F_p^r`$ with $`Q=p^r`$, since polynomial interpolation makes the joint evaluation surjective.

For the exceptional multipliers this gives an exclusion proportional to $`\log p`$. Suppose $`n=\lceil c\log_2 p\rceil`$ and $`|S_n(x)|\le p^\delta`$ with $`\delta<\min(c,1)`$. Every positive exponent $`m`$ taking $`x`$ to one of $`2,-2,1/2,-1/2`$ satisfies $`m\ge C^{-1}(\min(c,1)-\delta)\log_2 p`$, directly by (1).

## The coefficient lattice and its sublattices

Use the power basis of $`R`$ and scale coefficient $`j`$ by $`a^j`$, where $`a=2^{1/m}`$ and $`0\le j<m`$. The scaled ideal lattice $`\Lambda`$ has determinant $`Q a^{m(m-1)/2}`$. Multiplication by $`T`$ now acts by a similarity $`A`$ of ratio $`a`$, a cyclic shift with a possible sign. It preserves the lattice in the sense $`A\Lambda\subseteq\Lambda`$. Its characteristic polynomial is irreducible by Eisenstein at two. On the dual lattice $`\Lambda^*`$ the transpose $`A^{\mathsf T}`$ has all the same properties. The power basis and its shifts also arise in the construction of polynomial modular number systems. [Bajard, Marrez, Plantard and Véron, §4](https://thomas-plantard.github.io/pdf/BMPV22.pdf#page=10)

For either lattice $`G`$, let $`\tau`$ be the least of $`\det(U)^{1/k}`$ over its sublattices of positive rank $`k`$. This minimum is attained since the exterior products of lattice basis vectors belong to a discrete lattice in each exterior power. Fix an attaining $`U`$, and let $`B`$ denote the similarity preserving $`G`$. Add $`U,BU,B^2U,\ldots`$ successively, taking the lattice sum. Suppose $`B^jU`$ adds $`r_j`$ dimensions to the previous span $`V`$. The kernel of orthogonal projection onto $`V^\perp`$ on $`B^jU`$ is the image under $`B^j`$ of a rank-$`k-r_j`$ sublattice of $`U`$. Its determinant is at least $`(a^j\tau)^{k-r_j}`$, with determinant one in rank zero. Since $`\det(B^jU)=(a^j\tau)^k`$, the projected lattice has determinant at most $`(a^j\tau)^{r_j}`$. This bounds the factor by which adding the shift increases the preceding determinant. Indeed, the kernel in the enlarged sum contains the preceding lattice with finite index.

The increments $`r_j`$ decrease weakly because applying $`B`$ maps each successive span quotient onto the next one. The span is full after at most $`m`$ additions, since an earlier stabilization would give a proper invariant rational subspace. Thus $`\sum r_j=m`$ and $`\sum j r_j\le m(m-1)/2`$, by the opposite ordering of the indices and the increments padded to length $`m`$. The final lattice sum has determinant at least $`\det G`$. Consequently

```math
 \tau\ge (\det G)^{1/m}a^{-(m-1)/2}.                             \tag{2}
```

Taking $`G=\Lambda^*`$ shows that every sublattice of $`s\Lambda^*`$ has determinant at least one, where $`s=a^{m-1}Q^{1/m}<2Q^{1/m}`$. This property is called weak stability. In particular $`\Lambda/s`$ satisfies the hypothesis of the covering theorem of Letwin, Reis and Rothvoss. For every norm its covering radius is at most an absolute constant times the expected norm of a standard Gaussian vector. [Letwin, Reis and Rothvoss, Theorem 1.2, October 2026 preprint](https://arxiv.org/pdf/2610.29238#page=4)

## Counting the binary sums

Write $`u=Q^{1/m}`$. The Euclidean covering theorem and $`\mathbb E\|Z\|_2\le\sqrt m`$ give a representative of every coset of $`I`$ in the ordinary coefficient ball of radius $`C\sqrt m\,u`$. Passing back from the scaled coordinates only decreases the norm. Choose one such representative per coset and call their set $`V`$.

At any width $`n`$, the $`k_j`$ bits at positions congruent to $`j`$ modulo $`m`$ give every integer in a consecutive interval of length $`2^{k_j}`$ as coefficient $`j`$, each once. For $`b=-2`$ complement the odd-position digits within each progression to translate it to the ordinary binary interval. Thus words correspond bijectively to an integer box of side lengths at most $`2\ell`$, where $`\ell=2^{n/m}`$.

Fix any fiber $`F`$ of this box under reduction modulo $`I`$. Its $`Q`$ translates by $`V`$ are disjoint because they represent different residues. Together they lie in a translated ball of radius $`C_1\sqrt m(u+\ell)`$. Adding disjoint unit cells and using the Euclidean ball volume formula bounds the number of integer points there by $`[C_2(u+\ell)]^m`$. Dividing by $`Q`$ gives an absolute constant $`C_3`$ with

```math
 |F|\le C_3^m\max(1,2^n/Q).                                      \tag{3}
```

This bounds the multiplicity of every residue. Dividing the $`2^n`$ binary words by the maximum multiplicity gives (1).

For full coverage apply the same theorem in the maximum norm, using $`\mathbb E\|Z\|_\infty\le\sqrt{2\log(2m)}`$. Every coset has an ordinary coefficient representative with absolute coordinates at most $`C u\sqrt{\log(2m)}`$. A common translation places these representatives in a binary coefficient cube once $`2^k\ge 2\lceil C u\sqrt{\log(2m)}\rceil+1`$. The corresponding width $`mk`$ gives the claimed cutoff.

There is also an elementary full-coverage proof with width $`\log_2 Q+m\log_2 m+O(m)`$. The integer cube $`[0,\lfloor u\rfloor]^m`$ contains more than $`Q`$ points, giving a nonzero difference $`w\in I`$ with maximum coordinate at most $`u`$ in absolute value. The shifts $`T^j w`$, $`0\le j<m`$, are independent by irreducibility and have absolute coordinates at most $`2u`$. Subtract integer combinations of those shifts to put any representative in their centered fundamental parallelepiped. Its absolute coordinates are at most $`mu`$. Translate that integer box into the binary coefficient cube as before.

## Why separate progressions give a weaker count

For integers $`m,k\ge2`$ put $`N=mk`$. In any prime cycle larger than $`m^2(2^k-1)`$, take the distinct weights $`v_{am+r}=2^a(2r+1)`$, $`0\le a<k`$, $`0\le r<m`$. They satisfy $`v_{j+m}=2v_j`$. Every selection of positions spaced at least $`m`$ apart has distinct binary sums. A nonzero signed difference on those positions has a unique term with the least power of two dividing it, so cannot vanish. The chosen prime preserves every integer sum because the total of all weights is $`m^2(2^k-1)`$.

The whole list thus has at most $`1+m^2(2^k-1)`$ subset sums. With $`m=k\to\infty`$ its logarithmic growth per position tends to zero. The one-step identity $`v_{j+1}=xv_j`$ is the extra hypothesis used in (1). [Injectivity on progressions for exact minimizing sources](why-exact-subset-sum-minimizers-mix-exponent-classes.md#injectivity-on-arithmetic-progressions-at-every-minimizing-width)
