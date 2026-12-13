# A periodic signed return whose factors vanish at consecutive powers

Let $`n=\lfloor\log_2p\rfloor`$, let $`y\in\mathbb F_p^\times`$ have order above $`p^{1/3}`$, and let $`K`$ count the ordinary binary sums of $`1,y,\ldots,y^{n-1}`$. Put $`L=\ln K`$ and $`D=\ln(n/L)`$. Consider any sequence with $`D\to\infty`$, and fix $`\lambda\ge1`$. Write $`r=\lfloor\sqrt D\rfloor`$, $`M=\lfloor n/r\rfloor`$ and $`D'=\ln(M/(rL))=D-2\ln r+o(1)`$. On the original $`n`$ sites there is one signed word, periodic with period $`M`$, supported on at least $`n(1-O(D^{-1/2}))`$ sites, with at least

```math
 \exp\!\left[\left(1-\frac1{2\lambda}\right)nD-O_\lambda(n\sqrt D)\right]
```

distinct unordered factorizations into disjoint oriented parts. Each part is a signed polynomial $`P`$, with coefficients in $`\{-1,0,1\}`$, satisfying

```math
 P(1)=0\ \text{in }\mathbb Z,\qquad
 \prod_{j=1}^r(T-y^j)\mid P(T)\ \text{in }\mathbb F_p[T],
 \qquad 2r+2\le |\mathop{\mathrm{supp}}P|
 \le 2\left\lceil\frac{\lambda rL}{D'}\right\rceil .
```

No nonempty proper signed subword of a part satisfies all these conditions of vanishing. In particular it is the **same** factorization at all $`r`$ tested multipliers. A part can decompose further at a single multiplier. The upper arity is $`O_\lambda(L/\sqrt D)=o(L)`$. All constants in the assertion are independent of the prime and multiplier. The proof only needs $`\mathop{\mathrm{ord}}_p(y)>n`$ and $`p>r`$; the displayed order cutoff matches the finite-group Lehmer problem. [Layer inequality](short-primitive-relations-forced-by-one-subset-sum-layer.md) · [The finite-group target](https://github.com/1337isnot1337/solved-conjectures/pull/1319)

## A joint return has no short parts

On the first $`M`$ sites use the abelian-group list $`v_i=(1,y^i,y^{2i},\ldots,y^{ri})`$ in $`\mathbb Z\times\mathbb F_p^r`$. For any subset of these sites and any fixed layer of $`k`$ choices, there are at most $`K^r`$ endpoints. The first coordinate always equals $`k`$. For $`1\le j\le r`$, the exponents $`ji`$ lie among the original $`n`$ sites, so the $`j`$-th power reading has at most $`K`$ possible values.

Write $`A,B`$ for the sites with positive and negative signs in a nonempty joint return. They have the same size $`b`$, and the first $`r`$ power sums of $`\{y^i:i\in A\}`$ and $`\{y^i:i\in B\}`$ agree. If $`b\le r`$, Newton's identities over $`\mathbb F_p`$ recover every coefficient of the two monic polynomials of roots from these power sums, since $`1,\ldots,b`$ are invertible. Their root multisets must agree. Distinctness of the powers and disjointness of the two signs exclude this. Thus $`b\ge r+1`$.

## Forcing the count on one period

Put $`\ell=\lfloor M/\sqrt{D'}\rfloor`$, $`H'=rL/M=e^{-D'}`$, $`k=\lceil\lambda rL/D'\rceil`$ and $`a=\exp[(1-1/(2\lambda)-1/r)D']`$. For all large $`n`$, we have $`2\le k\ll_\lambda rL/D'`$ and $`k/\ell=O_\lambda(H'/\sqrt{D'})`$. Indeed $`K\ge n+1`$ and $`D\le\ln n`$. In any $`\ell`$-set use the fixed-layer inequality at

```math
 t=(k/\ell)\exp(rL/(2k)),\qquad z=t/(1+t^2).
```

The term $`\ell t^2/k`$ is $`O_\lambda((H')^{1-1/\lambda}/\sqrt{D'})=o(1)`$. Expanding the binomial coefficient, the unpenalized lower bound on log layer support equals

```math
 rL+2(k\ln k-\ln(k!))+O(k^2/\ell+\ell t^2).
```

Since $`k\ln k-\ln(k!)\ge\lfloor k/2\rfloor\ln2`$, the counts $`N_s`$ of primitive oriented joint returns inside this set must satisfy $`\sum_{s\le2k}N_s z^s\gg k`$.

Charge each part to its last site in the usual order. If at every site the count of parts ending there were below $`a^{s-1}`$ at every allowed size, the same sum would be at most $`\ell z(az)^{2r+1}/(1-az)`$, by the lower arity already proved. Now $`\ell z\le k\exp(D'/(2\lambda))`$ and $`az\le C_\lambda \exp(-D'/r)/\sqrt{D'}`$. For large $`n`$ the second bound is at most $`\exp(-D'/r)`$. The proposed upper bound is $`o(k)`$, a contradiction. Thus every $`\ell`$-set has a site and size $`s`$ with at least $`a^{s-1}`$ eligible parts ending there.

Write $`n=rM+u`$, where $`0\le u<r`$. Reserve the first $`u`$ coefficients of the period as zeros. As long as at least $`\ell`$ other sites remain, choose an $`\ell`$-set, site and size deterministically and remove a uniformly chosen eligible part. At termination at least $`M-u-\ell`$ sites have been covered. The number of choices along any one path gives it probability at most $`a^{-(M-u-\ell-M/(2r+2))}`$: each removed part contributes the exponent $`s-1`$, and there are at most $`M/(2r+2)`$ parts. The unordered components determine the sequence, since the unique part containing the designated site identifies the next choice. Pigeonhole among at most $`3^M`$ signed words to fix one period $`W`$ having at least

```math
 3^{-M}a^{\,M-u-\ell-M/(2r+2)}
```

factorizations. Repeat it on $`r`$ consecutive periods and use its first $`u`$ zero coefficients for the final incomplete period. Translating the exponents multiplies each of the $`j`$-th power readings by a nonzero scalar and leaves the actual sign balance unchanged. Every translated part remains jointly primitive. The original $`n`$-site word has at least the $`r`$-th power of the preceding number of unordered factorizations, because restriction to individual periods recovers the choices. It misses at most $`r(u+\ell)+u=O(n/\sqrt D)`$ positions. Using $`r\asymp\sqrt D`$ and $`D'=D-\ln D+O(1)`$ proves the claimed error term.

## The same common factors in characteristic zero

On the density-one set of the first-new-return theorem, let $`\alpha`$ be its unit lifting $`y`$. Remove the initial power of $`T`$ contributed by translation from any part. Its remaining exponents lie below $`M`$. For each $`1\le j\le r`$ its substitution $`T\mapsto T^j`$ is then a signed polynomial on the original $`n`$ sites of cost at most $`n`$. The first-new-return bound lifts every such zero at $`y`$ to a zero at $`\alpha`$. Hence every part in every counted factorization is divisible over the integers by the same polynomial

```math
               (T-1)\prod_{j=1}^r \mathop{\mathrm{Min}}_{\mathbb Q}(\alpha^j)(T).
```

The factors are distinct: $`\alpha`$ is nontorsion, and the positive absolute logarithmic heights of its powers are $`j`$ times its own. This gives a common factor of degree $`1+\sum_{j\le r}[\mathbb Q(\alpha^j):\mathbb Q]`$ while the supports of the parts have size $`o(L)`$. Its Mahler measure is at most the square root of the upper arity bound, by Parseval and the multiplicativity of Mahler measure. The finite-field divisibility and count above hold at every prime in the slow sequence. [Density-one simultaneous lifting](../2026-12-09/the-first-new-cayley-return-at-an-original-width-with-small-binary-support.md)

## What the random cyclic lists miss

The sharpness example for general lists at the original width draws independent uniform integers $`A_i`$ in $`[0,q-1]`$, with $`\ln q\sim\sqrt n`$ and $`nq<p`$. For any fixed nonzero signed template of width $`M'\le n`$, the condition that its readings on all $`n-M'+1`$ translates vanish in $`C_p`$ implies they all vanish modulo $`q`$, by the integer size bound. These are $`n-M'+1`$ linearly independent equations in the independent uniform residues $`A_i\bmod q`$: the rightmost occupied template position gives a distinct last pivot in each translated row. The probability of any such template is at most $`3^{M'}q^{-(n-M'+1)}`$. This tends to zero even for $`M'=\lfloor n/2\rfloor`$, covering all shorter templates by padding. At a geometric list, every part found in one period gives a template that vanishes at *every* translate inside the original window. Thus the random example giving the scalar counting exponent has a different family of common returns. [Random-list construction in PR 1332](https://github.com/1337isnot1337/solved-conjectures/pull/1332)

The outstanding bound is the number of disjoint factorizations that the consecutive roots can support on one fixed signed word in a geometric list. The estimates here give a necessary lower count under slow growth.
