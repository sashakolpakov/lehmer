# Removing multiplicative progressions from a finite library of power preimages

Fix a finite set $`\Omega`$ of nontorsion algebraic units containing all their conjugates. Give each label $`i`$ a fixed constant $`t_i>0`$, constant on conjugacy classes. Write $`v_i`$ for its multiplicative class modulo roots of unity, in the rational vector space spanned by the library. Fix positive integers $`B,r`$ and

```math
        0\lt\eta\lt\frac1{(r+1)(r+2)},\qquad U=\lfloor p^\eta\rfloor .
```

At an unramified prime choose any place of the normal closure above $`p`$. A label is visible if its reduction $`b_i`$ is in $`\mathbb F_p`$. Write $`n=\lfloor\log_2p\rfloor`$, $`T_i=\lfloor t_i n\rfloor`$ and let $`S_i`$ be the distinct $`z\in\mathbb F_p^\times`$ with $`\mathrm{ord}_p(z)>p^{1/3}`$ and $`z^a=b_i`$ for some $`T_i/2\le a\le T_i`$, $`a\ge1`$. Invisible labels have $`S_i=\varnothing`$. The full union $`S=\bigcup_iS_i`$ includes every scalar conjugate and is independent of the chosen place.

For any $`x_1,\ldots,x_r\in\mathbb F_p^\times`$ allow the progression

```math
 \mathcal P(x_1,\ldots,x_r)=
  \left\{z\in\mathbb F_p^\times:
       z^d=\prod_{j=1}^r x_j^{e_j}
       \text{ for some }1\le d\le U,\ |e_j|\le U\right\}.
```

The exponents are integers. Let $`Z_p`$ be the smallest number of distinct elements of $`S`$ left after removing the union of $`B`$ such progressions, divided by $`n`$. The generators may depend on every element of $`S`$ and on the prime. Call a label set *coverable* if its vectors lie in the union of $`B`$ rational linear subspaces of dimension at most $`r`$. Let $`g`$ be the least rank of any subset of $`\Omega`$ that is not coverable, and put $`g=\infty`$ if every subset is coverable.

For $`g\lt\infty`$, let $`\delta_-(R),\delta_+(R)`$ be the lower and upper proportions among rational primes where $`Z_p\ge R`$, using either natural or dyadic prime proportions. Then

```math
         \lim_{R\to\infty}\frac{-\ln\delta_\pm(R)}
                                {(\ln R)\ln\ln R}
                    =\frac{g+1}{\ln2}.                                  \tag{1}
```

For $`g=\infty`$, $`Z_p=0`$ at every sufficiently large prime.

When finite, the integer $`g`$ lies between $`r+1`$ and $`Br+1`$. Every set of rank at most $`r`$ lies in one allowed subspace. If the full rank exceeds $`Br`$, any $`Br+1`$ independent labels have span too large for the sum of the covering subspaces. If the full rank is at most $`Br`$, the upper bound follows directly. For $`r=1`$, $`g`$ is the least possible rank of $`B+1`$ representatives of distinct rational lines, provided that many lines occur.

## Which whole families can be removed

Given a coverable collection of visible labels, assign its labels to the covering subspaces. In each part choose basis labels spanning the assigned vectors and use their reductions as generators, padding with ones. For every label $`i`$ in that part there is an identity $`\beta_i^{D_i}=\prod_j\beta_j^{c_{ij}}`$ with a positive integer $`D_i`$ and integer $`c_{ij}`$. Clear the rational denominators and kill the remaining root of unity. All these integers are bounded in terms of the library alone because there are finitely many subsets and choices of bases. For $`z^a=b_i`$, reduction gives $`z^{aD_i}=\prod_j b_j^{c_{ij}}`$. Here $`aD_i=O(\ln p)`$ and each $`|c_{ij}|=O(1)`$, so the whole family lies in this progression at every sufficiently large prime. In particular this proves the assertion for $`g=\infty`$ without removing any further primes.

Conversely, outside $`O(X^{\eta(r+1)(r+2)+o(1)})`$ primes in $`[X,2X]`$, every one of the allowed progressions touches only labels of rank at most $`r`$. Indeed suppose it meets families from $`r+1`$ independent labels. Choose witnesses $`z_i^{a_i}=b_i`$ and $`z_i^{d_i}=\prod_j x_j^{e_{ij}}`$. The $`(r+1)\times r`$ matrix with entries $`a_i e_{ij}`$ has a nonzero integral left null vector $`k`$ with $`\|k\|_\infty\ll (U\ln(2X))^r`$. Take signed maximal minors on a maximal independent set of columns and one more row than its rank, using a standard coordinate vector if the rank is zero. Raising $`b_i^{d_i}=\prod_j x_j^{a_i e_{ij}}`$ to $`k_i`$ and multiplying gives $`\prod_i b_i^{h_i}=1`$ with $`h_i=d_i k_i`$, not all zero, and

```math
       \|h\|_\infty\le H=X^{\eta(r+1)+o(1)}.
```

The algebraic integer $`\prod_i\beta_i^{h_i}-1`$ is nonzero by independence and has absolute norm in the normal closure at most $`\exp(O_\Omega(H))`$. The prime $`p`$ divides that norm. Taking the product over the $`O_r((1+H)^{r+1})`$ possible vectors and the fixed list of label subsets gives the stated prime count. In particular the exception has zero relative density both on dyads and naturally, uniformly in every progression, place and witnessing exponent.

This gives an exact finite description at the other sufficiently large primes,

```math
             n Z_p=\min_{C\ {\rm coverable}}
                       \left| S\setminus\bigcup_{i\in C}S_i\right| .      \tag{2}
```

For the lower bound in (2), take for $`C`$ the union of the labels touched by the $`B`$ progressions. The rank bound for each touched set makes their union coverable. Every removed element of $`S`$ belongs to that subunion. For the upper bound cover the entire visible part of each candidate $`C`$ by the basis construction. This argument permits overlapping preimage families.

## The prime tail and a cyclic cubic example

For the upper bound, call a visible label heavy if $`|S_i|\ge Rn/(2|\Omega|)`$. If the heavy labels are coverable, the basis construction removes all of them, and the remaining families together contain at most $`Rn/2`$ elements. Otherwise the heavy labels contain an independent set of $`g`$ units. The common reductions of these labels give a degree-one place of their field outside finitely many primes: at an unramified place away from differences of distinct conjugates, Frobenius fixes each label whose reduction is scalar. Since $`T_i/n\to t_i>0`$, each retained label meets a normalized threshold of at least $`c_\Omega R`$ in the joint tail theorem. That theorem for $`g`$ independent labels gives the upper probability bound with coefficient $`(g+1)/\ln2`$. The union over the finitely many choices of labels has the same bound. [Prime tail for the rank of a tuple of units](how-the-rank-of-algebraic-units-determines-their-joint-prime-tail.md)

For the lower bound fix a noncoverable subset $`A`$ of rank $`g`$. The same theorem applied to this full tuple gives a lower prime proportion with coefficient $`(g+1)/\ln2`$ on which all labels in $`A`$ have at least $`Rn`$ points at a common degree-one place of their field. Use a threshold $`C_\Omega R`$ in the theorem so that this holds for every window in the tuple. Extend the place to the normal closure. A different choice of place permutes all the labels in the library and leaves $`Z_p`$ unchanged. Off the density-zero exception, no $`B`$ progressions can touch all labels in $`A`$. Some entire family of at least $`Rn`$ points survives. Removing a density-zero set at each fixed $`R`$ preserves the lower bound. Rescaling $`R`$ by either fixed constant also preserves (1).

For a rank-two example take all the roots of the single polynomial $`X^3+X^2-2X-1`$. The polynomial is irreducible by the rational root test and has discriminant $`49`$, so its Galois group is cyclic of order three. The real roots are nontorsion units and their product is one. Their vectors span a space of dimension at most two. If its dimension were one, the order-three group would act trivially on this rational line. The three vectors would coincide, so their zero sum would force them all to vanish. Hence the rank is two, and cyclic symmetry forces the three vectors to lie on distinct lines. With $`r=1`$ and $`B=2`$, removing any two allowed progressions leaves a tail with coefficient $`3/\ln2`$. With three progressions the remaining count is zero at all sufficiently large primes.

## The second term in the prime density

For finite $`g`$, put $`s=\ln R`$ and $`b_g=\pi\ln2/((g+1)\sin(\pi/(g+1)))`$. The same argument also gives
```math
          -\ln\delta_\pm(R)=\frac{g+1}{\ln2}\,s
                 [\ln s+\ln\ln s-1-\ln b_g+o(1)] .
```
For the upper probability use the independent $`g`$ heavy labels. For the lower probability use the full possibly dependent noncoverable tuple of rank $`g`$. Their equal-threshold estimates agree through the displayed term. The constant factors multiplying $`R`$ shift $`s`$ by $`O(1)`$ and the negative logarithm of the fixed union costs at most a bounded additive constant. Both changes are $`o(s)`$. For example the cyclic cubic above has $`g=2`$. The ten roots of Lehmer's degree-ten Salem polynomial have five independent inverse pairs, giving $`g=B+1`$ for $`r=1`$ and $`1\le B\le4`$. [Dependent equal-threshold estimate](how-dependencies-change-the-joint-tail-of-fixed-power-preimages.md) · [Five independent lines and an application to all slow multipliers](removing-the-largest-multiplicative-classes-of-slow-binary-sums.md#an-explicit-range-and-a-numerical-example-for-one-generator)
