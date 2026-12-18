# Multiplicative orders of distinct rational images of ordinary endpoints

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Denote the ordinary subset sums of $`1,x,\ldots,x^{n-1}`$ by $`A`$, and put $`Y=|A|`$. Fix a degree bound $`e\ge1`$. Let $`f=P/Q`$ be a nonconstant rational function over $`\mathbb F_p`$ presented by polynomials of degree at most $`e`$. Its coefficients may be members or negatives of members of $`A`$ or integers in a fixed bounded range. In particular $`f`$ can include any translation center in $`A`$. Omit the at most $`2e`$ inputs where the presentation has a zero numerator or denominator. Counts below give each **distinct input endpoint** weight one.

For every $`0<\kappa<1`$ there is $`s_0\gg_e(1-\kappa)^2`$ such that on a relative density-one set of primes, uniformly for $`Y\le p^{s_0}`$ and all such $`f`$,

~~~math
 \begin{aligned}
  |\{a\in A:f(a)\in uG\}|&\le Y^{o(1)}
       &&(|G|\le p^\kappa,\ u\in\mathbb F_p^\times),
  \\ |\{a\in A:\mathop{\mathrm{ord}}_p(f(a))\le p^\kappa\}|&\le Y^{o(1)} .
 \end{aligned}                                                         \tag{1}
~~~

Here $`G`$ is any multiplicative subgroup. The exponent $`o(1)`$ tends uniformly to zero as $`p\to\infty`$ with the other displayed parameters fixed. Thus a single power-sized collection $`Y^\eta`$ of low-order images, for any fixed $`\eta>0`$, forces $`Y>p^{s_0}`$ eventually on these primes. The cutoff $`s_0`$ is independent of $`\eta`$. The result also bounds distinct image values, because taking an image cannot increase the number of inputs. Earlier estimates counted endpoints with their fair-word multiplicities. [Fair-word order and coset estimates](../2026-12-15/multiplicative-orders-of-almost-all-ordinary-subset-sums.md)

There is a stronger exceptional-prime estimate at the scale of the observed support. Fix $`B,\xi>0`$. For some $`s_1=s_1(B,e,\xi)>0`$, both conclusions in (1) hold with $`Y^B`$ in place of $`p^\kappa`$ whenever $`Y\le p^{s_1}`$, outside $`O_{B,e,\xi}(X^\xi)`$ primes up to $`X`$. This includes the count of all low-order inputs even when the divisors of $`p-1`$ are unusually numerous.

## A simultaneous sieve for subgroups and endpoint coefficients

Use the dyad $`X=2^{n-1}<p<2X`$. Fix $`r\ge1`$ and $`0<\delta<1`$. Write $`t=2(e+1)`$ for the number of coefficient slots, allowing zero coefficients. On a relative density-one set of primes the coset bound of (1) holds whenever

~~~math
                        |G|^{1+1/r}Y^{r+1+t}\le p^{1-\delta}.           \tag{2}
~~~

The same argument allows $`t`$ endpoint parameters in a fixed finite family of rational expressions for the coefficients, of fixed degrees and bounded integer coefficients. Require every denominator used in a chosen expression to be nonzero at the parameters. For ordinary coefficient slots themselves the finitely many choices of which slots use bounded integers only change constant factors.

Condition (2) forces $`Y`$ below a fixed power strictly less than $`p^{1/2}`$. Outside $`o(X/\ln X)`$ primes in the dyad, every eligible mark in this size range lifts to a nontorsion algebraic unit $`\alpha`$ on a common list of $`X^{o(1)}`$ minimal polynomials. Its degree is at most $`n`$, its log Mahler measure is bounded, and the native set $`A'=S_n(\alpha)`$ reduces bijectively to $`A`$ at the specified place. One choice of root for each polynomial suffices, because the ring homomorphism to the prime field is specified by sending $`\alpha`$ to $`x`$. [Catalogue and exact stopped-set transfer](multiplicative-orders-on-every-hamming-sphere-of-the-original-binary-word.md#the-list-of-centers-at-one-prime-width)

For a source with $`N=|A'|`$, enumerate its coefficient parameters and $`r+1`$ native endpoints $`d_0,\ldots,d_r`$. These choices contribute $`O(N^{t+r+1})`$ tuples. Lift the presentation to a rational function $`f'`$ by the selected coefficients. Nonconstancy of $`f`$ implies nonconstancy of $`f'`$, since some cross-minor of the two coefficient rows is nonzero modulo $`p`$. When the selected values are finite and nonzero modulo $`p`$, the native numerators and denominators are nonzero as well. Write $`f'(d_i)=u_i/v_i`$ using algebraic integers, clearing the bounded-complexity coefficient expressions if needed.

For each integer vector $`k=(k_1,\ldots,k_r)`$ with $`0<\max|k_i|\le T`$, form the difference of the two cross-multiplied products testing

~~~math
                  \prod_{i=1}^r (f'(d_i)/f'(d_0))^{k_i}=1 .             \tag{3}
~~~

For every nonzero difference, delete the rational primes dividing its integral norm. Its log absolute norm is $`O_{e,r}(n^{C_0}T)`$, where $`C_0`$ may also depend on the fixed coefficient expressions. Indeed each endpoint has an integer binary representative of degree below $`n`$ and coefficient one-norm at most $`n`$. Both $`u_i`$ and $`v_i`$ are therefore evaluations of integer polynomials of degree $`O_e(n)`$ and log one-norm $`O_e(\ln(2n))`$. A product difference uses $`O_r(T)`$ such factors. Bounding it at the conjugates of $`\alpha`$ gives the claimed norm estimate, using $`\deg\alpha\le n`$ and the bounded log Mahler measure.

Choose the largest nonnegative integer $`T`$ allowed by $`T^{r+1}N^{t+r+1}\le(2X)^{1-\delta}`$, and skip the source if $`T=0`$. Counting the $`O_r(T^r)`$ vectors, the total deleted prime log weight over the catalogue is at most $`X^{1-\delta+o(1)}`$. At any surviving mark satisfying (2), this sieve includes every vector with $`\max|k_i|\le\lfloor |G|^{1/r}\rfloor`$ since $`N=Y`$. There are no extra choices for cosets or reduction places in the count.

Take the set of inputs meeting one coset and lift its elements to a set $`D\subset A'`$. Fix an anchor $`d_0\in D`$ if it is nonempty. Any $`r`$ ratios of its images to $`f'(d_0)`$ reduce into $`G`$. Two products of their reductions with exponents in $`[0,\lfloor |G|^{1/r}\rfloor]^r`$ coincide, since that box has more than $`|G|`$ elements. Equation (3) for their nonzero difference vector must hold in characteristic zero at a surviving prime. Hence the group generated by all native ratios has rank less than $`r`$: otherwise some $`r`$ generators would be independent modulo torsion. The argument also covers sets with fewer than $`r`$ non-anchor elements.

For every fixed positive integer $`h`$, the characteristic-zero theorem for a rational image of multiplicative rank less than $`r`$ yields

~~~math
       |D|^h \exp(-C_{e,h}(r+1))\le |hD|\le |hA'|
                      \le N^{\lceil\log_2(h+1)\rceil}.
~~~

For the last inequality split each digit between zero and $`h`$ into binary planes. First fix $`h`$ large enough that $`\lceil\log_2(h+1)\rceil/h`$ is less than any prescribed positive exponent. Then take $`p`$ sufficiently large to absorb the constant, using $`Y\ge n`$. The exceptional set selected by (2) was independent of $`h`$. This proves the uniform subpower conclusion. [Characteristic-zero rational-image theorem](few-products-of-rational-images-of-ordinary-subset-sums.md)

To obtain (1), take $`r=\lceil2/(1-\kappa)\rceil`$ and $`s_0=(1-\kappa)/(4(r+1+t))`$. Then (2) holds with $`\delta=(1-\kappa)/4`$. Outside a further $`o(X/\ln X)`$ primes one has $`\tau(p-1)\le n^3`$. Indeed $`\sum_{m\le2X}\tau(m)=O(X\ln X)`$ by counting divisor pairs, so at most $`O(X/n^2)`$ integers in the dyad exceed that cutoff. All elements of order at most $`p^\kappa`$ belong to the union of at most $`\tau(p-1)`$ subgroups of size at most $`p^\kappa`$. The factor $`n^3`$ is $`Y^{o(1)}`$ uniformly because the all-prime dissociation bound gives $`\ln Y\gg n(\ln\ln n/\ln n)^3`$. This proves the second assertion in (1). [All-prime dissociation bound at logarithmic width](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

One can choose one density-one set for the following moving conclusion. On every sequence of its eligible marks with $`Y=p^{o(1)}`$, all but $`Y^{o(1)}`$ distinct endpoints under each permitted $`f`$ have order greater than $`p^{1-o(1)}`$. Indeed apply (1) with $`\kappa_j=1-1/j`$ and requested exception exponent $`1/j`$, for integers $`j\ge2`$. For each fixed $`J`$, the finite union of exceptional sets for $`j\le J`$ has relative density tending to zero in prime dyads, and the required large-prime cutoffs are finite. Choose $`J=J(p)\to\infty`$ sufficiently slowly, constant on each dyad, so that deleting that union still removes a vanishing proportion and those cutoffs have passed. There is $`b_e>0`$ with $`s_0(\kappa_j)\ge b_e/j^2`$. Taking $`j=\min(J(p),\lfloor\sqrt{b_e\ln p/\ln Y}\rfloor)`$ proves the claim uniformly in $`f`$.

## A power-saving exceptional count for orders of size polynomial in the support

Here use the all-prime inverse catalogue at a small fixed cutoff $`Y\le p^s`$. Its size on the dyad is $`X^{O(s^2/\ln(1/s))}`$, and the witness for the observed multiplier has $`Y\le N\le Y^2`$ for all sufficiently small $`s`$. The latter follows from the native log support per site being at most $`g+O(e^{-c/g})`$ with $`g=(\ln Y)/n`$. This time lift one native preimage of each endpoint; reduction need not be injective. [All-prime list, equation (3), and full-width transfer](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Restrict to sources with $`N\le(2X)^{2s}`$. Run the norm sieve with $`r=1`$ up to $`T=\lfloor(2X)^{Bs}\rfloor`$ for each ratio, and also for each individual value $`f'(d)`$ against the fixed anchor $`1`$. Skip expressions with zero denominators or numerator. The total prime log weight is at most

~~~math
       X^{\,2s(t+2)+2Bs+O(s^2/\ln(1/s))+o(1)} .
~~~

Choose $`s=s_1`$ small enough that this exponent is below $`\xi`$. For any particular coset of size at most $`Y^B`$, each ratio to its chosen anchor reduces to an element of order at most $`T`$. Thus all corresponding native ratios are roots of unity. For individual outputs of order at most $`Y^B`$, the second test puts all native images themselves into the single complex group of roots of unity, regardless of their individual orders. Applying the native theorem at rank zero as above with $`N\le Y^2`$ proves both bounds. Summing dyads preserves the stated $`O(X^\xi)`$ exception estimate.

The same calculation with $`T=\lfloor(2X)^\kappa\rfloor`$ gives both bounds in (1) outside $`O(X^{2\kappa+\epsilon})`$ primes for each fixed $`0<\kappa<1/2`$ and $`\epsilon>0`$, after decreasing the cutoff $`s`$ depending on $`\epsilon,e,\kappa`$. None of these coset or order bounds alone forces every multiplier to have exponentially many distinct endpoints.
