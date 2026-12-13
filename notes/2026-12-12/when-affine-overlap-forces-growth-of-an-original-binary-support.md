# When affine overlap forces growth of an original binary support

Fix $`\varepsilon>0`$. There are $`\delta>0`$ and a density-one set of primes with the following property. Put $`n=\lfloor\log_2p\rfloor`$ and let $`S_n(x)`$ be the binary subset sums of the first $`n`$ powers of $`x\in\mathbb F_p^\times`$. Suppose $`x,y`$ both have order greater than $`(\log p)^2`$ and their nonzero powers of exponents of absolute value at most $`\log p`$ never agree across the two inputs. Write $`K_x=|S_n(x)|`$ and $`K_y=|S_n(y)|`$. Then

```math
 \max(K_x,K_y)\le p^\delta
 \quad\Longrightarrow\quad
 \max_{a\in\mathbb F_p,\;c\in\mathbb F_p^\times}
 |S_n(x)\cap (a+cS_n(y))|<\min(K_x,K_y)^\varepsilon .                 \tag{1}
```

In particular, if the labeled binary word partitions coincide so both cardinalities equal $`K`$, any affine overlap of at least $`K^\varepsilon`$ original endpoints implies $`K>p^\delta`$. The number of exceptional primes in a dyad $`(X,2X]`$ is at most $`X^{C\sqrt\delta+o(1)}`$ with an absolute $`C`$. For every subexponential common support budget $`K_i\le e^{s(n)}`$, $`1\le s(n)=o(n)`$, the corresponding exceptional count is $`\exp(O(\sqrt{ns(n)}))`$ per width, and the overlap is uniformly $`\min(K_x,K_y)^{o(1)}`$.

## Lifting small supports and every affine alignment

Consider one width $`n`$ on the dyad and a common budget $`e^s`$, with $`1\le s\le c n`$ for a small absolute $`c`$. Let $`k=1+\lfloor s/\log2\rfloor`$. The list of all roots of monic signed polynomials of degree below $`k`$ and constant coefficient $`\pm1`$ has at most $`k3^k=\exp(O(s))`$ members. Each is an algebraic unit, all of whose conjugates have modulus below two by comparison with the leading term. For any mark under budget, two words on its first $`k`$ sites agree, since $`2^k>e^s`$. After stripping its initial zero digits and normalizing its sign, the difference supplies one such polynomial. Fix a place over $`p`$ in the algebraic closure. Some catalogue root reduces to each mark at that same place by reduction of the full factorization.

Choose the shorter width $`b=\lceil\sqrt{ns}\rceil`$. First omit the primes in the dyad dividing a nonzero signed difference value of width $`b`$ at any catalogue root, using the integer norm in its root field. There are at most $`\exp(O(s+b))`$ tests. A norm has log at most $`O(k(b+\log(2b)))`$, so each contributes at most a polynomial in $`n`$ primes. At a surviving mark $`x`$ every catalogue lift $`u`$ has exactly $`|S_b(x)|\le e^s`$ distinct native width-$`b`$ endpoints.

Now retain in the catalogue only the roots $`u`$ whose **native** support satisfies $`|S_b(u)|\le e^s`$. This decision depends only on the root and the dyad. Concatenating at most $`\lceil n/b\rceil`$ blocks proves that every retained root satisfies

```math
  |S_n(u)-S_n(u)|\le |S_b(u)|^{2\lceil n/b\rceil}
                    \le \exp(2s\lceil n/b\rceil).
```

The shorter final block is padded by zeros. In particular this bound on the number of different full-width native signed values holds irrespective of root degree beyond its initial catalogue bound.

For each retained pair $`u,v`$, omit primes dividing a nonzero signed value or a nonzero determinant $`U_1V_2-U_2V_1`$, with the $`U_i`$ signed values at $`u`$ and $`V_i`$ signed values at $`v`$. There are $`\exp(O(s+sn/b))`$ tests across the entire catalogue. The determinant is integral of degree at most $`k^2`$, and at every embedding its modulus is at most $`2n^2 2^{2n}`$. Each nonzero norm again contributes at most a polynomial in $`n`$ dyadic primes. Together the two omissions cost only $`\exp(O(\sqrt{ns}))`$ primes. At a remaining prime every retained support injects. All modular affine alignments containing two distinct points lift to a single native alignment, by fixing two matched endpoints and using the determinants against every subsequent match. This works for different root fields. [The cross-ratio lifting argument](affine-overlaps-of-the-original-supports-at-conjugate-slow-multipliers.md#transfer-of-every-affine-alignment-to-characteristic-zero)

## The degree of the common field bounds overlap

For a lifting pair set $`d_1=[\mathbb Q(u):\mathbb Q]`$, $`d_2=[\mathbb Q(v):\mathbb Q]`$, $`d=\max(d_1,d_2)`$ and $`e=[\mathbb Q(u)\cap\mathbb Q(v):\mathbb Q]`$. Write $`H_i`$ for the log Mahler measures. The order assumption excludes torsion lifts since a root of unity of degree at most $`k`$ has order $`O(k\log(3k))`$. Let $`I(H)`$ denote the lower bound for minus normalized log maximal atom for a binary word at a unit of log Mahler measure $`H`$. It is positive and increasing and satisfies $`I(H)=H+O(H^2)`$ at zero. By native injection,

```math
                         n I(H_i)\le \log K_i\le s .
```

Thus $`H_i\to0`$ uniformly as $`s/n\to0`$, so $`d\to\infty`$ uniformly by fixed-degree finiteness. With a small constant $`s/n`$ we may ensure $`H_i<1`$ and $`d`$ greater than any prescribed cutoff. Two units on the same rational line modulo torsion, of log measures at most one and degrees at most $`k`$, have equal nonzero powers with both exponents of absolute value $`O(k)`$. This would persist upon reduction, contrary to the common-power hypothesis when $`s/n`$ is small enough. Hence $`u,v`$ are independent. [Binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Common powers on one rational line](subset-sums-of-products-of-two-unrelated-slow-multipliers.md#counting-modular-collisions-by-their-norms)

Pontreau's height-product inequality and the elementary compositum bound give

```math
  e\ll H_1H_2(\log(3d))^{26}\ll (\log(3d))^{26}.
```

Indeed the common compositum degree is at most $`d_1d_2/e`$, while $`h(u)h(v)=H_1H_2/(d_1d_2)`$. Dobrowolski's bound yields $`\min H_i\gg(\log(3d))^{-3}`$ and therefore $`\min\log K_i\gg n/(\log(3d))^3`$. [Pontreau, Corollary I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3) · [Dobrowolski's degree-dependent height bound](https://doi.org/10.4064/aa-34-4-391-401)

Every native overlap of size at least two lies in one affine line over $`\mathbb Q(u)\cap\mathbb Q(v)`$ in the higher-degree root field. Packing in that line bounds its cardinality by $`(Cn)^e\exp(nH_* e/d)`$, with $`H_*\le1`$ the log measure of the higher-degree unit. This uses only the higher-degree input's boxes and the common field. [Relative packing bound](affine-overlaps-of-the-original-supports-at-conjugate-slow-multipliers.md#packing-in-the-common-field)

Dividing the logarithm of the packing bound by $`\min\log K_i`$ gives

```math
      O\!\left(\frac{(\log(3d))^{29}\log(2n)}{n}
              +\frac{(\log(3d))^{29}}{d}\right).
```

Since $`d\le k\le n`$, the first term tends uniformly to zero. For a prescribed $`\varepsilon>0`$, making the constant $`s/n`$ small forces $`d`$ beyond the cutoff at which the second term is below $`\varepsilon/2`$. The modular lifting proves (1). For the fixed-exponent statement take $`s=\delta\log(2X)`$ on each dyad, shrinking $`\delta`$ until $`C\sqrt\delta<1`$ as well. Finitely many initial primes may be removed. For a subexponential budget the two error terms tend uniformly to zero. The order and common-power assumptions can also be tested at lengths $`Ck\log(3k)`$ and $`Ck`$, respectively, with an absolute constant.

If $`r`$ pairwise unrelated marks have equal support size $`K`$, their supports can be placed independently by arbitrary affine maps. When every pairwise intersection has size at most $`L`$, their union has size at least $`rK^2/(K+(r-1)L)`$ by Cauchy–Schwarz on the point multiplicities. Thus a common set of size $`U<K^2/L`$ contains at most $`U(K-L)/(K^2-UL)`$ such affine copies. This limits the number of original components even when their labeled binary word partitions coincide. The unconditional exponential lower bound for a single original support remains open.

## Every projective change of coordinates

Both the fixed-$`\varepsilon`$ and the subexponential conclusions of (1) hold with the maximum over $`\mathrm{PGL}_2(\mathbb F_p)`$ acting on the projective line. In any native alignment containing at least three pairs, send three of the inputs to $`0,1,\infty`$ and normalize their matched outputs in the same order. Each remaining matched point then has a common normalized value in $`E=\mathbb Q(u)\cap\mathbb Q(v)`$, because its cross-ratio can be formed in either field. Distinct points have different normalized values.

The cross-ratio in the higher-degree field has absolute logarithmic Weil height at most $`4(\log(2n)+nH_*/d)`$. Indeed each signed difference has height at most $`\log n+(n-1)H_*/d`$ by the archimedean boxes and integrality. The numerator and denominator of the cross-ratio use two such differences each. The number of algebraic numbers of degree at most $`e=[E:\mathbb Q]`$ and height at most $`b`$ is at most $`\exp(Ce^2(1+b))`$. Their primitive integral minimal polynomials have coefficients of magnitude at most $`2^e\exp(eb)`$ by the elementary symmetric functions and the definition of height. Counting these polynomials and their roots gives the bound. Thus the normalized log overlap is bounded by a constant times

```math
       \frac{(\log(3d))^{55}\log(2n)}{n}
       +\frac{(\log(3d))^{55}}{d},
```

with the same proof as for (1). The loss of the three chosen points is immaterial. For transfer, additionally exclude each nonzero cross-multiplied difference of two native cross-ratios using four ordered endpoints from each source. This involves eight signed differences. The short-width sieve bounds the total number of tests by $`\exp(O(\sqrt{ns}))`$, and each test again costs at most polynomially many dyadic primes. Every alignment at a retained prime with at least three matched points now lifts to one native projective alignment, by uniqueness through three ordered pairs. Independent projective placements are therefore also allowed in the union and component bounds above.

## Polynomial relabeling of conjugate components

Suppose that the two native lifts $`u,v`$ are conjugates on distinct rational lines. Fix $`t\ge1`$. At good primes from the same subexponential-support regime, uniformly over **all** nonconstant polynomials $`f\in\mathbb F_p[T]`$ of degree at most $`t`$,

```math
          |\{z\in S_n(x): f(z)\in S_n(y)\}|\le K^{o(1)},
          \qquad K=|S_n(x)|=|S_n(y)|.
```

This concerns arbitrary ways of matching endpoints and all polynomial coefficients. To see the native bound, put $`K_1=\mathbb Q(u)`$, $`K_2=\mathbb Q(v)`$, $`M=K_1K_2`$ and $`e_*=d^2/[M:\mathbb Q]`$. For a nonconstant polynomial $`f(T)=\sum_{j=0}^t a_jT^j`$ with algebraic coefficients, all its outputs in $`S_n(v)`$ from inputs in $`S_n(u)`$ belong to $`U=K_2\cap W`$, where $`W=\sum_{j=0}^t a_j K_1`$. A basis of $`M`$ over $`K_2`$ can be selected inside $`K_1`$, since $`K_1`$ spans $`M`$ as a $`K_2`$-vector space. Multiplying $`U`$ by these basis elements gives a direct sum of rational vector spaces contained in $`W`$. Hence

```math
       \dim_{\mathbb Q}U\le\frac{(t+1)d}{[M:K_2]}=(t+1)e_*,
       \qquad e_*\ll H^2(\log(3d))^{26}.
```

Normalize the Minkowski coordinates of each $`s\in S_n(v)`$ by dividing its $`\tau`$-coordinate by $`n\max(1,|\tau v|^{n-1})`$. The points lie in the unit ball of the sup norm. Distinct normalized points have sup distance at least $`D=n^{-1}\exp(-(n-1)H/d)`$ by the integral norm of their difference. Those in $`U`$ lie in a real vector space of dimension at most $`\dim_{\mathbb Q}U`$. Packing disjoint balls of radius $`D/2`$ there bounds their number by $`(1+2/D)^{(t+1)e_*}`$. Each output has at most $`t`$ preimages. Dividing the log of this bound by $`\log K`$ gives $`o(1)`$ as above, uniformly at fixed $`t`$.

For the modular transfer, also exclude prime divisors of nonzero interpolation determinants on $`t+2`$ paired endpoints with rows $`(1,s_i,\ldots,s_i^t,z_i)`$. Use every pair of retained lifts and all its native endpoints. The two-stage bound on native dictionary size gives $`\exp(O_t(\sqrt{ns}))`$ tests. The norm of each nonzero test contributes at most a polynomial in $`n`$ dyadic primes since $`t`$ is fixed. If more than $`t+1`$ distinct inputs on a modular graph match, the polynomial interpolating their first $`t+1`$ native pairs matches all the remaining ones. It is nonconstant since a nonconstant modular polynomial of that degree cannot equal a constant at more than $`t`$ distinct points. This proves the assertion. The same proof works for different input fields when the degree of the output field is at least that of the input field, using $`e_*=d_1d_2/[K_1K_2:\mathbb Q]`$.

There is a sharper elementary statement for the **prescribed word-by-word** correspondence at every prime. Suppose $`x\ne y`$, $`n\ge2`$, and a polynomial $`f`$ of reduced degree below $`p`$ satisfies $`f(F(x))=F(y)`$ for every binary word $`F`$. Then

```math
           \deg f\ge |S_{n-1}(x)|+1\ge |S_n(x)|/2+1 .
```

Indeed $`f(0)=0`$, $`f(1)=1`$ and $`f(x)=y`$ exclude any affine polynomial. For each $`z\in xS_{n-1}(x)`$, switching the first bit gives $`f(z+1)-f(z)=1`$. The nonzero polynomial on the left after subtracting one has degree $`\deg f-1`$ since $`\deg f<p`$. The root count and $`S_n(x)=x S_{n-1}(x)\cup(1+x S_{n-1}(x))`$ give the assertion.
