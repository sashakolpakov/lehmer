# Cyclic partitions with prescribed cyclotomic zeros and integer moments

At any prime $`p`$ let $`Y`$ count the ordinary binary subset sums of $`1,x,\ldots,x^{n-1}`$ for $`x\in\mathbb F_p^\times`$. Form $`m=\lfloor n/3\rfloor`$ triples from distinct sites in any prescribed order. Rotating each retained triple gives three disjoint transversals, with word polynomials $`U_0,U_1,U_2\in\mathbb Z[T]`$ having coefficients zero or one.

**Theorem.** For all sufficiently large $`n`$, if $`Y\le e^{n/200}`$, then **every** such ordered arrangement admits rotations retaining more than $`2m/3`$ entire triples such that

~~~math
 U_0(x)=U_1(x)=U_2(x)\pmod p,\qquad
 (T^q-1)(T-1)^{h-1}\mid (U_i-U_j)\quad\text{in }\mathbb Z[T]
 \quad (0\le i\lt j\le2),
~~~

where $`q=\lfloor n/512\rfloor`$ and $`h=\lfloor\tfrac1{10}\sqrt{n/\ln n}\rfloor`$. The three transversals have exactly the same counts in every residue class modulo $`q`$, and the selected **site indices** have equal integer power sums through degree $`h-1`$. Thus even one layout in which these simultaneous constraints prevent covering two thirds of the triples proves $`Y>e^{n/200}`$ at that prime. The scalar $`x`$ can have any order. The congruences of word polynomials are characteristic-zero identities, in addition to the observed equality of sums in the prime field.

## Cost of auxiliary integer readings

Fix arbitrary disjoint ordered packets of $`r\ge2`$ sites each. Take a finite list of pairs $`(q,h)`$ of positive integers with $`q\le n`$, and set

~~~math
 B=\sum_{(q,h)}q\sum_{k=1}^h
           \ln\left(1+\binom{\lceil n/q\rceil}{k}\right),
~~~

with oversized binomial coefficients zero. From every mask of packets one can delete at most

~~~math
               \frac{(r-1)(\ln Y+B)}{\ln(r/(r-1))}                    \tag{1}
~~~

packets so that rotations of the remaining ones give $`r`$ equal sums in $`\mathbb F_p`$ and **every** difference of their word polynomials is divisible by $`(T^q-1)^h`$ for every listed pair.

For a site $`e=s+qa`$ with $`0\le s<q`$, attach its integer binomial moments $`\binom{a}{j}`$ in its residue class, for $`0\le j<h`$. In the resulting vector all coordinates belonging to other residue classes are zero. The reading of a word $`U`$ at $`(s,j)`$ is the sum of these binomial moments over its occupied sites. It is between zero and $`\binom{\lceil n/q\rceil}{j+1}`$ by the hockey-stick identity, since the possible $`a`$ in any one class are consecutive starting at zero. Thus the number of joint auxiliary readings of one transversal is at most $`e^B`$.

Write $`U(T)=\sum_{s=0}^{q-1}T^s U_s(T^q)`$. These readings are exactly the coefficients through degree $`h-1`$ of $`U_s(1+Z)`$ at each $`s`$. Hence two words have identical readings exactly when their difference is divisible by $`(T^q-1)^h`$. For the converse, division of each $`U_s`$ by $`(Z-1)^h`$ leaves a combined remainder of degree less than $`qh`$, so uniqueness of polynomial division gives equality of every coordinate.

Apply the cyclic rotation rank argument in the additive group consisting of the prime-field coordinate and all these free integer coordinates. One transversal has at most $`Y e^B`$ possible readings. The last of the $`r`$ readings is determined by the previous $`r-1`$, since their sum is fixed. On any $`d`$ packets without a nonempty compatible mask, each joint record fiber has at most $`(r-1)^d`$ offset vectors, by restricting $`(I-S)^{\otimes d}`$ to that fiber for the cyclic permutation matrix $`S`$. Indeed a nonzero off-diagonal entry advances a nonempty set of packets by one, and equal records would make those packets compatible. Therefore $`r^d\le(r-1)^d(Y e^B)^{r-1}`$. Compatible masks on disjoint packets can be joined. A maximum compatible submask leaves a complement to which this bound on $`d`$ applies, proving (1). [Cyclic rotations on prescribed ordered packets](equal-ordinary-sums-from-cyclic-rotations-of-prescribed-packets.md#the-rank-argument-on-a-prescribed-set-of-packets)

For the theorem use the two pairs $`(q,1),(1,h)`$. The first costs at most $`(\ln514/512+o(1))n`$, since $`\lceil n/q\rceil\le513`$ for all sufficiently large $`n`$. The second costs at most $`h\ln2+\tfrac12 h(h+1)\ln n\le(1/200+o(1))n`$. The common divisibility by $`T^q-1`$ and $`(T-1)^h`$ is equivalent to divisibility by their least common multiple $`(T^q-1)(T-1)^{h-1}`$. Equal binomial moments through degree $`h-1`$ are equivalent to equal ordinary power sums of those degrees by a triangular change of basis over the rationals. Since

~~~math
          \frac1{200}+\frac{\ln514}{512}+\frac1{200}
                    < \frac{\ln(3/2)}{18},
~~~

equation (1) with $`r=3`$ leaves fewer than $`m/3`$ deleted packets for sufficiently large $`n`$. For example the strict inequality follows from $`\ln514<6.25`$ and $`\ln(3/2)>0.405`$. No comparison of modular or algebraic root counts enters this argument.

## Consequence at a hypothetical slow sequence

Fix $`r`$ and take $`m=\lfloor n/r\rfloor`$. Whenever $`\ln Y=o(n)`$ and $`B=o(n)`$, every mask of every packet layout is within $`o(m)`$ deletions of a compatible mask. In particular for $`k=\lfloor u m\rfloor`$, $`0<u<1`$ fixed, there are $`\exp(m[-u\ln u-(1-u)\ln(1-u)]-o(m))`$ or more compatible masks with sizes $`k-o(m)`$ through $`k`$. Indeed each $`k`$-mask is obtained from a compatible one by adding $`o(m)`$ elements, and there are only $`e^{o(m)}`$ ways to do so. For two simultaneous conditions one may take **any** $`q=o(n)`$ with multiplicity one and any $`h=o(\sqrt{n/\ln n})`$ at $`1`$. The former costs $`O(q\ln(2+n/q))=o(n)`$, and the latter costs $`O(h^2\ln(2n))=o(n)`$. Whether every eligible multiplier admits a layout that precludes a sufficiently large compatible mask remains open.
