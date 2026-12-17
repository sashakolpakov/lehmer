# When bitwise intersections of collision masks span the binary cube

Let $`G`$ be an abelian group and let its automorphism $`A`$ generate the list of sites $`a,Aa,\ldots,A^{n-1}a`$ from some $`a\ne0`$. In particular one can use $`a=1`$ and multiplication by any $`x\ne0`$ in $`\mathbb F_p`$. Write $`Y_m`$ for the number of ordinary subset sums of the first $`m`$ sites. For each pair of binary words with equal sum, take its disagreement mask, the bitwise XOR of the two words. Define binary linear spaces

~~~math
 C_m=\mathop{\mathrm{span}}_{\mathbb F_2}
          \{u\oplus v:T_m(u)=T_m(v)\},\qquad
 S_m=\mathop{\mathrm{span}}_{\mathbb F_2}\{c*c':c,c'\in C_m\},
~~~

where $`T_m`$ is the subset sum and $`*`$ is coordinatewise multiplication. By bilinearity it suffices to intersect pairs of actual disagreement masks, including a mask with itself. The two collisions can have different endpoints.

**Theorem.** Suppose $`S_n\ne\mathbb F_2^n`$. Then

~~~math
                         Y_n\ge2^{\lfloor n/3\rfloor+1}.                 \tag{1}
~~~

If no coordinate singleton belongs to $`S_n`$, the stronger estimate is $`Y_n\ge2^{\lceil n/2\rceil}`$. In particular a single common nonzero root over $`\overline{\mathbb F}_2`$ of the intersection polynomials $`\sum_{i\in\mathop{\mathrm{supp}}(c*c')}T^i`$ suffices for the latter estimate. The bounds hold at the original width and at every prime, with no lower bound on the order of the multiplier. For slow growth the full span is therefore necessary: every coordinate singleton must be a binary sum of intersections of ordinary collision masks.

## A shortest collision propagates singleton intersections

If every binary sum is distinct then $`Y_n=2^n`$. Otherwise normalize a signed difference giving a collision to start at index zero, shifting both words back by the automorphism. Choose one of shortest span $`s`$, the difference between its largest and smallest changed sites. One has $`1\le s<n`$ since a single nonzero site cannot give a collision. The first $`s`$ sites give $`2^s`$ different sums. Its disagreement mask has coefficients $`c_0=c_s=1`$. Every translate fitting inside the word is again an actual mask.

Take $`v\in S_n^\perp`$. Since $`c*c=c`$ in characteristic two, $`C_n\subseteq S_n`$, so

~~~math
                    \sum_{j=0}^{s} c_j v_{j+h}=0
                    \qquad (0\le h\lt n-s).                            \tag{2}
~~~

A run of $`s`$ zeros in $`v`$ propagates in both directions by (2). The translates of the shortest mask starting at $`h`$ and $`h+s`$ intersect at exactly $`h+s`$ when both fit, since their two supporting intervals meet only at that index. Consequently $`S_n`$ contains every singleton on $`[s,n-1-s]`$. If $`n\ge3s`$ this gives at least $`s`$ consecutive zeros in $`v`$, hence $`v=0`$. Thus a proper square implies $`n<3s`$ and $`Y_n\ge2^s`$, proving (1).

## How many missing singletons force growth

Let $`J`$ consist of the indices $`i`$ for which the coordinate vector at $`i`$ does not belong to $`S_n`$. Equivalently $`J`$ is the union of the supports of all elements of $`S_n^\perp`$. Over an infinite extension of $`\mathbb F_2`$, a linear combination of these elements can be chosen nonzero simultaneously at every site in $`J`$: the coefficient space is not covered by finitely many proper hyperplanes. Call this combination $`v`$. Then every $`c,c'\in C_n`$ satisfies $`\sum_i v_ic_i c_i'=0`$. After projecting to $`J`$ this is a nondegenerate diagonal bilinear form, and the extended projected space is contained in its own orthogonal complement. Its dimension is at most $`\lfloor|J|/2\rfloor`$. Dimension over the original binary field is the same. Hence

~~~math
     \dim C_n\le n-\lceil|J|/2\rceil,\qquad
     Y_n\ge2^{n-\dim C_n}\ge2^{\lceil|J|/2\rceil}.                     \tag{3}
~~~

The first inequality for $`Y_n`$ holds because every full fiber lies inside one coset of $`C_n`$. For a common nonzero root $`\beta`$ of all the intersection polynomials, the vector $`(1,\beta,\ldots,\beta^{n-1})`$ already supplies the nondegenerate form on all coordinates. If $`S_n`$ is invariant under cyclic rotation then either every singleton belongs or none does. Thus properness alone gives the half exponent in the rotation-invariant case.

More generally at any $`1\le m\le n`$ let $`J_m`$ be the set of $`0\le i<m`$ such that $`[i,i+n-m]`$ meets $`J`$. Restricting any $`v\in S_n^\perp`$ to any window $`[h,h+m)`$ gives an element of $`S_m^\perp`$, since both collisions used in an intersection may be translated by $`h`$. The union of supports of these restricted forms contains $`J_m`$, so

~~~math
                 Y_n\ge Y_m\ge 2^{\lceil |J_m|/2\rceil}.               \tag{4}
~~~

If $`S_n`$ is proper and the shortest span is $`s`$, every interval of length $`s`$ meets $`J`$ by (2). Taking $`m=n-s+1`$ in (4) gives a separate bound $`Y_n\ge2^{\lceil(n-s+1)/2\rceil}`$. Equations (3) and (4) apply as soon as any family of parity checks on the observed intersections is known, using the union of its supports in place of $`J`$. A proof of exponential growth for the remaining multipliers, whose intersection masks span all of $`\mathbb F_2^n`$, is still open.

## Size of the defect and the shortest mask

Write $`h=n-\dim S_n>0`$. In fact

~~~math
                         Y_n\ge 2^{\lceil(n+h)/3\rceil}.                \tag{5}
~~~

If there is a collision, restricting elements of $`S_n^\perp`$ to any consecutive $`s`$ coordinates is injective by (2). Thus $`h\le s`$. For $`n\le2s`$ this gives $`n+h\le3s`$. When $`2s<n<3s`$, the fixed zero interval $`[s,n-1-s]`$ fits in a consecutive $`s`$-coordinate window and has length $`n-2s`$. Injectivity on that window gives $`h\le s-(n-2s)=3s-n`$. Now $`Y_n\ge2^s`$ proves (5). The case without a collision has $`Y_n=2^n`$.

Close to the threshold there is also a restriction on the shape of every shortest mask. Write $`n=3s-b`$ with $`1\le b<s`$, and take a nonzero $`v\in S_n^\perp`$. Let $`j<s`$ be its last nonzero coordinate before the central zero interval. It exists because $`s`$ consecutive zeros are impossible. The run immediately after $`j`$ extends at least through $`n-1-s`$, so $`s-b\le j\le s-1`$. For any $`b\le k\le s-b`$, place two copies of a shortest mask at starts $`j-k`$ and $`j`$. They fit since $`j+s\le2s-1<n`$. Their overlap lies in $`[j,j+s-k]`$, with $`j+s-k\le2s-b-1=n-1-s`$. The only nonzero entry of $`v`$ on this interval is at $`j`$, and the two copies there have coefficients $`c_k`$ and $`c_0=1`$. Orthogonality forces $`c_k=0`$. The shortest mask is therefore supported on the two boundary bands $`[0,b-1]`$ and $`[s-b+1,s]`$.

At $`n=3s-1`$, $`s\ge2`$, only the two endpoints can occur. For a geometric progression in an odd prime field this would give $`x^s=\pm1`$ and order at most $`2s<n`$. Thus at the eligible orders $`\mathop{\mathrm{ord}}_p(x)\ge n`$ this endpoint case is excluded.

## Sharpness for general automorphism orbits

Take $`G=\mathbb F_2^s`$, let $`A`$ cycle the standard basis vectors, take $`a`$ to be the first one and set $`n=3s-1`$. The endpoint is the vector of the $`s`$ bit parities on the residue classes of positions modulo $`s`$. Hence $`Y_n=2^s`$. One residue class occurs just twice. Every collision mask, and thus every product of two masks, has equal bits at those two sites. The square is proper and (1) is attained for every $`s\ge1`$. Whether the geometric orbit in an odd prime field of order at least $`n`$ admits a sharper universal exponent under the same square defect is a separate question.
