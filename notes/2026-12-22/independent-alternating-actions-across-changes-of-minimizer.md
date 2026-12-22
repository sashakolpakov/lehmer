# Independent alternating actions across changes of minimizer

Consider either version of the [annulus experiment](the-annulus-test-from-subset-counts-on-one-prime-cycle.md#a-finite-experiment), with arbitrary tie choices. At an uncapped index let $`\alpha_m`$ be the algebraic lift of the selected multiplier. Write $`d_m`$ for its degree and $`h_m`$ for its log Mahler measure. Its **profile** is the multiset of $`|\ln|z||`$ over all its conjugates $z$.

Keep the indices

~~~math
                 b_m>0,\qquad d_m>(\ln m)^{38} .                       \tag{1}
~~~

We can start at an absolute sufficiently large index. The discarded terms from $m\ge M$ in **each** of the two series in the annulus experiment have sum

~~~math
                        O((\ln M)^{41}/M).                            \tag{2}
~~~

For each retained index there is a block size $`B_m\gg d_m/(\ln d_m)^{36}`$. Write $`F_m`$ for the compositum of the full splitting fields of **all** earlier retained lifts with profiles different from the current one. Then

~~~math
 [F_m(\alpha_m):F_m]\ge B_m,\qquad
 [F_m L_m:F_m]\ge (B_m!/2)^{t_m},                                    \tag{3}
~~~

where $`L_m`$ is the current splitting field and $`t_m B_m\ge d_m/2`$. The latter bound comes from independent alternating permutations on $`t_m`$ blocks of conjugate lines. There is no restriction on the number or age of the earlier profiles. Earlier occurrences of the current profile are excluded from $`F_m`$ because they have the same splitting field.

For any finite selection of retained indices with distinct profiles, numbered in increasing order, choose any conjugate $`a_i`$ of each lift. Write $`B_i`$ for the corresponding block sizes. For every choice of nonzero integers $`k_i`$ we have

~~~math
 \mathbb Q\left(\prod_i a_i^{k_i}\right)=\mathbb Q(a_1,\ldots,a_s),
 \qquad [\mathbb Q(a_1,\ldots,a_s):\mathbb Q]\ge\prod_i B_i.          \tag{4}
~~~

The monomials $`\prod_i a_i^{k_i j_i}`$ with $`0\le j_i\lt B_i`$ are linearly independent over $\mathbb Q$. Thus any divergent loss must persist on profiles satisfying these simultaneous degree restrictions. The bounds allow infinitely many such profiles.

## Which indices can be discarded

Use [equations (5)–(7) of the annulus comparison](the-annulus-test-from-subset-counts-on-one-prime-cycle.md#the-radial-quantity-read-by-the-central-positions). At an uncapped index suppress $m$ and write

~~~math
 T=\ln(2)/m,\quad u_z=|\ln|z||,\quad
 e(u)=\frac{(T-u)_+^2}{4T},\quad f(u)=\frac u2+e(u),\quad
 G=\sum_z f(u_z)=h+E,\qquad E=\sum_z e(u_z).
~~~

We have $d\lt 4m$, $h\le 1$, and $G$ is within $O(m^{-3})$ of the minimum, so it is at most the score of any nontorsion unit plus $O(m^{-3})$. By the [degree lower bound](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) and finiteness in bounded degree, $G\ge h\gg(\ln m)^{-3}$. Set

~~~math
 D=\frac12\sum_z(T-u_z)_+,\qquad R=\frac{D-E}{G}.
~~~

Here $E\le D/2$, $D\le dT/2$ and $D^2\le dT E\le 4GE$. The endpoint and floor comparisons read

~~~math
 1-\frac{\ln Y_0}{\ln Y_K}=\frac{D}{h+D}+O(m^{-3}/G),\qquad
 b_m=\left\lfloor m\big(R+O(m^{-3}/G)\big)\right\rfloor.
~~~

At $`b_m=0`$ the endpoint term after division by $m$ is $O(m^{-2})$, since $D/(h+D)\le 2R$. At $d\le(\ln m)^{38}$ each term is $O((\ln m)^{41}/m^2)$. The cap gives zero by convention. Summing proves (2).

Suppose the norm of $`\alpha_m`$ to a proper subfield of its root field is nontorsion, with relative degree $r\ge2$. In each fiber of embeddings let $v$ be the absolute log modulus of the norm. Then $`v\le\sum_{i=1}^r u_i`$. Since $f$ increases and $e$ decreases weakly on the nonnegative axis,

~~~math
 f(v)\le f\left(\sum_i u_i\right)
       \le \frac12\sum_i u_i+\frac1r\sum_i e(u_i).
~~~

Summing gives an upper bound $h+E/r$ for the score of the norm. Repetition of its conjugates in the subfield only increases this sum. Near minimality implies $E\ll m^{-3}$, so $mR\le 2m\sqrt{E/G}=o(1)$. This would give $`b_m=0`$. Hence all such norms are torsion at retained indices. In particular

~~~math
           \mathbb Q(\alpha_m^j)=\mathbb Q(\alpha_m)\quad(j\ne0),      \tag{5}
~~~

since the norm to the field on the left, raised to the $`j`$th power, is a nonzero power of $`\alpha_m`$. Equivalently no two distinct conjugates have torsion quotient. Call this property reducedness.

Also $`\alpha_m`$ is primitive modulo roots of unity in the unit group of its field. Indeed if it equals $\zeta\beta^r$ for a root of unity $\zeta$ and a unit $\beta$ in the field, $r\ge2$, the score of $\beta$ is at most $`\sum_z f(u_z/2)`$. The piecewise formula $f(u)=T/4+u^2/(4T)$ for $u\le T$, $f(u)=u/2$ for $u\ge T$, gives

~~~math
  \sum_z(f(u_z)-f(u_z/2))\gg
    \sum_z\frac{u_z^2}{\max(u_z,T)}
       \ge \frac{4h^2}{\sum_z\max(u_z,T)}\gg h^2/G.
~~~

Here $f(u)\ge\max(u,T)/4$. This contradicts the $O(m^{-3})$ tolerance since $G=O(1)$ and $h\gg(\ln m)^{-3}$.

In the rational vector space $`\overline{\mathbb Q}^{\,\times}/\mu_\infty`$ write $[a]$ for the class modulo torsion and use additive notation. The line of $a$ is $\mathbb Q[a]$. If two retained conjugates lie on the same line, nonzero integer powers agree after clearing the torsion. By (5) their root fields coincide. In the free abelian unit group modulo torsion of this common field, primitive elements on one line are equal up to sign. Thus the two conjugates agree up to inversion and multiplication by a root of unity, giving identical profiles and splitting fields.

## A block separated from all other fields of bounded degree

Here is a version independent of the annulus experiment. Take a reduced nontorsion unit $a$ of sufficiently large degree $d$ and log measure at most one. Its conjugate lines form one orbit $\Omega$. Let $F$ be the compositum of the splitting fields of any finite collection of nontorsion units of log measure at most one whose line orbits are disjoint from $\Omega$ and whose degrees are at most

~~~math
                             \exp(d^{1/37}).                          \tag{6}
~~~

Let $L$ be the splitting field of $a$. We show that the permutations on $\Omega$ induced by $`\mathop{\mathrm{Gal}}(FL/F)`$ contain $`A_B^t`$ on the minimal nonsingleton blocks, where

~~~math
                  d/2\le Bt\le d,\qquad t\ll(\ln d)^{36}.             \tag{7}
~~~

Each conjugate line contains at most two conjugates. Indeed a rational proportionality between classes of equal positive height has ratio $\pm1$, and reducedness allows at most one conjugate with each sign. We use the [alternating block theorem for reduced units](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md#ruling-out-linked-alternating-factors) with measure ceiling $\exp(1)$. It gives the block partition and the alternating actions for the individual field. To sharpen its bound on $t$, take two different lines in one block. Their lifts generate a field of degree $D\le4t B^2$ by orbit counting. They are multiplicatively independent and each has absolute logarithmic height at most $1/d$. The [two-variable instance of the height inequality (3)](../2026-12-19/short-multiplicative-relations-and-injective-binary-readings-between-minimizers.md#orbit-counting-and-small-dimensional-subsets) gives

~~~math
                     D\gg d^2/(\ln(3D))^{36}.
~~~

This proves (7), uniformly for all the large reduced units under consideration.

First suppose the other units are reduced. Form the common Galois image $H$ on the separate sets of conjugate lines. For each sufficiently large degree $`d_j`$ use the partition above, with sizes $`B_j\ge8`$ and counts $`t_j`$. Include the distinguished orbit with $`d_j=d`$. Let $U$ be the subgroup of $H$ acting by even permutations inside every block and trivially on all remaining bounded-degree sets. It is normal, and $H/U$ embeds into a product of groups of orders at most $`2^{t_j}t_j!`$ and groups of bounded order. By (6) and (7),

~~~math
                  \max_j t_j\ll d^{36/37}=o(B).
~~~

Every individual group in this product has order smaller than $`|A_B|`$. Thus $H/U$ has no section isomorphic to $`A_B`$, regardless of the number of fields. Indeed a subgroup of the product can be filtered by successively imposing triviality in each coordinate. Each successive quotient embeds in a single factor, which rules out a simple quotient of the indicated size.

The projection of $U$ on each block is normal in the action of the block stabilizer, which contains the natural alternating group. As it lies in that simple group, it is either trivial or the entire alternating group. On the distinguished orbit it must be the latter, since otherwise the block stabilizer modulo $U$ would give a section $`A_B`$ of $H/U$.

Deleting trivial projections, $U$ is a subdirect product of nonabelian simple groups. By the [diagonal argument for alternating blocks](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md#ruling-out-linked-alternating-factors) it is a product of diagonal factors on disjoint groups of blocks. A link to a distinguished block requires the other block to have size $B$ and gives a unique equivariant matching between the two blocks. This uses $B\ge8$, so all automorphisms of $`A_B`$ are induced by permutations and its centralizer on the letters is trivial. Normality of $U$ transports the matching to every ordered pair of image blocks.

For a linked block in orbit $j$, including possibly a second block in the distinguished orbit, the matched lines have joint orbit of size at most $`B t t_j`$. They are different lines. Choosing conjugates over them gives multiplicatively independent units with joint field degree satisfying

~~~math
          4 B t t_j\ge D\gg \frac{d d_j}{(\ln(3D))^{36}}
                        \ge \frac{B^2 t t_j}{(\ln(3D))^{36}}.
~~~

This would force $B\ll d^{36/37}$ by $`D\le d d_j`$ and (6), contradicting (7). Thus each distinguished block supports an individual alternating factor fixing all other lines.

Lift the product of those factors, with identity on the other sets, to the common Galois group by taking its full preimage. Its action on the actual conjugates of the other units lies in a product of groups of order at most two. Its commutator subgroup therefore fixes $F$ pointwise and still surjects onto $`A_B^t`$ by perfectness.

Finally, for an unreduced other unit $v$, replace it by the product $w$ of the conjugates in its class modulo torsion. By the [class product identity (2)](../2026-12-19/short-multiplicative-relations-and-injective-binary-readings-between-minimizers.md#orbit-counting-and-small-dimensional-subsets) this is reduced, has the same log measure and line orbit, and has no larger degree. The original splitting field is contained in a solvable Galois extension of the new splitting field, since a positive power of each original conjugate is a power of a conjugate of $w$. One can adjoin the required roots of unity and then radicals. Over the compositum of the replacement fields these extensions together remain solvable. Lift the subgroup surjecting onto $`A_B^t`$ and take sufficiently many derived subgroups to kill this solvable action. The image on the distinguished lines still contains the perfect product. This proves the assertion for general $F$.

## Consequences for profiles and products

For (1), all earlier degrees are at most $`4m\lt\exp(d_m^{1/37})`$ eventually. Distinct profiles have disjoint line orbits as proved above. Apply (7) with $`F=F_m`$. A conjugate has at least $`B_m`$ images over $`F_m`$, and the splitting field action has order at least $`(B_m!/2)^{t_m}`$. This proves (3).

Conversely two retained lifts with disjoint line orbits cannot have equal profiles. If they did, take a nonzero absolute log modulus from the common profile and choose a corresponding conjugate from each lift. Invert if necessary to obtain $u$ from the later lift and $v$ from the earlier with $`|u|=|v|>1`$. Then $[u]+[\bar u]=[v]+[\bar v]$ is fixed over the earlier splitting field. If the two lines on the left coincide, the sum is $2[u]$ by the common modulus. This is impossible because the line moves. If they are different, fix the second line and move the first by the alternating permutations. The first class has at least $`B_m-1`$ images while the second has at most two, also impossible. This proves the assertion about repeated profiles.

In (4) each successive root has degree at least $`B_i`$ over all earlier splitting fields. The same holds for its $`k_i`$th power by (5). The tower law proves the degree lower bound and successive linear independence of the powers proves the monomial assertion.

To prove the field equality, compare two conjugate tuples giving the same product. For the last exponent $k$ and last conjugates $u,v$, the quotient $(u/v)^k$ belongs to the compositum of the earlier splitting fields. Thus $[u]-[v]$ is fixed over that compositum. The preceding argument with the second line fixed rules out different lines. Distinct conjugates on the same line would give $[u]-[v]=2[u]$ by reducedness, again impossible. Thus $u=v$. Cancel and repeat. Every embedding of the joint field is distinguished by the product, proving (4).

## One prime for mixed sums

For a concrete consequence take $7\le s\le11$ retained indices in $[M,2M]$ with different profiles and $`d_i\ge M/(\ln M)^5`$. The latter restriction discards a summable tail $O(1/\ln M)$ by the estimates for (2). Put $`m_*=\max m_i`$ and $`N=10m_*^{12}`$. There is one $N$-bit prime and reductions $`x_i`$ of all the chosen conjugates with orders at least $N$, preserving the individual annulus counts at their respective widths. Simultaneously for every integer tuple

~~~math
                         1\le |k_i|\le \exp(M^{11}),
~~~

the product $`\prod_i x_i^{k_i}`$ has order at least $N$ and the complete enlarged list [in (1) of the experiment](the-annulus-test-from-subset-counts-on-one-prime-cycle.md#a-finite-experiment) at width $`m_*`$ has all subset sums distinct at this multiplier. Also all subset sums of the grid

~~~math
           \left(\prod_i x_i^{k_i j_i}\right)_{0\le j_i\lt B_i}
~~~

are distinct. The individual minima at the smaller widths use their original bit lengths. The simultaneous reduction preserves their counts without asserting minimality in the larger prime.

Indeed the joint field has degree $D$ with

~~~math
        M^{7-o(1)}\le\prod_i B_i\le D\le (8M)^{11}.
~~~

By (4) the product admits no polynomial relation of degree at most $`2m_*^6`$ over the rationals. Every positive power of the product generates the same field by (4), so it is nontorsion. A difference between distinct subsets gives a nonzero polynomial after clearing negative powers, by uniqueness of the binary digits at each position. The grid comparisons hold by monomial independence.

The absolute field discriminant $\Delta$ satisfies $\ln(\Delta D^D)=O(D\ln M)=o(N)$. Indeed choose an integral rational basis from the monomials with exponents less than $`d_i`$ in the respective coordinates. In each embedding the maximum entry is bounded by $`\prod_i\max(1,|a_i|)^{d_i}`$ evaluated there. These bounds multiply to $`\exp(D\sum_i h_i)`$ over all embeddings, so Hadamard bounds the basis discriminant by $`D^D\exp(2D\sum_i h_i)`$. Apply the [degree-one prime count used for (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment). Its discriminant and degree condition gives at least $2^{N-o(N)}$ degree-one prime ideals over $N$-bit primes.

There are only $\exp(O(M^{11}))$ comparisons, including all exponent choices, all individual lists, grid and product readings, and the order tests $`a_i^j-1`$ and $`(\prod_i a_i^{k_i})^j-1`$ for $1\le j\lt N$. Indeed the largest enlarged list has $O(M^6)$ binary positions and the grid has $O(M^{11})$. Every nonzero difference is an algebraic integer, since the bases are units. Its log absolute norm is at most $\exp(O(M^{11}))$ by the triangle inequality in all $D$ embeddings, using $`|\ln|\sigma(a_i)||\le1`$ and the exponent bound. Hence only $\exp(O(M^{11}))$ prime ideals divide any of the nonzero differences. Avoiding these ideals proves the simultaneous assertion.

These estimates separate different profiles arithmetically. They leave open the total loss accumulated as distinct profiles enter the annulus minimum.
