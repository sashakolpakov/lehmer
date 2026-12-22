# Mixed radicals of distinct small degree records

Let $H(u)=\ln M(u)$ for an algebraic unit $u$, and write $d(u)$ for its degree and $h(u)=H(u)/d(u)$ for its absolute logarithmic Weil height. Let $`h_d`$ be the minimum positive $H$ through degree $d$ among units. Fix $`0<a<A`$ and $B>0$. For a large real parameter $J$ take any list of **distinct strict record degrees**

~~~math
 e^{aJ}\le d_i\le e^{AJ},\qquad h_{d_i}\lt h_{d_i-1},\qquad
 H(\alpha_i)=h_{d_i}\le B,\qquad d(\alpha_i)=d_i.
~~~

Choose one attaining unit at each degree. In the group of all algebraic units modulo roots of unity, written additively and tensored with $\mathbb Q$, denote the class of $u$ by $[u]$. Write $`V_i`$ for the rational span of the classes of all conjugates of $`\alpha_i`$.

**Theorem.** For all sufficiently large $J$ the sum of the $`V_i`$ is direct. Suppose an algebraic unit $\gamma$ satisfies

~~~math
 [\gamma]\in\bigoplus_i V_i,\qquad
 [\gamma]=\sum_i v_i,\qquad
 \ell=\#\{i:v_i\ne0\}\ge2.
~~~

Then with $D$ the number of conjugate classes of $\gamma$ modulo torsion,

~~~math
 \boxed{\displaystyle
 D\ge\prod_{v_i\ne0}\frac{c d_i}{H(\alpha_i)^2 J^{26}},\qquad
 H(\gamma)\gg\frac{D^{(1-1/\ell)/2}}{(\ln(3D))^{13}}
             \ge \exp(c'\ell J).}                                      \tag{1}
~~~

The constants can depend on $a,A,B$. The span condition on $[\gamma]$ means that some positive power of $\gamma$ is, up to torsion, a product of integral powers of the specified conjugates. The support counts indices whose whole contribution survives modulo torsion. Arbitrary denominators and negative exponents are allowed. The theorem gives no bound of this form if $[\gamma]$ has a further component outside the indicated sum.

There is also an exact restriction on the real numbers $`h_{d_i}`$. They are rationally independent. For any integer polynomial $P$ with $`1<M(P)<2`$,

~~~math
 \ln M(P)\in\sum_i\mathbb Q h_{d_i}
    \quad\Longrightarrow\quad
 \ln M(P)\in\sum_i\mathbb Z_{\ge0}h_{d_i}.                                \tag{2}
~~~

For irreducible $P$ only one coefficient can be nonzero. In particular no positive difference of two of the records below $\ln 2$ can itself be the log measure of an integer polynomial. We prove (2) separately since $H(\gamma)$ in (1) is the log measure of an algebraic number, which need not equal $`\ln|\gamma|`$.

## Arithmetic inputs

Every $`\alpha_i`$ is reduced, meaning no two distinct conjugates have torsion quotient. Otherwise for some $s>0$ the field $`F=\mathbb Q(\alpha_i^s)`$ is proper in $`K=\mathbb Q(\alpha_i)`$. The relative norm of $`\alpha_i`$ to $F$ is a root of unity times $`\alpha_i^{[K:F]}`$, hence nontorsion of log measure at most $`H(\alpha_i)`$, contradicting the record. For any reduced unit $u$ one has $\mathbb Q(u^s)=\mathbb Q(u)$ for every $s>0$. Thus a conjugate from one record and a conjugate from another are multiplicatively independent, since otherwise their fields and degrees would agree.

We use the repository's [alternating block theorem](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md), including its [primitive group input](../../research/lehmer-mahler-measure/reduction-to-natural-alternating-blocks.md). For any reduced nontorsion unit of bounded measure and sufficiently large degree $d$, the labels are the rational lines of its conjugate classes. Each label carries at most two conjugates, since rationally proportional conjugate classes have equal positive heights and so coincide up to sign. The labels have a Galois-invariant partition into $t$ blocks of size $b$ with $d/2\le bt\le d$. The permutation action contains a copy of the alternating group on each block fixing the remaining labels. We use this theorem for all signatures.

For multiplicatively independent $u,v$ with joint degree $N$, [Pontreau, Corollaire I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3) in dimension two with the transposition, squared, gives

~~~math
 h(u)h(v)\ge\frac{4\cdot10^{-42}}{N(\ln(3N))^{26}}.                     \tag{3}
~~~

Two distinct labels in one block are independent. An ordered pair of conjugates above them has at most $4tb(b-1)\le4db$ images. Consequently the block parameters of a unit $u$ as above satisfy

~~~math
 b\gg\frac{d}{H(u)^2(\ln(3d))^{26}},\qquad
 t\ll H(u)^2(\ln(3d))^{26}.                                             \tag{4}
~~~

## Keeping the other splitting fields fixed

Let $L$ be the compositum of the record splitting fields and $`G=\mathop{\mathrm{Gal}}(L/\mathbb Q)`$. We give the simultaneous version of the [argument excluding linked blocks](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md#ruling-out-linked-alternating-factors). We can include in the argument any finite number of additional reduced nontorsion units in $L$ of bounded measure and degrees between $e^{a'J}$ and $e^{A'J}$ for fixed $`0<a'\le a`$, $A'\ge A$, provided no conjugate of any of them represents a line of a record. These additional units may have common lines with one another. Keep the lists of labels separate.

Let $K$ be the kernel of the simultaneous permutations of the blocks, so its elements preserve every block setwise. Every simple section of $G/K$ has order at most $\max t!$ over the lists. Indeed $G/K$ embeds in the product of their groups $`S_t`$. For any subgroup of that product, a surjection to a simple group either factors through the first projection or maps the kernel of the projection onto the simple group. Induct on the factors. This argument permits arbitrarily many lists.

On a given block the image of $K$ is normal in the image of its setwise stabilizer, which contains $`A_b`$. Since $`|A_b|>\max t!`$ by (4) at large $J$, this image of $K$ must contain $`A_b`$. Otherwise the quotient by it would contain a copy of $`A_b`$ and be a section of $G/K$. The terminal derived subgroup $K^{(\infty)}$ therefore acts on the blocks as a subdirect product of the $`A_b`$. It is normal in $G$.

As in the linked-block argument, a subdirect product of nonabelian simple groups is a product of diagonal copies. This follows by forgetting one factor at a time. A trivial kernel gives the graph of a surjection onto the forgotten simple group, and exactly one of the preceding simple factors maps onto it, since their images are commuting normal subgroups. A nontrivial kernel supplies the full forgotten factor.

Any two linked blocks have the same size $b$ and a unique equivariant bijection, since $b\ge8$, automorphisms of $`A_b`$ are induced by permutations of the letters, and the centralizer of $`A_b`$ on the letters is trivial. By normality, the images of a matched pair are matched in their target blocks. If a record block and any other block were linked, there would thus be a matched pair of independent conjugates of joint degree at most $4bt t'$ for block counts $t,t'$. This also works for two different blocks of the same record. Since the degrees are at least $bt$ and $bt'$, (3) would imply

~~~math
 H(u)H(v)\gg b/J^{26},
~~~

contradicting bounded measure. Hence each individual record block has its own independent alternating factor.

For each $i$ take the preimage in $K^{(\infty)}$ of the product of the alternating factors on its blocks, with identity on all other labels. Take the terminal derived subgroup of that preimage and call it $`N_i`$. This is a perfect normal subgroup of $G$, since the full collection of blocks of that record is invariant. It still maps onto $`A_{b_i}^{t_i}`$ since this product is perfect. It fixes all other listed conjugates individually, since the permutations fixing their labels act within fibers of size at most two and hence commute there. The kernel on the labels of record $i$ in $`N_i`$ is likewise abelian, since the record conjugates generate $L$.

Every nontrivial permutation action of $`N_i`$ has degree at least $`b_i`$. Its image is perfect and, modulo the image of the abelian kernel, is a quotient of $`A_{b_i}^{t_i}`$. If the image is nontrivial, this quotient is nontrivial since a perfect abelian group is trivial. Thus the image has order at least $`b_i!/2>(b_i-1)!`$. In particular the degree of **each** conjugate of $`\alpha_i`$ over the compositum of all the other record splitting fields is at least $`b_i`$. Compare the [estimate for almost every conjugate over earlier individual fields](../2026-12-19/simultaneous-scalar-projections-of-the-decreases-at-all-dyadic-degrees.md).

## The conjugate spaces and a short pair orbit

The averaging operator $`E_i=|N_i|^{-1}\sum_{\sigma\in N_i}\sigma`$ kills $`V_i`$. Indeed, a conjugate $u$ of $`\alpha_i`$ has an $`N_i`$-orbit of size $`q\ge b_i`$. By normality, its orbit product $w$ has at most $`d_i/q`$ conjugates, since the orbits partition the conjugates of $u$. Also $h(w)\le qh(u)$, so $H(w)\le H(u)$. The strict record forces $w$ to be torsion. This proves $`E_i[u]=0`$. On every other $`V_j`$ the operator is the identity. Applying $`1-E_i`$ to any proposed relation proves directness.

A nonzero $`v_i\in V_i`$ therefore has an $`N_i`$-orbit of size $`o_i\ge b_i`$. Each group fixes the other components pointwise. The orbit of $[\gamma]$ contains every tuple of these component choices, so $`D\ge\prod_{v_i\ne0}o_i`$. The action here factors through $G$ because the class is a sum of classes represented in $L$.

For precision, take the conjugates of $\gamma$ in equivalence classes modulo torsion. All classes have the same size $e$. The product $`\gamma_0`$ of the members of the class of $\gamma$ has class $e[\gamma]$, and the products for distinct classes are distinct even modulo torsion. Thus $`\gamma_0`$ is reduced of degree $D$, and $`H(\gamma_0)=D e h(\gamma)=H(\gamma)`$. A positive power of $`\gamma_0`$ lies in $L$ by clearing the denominators and torsion, so $`\gamma_0\in L`$ by reducedness.

Choose $i$ with smallest $`o_i`$ among the nonzero components, so $`o_i\le D^{1/\ell}`$. Take $`\tau\in N_i`$ moving $`v_i`$. The units $`\gamma_0,\tau\gamma_0`$ are multiplicatively independent. A proportionality of classes would have scalar one by any other nonzero component, whereas the $`i`$th component has changed. For each possible image of $`\gamma_0`$ under $G$, the second entry of the pair lies in the $`N_i`$-orbit of that image by normality. This orbit has size $`o_i`$ by reducedness. Their joint degree is at most $`D o_i`$, so (3) gives

~~~math
 \frac{H(\gamma)^2}{D^2}\gg\frac{1}{D o_i(\ln(3D))^{26}}.
~~~

This proves (1) using (4), since $D\ge\exp(a\ell J/2)$ for large $J$ and the exponent of $D$ in (1) is at least $1/4$.

## Which log measures can lie in the span?

The positive real number $`M(\alpha_i)`$ is the product of its exterior conjugates up to sign. Its class in $`V_i`$ is nonzero, so directness proves rational independence of the real logarithms.

To prove (2), remove all measure-one factors of $P$. Since $`M(P)<2`$, every remaining irreducible factor has unit leading and constant coefficients in absolute value. Let $u$ run over one root per remaining factor with repetition. The rational span condition gives $M(P)^s\in L$ for some positive integer $s$. Every automorphism fixing $L$ therefore preserves the modulus of $M(P)$. For each $u$, the modulus of the product of the exterior conjugates is maximal among all subsets of that size, with equality only for the exterior subset itself. Since the product of these maxima is preserved, each exterior subset is preserved separately.

For each $u$ partition its conjugates into orbits over $L$. These orbits are permuted transitively by the absolute Galois group, since $L$ is normal. Each orbit consists entirely of exterior roots or entirely of roots of modulus at most one. The orbit products are in $L$ and give the conjugates of one unit, with some common multiplicity $g$. Its measure raised to $g$ is exactly $M(u)$. Replacing that unit by the product of a torsion class as above gives a reduced unit $z\in L$ with

~~~math
                    M(u)=M(z)^g,\qquad 0\lt H(z)<\ln 2.                   \tag{5}
~~~

All such $z$ have degree at most $e^{A'J}$ for a fixed $A'$. Indeed $`\ln [L:\mathbb Q]\le\sum_i\ln(d_i!)\le\exp(O_A(J))`$ since the record degrees are distinct. At large degree the block theorem for $z$ gives $b!/2\le[L:\mathbb Q]$ and (4) gives $b\gg d(z)/(\ln(3d(z)))^{26}$. Together these give the asserted upper bound.

If a conjugate $z'$ of $z$ lies on a line of a record conjugate $u'$, write $[z']=(p/q)[u']$ in lowest terms with $q>0$. By reducedness $\mathbb Q(z')=\mathbb Q(u')$, since suitable nonzero powers agree. Choose integers $r,s$ with $rp+sq=1$. The unit $(z')^r(u')^s$ in this field has class $[u']/q$ and hence log measure at most $H(u')/q$. Minimality through $`d_i`$ gives $q=1$. Thus $`H(z)=|p|h_{d_i}`$.

Include all the remaining $z$ with $d(z)\ge e^{aJ/2}$ as additional lists in the simultaneous argument, using $a'=a/2$. The resulting $`N_i`$ fix these units and all their conjugates. They also fix the conjugates of each remaining smaller $z$ since $`d(z)<b_i`$. Hence after removing the matching factors in (5), the class of the residual product of measures is fixed by all $`N_i`$. It still belongs to the sum of the $`V_i`$, where the common fixed space is zero by the averaging argument. A positive real torsion value is one. As every factor retained in (5) has measure greater than one, there are no residual factors. This proves (2), including the assertion for a single irreducible.

## Consequence at the binary scale

Under failure of uniform growth and a positive limsup in the [Abel average of the least likely pattern](an-abel-average-of-the-least-likely-binary-pattern.md#many-strict-records-or-a-vanishing-average), the selected degrees there lie in the displayed range for fixed $a,A$ and arbitrarily large $J$. In particular a radical with nonzero contributions from a positive fraction of those records has log measure at least $\exp(c''J^2)$. Even two records cannot produce a further small unit by mixing their conjugates in this way. These restrictions do not exclude a family of independent records with the required spacing.
