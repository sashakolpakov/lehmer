# Matrix ranks of colliding ordinary binary words

Let $`p`$ be prime, $`x\in\mathbb F_p^\times`$, and $`Y`$ the number of distinct sums of subsets of the first $`n`$ powers of $`x`$, starting with $`1`$. Choose $`abt\le n`$ positions and arrange them in an $`a\times b`$ array of packets of $`t`$ bits. Inside each packet label the sites by any $`t`$ distinct complex roots of unity. For a word $`u`$ let $`Z(u)`$ be the complex matrix whose entries are the sums of the selected labels in their respective packets. The labels and the original powers play different roles. Only the original powers determine when two words collide.

## A positive exponent from low-rank differences

Take two independent fair words $`U,V`$. Suppose that among colliding pairs, a proportion at least $`\eta>0`$ have $`\mathop{\mathrm{rank}}(Z(U)-Z(V))\le s`$, where $`0\le s<\min(a,b)`$. Then

~~~math
 Y\ge \eta\,(q;q)_\infty\,q^{-(a-s)(b-s)},\qquad
 (q;q)_\infty=\prod_{j\ge1}(1-q^j),\qquad
 q=2^{-\lceil t/20\rceil}.
~~~

This tests the union of **all** column spaces of dimension at most $`s`$. In a square array, losing a fraction $`\delta`$ of the rank gives $`\ln Y\ge (\ln 2)\delta^2 a^2t/20+\ln\eta+\ln (1/2;1/2)_\infty`$. The labels, choice of sites, and an arbitrary matrix added to the difference can depend on $`V`$. Any exemptions among the pairs are accounted for by $`\eta`$.

Indeed each packet contains at least $`\lceil t/20\rceil`$ sites with all binary subset sums distinct. The support bound $`e^{t/5}`$ for distinct roots of unity gives this by Sauer–Shelah applied to the lexicographically first representatives, since the binary entropy in nats at $`1/20`$ is less than $`1/5`$. Condition on the other bits. The probability of each scalar outcome is at most $`q`$. [Support and extraction for distinct roots of unity](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md) · [Lexicographic extraction argument](concentration-on-affine-subspaces-of-cyclotomic-binary-packets.md)

Here is the matrix estimate over any field. Suppose all entries are independent, each with maximum atom at most $`q<1`$. Expose columns until the rank reaches $`s+1`$ or there have been $`h=b-s`$ columns in the span of their predecessors. One of the two events occurs by column $`b`$, and the latter means that the final rank is at most $`s`$. At rank $`i`$ the probability the next column stays in the span is at most $`q^{a-i}`$. Indeed $`i`$ pivot coordinates determine the other $`a-i`$ coordinates on that span. This estimate also holds after translating individual entries.

For a history reaching the $`h`$th failure to increase rank, let $`f_i`$ count such failures at rank $`i`$, padding the list by zeros up to $`s`$. These counts sum to $`h`$ and determine the sequence of rank increments up to the stopping time. Bound each increment probability by one. The resulting upper bound is

~~~math
 q^{(a-s)(b-s)}
 \sum_{f_0+\cdots+f_s=h}q^{\sum_{i\lt s}(s-i)f_i}
 \le q^{(a-s)(b-s)}\prod_{j=1}^{s}(1-q^j)^{-1}.
~~~

After conditioning on $`V`$, this applies to the packet matrices. Cauchy–Schwarz gives collision probability at least $`1/Y`$. Multiplying by $`\eta`$ and comparing the two probabilities proves the claim.

## An explicit set of masks that a slow multiplier must realize

Take $`t=1`$ and read the differences modulo two, so the mask of differing bits is the matrix $`U+V`$ over $`\mathbb F_2`$ on the selected sites. Suppose $`a\le b`$. Identify each length-$`b`$ row with $`\mathbb F_{2^b}`$ using a fixed binary basis. Choose $`a`$ linearly independent elements $`z_1,\ldots,z_a`$ of that field. Consider the binary linear space $`C_s`$ of matrices with rows $`L(z_i)`$, where

~~~math
 L(T)=\sum_{j=0}^{a-s-1} c_j T^{2^j},\qquad c_j\in\mathbb F_{2^b}.
~~~

Each nonzero such polynomial has at most $`2^{a-s-1}`$ roots. Its binary-linear action on the span of the $`z_i`$ thus has rank at least $`s+1`$. In particular the coefficient-to-matrix map is injective and $`|C_s|=2^{b(a-s)}`$. This is the usual linearized-polynomial construction of a maximum rank-distance code.

Fix the bits outside the array and take **any** coset of $`C_s`$ inside the array. Some endpoint of the ordinary subset-sum map receives at least $`\lceil |C_s|/Y\rceil`$ words in this coset. Subtract a fixed word in that fiber from each other one, reading the masks modulo two. At least

~~~math
                \left\lceil\frac{2^{b(a-s)}}Y\right\rceil-1
~~~

distinct nonzero masks of $`C_s`$ are supports of genuine signed relations among the chosen powers of $`x`$. Each is realized by flipping bits of the **same** word and every one has rank at least $`s+1`$. Thus if only $`K`$ such masks admit a signed relation on an array, then $`Y\ge 2^{b(a-s)}/(K+1)`$. If every collision on the array has mask rank at most $`s`$, the stronger conclusion $`Y\ge 2^{b(a-s)}`$ follows. This holds at every prime and for every ordering of the selected powers.

## The partition function in the rank estimate

For the ordinary binary masks with two independent fair words, all entries of $`U+V`$ are independent fair bits **before** conditioning on the cyclic collision. In a square array of side $`a`$, put $`q=1/2`$ and $`(q;q)_m=\prod_{j=1}^m(1-q^j)`$, with $`(q;q)_0=1`$. The exact probability of corank $`d`$ is

~~~math
 q^{d^2}\frac{(q;q)_a^2}{(q;q)_d^2(q;q)_{a-d}}.
~~~

To count matrices of rank $`a-d`$, factor each as an injective matrix times a surjective one and divide by the number of bases of the intermediate space. Letting $`a`$ tend to infinity gives $`(q;q)_\infty q^{d^2}/(q;q)_d^2`$ for each $`d`$. Its total mass is one by the Durfee-square identity. A partition with Durfee square of side $`d`$ has independent diagrams to the right and below with at most $`d`$ rows or columns, yielding

~~~math
 \sum_{d\ge0}\frac{q^{d^2}}{(q;q)_d^2}=\frac1{(q;q)_\infty}.
~~~

The normalization is an eta value, $`(q;q)_\infty=q^{-1/24}\eta(\tau)`$ for $`q=e^{2\pi i\tau}`$. Applying it to cyclic growth requires information about the rank distribution **conditional** on an ordinary collision. The marginal rank law supplies the cost of a rank deficit. A uniform lower bound on the share of collisions exhibiting such a deficit remains open. [Fulman and Goldstein, finite-field rank distributions](https://arxiv.org/abs/1211.0504)

For example, the rank law gives a test that uses all deficits at once. Write $`D=a-\mathop{\mathrm{rank}}(U+V)`$ on a binary square and $`C`$ for the event of an ordinary collision. Multiplication of each point probability by $`2^{d^2}`$ cancels its leading cost. The remainder is at most $`(q;q)_\infty^{-2}`$ because $`(q;q)_a/(q;q)_{a-d}\le1`$ and $`(q;q)_a\le1`$. Thus $`\mathbb E[2^{D^2}]\le (a+1)(q;q)_\infty^{-2}`$. Jensen's inequality conditional on $`C`$, followed by $`\Pr(C)\ge1/Y`$, gives

~~~math
 \ln Y\ge(\ln 2)\,\mathbb E[D^2\mid C]
          -\ln(a+1)+2\ln(q;q)_\infty,\qquad q=1/2 .
~~~

In particular, if $`a^2\sim n`$ and the ordinary support is subexponential, the mean square **relative** corank of a colliding pair tends to zero on every such array, including an arrangement selected from the second word alone.

## The exact arithmetic correction to each kernel moment

Use a fixed array of $`m=ab`$ sites. In this section collide the two words on those sites alone, write $`C`$ for their collision event, $`R`$ for the rank of their binary difference, and $`P_C=\Pr(C)`$. Let $`\xi`$ be a uniform residue modulo $`p`$. Given $`\xi`$, make a second binary matrix $`T`$ by independently setting its entry at site $`i`$ to one with probability $`\sin^2(\pi\xi x^i/p)`$. Write $`w_j=\Pr(\mathop{\mathrm{rank}}T=j)`$. For the Gaussian binomial coefficient $`\binom{u}{v}_2`$ counting $`v`$-dimensional binary subspaces in dimension $`u`$, taken as zero when $`u<v`$, one has $`w_0=P_C`$ and

~~~math
 M_k:=\mathbb E\!\left[\binom{a-R}{k}_2\,\middle|\,C\right]
     =\frac{2^{-kb}}{P_C}\sum_{j=0}^{k}\binom{a-j}{k-j}_2 w_j ,
              \qquad 0\le k\le a .
~~~

For the proof write $`F(h)=\Pr(C\mid U+V=h)`$. The mask $`h`$ is uniform. Conditional on $`h`$, each site in its support contributes a fair choice of the two signs to the difference of the ordinary residues. Additive character orthogonality therefore gives $`F(h)=p^{-1}\sum_\xi\prod_{i:h_i=1}\cos(2\pi\xi x^i/p)`$. In the normalized binary Walsh transform of this function at mask $`T_0`$, each factor is $`(1+\cos(2\pi\xi x^i/p))/2`$ for a zero entry of $`T_0`$ and $`(1-\cos(2\pi\xi x^i/p))/2`$ for a one entry. Consequently $`\widehat F(T_0)=\Pr(T=T_0)`$, including $`\widehat F(0)=P_C`$.

For a $`k`$-space $`H\subseteq\mathbb F_2^a`$, the constraint $`H\subseteq\ker(h^{\mathsf T})`$ says that all columns of $`h`$ lie in $`H^\perp`$. Its indicator has Walsh coefficient $`2^{-kb}`$ at matrices with all columns in $`H`$, and zero elsewhere. Sum over $`H`$ and pair with $`F`$ by Parseval. A rank-$`j`$ Walsh matrix has its columns contained in exactly $`\binom{a-j}{k-j}_2`$ such spaces. This proves the formula. The subspace summation is also used in rank-metric MacWilliams identities. [Ravagnani, rank-metric duality](https://arxiv.org/abs/1410.1333)

The $`j=0`$ term gives precisely the unconditioned moment $`M_k^0=2^{-kb}\binom{a}{k}_2`$. For odd $`p`$ and $`x\ne0`$, every mask has positive Walsh mass, since each sine square lies strictly between zero and one at every $`\xi\ne0`$. Hence all moments with $`1\le k\le a`$ increase strictly on conditioning, and the size of the increase certifies growth:

~~~math
 Y\ge 1+\frac{2^{kb}}{\binom{a-1}{k-1}_2}(M_k-M_k^0).
~~~

Indeed $`\binom{a-j}{k-j}_2\le\binom{a-1}{k-1}_2`$ for $`j\ge1`$, and $`(1-P_C)/P_C\le Y-1`$. For a square $`a=b`$, the prefactor is at least $`(1/2;1/2)_\infty 2^{k^2+a-k}`$ by the product formula for the Gaussian binomial. Thus at $`k\sim\delta a`$, even an absolute positive lower bound on the excess in this **single** moment gives exponential growth in $`a^2`$. Strict positivity alone is weaker. The identity gives the excess at each prime, leaving its uniform size open.

Individual rank tails can move in the opposite direction. At $`p=13`$, the multiplier $`4`$ has order six and natural width four. Put its four powers $`1,4,3,-1`$ in a $`2\times2`$ matrix in column order. Reading masks as integers with bit $`i`$ assigned to exponent $`i`$, the ordered collisions have masks $`0,9,7,14`$ with multiplicities $`16,8,4,4`$. This follows by listing the sixteen endpoint residues in binary order,

~~~math
 0,1,4,5,3,4,7,8,12,0,3,4,2,3,6,7.
~~~

All three nonzero masks have full rank. Thus the probability of rank at most one drops from $`10/16`$ to $`16/32`$ under conditioning, even though both positive kernel moments increase.
