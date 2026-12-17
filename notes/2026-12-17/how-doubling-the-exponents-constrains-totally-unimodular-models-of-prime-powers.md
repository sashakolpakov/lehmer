# How doubling the exponents constrains totally unimodular models of prime powers

Let $`p`$ be an odd prime, $`x\in\mathbb F_p^\times`$ of order at least $`n`$, and let $`Y_n`$ count the binary subset sums of $`1,x,\ldots,x^{n-1}`$. Suppose integer columns $`v_0,\ldots,v_{n-1}`$ of a totally unimodular matrix have precisely the same equalities between binary subset sums. Write $`r`$ for their rational rank. A fully independent list gives $`Y_n=2^n`$. Otherwise let $`P`$ be the monic signed relation of the first dependent prefix. It has degree $`r`$, constant coefficient $`\pm1`$, and $`P(x)=0\bmod p`$.

**Theorem.** If $`P`$ is squarefree modulo two, then $`Y_n\ge e^{n/5}`$. The same lower bound holds if $`P`$ is irreducible over the rationals, with arbitrary reduction modulo two. Neither assertion requires cyclic rotation of the $`n`$ sites to preserve their dependencies.

More generally write $`\bar P=\prod_f f^{e_f}`$ over $`\mathbb F_2`$, with distinct monic irreducibles $`f`$. Put $`s=\sum_f\deg f`$, $`h=2^{\lceil\log_2\max_f e_f\rceil}`$, and $`K=\lceil4hs/r\rceil`$. Then

~~~math
         \frac{\ln Y_n}{n}\ \ge\ \min\left\{\frac15,\frac{\ln(K+1)}{K}\right\}.       \tag{1}
~~~

In particular, any fixed bound on the ratio of maximum to degree-weighted mean multiplicity gives a uniform positive exponent. If $`\bar P`$ is a power of one irreducible polynomial, $`K\le8`$ and (1) gives $`1/5`$, even for unbounded powers and arbitrarily reducible $`P`$ over $`\mathbb Q`$. A hypothetical family of exact models with $`\ln Y_n=o(n)`$ must have $`(\max e_f)s/r\to\infty`$.

## Comparing the signs before and after doubling

In the integral basis of the first $`r`$ columns, the full list agrees with $`1,T,\ldots,T^{n-1}`$ in $`R=\mathbb Q[T]/(P)`$. Indeed, by total unimodularity every circuit is signed. The first dependent prefix has just one circuit, and both of its endpoints belong to that circuit by translation of binary equalities. Its monic relation has constant term $`\pm1`$. Every shift fitting the word is another relation by exactness at $`x`$, so the first independent columns already span every column. Write $`S`$ for multiplication by $`T`$ in this model. It is invertible, and every consecutive block of $`r`$ sites is a basis. Reducing these integral coordinates modulo two gives the same column matroid, since every basis determinant has magnitude one. [Window bases and exact rational model](when-a-shift-of-ordinary-powers-preserves-graph-edges-or-matroid-circuits.md#cyclic-rotation-of-the-underlying-matroid)

We first prove a rational assertion. Suppose $`n-1\ge4r`$ and $`\bar P`$ is squarefree. The square map on $`\mathbb F_2[T]/(\bar P)`$ is a linear automorphism, since that algebra is a product of finite fields. Consequently the two lists indexed by $`0\le i\le2r`$, with columns $`v_i`$ and $`v_{2i}`$, have identical binary matroids. Both are regular and span the whole rational space. There are an invertible rational map $`U`$ and signs $`\epsilon_i`$ with

~~~math
                           U v_i=\epsilon_i v_{2i},\qquad 0\le i\le2r .       \tag{2}
~~~

For this sign lifting, put the two totally unimodular lists in the coordinates of corresponding column bases. The coordinate matrices remain totally unimodular, and their entry supports agree by the binary fundamental circuits. On every chordless cycle of the bipartite row–column support graph the square submatrix has two determinant terms. These terms cancel in each matrix, since each has magnitude one and the full determinant cannot have magnitude two. Thus the product of the entry-sign ratios around each cycle is one, first for chordless cycles and then by splitting along chords. The ratios are products of a row sign and a column sign, which proves (2).

The map $`D=(S^2U)^{-1}US`$ has $`Dv_i=\eta_i v_i`$ for $`0\le i<2r`$, where $`\eta_i=\epsilon_{i+1}/\epsilon_i`$. Put $`E=\{j:[T^j]P\ne0\}`$ and $`a=\gcd(E)`$, so $`0,r\in E`$. For each $`0\le i<r`$ the columns on $`i+E`$ form one circuit, since they are an invertible translate of the first circuit. Applying $`D`$ to its unique relation forces the same $`\eta`$ throughout $`i+E`$. In particular $`\eta_i=\eta_{i+r}`$, and $`\eta_i=\eta_{i+j\bmod r}`$ for every $`j\in E`$. Thus the sign on the basis sites depends only on their residue $`b\bmod a`$.

Write $`V_b`$ for the span of the basis columns in that residue. The spaces form a direct sum and $`SV_b=V_{b+1\bmod a}`$, by the defining relation supported on multiples of $`a`$. On $`V_b`$, (2) gives $`US=\eta_b S^2U`$. Iterating around the residues gives on the whole space

~~~math
                  U S^a=\eta S^{2a}U,\qquad \eta=\prod_{b\bmod a}\eta_b\in\{1,-1\}.     \tag{3}
~~~

The multiset of eigenvalues of $`S^a`$ is invariant under $`z\mapsto\eta z^2`$. Every nonzero element of a finite set closed under this map is a root of unity, by comparing two iterates. It follows that every root of $`P`$ is a root of unity. This rational assertion also applies to any consecutive power list in a cyclic algebra with a totally unimodular realization of its rational dependencies. Exactness at a prime was needed to construct that algebra from the original binary equalities.

## Repeated factors in characteristic two

In $`\mathbb F_2[T]/(\bar P)`$ the minimal polynomial of $`T^h`$ is exactly $`\prod_f f`$. Indeed, in the factor with modulus $`f^{e_f}`$ one has $`f(T^h)=f(T)^h=0`$, while in its residue field $`T^h`$ is a Frobenius conjugate of the class of $`T`$ and still has minimal polynomial $`f`$.

Suppose $`n-1\ge4hs`$. On the sublist at exponents $`0,h,\ldots,4hs`$, total unimodularity transfers the full rank $`s`$ and the independence of the initial $`s`$ columns from characteristic two to the rationals. The unique monic relation $`Q`$ on the first $`s+1`$ of those columns therefore reduces to $`\prod_f f`$. Integrally $`Q(T^h)=0`$ in $`R`$. This strided cyclic algebra has rank $`s`$, a squarefree binary recurrence and $`4s+1`$ observed columns. The rational assertion gives only roots of unity for $`Q`$, hence for $`P`$. Moreover $`Q`$ is squarefree over the rationals because it is squarefree modulo two. The polynomial $`Q(T^h)`$ also has simple nonzero roots in characteristic zero, so its divisor $`P`$ divides $`T^N-1`$ for some integer $`N`$. We have proved that a nontorsion root of the full recurrence forces

~~~math
                                  n-1<4hs.                                  \tag{4}
~~~

If $`P`$ is irreducible and nontorsion, one has the stronger $`n-1<4r`$ with no assumption on its reduction. Indeed, assume $`n-1\ge4r`$. Whenever the irreducible polynomial at hand has two opposite complex roots, it equals its monic reflection under $`T\mapsto -T`$, by irreducibility. Its nonzero constant term forces even degree and all its exponents are even. Passing to the even sublist replaces $`P(T)`$ by the irreducible polynomial of $`T^2`$ of degree $`r/2`$, while preserving the required ratio of observed width to rank. Repeat finitely often until no pair of opposite roots remains. At that stage the first rank-many even powers are independent over $`\mathbb Q`$: squaring has kept all the distinct conjugates distinct. They stay independent modulo two by total unimodularity. The square map on the binary cyclic algebra therefore has full rank, which makes its defining polynomial squarefree. Formula (3) now forces roots of unity, contrary to the nontorsion hypothesis. This yields $`4r`$ for totally imaginary as well as real irreducible models. The earlier cubic argument gives $`9r/2`$ in general and $`3r`$ when there is a real conjugate. [The cubic rank-drop argument](../2026-12-11/cubing-bounds-the-length-of-a-totally-unimodular-model-of-irreducible-powers.md)

## Multiplicity at every odd prime

There is also a test using any odd prime $`q`$. Factor $`P\bmod q`$ into powers $`f^{e_f}`$. Let $`s_q=\sum_f\deg f`$, $`M_q=\max_f e_f`$ and $`h_q=q^{\lceil\log_q M_q\rceil}`$. If $`P`$ has a nontorsion root, then

~~~math
                             n-1\lt q h_q s_q.                                  \tag{5}
~~~

Indeed at width reaching the right side, the minimal polynomial on the $`h_q`$th-power sublist reduces to the squarefree radical modulo $`q`$, by the same calculation in each primary factor. It is monic and signed, of degree $`s_q`$, by total unimodularity. Denote it by $`Q`$. Over $`\mathbb F_q`$ the $`q`$th-power map is an automorphism of the resulting squarefree algebra. The monic recurrence through the first $`s_q+1`$ columns of the further $`q`$th-power sublist therefore agrees with $`Q`$ modulo $`q`$. Its coefficients are also in $`\{-1,0,1\}`$, which are distinct modulo this odd prime. Thus the recurrences agree integrally and $`Q`$ divides $`Q(T^q)`$. Every one of its nonzero roots is a root of unity, forcing the same for $`P`$ as before. The comparison at the last stride is the odd-prime cubing argument.

Consequently (1) holds with $`K=\lceil qh_qs_q/r\rceil`$ for each odd $`q`$, or with the least of the available values of $`K`$. In a family of eligible exact models with $`g=(\ln Y_n)/n\to0`$, for every fixed prime $`q`$ the maximum-to-mean ratio satisfies

~~~math
          \frac{M_q s_q}{r} \ge
          (1-o(1))\frac{\ln(1/g)}{c_q q g},
          \qquad c_2=4,\qquad c_q=q\quad(q\text{ odd}).                 \tag{6}
~~~

Here the subscript-two quantities are the binary ones above. Indeed the lower bound with $`K`$ forces $`K\to\infty`$ and then $`K\ge1/g`$ and $`gK\ge\ln(1/g)`$. Meanwhile $`K\le c_q qM_qs_q/r+1`$. Thus concentration of multiplicities at just one prime cannot explain a slow exact model.

## Returning to ordinary counts at the prime

When every root of $`P`$ is a root of unity, some cyclotomic factor $`\Phi_q`$ satisfies $`\Phi_q(x)=0\bmod p`$. As $`\Phi_q\mid T^q-1`$, one has $`q\ge\mathop{\mathrm{ord}}_p(x)\ge n`$. Every binary equality at $`x`$ holds in the full rational model by exactness, so its polynomial is divisible by $`P`$ and vanishes at a primitive complex $`q`$th root. Every equality at that root also reduces to equality at $`x`$ because $`\Phi_q(x)=0`$. The first $`n`$ complex powers are distinct roots of unity. Their binary sums have Shannon entropy at least $`n/5`$ and hence at least $`e^{n/5}`$ distinct values. This handles the full eligible order range, even when the order is close to $`n`$. [Entropy of distinct complex roots of unity](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md)

In the other case (4) implies $`n\le Kr`$. Partition the list into $`K`$ consecutive intervals of lengths differing by at most one, allowing empty intervals. Each interval has size at most $`r`$ and is independent. From an independent $`i`$-set, at least $`n-Ki`$ columns can extend it, as its span contains at most $`i`$ members of each interval. Hence there are at least $`K^j\binom{n/K}{j}`$ independent $`j`$-sets through $`j=\lceil n/K\rceil`$. Their sum is at least $`(1+K)^{n/K}`$, by the binomial identity for integer $`n/K`$ and the negative next Taylor remainder at $`K`$ otherwise. The number of independent sets is at most the number of distinct binary sums in the rational model. This follows by projecting off a nonzero last column and applying the independent-set deletion–contraction recurrence. Exactness transfers the bound to $`Y_n`$, proving (1). For irreducible or squarefree-binary nontorsion models take $`K=4`$ directly, giving the stronger $`5^{n/4}`$ in that branch. [Independent-set count for rational columns](when-a-shift-of-ordinary-powers-preserves-graph-edges-or-matroid-circuits.md#cyclic-rotation-of-the-underlying-matroid)
