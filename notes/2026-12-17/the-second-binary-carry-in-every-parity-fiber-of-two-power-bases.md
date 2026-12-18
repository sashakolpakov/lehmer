# The second binary carry in every parity fiber of two power bases

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d\ge4`$, put $`O=\mathbb Z[\alpha]`$ and $`H=\ln M(\alpha)`$. Choose $`h\ge d`$ and take independent fair binary words on the two bases $`\alpha^i`$ and $`\alpha^{h+i}`$ for $`0\le i<d`$. Write $`Z`$ for their sum. If

~~~math
                            \frac{(h+d)H}{d}\le\frac1{1024},
~~~

then every value $`r`$ of $`Z\bmod 2O`$ has probability $`2^{-d}`$. Conditional on **each** such $`r`$, the law of $`Z\bmod 4O`$ has

~~~math
           \max_z\Pr(Z=z\bmod 4O\mid r)\le (3/4)^{d/192},
 \qquad   \sum_z\Pr(Z=z\bmod 4O\mid r)^2\le (3/4)^{d/96}.             \tag{1}
~~~

In particular at $`h=d`$, finding one parity fiber violating (1) using just the coefficient reduction of the minimal polynomial modulo four certifies $`H>1/2048`$. No condition on irreducibility or separability modulo two is imposed. A separate rational-rank argument bounds the Shannon entropy of the two unrestricted words in $`O`$. Here the second binary digit supplies a uniform min-entropy bound after the first digit has been revealed. [Two-base Shannon bound](a-surplus-over-the-two-basis-bounds-for-ordinary-binary-powers.md)

## Rank of a power matrix over the binary field

Let $`B`$ denote multiplication by $`\alpha^h`$ on $`O/2O`$ in the power basis and let $`A`$ denote multiplication by $`\alpha`$. For $`1\le k\le h+d`$, the nullity of multiplication by $`\alpha^k-1`$ on $`O/2O`$ is less than $`d/8`$. In fact this nullity times $`\ln2`$ is at most $`\ln|N_{\mathbb Q(\alpha)/\mathbb Q}(1-\alpha^k)|`$ by the Smith invariants. For any $`J\ge2`$, the latter is at most

~~~math
             \frac{d\ln J}{J-1}+\frac{J+1}{3}kH .
~~~

To obtain this estimate, take $`\prod_{j=1}^{J-1}(1-T^j)^{J-j}`$ at all conjugates of $`\alpha^k`$. Its absolute value on the unit circle is at most $`J^{J/2}`$ by the Vandermonde determinant on $`1,T,\ldots,T^{J-1}`$ and Hadamard's inequality. Its degree is $`J(J^2-1)/6`$. The maximum principle inside and outside the disk gives the upper norm estimate. Each nonzero integer norm $`|N(1-\alpha^{kj})|`$ is a multiple of $`|N(1-\alpha^k)|`$. Dividing by the total exponent $`J(J-1)/2`$ proves the bound. At $`J=128`$ the normalized nullity is at most $`7/127+43/(1024\ln2)<1/8`$. [Vandermonde norm estimate](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md#the-finite-inequality)

We claim $`\mathrm{rank}(B-P)>d/16`$ for every permutation matrix $`P`$. Write $`P e_i=e_{\pi(i)}`$ and $`k'=\mathrm{rank}(B-P)`$. In a class of positions with common displacement $`u=\pi(i)-i`$, each difference column is $`\alpha^{i+u}(\alpha^{h-u}-1)`$. The $`\alpha^{i+u}`$ are distinct basis vectors and the multiplication map has nullity below $`d/8`$. Thus every class has size at most $`k'+d/8`$.

For each $`1\le j<d`$ the commutator $`A^jP-PA^j`$ has rank at most $`2k'`$, since $`A^j`$ commutes with $`B`$. At the at least $`d-2j`$ indices with $`i+j,\pi(i)+j<d`$, its columns are $`e_{\pi(i)+j}-e_{\pi(i+j)}`$. The nonzero columns are edges in a graph of degree at most two, with parallel edges allowed. A path is independent over $`\mathbb F_2`$ and deleting one edge from any cycle gives an independent path. Hence at least half the nonzero columns are independent, so at most $`4k'`$ are nonzero. Every zero gives a same-displacement pair at distance $`j`$. If $`k'\le d/16`$, counting such pairs over $`j`$ gives contradictory bounds

~~~math
 \frac{(d-4k')(d-4k'-2)}4
     \ \le\ \sum_{j\ge1}(d-4k'-2j)_+
     \ \le\ \frac{d(k'+d/8-1)}2 .
~~~

Indeed the left side is at least $`9d^2/64-3d/8`$ and the right side at most $`3d^2/32-d/2`$. This proves the rank claim. By the two-minor lemma applied over $`\mathbb F_2`$, there are $`t>d/96`$ common rows $`R`$ and two disjoint sets of $`t`$ columns $`L_1,L_2`$ such that both $`B_{R,L_i}`$ are invertible: the lemma bounds the minimum rank distance to a monomial matrix by $`6t`$, and over $`\mathbb F_2`$ these are permutation matrices. [Commutator and two-minor arguments](../../research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md#a-quantitative-bound-for-two-bases)

## The quadratic form for the next digit

More generally let $`M`$ be any integral matrix with invertible reduction $`B`$ modulo two. Write $`Z=U+MV`$ in integer coordinates with $`U,V`$ independent uniform binary vectors. Given any first digit $`r`$, the vector $`V`$ remains uniform and $`U`$ is the binary representative of $`r+BV`$. Use the binary representative of $`r`$ to define the second digit $`W=(Z-r)/2\bmod2`$. For each binary row $`\ell`$, the Boolean function $`q_\ell(V)=\ell\cdot W`$ has polar matrix

~~~math
           K_\ell=B^{\mathsf T}\mathop{\mathrm{diag}}(\ell)B
                        +\mathop{\mathrm{diag}}(B^{\mathsf T}\ell).
~~~

In fact subtracting the two integer representatives from the representative of the bitwise sum introduces minus twice their coordinatewise product. In $`U=r+BV\bmod2`$ a fixed bit of $`r`$ can negate this difference, which gives the same value after division by two and reduction modulo two. In the linear lift $`MV`$ the difference is minus twice $`M`$ applied to the coordinatewise product of the input bits. Thus $`q_\ell(v+w)+q_\ell(v)+q_\ell(w)+q_\ell(0)=v^{\mathsf T}K_\ell w`$. In particular
$`|\mathbb E_V(-1)^{q_\ell(V)}|^2\le2^{-\mathrm{rank}K_\ell}`$: after squaring and changing variables to the difference $`w`$, the average over $`v`$ vanishes unless $`w\in\ker K_\ell`$.

For uniform $`\ell`$, fix its entries outside the common rows $`R`$. The $`L_1,L_2`$ submatrix of $`K_\ell`$ receives no diagonal contribution since the column sets are disjoint. Up to fixed invertible row and column operations it is $`C+\mathop{\mathrm{diag}}(\ell_R)`$, with $`C`$ fixed under this conditioning. For each vector $`v\in\mathbb F_2^t`$, membership in its kernel prescribes the bits of $`\ell_R`$ on the support of $`v`$, if membership is possible at all. Therefore

~~~math
       \mathbb E_\ell 2^{-\mathrm{rank}K_\ell}
       \ \le\ 2^{-t}\sum_{v\in\mathbb F_2^t}2^{-|\mathrm{supp}(v)|}
       \ =\ (3/4)^t .
~~~

Character orthogonality gives the left side as an upper bound on the conditional collision probability of $`W`$. Fourier inversion and Cauchy–Schwarz bound its maximum atom by $`(3/4)^{t/2}`$. This proves (1). In particular the obstruction can be tested from $`B`$ alone by checking rank distance or counting polar ranks. The absolute height bound requires a candidate that fails a test; a proof that every nontorsion unit does so remains open.
