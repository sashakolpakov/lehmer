# When two or three prime strides distinguish the same binary words

Let $`m=\lceil\log_2p\rceil`$, let $`r<s<t`$ be the first three primes above $`\sqrt m`$, and take $`w\in\mathbb F_p^\times`$ of order greater than $`\sqrt p`$. A binary word is a polynomial with coefficients in $`\{0,1\}`$. Its width is the number of available coefficient positions starting at zero. At a set of strides $`J`$ we read one and the same word $`U`$ as the tuple $`(U(w^q))_{q\in J}`$.

On a density-one set of primes, simultaneously for every such $`w`$, the following hold.

- At the pair $`r,s`$ all words through width $`2(r+s)`$ are distinguished. The next site produces a collision at some eligible center on primes of density $`1/2`$. At this first possible width a collision occurs exactly when $`w^{rs}`$ satisfies $`T^2+T-1=0`$ or $`T^2-T-1=0`$. The colliding words differ on exactly nine sites.
- At the triple $`r,s,t`$ the width-$`m`$ tuples have at least $`c p/(m^{3/2}(\ln m)^2)`$ distinct values for an absolute $`c>0`$. Every binary prefix of width at most $`\log_3p-O(\ln m)`$ is read injectively. Any two distinct width-$`m`$ words with the same tuple differ in at least $`(0.22709219\ldots-o(1))m`$ positions.

The joint bound concerns the ordinary prime-field subset sums with a common choice of digits. The existing three-stride estimate bounds the largest individual support, and the Lehmer question is whether the largest individual support at the pair is always at least a fixed positive power of $`p`$ on density-one primes. [Earlier individual bounds and two-stride equivalence](../2026-12-09/two-and-three-prescribed-prime-powers-at-the-square-root-of-the-word-length.md)

## The degree cost of a simultaneous signed relation

Use a nonzero difference $`V`$ of two binary words of width at most $`m`$. Remove its initial zero coefficients and normalize its leading sign. The resulting monic signed polynomial has unit constant coefficient. At nonzero readings the removed monomial has no effect. For a family of distinct primes $`q>(\ln m)^5`$, put $`D=\prod q`$, $`b_q=D/q`$. If a nontorsion complex number $`\theta`$ satisfies $`V(\theta^q)=0`$ for all these primes, then
```math
             \deg V\ge d\sum_q b_q,\qquad
             d=[\mathbb Q(\theta^D):\mathbb Q]\ge2.                    \tag{1}
```
This holds for all sufficiently large $`m`$. Write $`\beta_q=\theta^q`$, $`\gamma=\theta^D`$ and $`K=\mathbb Q(\gamma)`$. These numbers are algebraic units. The minimal polynomial of each $`\beta_q`$ divides $`V`$, so its degree is less than $`m`$ and its logarithmic Mahler measure $`H(\beta_q)`$ is at most $`(\ln m)/2`$ by the coefficient norm bound. A nontorsion rational unit does not exist, whence $`d\ge2`$.

In the unit group of $`K`$ modulo roots of unity, no selected $`q`$ divides the class of $`\gamma`$. Indeed let $`e_q=[\mathbb Q(\beta_q):K]`$ and let $`u_q`$ be the relative norm of $`\beta_q`$. Then $`u_q^{b_q}=\gamma^{e_q}`$. If $`[\gamma]`$ were divisible by $`q`$, coprimality of $`b_q`$ and $`q`$ would give $`[u_q]=q[\lambda]`$ for a nontorsion unit $`\lambda\in K`$. For the absolute logarithmic Weil height $`h`$ we have $`h(u_q)=e_q h(\beta_q)`$. Hence
```math
 H(\lambda)\le d h(u_q)/q=H(\beta_q)/q\le(\ln m)/(2q).
```
Dobrowolski's theorem and bounded-degree finiteness give $`H(\lambda)\gg(\ln(2m))^{-3}`$ through degree $`m`$, a contradiction. Now $`b_q[u_q]=e_q[\gamma]`$. Reduction of this equality modulo each prime divisor of $`b_q`$ gives $`b_q\mid e_q`$, since $`b_q`$ is squarefree. The binomial of degree $`b_q`$ gives the reverse inequality. Thus the minimal polynomial of $`\beta_q`$ is $`P_\gamma(T^{b_q})`$, where $`P_\gamma`$ is the monic minimal polynomial of $`\gamma`$. Their distinct degrees make these factors pairwise coprime, proving (1). [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

## Transferring all the roots of a single word difference

Fix a dyad $`X=2^{m-1}<p\le2X`$ and first consider just the three prescribed strides. For each trimmed and normalized nonconstant $`V`$, let $`S`$ be the product of the distinct monic irreducible factors of $`\prod_{q=r,s,t}V(T^q)`$. The discriminant of $`S`$ is a nonzero integer. Its degree $`N`$ is $`O(m^{3/2})`$, and $`\ln M(S)\le(3/2)\ln m`$ by multiplicativity and $`M(V(T^q))=M(V)`$. Hadamard's determinant bound for the Vandermonde matrix gives
```math
        \ln|\mathop{\mathrm{disc}} S|\le N\ln N+2(N-1)\ln M(S).
```
Consequently at most $`O(\sqrt m\ln m)`$ primes in the dyad divide this discriminant. A constant $`V`$ has no roots. At any other prime choose one place of the splitting field above $`p`$. Distinct roots of $`S`$ there have distinct reductions. If $`V(w^q)=0`$ at several strides, the same lifted root $`\theta`$ works at each. A root of unity among the roots has order at most $`2N^2`$ by the elementary inequality $`\varphi(a)^2\ge a/2`$. Its reduction cannot have order exceeding $`\sqrt p`$ for sufficiently large $`p`$. Thus (1) applies.

For the pair, $`b_r=s`$, $`b_s=r`$. All signed differences through width $`2(r+s)+1`$ together discard at most $`3^{2(r+s)+1}O(\sqrt m\ln m)=X^{o(1)}`$ dyadic primes. A collision at that last width requires $`d=2`$ and, before normalization, precisely $`V=\pm P_\gamma(T^s)P_\gamma(T^r)`$. No exponent overlaps in this product, since $`r,s>2`$. As $`P_\gamma`$ has unit constant term, the signed coefficients of the product force $`P_\gamma`$ itself to be signed. Of the monic quadratic unit polynomials with signed coefficients, only $`T^2\pm T-1`$ are irreducible and nontorsion. Conversely, given either polynomial $`P`$ vanishing at $`w^{rs}`$, the displayed product gives a signed difference of weight nine. The positive dyadic fraction with a compatible high-order $`w`$ follows from the existing single-unit construction applied to the golden ratio and $`D=rs`$. [High-order reductions and roots of a fixed unit](binary-subset-sums-at-all-strides-of-one-fast-multiplier.md#a-construction-giving-the-complete-list-of-growth-rates)

For the triple, (1) is impossible at width $`m`$, since even $`rs>m`$. Draw two independent fair binary words. For each prime let $`E_p`$ be the probability that their difference is nonzero and that the prime divides its discriminant defined above. The per-difference estimate gives $`\sum_{X<p\le2X}E_p=O(\sqrt m\ln m)`$. Except at $`O(X/(m\ln m))`$ primes we have $`E_p\le m^{3/2}(\ln m)^2/X`$. At every eligible center the probability of a joint collision is at most $`2^{-m}+E_p`$. Cauchy–Schwarz gives the stated support bound.

There are at most $`3^L`$ differences through width $`L`$. Taking $`L=\lfloor\log_3 X-4\ln m\rfloor`$ leaves $`o(X/m)`$ exceptional primes. At width $`m`$, the number of differences of weight at most $`um`$ is at most $`(m+1)2^{m(H_2(u)+u)}`$ for $`0<u<1/2`$, where $`H_2`$ denotes binary entropy in bits. Let $`\rho`$ be the unique solution in this interval to $`H_2(\rho)+\rho=1`$. With $`u=\rho-m^{-1/2}`$ the count is $`O(Xe^{-c_1\sqrt m})`$ for an absolute $`c_1>0`$. The per-difference prime bound proves the asserted minimum distance. All the exclusions hold uniformly over centers.

The same argument allows the strides to depend on the center. Form $`S`$ using all integer strides up to $`2m`$ before choosing the family. Then $`N=O(m^3)`$, $`\ln M(S)=O(m\ln m)`$, and the cost per difference is $`O(m^3\ln m)`$ dyadic primes. For every subset of primes $`(\ln m)^5<q\le2m`$ satisfying $`2\sum_q D/q\ge m`$, the joint support is at least $`c p/(m^4(\ln m)^2)`$ on density-one primes. Both the prefix and Hamming conclusions continue to hold after adjusting the constant in the prefix length.

## The densities and fiber sizes at the first two possible collisions

For the prescribed pair put $`h=r+s`$. The first width at which some center of order greater than $`\sqrt p`$ has a collision is $`2h+1`$ on primes of density $`1/2`$, and $`3h+1`$ on primes of density $`13/27`$. On the remaining proportion $`1/54`$ all centers are injective through width $`3h+1`$. These are also limiting proportions in dyadic prime intervals.

The preceding discriminant sieve applies to every word through width $`3h+1`$ after discarding $`X^{o(1)}`$ primes in the dyad. Also, $`rs`$ is coprime to $`p-1`$ off density zero by Brun–Titchmarsh, since the prescribed $`r,s\asymp\sqrt m`$ both tend to infinity. All scalar reductions of the finitely many nontorsion units below have order greater than $`\sqrt p`$ off density zero. Each such reading is therefore the $`rs`$th power of a unique eligible center. [Fixed-unit order estimate](../../solved-conjectures/research/lehmer-mahler-measure/when-small-strongly-connected-affine-graphs-lift-to-characteristic-zero.md#the-exact-limit-at-fixed-reductions-and-over-high-order-marks)

The two quadratics $`T^2\pm T-1`$ have four distinct roots modulo each sufficiently large prime split in $`\mathbb Q(\sqrt5)`$ and none at inert primes. On the split primes the four corresponding centers are exactly the ones that collide at width $`L=2h+1`$. At each such center the only nonzero signed differences are the two signs of $`P(T^r)P(T^s)`$ for its one quadratic $`P`$. The nine occupied bits must change between the positive and negative supports of that difference. The $`L-9`$ other bits agree arbitrarily. The resulting pairs are disjoint. Thus exactly $`2^{L-9}`$ fibers have size two, and the joint support has size $`2^L-2^{L-9}`$.

At widths at most $`3h`$, (1) forces $`\deg\gamma=2`$ for any collision. The factor $`P_\gamma(T^r)`$ divides the signed word $`V`$. Grouping its coefficients by their residues modulo $`r`$ gives at least one nonzero signed polynomial divisible by $`P_\gamma`$ (divide the residue polynomials by $`P_\gamma`$ and use uniqueness of the full remainder). Every root of a monic signed polynomial has modulus strictly below two by leading-term dominance. The only nontorsion quadratic units with every conjugate in this disk have polynomial $`T^2\pm T-1`$. Indeed for norm $`+1`$ an integral trace of magnitude at most two gives torsion and larger magnitude gives a conjugate above two in modulus. For norm $`-1`$ the disk condition forces the trace to be $`-1,0`$ or $`1`$, and zero gives rational roots. Hence at an inert prime the next possible collision width is $`3h+1`$.

At that width on inert primes, equality in (1) forces $`\deg\gamma=3`$ and $`V=\pm P_\gamma(T^r)P_\gamma(T^s)`$. Since $`r,s>3`$ all exponents $`ir+js`$, $`0\le i,j\le3`$, are distinct. The unit constant term then forces every coefficient of the cubic to be signed. Conversely each root of any such irreducible cubic gives the collision by this very product. Among $`T^3+aT^2+bT+c`$ with $`a,b\in\{-1,0,1\}`$ and $`c\in\{-1,1\}`$, testing the only possible rational roots $`1,-1`$ leaves twelve irreducibles. They form three disjoint quartets under replacing a root by its negative or its inverse. Representatives and polynomial discriminants are
```math
  T^3-T-1\quad (-23),\qquad
  T^3-T^2-1\quad (-31),\qquad
  T^3-T^2-T-1\quad (-44).
```
The transformations send the coefficient triple $`(a,b,c)`$ to $`(-a,b,-c)`$ and $`(bc,ac,c)`$, so the quartet members have the same root-existence event at a prime.

All three cubics have splitting group $`S_3`$. Their splitting fields and $`\mathbb Q(\sqrt5)`$ are jointly linearly disjoint. Indeed the quadratic characters have independent squareclasses $`-23,-31,-11,5`$. Inductively every quadratic subfield of the preceding product comes from its sign characters and the initial quadratic field. Every nontrivial normal subextension of the next $`S_3`$-field contains its quadratic subfield, so its intersection with that product is trivial. In $`S_3`$ exactly two of the six permutations fix no letter. Chebotarev therefore gives proportion $`(1/2)(1-3^{-3})=13/27`$ for the inert primes hitting at least one cubic and $`(1/2)3^{-3}=1/54`$ for those missing all three. [Chebotarev fixed-point count for polynomial roots](../../solved-conjectures/research/lehmer-mahler-measure/the-density-of-very-bad-primes-at-fixed-parameters.md)
