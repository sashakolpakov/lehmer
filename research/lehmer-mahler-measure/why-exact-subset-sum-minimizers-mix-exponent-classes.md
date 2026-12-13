# Why exact subset-sum minimizers mix exponent classes

Let $`S_n(z)`$ be the set of subset sums of $`1,z,\ldots,z^{n-1}`$, with $`S_0(z)=\{0\}`$. Write $`b_n`$ for the minimum of $`|S_n(z)|`$ over nontorsion algebraic units. For every $`n\ge3`$, a unit attaining $`b_n`$ has a signed relation that mixes exponent classes modulo $`m`$, for **each** $`m\ge2`$. When $`m`$ is proportional to $`n`$, counting the classes independently overestimates the support by an exponential factor. The same minimum describes geometric subset sums at admissible prime-field multipliers. [The finite-width minimum](the-smallest-geometric-subset-sum-in-a-prime-cycle.md#transferring-all-equalities-at-one-multiplier)

## Counting a relation across a boundary

Put $`A_j=|S_j(\alpha)|`$ for a nonzero algebraic number $`\alpha`$. Suppose a polynomial $`F`$ of degree $`\ell`$ vanishes at $`\alpha`$, has $`t`$ nonzero coefficients, all $`\pm1`$, and has nonzero constant term $`f_0`$. For $`u\ge1`$ and $`v\ge\ell`$,

```math
 A_{u+v}\le(1-2^{-t})A_u A_v .
```

Use the two binary words given by the positive and negative parts of $`T^{u-1}F`$. Fix their digits only at its $`t`$ nonzero positions, and allow every other digit to vary identically in both words. In the first block of length $`u`$, the free digits give at least $`A_u/2`$ values, since fixing its last bit costs a factor of at most two. In the next block of length $`v`$, the free digits give at least $`A_v/2^{t-1}`$ values by the same reasoning. These choices give distinct edges within fibers of $`(s,w)\mapsto s+\alpha^u w`$. Every edge has the same nonzero displacement $`(f_0\alpha^{u-1},-f_0/\alpha)`$. Translation by it has infinite order, so the finite graph of edges is a union of paths. A fiber of size $`j`$ contains at most $`j-1`$ edges. Summing proves the inequality.

## Every modulus for an exact minimizer

Fix $`|S_n(\beta)|=b_n`$ and $`2\le m\le n`$. Let $`k_i`$ count the exponents congruent to $`i\bmod m`$ among $`0,\ldots,n-1`$. With $`\alpha=\beta^m`$, put

```math
 B_m=\prod_{i=0}^{m-1}|S_{k_i}(\alpha)|.
```

This is the number of tuples of column values before summing them with weights $`\beta^i`$. If one column has a collision, it supplies a signed relation for $`\alpha`$. After removing initial zeros, its degree is at most $`\lceil n/m\rceil-1\le\lfloor n/m\rfloor`$, and its number $`t`$ of nonzero coefficients is at most $`\lceil n/m\rceil`$. At $`\alpha`$, concatenate **consecutive** blocks of lengths $`k_0,\ldots,k_{m-1}`$. Every block is long enough to apply the preceding inequality. Since $`\alpha`$ is itself a nontorsion unit,

```math
 b_n\le |S_n(\alpha)|\le (1-2^{-t})^{m-1}B_m .
```

If every column is collision-free, $`B_m=2^n`$. The golden ratio gives at most seven values on each block of three positions because $`1+\varphi=\varphi^2`$. In both cases we therefore have

```math
 \log(B_m/b_n)\ge
 \min\!\left\{\lfloor n/3\rfloor\log(8/7),
                    (m-1)2^{-\lceil n/m\rceil}\right\}>0 .
```

For each fixed $`0<\eta\le1`$ this is $`\gg_\eta n`$ simultaneously for $`\eta n\le m\le n`$ and large $`n`$. Strict inequality $`B_m>b_n`$ means two different tuples give the same sum. Subtract their binary representatives to obtain a signed relation $`\sum_i\beta^i F_i(\beta^m)=0`$ with at least two nonzero column values $`F_i(\beta^m)`$. For $`m>n`$ each occupied column is a singleton, and any binary collision has this property.

In particular $`[\mathbb Q(\beta):\mathbb Q(\beta^m)]<m`$ for every $`m\ge2`$. Degree $`m`$ would make $`1,\beta,\ldots,\beta^{m-1}`$ independent over $`\mathbb Q(\beta^m)`$. Thus no exact minimizer has minimal polynomial of the form $`P(T^m)`$ with $`m\ge2`$.

## Cyclotomic twists

Let $`q\ge3`$ be prime, $`\zeta`$ a primitive $`q`$th root of unity, and $`\gamma`$ a nontorsion unit. Suppose $`\Phi_q`$ is irreducible over $`K=\mathbb Q(\gamma)`$. Then $`\beta=\zeta\gamma`$ cannot attain $`b_n`$ for $`n\ge3`$.

Put $`A_i=\gamma^i S_{k_i}(\gamma^q)`$ for the $`q`$ exponent classes, allowing empty classes of length zero. The twisted sum is $`\sum_i\zeta^i a_i`$, with $`a_i\in A_i`$. Two tuples give the same value exactly when all their coordinate differences equal one common $`h\in K`$, since $`\Phi_q=1+\cdots+T^{q-1}`$. If every collision has $`h=0`$, the twisted support has the full column product and the preceding result excludes it. Otherwise some nonzero $`h`$ belongs to every difference set $`A_i-A_i`$.

The difference $`a_0-a_1`$ is fixed within each twisted fiber. Choose one pair for each value of that difference, then vary all remaining coordinates independently. All the resulting twisted sums are distinct. Each $`A_i`$ is centrally symmetric, so $`|A_0-A_1|=|A_0+A_1|`$. Hence

```math
 |S_n(\beta)|\ge |A_0+A_1|\prod_{i=2}^{q-1}|A_i|
                       > |S_n(\gamma)|.
```

The strict step follows because $`h`$ occurs as a difference in both $`A_0+A_1`$ and $`A_2`$. Taking opposite differences gives two distinct tuples with the same ordinary sum.

This excludes every twist $`\zeta_s\gamma`$ of order $`s>2`$ when $`[\mathbb Q(\gamma,\zeta_s):\mathbb Q(\gamma)]=\varphi(s)`$. If $`q^2\mid s`$ for a prime $`q`$, adjoining the twist to $`K(\zeta_{s/q})`$ has degree $`q`$, while its $`q`$th power already lies there. This forces full relative degree $`q`$ over the field of its $`q`$th power, which was excluded above. For squarefree $`s>2`$, write $`\zeta_s=\zeta_q\xi`$ with $`q`$ an odd prime factor and $`\xi`$ of order $`s/q`$. The degree hypothesis makes $`\Phi_q`$ irreducible over $`K(\xi)`$ and hence over $`\mathbb Q(\xi\gamma)`$. Apply the prime case. The order-two twist preserves the support size since complementing the odd-position bits translates $`S_n(-\gamma)`$ onto $`S_n(\gamma)`$.

In particular every exact minimizer satisfies $`\mathbb Q(\beta)=\mathbb Q(\beta^2)=\mathbb Q(\beta^3)`$. The quadratic case follows from exclusion of full degree. For the cubic case the only other degree to exclude is two. If $`[\mathbb Q(\beta):L]=2`$ with $`L=\mathbb Q(\beta^3)`$, the relative norm $`z`$ of $`\beta`$ satisfies $`z^3=(\beta^3)^2`$. Thus $`\gamma=\beta^3/z\in L`$ has $`\gamma^3=\beta^3`$, so $`L=\mathbb Q(\gamma)`$ and $`\beta/\gamma`$ is a primitive cube root of unity of degree two over $`L`$. This is the excluded prime twist.

## The fields generated by powers

Let $`K=\mathbb Q(\beta)`$ for an exact minimizer at width $`n\ge3`$. If two conjugates of $`\beta`$ have ratio a root of unity of order $`s`$, then $`\mu_s\subset K`$. For each $`m\ge1`$ put $`E=\mathbb Q(\beta^m)`$ and let $`t`$ be the least common multiple of the orders of $`\beta'/\beta`$ over all $`E`$-conjugates $`\beta'`$. Then
```math
 K=E(\mu_t),\qquad
 \mathrm{Gal}(K/E)\hookrightarrow(\mathbb Z/t\mathbb Z)^\times.
```
The trivial extension is allowed. In particular, if $`K`$ has a real embedding, then $`\mathbb Q(\beta^m)=K`$ for **every** $`m\ge1`$.

To prove the first assertion, transport one of the two conjugates to $`\beta`$ and let $`g\beta=\zeta\beta`$ with $`\zeta`$ of order $`s>1`$. In the normal closure, automorphisms fixing $`\beta^s`$ permute $`\zeta^j\beta`$ by affine maps on $`\mathbb Z/s\mathbb Z`$. Write $`g:j\mapsto 1+aj`$. An automorphism $`h`$ fixing $`\beta`$ acts by $`h:j\mapsto uj`$. Their commutator is translation by $`1-u`$. If this is nonzero, all the points $`\beta\mu_v`$ are conjugates for some $`v>1`$. Conjugating this assertion shows the entire root set of the minimal polynomial is a union of full $`\mu_v`$-orbits. Each orbit contributes a factor $`T^v-c`$, so the minimal polynomial is a polynomial in $`T^v`$, already excluded. Thus every automorphism fixing $`\beta`$ fixes $`\zeta`$, proving $`\mu_s\subset K`$.

Now all the $`E`$-conjugates lie in $`K`$ since they belong to $`\beta\mu_t`$ and $`\mu_t\subset K`$. Hence $`K/E`$ is Galois. An automorphism in the kernel of its action on $`\mu_t`$ acts on $`\beta\mu_t`$ by translation, which again must be trivial. This proves the displayed claims. A real embedding allows only $`\pm1`$ in $`\mu(K)`$, and a quotient $`-1`$ itself gives full two-point orbits, also excluded.

For a prime $`\ell`$ with $`E=\mathbb Q(\beta^\ell)\ne K`$, put $`r=[K:E]`$. Here $`K=E(\zeta_\ell)`$ and $`1<r<\ell-1`$. Moreover there is a unit $`\eta`$ generating $`E`$ such that $`\eta^\ell=\beta^\ell`$ and
```math
 \log M(\eta)=\frac{\log M(\beta)}{r}.
```
Indeed choose $`g\ne1`$ in the relative Galois group. It acts on $`\mu_\ell`$ by a multiplier $`a\ne1`$. As $`a-1`$ is invertible modulo $`\ell`$, one twist $`\eta=\zeta_\ell^j\beta`$ is fixed by $`g`$. For any other group element $`h`$, the quotient $`h\eta/\eta\in\mu_\ell`$ is fixed by $`g`$ by commutativity and hence equals one. Thus $`\eta\in E`$ and $`\mathbb Q(\eta)=E`$ follows by taking the $`\ell`$th power. Twisting preserves absolute logarithmic height, so the degree change gives the displayed measure. Full degree $`r=\ell-1`$ would make $`\Phi_\ell`$ irreducible over $`E`$ and contradict the prime-twist result above.

## How often a minimizer can descend to a smaller measure

Write $`g_n=n^{-1}\log b_n`$ and $`h(\eta)=\lim_N N^{-1}\log|S_N(\eta)|`$. Fix $`0<\epsilon<1`$. Among $`1\le j\le J`$, at most $`O_\epsilon((\log(2+J))^2)`$ intervals $`[2^j,2^{j+1})`$ contain any width $`n`$ for which there is a nontorsion unit satisfying
```math
 [\mathbb Q(\eta):\mathbb Q]\le n g_n/\log 2,\qquad
 h(\eta)\le(1-\epsilon)g_n.                              \tag{1}
```
In particular, outside these intervals every exact minimizer is within relative error $`\epsilon`$ of the minimum entropy rate attainable up to its degree, in the sense that this infimum lies between $`(1-\epsilon)g_n`$ and $`g_n`$. Its degree is at most $`n g_n/\log2`$ because its first degree-many powers are independent and a minimizing binary word has a collision at width $`n`$.

Two uniform estimates give (1). Put $`d=[\mathbb Q(\eta):\mathbb Q]`$ and $`H=\log M(\eta)`$. In the real space of dimension $`d`$ given by the embeddings, use the Euclidean norm $`(d^{-1}\sum_\sigma |z_\sigma|^2)^{1/2}`$ with conjugate complex coordinates paired. The points of $`S_N(\eta)`$ lie in the unit ball after dividing coordinate $`\sigma`$ by $`R_\sigma=N\max(1,|\sigma\eta|^{N-1})`$. Distinct points are separated in the rescaled norm by at least $`(\prod_\sigma R_\sigma)^{-1/d}`$ because their difference has nonzero integer norm. Packing balls of half this separation gives
```math
 \log |S_N(\eta)|\le (N-1)H+d\log(3N),\qquad h(\eta)\le H .
```
Within a fiber of $`(u,v)\mapsto u+\eta^N v`$ on $`S_N(\eta)^2`$, fix $`(u_0,v_0)`$. The carries $`z=v-v_0=\eta^{-N}(u_0-u)`$ distinguish the pairs and have $`|\sigma z|\le N`$ for every embedding. Use the first expression when $`|\sigma\eta|\le1`$ and the second otherwise. The same packing gives at most $`(1+2N)^d`$ carries. Telescoping the resulting bound on $`\log(|S_N|^2/|S_{2N}|)`$ along dyadic multiples of $`N`$ yields
```math
 0\le \log |S_N(\eta)|-N h(\eta)\le d\log(6N).
```
Indeed the dyadic weights are $`2^{-i-1}`$ and the weighted sum of $`\log(3\cdot2^i N)`$ is $`\log(6N)`$.

For (1), let $`G_j=g_{2^j}`$ and $`s=\lceil\log_2(8/\epsilon)\rceil`$. The sequence $`G_j`$ decreases weakly. At an exceptional width in the $`j`$th interval put $`k=j+\lceil\log_2(128(j+1)/\epsilon)\rceil`$ and $`N=2^k`$. For all large $`j`$ depending only on $`\epsilon`$, we have $`N\ge64(j+1)n/\epsilon`$ and $`\log(6N)\le2(j+1)\log2`$. Thus the entropy estimate gives $`G_k\le(1-\epsilon+\epsilon/32)g_n`$. For $`v=2^{j-s}`$ a minimizer at width $`v`$ gives $`b_n\le b_v^{\lceil n/v\rceil}`$ by concatenation, so $`g_n\le(1+\epsilon/8)G_{j-s}`$. Together,
```math
 G_k\le (1-\epsilon/2)G_{j-s}.
```
Each exceptional index $`j\le J`$ gives such a contraction on an interval of length $`O_\epsilon(\log(2+J))`$. There are only $`O_\epsilon(\log(2+J))`$ pairwise disjoint contraction intervals, since $`G_j\gg(\log j/j)^3`$ at large $`j`$ and $`G_j\le\log 2`$. A maximal disjoint collection meets every remaining interval. Each chosen interval can meet intervals from only $`O_\epsilon(\log(2+J))`$ possible indices. This proves (1). [Uniform lower bound for the minima](the-smallest-geometric-subset-sum-in-a-prime-cycle.md#how-much-growth-can-be-lost-on-doubling-the-width).

For the arithmetic consequence, let $`K=\mathbb Q(\beta)`$ again be any minimizing source and $`E=\mathbb Q(\beta^m)`$. Outside $`O((\log(2+J))^2)`$ intervals among the first $`J`$, **every** minimizing source at **every** width in the interval satisfies
```math
 \min\{e\ge1:\xi\beta^e\in E\ \text{for some }\xi\in\mu(K)\}
 = [K:E]\qquad\text{for all }m\ge1.                     \tag{2}
```
In particular $`\mathbb Q(\beta^\ell)=K`$ for every prime $`\ell`$. The positive exponents in (2) are the positive part of a subgroup of $`\mathbb Z`$, and the relative norm of $`\beta`$ equals $`\xi\beta^{[K:E]}`$. Thus $`e\mid [K:E]`$. If $`e<[K:E]`$, the nontorsion unit $`\eta=\xi\beta^e\in E`$ has $`\log M(\eta)\le\tfrac12\log M(\beta)`$ by its degree and absolute height. A prime degree drop supplies such a unit by the preceding section.

To apply (1) uniformly, $`g_n\to h_* \le \log(1.176281)<0.18`$ by comparison with Lehmer's Salem unit and the rescaled packing bound. The native largest-atom estimate gives $`g_n\ge I(H_\beta)`$ for $`H_\beta=\log M(\beta)`$, where $`I(h)\ge(1-e^{-2h})/2\ge h-h^2`$ and $`I`$ is increasing. The first inequality follows from the quadratic term in its binary entropy formula. As $`I(1/4)\ge3/16>0.18`$, every sufficiently late minimizer has $`H_\beta<1/4`$ and $`H_\beta\le4g_n/3`$. A unit of no larger degree and half this logarithmic measure would have $`h(\eta)\le2g_n/3`$, which (1) excludes with $`\epsilon=1/3`$ outside the asserted exceptional intervals. This proves (2) independently of a positive uniform Mahler gap. If $`h_*>0`$, then $`h(\eta)\ge h_*`$ already precludes (1) for all sufficiently large widths. [Native atom bound](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber). [Lehmer's example](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey0814.pdf#page=5).

## Recovering the minimizing polynomial from a shorter word

Let $`N`$ be a minimizing width, $`g=N^{-1}\log b_N`$, and $`P`$ the minimal polynomial of **any** unit realizing that minimum. Outside $`O((\log(2+J))^2)`$ of the first $`J`$ dyadic intervals, every sufficiently large width $`N`$ in the remaining intervals admits the following recovery at $`m=\lceil N/5\rceil`$. For a uniform $`m`$-bit word, with probability at least $`1/75`$ its value modulo $`P`$ belongs to a fiber of mass at least $`e^{-3mg/2}`$. In any such fiber fix distinct words $`W_0,W_1`$ and draw $`W_2`$ uniformly from the fiber. With probability at least $`1-m e^{-mg/20}`$, the gcd of $`W_1-W_0`$ and $`W_2-W_0`$ over the rationals has precisely one noncyclotomic irreducible factor apart from $`T`$. That factor is $`P`$ and its multiplicity is one.

First enlarge the degree range of (1) to $`d\le N`$. More generally $`d\le N(\log N)^A`$ works for any fixed $`A\ge0`$. In the proof of (1), at $`2^j\le N<2^{j+1}`$ test the competitor at width $`V=2^{j+\lceil(A+6)\log_2(j+2)\rceil}`$. Then $`d\log(6V)/V=O_A((j+2)^{-5})=o(g)`$ by the Dobrowolski lower bound above. The contraction interval still has length $`O_{\epsilon,A}(\log(2+j))`$, giving the same count. In particular, off the exceptional intervals for $`\epsilon=1/100`$, every nontorsion unit of degree at most $`N`$ has logarithmic Mahler measure at least $`0.99g`$, since the measure bounds its support growth rate from above.

Write $`F_i`$ for the Shannon entropy of the sum of $`i`$ independent fair bits at a root of $`P`$, in natural logarithms. Write $`s`$ for its limiting entropy per bit. The increments $`F_i-F_{i-1}`$ decrease to $`s`$. Each is the mutual information between the first bit and the sum, and appending another independent bit contracts that information. Hence $`F_m\le Ng-(N-m)s`$ because $`F_N\le\log b_N`$. The largest-atom bound gives $`s\ge I(\log M(P))`$. It also bounds every $`m`$-word fiber modulo a monic unit polynomial $`D`$ by mass $`e^{-mI(\log M(D))}`$, including products and repeated factors. [Shannon increments](coupling-degree-and-shannon-entropy-in-the-count-of-small-binary-supports.md#an-entropy-inequality-for-one-algebraic-unit) · [Largest-atom bound and concavity](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber).

For large $`N`$ we have $`g\le1/6`$ by the Lehmer-unit comparison. On this interval $`I(0.99g)\ge0.88g`$ and $`I(1.98g)>1.55g`$. By concavity and $`I(0)=0`$ it suffices to check $`g=1/6`$. Put $`u=1-e^{-2h}`$. The power series gives $`I(h)\ge u/2+u^2/12+u^3/30`$. At $`h=0.99/6`$ we have $`u>0.28`$, and at $`h=1.98/6`$ we have $`u>0.48`$, by the cubic Taylor lower bound for the exponential. Substitution proves both inequalities. Thus $`F_m\le1.48mg`$. The information of a word is minus the logarithm of its fiber mass and its expectation is $`F_m`$. Markov's inequality gives the stated fraction $`1-1.48/1.50=1/75`$.

After removing its initial power of $`T`$ and normalizing its sign, $`W_1-W_0`$ is monic with unit constant term. It is divisible by $`P`$. For any further noncyclotomic factor $`Q`$, the words $`W_2`$ that retain $`Q`$ belong to a single residue class modulo $`PQ`$, since they are already in the same $`P`$-fiber. A repeated copy of $`P`$ is tested with $`D=P^2`$. In either case $`\log M(D)\ge1.98g`$ by the degree prior applied to the individual factors. Dividing the atom bound by the mass of the chosen fiber gives conditional failure probability at most $`e^{-mg/20}`$ per factor. A union bound over at most $`m`$ factors proves recovery. A repeated sampled word causes no problem under the convention $`\gcd(F,0)=F`$. For large $`N`$ the heavy fibers contain exponentially many words since $`(3/2)g<\log2`$.

The same two differences witness mixing at **every** exponent modulus $`b\ge2`$. If both vanished separately in their residue classes modulo $`b`$, the polynomial $`P_{\beta^b}(T^b)`$ would divide both, with $`\beta`$ a root of $`P`$ and $`P_{\beta^b}`$ its power's minimal polynomial. This polynomial is squarefree and all its roots are nontorsion. Its degree exceeds $`\deg P`$ by the full-degree exclusion above. This contradicts recovery. Likewise, for any prime $`p>m^{m-1}`$, the common nonzero modular zeros of the two differences with $`\varphi(\mathrm{ord}_p x)\ge m`$ are exactly the modular roots of $`P`$ meeting that same order test. Use the shift-matrix rank bound on the two signed differences and exclude the cyclotomic gcd factors by the order test. This last equality includes the possibility that there is no such root at a given prime. [Finite-field rank and order arguments](the-smallest-geometric-subset-sum-in-a-prime-cycle.md#transferring-all-equalities-at-one-multiplier).

### If the Mahler gap fails

There is a set of dyadic interval indices of natural density one on which the degree prior holds with $`\epsilon=\epsilon_j\to0`$ for all $`N\in[2^j,2^{j+1})`$. To see this, take the nested unions of exceptional-index sets for the first $`k`$ tolerances $`1/i`$, $`2\le i\le k`$. Each finite union has density zero. Choose increasing thresholds beyond which the corresponding union has upper counting proportion at most $`1/k`$, and use the $`k`$th tolerance up to the next threshold. The indices discarded up to any point in the $`k`$th range are contained in the $`k`$th union, apart from the finite starting segment. The thresholds can also exclude the finitely many widths before the bounds for each tolerance apply.

Suppose $`h_*=0`$, so $`g\to0`$. At every sufficiently large width in these intervals, all its exact minimizers satisfy, with absolute implied constants,

```math
    d\log(1/g)\ll Ng(\epsilon_j+g^2),\qquad
    m=\left\lceil C N(\epsilon_j+g^2)\right\rceil=o(N)
```

where $`d=\deg P`$ and the same recovery and simultaneous mixing conclusions hold at width $`m`$ for a fixed sufficiently large absolute $`C`$. To prove this put $`H=\log M(P)`$. We have $`(1-\epsilon_j)g\le H=O(g)`$ by the degree prior and $`I(H)\le g`$. The small-measure Shannon bound $`s\ge H-O(H^3)`$ gives $`0\le g-s\ll g(\epsilon_j+g^2)`$. For $`\ell=\lfloor1/(2g)\rfloor`$ we have $`\ell d\le N`$ since $`d\le Ng/\log2`$. The independent power blocks give

```math
 Ng\ge F_N\ge (N-\ell d)s+
          d\log\!\left(4^\ell\big/\binom{2\ell}{\ell}\right).
```

The logarithm here is $`\tfrac12\log\ell+O(1)`$, while $`\ell s\le1/2`$. This proves the degree bound. [Power-block entropy inequality (2) and cubic small-measure estimate](coupling-degree-and-shannon-entropy-in-the-count-of-small-binary-supports.md#an-entropy-inequality-for-one-algebraic-unit).

For the stated $`m`$, taking $`C`$ large gives $`F_m\le ms+N(g-s)\le1.1mg`$. A positive fraction of the words therefore belong to fibers of mass at least $`e^{-1.5mg}`$. For every extra noncyclotomic factor the atom exponent is at least $`I(2(1-\epsilon_j)g)=(2-o(1))g`$. The union bound now costs at most $`m e^{-(1/2-o(1))mg}=o(1)`$ because $`mg\gg Ng^3\gg\log N`$. This determines the minimizing polynomial from shorter collisions even if that polynomial does not attain the minimum at the shorter width. The argument gives no uniform positive lower bound on $`g`$.

## An upper bound on loss for whole intervals of widths

The dyadic loss of the **exact minima**, $`L_n=\log(b_n^2/b_{2n})`$, satisfies a direct counting estimate. For $`0<\delta\le1/2`$, the number of indices $`1\le j\le J`$ for which **some** $`2^j\le n<2^{j+1}`$ has $`L_n\ge2\delta\log b_n`$ is at most

```math
 C\delta^{-1}\log(2/\delta)\log\!\big(2+J+\log(2/\delta)\big)
```

for an absolute $`C`$. For a fixed relative loss this is $`O_\delta(\log J)`$. It bounds the loss even if the two widths have different minimizers.

Indeed the bad inequality says $`g_{2n}\le(1-\delta)g_n`$. Put $`s=\lceil\log_2(32/\delta)\rceil`$. For $`j>s`$, concatenate copies of a minimizing block at width $`2^{j-s}`$ to cover width $`n`$. Conversely concatenate copies of a minimizing block at width $`2n`$ to cover width $`2^{j+s}`$. The last block in either construction may be truncated. These comparisons give
```math
 G_{j+s}\le (1+\delta/8)g_{2n}
     \le(1+\delta/8)(1-\delta)(1+\delta/32)G_{j-s}
     \le(1-\delta/2)G_{j-s}.
```
The nonnegative drops of $`\log G_i`$ up to $`J+s`$ sum to $`O(\log(2+J+s))`$ by the uniform Dobrowolski lower bound. Each bad $`j>s`$ uses at least $`\delta/2`$ of these drops, and any one drop belongs to at most $`2s`$ of the intervals. Including the first $`s`$ indices proves the assertion.

For example, outside $`O(J/\log(2+J))`$ of the first $`J`$ dyadic intervals, every sufficiently large width in the remaining intervals satisfies
```math
     L_n\ll \log b_n\,\frac{(\log\log n)^3}{\log n}.
```
To see this, apply the counting estimate on each range $`K/2<j\le K`$ with tolerance $`(\log K)^3/K`$, then sum over dyadic $`K`$. This supplies one inverse power of $`\log n`$ in the relative loss outside the stated intervals. The sufficient estimate for the Mahler gap requires control of the entire tail of losses. [Exact tail identity](the-smallest-geometric-subset-sum-in-a-prime-cycle.md#how-much-growth-can-be-lost-on-doubling-the-width).

## Injectivity on arithmetic progressions at every minimizing width

Suppose $`N\ge3`$ and $`|S_N(\beta)|=b_N`$. There is an absolute constant $`C`$ such that, for every integer

```math
 m>C\,\frac{(\log(2N))^5}{(\log\log(5N))^3},
```

each exponent class modulo $`m`$ has distinct binary sums. Thus $`B_m=2^N`$ (with empty columns contributing one), and every nonzero signed return among these $`N`$ positions mixes columns. For fair digits the tuple of column values determines the entire word. Its conditional Shannon entropy given the total sum is therefore at least $`N\log2-\log b_N`$.

More precisely, fix any $`m\ge1`$, put $`\gamma=\beta^m`$ and $`r=[\mathbb Q(\gamma):\mathbb Q]`$, and write

```math
 B(v)=\frac{(\log(2v))^4}{(\log\log(5v))^3}\qquad(v\ge1).
```

If $`F(\gamma)=0`$ for a nonzero signed polynomial with $`s`$ nonzero coefficients lying in $`k`$ consecutive positions, then

```math
                  m\ll B(r)\log s\le B(k)\log k .
```

All constants are absolute. This estimate applies to returns of any width at every power of this same minimizing source.

Indeed, the power-field result above gives $`K=\mathbb Q(\beta)=\mathbb Q(\gamma)L`$ for a cyclotomic field $`L=\mathbb Q(\mu_t)`$, allowing $`t=1`$. Hence $`D=[L(\beta):L]\le r`$. Write $`h_{\mathrm W}`$ for absolute logarithmic Weil height. The unconditional relative height bound of Amoroso and Delsinne over the rational base gives $`D h_{\mathrm W}(\beta)\gg 1/B(D)`$ uniformly over abelian $`L/\mathbb Q`$. For $`D=1`$ the positive absolute height bound for nontorsion elements of abelian extensions also suffices. The function $`B`$ increases for $`v\ge1`$. Indeed $`4\log(5v)\log\log(5v)>3\log(2v)`$ at $`v=1`$ and the difference increases with $`\log v`$. Thus

```math
        \log M(\gamma)=m r h_{\mathrm W}(\beta)\gg m/B(r).
```

After removing its initial monomial, $`F`$ has degree less than $`k`$, so $`r<k`$. Its Mahler measure is at most $`\sqrt{s}`$ by the geometric mean bound and Parseval, and at least $`M(\gamma)`$ by divisibility over the integers. Combining the bounds proves the signed-return estimate. A collision in a column of the original word would give such a return with $`k\le\lceil N/m\rceil\le N`$, proving injectivity in the stated range. [Amoroso–Delsinne, Theorem 1.3](https://www.esi.ac.at/preprints/esi1848.pdf#page=4) · [Amoroso–Dvornicich, the abelian case](https://doi.org/10.1006/jnth.1999.2451)

Write $`e=[K:\mathbb Q(\gamma)]`$. Since $`\log M(\beta)=(e/m)\log M(\gamma)`$, the first power has $`\log M(\beta)\gg e/B(r)`$. The largest-atom bound therefore gives fair binary Shannon entropy rate $`\gg\min\{1,e/B(r)\}`$ at $`\beta`$ and $`\gg\min\{1,m/B(r)\}`$ at $`\beta^m`$. The same lower bounds hold for the support growth rates. Here we used that $`I`$ increases, is concave and has $`I(0)=0<I(1)`$.
