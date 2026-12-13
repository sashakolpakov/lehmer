# How many geometric pieces a root-of-unity model of one binary return needs

On $`n`$ labeled sites, divide $`[0,n)`$ into at most $`b`$ consecutive intervals. On interval $`j`$ use the weights $`a_j z_j^s`$, where $`s`$ starts at zero and $`a_j,z_j`$ are arbitrary complex roots of unity. Require all $`n`$ weights to be distinct. The endpoints, ratios and conductors may be chosen separately for each proposed relation.

Let $`H_2(t)=-t\ln t-(1-t)\ln(1-t)`$ in natural units, with the usual endpoint convention. For $`0\le\delta<1/2`$ set
```math
                 R(\delta)=\frac15-H_2(\delta)-\delta\ln4 .
```
If $`b=o(\sqrt{n/\ln n})`$, there is one collection of at least $`\exp((R(\delta)-o(1))n)`$ binary words with the following property. For any two different words, their signed difference cannot vanish in any of these models, even after replacing the ternary coefficient at each of at most $`\lfloor\delta n\rfloor`$ sites by any other ternary coefficient. If $`R(\delta)\le0`$, the size assertion just uses a singleton.

For any multiplier $`x`$ in any prime field, put $`h=n^{-1}\ln|S_n(x)|`$ for the ordinary binary sums of its first $`n`$ powers. One actual endpoint contains at least
```math
                  \exp((R(\delta)-h-o(1))n)                               \tag{1}
```
words of the collection. Thus *every* pair of those words gives an actual return at the same multiplier which resists *every* allowed model and edit. For each fixed $`R_0<R(\delta)`$ the same statement with collection size $`\exp(R_0 n)`$ holds for $`b=\lfloor c\sqrt{n/\ln n}\rfloor`$ with some $`c=c(\delta,R_0)>0`$. The collection is independent of the group, prime and multiplier.

In particular $`R(1/256)>1/6`$ since $`H_2(t)\le t\ln(e/t)`$ and $`1+\ln1024<8`$. At any multiplier with rate bounded strictly below $`1/6`$, exponentially many words in one fiber have every pair separated as above even at $`\lfloor n/256\rfloor`$ edits and $`\lfloor c\sqrt{n/\ln n}\rfloor`$ pieces. More generally, if every nonzero signed return at some multiplier admits such an edited model, its ordinary support has at least as many elements as the entire collection.

## One collection for many readings

First consider $`J`$ specified readings of an $`n`$-bit word, each taking its sum with fixed weights in an abelian group. Suppose the Shannon entropy of each reading on independent fair bits is at least $`L`$. Write
```math
             V_q(n,t)=\sum_{j=0}^t {n\choose j}(2q)^j
```
for integer $`q\ge1`$. A change of at most $`t`$ coefficients by nonzero integers of absolute value at most $`q`$ gives at most $`V_q(n,t)`$ shifts of a given reading. Let
```math
  t=\min\left(n,\left\lceil\sqrt{n\ln(2J)/2}
                           +\sqrt{n\ln n/2}\right\rceil\right)
```
for $`n\ge2`$. There is a collection of size at least
```math
       \frac{\exp(L)}{8J V_1(n,t)V_2(n,\lfloor\delta n\rfloor)}           \tag{2}
```
whose distinct words have differences avoiding every allowed edit to zero in every reading.

To see this, fix one reading $`Y`$. For any subset $`A`$ of its endpoints with probability at least $`1/(2J)`$, consider the Hamming distance $`D`$ from a uniform word to the preimage of $`A`$. Changing a bit changes $`D`$ by at most one. The bounded-difference inequality gives $`\Pr(D=0)\le\exp(-2(\mathbb E D)^2/n)`$, hence $`\mathbb E D\le\sqrt{n\ln(2J)/2}`$. The upper-tail bound gives $`\Pr(D>t)\le1/n`$. Both inequalities follow by exposing the bits in order and applying the bounded-variable exponential-moment inequality to each martingale difference, whose conditional range has length at most one.

Within this Hamming neighborhood the readout lies in a set of size at most $`|A|V_1(n,t)`$. Conditioning on membership of this latter set costs at most $`\ln2`$ in entropy. The complementary probability contributes at most another $`\ln2`$, since the full readout has support of size at most $`2^n`$. Thus $`|A|\ge\exp(L)/(4V_1(n,t))`$. The set of endpoints with probability strictly greater than $`4V_1(n,t)\exp(-L)`$ has smaller cardinality, hence probability less than $`1/(2J)`$. Discard the words lying in one of these heavy fibers for any reading. At least half the cube survives. Starting at any surviving word, the number of surviving candidates whose difference in at least one reading is a sum of at most $`\lfloor\delta n\rfloor`$ changes of size at most two is bounded by $`J V_2(n,\lfloor\delta n\rfloor)2^n4V_1(n,t)\exp(-L)`$. Greedily taking the word and deleting these candidates proves (2).

If $`\ln J=o(n)`$, then $`t=o(n)`$ and $`\ln V_1(n,t)=o(n)`$. For $`\delta<1/2`$, the exponential cost of $`V_2(n,\lfloor\delta n\rfloor)`$ is at most $`n(H_2(\delta)+\delta\ln4)`$ by the binary binomial bound. The cost of both $`J`$ and $`V_1(n,t)`$ divided by $`n`$ also tends uniformly to zero as $`\limsup \ln J/n`$ decreases to zero.

## Reducing the conductor of a single proposed relation

Use $`k=2b`$ coordinates for the starting phase and ratio on each interval. Write $`v_i\in\mathbb Z^k`$ for the exponent vector encoding site $`i`$. Its entries have magnitude at most $`n`$. A choice of all the root-of-unity parameters is a homomorphism $`\chi:\mathbb Z^k\to\mu_\infty`$, with weights $`\chi(v_i)`$. We show that if any nonzero rational linear relation on the weights holds at a choice with distinct weights, then the *same* relation holds at a choice still having distinct weights and with parameter orders all dividing one integer $`Q`$ satisfying
```math
             \ln Q=O(\sqrt{n\ln(2n)}+k\ln(2nk)).                           \tag{3}
```
The zero coefficient vector needs no blocks and admits the same construction with an empty lattice.

Partition the occupied sites of the relation into minimal rational vanishing subsums by successively removing inclusion-minimal nonempty ones. Within each block of $`s`$ terms the least common multiple $`m`$ of the orders of the ratios of the weights is squarefree, and $`\sum_{\ell\mid m}(\ell-2)\le s-2`$, summing over prime divisors. This is the Conway–Jones theorem for rational coefficients. For the least common multiple $`M`$ of these block conductors, $`M`$ is squarefree and the prime sum is at most $`n`$. Consequently $`\ln M=O(\sqrt{n\ln(2n)})`$. Indeed, taking $`T=\sqrt{n\ln(2n)}`$, the primes at most $`T`$ contribute $`O(T)`$ by the elementary Chebyshev bound. There are $`O(n/T)`$ larger primes, each at most $`n+2`$. [Conway and Jones, Theorem 5](https://mathweb.ucsd.edu/~tgrubb/trig_dio.pdf#page=4) · [Lenstra, Theorem 2.6 in rational-coefficient form](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1979d/art.pdf#page=11)

Let $`\Lambda\subset\mathbb Z^k`$ be the lattice generated by differences $`v_i-v_j`$ in the same block, and $`\Lambda_0=(\mathbb Q\Lambda)\cap\mathbb Z^k`$ its saturation. Put $`D=[\Lambda_0:\Lambda]`$, with $`D=1`$ in rank zero. The original character takes values in $`\mu_M`$ on $`\Lambda`$ and thus in $`\mu_{MD}`$ on $`\Lambda_0`$. Every square minor of a matrix of site differences has absolute value at most $`B=(2n\sqrt{k})^k`$ by Hadamard. The index $`D`$ divides each nonzero minor of the maximal rank of a generating matrix, so $`D\le B`$. As the saturation is an integral direct summand, extend the restriction of the original character on it by the value one on a complementary basis. The resulting character $`\chi_0`$ on $`\mathbb Z^k`$ has image in $`\mu_{MD}`$.

Choose a prime $`T_0>\max(B,n^2,2)`$ at most twice that maximum up to integer rounding. Take a uniform random linear functional modulo $`T_0`$ annihilating the reduced rows in $`\Lambda`$. Every site difference outside $`\mathbb Q\Lambda`$ stays outside their row span modulo $`T_0`$ because an augmented matrix has a nonzero minor bounded by $`B`$. The functional on such a difference is uniform. Multiply $`\chi_0`$ by the corresponding $`T_0`$th-root character. For any such pair the probability of an identification is at most $`1/T_0`$. On differences in the saturation this new factor is one, since $`T_0>D`$; the original distinctions there were preserved by $`\chi_0`$. There are fewer than $`n^2`$ pairs, so some choice keeps all weights distinct. All within-block ratios stayed fixed, preserving the original rational vanishing subsums. Every parameter now belongs to $`\mu_Q`$ for $`Q=MDT_0`$, proving (3). The new conductor can depend on the particular relation.

## Counting the readings and applying them at one multiplier

There are at most $`n^{O(b)}`$ partitions into at most $`b`$ intervals. For each partition enumerate all common conductors up to the bound in (3) and all $`k`$ parameter values in their groups, retaining choices with distinct site weights. The number $`J`$ of resulting readings satisfies
```math
       \ln(2J)=O\left(k\sqrt{n\ln(2n)}+k^2\ln(2nk)\right).                \tag{4}
```
For each reading the fair binary entropy is at least $`n/5`$ by the entropy theorem for arbitrary distinct complex roots of unity. Apply (2) with $`L=n/5`$. A putative edited relation in a model of *any* conductor would have a witness in this enumerated family by (3). Formula (4) gives $`\ln J=o(n)`$ in the claimed little-oh range, and $`\limsup\ln J/n=O(c+c^2)`$ when $`b\le c\sqrt{n/\ln n}`$. This proves the size assertions. Finally distribute these same words among the $`|S_n(x)|`$ actual endpoints to obtain (1). [The explicit entropy bound for distinct roots of unity](an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md#an-explicit-exponent-for-fair-binary-digits)

The rate band in the example occurs at high-order prime-field multipliers. For Lehmer's fixed Salem unit $`\tau`$, the native sums lie in its fixed number-field lattice with coordinate radii $`O_\tau(\tau^n)`$ at its expanding real embedding, $`O_\tau(1)`$ at its contracting embedding and $`O(n)`$ at the others. Counting lattice points after thickening by a fixed fundamental cell gives $`|S_n(\tau)|\ll_\tau n^{10}\tau^n`$. The natural reduction onto a marked scalar root can only decrease support. At the positive density of primes splitting in its normal closure, discard those with any such root of order at most $`p^{1/3}`$. On $`[X,2X]`$ all discarded primes divide some $`N(\tau^j-1)\ne0`$ for $`1\le j\le(2X)^{1/3}`$. Their number is $`O_\tau(X^{2/3}/\ln X)`$ since the logarithms of the absolute norms are $`O_\tau(j)`$. At the remaining primes the rate at $`n=\lfloor\log_2p\rfloor`$ is at most $`\ln\tau+o(1)<1/6`$. Thus these robustly separated pairs exist unconditionally in individual high-order fibers. The argument does not supply a positive lower bound for $`h`$ across all multipliers in the Lehmer problem. [Lehmer's explicitly bounded degree-ten Salem unit](the-exact-quadratic-excess-on-lehmers-entire-division-line.md)

## Every long enough progression inside one actual return

Let $`m\le n`$, with $`m/\ln(2n)\to\infty`$. There is one collection of at least $`\exp((R(\delta)-o(1))m)`$ full-width words with the following stronger property. Restrict any pairwise difference to *any* increasing $`m`$-term arithmetic progression in $`[0,n)`$, reading sites in progression order. Those $`m`$ coefficients cannot be turned into a vanishing relation by at most $`\lfloor\delta m\rfloor`$ ternary replacements in any distinct-root model on at most $`b=o(\sqrt{m/\ln m})`$ consecutive pieces of the progression. The full-width words can be restricted to a single actual fiber of $`x`$ at the cost of a factor $`|S_n(x)|`$ in the collection size. It is their full-width differences that vanish at $`x`$.

For each progression add the readings obtained in (3) on its $`m`$ sites to the menu. There are at most $`n^2`$ progressions for $`m\ge2`$, so (4) gives $`\ln J=o(m)`$. In the concentration argument for each reading only its own $`m`$ bits matter. Use $`m`$ in place of $`n`$ in both ball volumes and in the definition of $`t`$ in (2). The word count in a surviving fiber in the whole cube is its reading probability times $`2^n`$, which cancels against the initial population in the greedy proof. Taking $`L=m/5`$ proves the stated bound. The same proof covers any specified menu of $`\exp(o(m))`$ ordered masks of $`m`$ distinct sites each. For a fixed loss in the resulting rate, $`b\le c\sqrt{m/\ln m}`$ works with sufficiently small fixed $`c>0`$.

In particular at $`n=\lfloor\log_2 p\rfloor`$ and order greater than $`p^{1/3}`$, write $`K=|S_n(x)|`$. Along any sequence where $`\ln K=o(n)`$, fix $`\epsilon>0`$ and any $`\delta`$ with $`R(\delta)>0`$, and set $`m=\lceil(1+\epsilon)\ln K/R(\delta)\rceil`$. Then $`m=o(n)`$ and $`m/\ln n\to\infty`$. For the latter fact the every-prime small-support theorem gives $`\ln K\gg n^{1/3}`$ in this order range. The version with the ceiling width in that theorem applies since adding a final bit multiplies support by at most two, and its small-support conclusion would force the order to be polynomial in $`n`$. Hence one actual fiber contains $`K^{\epsilon-o(1)}`$ words with the simultaneous local property, with absolute edit tolerance $`\lfloor\delta m\rfloor`$ on every such progression. [Every-prime small-support theorem](../../solved-conjectures/research/lehmer-mahler-measure/polynomial-growth-of-binary-power-sums-in-a-prime-cycle.md)
