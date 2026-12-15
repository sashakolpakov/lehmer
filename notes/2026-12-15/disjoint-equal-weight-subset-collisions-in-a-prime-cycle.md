# Equal sums of two disjoint subsets in a prime cycle

For a prime $`p`$ and $`x\in\mathbb F_p^\times`$, take the $`m`$ positions with values $`1,x,\ldots,x^{m-1}`$. Choose two disjoint $`k`$-subsets uniformly as an ordered pair. Let $`Q_k(x)`$ be the probability that their sums agree modulo $`p`$. Every position in this test occurs just once. Equivalently, sample $`2k`$ distinct positions and give exactly half of them a plus sign.

The prime counting problem can be stated entirely in terms of these probabilities. Put $`m=\lceil\log_2p\rceil`$. The inequality still to prove is the following.

> For every $`\epsilon>0`$ there exists $`0<\eta<1/4`$ such that the number of primes $`p\le X`$ admitting both a multiplier of order at least $`(\log_2p)(\log_2\log_2\log_2p)`$ and an integer $`1\le k\le\eta m`$ with $`Q_k(x)\ge2^{-32k}`$ is $`O_\epsilon(X^\epsilon)`$.

The same equivalence holds with a further restriction in the probability. One may count only pairs whose ordinary integer power sums of the exponents agree through degree $`h(k)-1`$, where $`h(k)=\max(1,\lfloor\sqrt{k/\log_2(2m)}\rfloor)`$. The denominator is still the number of all ordered disjoint pairs.

Unconditionally, for every sufficiently large prime and every multiplier of order at least $`m`$, the displayed collision threshold is excluded throughout $`1\le k\le c m(\log\log m/\log m)^3`$ for an absolute $`c>0`$. The missing range extends to a fixed positive fraction of $`m`$. Unsubscripted logarithms below are natural. [Original finite-field equivalence, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3) · [Original-width all-prime rank bound](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

## Estimates on each layer

Let $`b`$ be the largest number of positions on which all subset sums are distinct. For two *independent* uniform $`k`$-subsets, let $`P_k`$ be the probability of equal sums, now allowing an intersection. For $`1\le k\le m/2`$,

~~~math
 \frac12\left(1024e(1+k/b)\right)^{-b}
 \le P_k
 \le \min\left(1,\frac{(e^2(2m-1)/b)^k}{\binom mk}\right).                 \tag{1}
~~~

The lower bound works for any list in a finite abelian group with $`b\ge1`$, including lists with repetitions. For the upper bound the fact that all powers may be shifted by multiplying by a common scalar supplies the needed cover. Complementation gives $`P_{m-k}=P_k`$. Related higher-energy estimates count sums sampled with replacement. [Shkredov, Theorems 1 and 3](https://arxiv.org/pdf/2205.07296#page=2)

At $`m=\lceil\log_2p\rceil`$ and order at least $`m`$, insert $`b\gg m(\log\log m/\log m)^3`$ in (1). For instance, if $`k=\lfloor m^\theta\rfloor`$ with fixed $`0<\theta<1`$, then

~~~math
                 -\log P_k=(1-o(1))\log\binom mk
~~~

uniformly in these multipliers. The loss in the log count is at most $`k\log(C(\log m/\log\log m)^3)`$, and identical choices give $`P_k\ge\binom mk^{-1}`$. Thus this controls the whole distribution of random pairs on the layer. The size of its support is at least $`1/P_k`$ by Cauchy–Schwarz.

## The upper bound for powers

Average over uniform characters $`\chi`$ of the additive group and put $`z_i=\chi(x^i)`$. If $`V=(2m-1)/b`$, then for arbitrary complex $`c_i`$,

~~~math
        \mathbb E_\chi\exp\!\left(\sum_i\Re(\bar c_i z_i)\right)
                  \le \exp\!\left(\frac V2\sum_i|c_i|^2\right).           \tag{2}
~~~

On a dissociated list, bound each factor $`e^{a u}`$ for $`-1\le u\le1`$ by $`\cosh a+u\sinh a`$, using the chord joining the endpoints. Only the constant term survives the character average of their product. Indeed each nonconstant term uses a nonempty signed subset of distinct positions. Now $`\cosh a\le e^{a^2/2}`$. Translate a largest dissociated mask by all integers from $`1-m`$ to $`m-1`$ and intersect with the word. Each position occurs exactly $`b`$ times and every translated mask is still dissociated. Apply Hölder with the $`2m-1`$ equal exponents to the corresponding exponentials, with each site's coefficient divided by $`b`$ before taking their product. This gives (2).

For disjoint nonempty blocks of sizes $`L_j`$, put $`S_j=\sum_{i\in B_j}z_i`$. Average (2) also over an independent uniform phase for each block, with coefficient magnitude $`t_j`$. Let $`I_0(y)`$ be the circular mean of $`e^{y\cos\theta}`$. Its series gives $`I_0(y)\ge1+y^2/4+y^4/64\ge y^2/2`$. Therefore

~~~math
   \mathbb E_\chi\prod_j \frac{t_j^2|S_j|^2}{2}
   \le \mathbb E_\chi\prod_j I_0(t_j|S_j|)
   \le \exp\!\left(\frac V2\sum_j L_j t_j^2\right).
~~~

With $`t_j^2=2/(V L_j)`$, orthogonality gives a collision probability at most $`\prod_j(eV/L_j)`$ when one position is chosen independently in each block.

Uniformly permute the $`m`$ positions, split them into $`k`$ groups of balanced sizes $`L_j`$, and choose one position per group. The unconditional law is uniform on the $`k`$-subsets. Its collision probability is the squared norm of the mixture of the sum distributions, bounded above by the mean of their squared norms. We use $`\binom mk\le e^k\prod_j L_j`$. For $`k=1`$ this holds directly. For $`k\ge2`$ write $`m/k=a+u`$ with $`a\ge2`$ integral and $`0\le u<1`$. The geometric mean of the group sizes is at least their harmonic mean, which is $`m/k-u(1-u)/(a+1-u)\ge m/k-1/4`$. By the arithmetic mean bound on the product $`m(m-1)\cdots(m-k+1)`$ and $`k!\ge(k/e)^k`$, one has $`\binom mk^{1/k}\le e(m/k-(k-1)/(2k))`$. These two estimates give the upper bound in (1).

## The lower bound for every list

First, on any list of $`s`$ positions of rank at most $`b`$, the number of ordinary subset sums is at most $`\sum_{j\le b}\binom sj`$. To see this, choose the lexicographically first word for each different sum. A shattered set of coordinates must be dissociated. Otherwise the lexicographically larger of two equal-sum patterns could be replaced by the smaller one in a representative containing the larger pattern. The Sauer–Shelah bound applies. For $`s\ge b`$, the binomial sum is at most $`(es/b)^b`$, by evaluating $`(1+b/s)^s`$. [The representative argument on a power list](../2026-12-14/forcing-many-isolated-diagonals-at-the-scale-of-the-dissociated-rank.md#why-every-longer-window-must-contain-many-diagonals)

Write the original list as $`v_1,\ldots,v_m`$ and $`\phi(\chi)=m^{-1}\sum_i\chi(v_i)`$. Sample $`s`$ positions independently with replacement. Their rank is still at most $`b`$. For each resulting list, the collision probability of two independent fair binary words is at least the reciprocal of its support size. Averaging over the sample and characters gives

~~~math
         \mathbb E_\chi\left(\frac{1+\Re\phi(\chi)}2\right)^s
                           \ge (b/(es))^b,\qquad s\ge b .                \tag{3}
~~~

For fixed $`\chi`$, let $`e_i`$ denote the elementary symmetric polynomials in the $`m`$ character values. The Fourier coefficient of a uniform $`k`$-subset sum is $`e_k/\binom mk`$. When $`k\le m/16`$ and $`\delta=1-\Re\phi(\chi)\le1/16`$, we claim that

~~~math
                         |e_k|/\binom mk\ge(1-4\delta)^k.                 \tag{4}
~~~

Rotate the character values together so their mean is real and nonnegative. This leaves the modulus on the left unchanged. Call the rotated values $`z_i`$ and their power sums $`p_l`$. Then $`|p_l-m|\le l^2m\delta`$. In fact $`|p_1-m|\le m\delta`$, $`\sum|z_i-1|^2\le2m\delta`$ and $`|z^l-1-l(z-1)|\le l(l-1)|z-1|^2/2`$ on the circle by the finite geometric expansion.

Put $`r_i=i e_i/((m-i+1)e_{i-1})`$. We show $`|r_i-1|\le4\delta`$ up to $`k`$, so all denominators exist. Subtract Newton's identity for an all-ones list from the identity $`i e_i=\sum_{l=1}^i(-1)^{l-1}p_l e_{i-l}`$ after dividing the two identities by their respective $`e_{i-1}`$. In the term indexed by $`l`$, the binomial ratio $`\binom m{i-l}/\binom m{i-1}`$ is at most $`(1/15)^{l-1}`$. The actual ratio has the additional factor $`\prod_{j=i-l+1}^{i-1}r_j^{-1}`$. By induction its modulus is at most $`(4/3)^{l-1}`$ and its distance from one at most $`4\delta(l-1)(4/3)^{l-1}`$, by telescoping the product. Since $`m/(m-i+1)\le16/15`$, the resulting upper bound on $`|r_i-1|`$ is

~~~math
 \frac{16\delta}{15}\sum_{l\ge1}\big(l^2+4(l-1)\big)(4/45)^{l-1}
 \le 3\delta .
~~~

The sum of the numerical coefficients is strictly below four, which also gives the non-strict inequality when $`\delta=0`$. Multiplying the normalized ratios proves (4).

Take $`s=1024(k+b)`$. On $`\delta\le1/16`$ the square of (4) is at least $`(1-\delta/2)^s`$, since $`\log(1-4\delta)\ge-16\delta/3`$. The contribution to (3) from the complementary characters is at most $`e^{-s/32}\le\tfrac12(b/(es))^b`$: indeed $`s/b\ge1024`$ and $`u/32\ge\log(2eu)`$ for $`u\ge1024`$. Integrating $`|e_k/\binom mk|^2`$ now proves the lower bound in (1) for $`k\le m/16`$. For $`m/16<k\le m/2`$ the support of the layer lies in the ordinary cube, so $`P_k\ge(b/(em))^b\ge(b/(16ek))^b`$. This completes (1).

## Removing every shared position

If $`b\le2^{-34}m`$, then there is a $`t`$ with

~~~math
 b\left(1-\frac{17}{\log_2(m/b)}\right)\lt t\le b,
                 \qquad Q_t(x)\ge2^{-30t}.                               \tag{5}
~~~

In fact the existence statement holds for any list of rank $`b`$ in a finite abelian group. Take $`k=b`$ in the lower bound of (1), obtaining $`P_b\ge2^{-14b}`$. For independent uniform $`b`$-sets $`I,J`$, a union bound gives $`\Pr(|I\cap J|\ge h)\le2^b(b/m)^h`$. With $`h=\lceil17b/\log_2(m/b)\rceil`$, this is at most $`2^{-16b}`$. Equal-sum pairs with intersection smaller than $`h`$ therefore have probability at least $`2^{-15b}`$. Conditional on an intersection of size $`b-t`$, deleting that intersection leaves a uniform ordered pair of disjoint $`t`$-sets. Thus some $`t>b-h`$ in this range has $`Q_t\ge2^{-15b}`$. The integer rounding gives $`t>b(1-17/\log_2(m/b))\ge b/2`$, proving (5).

Conversely, on the geometric list, for $`1\le k\le m/4`$ two independent $`k`$-sets are disjoint with probability at least $`(2/3)^k`$. Equation (1) and $`\binom mk\ge(m/k)^k`$ now give

~~~math
                         Q_k(x)^{1/k}\le 3e^2 k/b.                         \tag{6}
~~~

In particular a collision probability at least $`2^{-32k}`$ forces $`b<2^{37}k`$. Equations (5) and (6) locate disjoint equal-sum pairs at a specific scale. Even for highly concentrated full words a coincidence on this scale involves a signed relation with no repeated position.

For the equivalence in the introduction, let $`Y`$ be the ordinary cube size. At an odd prime its width $`m`$ gives exactly the polynomials of degree at most $`\lfloor\log_2p\rfloor`$ in the published criterion. The sets are nested at smaller degrees. Since $`2^b\le Y`$, an eligible multiplier with $`Y\le p^\delta`$ has $`b\le\delta m`$. For $`\delta\le\min(\eta,2^{-34})`$, (5) places its prime among those in our disjoint test. Conversely if some $`k\le\eta m`$ passes that test, (6) yields $`b\le2^{37}\eta m`$. From $`Y\le(em/b)^b`$, for each $`\delta>0`$ one may choose a positive $`\eta`$ small enough to force $`Y\le p^\delta`$ at all sufficiently large primes. These two inclusions preserve the quantifiers in the prime-counting estimate, proving the equivalence. Establishing it for any fixed positive fraction of weights with the stated dependence on $`\epsilon`$ remains open.

## Also prescribing integer moments of the chosen exponents

Write $`\widetilde Q_k(x)`$ for the probability of the same disjoint collision with the additional condition that $`\sum_{i\in I}i^j=\sum_{i\in J}i^j`$ over the integers for $`0\le j<h(k)`$. The condition for $`j=0`$ is automatic. In the equivalent statement in the introduction, $`Q_k`$ may be replaced by $`\widetilde Q_k`$ without changing $`2^{-32k}`$.

To prove this, suppose $`b\le2^{-36}m`$ and begin with independent uniform $`b`$-subsets. Record the tuple of integer power sums for $`1\le j<h(b)`$. Its number $`L`$ of possible values is at most $`2^b`$. Indeed each sum has at most $`(2m)^{j+1}`$ possible values. Multiplying gives $`L\le(2m)^{h(b)^2}\le2^b`$ if $`h(b)\ge2`$, and the tuple is empty otherwise. If $`p_{y,u}`$ are the joint probabilities of a residue $`y`$ and a tuple $`u`$, Cauchy–Schwarz gives $`\sum_{y,u}p_{y,u}^2\ge L^{-1}\sum_y(\sum_u p_{y,u})^2`$. By (1) the probability of matching both is therefore at least $`2^{-15b}`$.

As in (5), discard intersections of size at least $`\lceil18b/\log_2(m/b)\rceil`$. Their probability is at most $`2^{-17b}`$. Removing common positions preserves every matched integer moment as well as the matched residue. Thus for some $`t>b(1-18/\log_2(m/b))\ge b/2`$ with $`t\le b`$ one has $`\widetilde Q_t(x)\ge2^{-16b}\ge2^{-32t}`$, since $`h(t)\le h(b)`$. The reverse inclusion of exceptional primes follows from $`\widetilde Q_k\le Q_k`$. The moment conditions are the classical equal-sums-of-like-powers equations. For the associated signed polynomial they say exactly that $`(T-1)^{h(k)}`$ divides it over the integers, since ordinary powers and falling factorials give two bases of the same polynomial space over the rationals.

## How much of a modular collision can come from different integer factors?

There is a global bound on the part of these probabilities that no single characteristic-zero factor explains. Fix $`m,k`$ with $`1\le k\le m/2`$. For a uniform disjoint pair $`I,J`$ let $`F=\sum_{i\in I}T^i-\sum_{j\in J}T^j`$. Remove its initial power of $`T`$ and normalize its leading sign. This gives a monic polynomial of degree at most $`D=m-1`$ with constant term $`\pm1`$. For each monic irreducible integer factor $`A`$ in the resulting finite catalogue, put $`q_A=\Pr(A\mid F)`$. For a prime and nonzero residue $`x`$ put

~~~math
 q_{p,x}=\Pr(F(x)=0\bmod p)=Q_k(x),\qquad
 M_{p,x}=\max_{A(x)=0\bmod p} q_A ,
~~~

using zero for an empty maximum. In particular $`0\le M_{p,x}\le q_{p,x}`$. Then

~~~math
  \sum_p(\log p)\sum_{x\in\mathbb F_p^\times}
                  q_{p,x}(q_{p,x}-M_{p,x})
            \le \min\!\left(D^2\log2+D\log(2k),
                         \ 2D\log(2D)+(4D-2)\log(2k)\right).                \tag{7}
~~~

For the proof, agree on an ordering of the catalogue. When $`F(x)=0\bmod p`$, assign it the first factor $`A`$ dividing $`F`$ with $`A(x)=0\bmod p`$. If the probabilities of the different assignments are $`w_A`$, they sum to $`q_{p,x}`$ and each is at most $`M_{p,x}`$. Two independently sampled words both vanish and receive *different* assignments with probability $`q_{p,x}^2-\sum_A w_A^2\ge q_{p,x}(q_{p,x}-M_{p,x})`$.

Now fix the two words $`F,G`$. For distinct irreducible factors $`A\mid F`$, $`B\mid G`$ their nonzero integer resultant pays a factor $`p`$ for every common root modulo $`p`$. Indeed $`\mathbb Z[T]/(A,B)`$ has order $`|\mathrm{Res}(A,B)|`$, by taking the determinant of multiplication by $`B`$ modulo the monic $`A`$. Evaluation at the distinct common roots surjects onto one copy of $`\mathbb F_p`$ per root by interpolation. Thus the log resultant bounds the sum of the log-prime weights at all such pairs $`(p,x)`$. Summing over the distinct possible factor pairs bounds every assignment disagreement. If $`a=\deg A`$ and $`c=\deg B`$, the product over their complex roots bounds the log resultant by $`ac\log2+c\log M(A)+a\log M(B)`$, where $`M`$ here is Mahler measure. The factor degrees of either word sum to at most $`D`$, and their log measures sum to at most $`\log M(F)`$ or $`\log M(G)`$. Each whole word has measure at most $`\sqrt{2k}`$ by its coefficient norm. Summing and then averaging gives the first bound in (7).

For the second bound let $`S`$ be the monic squarefree part of $`FG`$, of degree $`s\le2D`$. Each unordered pair of distinct factors occurs at most twice in the cross-resultant product. The product therefore divides $`|\mathrm{disc}(S)|`$, which contains the square of each such resultant. Hadamard's bound on the Vandermonde determinant gives $`|\mathrm{disc}(S)|\le s^s M(S)^{2s-2}`$, by bounding the row of a root $`z`$ by $`\sqrt{s}\max(1,|z|)^{s-1}`$. Use $`M(S)\le M(F)M(G)\le2k`$ and average as before.

For example, at $`m=5,k=2`$ there are 30 ordered pairs and eleven irreducible factors in their catalogue. The only primes with positive discrepancy in (7) are 5, 7 and 11. The left side is exactly $`(24\log5+48\log7+16\log11)/900`$. The finite check evaluates all roots at every prime dividing a cross-resultant. [Exact calculation](verify_disjoint_subset_collision_lift.py)

The same bound holds for the test with matching integer moments. Count an assignment only when $`F`$ is divisible by $`(T-1)^{h(k)}`$, and put $`q_A=\Pr((T-1)^{h(k)}\mid F,\ A\mid F)`$. Now $`q_{p,x}=\widetilde Q_k(x)`$. The two-word bound still applies on the event that both words pass the moment test and contributes zero otherwise.

In the bit interval $`2^{m-1}<p<2^m`$, there are consequently at most

~~~math
           \frac{\min(D+\log_2(2k),\ 2\log_2(2D)+4\log_2(2k))}
                {\sigma\tau^2}
~~~

prime–multiplier pairs with $`q_{p,x}\ge\tau`$ and $`M_{p,x}<(1-\sigma)q_{p,x}`$, for $`0<\sigma<1`$. At every other pair passing the threshold, a **single integer factor** explains at least $`1-\sigma`$ of its collisions. The sum of the degrees of factors with $`q_A\ge(1-\sigma)\tau`$ is at most $`D/((1-\sigma)\tau)`$ because each word has total factor degree at most $`D`$. These estimates use the collision probability itself and apply simultaneously to all nonzero residues. At $`\tau=2^{-32k}`$, summing over $`k\le\eta m`$ costs $`O_\sigma((\log m) 2^{64\eta m})`$ pairs per bit interval. Choosing $`64\eta<\epsilon`$ absorbs these exceptions into the permitted $`O_\epsilon(X^\epsilon)`$ prime count.

For sufficiently small $`\eta`$ and $`\sigma=1/2`$, at a remaining eligible pair the explaining factor is nontorsion and has degree $`O(k)`$ and log Mahler measure $`O(k/m)`$. To check this, let $`\alpha`$ be any root of the factor. The proofs of (2) and (6) apply on the compact character group of the additive lattice $`\mathbb Z[\alpha]`$, since $`\alpha`$ is a unit and translates of exponents preserve dissociation. If $`q_A\ge2^{-32k-1}`$ at $`k\le m/4`$, (6) gives $`b_m(\alpha)=O(k)`$. The first $`\min(m,\deg\alpha)`$ powers are linearly independent over the rationals, so for small enough $`\eta`$ the degree is $`O(k)`$. A root of unity of conductor $`v`$ would have $`\mathrm{ord}_p(x)\mid v`$, $`v\le2\varphi(v)^2\le2m^2`$, and $`\deg\alpha=\varphi(v)\gg v/\log\log(3v)\gg m`$ by the stipulated order. This excludes it after reducing $`\eta`$. For a nontorsion unit the independent-powers estimate $`b_m(\alpha)\gg m\min(1,\log M(\alpha))`$ now gives the claimed measure bound. Thus (7) removes the contribution of coincidences assembled from different integer factors at the required scale. The frequencies of single nontorsion factors across these prime reductions are still uncontrolled. [Native rank estimate](../../research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md) · [Totient bound in the original prime criterion](https://arxiv.org/pdf/1810.13363#page=6)
