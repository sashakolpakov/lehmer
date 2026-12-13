# How long every first power of a Lehmer radical can have the same slow binary growth

Let $`P`$ be Lehmer's degree-ten polynomial, let $`\lambda>1`$ be its Salem root and let $`H=\ln\lambda`$. Write $`K_n(y)`$ for the cardinality of the sums with independent binary coefficients on $`1,y,\ldots,y^{n-1}`$. On the prime dyad $`X=2^n<p<2X`$ take $`T`$ to be the largest integer with
```math
 m=\mathrm{lcm}(1,\ldots,T)\le n/(\ln n)^2.
```
Here the condition is imposed on the least common multiple at each candidate integer. The prime number theorem gives $`T\sim\ln n`$ since the log least common multiple is the Chebyshev function $`\psi(T)\sim T`$. The number of primes in this dyad for which $`P(y^m)=0`$ has a solution in $`\mathbb F_p`$ has order of magnitude
```math
                     \frac{X}{\ln X\,\ln T}.                              \tag{1}
```

Fix $`C\ge1`$. After omitting $`o(X/(\ln X\ln T))`$ primes, **every** such solution has order greater than $`p^{1/2+1/\ln n}`$ and simultaneously, for $`1\le k\le n^C`$,
```math
 \ln K_n(y^k)
     = n\min\!\left(\frac{k}{\gcd(k,m)}H,\ln2\right)+
       \begin{cases}
          O((m/\gcd(k,m))\ln(2n)),& k/\gcd(k,m)\le4,
          \\ O_C(\ln(2n)),& k/\gcd(k,m)\ge5 .
       \end{cases}                                                        \tag{2}
```
For the first four possible quotients even the whole binary equality partition agrees with the characteristic-zero model. Thus every stride through $`T`$ has the original exponent $`H`$, uniformly up to $`o(1)`$ in the log count divided by $`n`$. At the first prime above $`T`$ the exponent reaches $`\ln2-o(1)`$. The first stride exceeding any fixed threshold in $`(H,\ln2)`$ is consequently $`(1+o(1))\ln n`$. This holds for several distinct thresholds on the same mark. For $`k\le n^C`$ every tested power retains order above $`\sqrt p`$.

The previously established fixed-list construction gives a positive prime density for every fixed length. Here the length grows with the prime, and (1) measures the cost for this family. The opposite case $`m=1`$ has the near-full exponent already at the fifth power. [Fixed lists on a radical line](reading-power-degrees-and-the-first-growth-threshold-from-ordinary-prime-sums.md#the-exact-threshold-for-controlling-individual-strides-by-joint-readings) · [The first five powers of an ordinary Lehmer root](the-first-five-powers-of-a-lehmer-root-at-a-density-of-primes.md)

## The finite-field support at each power

Let $`E=\mathbb Q(\lambda)`$ in its positive real embedding and choose $`\alpha=\lambda^{1/m}>0`$. The unit $`\lambda`$ is primitive in $`\mathcal O_E^\times/\mu(E)`$. Otherwise a unit of degree at most ten would have Mahler measure at most $`\sqrt\lambda`$, contrary to the exhaustive minimum through degree ten. For each $`u\mid m`$, the norm to $`E`$ of $`\lambda^{1/u}`$ shows its degree over $`E`$ is $`u`$. Indeed, if the degree is $`v`$, a unit of $`E`$ raised to the $`u`$th power equals $`\lambda^v`$. Primitivity forces $`u\mid v`$. It follows that $`P(Z^m)`$ is the minimal polynomial of $`\alpha`$ over the rationals. [Mossinghoff, Rhin and Wu, low-degree Mahler measures](https://doi.org/10.1080/10586458.2008.10128872)

Put $`g=\gcd(k,m)`$, $`a=k/g`$ and $`u=m/g`$. Then $`(\alpha^k)^u=\lambda^a`$. Bézout applied to $`a,u`$ gives $`E(\alpha^k)=E(\lambda^{1/u})`$, of degree $`u`$ over $`E`$. In the native binary word at $`\alpha^k`$ the $`u`$ residue classes of positions modulo $`u`$ are independent coordinates over $`E`$. They have lengths differing by at most one and their individual base is $`\lambda^a`$. For $`a\le4`$ this real number lies strictly between one and two. Its width-$`j`$ subset sums have gaps at most one and span $`(\lambda^{aj}-1)/(\lambda^a-1)`$, giving at least $`\lambda^{aj}`$ endpoints. A fixed-dimensional conjugate-box bound gives at most $`(C_0(j+1))^{10}\lambda^{aj}`$, with $`C_0`$ uniform for these four strides. Multiplying over the residue classes gives the first line of (2) in characteristic zero.

For $`a\le4`$ a nonzero native signed value in $`E(\lambda^{1/u})`$ has absolute norm at most
```math
                        n^{10u}\exp(anH).
```
Indeed at each embedding of $`E`$ the $`u`$ extensions have the same absolute value at $`\alpha^k`$, and their positive logs add to $`aH`$ over all places. The norm bound is below $`X`$ at large $`n`$, since $`4H<\ln2`$ and $`m\ln n=o(n)`$. A root $`y`$ specifies a specialization of the order $`\mathbb Z[\alpha]`$; extend its prime to the ring of integers and restrict to the subfield. No nonzero difference can vanish at this prime since $`p`$ would divide its norm. The modular and native partitions agree in both directions.

If $`a\ge5`$, the real base $`\lambda^a>2`$ has no nonidentical binary collision, because its largest differing power exceeds the sum of the smaller ones. The independent residue classes therefore give native injectivity for $`\alpha^k`$ even if $`\alpha^k`$ itself is close to one. For every nonzero difference word $`W`$ at width $`n`$,
```math
             \ln|N_{\mathbb Q(\alpha)/\mathbb Q}W(\alpha^k)|
                      \le 10m\ln n+nkH .
```
Every prime with $`W(y^k)=0`$ divides this nonzero integer and gives at most $`10m`$ roots of $`P(Z^m)`$. Sum over $`k\le n^C`$ with $`a\ge5`$ and average over differences of two independent fair binary words, omitting identical pairs. If $`u_n(z)`$ is the unconditioned fair collision probability this gives
```math
 \sum_{X\lt p<2X}\ \sum_{P(y^m)=0}\ \sum_{\substack{k\le n^C\\ a\ge5}}
              (u_n(y^k)-2^{-n})\le n^{O_C(1)} .
```
Outside $`O(X/n^2)`$ primes every excess is at most $`n^{B_C}/X`$ for a suitable constant $`B_C`$. Cauchy–Schwarz bounds the support from below by the reciprocal collision probability. This proves (2) at all the remaining strides and gives a negligible exception compared with (1).

## Lower bound for the number of primes

Embed the fixed field $`K=\mathbb Q(\sqrt\lambda)`$ into the reals using the positive root. Let $`K\cap\mathbb Q^{\rm ab}\subset\mathbb Q(\zeta_f)`$ for a fixed $`f`$ divisible by 24. For large $`n`$ we have $`f\mid m`$. In $`G=\mathrm{Gal}(K(\zeta_m)/K)\subset(\mathbb Z/m\mathbb Z)^\times`$ consider the residues
```math
                 z\equiv-1\pmod f,\qquad
                 z\not\equiv1\pmod q\quad(3\le q\le T,\ q\ {\rm prime}).
```
All these residues belong to $`G`$ because complex conjugation fixes the real cyclotomic intersection. Their fraction in $`G`$ is $`\asymp_K 1/\ln T`$ by the Chinese remainder theorem and Mertens' product: at primes $`q\nmid f`$ the factor is $`(q-2)/(q-1)`$. The ratio of this product to $`\prod_q(1-1/q)`$ over the same primes is bounded above and below because the local ratios are $`1-1/(q-1)^2`$. At prescribed primes of $`f`$ the residue condition leaves a fixed positive fraction.

Apply the abelian Thorner–Zaman theorem to $`K(\zeta_m)/K`$. The norms of the finite conductors of its characters are at most $`m^{[K:\mathbb Q]}`$. This follows because their Artin maps on ideals factor through the norm mod $`m`$, with real-place signs permitted. The relative error in Theorem 1.4 is therefore $`o(1)`$ uniformly on the dyad. An exceptional real character can enter with a sign. If its restriction to a local factor at $`q\nmid f`$ is nontrivial, it is the quadratic character mod $`q`$. Its mean over the allowed local residues is $`-1/(q-2)`$. These local factors are independent of the other conditions, and $`q\ge5`$, so the absolute mean sign on the allowed set is at most $`1/3`$. If all these local restrictions are trivial, the character factors through a fixed cyclotomic extension of $`K`$. Indeed the kernel above the residues congruent to one mod $`f`$ at the primes of $`f`$ has square subgroup containing all residues congruent to one mod $`2f`$ there. For odd primes the square map is bijective on principal units, and for two it maps $`1+2^v\mathbb Z_2`$ onto $`1+2^{v+1}\mathbb Z_2`$ for $`v\ge2`$. Thus the finite list of relevant characters has real zeros bounded away from one. The possible trivial character also belongs to that list.

Consequently the signed exceptional term can remove at most a fixed fraction of the allowed dyadic main term for large $`n`$. For detail, at the two endpoints sum the relative errors absolutely, using that each unsigned or signed main term is $`O(X/\ln X)`$ before multiplying by its class density. Subtraction leaves the ordinary dyadic prime main term $`\asymp X/\ln X`$; the exceptional dyadic logarithmic integral has derivative $`t^{\beta-1}/\ln t\le1/\ln t`$. The weighted aggregate over allowed classes is bounded below as asserted. The total count for the allowed degree-one primes of $`K`$ is $`\gg_K X/(\ln X\ln T)`$, because the $`O_K(\sqrt X)`$ prime ideals of larger residue degree are negligible. Divide by $`[K:\mathbb Q]`$ to count rational primes. [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3)

At such a rational prime the reduction $`x`$ of $`\lambda`$ is a square since $`\sqrt\lambda\in K`$. The residue restrictions give $`\gcd(p-1,m)=2`$. In the cyclic multiplicative group the image of the $`m`$th power map therefore equals the squares. Thus some $`y`$ satisfies $`y^m=x`$, proving the lower bound in (1).

## A matching upper bound using the odd prime factors of the exponent

Take $`z=(\ln n)/8`$ and let $`b`$ be the product of the odd primes at most $`z`$. Then $`b\mid m`$ and $`b=n^{1/8+o(1)}`$. Over $`E=\mathbb Q(\lambda)`$ use the finite Galois extension
```math
              L=E(\zeta_b,\lambda^{1/b}),\qquad F=E(\zeta_b).
```
The kernel over $`F`$ is the full cyclic translation group of order $`b`$. For every odd $`q\mid b`$ the positive $`q`$th root of $`\lambda`$ generates a real extension of $`E`$ of degree $`q`$, as above. This extension omits the nonreal roots of the same irreducible polynomial and so cannot lie in the abelian extension $`E\mathbb Q^{\rm ab}/E`$. That extension contains all roots of unity, so it contains no $`q`$th root at all. The subgroup of translations fixing $`F`$ has order $`h\mid b`$ and fixes $`(\lambda^{1/b})^h`$. If $`h<b`$ it would give a $`q`$th root in $`F`$ for a prime dividing $`b/h`$. Hence $`h=b`$. [Related Kummer calculation for Lehmer's line](the-exact-quadratic-excess-on-lehmers-entire-division-line.md)

For each $`z_0\in U=\mathrm{Gal}(F/E)`$ the lifts act on the $`b`$ radicals by $`j\mapsto z_0 j+c`$ with all $`c\bmod b`$ equally represented. A fraction $`1/\gcd(z_0-1,b)`$ fixes a radical. The fixed-point condition is a union of conjugacy classes. The subgroup $`U`$ has index at most ten in $`(\mathbb Z/b\mathbb Z)^\times`$. Positivity bounds its average by ten times the full-group average, which is exactly
```math
                 \prod_{q\mid b}(1-1/q)\ll 1/\ln z\ll 1/\ln T.
```
The local average is obtained from $`z_0=1\bmod q`$, when only one translation in $`q`$ fixes a radical; otherwise every translation has a fixed point.

We have $`[L:\mathbb Q]\le 10b^2`$ and $`\ln D_L\ll_E b^2\ln(2b)`$. For example the cyclotomic compositum has $`\ln D_F\ll_E b\ln(2b)`$ by the compositum discriminant bound. The relative discriminant of $`L/F`$ divides the discriminant ideal of $`Z^b-\lambda`$, which divides $`(b^b)`$ since $`\lambda`$ is a unit. Theorem 1.1 of Thorner–Zaman therefore applies uniformly: $`\ln X/\ln(D_L[L:\mathbb Q]^{[L:\mathbb Q]})\to\infty`$. For an upper bound the exceptional main term increases a conjugacy-class count by at most a factor two. Summing over the fixed-point classes bounds even the cumulative prime-ideal count through $`2X`$ by $`O(X/(\ln X\ln T))`$. Each rational prime admitting $`y`$ supplies a degree-one prime of $`E`$ with a $`b`$th root of $`\lambda`$ in its residue field for all large $`p`$, since $`b\mid m`$ and $`P`$ has fixed discriminant. Its Frobenius in $`L/E`$ fixes a radical. Ramified primes outside the fixed field discriminant divide $`b`$, and so are below the dyad. This proves the upper bound. [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=2)

## Orders of the multipliers

Discard all primes with a reduction of $`\lambda`$ of order at most $`Y=\sqrt X/\ln n`$. Each divides the nonzero norm of some $`\lambda^j-1`$ with $`j\le Y`$. The sum of the logs of these norms is $`O(Y^2)`$, so the number discarded is $`O(X/(\ln X(\ln n)^2))`$. For
```math
                         Z=(2X)^{1/2+1/\ln n}
```
the number of additional primes having a divisor of $`p-1`$ between $`Y`$ and $`Z`$ is $`O((X/\ln X)(\ln n)^{-\theta})`$ for an absolute $`\theta>0`$. Indeed $`v=\ln(Z/Y)/\ln Y\ll1/\ln n`$, and Ford's Theorems 1(v) and 6 give this bound. It is $`o(X/(\ln X\ln T))`$ since $`T\sim\ln n`$. At the remaining primes every possible $`y^m`$ has order greater than $`Z`$. The orders of $`y`$ are at least that large, and the order of $`y^k`$ loses at most the factor $`k\le n^C`$. [Ford's shifted-prime estimates](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf) · [Order sieve on the basic Lehmer family](the-first-five-powers-of-a-lehmer-root-at-a-density-of-primes.md#the-prime-density-and-the-multiplicative-order)

Equation (1) counts a specified algebraic family. Formula (2) shows that even above square-root order, testing all the first $`(1+o(1))\ln n`$ powers can leave the original rate unchanged on that family. A uniform positive lower bound over all high-order multipliers is still open.

## What the first logarithmically many powers detect at an arbitrary source

For a fixed nontorsion algebraic unit $`\beta`$ let
$`b(\beta)=\lim_{j\to\infty}j^{-1}\ln K_j(\beta)`$,
which exists by submultiplicativity. Let $`B=\inf_\beta b(\beta)`$. On the same dyads with the same $`T\sim\ln n`$ define
```math
 \mathcal P_n(b)=\{X\lt p<2X:\ \exists y\in\mathbb F_p^\times,       \ \mathrm{ord}_p(y)>p^{1/2+1/\ln n},       \ \max_{1\le k\le T}\ln K_n(y^k)\lt bn\}.
```
For every fixed $`b>B`$ one has $`|\mathcal P_n(b)|\gg_b X/(n\ln T)`$ on **every** sufficiently large dyad. For every fixed $`b\le B`$ one has $`|\mathcal P_n(b)|=o(X/(n\ln T))`$. In fact the latter side is $`O_A(X/n^A)`$ for every fixed $`A>0`$ and needs only the order bound $`2n^2`$. The constant $`B`$ is positive exactly when Lehmer's conjecture holds, by the native atom lower bound in terms of Mahler measure and the conjugate-box upper bound. The arithmetic alternatives quantify which scale of exceptional *primes* can be removed in the test of the original growth rate, even when every first stride is required to be slow. [Finite native bounds and the fixed-list threshold](reading-power-degrees-and-the-first-growth-threshold-from-ordinary-prime-sums.md)

Here is the moving radical construction for arbitrary $`\beta`$, including sources with no real embedding. Put $`E=\mathbb Q(\beta)`$ and choose compatible roots $`\beta^{1/j}`$ for all $`j`$ and compatible primitive $`j`$th roots of unity. The Galois action on the system has closed image
```math
                  G\subset\widehat{\mathbb Z}\rtimes\widehat{\mathbb Z}^{\times}
```
with multiplication by the cyclotomic character and translation on the exponents of the radicals. This image is open. Its cyclotomic projection has index at most $`[E:\mathbb Q]`$. Over $`E_c=E\mathbb Q^{\rm ab}`$ the image at level $`j`$ consists of a subgroup of the translations, of some order $`e_j\mid j`$. Its fixed elements include $`(\beta^{1/j})^{e_j}`$, a nontorsion element of $`E_c`$ of height $`(e_j/j)h(\beta)`$. The positive height lower bound in abelian extensions of the fixed field $`E`$ therefore bounds $`j/e_j`$ uniformly in $`j`$. Compactness, or the nested projection along factorial levels, shows that the full translation kernel has finite index in $`\widehat{\mathbb Z}`$. The total index is the product of the two indices and is finite. Since the image is compact and closed, it is open. [Amoroso and Zannier, Theorem 1.1](https://iris.unito.it/retrieve/5b05af7c-a919-4761-8619-e3353b682320/AbelianoLMS2.pdf#page=2)

Choose $`f`$ divisible by 24 such that $`G`$ contains the entire principal congruence subgroup modulo $`f`$ of this affine group. Take the fixed field of definition $`K_0=E(\beta^{1/f})`$. Its cyclotomic image contains every $`a\equiv1\pmod f`$: the affine element with multiplication $`a`$ and zero translation lifts to an element of the absolute Galois group of $`E`$ and fixes $`\beta^{1/f}`$. Thus every cyclotomic residue of the following form occurs over $`K_0`$:
```math
              z\equiv1+f\pmod {f^2},\qquad
              z\not\equiv1\pmod q
                      \quad(3\le q\le T,\ q\nmid f,\ q\ {\rm prime}) .
```
Here $`f^2\mid m`$ for all large $`n`$. These classes have proportion $`\asymp_{\beta}1/\ln T`$ and satisfy $`\gcd(z-1,m)=f`$. The preceding abelian Chebotarev proof applies verbatim to their degree-one primes in $`K_0`$: at an unprescribed prime the same mean-sign bound holds, and the fixed local condition now has modulus $`f^2`$. The fixed-character exception only requires the fixed modulus $`2f^2`$. At each resulting rational prime the reduction $`x`$ of $`\beta`$ is an $`f`$th power, hence $`x=y^m`$ for some $`y`$. The fixed-source norm sieve and Ford's divisor estimate above still allow $`\mathrm{ord}_p(y)>p^{1/2+1/\ln n}`$.

This gives the lower half of (1) with $`P`$ replaced by the minimal polynomial of **any** fixed nontorsion unit. The upper half also holds: at the shorter squarefree level used above, the affine image has bounded index depending only on $`\beta`$. The fraction of elements fixing a radical is therefore at most that index times the full affine-group fraction $`\prod_{q\mid b'}(1-1/q)`$, with $`b'`$ the odd squarefree level. The same discriminant bound holds with a constant depending on $`E`$. If the degree $`e`$ over the cyclotomic field is below $`b'`$, use the binomial $`Z^e-(\beta^{1/b'})^e`$ over that field. Its constant coefficient lies in the field and is a unit by the cyclic translation action. Thus the relative discriminant divides $`(e^e)`$. This supplies the required $`O_E((b')^2\ln(2b'))`$ logarithmic discriminant bound.

At any such prime each $`k\le T`$ divides $`m`$. The $`u=m/k`$ classes of positions in the word at $`y^k`$ give at most the product of the $`u`$ support counts at $`\beta`$ of lengths $`\lfloor n/u\rfloor`$ or $`\lceil n/u\rceil`$, simply by reduction and addition. All these lengths tend to infinity uniformly since $`n/m\ge(\ln n)^2`$. Thus $`n^{-1}\ln K_n(y^k)\le b(\beta)+o_\beta(1)`$ simultaneously for all $`k\le T`$. Choose $`\beta`$ with $`b(\beta)<b`$ to prove the asserted lower bound for $`\mathcal P_n(b)`$.

For the converse $`B\le\ln\lambda<(\ln2)/2`$. If a mark contributes for $`b\le B`$ then $`K_n(y)<e^{Bn}`$ lies exponentially below $`\sqrt p`$. By exact square-root transfer it has the complete partition of a nontorsion algebraic unit at width $`n`$ except on $`O_A(X/n^A)`$ primes. The quantitative exception follows from that proof: increase the polynomial Markov threshold for the dyadic resultant charge to leave at most $`X/n^A`$ primes, adjusting the polynomial saving in the square-root cutoff. The separate deterministic exclusion of primes dividing a nonzero native signed value in the low-measure catalogue is $`\exp((1/10+(\ln3)/2+o(1))n)`$, which is $`o(X/n^A)`$ for every fixed $`A`$. The original exponential margin absorbs the adjusted cutoff. For a transferred unit, submultiplicativity gives $`n^{-1}\ln K_n(\beta)\ge b(\beta)\ge B`$, excluding a contribution. [Exact square-root transfer and its quantitative exceptional set](reading-power-degrees-and-the-first-growth-threshold-from-ordinary-prime-sums.md#exact-recovery-at-the-square-root-size)
