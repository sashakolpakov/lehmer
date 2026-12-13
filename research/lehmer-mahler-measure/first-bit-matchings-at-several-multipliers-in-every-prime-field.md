# First-bit matchings at several multipliers in every prime field

Fix $`c>0`$, let $`n=\lfloor c\log p\rfloor`$, and evaluate the **same** binary word $`W(T)=\sum_{j<n}w_jT^j`$ at a set $`U\subset\mathbb F_p^\times`$. Write $`\tau_n(U)`$ for the minimum fraction of the cube left unmatched when each pair must have opposite first bits and agree at every point of $`U`$. The optimal first-bit guessing probability is $`(1+\tau_n(U))/2`$. Call a multiplier eligible if $`\varphi(\mathop{\mathrm{ord}}_p x)\ge n`$.

**Every-prime criterion.** Lehmer's conjecture is equivalent to the existence of $`\epsilon>0`$ such that, for every sufficiently large prime, every set of
```math
              k_p=1+\left\lfloor\frac{(n-1)\log n}{\log p}\right\rfloor
                      =O_c(\log\log p)
```
distinct eligible multipliers satisfies $`\tau_n(U)\ge\epsilon`$. This holds for each fixed $`c>0`$. The same equivalence holds if eligibility instead requires order at least $`(\log_2p)^2`$.

If Lehmer fails, for every fixed $`\epsilon>0`$ each sufficiently large dyad $`(X,2X]`$ contains
```math
           \gg_{c,\epsilon}\frac{X(\log\log X)^2}{(\log X)^3}
```
primes with a **single** matching leaving less than $`\epsilon`$ unmatched at $`\gg_{c,\epsilon}\log p/\log\log p`$ eligible multipliers. This lower count allows the proportion of these primes to tend to zero. [First-bit matching and native entropy](reading-the-first-bit-of-a-geometric-subset-sum.md) · [Separate matchings at individual multipliers](counting-multipliers-with-nearly-perfect-first-bit-matchings.md).

## How many coordinates can escape the rational gcd?

Take a nonempty matching, and let $`\tau`$ be its unmatched fraction. Orient each difference polynomial to be monic. It has constant term $`\pm1`$. Let $`m\le n-1`$ be the maximum degree, and let $`G\in\mathbb Z[T]`$ be the monic gcd of all these polynomials, with $`d=\deg G`$. It has constant term $`\pm1`$, including when $`G=1`$. Put all monomial shifts of the polynomials of resulting degree less than $`2m`$ into a matrix of $`2m`$ integer coefficient columns. Its rational rank is $`2m-d`$. Indeed, after dividing by $`G`$, take a maximal-degree cofactor and a rational linear combination of the cofactors with the same degree that avoids every root of the first. Their Sylvester shifts span all degrees below $`2(m-d)`$. Further shifts of the first supply every remaining degree below $`2m-d`$. If $`m=d`$, shifts of a constant cofactor suffice. [Shift-matrix rank proof](how-many-bits-a-first-bit-matching-must-change.md#transfer-at-prime-field-multipliers).

For $`t=|\{x\in U:G(x)\ne0\bmod p\}|`$, every row modulo $`p`$ is divisible by $`G\prod_{x\in U:\,G(x)\ne0}(T-x)`$. Thus the rank drops by at least $`t`$. Every maximal minor is divisible by $`p^t`$, by Smith normal form. If every difference has at most $`s`$ nonzero coefficients, Hadamard's inequality on a nonzero maximal minor gives
```math
             t\log p\le (m-d/2)\log s\le(n-1)\log n.                 \tag{1}
```
This counts all escaping coordinates together at one prime. If $`|U|\ge k_p`$, some coordinate is a reduced root of $`G`$. An eligible one cannot come from a cyclotomic factor $`\Phi_j`$. Indeed $`\varphi(j)\le d<n<p-1`$ excludes $`p\mid j`$, so a reduced root has order precisely $`j`$. The alternative lower bound $`(\log_2p)^2`$ on the order likewise suffices for each fixed $`c`$, since $`\varphi(j)\gg j/\log\log(3j)`$.

Every pair agrees in $`\mathbb Q[T]/(G)`$. The variance estimate for the contracting subspace in this quotient, including repeated factors, yields
```math
            \tau\ge\sqrt{\frac{M(G)^2-1}{M(G)^2+2}}.                 \tag{2}
```
When $`M(G)=1`$ the bound is zero. When $`G`$ has a nontorsion root, Lehmer gives a uniform lower bound greater than one for its Mahler measure, proving the forward direction. Unconditionally, Dobrowolski gives $`\tau_n(U)\gg(\log\log n/\log n)^{3/2}`$ above the same coordinate threshold as $`n\to\infty`$. [Proof of the variance bound](how-many-bits-a-first-bit-matching-must-change.md#arbitrary-compositions-of-short-rules) · [Dobrowolski's measure bound](https://doi.org/10.4064/aa-34-4-391-401).

There is also a bound on the total number of coordinates of a given shared matching. For $`0<d<n`$ the finite-window power-basis estimate gives
```math
       d\log2\le n\log\frac{1+2\tau^2}{1-\tau^2},\qquad |U|\le d+t .
```
Its proof uses the cyclic multiplication matrix of the monic unit polynomial, determinant of modulus one, and the eigenvalues counted with multiplicity. The determinant estimate by Schur triangulation and Cauchy–Binet applies equally to this $`G`$. For $`d=0`$ only (1) is needed. [Finite-window determinant estimate (3)–(4)](counting-multipliers-with-nearly-perfect-first-bit-matchings.md#counting-the-native-factors).

## Exactly how many scalar matches are private?

For $`x\in U`$, the smallest fraction of cube words paired by an optimal scalar matching at $`x`$ on an edge that fails somewhere in $`U`$ equals
```math
                         \tau_n(U)-\tau_n(\{x\}).
```
Removing those edges leaves a joint matching and proves the lower bound. For equality, take a maximum joint matching. In each scalar value class it removed equal numbers of words from the two first-bit halves. Every remaining opposite pair in that class is available, so extending it independently in each class gives a scalar maximum. One may use the same joint matching in these extensions for all $`x\in U`$.

## Evaluating a complete set of power preimages

Suppose $`b\mid p-1`$ and every $`u\in U`$ is a $`b`$th power. Let $`Y=\{y\in\mathbb F_p:y^b\in U\}`$. Split the word by exponent modulo $`b`$ as $`W(T)=\sum_{r=0}^{b-1}T^r W_r(T^b)`$. Choose one $`y`$ with $`y^b=u`$ for each $`u`$. The $`b`$ observations $`W(\zeta y)`$, $`\zeta^b=1`$, are the invertible finite Fourier transform of $`(y^rW_r(u))_{r<b}`$. Consequently the joint observation at $`Y`$ recovers precisely the observations of the $`b`$ subwords at $`U`$. These subwords have independent bits, and only $`W_0`$ contains the marked bit. At every width,
```math
                   \tau_n(Y)=\tau_{\lceil n/b\rceil}(U).             \tag{3}
```
For example, modulo $`19`$ the cube roots of $`8`$ are $`2,3,14`$. At width $`11`$ their joint unmatched fraction is $`1/2`$ and each scalar fraction is $`1/512`$. For (3), the three tail weights at the reduced width $`4`$ are $`8,7,-1`$. For the scalar counts, start the tail histogram at the point mass at zero and update $`h(t)\gets h(t)+h(t-x^j)`$ for $`1\le j\le10`$, using the old histogram on the right. The maximum number of pairs is $`\sum_t\min(h(t),h(t-1))`$.

## Many split preimages in each large dyad

Fix a nontorsion algebraic unit $`\alpha`$ and a fixed Galois number field $`K/\mathbb Q`$ containing it. There is a constant $`a_K>0`$ small enough that for
```math
         \frac{a_K\log X}{2\log\log X}\lt b=2^j
                      \le\frac{a_K\log X}{\log\log X}
```
at least $`\gg_K X/(b^2\log X)`$ rational primes in $`(X,2X]`$ admit a reduction $`x_0`$ of $`\alpha`$ with all $`b`$ distinct roots of $`T^b-x_0`$ in $`\mathbb F_p`$.

Choose $`\gamma^b=\alpha`$, put $`E=K(\gamma)`$ and $`L=E(\zeta_b)`$. Over $`K`$, $`L`$ is the splitting field of $`T^b-\alpha`$, and $`[L:K]\le b\varphi(b)`$. The subgroup $`\mathop{\mathrm{Gal}}(L/E)`$ is abelian. The successive square roots from $`K`$ to $`E`$ form a tower of extensions of degree one or two. At a nontrivial step the relative discriminant divides $`(4)`$ since the radicand is a unit. Thus $`[E:\mathbb Q]\ll_K b`$, $`\log|\Delta_E|\ll_K b\log(2b)`$, and only $`2`$ and the primes ramified in $`K`$ can ramify in $`L/\mathbb Q`$. The characters of $`\mathop{\mathrm{Gal}}(L/E)`$ extend to Dirichlet characters modulo $`b`$ and are pulled back by the ideal norm of $`E`$. Their finite conductors divide $`b\mathcal O_E`$, so the maximal conductor norm $`Q`$ satisfies $`\log Q\ll_K b\log(2b)`$. [Cyclotomic conductor bound for power preimages](how-many-exceptional-multipliers-come-from-power-preimages.md#the-prime-mean-through-every-fixed-power-of-the-logarithm).

Apply Thorner–Zaman to $`L/K`$ with identity conjugacy class and the abelian subgroup above. Write $`\mathcal L=\log(|\Delta_E|Q[E:\mathbb Q]^{[E:\mathbb Q]})\ll_K b\log(2b)`$. The main term at $`u=X,2X`$ is $`\mathrm{Li}(u)/[L:K]`$ with a possible subtraction of $`\mathrm{Li}(u^\beta)/[L:K]`$ for a real exceptional character. The relative error on the resulting main term is
```math
       O\!\left(\exp(-c_1\log u/\mathcal L)
                   +\exp(-c_1\sqrt{\log u/[E:\mathbb Q]})\right)
```
once $`\log u\ge c_2\mathcal L`$, with positive absolute constants. [Thorner–Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3).

The possible zero belongs to $`\zeta_{E'}`$ for $`E'=E`$ or a quadratic subextension of $`L/E`$. In the quadratic case the conductor–discriminant formula gives $`|\Delta_{E'}|\le|\Delta_E|^2 Q`$. In both cases $`E'`$ is almost normal over $`\mathbb Q`$, by adjoining it to the normal tower through $`K`$ and the successive square roots. Stark's descent would send a zero with $`1-\beta\le1/(16\log|\Delta_{E'}|)`$ to a quadratic subfield of $`E'`$. Only finitely many rational quadratic fields ramify solely in the fixed set of primes above. Their zeta functions are all nonzero on some fixed real interval immediately to the left of one. Consequently $`1-\beta\gg_K1/(b\log(2b))`$ whenever the exceptional term occurs. [Stark, Lemma 10](https://doi.org/10.1007/BF01405166) · [Wong, Section 2, with the constant 16](https://www.math.nsysu.edu.tw/~pjwong/stuff/StarkGBS.pdf#page=4).

Choose $`a_K`$ sufficiently small. At both endpoints the relative error is less than $`1/50`$ for all large $`X`$, and the possible ratio $`\mathrm{Li}(u^\beta)/\mathrm{Li}(u)`$ is also less than $`1/50`$, by the lower bound on $`(1-\beta)\log u`$. Thus the count at either endpoint lies between $`0.9`$ and $`1.1`$ times $`\mathrm{Li}(u)/[L:K]`$. Subtracting at the two endpoints gives $`\gg X/([L:K]\log X)`$ split prime ideals of $`K`$ since $`\mathrm{Li}(2X)/\mathrm{Li}(X)\to2`$. Prime ideals of residue degree at least two contribute $`O_K(\sqrt X)`$, and each rational prime accounts for at most $`[K:\mathbb Q]`$ degree-one ideals. At a remaining prime the reduction of $`\gamma`$ and all $`b`$th roots of unity lie in $`\mathbb F_p`$. This proves the dyadic count.

We may impose $`\mathop{\mathrm{ord}}_p(x_0)>2\max(n^2,(\log_2p)^2)`$. Primes failing this at a reduced root divide the product of $`|N_{K/\mathbb Q}(\alpha^i-1)|`$ for $`i\ll_c(\log X)^2`$. Its logarithm is $`O_{K,\alpha,c}((\log X)^4)`$, so the deletion is negligible. Every preimage has at least that order and is eligible, using $`\varphi(j)\ge\sqrt{j/2}`$.

Finally the width $`q=\lceil n/b\rceil`$ tends to infinity and is $`O_{K,c}(\log\log X)`$. At every one of these primes the word partition at $`x_0`$ for width $`q`$ is the native partition at $`\alpha`$. A nonzero native word difference has nonzero integer norm of absolute value at most $`q^{[K:\mathbb Q]}M(\alpha)^{q[K:\mathbb Q(\alpha)]}<p`$ for all large $`X`$, so its reduction cannot vanish. By (3) the joint unmatched fraction therefore tends to $`\tau_\infty(\alpha)`$. If Lehmer fails, choose a fixed unit with $`\tau_\infty(\alpha)<\epsilon`$, which exists by the native first-bit estimate. The $`b`$ preimages eventually outnumber $`k_p`$, and any $`k_p`$ of them admit the same matching. This proves the converse and the stated lower count. [Limiting native first-bit estimate (2)](reading-the-first-bit-of-a-geometric-subset-sum.md).

## The full collision partition and the smallest joint support

Write $`S_n(U)`$ for the set of joint values of all binary words at $`U`$, with $`S_j(\alpha)`$ denoting the ordinary support at an algebraic unit. If $`|S_n(U)|<2^n`$, form $`G`$ from **all** nonzero differences between words having the same joint value, allowing either first bit. Trim the initial power of $`T`$ and make each polynomial monic before taking the gcd. All multipliers are nonzero and $`G(0)=\pm1`$, so trimming preserves vanishing at the multipliers and divisibility by $`G`$. The matrix proof of (1) gives
```math
    E=\{x\in U:G(x)\ne0\bmod p\},\qquad
    |E|\le\left\lfloor (n-1)\log n/\log p\right\rfloor .
```
Two words have the same joint value precisely when they agree in $`\mathbb Q[T]/(G)`$ and at every point of $`E`$. Indeed a joint collision is divisible by $`G`$ by construction. Conversely a difference divisible by this monic integer polynomial vanishes at every reduced root of $`G`$ in $`U`$, and the evaluations at $`E`$ check the remaining coordinates.

Let $`h_*=\inf_\alpha h(\alpha)`$ over nontorsion algebraic units, where $`h(\alpha)=\inf_{j\ge1}j^{-1}\log|S_j(\alpha)|`$. This infimum over lengths is the limit by submultiplicativity of the support sizes. At the full logarithmic length and the coordinate threshold $`k_p`$ above,
```math
 \liminf_{\substack{p\to\infty\\p\ \mathrm{prime}}}
 \ \min_{\substack{|U|=k_p\\ U\ \mathrm{eligible}}}
 \frac{\log|S_n(U)|}{n}=h_* .                                         \tag{4}
```
The lower bound holds separately at every sufficiently large prime. When there is a collision, some eligible coordinate in $`U\setminus E`$ comes from a noncyclotomic factor of $`G`$. Projection to a root $`\alpha`$ of that factor gives $`|S_n(U)|\ge|S_n(\alpha)|\ge e^{nh_*}`$. The collision-free case gives $`2^n`$.

For the upper bound take the complete preimage set $`Y`$ above a single reduced source $`x_0`$ in the dyadic construction. Writing $`n=b\ell+r`$, $`0\le r<b`$, Fourier inversion and the disjoint digit classes give the exact product
```math
 |S_n(Y)|=|S_{\ell+1}(x_0)|^r\,|S_\ell(x_0)|^{b-r}.
```
The two short supports agree with those at the fixed native unit $`\alpha`$ by the norm estimate above, and $`\ell\to\infty`$. The normalized log of the product tends to $`h(\alpha)`$. Projecting to any $`k_p`$ of the $`b`$ coordinates can only decrease support. Now take the infimum over fixed sources to obtain (4).

In particular, for any fixed $`c>0`$, Lehmer is equivalent to a lower bound $`|S_n(U)|\ge e^{\eta n}`$ with a fixed $`\eta>0`$ for all such sets at every sufficiently large prime. Under Lehmer the native largest-fiber bound gives $`h_*>0`$. If Lehmer fails, the lattice count $`h(\alpha)\le\log M(\alpha)`$ gives sources of arbitrarily small rate. Each chosen source supplies the dyadic count above with all $`b`$ coordinates simultaneously. [Native largest-fiber bound](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Lattice support bound](reading-the-first-bit-of-a-geometric-subset-sum.md#the-first-sign-and-its-linear-predictor).
