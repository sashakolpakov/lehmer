# The last shifted power that can return to a small ordinary binary set

Put $`n=\lfloor\log_2p\rfloor`$ and $`S_n(x)=\{\sum_{i<n}b_i x^i:b_i\in\{0,1\}\}`$ in the prime field. There are an absolute constant $`A`$ and a set of primes of relative natural density one on which the following holds at every sufficiently large prime. Choose any $`x\in\mathbb F_p^\times`$ and sign $`\epsilon=\pm1`$ for which $`\epsilon x`$ has order different from two and three. If $`(1+\epsilon x)^j`$ belongs to $`S_n(x)`$ for **one** integer $`j`$ with

```math
        n+4\ \le\ 3j,\qquad
        j\ \le\ p^{1/4}\exp\!\left(-A\frac{\ln p}{\ln\ln p}\right),
```

then

```math
              |S_n(x)|>D(p),\qquad D(p)=\frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p}.
```

For larger exponents the same argument gives the simultaneous bound

```math
      |S_n(x)|>\min\left(D(p),\,\frac{p}{j^2}
                    \exp\!\left(-A\frac{\ln p}{\ln\ln p}\right)\right)
                  \qquad (3j\ge n+4)
```

whenever that power returns. In particular a return with $`3j\ge n+4`$ and $`j\le p^{1/2-\delta}`$, at one of the allowed oriented orders, forces at least $`p^{\min(1/2,2\delta)-o(1)}`$ original subset sums for fixed $`0<\delta<1/2`$.

There is also a classification just below this cutoff. Choose $`\epsilon=\pm1`$ with $`\epsilon x`$ of order different from two and three. If $`|S_n(x)|\le D(p)`$ and $`(1+\epsilon x)^j\in S_n(x)`$ with $`j\ge331n/1000`$ and the displayed upper cutoff $`p^{1/4}\exp(-A\ln p/\ln\ln p)`$, then $`\epsilon x`$ is a root of $`T^3-T-1`$ in the field.

The lower cutoff is exact at the integer level. Let $`\theta`$ be the positive root of $`T^3-T-1`$. At reductions $`x`$ of this unit, $`(1+x)^j=x^{3j}`$. All exponents $`k=3j<n`$ are original sites. For $`n\le k\le n+3`$, the identity $`\theta^8=1+\theta+\theta^2+\theta^3+\theta^4`$ expresses $`x^k`$ using the five sites with exponents $`k-8,\dots,k-4`$. Hence every $`3j\le n+3`$ gives an actual original subset sum for $`n\ge8`$. On a set of primes of density $`2/3`$ up to a density-zero deletion there are such roots of order greater than $`n^2`$, and $`|S_n(x)|\asymp\theta^n<D(p)`$. This proves sharpness prime by prime at the last allowed integer exponent on that family. [Plastic-number reductions and ordinary supports](short-multiplicative-relations-between-two-bit-sums-force-ordinary-binary-growth.md#an-explicit-exponent-for-a-relation-between-the-first-two-sums)

## The density of primes at the two consecutive exponents

Let $`j_*=\lfloor(n+3)/3\rfloor`$. Count the residues $`x`$ of order greater than $`n^2`$ satisfying $`|S_n(x)|\le D(p)`$ and $`(1+x)^{j_*}\in S_n(x)`$. Outside a density-zero set this count is exactly the number of roots of $`T^3-T-1`$ modulo $`p`$. Indeed $`j_*\ge331n/1000`$ for large $`n`$, and every cubic root qualifies by the identity and order bound above. The cubic is irreducible over the rationals and its discriminant is $`-23`$, so its Galois group is $`S_3`$. Chebotarev gives limiting probabilities $`1/3,1/2,1/6`$ of counts zero, one and three, respectively, by counting fixed points of the six permutations. At $`j_*+1`$ the count is zero on a density-one set of primes. In particular the density of primes admitting even one such multiplier goes from $`2/3`$ to zero across this single increment. Equivalently, conditional on a return at $`j_*`$, the sharp lower exponent for the original support is $`\log_2\theta=0.405685\ldots`$. At $`j_*+1`$ the lower exponent is at least $`1/2-o(1)`$. [Splitting and large order at the cubic](short-multiplicative-relations-between-two-bit-sums-force-ordinary-binary-growth.md#an-explicit-exponent-for-a-relation-between-the-first-two-sums)

## Bounding the Mahler measure at small original support

Work on $`X<p\le2X`$ and put $`L=\ln X`$. There are at most two binary widths. If $`Y=|S_n(x)|\le D(p)`$, the collision probability is at least $`1/D(p)`$. Outside $`O(X/(L\ln L))`$ primes the averaged resultant bound supplies a monic irreducible polynomial $`P`$, of degree $`d<n`$, vanishing at $`x`$ modulo $`p`$, whose root $`\alpha`$ is an algebraic unit with native collision probability at least $`1/(2D(p))`$. Cyclotomic labels are retained. The Gaussian bound on that native probability is

```math
     2^{-n}\vartheta\big(M(\alpha)^2\ln2\big)^n,\qquad
         \vartheta(v)=\sum_{k\in\mathbb Z}e^{-vk^2}.
```

In particular $`M(\alpha)<b_0=38/25`$ for sufficiently large $`X`$. Indeed $`b=203/1000>2^{-(38/25)^2}`$ and $`[1+2(b+b^4/(1-b^5))]^2<2`$, both by rational arithmetic after powering. Thus at $`M\ge b_0`$ the collision probability is exponentially smaller than $`2^{-n/2}`$. The bounded-measure census gives a single list of at most $`\exp(C L/\ln L)`$ eligible polynomials on the dyad. [Averaged inverse](../../solved-conjectures/research/lehmer-mahler-measure/an-averaged-resultant-bound-for-full-length-prime-field-collisions.md) · [Gaussian inequality (1)](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md) · [Census](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

We can further assume $`|S_n(\alpha)|\le2Y\le2D(2X)`$. Choose one word per distinct native value and take a uniform independent pair of these representatives. A distinct pair has a nonzero difference norm whose logarithm is at most $`d\ln n+(n-1)\ln b_0`$. Averaging the prime divisors over pairs bounds the total excess of modular collision over native equality probability by $`O(n\ln n)`$ for each label and width, counting at most $`d`$ roots per prime. If a marked root has $`Y\le D(p)`$ but the native support exceeds $`2Y`$, the excess there is at least $`1/(2D(2X))`$ by Cauchy–Schwarz. Removing the primes of all such marks across the list costs $`D(2X)\exp(O(L/\ln L))=o(X/L)`$. The argument needs this upper bound on the native support and allows different native representatives to coincide at the prime. [Representative comparison](the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#the-sharp-ordinary-support-bound-on-a-density-one-set-of-primes)

## When a power can be a native binary word

Suppose $`(1+z)^j=W(z)`$, with $`z=\alpha`$ or $`-\alpha`$ and $`W`$ a polynomial of degree below $`n`$ with coefficients of modulus at most one. For the minus sign substitute $`-\alpha`$ and change the signs of the odd coefficients of the original word. First suppose $`z`$ is a root of unity. Its order cannot be two or three, since its reduction would then have that order for $`p>3`$. At order one use $`w=1`$. At any order $`t\ge4`$ use its conjugate $`w=\exp(2\pi i/t)`$. In either case $`|1+w|\ge\sqrt2`$ and $`|W(w)|\le n`$, excluding a return at $`j\ge331n/1000`$ for large $`n`$, or at $`j\ge t_0n`$ for any fixed $`t_0>0`$. The excluded residue orders do give counterexamples. At $`\epsilon x=-1`$ the shifted power is zero. At $`\epsilon x`$ of order three, $`1+\epsilon x=-(\epsilon x)^2`$; its powers are represented by the original sites or by sums of two of them, using the vanishing sum of the three cube roots. For $`x`$ of order dividing six, the original support has size $`O(n^2)`$ by the rank-two cyclotomic lattice (and size $`O(n)`$ for order one or two).

For a nontorsion $`z`$, write $`H=\ln M(z)<\ln b_0`$ and $`h`$ for absolute logarithmic Weil height. We have

```math
    j h(1+z)\le\ln n+(n-1)H/d,\qquad
    h(1+z)\ge\tfrac12\ln\varphi-H/d,\qquad \varphi=(1+\sqrt5)/2.
```

The first inequality follows by evaluating the polynomial at all embeddings. The second is the Beukers–Zagier inequality on $`-z,1+z`$ of sum one. Their inverses could sum to one only if $`z^2+z+1=0`$, which is excluded. For $`d\ge7`$ and $`r=331/1000`$ we have $`(1+r)H/d<r(\ln\varphi)/2`$ with absolute slack, since $`b_0^{2662}<(1618/1000)^{2317}<\varphi^{2317}`$. Thus $`j\ge r n`$ is impossible for all sufficiently large $`n`$, uniformly in $`d`$. More generally, for any fixed $`t>0`$ and $`j\ge tn`$, the height inequalities force $`d\le (1+t)\ln b_0/(t(\ln\varphi)/2-(\ln n)/n)`$. Consequently for each such $`t`$ the small-support marks with a return in the tested range come from a finite, effectively enumerable list, independent of $`p`$. [Beukers and Zagier, Corollary 2.1](https://webspace.science.uu.nl/~beuke106/heights.pdf#page=3)

In degrees up to six, every nontorsion algebraic unit of measure at most $`b_0`$, except the roots of $`T^3-T-1`$ and $`T^3+T+1`$, has a conjugate $`w`$ with

```math
                    |1+w|^3>\max(1,|w|^{10}).
```

The finite certificate enumerates monic unit polynomials by Newton identities. For degree $`d`$, the power sums at exponent $`k`$ have modulus at most $`d-2+b_0^k+b_0^{-k}`$. This follows by concentrating the positive and negative log radii separately using convexity and the unit norm. The same bound applies to the inverse polynomial. The coefficient of index $`i`$ after $`r`$ Graeffe steps has modulus at most $`\binom di b_0^{2^r}`$. These are necessary conditions, so discarding failures preserves every eligible irreducible. The verifier removes multiples of smaller candidates, checks cyclotomic candidates by divisibility into $`T^k-1`$ through $`k=72`$, and isolates roots of each remaining polynomial in rational intervals or complex rectangles. It checks the strict displayed inequality by using a lower bound on the left and an upper bound on the right, both in squared modulus. For each witness $`|1+w|^j>n\max(1,|w|)^{n-1}`$ for $`j\ge3n/10`$ and sufficiently large $`n`$. There are finitely many witnesses. [Reproduce the exact root certificates](verify_shifted_power_return_threshold.py) · [Newton and Graeffe enumeration](verify_low_degree_binary_support.py)

At a root of $`T^3+T+1`$, the signed-trinomial support theorem gives at least $`M(z)^n`$ native binary sums. The unique real root is $`-s`$ with $`s^3+s=1`$, so $`s<1/\sqrt2`$ and the conjugate pair outside the unit disk gives $`M(z)=1/s>\sqrt2`$. This violates the native support cutoff $`2D(2X)`$ for large $`X`$. Passing from $`z`$ to $`-z`$ preserves ordinary support size by complementing the odd-index bits and translating. [Signed-trinomial support theorem](../../solved-conjectures/research/lehmer-mahler-measure/why-signed-trinomials-attain-the-mahler-rate-for-binary-sums.md)

At a root of $`T^3-T-1`$, evaluate the word equality at the positive conjugate $`\theta`$. Its left side is $`\theta^{3j}`$ and the right side has absolute value at most $`(\theta^n-1)/(\theta-1)<\theta^{n+4}`$, since $`(\theta-1)\theta^4=1`$. This excludes precisely the claimed range $`3j\ge n+4`$.

## Simultaneous reduction of all the target powers

For each remaining label and width, use the at most $`2D(2X)`$ original binary representatives chosen above. If some original word represents $`(1\pm x)^j`$, the representative of its native value does so as well. Test all positive $`j\le J`$, omitting comparisons that already agree in the number field. Each remaining difference $`(1\pm\alpha)^j-W(\alpha)`$ has nonzero absolute norm with logarithm at most

```math
       d\big(\ln(n+1)+j\ln2\big)+\max(n,j)H .
```

Every dyadic prime where the equality holds divides this nonzero integer. Summing its logarithm divided by $`L`$, through $`j\le J`$ and over signs, labels, widths and representatives, removes at most

```math
       D(2X)\,(1+J)^2(1+L)^{O(1)}\exp(C L/\ln L)
```

primes. For $`J=X^{1/4}\exp(-A_0L/\ln L)`$ with sufficiently large $`A_0`$, this is $`o(X/L)`$. More precisely write $`U=|S_n(\alpha)|`$ for this label and width. For a budget $`V=X\exp(-A_0L/\ln L)`$ test precisely $`j\le(2V/U)^{1/2}`$. There are $`U`$ representatives, so the total norm cost over these indices is $`O(V(1+L)^{O(1)})`$ per label, also when there are no tested indices. Since $`U\le2Y`$, every test with $`j^2Y\le V`$ is covered. Summing this sharper cost over labels again excludes $`o(X/L)`$ primes. Enlarging the constants passes from $`X`$ to $`p`$. At every remaining mark the equality holds at its native label. The preceding section rules it out whenever $`3j\ge n+4`$, and classifies the possible labels when $`j\ge331n/1000`$. Summing the exceptional counts over successive dyads proves the claims.
