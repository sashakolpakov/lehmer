# Detecting the first short relation under powers of a slow prime multiplier

At an odd prime $`p`$ put $`n=\lfloor\log_2p\rfloor`$. Let $`S_n(y)`$ be the ordinary subset sums of $`1,y,\ldots,y^{n-1}`$ in $`\mathbb F_p`$. For an element $`v`$ of a field and an integer $`B\ge1`$, let $`\delta_B(v)`$ be the least degree of a nonzero integer polynomial of coefficient magnitudes at most $`B`$ that vanishes at $`v`$, with value $`+\infty`$ when the collection is empty. We take $`p>B`$ in the finite-field tests.

Assume Lehmer's conjecture fails. For every $`0<a<(\ln2)/4`$ and fixed $`B\ge1`$, there is a positive-relative-natural-density set of primes with the following simultaneous properties. At each sufficiently large prime in it there are $`y`$ of order above $`p^{1/3}`$ and a prime $`s`$, with $`s/n\to\rho>0`$, such that the rate $`n^{-1}\ln|S_n(y)|`$ tends to a point strictly inside $`(a,2a)`$ and the length of the longest arithmetic progression in $`S_n(y)`$ is fixed. There exist constants $`\tau,\eta>0`$ such that

```math
  \min\{q\ge1:\delta_B(y^q)\lt\tau n\}=s,\qquad
  \delta_B(y^q)\ge\tau n
  \quad(1\le q\le e^{\eta n},\ s\nmid q).
```

There is an exact test for algebraic-integer lifts at the same primes. A lift of $`v`$ means an algebraic integer $`\gamma`$ with a unital map $`\mathbb Z[\gamma]\to\mathbb F_p`$ sending $`\gamma`$ to $`v`$. For a fixed finite set $`U`$ of positive integers containing one, the indices $`1\le q\le e^{\eta n}`$ for which $`y^q`$ has a lift of degree at most $`n/2`$ and Mahler measure at most two are exactly

```math
                            U\ \cup\ sU .
```

At each of these indices all such lifts have the same minimal polynomial. At $`q=1`$ their degree is exactly $`sd`$ and at $`q=s`$ it is exactly $`d`$, where $`d`$ is the fixed degree of the source specified below. Thus the degree bound at the original multiplier grows linearly in the observation width. The construction and all the conclusions apply whenever there is a single nontorsion unit of log Mahler measure below $`a`$.

## Choosing the multiplier and retaining all two-term additive relations

Fix such a unit $`\beta`$ and put $`K_0=\mathbb Q(\beta)`$, $`d=[K_0:\mathbb Q]`$ and $`H=\ln M(\beta)>0`$. Set $`k_j=|S_j(\beta)|`$ using the same binary sums in characteristic zero, and $`r_j=(\ln k_j)/j`$. Choose $`a<h_*<\min(2a,(\ln2)/4)`$ different from every $`r_j`$. Submultiplicativity and the usual archimedean bound $`k_j\ll_\beta j^d M(\beta)^j`$ give $`\lim r_j\le H<a`$. Since $`r_1=\ln2`$, there is an $`m`$ with $`r_m>h_*>r_{m+1}`$. The first $`d`$ powers are linearly independent over $`\mathbb Q`$. Hence $`m+1>d`$ and $`k_{m+1}\ge2^d`$. The strict bound $`r_{m+1}<(\ln2)/4`$ now gives $`4d\le m`$. The inequality $`k_{m+1}<2^{m+1}`$ gives a signed polynomial collision, so $`D_\beta=\delta_1(\beta)\le m`$.

Let $`\rho\in(1/(m+1),1/m)`$ be the solution of

```math
             \rho\ln k_m+(1-m\rho)\ln(k_{m+1}/k_m)=h_* .
```

The affine expression takes $`r_{m+1}`$ and $`r_m`$ at the left and right endpoints. In particular $`d\rho<1/4`$. For each $`n`$ take the first two primes $`s_1,s_2`$ larger than $`\rho n`$. Both are asymptotic to $`\rho n`$ by the prime number theorem. For either choice $`s`$, fix a root $`\alpha^s=\beta`$. At all sufficiently large $`s`$ it has relative degree $`s`$ over $`K_0`$. Indeed a smaller degree $`e`$ would give $`z^s=\beta^e`$ for its relative norm $`z`$. Since $`\gcd(e,s)=1`$, this makes $`\beta`$ an $`s`$th power in $`K_0`$. Such roots are algebraic integers of bounded degree and uniformly bounded conjugates, so there are finitely many. A fixed root gives the nontorsion $`\beta`$ at most once. Consequently $`\alpha`$ has degree $`ds`$ and minimal polynomial $`P_\beta(T^s)`$, with $`M(\alpha)=M(\beta)`$.

Write $`n=ms+t`$, where $`0<t<s`$ for large $`n`$. Collecting coefficients of $`1,\alpha,\ldots,\alpha^{s-1}`$ over $`K_0`$ identifies $`E=S_n(\alpha)`$ with $`S_m(\beta)^{s-t}\times S_{m+1}(\beta)^t`$ under an injective linear map. Thus $`|E|=\exp((h_*+o(1))n)`$ for either choice of $`s`$. Every nonzero $`u_1+u_2-u_3-u_4`$ with $`u_i\in E`$ has absolute norm at most $`(2n)^{ds}M(\beta)^{n-1}`$ in $`\mathbb Q(\alpha)`$. Exclude all primes dividing these nonzero norms in $`[2^n,2^{n+1})`$ for both choices of $`s`$. Each norm has $`O_\beta(\ln n)`$ such divisors, so this removes $`\exp((4h_*+o(1))n)=o(2^n/n)`$ primes.

Use primes completely split in the normal closure of the fixed field $`K_0`$. By Chebotarev they have positive relative natural density. Exclude primes in the dyad for which some reduction of $`\beta`$ has order at most $`p^{1/3}`$. Such a prime divides the product of the nonzero norms of $`\beta^j-1`$ for $`j\le2^{(n+1)/3}`$, with log product $`O_\beta(2^{2n/3})`$. Also remove the $`O(1+2^n/(s_1s_2))`$ integers congruent to one modulo $`s_1s_2`$ in the dyad. At a remaining prime choose a reduction $`z`$ of $`\beta`$ and a candidate $`s`$ coprime to $`p-1`$. Then $`y^s=z`$ has a unique solution in $`\mathbb F_p`$ of the same order as $`z`$. Evaluating $`P_\beta(T^s)`$ gives the desired map $`\mathbb Z[\alpha]\to\mathbb F_p`$. Any nonzero element of its kernel has norm divisible by $`p`$, by the characteristic polynomial of multiplication in the order.

The exclusions make that map bijective on endpoints and preserve two-term sum equalities in both directions. Consequently every modular progression lifts by its consecutive midpoint equations. In a nonconstant progression in the product at least one projected step is nonzero, and that coordinate then contains the entire progression length because the ambient field has characteristic zero. Conversely every progression in one factor occurs in the product. Thus the common maximum length is the longest progression in $`S_{m+1}(\beta)`$. Summing the dyadic errors up to any cutoff, including a partial last dyad, removes relative density zero. This construction and the fixed-band criterion appear in the preceding note. [Arithmetic progressions in the ordinary subset sums of a prime power list](arithmetic-progressions-in-the-ordinary-subset-sums-of-a-prime-power-list.md)

## Detecting the stride at bounded coefficient height

Choose $`0<\tau<\rho`$ and $`\eta>0`$ with $`\tau\ln(2B+1)+2\eta<\ln2`$. Write $`Q=\lfloor e^{\eta n}\rfloor`$. If $`s\nmid q`$, then $`K_0(\alpha^q)=K_0(\alpha)`$ by Bézout applied to $`q,s`$ and the identity $`\alpha^s=\beta`$. Its degree over $`K_0`$ is $`s`$. In particular every nonzero integer polynomial $`F`$ of degree $`D<\tau n<s`$ gives $`F(\alpha^q)\ne0`$. When the coefficients have magnitudes at most $`B`$, its absolute norm in $`\mathbb Q(\alpha)`$ is bounded by

```math
             [B(D+1)]^{ds}M(\beta)^{qD}.
```

This permits $`O_{\beta,B}(\ln n+q)`$ prime divisors in the dyad. There are at most $`(2B+1)^{\tau n+O(1)}`$ polynomials. Summing over $`q\le Q`$ with $`s\nmid q`$ and over both candidates $`s`$ removes at most $`\exp((\tau\ln(2B+1)+2\eta+o(1))n)=o(2^n/n)`$ primes. At the remaining primes $`\delta_B(y^q)\ge\tau n`$ for all these indices. At $`q=s`$ the fixed signed relation of degree $`D_\beta`$ vanishes. Since $`s<Q`$ and $`D_\beta<\tau n`$ eventually, $`s`$ is the first positive index passing the short-relation test.

The signed degrees at the original multiplier and the detected power are exact:

```math
                \delta_1(y)=sD_\beta,\qquad \delta_1(y^s)=D_\beta .
```

Indeed $`F(T^s)`$ built from a minimal signed relation at $`\beta`$ gives the first upper bound. In characteristic zero any shorter signed relation decomposes by residue classes modulo $`s`$. At least one class yields a nonzero polynomial of degree below $`D_\beta`$ vanishing at $`\beta`$, which is impossible. Since $`sD_\beta\le sm<n`$, all signed relations up to this degree are differences of binary words in the width already preserved by the four-point sieve. The same substitution transfers both bounds at $`y^s`$.

## Classifying the minimal polynomials of lifts

Fix $`0<\kappa<1`$ with $`\kappa\ln2+2\eta<\ln2`$, shrinking $`\eta`$ if required. For all polynomials $`F\in\mathbb Z[T]`$ of positive leading coefficient, nonzero constant coefficient, degree $`D\le\kappa n`$ and Mahler measure at most two, and all $`1\le q\le Q`$, one may simultaneously arrange

```math
                     F(y^q)=0\text{ in }\mathbb F_p
              \quad\Longleftrightarrow\quad F(\alpha^q)=0 .
```

Indeed Dubickas and Konyagin bound the number of polynomials of this kind of degree exactly $`j`$ by $`\exp((\ln2+o(1))j)`$. Summing over $`j\le\kappa n`$ gives at most $`\exp((\kappa\ln2+o(1))n)`$. By expanding the product over the roots, $`\|F\|_1\le2^D M(F)\le2^{D+1}`$. For the nonzero native evaluations, the log absolute norm is therefore at most $`ds(D+1)\ln2+qDH`$. Each has $`O_\beta(n+q)`$ prime divisors in the dyad. Summing for both exponents and all $`q`$ costs at most $`\exp((\kappa\ln2+2\eta+o(1))n)`$ primes. The opposite implication follows directly from evaluation. This sieve includes cyclotomic polynomials. [Dubickas and Konyagin, *On the number of polynomials of bounded measure*, Theorem (iii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

For $`r\ge1`$ put $`d_r=[\mathbb Q(\beta^r):\mathbb Q]`$ and $`U=\{r\ge1:M(\beta^r)\le2\}`$. In the $`d`$ embeddings of $`K_0`$, each conjugate of $`\beta^r`$ occurs $`d/d_r`$ times. Taking products of the moduli truncated below at one gives

```math
                 \ln M(\beta^r)=r(d_r/d)H,\qquad
                 U\subseteq[1,d\ln(2)/H].
```

In particular $`U`$ is finite and $`1\in U`$. For $`s\nmid q`$ the degree of $`\alpha^q`$ over $`\mathbb Q(\beta^q)`$ is at least its degree $`s`$ over $`K_0`$. Its $`s`$th power is $`\beta^q`$, giving the reverse inequality. Its minimal polynomial over $`\mathbb Q`$ is consequently $`P_{\beta^q}(T^s)`$, of degree $`s d_q`$ and measure $`M(\beta^q)`$. When $`s\mid q`$ the native value is simply $`\beta^{q/s}`$.

Take $`\kappa=1/2`$. Every native degree just described is at most $`sd<n/2`$ eventually since $`d\rho<1/4`$. For large $`n`$ all of $`U`$ lies below $`s`$ and all of $`sU`$ lies below $`Q`$. The polynomial of any eligible lift must enter the simultaneous sieve. Its irreducibility forces it to equal the minimal polynomial of the native value. Conversely that polynomial yields a lift precisely at the indicated indices because the native value itself reduces to $`y^q`$. This proves the classification, also excluding lifts that are roots of unity throughout the tested range. The same proof works for every $`d\rho<\kappa<1`$ with a correspondingly small fixed $`\eta>0`$.

The residue test throughout is one root in the prime field, or equivalently an evaluation of the order generated by the chosen algebraic integer. Only the fixed seed's normal closure was required to split completely. At primes dividing the index of a power order in the maximal order, a map on the power order need not extend with the same residue field. The assertions use the stated maps on power orders. The exact classification describes this particular positive-density family. The existence of a family in arbitrarily low bands still depends on the absence of a Mahler gap.
