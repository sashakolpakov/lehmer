# A subexponential count of bounded Mahler polynomials and slow prime-field multipliers

The strongest bounds obtained here are $`\ln N(d,M)\ll_M d/\ln(2d)`$ and $`\exp(O_{C,\delta}(\ln p/\ln\ln p))`$ for the number of slow multipliers, with the prime quantifiers below. They follow by sampling the exterior roots in groups after establishing the bounded analytic filter estimate (6). [Proof of the sharper count](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

Fix $`M\ge1`$. The number $`N(d,M)`$ of positive-leading-coefficient integer polynomials of degree at most $`d`$ and Mahler measure at most $`M`$ satisfies
```math
           \ln N(d,M)\ll_M \frac{d\ln\ln d}{\ln d}                             \tag{1}
```
as $`d\to\infty`$. Degrees, signatures, numbers of exterior roots and multiplicities are unrestricted. For comparison, the fixed-measure upper bounds of Dubickas and Konyagin are exponential in degree in the fixed positive log-measure range. Dubickas gives a stronger subexponential estimate when the measure is a prescribed positive integer. [Dubickas and Konyagin, theorem on p. 327](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3) · [Dubickas, Theorem 1.1](https://nyjm.albany.edu/j/2024/30-37p.pdf#page=3)

For a prime $`p`$ put $`n=\lfloor C\ln p\rfloor`$ with fixed $`C>0`$, and let $`K_n(y)`$ count binary subset sums of the powers from $`1`$ to $`y^{n-1}`$ in the prime field. Fix $`0\lt\delta\lt\min(1/2,C\ln2)`$. The dyadic prime mean of the number of $`y`$ of order greater than $`(\log_2p)^2`$ with $`K_n(y)\le p^\delta`$ is at most
```math
           \exp\left(O_{C,\delta}\left(
                    \frac{\ln X\,\ln\ln\ln X}{\ln\ln X}\right)\right)
             \qquad(X\lt p\le2X).                                        \tag{2}
```
The same bound holds pointwise outside at most $`X^{2\delta+o(1)}`$ exceptional primes per dyad. It includes the threshold $`n=\lfloor\log_2p\rfloor`$ and order greater than $`p^{1/3}`$. For each $`C>0`$ and sufficiently small fixed $`\delta>0`$, (2) holds at **every sufficiently large prime** and also counts every eligible mark with largest binary atom at least $`p^{-\delta}`$. All the numerical upper bounds also hold over the whole multiplicative group. There are at most $`O((\ln p)^4)`$ elements of order at most $`(\log_2p)^2`$, by summing the order bounds, and these are absorbed. This removes every fixed positive power of $`p`$ from the upper bound at a fixed binary rate. A logarithmic upper bound at a sufficiently small fixed positive rate would imply Lehmer's conjecture and remains open. [Prime-field logarithmic count and its quantifiers](../../solved-conjectures/research/lehmer-mahler-measure/binary-sums-at-power-preimages-of-a-fixed-unit.md)

## Fold the roots outside a variable circle

First fix the degree $`d`$, the leading coefficient $`a\le M`$, and assume the polynomial is squarefree. Write $`z_i`$ for its roots and choose $`0\le L\le(\ln d)/4`$, $`R=e^{L/d}`$. Set $`v_i=z_i/R`$, and $`c_i=v_i`$ for $`|v_i|\le1`$, $`c_i=1/\overline{v_i}`$ otherwise. Let $`r`$ be the number folded. The power sums $`b_k=\sum_i c_i^k`$ are real. With $`D=d(\ln(2d)+L)`$ they satisfy
```math
                     \sum_{k=1}^d |b_k|^2/k\ll_M D.                     \tag{3}
```
Indeed $`|1-c_i\overline{c_j}|\ge |v_i-v_j|/[\max(1,|v_i|)\max(1,|v_j|)]`$. On opposite sides this is equality. On the same side it follows from $`|1-w\bar v|\ge |w-v|`$ in the disk. The discriminant of the original polynomial has absolute value at least one, hence $`\prod_{i<j}|z_i-z_j|\ge a^{-(d-1)}`$. Also $`\prod_i\max(1,|v_i|)\le M/a`$. The unordered product of the folded pair bounds is at least $`R^{-\binom d2} M^{-(d-1)}`$. For $`t=e^{-1/d}`$ use $`|1-tw|^2\ge t|1-w|^2`$ on the closed disk. Expanding the logarithmic kernel gives
```math
    \sum_{k\ge1}t^k|b_k|^2/k
       =-\sum_{i,j}\ln|1-tc_i\overline{c_j}|
       \le d\ln\frac1{1-t}+2(d-1)\ln M
                        +\binom d2(2\ln R-\ln t).
```
For $`k\le d`$ we have $`t^k\ge e^{-1}`$, proving (3). [The fixed-radius discriminant estimate](counting-bounded-mahler-polynomials-after-setting-aside-the-largest-conjugates.md#a-sharper-count-from-the-discriminant-for-squarefree-polynomials)

## A bounded rational function records all exterior roots

Use the power series
```math
  B(z)=\sum_{k\ge1} b_k z^k,\qquad
  U(z)=\sum_{k\ge1} R^{-k}\Big(\sum_i z_i^k\Big)z^k,\qquad
  A(z)=\prod_{|v_i|>1}\frac{1-v_i z}{1-z/\overline{v_i}} .
```
The numerator and denominator of $`A`$ have real coefficients and degree at most $`r`$. It has $`A(0)=1`$, is analytic in the disk and has supremum at most $`M`$ there, since its boundary modulus is the product of the folded exterior moduli. Formal logarithmic differentiation gives
```math
                         U=B-zA'/A.                                      \tag{4}
```
The identity is used at the origin, so the zeros of $`A`$ farther from the origin cause no division in the coefficient comparison below.

Fix a sufficiently small constant $`\epsilon=\epsilon(M)>0`$, specified below. Use $`O_{M,\epsilon}(d)`$ equally spaced samples on $`|z|=e^{-1/d}`$. Classify the real and imaginary part of each sampled value by its interval in a grid of mesh $`\epsilon/4`$ on $`[-M,M]`$. Cauchy's derivative estimate gives $`|A'(z)|\ll_M d`$ on that circle. Taking the implied number of sites sufficiently large, any two functions in the same class then differ by at most $`\epsilon`$ on the entire circle and its interior. For each nonempty class take one actual member $`A_0`$ as its representative.

The number of possible classes is at most
```math
          \exp\left(O_M\left((r+1)\ln
                     \frac{C_M d}{r+1}\right)\right).                    \tag{5}
```
Indeed the number of tests of the form “value component above a threshold” is $`O_{M,\epsilon}(d)`$. Write $`A=N/S`$ with $`S`$ nonzero on the circle. At a fixed point $`z`$ and threshold $`t`$, the real part test is the sign of $`\Re(N(z)\overline{S(z)})-t|S(z)|^2`$. The imaginary part test has the same form. These are polynomials of degree at most two in the $`2(r+1)`$ real coefficients of $`N,S`$. The number of sign patterns of $`m`$ bounded-degree polynomials in $`h`$ real variables is at most $`(Cm/h)^h`$ for $`m\ge h`$, including zero signs. Padding with redundant tests if necessary proves (5). [Warren–Alon sign-condition bound](https://library.slmath.org/books/Book52/files/05basu.pdf#page=3)

## Amplifying the accuracy of one coarse classification

Choose the positive integer $`s=\max(1,\lfloor\kappa_M\ln d\rfloor)`$ with a sufficiently small fixed $`\kappa_M>0`$. For each member of the class put
```math
 F=A_0^s-(A_0-A)^s=A G,\qquad
 G=\sum_{l=0}^{s-1}A_0^{s-1-l}(A_0-A)^l .
```
We have $`F(0)=1`$. In the whole unit disk $`\|F\|_\infty,\|G\|_\infty\le C_M^s`$ by this explicit formula. On the sampled circle,
```math
                     |F-A_0^s|\le\epsilon^s .
```
Using (4), the product $`V=FU=FB-zGA'`$ extends analytically throughout the disk. Put $`\|J\|_{d}^2=\sum_{k=1}^d |[z^k]J|^2/k`$ on series with zero constant term. For any bounded analytic $`T`$, multiplication gives $`\|TJ\|_{d}\le\|T\|_\infty\|J\|_{d}`$. Indeed the unweighted squared prefix sum through $`m`$ is bounded by $`\|T\|_\infty^2`$ times the corresponding prefix for $`J`$, by Parseval applied to the degree-$`m`$ truncation of $`J`$. Sum these inequalities by parts with decreasing weights. In addition, if $`A(z)=\sum a_kz^k`$ then
```math
             \|z A'\|_d^2=\sum_{k\le d}k|a_k|^2\le d M^2 .
```
Combining (3) with these estimates, and increasing a constant $`C_M>1`$ independent of $`s,d,L,\epsilon`$, gives
```math
               \|V\|_d+\|A_0^s V\|_d\le C_M^s\sqrt D .                  \tag{6}
```

Record the nearest integers to the real numbers $`[z^k]A_0^s V`$ divided by $`kR^{-k}/(8M)`$ for $`1\le k\le d`$. For these rounded integers $`h_k`$, (6) implies $`\sum k|h_k|\le\sum k h_k^2\ll_M e^{2L}C_M^{2s}D`$. Indeed at nonzero $`h_k`$ its absolute value is at most twice that of the unrounded number. The number of signed integer sequences with $`\sum k|h_k|\le J`$ is at most $`\exp(O(\sqrt{1+J}))`$. Its exponential bound at parameter $`v`$ is $`e^{vJ}\prod_{k\ge1}(1-e^{-vk})^{-2}`$, whose logarithm is at most $`vJ+2\sum_{l\ge1}1/(vl^2)`$. Take $`v=(1+J)^{-1/2}`$. The logarithm of the number of descriptions within this class is therefore $`O_M(e^L C_M^s\sqrt D)`$.

## Newton’s identities separate the polynomials

Suppose two polynomials give the same class and the same integers. Use subscripts $`1,2`$ for their functions. If their original power sums first differ at $`k\le d`$, Newton's identities at the common leading coefficient $`a`$ give a difference of magnitude at least $`k/a\ge k/M`$. All preceding monic-normalized coefficients agree, and each $`k`$th coefficient is an integer divided by $`a`$. Because the two factors $`F_i`$ have constant one and all earlier trace differences vanish, it follows that
```math
        |[z^k] F_1 F_2(U_1-U_2)|\ge k R^{-k}/M .                         \tag{7}
```
The difference on the left before coefficient extraction is exactly $`F_2 V_1-F_1 V_2`$. Replacing it by the recorded series $`A_0^s(V_1-V_2)`$ leaves $`(F_2-A_0^s)V_1-(F_1-A_0^s)V_2`$. For each coefficient through $`k`$ one may truncate $`V_i`$ through $`k`$. Its circle $`L^2`$ norm is at most $`\sqrt k\,\|V_i\|_d`$ by Parseval. On the circle of radius $`e^{-1/d}`$ the remaining factors have supremum at most $`\epsilon^s`$ and the coefficient-extraction cost is at most $`e`$. Thus the error is $`O((\epsilon C_M)^s\sqrt{kD})`$.

Choose $`\kappa_M`$ so that $`C_M^s\le O_M(d^{1/16})`$, and then choose the fixed grid precision $`\epsilon(M)`$ so small that $`(\epsilon C_M)^s\le O_M(d^{-4})`$. These choices are compatible since (6) is independent of the grid precision. Take $`L=(\ln d)/8`$. The error in (7) is less than $`k R^{-k}/(2M)`$ for large $`d`$, since $`R^{-k}\ge d^{-1/8}`$. The shared rounding bounds the remaining coefficient by $`k R^{-k}/(8M)`$. This contradicts (7). Newton's identities determine the whole polynomial from these power sums and $`a`$, proving injectivity.

The encoding cost after classification is $`O_M(d^{11/16}\sqrt{\ln(2d)})`$. Moreover $`rL\le d\ln M`$ by the total exterior log modulus, so $`r=O_M(d/\ln d)`$. In (5) we obtain $`O_M(d\ln\ln d/\ln d)`$ for the class description. One can sum over $`r\le d`$ at additional logarithmic cost. This proves (1) for squarefree polynomials; summing through degree $`d`$ preserves the order of the bound.

For arbitrary multiplicities record the positive content and the squarefree product of the distinct primitive irreducible factors with positive leading coefficients. Both have measure at most $`M`$ by multiplicativity. The product determines its distinct factors. With $`K=\lfloor\ln d\rfloor`$, the squarefree estimate just proved shows there are at most $`\exp(o_M(K))=d^{o_M(1)}`$ possible irreducibles of degree at most $`K`$. Recording their multiplicities costs $`d^{o_M(1)}\ln(d+1)`$ in the logarithm. The sum of the multiplicities of all higher-degree labels is at most $`d/K`$, and their number is at most $`d/K`$. The possible integer vectors therefore number at most $`\binom{2\lfloor d/K\rfloor}{\lfloor d/K\rfloor}`$. Their logarithm is $`O(d/\ln d)`$, absorbed by (1). The content and the boundedly many choices of leading coefficient in the squarefree case cost $`O_M(1)`$. This proves the full count.

## Apply the count to a single cyclic group

On $`X\lt p\le2X`$, the preliminary inverse for fair binary differences discards at most $`X^{2\delta+o(1)}`$ prime–multiplier pairs. Every remaining multiplier counted in (2) is a root of a native monic irreducible nontorsion unit polynomial $`P`$ of degree below $`n`$. Its native binary support has size at most $`2p^\delta`$. The inverse uses $`\delta\lt C\ln2`$ to remove the identical-word collision and applies to each of the boundedly many floor widths on the dyad. The order restriction discards cyclotomic factors since $`\varphi(m)\lt n`$ implies $`m=O(n^{3/2})`$. [Preliminary inverse and its exceptional **pair** count](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#from-a-frequent-collision-to-the-cardinality-of-the-native-support)

These polynomials have $`M(P)\le M_{C,\delta}`$ for a fixed constant independent of degree. Indeed for a fair binary difference at a native root, the collision probability is at most $`2^{-n}\vartheta(M(P)^2\ln2)^n`$, where $`\vartheta(v)=\sum_{m\in\mathbb Z}e^{-vm^2}`$. By Cauchy–Schwarz the reciprocal is a lower bound for native support. Since $`\delta/C\lt\ln2`$ and $`\vartheta(v)\to1`$, a sufficiently large fixed measure is excluded for large $`X`$. The integer estimate (1), multiplied by at most $`n`$ modular roots per polynomial, now bounds all retained marks at every prime by the right-hand side of (2). Adding back all discarded pairs costs $`X^{2\delta-1+o(1)}`$ in the average per prime. Removing their primes gives the stated pointwise version. [Signed-difference Gaussian bound, (1)](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

## A fixed positive rate at every sufficiently large prime

For each fixed $`C>0`$ there exists $`\delta_1(C)>0`$ such that for every fixed $`0\lt\delta\lt\delta_1(C)`$, the number of eligible marks with largest fair binary atom at least $`p^{-\delta}`$ satisfies
```math
       \#\{y:\mathrm{ord}_p(y)\ge(\log_2p)^2,
                     m_n(y)\ge p^{-\delta}\}
          \le \exp\left(O_C\left(
                    \frac{\ln p\,\ln\ln\ln p}{\ln\ln p}\right)\right)               \tag{8}
```
at **every** sufficiently large prime. This includes all the small supports in (2). To use the every-prime inverse, increase the exponent to $`2\delta`$ and append a bit when passing from $`n`$ to $`N=\lceil C\ln p\rceil`$. The largest atom decreases by at most a factor two. The inverse supplies a marked irreducible unit of degree $`O_C(\ln p)`$ whose native peak at width $`N`$ is at least $`p^{-2\delta}\exp(-NE(w))`$, where $`w=\ln2/(16\delta)`$ and $`E(w)\to0`$ as $`\delta\downarrow0`$. Its collision probability is at least the square of that peak. Choose $`\delta_1(C)`$ small enough that $`4\delta/C+2E(w)\lt(\ln2)/2`$ and the inverse applies. The signed-difference Gaussian bound then gives a single fixed cap $`M_0`$ for its Mahler measure because $`\ln2-\ln\vartheta(M_0^2\ln2)>(\ln2)/2`$ for large enough $`M_0`$. Formula (1) and the degree bound give (8). [Every-prime lifting of the largest atom, (1)](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md)

There is also an exact census throughout the larger density-one range of (2). Fix an integer $`j\ge1`$ with $`2j\delta\lt1`$. At each preliminary lifted source with $`K_n(\alpha)\le 2(2X)^\delta`$, the sums of $`j`$ binary words take at most $`(2(2X)^\delta)^j`$ distinct native values. Choose one representative for each. A nonzero difference has norm of log absolute value at most $`d\ln(jn)+n\ln M_{C,\delta}`$, hence can vanish on reduction at only $`O_{C,\delta,j}(\ln n)`$ primes on the dyad. By (1) the union over candidate polynomials and pairs of representatives excludes at most $`X^{2j\delta+o(1)}`$ primes. The nonzero pairwise resultants and individual discriminants of the subpower catalogue exclude $`X^{o(1)}`$ more primes, as do the norms testing orders through $`(\log_2(2X))^2`$. Every nontorsion native unit with $`K_n(\alpha)\le p^\delta`$ is already on the bounded-measure, degree-below-$`n`$ catalogue by the Gaussian test and independence of the first degree-many powers. Consequently outside the stated exceptional primes the marked root sets are disjoint, every eligible small-support mark has a native lift with **the same binary partition**, and all equalities between sums of $`j`$ binary words lift exactly. This improves the earlier sufficient condition $`(2j+1)\delta\lt1`$ to $`2j\delta\lt1`$. [Norm and resultant tests for exact lifting](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#exact-partitions-and-a-disjoint-union-of-reduced-root-sets)

## How the every-prime bound depends on a small growth rate

In (8) one can make the coefficient of $`\ln p/\ln\ln p`$ in the log count tend to zero with $`\delta`$. More precisely, write $`N_p(C,\delta)`$ for its left side. For all sufficiently small fixed $`\delta>0`$,
```math
       \limsup_{p\to\infty}
         \frac{\ln(1+N_p(C,\delta))\,\ln\ln p}{\ln p}
                              \ll_C \delta .                              \tag{9}
```
Indeed the same every-prime lifting theorem gives an assigned degree at most $`16\delta\log_2p`$ when applied with exponent $`2\delta`$. All the lifted measures have the **same** cap $`M_0`$ throughout this range. The sharper census of degree $`d`$ has logarithm $`O_{M_0}(d/\ln(2d))`$. Sum through $`16\delta\log_2p`$ and count at most that many scalar roots per polynomial. At each fixed $`\delta>0`$, $`\ln(16\delta\log_2p)/\ln\ln p\to1`$, proving (9). Thus for every $`c>0`$, any collection of at least $`\exp(c\ln p/\ln\ln p)`$ eligible multipliers at a sufficiently large prime contains a multiplier with at least $`p^{\delta(C,c)}`$ binary sums, for some $`\delta(C,c)>0`$. [Polynomial count with the sharper denominator](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

At the standard width $`n=\lfloor\log_2p\rfloor`$ the available degree estimate sharpens (9). For $`b\ge3`$ put $`F(b)=b^{3/2}/\sqrt{\ln b}`$. If the largest atom is at least $`e^{-hn}`$ for sufficiently small $`h>0`$, every residue of order at least $`n`$ has an assigned source of degree at most $`Cnh/F(\ln(1/h))`$ and bounded measure. Consequently the upper limit in (9) at this width is $`O(\delta/F(\ln(1/\delta)))`$, by using $`h=\delta\ln p/n`$ and applying the count to this smaller degree range. In particular, for every sufficiently small fixed $`\eta>0`$ and all sufficiently large primes, every family of at least $`\exp(\eta\ln p/\ln\ln p)`$ eligible multipliers contains some $`y`$ satisfying
```math
           K_n(y)\ge p^{c\eta F(\ln(1/\eta))}
```
for an absolute $`c>0`$. Indeed take $`\delta=c\eta F(\ln(1/\eta))`$. As $`\eta\downarrow0`$, $`\ln(1/\delta)\sim\ln(1/\eta)`$, so the coefficient in the count is less than $`\eta`$ for small enough $`c`$. [The assigned degree at each prime, (2)](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier)
