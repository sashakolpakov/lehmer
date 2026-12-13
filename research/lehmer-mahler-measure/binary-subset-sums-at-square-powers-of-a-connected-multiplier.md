# Binary subset sums at square powers of a connected multiplier

Let $`|A_j(x)|`$ denote the number of subset sums of $`1,x,\ldots,x^{j-1}`$ in the prime field. On the first $`k`$ positions join sites belonging to the same signed zero sum with no proper nonempty zero subsum with its original signs. Write $`G_k(x)`$ for this graph. Fix $`C>0`$, put $`n=\lceil C\log p\rceil`$, and choose any integers $`k=k(p)\to\infty`$ with $`k\le\sqrt n`$. Throughout, $`x`$ has multiplicative order greater than $`\sqrt p`$ and $`G_k(x)`$ is connected. For large $`k`$ write

```math
                    D(k)=\left(\frac{\log k}{\log\log k}\right)^3 .
```

Call an integer $`m`$ powerful if each prime dividing $`m`$ divides it at least twice. Every square is powerful. The hypotheses on the graph and the order are tested only at the initial multiplier.

At every sufficiently large prime, **all** $`2^k`$ short subset sums at $`x^m`$ are distinct for every powerful integer in the range

```math
       B\,D(k)\log k\le\sqrt m,\qquad
                         m\le\frac{\log p}{k\log k},
```

where $`B`$ is an absolute constant.

Fix $`0<\delta<\min(1,C\log2)`$ and $`0<\tau<(1-\delta)/3`$. Outside a set of primes of density zero, **every** powerful $`m`$ in the range

```math
                B_{C,\delta}D(k)\le\sqrt m,\qquad m\le p^{2\tau}
```

satisfies $`|A_n(x^m)|>p^\delta`$, simultaneously for all such $`x`$. The number of excluded primes on $`X<p\le2X`$ is at most $`X^{\delta+3\tau+o(1)}`$.

There is also a full-width conclusion **at every sufficiently large prime** if the initial short support satisfies $`|A_k(x)|\le e^{bk}`$ for some fixed $`0<b<\log2`$. For some $`\delta=\delta(C,b)>0`$, at least one square $`m=4^j`$ with $`j\ge0`$ and $`m\ll_{C,b}D(k)`$ satisfies $`|A_n(x^m)|>p^\delta`$. For this conclusion, one short binary equality suffices in place of the connected graph. Its even-indexed subsum must differ between the two words. A fixed bound on the search range in this test is equivalent to Lehmer. The final section recovers the initial power substitution and the number of strict increases using only the subset counts, even when there is no mixed equality.

## The degree that survives a square

Connectivity supplies a signed polynomial of degree below $`k`$ vanishing at $`x`$. Trim its initial zeros. One of its irreducible unit factors $`P`$ has $`P(x)=0`$ modulo $`p`$. Let $`\alpha`$ be a root, $`d=\deg P`$, and $`H=\log M(\alpha)`$ the logarithmic Mahler measure. Then $`d<k`$ and $`H\le\tfrac12\log k`$ by Parseval and Jensen. A cyclotomic factor at $`x`$ would have degree at least $`\varphi(\mathop{\mathrm{ord}}(x))>k`$ for large $`p`$. For every short signed word $`F`$ nonzero at $`\alpha`$ its nonzero integral norm has absolute logarithmic size bounded above by $`d\log k+(k-1)H<\log p`$. Thus the native and reduced signed returns coincide at width $`k`$, including all their signed subsums. [Short-prefix lifting](connected-binary-relations-in-a-prime-cycle.md#an-unconditional-stopping-bound-under-repeated-squaring)

The gcd of the positive exponents occurring in $`P`$ is one. Indeed, if $`P(T)=R(T^\ell)`$ for some prime $`\ell`$, then $`1,\alpha,\ldots,\alpha^{\ell-1}`$ are independent over $`\mathbb Q(\alpha^\ell)`$ by irreducibility. Every signed return splits into zero subsums in its exponent classes modulo $`\ell`$, which disconnects the graph.

Put $`H_m=\log M(\alpha^m)`$. The affine Galois action on the roots of $`T^m-\alpha^m`$ bounds the degree loss at every powerful integer.
```math
 [\mathbb Q(\alpha):\mathbb Q(\alpha^m)]\le \mathrm{rad}(m)\le\sqrt m,
 \qquad \sqrt m\, H\le H_m\le mH.
```
Indeed the degree divides the product of $`\ell-1`$ over primes $`\ell\mid m`$, with one extra factor two when $`4\mid m`$. Even with that factor the product is at most $`\mathrm{rad}(m)`$. The measure inequalities follow by multiplying absolute logarithmic height by the field degree. For $`m=4^j`$ the degree is at most two, so $`H_m\ge mH/2`$. Finally $`H\ge c/D(k)`$ with an absolute $`c>0`$ by Dobrowolski, adjusting the constant for bounded degrees. [Degree loss under powering](how-far-small-binary-supports-can-recur-under-smooth-powers.md#degree-loss-under-powering) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

## Distinct short words and large full supports

Take $`B>1/(2c)`$. At the stated lower cutoff $`H_m>\tfrac12\log k`$. A collision between distinct native binary words would give a nonzero signed polynomial of degree below $`k`$ divisible by the minimal polynomial of $`\alpha^m`$. Its log Mahler measure is at most $`\tfrac12\log k`$, a contradiction. For any such signed polynomial its nonzero value at $`\alpha^m`$ has log absolute norm **from the field of $`\alpha`$** at most
```math
                         d\log k+(k-1)mH .
```
This is at most $`k\log k+\tfrac12\log p<\log p`$ at the upper cutoff. Hence every one of the native distinctions survives reduction. The range is nonempty for large $`p`$ even when $`k`$ is as large as $`\sqrt n`$, since its lower endpoint for $`m`$ is polylogarithmic in $`k`$.

For the full-width result let $`I(s)`$ be the increasing binary atom exponent, with $`I(s)\to\log2`$ as $`s\to\infty`$. At every width the logarithm of the native support is at least $`nI(H_m)`$. Fix $`s`$ with $`CI(s)>\delta`$ and take $`B_{C,\delta}\ge s/c`$. Then $`H_m\ge s`$ throughout the second range. [Finite-width binary atom bound](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

On a dyadic interval fix $`P,k,n,m`$ satisfying this lower bound, and choose one word per distinct native value at $`\alpha^m`$. Draw two of those values independently and uniformly. At any prime where a marked reduction of $`P`$ has terminal support at most $`p^\delta`$, Cauchy–Schwarz bounds their probability of a modular collision below by $`(2X)^{-\delta}`$. The probability of a native collision is at most $`e^{-nI(s)}=o(X^{-\delta})`$. For each unequal pair the nonzero norm of its difference in $`\mathbb Q(\alpha)`$ has logarithm bounded by $`d\log n+(n-1)mH`$. Such a norm has at most $`(1+m)(\log X)^{O(1)}`$ prime divisors in the dyad. Choosing one witnessing reduction per prime and summing the collision probabilities bounds the exceptional primes for this choice by $`X^{\delta+o(1)}(1+m)`$.

The initial polynomials are factors of at most $`3^{O(\sqrt{\log X})}`$ signed words, each of degree $`O(\sqrt{\log X})`$. The possible widths contribute only a polylogarithmic factor. Each powerful integer is uniquely $`u^2 v^3`$ with $`v`$ squarefree. Thus their count through $`Y`$ is at most $`\sqrt Y\sum_{v\ge1}v^{-3/2}`$, and their sum is $`O(Y^{3/2})`$. Summing the prime count through $`Y=(2X)^{2\tau}`$ gives the claimed bound and hence density zero.

## Finding one square at every prime

Here it suffices that two short binary words have equal sums and different even-indexed subsums. Lift their signed difference and its even part by the same norm bound. The minimal polynomial cannot be a polynomial in $`T^2`$, since in that case each parity subsum would vanish separately. The degree loss is therefore at most two at every $`4^j`$, even if the graph has isolated vertices. Assume $`|A_k(x)|\le e^{bk}`$. Exact transfer at width $`k`$ and the atom bound give $`I(H)\le b`$, hence $`H\le L=I^{-1}(b)`$. Fix $`\rho=1/(8C)`$. If $`H\ge\rho`$, take $`m=1`$. Otherwise use the first $`m=4^j`$ with $`H_m\ge\rho`$. This exists already by $`m\le 8\rho/H+4`$, since $`H_m\ge mH/2`$ at powers of four. The inequality $`H_{4t}\le4H_t`$ gives $`H_m\le4\rho`$ at that first crossing. In both cases
```math
                  \rho\le H_m\le L'=\max(L,4\rho),\qquad m\ll_{C,b}D(k).
```
Put $`v=\lfloor\min(C,1/(2L'))\log p\rfloor`$. At width $`v`$ use the norm from $`\mathbb Q(\alpha^m)`$ itself. The log absolute norm of any nonzero signed difference there is at most $`d\log(2n)+vH_m<\log p`$. Thus reduction preserves all $`v`$-word values, and the full support contains at least $`e^{vI(\rho)}`$ distinct residues. Any fixed $`\delta<I(\rho)\min(C,1/(2L'))`$ works.

Let $`m_*`$ be the first $`4^j`$ at which the full support exceeds $`p^\delta`$. Its timing also gives a lower bound. The native embedding estimate at degree at most $`d`$ gives, for every $`m`$,
```math
   \log |A_n(x^m)|\le (n-1)H_m+d\log(3n)
                      \le C(\log p)mH + o(\log p).
```
The error is uniform since $`d<k\le\sqrt n`$. At $`m_*`$ this shows $`m_*H\ge\delta/C-o(1)`$. The first-crossing proof and $`H\le L`$ give the other direction. In particular, with $`C,b,\delta`$ fixed, the first successful square measures the reciprocal of the logarithmic Mahler measure on a scale independent of the degree:
```math
             \delta/C-o(1)\le m_*H\le\max(L,8\rho).
```
Indeed if $`H<\rho`$, the smallest power of four at least $`2\rho/H`$ is less than $`8\rho/H`$. At or before that power the crossing is guaranteed. [Uniform embedding estimate](why-exact-subset-sum-minimizers-mix-exponent-classes.md#how-often-a-minimizer-can-descend-to-a-smaller-measure)

For any fixed $`C,b`$ and any positive $`\delta`$ in this last range, a bound on the search range $`m=4^j`$ independent of $`k,p`$ on a density-one set of primes would give Lehmer's conjecture. Under failure, for each fixed $`J`$ choose a power-stable nontorsion unit of positive log measure so small that all powers through $`4^J`$ have native rate below $`\min(b,\delta/C)`$. The connected string theorem gives a positive proportion of primes with a common reduction of order greater than $`\sqrt p`$, connected initial prefix and all these full supports at most $`p^\delta`$. The initial short bound holds there as $`k\to\infty`$ by the strict native rate bound. Conversely a uniform Mahler gap bounds this search range by the same first-crossing argument. [Connected strings under failure](connected-binary-relations-in-a-prime-cycle.md#one-string-of-powers-at-a-single-exact-order)

## The growth rate at each squaring

Under the same short support bound and the single parity-mixing equality, put $`R_j=n^{-1}\log |A_n(x^{2^j})|`$. Fix a sufficiently small $`\eta>0`$ in terms of $`C,b`$. If $`R_0\le\eta`$, let $`J`$ be the first index with $`R_J>\eta`$. At every sufficiently large prime it exists, and there are nondecreasing integers $`r_j\in\{1,2\}`$ with $`r_0=r_1=1`$ such that, uniformly up to and including this first crossing,
```math
            \frac{R_j}{2^j R_0}
              =\frac{1+O_{C,b}(\eta^2)+o_{p\to\infty}(1)}{r_j}
                \qquad (0\le j\le J).
```
Thus before reaching a fixed small rate, successive squaring approximately doubles the observed rate at every step except for at most one step where it approximately preserves it. The relative error in the displayed formula is uniform in the number of steps. In particular the observed first crossing satisfies
```math
          1\lt \frac{2^J R_0}{\eta}
                    \le 4\big(1+O_{C,b}(\eta^2)+o_{p\to\infty}(1)\big).
```

Indeed $`r_j=[\mathbb Q(\alpha):\mathbb Q(\alpha^{2^j})]`$ divides two by the degree bound, is nondecreasing by field inclusion, and equals one at $`j=1`$ by the mixed equality. Thus $`H_{2^j}=2^j H/r_j`$ is nondecreasing, tends to infinity, and at most doubles at each step. To first place $`H`$ in the range of exact full-width reduction, take $`v=\lfloor\min(C,1/(2L))\log p\rfloor`$ with $`L=I^{-1}(b)>0`$ as above. The norm argument at width $`v`$ gives $`R_0\ge(v/n)I(H)`$, where $`v/n`$ is bounded below in terms of $`C,b`$. Hence for sufficiently small $`\eta`$, $`H<1/(4C)`$ and reduction already preserves all initial full-width equalities. In particular $`I(H)\le R_0\le\eta`$.

Stop at the first index for which $`H_{2^j}\ge I^{-1}(2\eta)`$. Up to and including that index, $`H_{2^j}\le2I^{-1}(2\eta)=O(\eta)`$ since $`I(t)=t+O(t^2)`$ at zero. For small enough $`\eta`$ each norm bound $`d\log(2n)+nH_{2^j}`$ is below $`\log p`$, using the field of the power. The fair binary collision estimate bounds the normalized logarithm of support below by $`H_{2^j}-O(H_{2^j}^3)`$ at these small measures. Indeed Cauchy–Schwarz bounds the reciprocal of the support by the collision probability. The packing estimate bounds $`R_j`$ above by $`H_{2^j}+d\log(3n)/n`$. The last index has $`R_j\ge I(H_{2^j})\ge2\eta`$, proving existence of $`J`$. Dividing by $`H_{2^j}\ge H\ge c/D(k)`$ gives a relative packing error $`O(kD(k)\log(3n)/n)=o(1)`$. Taking the ratio at $`j`$ and at zero proves the formula. [Small-measure bound for fair binary collisions](biased-binary-differences-and-the-largest-polynomial-residue-class.md)

There is an exact test for the possible exceptional step. For $`j<J`$, put $`y=x^{2^j}`$ and compare the two successive support sizes. Then
```math
        R_{j+1}\le R_j\quad\Longleftrightarrow\quad r_{j+1}=2r_j .
```
If the field degree drops, write $`\beta=\alpha^{2^{j+1}}`$. Independence of $`1,\alpha^{2^j}`$ over $`\mathbb Q(\beta)`$ gives an exact product of the even- and odd-position supports. It transfers to the prime field at full width. In particular
```math
       |A_n(y^2)|\le |A_{\lceil n/2\rceil}(y^2)|\,
                      |A_{\lfloor n/2\rfloor}(y^2)|=|A_n(y)|.
```
The inequality splits the binary words at $`y^2`$ into consecutive blocks. At every other step the ratio estimate gives $`R_{j+1}/R_j=2(1+O_{C,b}(\eta^2)+o(1))>1`$. At the drop itself, $`0\le R_j-R_{j+1}\le2d\log(6n)/n`$. This follows by bounding the two native half-width log supports above by the half-widths times their common limiting rate at $`\beta`$, plus $`d\log(6n)`$ apiece, and bounding the full one below by $`n`$ times that rate. [Finite-width carry estimate](why-exact-subset-sum-minimizers-mix-exponent-classes.md#how-often-a-minimizer-can-descend-to-a-smaller-measure)

Finally $`A_n(y^2)`$ is contained in $`A_{2n}(y)`$, itself the sum of $`A_n(y)`$ and its scalar multiple $`y^n A_n(y)`$. This proves $`R_{j+1}\le2R_j`$ at every step. At the possible degree drop we proved $`R_{j+1}\le R_j`$. By induction $`R_J\le 2^J R_0/r_J`$. The crossing step increases the rate, so $`r_J=r_{J-1}`$. Applying the ratio estimate at $`J-1`$ yields the sharper observable bound
```math
             1\lt\frac{2^J R_0}{r_J\eta}
                      \le2\big(1+O_{C,b}(\eta^2)+o(1)\big).
```
Here $`r_J=2`$ precisely when a nonincrease has been observed. The bounds still allow arbitrarily small initial $`R_0`$.

## Reading the initial power substitution from counts alone

For repeated squaring we can dispense with the graph and with the mixed equality. Keep only the order condition, $`|A_k(x)|\le e^{bk}`$ and $`R_0\le\eta`$ for sufficiently small $`\eta`$ as above. The first of the two support tests guarantees an ordinary collision, so a short unit polynomial $`P`$ is obtained exactly as before. Write $`g`$ for the gcd of its positive exponents, $`s=v_2(g)`$, and count a step $`j\to j+1`$ as an increase if $`|A_n(x^{2^{j+1}})|>|A_n(x^{2^j})|`$.

**The number of consecutive initial nonincreases is exactly $`s`$.** After the first increase there can be at most one more nonincrease before the first crossing $`J`$. If $`U`$ is the total number of strictly increasing steps through that crossing, then at every sufficiently large prime
```math
       1\lt \frac{2^U R_0}{\eta}
          \le 2\big(1+O_{C,b}(\eta^2)+o_{p\to\infty}(1)\big).
```
In particular $`U\le \log_2 D(k)+O_{C,b,\eta}(1)`$. This bound concerns increases only and is independent of the length of the initial nonincreasing segment.

Indeed set $`\beta=\alpha^{2^s}`$. Successive removal of the power substitution from $`P`$ gives degree loss $`2^j`$ at the $`j`$th power of two through $`s`$, and $`H(\beta)=H`$. The minimal polynomial of $`\beta`$ has an odd exponent. For every subsequent $`t\ge0`$ the relative index $`e_t=[\mathbb Q(\beta):\mathbb Q(\beta^{2^t})]`$ is one or two, with $`e_0=e_1=1`$. The full indices are $`r_{s+t}=2^s e_t`$. All native measures $`2^jH/r_j`$ are therefore nondecreasing, unbounded and at most double in one step. The full-width norm, collision and packing proof applies without change up to the threshold, with the same uniform relative error. Every transition of index two gives a nonincrease by parity factorization, and every transition of index one gives a strict increase. The crossing cannot occur at an index-two step. There are exactly $`J-U`$ index-two steps through the crossing, so $`r_J=2^{J-U}`$. Applying the crossing estimate with this index proves the formula. The Dobrowolski estimate enters the bound on $`U`$ through $`R_0\ge I(H)\gg H\gg1/D(k)`$.

The initial nonincrease has a small exact example. In the prime field of order $`1000000000039`$, take $`x=490171727895`$, a root of $`T^4-T^2-1`$ of multiplicative order $`166666666673`$. At width twelve the three successive counts at $`x,x^2,x^4`$ are $`1089,609,4096`$. In fact $`|A_6(x^2)|=33`$, and the first count is its square. These finite values follow by starting with $`\{0\}`$ and adjoining the translate by each successive digit. They illustrate the parity factorization independently of the small-rate asymptotics.

For each fixed odd prime $`\ell`$ the counts also recover $`v_\ell(g)`$. Replace $`2^j`$ by $`\ell^j`$ and take $`\eta`$ sufficiently small in terms of $`C,b,\ell`$. There are exactly $`v_\ell(g)`$ initial nonincreases and **every subsequent step strictly increases** through the first crossing. Indeed removing the $`\ell`$-power substitution leaves a polynomial with an exponent prime to $`\ell`$. The total remaining degree loss divides $`\ell-1`$. At an initial loss of degree $`\ell`$, splitting positions into $`\ell`$ classes gives the product of their individual supports. The new full support is bounded above by that product by splitting the new word into consecutive blocks with those same lengths. At a later step of degree loss $`a`$ we have $`a\le\ell-1`$, so the ratio of successive native log measures is $`\ell/a\ge\ell/(\ell-1)`$. The same uniform relative comparison holds up to the first native crossing of $`I^{-1}(2\eta)`$, where the measure is at most $`\ell I^{-1}(2\eta)`$. For fixed $`\ell`$ the lower ratio then forces strict increase at every such step. In particular at cubing the ratio of near-zero rates approaches three, with at most one factor of $`3/2`$ after the initial segment.

A constant bound on $`U`$, for one such fixed $`\eta,C,b`$ and a density-one set of primes, is equivalent to Lehmer. A uniform lower bound for $`H`$ bounds $`U`$ by the rate comparison. Conversely under failure choose a fixed power-stable unit with $`H`$ so small that the limiting native rates at the first $`T+1`$ powers $`2^j`$ are all below $`\eta`$, for any prescribed $`T`$. At a positive proportion of primes its reduction has the required order, short bound and a mixed equality, by the connected string argument. Thus $`s=0`$ there. In fact all the native fields of this fixed unit's powers coincide, and exact full transfer up to the first crossing gives strict increases at all these steps. Consequently $`U`$ can exceed every specified $`T`$ under failure. A lower bound on the initial rate independent of $`k,p`$ remains open.
