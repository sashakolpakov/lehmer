# How deep a band of Fourier frequencies a concentrated binary sum forces

Take $`n=\lfloor\log_2 p\rfloor`$, a prime $`p\ge3`$, and $`y\in\mathbb F_p^\times`$. Let $`\mu_n`$ be the law of the sum of independent fair binary digits on $`1,y,\ldots,y^{n-1}`$ and put $`A=-\ln\max_x\mu_n(x)`$, $`h=A/n`$, $`w=\ln(1/h)`$. Write
```math
 E(a)=\frac1n\sum_{i=0}^{n-1}\sin^2(\pi a y^i/p),\qquad
 N(v)=\#\{a\in\mathbb F_p:E(a)\le v\}.
```
Include the constant character. There are absolute constants such that, when $`w`$ is sufficiently large, simultaneously for every $`t\ge0`$,
```math
     \ln\frac{p}{N(e^{-t})}
       \le \left(1+O(1/w)\right)
                    \frac{A}{w}\,t+O(Aw^2).                            \tag{1}
```
In particular, along every sequence with $`h\to0`$, for each fixed $`0<c<\ln2`$,
```math
       N\!\left(\exp\left[-\frac{c\ln(1/h)}h\right]\right)
             \ge p^{\,1-c/\ln2-o(1)}.                                  \tag{2}
```
This includes high-order multipliers at every prime. For the ordinary count $`K=|\mathrm{supp}(\mu_n)|`$, (2) holds with $`h=(\ln K)/n`$ along every sequence where this tends to zero. Indeed $`A\le\ln K`$ and the cutoff increases when $`h`$ increases near zero. At the ordinary support rate, using only the binary expansion of wider digits gives a cutoff of order $`\exp(-c/h)`$. The extra factor $`\ln(1/h)`$ in the exponent follows from consecutive shifts of the same set of digit positions. [Earlier sine-digit count](../../solved-conjectures/research/lehmer-mahler-measure/the-spectral-gap-and-the-height-of-all-additive-relations.md#how-many-almost-invariant-characters-a-small-binary-set-forces)

## How many sites can have distinct wider-digit sums?

Call a set of sites $`B`$-dissociated when all words on those sites with digits $`0,\ldots,B-1`$ have different sums. Let $`b_2`$ be the maximum binary-dissociated size on the full word. Conditioning on the digits outside such a set gives $`A\ge b_2\ln2`$. Also
```math
                  \ln K\le C A(1+w).                                   \tag{3}
```
One proof expresses each binary endpoint by nonnegative integer coefficients of total at most $`n`$ and chooses such a representation with fewest occupied positions. Its occupied set must be binary-dissociated. Otherwise orient a signed relation to subtract from at least as many sites as it adds to, and apply it repeatedly until one occupied site disappears. This preserves nonnegativity and never increases the total. Padding the support to $`b_2`$ positions and counting the coefficients by stars and bars gives $`K\le\binom{n}{b_2}\binom{n+b_2}{b_2}`$. The binomial estimate and monotonicity in $`b_2`$ give (3). [Bedert, Proposition 1](https://link.springer.com/article/10.1007/s00493-023-00069-w)

Put $`J=\lceil n/w\rceil`$, $`m=n-J+1`$, $`B=1+\lceil e^w\rceil`$, and select a largest $`B`$-dissociated set $`D`$ of sites among the first $`m`$. Write $`b=|D|`$. For large $`w`$ one has $`1\le b\le b_2`$, since $`A\ge\ln2`$ and $`B<p`$. Define $`f_i(a)=|\cos(\pi a y^i/p)|`$. Each site in the whole word lies in at most $`b`$ of the $`J`$ translates $`D+j`$ with $`0\le j<J`$. Fourier inversion, $`0\le f_i\le1`$, and Hölder give
```math
 e^{-A}\le \mathbb E_a\prod_{i=0}^{n-1} f_i(a)
 \le \mathbb E_a\prod_{i\in D} f_i(a)^{J/b}.
```
Indeed apply Hölder to the $`J`$ translated products, each raised to power $`1/b`$. Multiplication of the uniform frequency by $`y^j`$ makes all the resulting integrals the same. Set $`k=\min(B-1,\lfloor J/(2b)\rfloor)`$. Since $`b\le A/\ln2`$, one has $`k\ge c_0 e^w/w`$. Replacing the exponent by $`2k`$ gives an upper bound. Each Fourier expansion of $`\cos^{2k}(\pi z)`$ has harmonics from $`-k`$ to $`k`$. A nonzero choice of these harmonics cannot sum to zero on $`D`$, by the defining digit independence. Therefore
```math
        e^{-A}\le\left[4^{-k}\binom{2k}{k}\right]^b,\qquad
        b\le\frac{2A}{w-\ln w-C_0}.                                    \tag{4}
```
In fact (4) gives $`b\ll A/w`$. Substitution into $`J/(2b)`$ makes $`k\gg e^w`$, so the denominator in (4) improves to $`w-O(1)`$. The central binomial estimate used in both steps is $`4^{-k}\binom{2k}{k}\le C/\sqrt{k}`$.

## Increasing the alphabet and returning to the same binary word

Let $`Y_L(m)`$ count outputs at the first $`m`$ sites using digits $`0,\ldots,L-1`$. For every $`L\ge2`$,
```math
                      \ln Y_L(m)\le b\ln L+O(Aw^2).                     \tag{5}
```
For $`L\le2B`$ split each digit into binary places, giving $`Y_L(m)\le K^{\lceil\log_2 L\rceil}`$. For $`L>2B`$ choose the lexicographically first digit word at each endpoint. The set of its positions with digits in $`[B-1,L-B]`$ is $`B`$-dissociated. Otherwise one orientation of a nonzero relation with coefficients of absolute value at most $`B-1`$ gives an earlier admissible word. There are at most $`b`$ such positions. On the other positions write the digit as a digit below $`B`$ plus either $`0`$ or $`L-B`$. Thus
```math
             Y_L(m)\le K^{1+\lceil\log_2 B\rceil}
                            \sum_{j=0}^{b}\binom{m}{j}L^j .
```
The binomial sum without the weights has logarithm $`O(A(1+w))`$ by $`b\le A/\ln2`$ and $`w`$ large. Equation (3) yields (5). The same coefficient of $`\ln L`$ follows from the general digit-box comparison. [Comparison from any smaller box](../../solved-conjectures/research/lehmer-mahler-measure/how-the-dissociated-rank-changes-with-the-digit-width.md)

Fix $`t\ge0`$ and use $`L=\lceil C_1 w e^{t/2}\rceil`$. Give the independent digits $`0,\ldots,L-1`$ masses proportional to $`\sin^2(\pi(j+1)/(L+1))`$. Denote their output law at width $`i`$ by $`\nu_i`$. In counting measure let $`f=\sqrt{\nu_n}`$, a unit vector. Translating a single digit has affinity $`\cos(\pi/(L+1))`$, the overlap of the first sine vector on the interval with its unit translate. Pushing forward by summation increases affinity by Cauchy–Schwarz on each fiber. The expected lazy Laplacian energy of $`f`$ is consequently at most $`(1-\cos(\pi/(L+1)))/2`$. For sufficiently large absolute $`C_1`$ its squared norm on the modes of energy above $`e^{-t}`$ is at most $`1/w^2`$.

Put $`W=\ln(p/N(e^{-t}))`$. If $`W\ge 2\ln w+1`$, take the $`M=\lfloor e^W/w^2\rfloor`$ most probable values of $`\nu_n`$, and call that set $`S`$. Each unit character has squared norm $`|S|/p`$ on $`S`$. Consequently the restriction of a unit vector from the span of the $`N(e^{-t})`$ low characters to $`S`$ has norm at most $`\sqrt{M N(e^{-t})/p}`$, by the Hilbert–Schmidt bound. Adding the norm of the remaining component of $`f`$ gives $`\nu_n(S)\le4/w^2`$. Every other point has mass at most $`1/M`$. The Shannon entropy $`\mathcal H`$ thus satisfies
```math
       \mathcal H(\nu_n)\ge(1-4/w^2)(W-2\ln w-1).
```
The inequality also holds when its right side is negative. For the narrow interval where the integer part matters, $`\lfloor e^W/w^2\rfloor\ge e^W/(2w^2)`$ once $`W\ge2\ln w`$.

The entropy increments of these geometric digit sums decrease with the width. Indeed $`\mathcal H(\nu_{i+1})-\mathcal H(\nu_i)`$ is the mutual information between the first digit and the full $`(i+1)`$-digit sum, since $`y`$ acts invertibly on the group. Adding the next independent digit is a channel on the sum, so cannot increase that mutual information. Starting with entropy zero gives $`\mathcal H(\nu_n)\le (n/m)\mathcal H(\nu_m)\le(n/m)\ln Y_L(m)`$. Here $`n/m=1+O(1/w)`$, while $`\ln L\le t/2+O(\ln w)`$. Substitution of (4) and (5) proves (1). Taking $`t=c w/h`$ in (1), and using $`h w^2\to0`$ and $`\ln p/n\to\ln2`$, gives (2).

## Summing the ranks at consecutive digit widths

Let $`Z=\min(w,t)`$ and assume $`Z`$ is sufficiently large. Put $`K=|\mathrm{supp}(\mu_n)|`$. A refinement of (1) distinguishes the size of the binary support from the height of its highest atom:
```math
 \ln\frac p{N(e^{-t})}\le
 \left(1+O(Z^{-1})\right)
 \left(\ln K+2A\ln(1+Z)+
       \frac{A(t-2w)_+}{w-C}+O(A)\right).                      \tag{7}
```
For $`t\to\infty`$ with $`t\le w`$, the extra cost above $`\ln K`$ inside the parentheses is at most $`2A\ln t+O(A)`$. The argument adds the costs at the individual digit widths.

Use $`J=\lceil n/Z\rceil`$ in the definition of the prefix $`m`$. Write $`b_s`$ for the maximum number of $`s`$-dissociated sites in this prefix. For every $`s\ge2`$ the translated-mask proof with $`k=\min(s-1,\lfloor J/(2b_s)\rfloor)`$ gives
```math
 b_s\le \frac{2A}{\min(\ln s,w-\ln Z)-C_2}
```
whenever the denominator is positive, with $`b_s\le A/\ln2`$ at every width. A zero rank satisfies both bounds automatically.

Write $`Y_H=Y_H(m)`$. The digit-box comparison (1) in the linked note states that for $`L\ge H\ge s\ge2`$,
```math
                 \ln(Y_L/Y_H)\le b_s\ln\frac{L-s+1}{H-s+1}.
```
Apply it first at $`H=2^j`$, $`L=2H`$, $`s=\lfloor H/(1+\ln H)\rfloor`$. The first bounded number of dyadic scales costs $`O(A)`$ by the binary rank bound and the same comparison with $`s=2`$. At the later scales with $`\ln H\le w+O(1)`$, the numerator of the rank estimate is $`2A`$ and its denominator is at least $`\ln H-\ln\ln H-O(1)`$. Indeed $`\ln s\ge\ln H-\ln\ln H-O(1)`$, and $`w-\ln Z\ge w-\ln w`$. The function $`v-\ln v`$ is increasing for $`v>1`$. Also $`\ln((2H-s+1)/(H-s+1))=\ln2+O(1/\ln H)`$. Thus the $`j`$th step costs at most $`2A/j+O(A\ln(2j)/j^2)`$. Summing the harmonic series up to the first dyadic endpoint above the desired width, or stopping at the first dyadic endpoint above $`2e^w`$, gives
```math
        \ln Y_L\le \ln K+2A\ln(1+\min(\ln L,w))+O(A)
                  +\frac{2A(\ln L-w)_+}{w-C_3}.
```
To see the last term, take the one remaining digit-box step from the stopped width $`H`$ with $`s=\lfloor H/2\rfloor`$. The logarithm of the expansion factor is at most $`\ln(L/H)+O(1)`$. The preliminary bound $`b_s\ll A/w`$ gives $`J/(2b_s)\gg e^w`$, since $`Z\le w`$. A second use of the same central binomial estimate therefore gives the denominator $`w-C_3`$. [Digit-box comparison and proof](../../solved-conjectures/research/lehmer-mahler-measure/how-the-dissociated-rank-changes-with-the-digit-width.md#redistributing-weight-in-the-smaller-box)

Finally use $`L=\lceil C_1 Z e^{t/2}\rceil`$. The entropy projection now yields $`W\le(1+O(1/Z))\ln Y_L+O(\ln Z)`$, and $`\ln L=t/2+O(\ln Z)`$. The $`O(\ln Z)`$ term is absorbed in $`O(A)`$: Hölder on the $`n`$ single sites gives $`e^{-A}\le p^{-1}\sum_a|\cos(\pi a/p)|^n\ll n^{-1/2}+1/p`$ by comparison with a Gaussian integral on the centered interval. Substitution proves (7).

There is a complementary estimate with coefficient exactly one on the binary support cost. For $`1\ll t\le w`$ it gives

```math
               W\le \ln K+4A\ln t+O(A).
```

To see this, keep the prefix of length $`m=n-\lceil n/w\rceil+1`$. The last $`n-m`$ sites are a scalar copy of a subinterval of that prefix. Any set of sites with distinct $`s`$-digit sums restricts to such a set in each part, so its size in the full window is at most $`2b_s`$. Apply the dyadic comparison to the full window, starting at the actual binary count $`K`$. At $`L=\lceil C_1 e^{t/2}\rceil`$ its integrated rank cost is at most $`4A\ln t+O(A)`$ by the same harmonic sum. The sine-digit vector on this full box has at least half its squared norm on the low modes. Its support size is at most $`Y_L(n)`$, so the Hilbert–Schmidt bound gives $`N(e^{-t})Y_L(n)/p\ge1/2`$. This proves the estimate.

## Sharpness and the order hypothesis

For $`y=1`$, $`A=\frac12\ln n+O(1)`$ by the central binomial estimate. All the eigenvalues are simply $`\sin^2(\pi a/p)`$. At the cutoff in (2), with fixed $`0<c<\ln2`$, direct counting gives $`\ln N/\ln p\to1-c/\ln2`$. Thus the exponent in (2) cannot be increased uniformly over all multipliers. This example has order one. Any improvement for multipliers of order greater than $`p^{1/3}`$ can use that additional arithmetic information.

Writing $`U=\ln(1/\lambda_n)`$ for the first positive energy, putting $`t=U+\ln2`$ in (1) gives
```math
             \frac{A}{n}\ge (\ln2-o(1))\frac{\ln U}{U}
                          \qquad(U\to\infty).                            \tag{6}
```
It suffices to consider $`h\to0`$, since otherwise the comparison is immediate along subsequences bounded away from zero. Now $`N(e^{-t})=1`$ and $`Aw^2=o(n)`$, giving $`hU\ge(\ln2-o(1))\ln(1/h)`$. When $`h\le (\ln U)^2/U`$ the last logarithm is at least $`\ln U-2\ln\ln U`$. The complementary range gives (6) directly. The same binomial example attains this constant for the largest atom.

For the conjecture, (2) forces a positive power of $`p`$ distinct frequencies to stay in a prescribed very low band along any sequence of deficient binary sums. Excluding that many frequencies uniformly at the high-order multipliers remains open.

The [direct first-eigenvalue proof and examples of increasing order](the-sharp-peak-probability-bound-from-the-first-eigenvalue.md) give the same sharp constant in (6). At high order the [congruent-power argument](a-log-log-gain-in-ordinary-binary-growth-from-a-sparse-fourier-band.md) yields a further log-log factor for deep cutoffs.
