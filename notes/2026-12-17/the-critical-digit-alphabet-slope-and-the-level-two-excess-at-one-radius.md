# The critical digit-alphabet slope and the level-two excess at one radius

Write $`\lambda=\ln M(P_0)`$ for the log Mahler measure of the degree-ten Lehmer polynomial. For an odd prime $`p`$ let $`n=\lceil\log_2p\rceil`$ and $`S_n(x)`$ be the ordinary binary subset sums of $`1,x,\ldots,x^{n-1}`$. At a fixed slope $`\sigma>0`$ put $`L=\lceil n e^{\sigma n}\rceil`$. Consider the assertion that at a density-one set of primes,

~~~math
          |L S_n(x)|\ge e^{\lambda n}\qquad
               \text{for every }x\in\mathbb F_p^\times
                    \text{ of order greater than }\sqrt p.                 \tag{1}
~~~

The sumset here takes digits $`0,\ldots,L`$ independently. Density one is relative to the primes.

For a minimal polynomial $`P`$ of a nontorsion algebraic unit let $`d=\deg P`$ and $`H=\ln M(P)`$. The transition for (1) is exactly

~~~math
                     \sigma_*=\sup_P\frac{(\lambda-H)_+}{d}.
~~~

In fact (1) holds precisely at the positive slopes $`\sigma\ge\sigma_*`$. At each such slope it holds at every sufficiently large prime. A finite degree cutoff $`D`$ gives an approximation to $`\sigma_*`$ with additive error at most $`\lambda/(D+1)`$. A positive $`\sigma_*`$ is attained and forces every ordinary width $`m>2\ln2/\sigma_*`$ to lose to the benchmark. Conversely an ordinary loss at $`m\ge4096`$ requires $`m>(9/14)\ln2/\sigma_*`$. In the case $`\sigma_*=0`$ the benchmark is optimal.

The finite-list theorem for the large alphabet identifies a violation at a sufficiently large prime with the reduction of a polynomial having $`H+\sigma d<\lambda`$. Equality is included on the side where (1) holds. For each fixed polynomial violating the inequality on costs, its field has a positive proportion of primes with a degree-one reduction of order $`>\sqrt p`$. This uses the fixed-field prime ideal theorem, the norm product for small orders, and the shifted-prime divisor estimate. Hence one fixed violation prevents density one. The bound on the degree tail follows from $`H\ge0`$. Within the degree cutoff only polynomials of measure at most $`e^\lambda`$ need be tested, and these lie in a finite coefficient box. The same finiteness proves attainment of a positive supremum by first restricting to ratios at least half of that supremum. [Large-alphabet finite-list theorem](../2026-12-16/which-finite-list-governs-a-digit-sumset-at-exponential-alphabet-size.md) · [Order estimate in a fixed field](on-slow-multipliers-with-nearly-full-digit-boxes-at-scattered-positions.md#prime-selection)

## From the prime cycles to a finite-radius upper bound

Use the scores $`g_m=\min_P(d\ln2+\ln\|P^{[m]}\|_1)`$ and the individual score $`t_m`$ of $`P_0`$. The roots in $`P^{[m]}`$ are raised to the power $`m`$ with multiplicities retained. Write $`w_m=(2g_m-g_{2m})-(2t_m-t_{2m})`$ and form the corrected three-value level-two excess,

~~~math
           R(X)=\sum_{m\ge4096}\frac{w_m}{\sinh(2m/X)},\qquad X\ge2 .
~~~

Here $`w_m\ge0`$ at every index in the sum. If $`g_m<t_m`$, every winner has degree at least 56 and $`w_m\ge26\ln2`$. A degree-$`d`$ competitor has log score between $`mH+d\ln2`$ and $`mH+2d\ln2`$. [Three values of the generating function and positivity](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md#a-lower-bound-for-the-first-drop-width-from-one-radius)

Suppose (1) holds at slope $`\sigma`$ and put $`B_\sigma=9\ln2/(14\sigma)`$. Any strict loss at $`m\ge4096`$ would give a winner with $`m(\lambda-H)>(d-20)\ln2`$, since $`t_m\le m\lambda+20\ln2`$. As $`\lambda-H\le\sigma d`$ and $`d\ge56`$, it follows that $`m>B_\sigma`$. The same argument at $`\sigma_*`$ proves the claimed lower bound for the location of a strict loss when $`\sigma_*>0`$. Conversely a polynomial attaining $`\sigma_*>0`$ has score at most $`mH+2d\ln2<m\lambda`$ whenever $`m>2\ln2/\sigma_*`$.

If $`B_\sigma\ge8192`$ and $`2\le X\le B_\sigma/4`$, the following upper estimate holds with an absolute implied constant,

~~~math
              \frac{R(X)}{X}\ll (B_\sigma+X)e^{-B_\sigma/X}.              \tag{2}
~~~

Indeed both widths $`m,2m`$ have the benchmark score when $`4096\le m\le B_\sigma/2`$, so $`w_m=0`$ there. The remaining $`w_m`$ are $`O(m)`$ by testing the benchmark and using nonnegativity of the scores. For these indices $`2m/X\ge4`$, so the kernel is $`O(e^{-2m/X})`$. Summing this geometric tail with the factor $`m`$ gives (2). This upper bound requires the prime-cycle inequality at just one fixed slope.

## From one finite radius to all sufficiently large primes

Suppose $`R(X)\le AX`$ at one $`X\ge2`$ with $`A>0`$, and set

~~~math
                 S=X\,\mathop{\mathrm{arctanh}}
                          \big(e^{-A/(13\ln2)}\big).
~~~

If $`S>4096`$ then every nontorsion unit satisfies

~~~math
                        H+\frac{2d\ln2}{S-1}\ge\lambda.                  \tag{3}
~~~

Indeed take $`H<\lambda`$ and let $`M=\max(4096,\lfloor2d\ln2/(\lambda-H)\rfloor+1)`$. Every $`m\ge M`$ has $`g_m<m\lambda`$. Keeping the terms at those widths in the positive excess gives

~~~math
 R(X)\ge26\ln2\sum_{m\ge M}\frac1{\sinh(2m/X)}
       \ge13(\ln2)X\ln\coth(M/X).
~~~

The integral of the decreasing kernel gives the second inequality. Inverting it yields $`S\le M`$ and proves (3). In particular $`\sigma_*\le 2\ln2/(S-1)`$. At every fixed slope this large or larger the digit sums in (1) reach the benchmark exponent at **all sufficiently large primes**. Thus a sequence of such observations with $`S\to\infty`$ would exclude all drops. Obtaining that sequence remains open.

There is a further consequence for ordinary binary digits. At every sufficiently large prime and multiplier of order at least $`n`$, put $`g=\ln|S_n(x)|/n`$. For sufficiently small $`g`$ the marked inverse estimate supplies one nontorsion unit with $`H+(d/n)(v-\ln v-C)\le g+Cg^3`$, where $`v=\ln(1/g)`$ and $`C`$ is absolute. Multiply (3) by the smaller of one and $`(S-1)(v-\ln v-C)/(2n\ln2)`$ to obtain

~~~math
        g+Cg^3\ \ge\ \lambda\min\left\{
            1,\frac{(S-1)(v-\ln v-C)}{2n\ln2}
                         \right\}.                                        \tag{4}
~~~

In fact along any sequence of eligible marks with $`g\to0`$ and bounds as above, one has the sharper estimate

~~~math
          n g\ \ge\ \left(\frac{\lambda}{\ln2}-o(1)\right)
                     S\ln(1/g).                                           \tag{5}
~~~

For this sharpening, the marked units have $`H\to0`$ and $`d\to\infty`$ by finite coefficient boxes. Uniformly at $`m\asymp d`$ their powered coefficient norms satisfy $`\ln\|P^{[m]}\|_1\le mH+o(d)`$. This follows from Bilu equidistribution applied to the powers of absolute height $`mH/d\to0`$, reflection of the outside roots into the disk, and Parseval. The cited coefficient estimate applies to any such sequence of ordinary widths, which gives uniformity on compact ranges of $`m/d`$. Fix $`0<\epsilon<1`$. Thus $`g_m<m\lambda`$ throughout $`(1+\epsilon)d\ln2/(\lambda-H)\le m\le 2d\ln2/(\lambda-H)`$ eventually. The elementary score bound extends the strict inequality to all larger widths. Keeping this tail gives $`S\le(1+\epsilon)d\ln2/(\lambda-H)+1`$ eventually. Let $`\epsilon`$ tend to zero and use $`d\le(1+o(1))ng/v`$ from the marked inverse estimate to get (5). [Marked degree and measure, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Reflected-root coefficient estimate](how-many-prime-field-digits-one-short-graeffe-score-certifies.md#reading-a-slow-prime-in-the-fricke-test)

In particular, if $`n/S\to\infty`$, the ordinary support has log size at least $`(\lambda/\ln2-o(1))S\ln(n/S)`$. To see this, only subsequences with $`ng=O(S\ln(n/S))`$ need consideration. On those $`g\to0`$ and $`\ln(1/g)\ge\ln(n/S)-\ln\ln(n/S)-O(1)`$, so (5) applies. The radius and the bound on its excess may vary with the mark.
