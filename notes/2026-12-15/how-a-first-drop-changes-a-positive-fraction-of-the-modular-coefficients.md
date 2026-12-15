# How a first drop changes a positive fraction of the modular coefficients

Write $`G_N`$ for the minimum of $`2^{\deg P}L(P^{[N]})`$ over monic irreducible nontorsion integer unit polynomials. Here $`P^{[N]}`$ raises every root to its $`N`$th power with multiplicity, and $`L`$ is the sum of the absolute values of the coefficients. Let $`T_N`$ denote the score of the degree-ten Lehmer polynomial and $`\tau`$ its Mahler measure.

At fixed congruence level the ordinary generating function of the raw scores already exceeds the coefficient-growth bound for weakly holomorphic modular forms. The parity transform retains enough information to detect a first drop at a known range of scales. [Coefficient growth of the raw series](a-theta-lift-of-the-first-dyadic-drop-and-its-modular-weight.md)

Take the bits $`c_m=(G_{64m^6}/1024)\bmod2`$. For odd $`n`$ set $`f_n=(\sum_{d\mid n}c_d)\bmod2`$, taking values in $`\{0,1\}`$, and set $`f_n=0`$ for even $`n`$. These are the coefficients of the parity series $`F`$ obtained from the divided logarithmic derivative of the Graeffe Euler product. Write $`f_n^0`$ for the coefficients of its modular benchmark $`F_0=\bar\Delta(q)+\bar\Delta(q^{31})`$ over $`\mathbb F_2`$. Thus $`f_n^0=1`$ exactly on odd squares and 31 times odd squares. [Parity series and the level-31 form](a-weight-twelve-cusp-form-test-at-primes-and-their-squares.md#the-divided-logarithmic-derivative)

If the minimum falls below the benchmark at any dyadic width of at least 64, let $`M`$ be the first index prime to 31 with $`c_M=0`$. Such an index exists by the score comparison, and $`M\ge2`$. The ordinary score width associated with this index is $`64M^6`$. Set $`b=(17/6)^{1/6}`$. For every real $`X\in[3M,6M]`$,

~~~math
 \#\{1\le n\le X:f_n\ne f_n^0\}
 \ \ge\ \frac{15}{31}\left(1-\frac b3\right)X-O(1).
~~~

The constant in front of $`X`$ exceeds $`0.29`$ and the additive constant is absolute. In particular any sufficiently late first parity failure is visible on a dyadic prefix on which more than 29 percent of *all* coefficients disagree. This also gives a test at a single real argument of the ordinary generating function per dyadic scale.

## From one missing coefficient to a finite transition interval

The established comparison gives $`c_1=1`$, $`c_{31m}=0`$, and $`c_m=0`$ at an index $`m`$ prime to 31 precisely when $`G_{64m^6}<T_{64m^6}`$. At a strict drop of this kind, the winning unit polynomial $`Q`$ has degree $`d\ge56`$. This uses the certified bounded-degree comparison at all ordinary widths at least 4096. [Integrality and ordinary-width comparison](a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves) · [Degree bound for a strict winner](a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization)

Put $`N=64M^6`$ and $`\mu=M(Q)`$. From $`2^d\mu^N\le G_N<T_N\le2^{20}\tau^N`$ we obtain $`N\log(\tau/\mu)>(d-20)\log2`$. At any integer width $`s\ge(17/6)N`$ we have

~~~math
 \frac{s}{N}\ \ge\ \frac{2d-10}{d-20}
     =2+\frac{30}{d-20}.
~~~

Consequently the same polynomial has score at most $`2^{2d}\mu^s<2^{10}\tau^s\le T_s`$. The two score bounds used here follow directly from $`M(A)\le L(A)\le2^{\deg A}M(A)`$ applied to a monic polynomial and from $`M(Q^{[s]})=\mu^s`$. This proves

~~~math
 c_m=\mathbf1_{31\nmid m}\quad(m\lt M),\qquad
 c_m=0\quad(m\ge bM).
~~~

Only the indices in the interval $`[M,bM)`$ can have undetermined bits.

## Where the coefficient must flip

For any odd $`n`$ prime to 31 with $`n\ge bM`$, if every proper divisor of $`n`$ is smaller than $`M`$, all its proper divisors have their benchmark bits. The divisor $`n`$ itself has the opposite bit. Thus $`f_n=1-f_n^0`$. The following three sets of indices satisfy this condition.

| Range of $`n`$ | Coprimality condition | Fraction in complete periods |
| --- | --- | --- |
| $`bM\le n<3M`$ | $`\gcd(n,2\cdot31)=1`$ | $`15/31`$ |
| $`3M\le n<5M`$ | $`\gcd(n,2\cdot3\cdot31)=1`$ | $`10/31`$ |
| $`5M\le n<6M`$ | $`\gcd(n,2\cdot3\cdot5\cdot31)=1`$ | $`8/31`$ |

Indeed the smallest possible prime divisor is respectively 3, 5 or 7. Each interval count differs from its length times the indicated density by an absolute constant, also after truncating any interval at $`X`$. From $`3M`$ to $`5M`$ the resulting lower bound divided by $`X`$, omitting endpoint errors, is monotone since its numerator is affine. The same holds between $`5M`$ and $`6M`$. At the three endpoints its values are

~~~math
 \frac{15(3-b)}{93},\qquad
 \frac{15(3-b)+20}{155},\qquad
 \frac{15(3-b)+28}{186}.
~~~

The first is the smallest, since $`17/15<b<119/100`$. This proves the claimed inequality. There is a power of two in $`[3M,6M)`$ for every $`M`$. Also the benchmark has only $`O(\sqrt X)`$ nonzero coefficients up to $`X`$, so at a sufficiently late drop more than 29 percent of the actual coefficients are one on that prefix. A uniform upper bound of 29 percent on every dyadic prefix beyond a specified onset would therefore reduce the possible first-drop indices to a bounded range. A bound only on the limiting coefficient density does not give this finite-scale estimate.

## An Abel estimate directly on the generating function

Use the integer lifts and put $`D(q)=\sum_{n\ge1}|f_n-f_n^0|q^n`$. For every $`N\in[2M,4M]`$ set $`t=N/M`$. Summing the entries of the table against $`e^{-n/N}/N`$ gives

~~~math
 \frac{D(e^{-1/N})}{N}\ \ge
 \ \frac{15e^{-b/t}-5e^{-3/t}-2e^{-5/t}-8e^{-6/t}}{31}
 - O(M^{-1}).
~~~

The estimate is uniform. Each coprimality condition has fixed period and a bounded partial-sum error, so partial summation gives an error $`O(1/N)`$ against the normalized exponential on each interval. The expression on the right, before the error, is strictly greater than $`1/5`$ for $`2\le t\le4`$. To check this, replace $`b`$ by $`6/5`$ for a lower bound and set $`s=1/t`$. After multiplication by $`31e^{6s/5}`$ the sign of the derivative of the numerator with respect to $`s`$ is the sign of a strictly decreasing function, namely $`-18+15e^{-9s/5}+10e^{-19s/5}+48e^{-24s/5}`$. Hence the minimum is at an endpoint. At $`t=2`$ and $`t=4`$ the respective numerators exceed $`6.5`$ and $`6.3`$, both larger than $`31/5`$. The same lower bound up to $`O(M^{-1/2})`$ holds with the ordinary $`0,1`$ lift of $`F`$ in place of $`D`$, since their difference is supported on the two families of squares.

There is also a uniform test including **every** early index. A drop implies $`D(e^{-1/N})/N>1/100`$ for some dyadic $`N\in[2M,4M)`$. For $`M\ge6`$ the first row of the table alone contains at least $`M/2`$ indices. Indeed an interval of length $`h`$ contains at least $`h/2-1`$ odd integers and at most $`h/62+1`$ odd multiples of 31, and $`(15/31)(3-b)M-2\ge M/2`$ in this range. Each term is at least $`e^{-3/2}/(4M)`$ after normalization. For $`2\le M\le5`$ at least one of $`2M-1,2M+1`$ is prime to 31 and both are in the first interval. Its normalized contribution alone is at least $`e^{-5/4}/20>1/100`$. With no drop, $`D`$ vanishes identically. An independent proof of the one-percent upper bound at **all** dyadic arguments would thus prove the sharp benchmark conjecture. The modular identity for the benchmark itself leaves this upper bound for the unrestricted minimum open.

## A mean-square test against a classical modular form

Let $`\mathcal F(q)=\sum_{n\ge1}f_nq^n`$ over the integers and $`\theta(q)=\sum_{j\in\mathbb Z}q^{j^2}`$. The benchmark with the same integer coefficient convention is the classical weight-one-half form

~~~math
 \mathcal T(q)=\frac{\theta(q)-\theta(q^4)+\theta(q^{31})-\theta(q^{124})}{2}.
~~~

Indeed the two families of odd squares in its support are disjoint after the indicated dilation. Its theta transformation law holds, for instance, on $`\Gamma_1(496)`$. [Theta lifts with integer coefficients](weight-one-half-theta-series-from-the-candidate-score-parities.md)

Since the squared absolute value of each coefficient difference equals its absolute value, Parseval gives an exact mean-square identity at $`r_N=\exp(-1/(2N))`$,

~~~math
 \frac1{2\pi N}\int_0^{2\pi}
     |\mathcal F(r_N e^{i\phi})-\mathcal T(r_N e^{i\phi})|^2\,d\phi
     =\frac{D(e^{-1/N})}{N}.
~~~

Thus a bound of $`1/100`$ on this normalized mean square for every dyadic $`N`$ is equivalent to absence of a first drop. The only inputs needed to obtain this tolerance from the scores are the winning-degree bound, the two elementary measure comparisons and the exact divisor formula. For a sufficiently late first drop the mean square exceeds $`1/5`$ on the indicated scale. Proving the upper bound requires control on the choice of minimizer across widths.
