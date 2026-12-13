# Dense visits to a square-root interval force distinct binary sums

Put $`n=\lceil\log_2p\rceil`$ for an odd prime $`p`$. Fix $`0<\eta<1`$. Outside at most $`X^{1-c_\eta}`$ primes in each sufficiently large dyad $`X<p\le2X`$, the following statements hold simultaneously for every $`x`$ of multiplicative order greater than $`2n`$, every $`s\ne0`$, and every translated interval $`I\subset\mathbb F_p`$ of diameter at most $`\sqrt p`$. A translated interval of diameter $`R`$ here is the reduction of $`[a,a+R]\cap\mathbb Z`$. Let
```math
       J=\{0\le j\lt n:sx^j\in I\},\qquad b=|J|.
```
If $`b\ge\eta n`$, any two different subsets of $`J`$ of the same cardinality have different sums of the powers $`x^j`$. In particular
```math
       |\Sigma_n(x)|\ge\binom b{\lfloor b/2\rfloor}
                \ge\frac{2^b}{b+1},\qquad
       b\le \log_2(1+bR)+\log_2(b+1),                                \tag{1}
```
where $`\Sigma_n(x)`$ contains all binary sums over the full window. The prime exceptions depend only on the density, with $`c_\eta>0`$. The interval and the visiting set can both be chosen after seeing the multiplier and the prime.

Thus on a relative-density-one set of primes, any sequence of such multipliers with $`\ln|\Sigma_n(x)|=o(n)`$ has $`o(n)`$ visits to every arithmetic progression of diameter $`\sqrt p`$ in its own step units, uniformly in the start and nonzero step. For any fixed $`0<\delta\le1/2`$, the maximum fraction of visits over all multipliers, dilations and intervals of diameter $`p^\delta`$ tends to $`\delta`$ in prime density. Indeed one can take $`\eta<\delta`$ in (1). The lower bound uses $`x=2`$ and the ordinary integers $`1,2,\ldots,2^{\lfloor\delta\log_2p\rfloor}`$ restricted to powers of two. This works even with the lower order cutoff $`p^{1/3}`$ outside a relative-density-zero set. These density-one statements follow by diagonalizing the fixed-density exceptional estimates when needed. [Order estimate and a centered all-prime bound](how-many-small-integer-residues-can-a-slow-power-list-have.md#the-sharp-visit-density-on-almost-all-primes)

## Finding a short stride with a rational multiplier

Represent all visits by integers $`y_j`$ in a single interval of diameter $`R\le\sqrt p`$. Fix a large integer $`K`$, to be chosen using $`\eta`$ alone. Partition the interval into at most eight pieces of diameter at most $`\sqrt p/3`$, retaining indices of density at least $`\eta/8`$ in one piece. There is a block of bounded length $`D_0=D_0(\eta,K)`$ with density at least $`\eta/16`$ there, by partitioning the exponent window into blocks of that length and discarding the last incomplete block. Choose $`D_0`$ sufficiently large to obtain a cube of dimension $`K+1`$ in these visiting indices. Here is the elementary construction. For a subset of size $`M`$ in a block of length $`D_0`$, some positive shift has intersection of size at least $`M(M-1)/(2D_0)`$ with the original subset, by counting ordered increasing pairs. Iterating on the intersection $`K+1`$ times leaves a point when $`D_0`$ is sufficiently large at the fixed initial density. Adding any subset of the selected positive shifts to that point stays among the original visits. The argument allows coinciding subset sums of the shifts.

Take differences of $`y_j`$ along the first cube direction. On the remaining formal cube these are nonzero signed integers $`w_\epsilon`$ of magnitude at most $`\sqrt p/3`$. They are nonzero because the powers at distinct indices are distinct. Along any one remaining direction $`d_i`$ their ratios are congruent to $`x^{d_i}`$. Cross multiplication makes the ratios equal as rational numbers since the absolute difference of the cross products is at most $`2p/9<p`$. Write these signed rational ratios as $`U_i/V_i`$ in lowest terms with $`V_i>0`$. Then
```math
      w_\epsilon=w_0\prod_i(U_i/V_i)^{\epsilon_i}.
```
At each prime, minimizing the valuation on the full formal cube shows $`\prod_iV_i`$ divides $`w_0`$. Maximizing the absolute value on the cube now gives $`\prod_i\max(|U_i|,V_i)\le\sqrt p`$. For one direction $`d\le D_0`$ this supplies a reduced rational $`r=U/V`$ with
```math
       x^d\equiv U/V\pmod p,\qquad
       2\le H=\max(|U|,V)\le p^{1/(2K)}.                              \tag{2}
```
The order condition rules out $`U/V=\pm1`$. All cube assertions hold even if two formal vertices represent one index, since the values are defined at every formal vertex.

## Obtaining a small integer parameter at the square-root cutoff

Take a densest residue class modulo $`d`$ in the exponent window, with visiting density at least $`\eta`$. In that lane use the index in units of $`d`$. Its length $`N`$ lies between $`n/(2d)`$ and $`2n/d`$ for sufficiently large $`p`$. Set
```math
     L=\min\left(N,\left\lfloor\frac{\ln p}{8\ln H}\right\rfloor\right).
```
Partition the lane into blocks of lengths between $`L/2`$ and $`L`$, allowing integer roundoff (length at least $`L/3`$ is enough). One block has density at least $`\eta`$, hence contains $`t\ge\eta L/3`$ visits. By (2), $`L`$ can be made at least $`100/\eta`$ for all large $`p`$ by choosing $`K`$ sufficiently large. Denote the offsets from the first visit of a first, middle and last visit by $`0,e,e+f`$. Then $`\min(e,f)\ge\eta L/10`$ after adjusting the integer roundoff.

Let $`A_1,A_2`$ be the signed differences of integer lifts from the first to middle and middle to last visit. Both are nonzero and have magnitude at most $`\sqrt p`$. Modulo $`p`$ their ratio is
```math
       \frac{A_2}{A_1}
       =\frac{U^e(U^f-V^f)}{V^f(U^e-V^e)} .                           \tag{3}
```
The factors $`U^e-V^e`$ and $`U^f-V^f`$ are nonzero modulo $`p`$ because the corresponding original exponents differ by at most $`n-1`$. Each cross product in (3) has absolute value at most $`2\sqrt p\,H^{e+f}\le2p^{5/8}`$. Thus (3) is an equality of rational numbers for sufficiently large $`p`$. In lowest terms the numerator stays divisible by $`|U|^e`$ and the denominator by $`V^f`$, since $`U,V`$ are relatively prime. Write the right side as $`M_2/M_1`$ with $`M_1>0`$ and coprime terms. Then $`A_1=gM_1`$, $`A_2=gM_2`$ with an integer satisfying
```math
                    0<|g|\le\sqrt p\,H^{-\min(e,f)}.                  \tag{4}
```
The two fixed anchor indices will be the first and middle visits, called $`i,k`$. Their difference $`A_1=y_k-y_i`$ is determined by $`g,U,V,e,f`$. This saving in the number of possible anchor differences allows the endpoint $`R=\sqrt p`$.

Here are explicit margins for counting (4). If $`H>\exp(4D_0)`$, the minimum defining $`L`$ is its second term for all large $`p`$. Since the unfloored term is at least $`K/4`$, one has $`L\ln H\ge(\ln p)/16`$. Thus $`H^{\min(e,f)}\ge p^{\eta/160}`$. There are $`O(X^{1/K})`$ possible signed rationals (2). Fix $`K>1000/\eta`$ large enough for the preceding roundoffs, so counting those rationals costs less than half the saving in (4). When $`H\le\exp(4D_0)`$ the list of rationals is bounded independently of $`p`$. In that case $`L\gg_{D_0} n`$ and $`H^{\min(e,f)}\ge p^{c(\eta,D_0)}`$ since $`H\ge2`$. In both ranges the number of choices of $`(U,V,g)`$ in the dyad is at most $`X^{1/2-c'_\eta}`$ for some $`c'_\eta>0`$ after decreasing the constant.

## Lifting all visits at once

Set $`m=\lceil\log_2(2X)\rceil`$. For each choice from (2) factor $`VT^d-U`$ over the integers into primitive irreducibles. It has at most $`d\le D_0`$ factors. For the data just enumerated, allow $`i,k,j,e,f`$ to range over the window of length $`m`$, and allow one new integer $`B_j`$ of magnitude at most $`\sqrt{2X}`$. Form the polynomial
```math
       F(T)= B_j(T^k-T^i)-gM_1(T^j-T^i).                               \tag{5}
```
Discard choices with $`|gM_1|>\sqrt{2X}`$. For each irreducible factor $`P`$ of the binomial, exclude the prime divisors of every nonzero resultant of $`P`$ and (5). There are $`X^{1-c'_\eta+o(1)}`$ choices in total. Each nonzero resultant has logarithmic magnitude at most $`O_{\eta}((\ln X)^2)`$. For example, the roots of the binomial have modulus at most $`\max(1,H)`$, and a primitive integer factor has leading coefficient at most $`V`$ in absolute value by Gauss's lemma. Evaluating (5) at the at most $`D_0`$ roots of that factor and using the leading-coefficient formula for the resultant proves the bound. Each resultant contributes at most $`O_\eta(\ln X)`$ prime divisors in the dyad. Decreasing $`c_\eta`$ gives the claimed exceptional-prime count.

At a remaining prime, choose one irreducible factor $`P`$ vanishing at $`x`$ modulo $`p`$, and let $`\alpha`$ be a complex root. Set $`B_j=y_j-y_i`$ in (5) for every visit. Each $`F`$ vanishes at $`x`$ modulo $`p`$, so each vanishes at $`\alpha`$ by the resultant exclusion, including the zero polynomial. The number $`\alpha`$ is nontorsion since $`\alpha^d=U/V\ne\pm1`$. Also $`k-i=de`$, so $`\alpha^k/\alpha^i=r^e\in\mathbb Q\setminus\{1\}`$. Consequently (5) implies for every $`j\in J`$ that
```math
       \alpha^{j-i}
           =1+\frac{y_j-y_i}{y_k-y_i}(\alpha^{k-i}-1)\in\mathbb Q .
```
The integers $`l`$ for which $`\alpha^l\in\mathbb Q`$ form a subgroup of $`\mathbb Z`$ containing $`d`$. Writing its positive generator as $`d'`$, we obtain a signed rational $`r'=\alpha^{d'}\ne0,\pm1`$. The displayed identity expresses the $`y_j`$ as one common affine image of distinct powers of $`r'`$. For subsets of equal cardinality the translation cancels. Any nontrivial equality of sums would give a nonzero integer polynomial at $`r'`$ with coefficients in $`\{-1,0,1\}`$ and leading and constant coefficients of absolute value one, after clearing any initial or negative powers. The rational root test excludes this. Finally a difference of two equal-cardinality sums of the lifts has absolute value at most $`bR<p`$ for all large $`p`$. All the sums remain distinct modulo $`p`$. Sums of $`\lfloor b/2\rfloor`$ lifts have spread at most $`bR`$, proving (1).

## The exact maximum

There is a sharper bound than the second inequality of (1). For $`b\ge2`$ integer points in an interval that are an affine image of distinct powers of a rational number other than $`0,\pm1`$, the diameter satisfies
```math
                               R\ge 2^{b-2}.                             \tag{8}
```
Translate the exponents to start at zero, then divide them by their greatest common divisor and replace the ratio by the corresponding power. Write the new ratio as $`a/c`$ in lowest terms with $`c>0`$, and let $`t`$ be the largest exponent. The integer points are a nonconstant affine image of the integers $`z_l=a^l c^{t-l}`$ on the chosen exponents. The greatest common divisor of the differences $`z_l-z_0`$ is $`|a-c|`$. Indeed one difference is $`a^t-c^t`$, which is coprime to $`c`$. The factors $`c^{t-l}`$ in the other differences may therefore be discarded. The Euclidean algorithm in the exponents gives $`\gcd_l(a^l-c^l)=|a-c|`$ because $`a,c`$ are coprime and the exponents have greatest common divisor one. Multiplying differences by the affine slope makes them integers. Bézout's identity then gives absolute slope at least $`1/|a-c|`$.

Put $`M=\max(|a|,c)\ge2`$ and $`m_0=\min(|a|,c)`$. When $`a>0`$ the endpoint difference divided by $`|a-c|`$ is at least $`M^{t-1}`$. For $`a<0`$ and even $`t\ge2`$, the endpoint difference divided by $`M+m_0`$ is at least $`M^{t-2}`$ by factoring $`M^t-m_0^t`$ by $`M^2-m_0^2`$. For odd $`t`$ this bound follows from $`(M^t+m_0^t)/(M+m_0)\ge M^{t-2}`$. Hence (8) holds whenever $`t\ge b`$. In the remaining case $`t=b-1`$, all exponents occur. For a negative ratio, the endpoint of largest magnitude and its neighbor have opposite signs and difference $`M^{t-1}(M+m_0)`$. This proves (8) also in that case.

It follows that, simultaneously for all real $`R`$ with $`2^{\eta n}\le R\le\sqrt p`$ and $`0<\eta<1/2`$, the maximum number of visits over all intervals of diameter $`R`$, nonzero dilations and eligible multipliers is exactly
```math
                              \lfloor\log_2 R\rfloor+2                   \tag{9}
```
outside the power-saving exceptional set above and primes for which $`-2`$ has order at most $`2n`$. The latter contribute only polynomially many in $`\ln X`$ on the dyad. Indeed (8) applies to every candidate with $`b\ge\eta n`$. To attain the bound take $`x=-2`$, $`s=1/3`$. The first $`b`$ integer values $`(({-2})^j-1)/3`$ have diameter exactly $`2^{b-2}`$. Translating them by the field element $`1/3`$ gives the required dilated powers. Formula (9) also holds with order cutoff $`p^{1/3}`$ on excluding a further relative-density-zero set, by the elementary product estimate for $`(-2)^l-1`$. For a fixed $`0<\delta\le1/2`$ and $`R=p^\delta`$, take $`\eta<\delta`$.

This counts the largest possible number of powers in a short interval at the original prime width. A candidate with subexponential subset-sum growth must place a vanishing fraction of its powers in every such interval. Establishing exponential growth for candidates satisfying this condition remains open.
