# Angular growth and gonality for the first-drop product

Let $`G_m`$ be the minimum of $`2^{\deg P}\lVert P^{[m]}\rVert_1`$ over minimal polynomials of nontorsion algebraic units. Here $`P^{[m]}`$ raises every root to the $`m`$th power with multiplicity, and the norm sums absolute coefficients. A first drop is a strict improvement over the score of the degree-ten Lehmer polynomial at some dyadic width starting at 64. Write $`q=e^{2\pi iz}`$ and form the product of the actual score parities

~~~math
 S=\{m\ge1:G_{64m^6}/1024\text{ is an odd integer}\},
 \qquad V(z)=q^{-30}\prod_{m\in S}(1-q^m)^{24}.
~~~

For a positive real number $`u`$ let $`\ln^+u=\max(0,\ln u)`$. The following angular mean has only two possible asymptotics as $`y\downarrow0`$.

~~~math
 \int_0^1\ln^+|V(x+iy)|\,dx=
 \begin{cases}
 (45/8)\ln(1/y)+O(1) & \text{if the benchmark persists},
 \\ O_S(1) & \text{after a first drop}.
 \end{cases}                                                     \tag{1}
~~~

Thus **any unbounded sequence of these means as the height tends to zero excludes a first drop**. There is also room for approximation. Compare $`\ln|V|`$ to the log modulus of any one nonconstant modular unit on any congruence subgroup. If their mean absolute difference divided by $`\ln(1/y)`$ has lower limit less than $`21/200`$, the benchmark persists. Means here use a common horizontal period. The level and degree of the comparison unit may be arbitrarily large, but it must be fixed as the height tends to zero. These are tests for the sharp benchmark. A separate level-two version below tests the positive gap.

The arithmetic input is the parity dichotomy. If there is no first drop, $`S`$ consists of all positive integers prime to 31, and $`V=\Delta(z)/\Delta(31z)`$. If there is a first drop, $`S`$ is finite. The order 31 comes from the two reciprocal irreducible quintics in the benchmark polynomial modulo two. [Parity dichotomy and degree comparison](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval) · [Product and modular transformations](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

## The angular growth of a modular unit

Let $`\Gamma`$ be a congruence subgroup of $`\mathrm{PSL}_2(\mathbb Z)`$, let $`I`$ be its index, and let $`F`$ be a nonconstant modular unit on its compactified modular curve. Thus $`F`$ has all its zeros and poles at cusps. Let $`D`$ be its degree as a meromorphic function, the sum of its pole orders in local parameters. For the width $`w`$ of infinity put

~~~math
 A_y(F)=\frac1w\int_0^w\ln^+|F(x+iy)|\,dx.
~~~

Then

~~~math
 A_y(F)=\frac{6D}{I}\ln(1/y)+O_F(1),\qquad
 \frac1w\int_0^w\big|\ln|F(x+iy)|\big|\,dx
       =\frac{12D}{I}\ln(1/y)+O_F(1).                            \tag{2}
~~~

The second equality follows by applying the first to $`F`$ and $`1/F`$. The constants in the remainders can depend on the function and its group.

To prove the first equality, give each cusp $`s`$ its width $`w_s`$ and let $`m_s`$ be its pole order, set to zero at a regular cusp or a zero. Represent a reduced rational $`a/c`$, $`c>0`$, by the first column of a matrix in the full modular group. At $`z=x+iy`$ the height in its inverse coordinate is

~~~math
             Y=\frac{y}{c^2((x-a/c)^2+y^2)} .
~~~

The open horoballs $`Y>1`$ are disjoint since two distinct reduced fractions have separation at least $`1/(cc')`$ and the circle tangent at $`a/c`$ has radius $`1/(2c^2)`$. Inside such a horoball of cusp type $`s`$, the local parameter has modulus $`e^{-2\pi Y/w_s}`$. Hence $`\ln^+|F|=2\pi(m_s/w_s)Y+O_F(1)`$ there. The errors are uniform since the group has finitely many cusps. On the complement $`\ln^+|F|`$ stays bounded by compactness on the quotient. For $`y\lt1`$ the horoball centered at infinity makes no contribution.

Put $`X=y^{-1/2}`$. At a denominator $`c\lt X`$ the integral of $`Y`$ over the horizontal chord is

~~~math
             \frac{2}{c^2}\arccos(c/X)=\frac{\pi}{c^2}
                       +O\!\left(\frac{1}{cX}\right).
~~~

Count the chord once modulo horizontal translation by $`w`$, including chords crossing the endpoints. There are at most $`wc`$ centers of a given denominator in one period. All chord errors together are therefore $`O_F(1)`$.

Among primitive pairs $`0\le a\lt wc`$, $`1\le c\le X`$, cusp $`s`$ has proportion $`w_s/I`$ up to an error $`O_\Gamma(X\ln(2X))`$ in the count. Here is a direct count. Fix a principal level $`K`$ contained in the group. The primitive residue columns modulo $`K`$ occur with equal main term. Indeed Möbius inversion on their common divisor only uses integers coprime to $`K`$ for each admissible column. For each such divisor $`k\le X`$ the rescaled triangle has area $`wX^2/(2k^2)`$, and the count in the prescribed residue class is this area divided by $`K^2`$ with error $`O_\Gamma(X/k+1)`$. Summing and adding the convergent main-term tail gives the asserted error. The count across all columns is $`wX^2/(2\zeta(2))+O_\Gamma(X\ln(2X))`$ by the same inversion. In the finite matrix group all primitive columns have the same number of lifts to matrices of determinant one. In the $`I`$ left cosets of $`\Gamma`$ the orbit under right translation by the unit translation matrix that represents cusp $`s`$ has length $`w_s`$. Thus exactly the claimed fraction of the primitive columns has that cusp type, with the simultaneous sign harmless in the projective group.

Giving a column of type $`s`$ the weight $`m_s/w_s`$, the mean weight in the main term is $`\sum_s m_s/I=D/I`$. Partial summation now gives

~~~math
 \frac1w\sum_{c\le X}\frac1{c^2}
  \sum_{\substack{0\le a\lt wc\\(a,c)=1}}\frac{m_{s(a/c)}}{w_{s(a/c)}}
       =\frac{D}{I\zeta(2)}\ln X+O_F(1).
~~~

The count error integrates absolutely against $`X^{-3}`$. Multiplying by the chord factor $`2\pi^2`$ and using $`\ln X=\tfrac12\ln(1/y)`$ proves (2).

## A lower bound independent of the modular level

Abramovich's gonality theorem gives $`D/I\ge7/800`$ for every nonconstant meromorphic function on a congruence modular curve. In particular, (2) supplies an absolute mean log-modulus growth coefficient of at least $`21/200`$ for every nonconstant modular unit. [Abramovich, Theorem 0.1](https://arxiv.org/pdf/alg-geom/9609012#page=1)

For prime $`N`$ the modular unit $`F_N=\Delta(z)/\Delta(Nz)`$ has a pole of order $`N-1`$ at infinity. Its Fricke transform is $`N^{12}/F_N`$. The two cusps are infinity and zero, and the index is $`N+1`$ by reduction modulo $`N`$ on the projective line. Thus $`A_y(F_N)`$ has coefficient $`6(N-1)/(N+1)`$. This gives $`45/8`$ at level 31. [Eta transformation law](https://dlmf.nist.gov/23.18.E5)

For a finite selector, each factor obeys $`\ln^+|1-q^m|\le\ln2`$ and has mean logarithm zero on every circle by its convergent logarithmic series. Its mean absolute logarithm is therefore at most $`2\ln2`$. Including the monomial gives

~~~math
 \int_0^1\big|\ln|V(x+iy)|\big|\,dx\le60\pi y+48|S|\ln2 .
~~~

This proves (1). On the finite branch the normalized mean absolute difference between $`\ln|V|`$ and $`\ln|F|`$ tends to *exactly* $`12D/I`$ for each fixed comparison unit, by the triangle inequality. On the full branch taking $`F=F_{31}`$ makes the difference zero. In particular even a normalized error strictly below $`45/4`$ against this particular unit would suffice. The smaller universal threshold applies without specifying the comparison unit.

## Allowing a different eta quotient at each height

For finitely supported integer exponents $`e_k`$ with $`\sum_k e_k=0`$, put

~~~math
 F(z)=\prod_k\Delta(kz)^{e_k},\qquad
 L=\mathrm{lcm}\{k:e_k\ne0\},\qquad B=\sum_k k|e_k|.
~~~

Assume $`F`$ is nonconstant, and compute $`D,I`$ on $`X_0(L)`$. In (2) each remainder is $`O(B\ln(2L))`$ with an **absolute** implied constant, for $`0<y\lt1/2`$. Thus the comparison may use a different such $`F_y`$ at every height, provided

~~~math
                   B_y\ln(2L_y)=o(\ln(1/y)).                     \tag{3}
~~~

There is no restriction on how the choices are made or which coefficients of the minima they use. After a drop their normalized mean absolute discrepancy from $`\ln|V|`$ has lower limit at least $`975/8192`$. An independently proved strict upper bound below that number along an unbounded sequence of $`1/y`$ would establish benchmark optimality.

Here the numerical improvement uses the Kim–Sarnak spectral bound in the gonality inequality, giving $`D/I>325/32768`$. For a fixed model the normalized error on the finite branch is strictly larger than $`975/8192`$. For varying models the lower limit allows equality. [Zywina, Theorem 5.1](https://pi.math.cornell.edu/~zywina/papers/lowgonality.pdf#page=17)

To verify the uniform error, write $`z=\gamma u`$ for a modular matrix with first column $`(a,c)`$ and $`Y=\Im u`$. For $`k\ge1`$ set $`g_k=\gcd(c,k)`$. Reducing the fraction $`ka/c`$ and applying the discriminant transformation gives

~~~math
 \ln|F(z)|=
 \sum_k e_k\left(12\ln(g_k/k)+\ln|\Delta(v_k)|\right),
 \qquad \Im v_k=g_k^2Y/k .
~~~

Indeed a matrix $`\delta`$ with first column $`(ka/g_k,c/g_k)`$ gives an upper triangular matrix $`\delta^{-1}\left(\begin{smallmatrix}k&0\\0&1\end{smallmatrix}\right)\gamma`$ with diagonal entries $`g_k,k/g_k`$. In the discriminant transformation the common factor $`|cu+d|^{12}`$ cancels by weight zero. This also works for the cusp at infinity with $`c=0`$.

For $`v`$ in the upper half-plane the product for $`\Delta`$ gives

~~~math
 \left|\ln|\Delta(v)|+2\pi\Im v\right|
 \le 24\sum_{j\ge1}-\ln(1-e^{-2\pi j\Im v})
 \le \frac{2\pi}{\Im v}.
~~~

The last step uses the integral of the decreasing summand over the positive half-line. Consequently on a horoball of denominator $`c`$ the positive logarithm equals $`2\pi b(c)Y+O(B)`$, where

~~~math
           b(c)=\max\left(0,-\sum_k e_k\frac{\gcd(c,k)^2}{k}\right).
~~~

Outside all the horoballs a representative in the standard fundamental domain has $`\sqrt{3}/2\le Y\le1`$, which gives the same $`O(B)`$ bound there. The weight $`b(c)`$ has period $`L`$ and lies between zero and $`B`$. The chord computation therefore gives, uniformly,

~~~math
          A_y(F)=2\pi^2\sum_{c\le X}\frac{\varphi(c)b(c)}{c^2}+O(B),
          \qquad X=y^{-1/2}.
~~~

For clarity, let $`\beta_d`$ denote the period mean of $`b(dm)`$ over $`m`$, and set $`\rho=\sum_{d\ge1}\mu(d)\beta_d/d^2`$. Möbius inversion in $`\varphi(c)/c`$ and a period decomposition give

~~~math
 \sum_{c\le u}\frac{\varphi(c)}c b(c)=\rho u+O(BL\ln(2u)),\qquad
 |\rho|\le\zeta(2)B .
~~~

Indeed the error in a partial period is at most $`2BL`$ and the omitted tail of the main term costs $`O(B)`$. In the harmonic sum through $`X`$, the contribution up to $`\min(L,X)`$ and its logarithmic main term each have size $`O(B\ln(2L))`$. Partial summation from $`L`$ onward integrates the displayed error against $`u^{-2}`$ and costs another $`O(B\ln(2L))`$. Thus the sum in the chord formula is $`\rho\ln X+O(B\ln(2L))`$. For each quotient the already proved fixed-level formula identifies $`\rho=D/(I\zeta(2))`$ by taking $`X\to\infty`$. The identification is exact, so its use in the uniform error estimate costs no level-dependent constant. Repeating for $`1/F`$ gives the absolute-logarithm assertion. The triangle inequality with the bounded finite product now proves the claim under (3).

## A divisor-sum test on the actual parities

There is a sufficient estimate directly on the score parities. At height $`y`$ choose exponents satisfying (3), and write $`\delta_m=\mathbf1_{m\in S}-\sum_{k\mid m}e_k`$. Then

~~~math
 \int_0^1\left(\ln|V(x+iy)|-\ln|F_y(x+iy)|\right)^2\,dx
 =\left(2\pi y(30+\sum_k k e_k)\right)^2
   +288\sum_{\ell\ge1}e^{-4\pi\ell y}
       \left(\frac1\ell\sum_{m\mid\ell}m\delta_m\right)^2.       \tag{4}
~~~

Expand $`\ln|1-q^m|`$ into cosines and apply their orthogonality. The expansions converge absolutely at each positive height. For the squared error the arithmetic of the coefficients gives a stronger estimate. Write $`X=1/y`$ and

~~~math
 E_X=\sum_{\ell\ge1}e^{-4\pi\ell/X}
       \left(\frac{1}{\ell}\sum_{m\mid\ell}m\delta_m\right)^2,
 \qquad k_0=\min\{k:e_k\ne0\},\quad K=\max\{k:e_k\ne0\}.
~~~

After a first drop, for any sequence of comparison quotients with $`Lk_0=o(X)`$,

~~~math
                       E_X\gg \frac{\varphi(L)}{L}\frac{X}{k_0}. \tag{5}
~~~

There is no restriction on the sizes of the integer exponents. To see this, put $`T=X/k_0`$. The divisor sum for the comparison quotient at $`\ell`$ is $`\sum_{k\mid\ell} e_k\sigma_{-1}(\ell/k)`$, with $`\sigma_{-1}(r)=\sum_{d\mid r}d^{-1}`$. At $`\ell=k_0r`$ with $`\gcd(r,L)=1`$ every contributing $`k`$ divides $`k_0`$. By minimality only $`k_0`$ contributes, so the absolute value is at least one. For the finite selector its divisor sum divided by $`\ell`$ is at most $`(\sum_{m\in S}m)/\ell`$. Hence the absolute discrepancy is at least $`1/2`$ eventually throughout $`T/2\le r\le T`$ on these coprime indices. This interval contains $`\gg T\varphi(L)/L`$ such integers by counting complete periods. All the exponential weights there are at least $`e^{-4\pi}`$. This proves (5).

Even if the level is very large, take only primes $`r`$ in the same interval. Provided $`T\to\infty`$ and $`K<T/2`$, none divides any active index and the same proof gives $`E_X\gg T/\ln T`$ by the prime number theorem. The implied lower constants in both estimates are absolute once $`X`$ is sufficiently large for the finite selector.

Thus for a fixed nonconstant model, **any estimate $`E_X=o(X)`$ along an unbounded sequence excludes a first drop**. Even with varying models, a bound $`E_X=O(X^{1-\epsilon})`$ for fixed $`\epsilon>0`$ suffices whenever $`k_0=X^{o(1)}`$ and $`K<X/(2k_0)`$ eventually. This allows much larger levels than (3). The sufficient estimates are on explicit divisor sums of the actual score parities. Deriving them from the arithmetic of the minimizers remains open.

## The exact mean-square threshold for the benchmark

For the specific comparison $`F_{31}`$ the last bound can tolerate a positive fraction of $`X`$. With $`E_X`$ as in (4)–(5),

~~~math
 \lim_{X\to\infty}\frac{E_X}{X}=
 \begin{cases}
 0 & \text{if the benchmark persists},
 \\ C_{31} & \text{after a first drop},
 \end{cases}
 \qquad
 C_N=\frac{\zeta(2)^2\zeta(3)}{4\pi\zeta(4)}
     (1-N^{-1})\frac{1-N^{-2}}{1+N^{-2}}.                       \tag{6}
~~~

In particular a strict upper bound below $`C_{31}`$ on the lower limit suffices. The level-two product at a fixed threshold $`\lambda`$ has the same alternatives with $`C_2`$.

Indeed for a prime $`N`$ the divisor coefficient of $`F_N`$ at $`n=N^a m`$ with $`\gcd(m,N)=1`$ is $`N^{-a}\sigma_{-1}(m)`$. In the finite case the coefficients of the actual selector are bounded by $`(\sum_{j\in S}j)/n`$, so their squared sum is bounded. By Cauchy–Schwarz they have no effect on the limiting quadratic mean after division by $`X`$.

To compute the ordinary mean of $`\sigma_{-1}(n)^2`$, expand the square over pairs of divisors $`d,e`$. Their joint divisibility has density $`1/\mathrm{lcm}(d,e)`$. The positive series of the contributions is

~~~math
 \sum_{d,e\ge1}\frac{\gcd(d,e)}{d^2e^2}
    =\zeta(3)\frac{\zeta(2)^2}{\zeta(4)} .
~~~

The identity follows on removing the common gcd. This sum dominates every normalized finite average term by term, justifying the density calculation. For the modified coefficient, the local mean-square factor at $`N`$ becomes $`(1-N^{-1})/(1-N^{-3})`$ since the coefficient at $`N^a`$ is $`N^{-a}`$. The original local factor, read from the zeta product, is $`(1-N^{-4})/((1-N^{-3})(1-N^{-2})^2)`$. The other factors are unchanged. Explicitly, for each fixed $`a`$ one can average over $`n=N^a m`$ with $`N\nmid m`$ by the same divisor expansion restricted to divisors prime to $`N`$. Those terms have density $`(1-N^{-1})/(N^a\mathrm{lcm}(d,e))`$, and the remaining sum over $`a`$ is geometric. Multiplying by the ratio of the two local factors and taking the exponential average of weight $`e^{-4\pi n/X}`$ divides the ordinary mean by $`4\pi`$ by partial summation. This proves (6).

## Before and after taking the minimum

There are actual arithmetic models in this comparison class. For one integer unit polynomial $`P`$, let $`b_P(m)=\lVert P^{[m]}\rVert_1\bmod2`$ and let $`\mathcal R`$ be the distinct orders of its roots modulo two. Absolute values disappear modulo two. Evaluating $`P^{[m]}`$ at one shows that $`b_P(m)=1`$ exactly when none of the orders divides $`m`$. For $`J\subseteq\mathcal R`$ put $`k_J=\mathrm{lcm}(J)`$ with $`k_\varnothing=1`$. Inclusion-exclusion gives the exact modular unit

~~~math
       \prod_{J\subseteq\mathcal R}\Delta(k_Jz)^{(-1)^{|J|}}
          =q^{\sum_J(-1)^{|J|}k_J}
             \prod_{m\ge1}(1-q^m)^{24b_P(m)} .
~~~

If $`P(1)`$ is odd, the first bit is one, so the unit is nonconstant and the uniform gonality bound applies. If $`P(1)`$ is even all bits vanish. This is an exact construction before minimization. The parity of the minimum over scores, which include the factor $`2^{\deg P}`$, requires its own approximation estimate. [Candidate products](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)

For the positive-gap question alone, fix $`\lambda>1`$ and take

~~~math
    V_\lambda(z)=q^{-1}
      \prod_{\substack{m\ {\rm odd}\\G_m\ge\lambda^m}}(1-q^m)^{24}.
~~~

If every nontorsion algebraic unit has measure at least $`\lambda`$, this is $`F_2`$. If one unit has smaller measure, the product is finite. Indeed the score of a degree-$`d`$ unit of measure $`M`$ is between $`2^d M^m`$ and $`4^d M^m`$. Thus the positive angular mean for $`V_\lambda`$ is either $`2\ln(1/y)+O(1)`$ or bounded. Unboundedness for **one** fixed $`\lambda>1`$ gives a positive gap. The same varying-model test (3) applies at this threshold. [Threshold product for the positive gap](fricke-averages-at-prime-orders-and-a-concavity-test-for-a-positive-gap.md)

For the original ordinary series $`\sum_{m\ge1}G_mq^m`$, the repository gives an obstruction to meromorphic modularity at fixed integral weight on any finite-index subgroup. A Lambert series of the unthresholded log scores does admit unconditional Eisenstein approximation on a density-one set of dyadic scales. Its scale-dependent multiplier tends to zero under the zero-gap hypothesis. Proving unbounded angular growth for a threshold product, or the sufficient estimate (4) for nonconstant comparison units, remains open. [Obstruction for the ordinary series](../2026-12-16/why-the-integer-score-series-has-no-meromorphic-modular-model.md) · [Absolute and relative estimates for the Lambert series](../2026-12-16/the-angular-mass-of-the-raw-score-series-at-rational-cusps.md)
