# A pole test with one binary set and its double

We give a positive series for the exponential growth problem. Each coefficient needs the size of an ordinary subset sum set and the size of its double at a **single** minimizing input. Its Mellin transform has at most a simple pole at one. The coefficient of $1/(1-z)$ is exactly zero or one. We also give a finite filter on the indices where a pointwise bound would settle the problem.

## Two counts per input

For an integer $k\ge3$ let $`a=\lceil\log_2 k\rceil`$. Run through integers $m\ge2$ with $k/a^2\le m\le k a^2$. Set $n=m^3$. For each prime $`2^{n-1}<p<2^n`$ and each element $x$ of multiplicative order at least $n$ in the prime field, use

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
 S=\ln|A|,\qquad K=\ln\frac{|A+A|}{|A|}.
~~~

Minimize the score

~~~math
        V_k=\min\left\{\gamma,
            \ \frac{S}{m^3}+\left(\frac1{km}+\frac{m}{k^3}\right)K
                    \ :\ (m,p,x)\ \text{as above}\right\},
                \qquad \gamma=2^{-20}\ln 2 .                         \tag{1}
~~~

Here the constant option is always available. The minimum compares positive integers after clearing denominators in the log scores. Write $`m_k,K_k`$ for those of any winner, taking $`m_k=k`$, $`K_k=0`$ for the constant. Define

~~~math
 x_k=k^{-3},\qquad
 D_k=\left(\frac{k^2}{3m_k}+m_k\right)K_k,\qquad
 w_k=(x_k-x_{k+1})D_k .
~~~

The notation $`x_k`$ denotes a real number, separate from the field element $x$. Put

~~~math
             F(z)=\sum_{k\ge3} w_k V_k^{-z}.
~~~

**Theorem.** The sequence $`D_k`$ is eventually nondecreasing. The scores $`V_k`$ eventually decrease weakly to a limit $h$. The series converges absolutely for $`\mathop{\mathrm{Re}}z<1`$. There are two possibilities.

* If some $\epsilon>0$ gives $`|A|\ge e^{\epsilon n}`$ for every sufficiently large integer bit length $n$ and every allowed prime and multiplier at that length, then $h>0$ and $F$ is entire.
* If this growth fails, then $h=0$ and $F(z)-1/(1-z)$ extends to an entire function. In this case

~~~math
     \sum_{k=3}^N\frac{w_k}{V_k}
                    =\ln(1/V_{N+1})+C+O(1/N).                        \tag{2}
~~~

In fact (2) holds in both cases, with a constant depending on the sequence of winners. Thus boundedness of the sum on the left, or even

~~~math
                 \liminf_{s\uparrow1}(1-s)F(s)<1,                    \tag{3}
~~~

is equivalent to exponential growth. There is a [restriction to indices with slow decreases](when-binary-doubling-forces-a-second-decrease.md#two-tests-on-restricted-indices). In particular, at those indices a bound on $`K_k`$ alone would suffice. Neither (3) nor the required pointwise bound is known.

## Moving the word length

Write $d$ for the degree and $H$ for the natural log Mahler measure of a nontorsion algebraic unit. We prove three facts at large $k$.

1. A nonconstant winner lifts to such a unit with $H\le S/n$, $`d\ll K_k`$. Both counts are preserved.
2. For any fixed $`C_0`$ and any such unit of degree $`d\le C_0 k^2`$ and $H\le\gamma$, the central choice $m=k$ admits a reduction realizing both counts at that unit. It gives

~~~math
               V_k\le H+O(d\ln k/k^2).                               \tag{4}
~~~

3. All winners satisfy

~~~math
                   k/m_k+m_k/k\ll\ln k.                             \tag{5}
~~~

For the first assertion, $`K_k\le\gamma k^2/2`$ by the arithmetic-geometric mean inequality and $S\le\gamma n$. Follow the [lifting proof for five copies](a-dyadic-summability-test-using-five-and-ten-copies.md#what-a-small-score-forces) with the centrally symmetric set $A$ itself. Specifically, with $`r=\lfloor n/(100(1+K_k))\rfloor`$ the sum of the scalar dilates $2^i\cdot A$ for $`0\le i<r`$ has log size at most $`S+4rK_k`$. It contains the readings with digits through $q=2^r-1$. Their size squared is less than $p$. Here

~~~math
         r\gg k/a^6\gg\ln n,\qquad r/\ln n\longrightarrow\infty .
~~~

The [shifted gcd argument](the-integer-jumps-of-one-minimum-in-prime-cycles.md#recovering-the-slopes-to-less-than-one-integer) therefore transfers digit equalities through $\lfloor q/(4n)\rfloor$ to an algebraic unit. Independence of the first $d$ powers gives $`d\ll n/r\ll 1+K_k`$ as in the lifting proof. Indeed, if $d>n$, independence of all $n$ positions already contradicts the size bound. Cauchy–Davenport gives $`K_k\ge\ln(3/2)`$, and $d=O(k^2)=o(n/\ln n)$ excludes a root of unity reducing to order at least $n$. The [small binary count inequality (10)](../2026-12-19/ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) gives $nH\le S$.

For the second assertion apply the [prime realization argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) with degree parameter $k^2$ and bit length $k^3$. The log field cost there is $`O_{C_0}(k^2\ln k)=o(k^3)`$. The number of available primes before excluding small orders is at least $`2^{k^3}\exp(-O_{C_0}(k^2\ln k))`$. Excluding orders below $k^3$ costs at most $O(dk^3+Hk^6)$ primes by the product of norms in that proof. Both counts transfer by the [norm test (3)](the-doubling-cost-at-all-later-widths-and-alphabets.md#uniform-bounds), since $`nH+d\ln(2n)<\ln p`$. At the unit, [norm packing (4)](../2026-12-22/from-the-first-covering-alphabet-to-a-summable-expansion-bound.md#interpolation-up-to-the-first-norm-obstruction) gives $`\ln|2A|\le nH+O(d\ln n)`$. Thus $S\le\gamma n+o(n)$ and the same small binary count inequality gives $S\ge nH$. Consequently $K=O(d\ln k)$, proving (4).

For the third assertion test the lifted unit at $m=k$ in (4). Its original score is at least $`H+(k/m_k+m_k/k)K_k/k^2`$, so $`d\ll K_k`$ gives (5). In particular **any winner is available at both neighboring indices**, since their allowed ratios grow quadratically in $\ln k$. The two terms in the price in (1) pay for moving the width in either direction.

The first two assertions imply that $`V_k`$ tends to

~~~math
            h=\inf\big(\{\gamma\}\cup\{H\}\big).
~~~

The [fixed unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit) gives the equivalence with growth at all bit lengths. In addition, the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and $d=O(k^2)$ give

~~~math
      V_k\ge(9/32-o(1))L(k),\qquad
             L(k)=\left(\frac{\ln\ln k}{\ln k}\right)^3.             \tag{6}
~~~

For bounded degrees use finiteness of the possibilities at bounded measure.

## Tangents of the minimum

At a fixed input the score as a function of $y=k^{-3}$ is

~~~math
               S/m^3+K(y^{1/3}/m+my).
~~~

It is concave, with derivative $`D_k`$ at $`x_k`$ for a winner. The constant has zero derivative. Testing each neighboring winner at the other argument and bounding by its tangent gives

~~~math
       (x_k-x_{k+1})D_k\le V_k-V_{k+1}
                              \le(x_k-x_{k+1})D_{k+1}.              \tag{7}
~~~

This proves the two eventual monotonicities without any tie rule. Also $`0\le x_kD_k\le V_k`$. In particular

~~~math
             1\le V_k/V_{k+1}\le(1+1/k)^3 .                         \tag{8}
~~~

Write $`\delta_k=x_k-x_{k+1}`$ and $`g_k=V_k-V_{k+1}-w_k`$. By (7), $`0\le g_k\le\delta_k(D_{k+1}-D_k)`$. Summation by parts and $`D_i\le i^3 V_i`$ give for sufficiently large $J$

~~~math
     \sum_{k\ge J} g_k
          \le\sum_{i>J}(\delta_{i-1}-\delta_i)D_i
          \ll V_J/J .                                               \tag{9}
~~~

Here the boundary term at infinity vanishes since $`\delta_i D_{i+1}=O(1/i)`$, and the differences of successive spacings are $O(i^{-5})$.

## The integral and its error

Fix a sufficiently large starting index $J$. Subtract the series term by term from the integral over the descending scores. Write

~~~math
     e_k(z)=\int_{V_{k+1}}^{V_k}t^{-z}\,dt-w_k V_k^{-z}.
~~~

Each $`e_k`$ is entire. On a compact set where $`\mathop{\mathrm{Re}} z\le B`$, with $B\ge0$, (8) and the derivative of $t^{-z}$ give

~~~math
          |e_k(z)|\ll_{\rm comp}
               V_k^{-B}\left(g_k+\frac{V_k-V_{k+1}}k\right).
~~~

On $`N\le k<2N`$ the parenthesis sums to $`O(V_N/N)`$ by (9). The factor $`V_k^{-B}`$ is $`O_B((\ln(2N))^{3B})`$ by (6). Dyadic summation proves compact convergence of $`\sum e_k(z)`$ on the plane. At $z=1$ the sum over the block is $O(1/N)$ by (8), giving (2). For $`\mathop{\mathrm{Re}} z<1`$ we therefore have

~~~math
       F(z)=\sum_{k\lt J}w_k V_k^{-z}
               +\int_h^{V_J} t^{-z}\,dt-\sum_{k\ge J}e_k(z).
~~~

Absolute convergence follows by taking real parts of the parameter in the absolute values of the summands. If $h>0$, the middle term is entire. If $h=0$ it is $`V_J^{1-z}/(1-z)`$, giving the stated continuation. In all cases the absolute error in the **normalized** tail in (2) is $O(1/N)$.

## Ordinary moments of the binary counts

In the failure case the moments obey

~~~math
     \left|r!-\sum_{k\ge3}w_k\ln^r(1/V_k)\right|
             \le (3\ln r-6\ln\ln r+O(1))^r                           \tag{10}
~~~

for large positive integers $r$. Indeed, the omitted interval above $`V_J`$ and the finitely many early summands cost at most $O(C^r)$. For $k\ge J$ the error in replacing the integral of $\ln^r(1/t)$ by the left series term is nonnegative and bounded by

~~~math
      \left(g_k+C r\frac{V_k-V_{k+1}}k\right)\ln^r(1/V_{k+1})
~~~

by (8) and $`\ln(1/V_k)>1`$. For $`e^l\le k<e^{l+1}`$ the prefactor sums to $O((1+r)e^{-l})$, while the logarithm is at most $`f(l)=3\ln l-3\ln\ln l+C_0`$ by (6) for a fixed sufficiently large $`C_0`$. The maximum of $e^{-l/(2r)}f(l)$ is at most $3\ln r-6\ln\ln r+O(1)$. Up to $6r/\ln r$ use monotonicity of $f$, and above this point use $`f'(l)\le3/l<f(l)/(2r)`$. Summing the remaining $e^{-l/2}$ and absorbing the factor $1+r$ proves (10). In particular any fixed proportional saving from $r!$ at arbitrarily large orders would prove growth. The error estimate alone supplies no such saving.
