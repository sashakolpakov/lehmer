# Two cyclic resultants bound the real Salem pair

Let $P$ be the monic minimal polynomial of a Salem number $\lambda$ of degree $d$, and set $H=\ln\lambda$. At any integer $L\ge1$ compute the two positive integers

```math
       A=|\mathop{\mathrm{Res}}(P,X^{2L}-1)|,\qquad
       B=|\mathop{\mathrm{Res}}(P,X^{2L}+1)|.
```

If ordinary cyclic resultants $`R_n=|\mathop{\mathrm{Res}}(P,X^n-1)|`$ are available, these inputs are $A=R_{2L}$ and $B=R_{4L}/R_{2L}$. Write $m=d-2$. Then $`H\ge s_*/L`$, where $`s_*`$ is the unique positive solution of

```math
       \left(\frac{A}{(2\sinh s_*)^2}\right)^{2/m}
       +\left(\frac{B}{(2\cosh s_*)^2}\right)^{2/m}=4 .             \tag{1}
```

There is also a certificate from one polynomial gcd over $\mathbb F_2$. For any monic irreducible nontorsion unit polynomial of degree $d$, take

```math
              r=\deg\gcd(\overline P,X^L-1),\qquad y=r/d.
```

Then its logarithmic Mahler measure satisfies

```math
            H\ge\frac{d}{4L}\ln\frac{4^y(1+4^y)}4 .                 \tag{2}
```

In particular $L\ge64$, $d\le2L$ and $r\ge L-2$ imply $H>(\ln3)/6$. Under the marked-factor transfer this retains **at least one original position in fifteen** with all binary sums distinct. The gcd includes multiplicities and may be computed at even periods.

## Separating the two real roots

For each of the $m$ compact conjugates $\omega_i$, set $z_i=\omega_i^L$. The identity $|1-z_i^2|^2+|1+z_i^2|^2=4$ holds at every point of the circle. Hölder's inequality gives

```math
      \left(\prod_i |1-z_i^2|^2\right)^{1/m}
       +\left(\prod_i |1+z_i^2|^2\right)^{1/m}\le4 .
```

At the two real roots the absolute products for these signs are $(2\sinh(LH))^2$ and $(2\cosh(LH))^2$, respectively. Removing them from the integer norms gives the left side of (1) at $s=LH$. It is at most four. This function decreases strictly from infinity to zero, proving (1).

For a unit polynomial of arbitrary signature, with roots $u_i$, set $w_i=u_i$ for $|u_i|\le1$ and $w_i=1/\overline{u_i}$ otherwise. The two products $\prod_i|1\pm w_i^{2L}|$ equal the two absolute norms times $e^{-2LH}$, and $|1-w_i^{2L}|^2+|1+w_i^{2L}|^2\le4$. The same application of Hölder yields

```math
           H\ge\frac d{4L}\ln\frac{A^{2/d}+B^{2/d}}4.                \tag{3}
```

For the dyadic test, multiplication by $X^L-1$ on $\mathbb F_2[X]/\overline P$ has kernel dimension $r$, by division by the polynomial gcd. Multiplication by $X^L+1$ has the same kernel, and multiplication by $X^{2L}+1$ kills that kernel as well. The corresponding integral determinants on $\mathbb Z[X]/P$ are each divisible by $2^r$, by Smith normal form. Factoring $X^{2L}-1$ now gives $A\ge2^{2r}$ and $B\ge2^r$. Equation (3) gives (2). At $r=d$ it gives the full return bound $LH\ge(d/4)\ln5$. [Earlier full return bound, equation RO3](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md#a-numerical-gap-when-a-power-returns-modulo-two-everywhere)

For the stated finite constants, maximizing $|(1-z^2)^2(1+z^2)|$ on the unit circle gives $16/(3\sqrt3)$, by maximizing $8\sin^2\theta|\cos\theta|$. The folded-root product, or the maximum modulus principle, therefore gives

```math
       6LH\ge 5r\ln2-d\ln\frac{16}{3\sqrt3}.
```

Under the displayed hypotheses this implies $H\ge\tfrac12\ln(3/2)-5\ln2/(3L)>(\ln3)/6$, where the last inequality at $L=64$ is $3^{64}>2^{101}$. The all-width extraction bound $2a/(5\lceil\ln(3)/H\rceil)$ at original width $a$ gives $a/15$. [Extraction and transfer](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

## The finite gcd test at any auxiliary prime

Fix a prime $\ell$, a positive period $L$ and $h\ge0$. In this section bars denote reduction modulo $\ell$. For a polynomial $F$ over $\mathbb F_\ell$ put $k(F)=\deg\gcd(\overline P,F)$. Define

```math
 \begin{aligned}
 r&=k(X^L-1),\qquad N=\ell^h L,\qquad
 c_i=k\big((X^{\ell^iL}-1)^{\ell-1}\big),
 \\ b_h&=r+\sum_{i=0}^{h-1}c_i .
 \end{aligned}
```

Then, in any signature,

```math
 H\ge\frac{d}{2N}\ln\left(
 \frac{\ell^{2b_h/d}+(\ell-1)\ell^{2c_h/((\ell-1)d)}}{2\ell}\right).
                                                                    \tag{4}
```

In fact $v_\ell(R_L)\ge r$ by the multiplication kernel argument. The polynomial $\Phi_\ell(X^{\ell^i L})$ reduces to $(X^{\ell^i L}-1)^{\ell-1}$, so its absolute resultant with $P$ is divisible by $\ell^{c_i}$. The exact factorization of $X^N-1$ into $X^L-1$ and the first $h$ such factors gives $v_\ell(R_N)\ge b_h$. The next factor gives $v_\ell(R_{\ell N}/R_N)\ge c_h$.

For every $`\ell`$th root of unity $\omega$ put $U_\omega=\prod_i|u_i^N-\omega|$, using all conjugates of the unit. Replacing the roots by the folded $w_i$ of (3) multiplies each such product by $e^{-NH}$. Since $\sum_{\omega^\ell=1}|w_i^N-\omega|^2=\ell(1+|w_i|^{2N})\le2\ell$, Hölder bounds $e^{-2NH/d}\sum_\omega U_\omega^{2/d}$ by $2\ell$. The term for $\omega=1$ is $R_N^{2/d}$. The arithmetic mean of the other $\ell-1$ terms is at least their geometric mean, $(R_{\ell N}/R_N)^{2/((\ell-1)d)}$. Substituting the two divisibilities proves (4). At $\ell=2,h=1$, $b_1=2r$ and $c_1\ge r$, recovering (2), with stronger information available when the next gcd grows.

There is a **uniform positive bound even when the auxiliary prime varies**. If $r\ge\eta d$ and $L\le Bd$ for fixed $\eta,B>0$, take any integer $J\ge2$ with $\ln J/(J-1)\le\eta\ln(2)/2$. Then

```math
                     H\ge \frac{3\eta\ln2}{2B(J+1)} .               \tag{5}
```

Indeed $R_L$ divides $R_{jL}$ for every $j\ge1$. Take the polynomial $V_J(Z)=\prod_{j=1}^{J-1}(1-Z^j)^{J-j}$ of degree $J(J^2-1)/6$. The norm of $V_J(\alpha^L)$ is divisible by $\ell^{rJ(J-1)/2}$. Its absolute value is at most $J^{dJ/2}\exp(LHJ(J^2-1)/6)$ because $V_J$ is, up to a monomial and sign, the Vandermonde determinant at $1,Z,\ldots,Z^{J-1}$ on the unit circle. Hadamard bounds it there by $J^{J/2}$, and the maximum modulus principle applies to the polynomial and its reversal. Rearranging gives $H\ge 3d((r/d)\ln\ell-\ln J/(J-1))/(L(J+1))$, proving (5). One can take $J=O(\eta^{-1}\ln(2/\eta))$ for $0<\eta\le1$. [Local divisibility and the same Vandermonde bound](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md#the-finite-inequality)

## An exact certificate for the degree-ten polynomial

For $P=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$, $L=8$ gives $A=9$ and $B=961$. These two small integers already imply $\lambda>23/20$. At $L=54$ the inputs $A=18429849$ and $B=3754380529$ imply $\lambda>47/40$ for **every** degree-ten Salem polynomial giving these two integers at this period. The two summands of (1) exceed one and three at $s=8\ln(23/20)$ in the first test. They exceed $21/25$ and $79/25$ at $s=54\ln(47/40)$ in the second. All comparisons use rational arithmetic.

```python
from fractions import Fraction
from sympy import Symbol, rem, resultant

x = Symbol("x")
P = x**10 + x**9 - x**7 - x**6 - x**5 - x**4 - x**3 + x + 1
short = rem(x**16, P, x)
assert abs(int(resultant(P, short - 1, x))) == 9
assert abs(int(resultant(P, short + 1, x))) == 961
v = Fraction(23, 20)**8
assert (v - 1/v)**2 < 9 and 3**4 * (v + 1/v)**2 < 961
power = rem(x**108, P, x)
A = abs(int(resultant(P, power - 1, x)))
B = abs(int(resultant(P, power + 1, x)))
assert (A, B) == (18429849, 3754380529)
v = Fraction(47, 40)**54
assert Fraction(21, 25)**4 * (v - 1/v)**2 < A
assert Fraction(79, 25)**4 * (v + 1/v)**2 < B
```

## Two infinite families meeting the same finite certificate

For a positive integer $a$ put $f_a=X^2-aX-1$ and $`f_a^*=1-aX-X^2`$. At even $j$ put $`G_{a,j}=X^j f_a-f_a^*`$. For every multiple $j$ of twelve with $aj>4$, the polynomial $P_{a,j}=G_{a,j}/(X^2-1)$ is irreducible and Salem of degree $j$. Its exterior root tends to $\theta_a=(a+\sqrt{a^2+4})/2$ from below.

Indeed at a torsion root $\zeta$ of $G_{a,j}$ put $w=\zeta^j$. The equation is $(w+1)(\zeta^2-1)=a\zeta(w-1)$, so $w\ne-1$ and $\zeta-\zeta^{-1}=a(w-1)/(w+1)$. If $q$ is the order of $w$, extending each cyclotomic embedding gives $|\tan(\pi k/q)|\le2/a$ for every $k$ coprime to $q$. For odd $q\ge3$ use $k=(q-1)/2$. For $4\mid q$ use $k=q/2-1$, and for $q\equiv2\pmod4$, $q\ge6$, use $k=q/2-2$. Each is coprime to $q$. These choices leave only $`q\in\{1,3,4,6,10\}`$, since $\cot(\pi/10)>2$, $\cot(\pi/8)>2$ and $\cot(\pi/7)>2$, respectively. Write $`b=\mathop{\mathrm{ord}}(\zeta)`$. The quadratic equation for $\zeta$ gives $\varphi(b)\le2\varphi(q)$. Since $q=b/\gcd(b,j)$ and $12\mid j$, each remaining $q>1$ contradicts this inequality. For $q=3$ or $6$ one has $9\mid b$ and $\varphi(b)\ge6>4$. For $q=4$ one has $16\mid b$ and $\varphi(b)\ge8>4$. For $q=10$ one has $40\mid b$ and $\varphi(b)\ge16>8$. Hence $w=1$ and $\zeta=\pm1$.

Rouché's theorem applied to $`X^j f_a-u f_a^*`$ for $`0\lt u\lt 1`$ gives $`j+1`$ roots inside the circle, since $`f_a`$ is nonzero on the circle, $`|f_a|=|f_a^*|`$ there, and $`f_a`$ has exactly one interior root. Letting $`u\uparrow1`$ leaves at most one root strictly outside. Since $`G^{\prime}_{a,j}(1)=4-aj\lt0`$ and $`G_{a,j}(\theta_a)>0`$, there is one exterior root, between $`1`$ and $`\theta_a`$. Anti-reciprocity supplies its inverse. The minimal factor containing the exterior root is monic with unit constant coefficient, so it must also contain the inverse, and every other irreducible factor is cyclotomic by Kronecker's theorem. The roots $`\pm1`$ are simple because $`P_{a,j}(1)=2-aj/2`$ and $`P_{a,j}(-1)=2+aj/2`$. This proves the irreducibility assertion. At each fixed $`1\lt x\lt \theta_a`$, $`G_{a,j}(x)\lt 0`$ eventually, proving the limit. [Related constructions with prescribed exceptional powers](../../research/lehmer-mahler-measure/exceptional-powers-and-primitive-contents-of-small-salem-numbers.md)

Take any $L\ge64$ divisible by twelve and compare $P_{1,2L}$ with $P_{2,L}$. At every $`L`$th root of unity except $\pm1$ they both equal two, since $`f_a-f_a^*=2(X^2-1)`$. At $1$ and $-1$ they both take the values $2-L$ and $2+L$. Thus the two monic polynomials are congruent modulo $X^L-1$ over $\mathbb Z$, and each minus two is divisible by $(X^L-1)/(X^2-1)$. Reducing modulo two gives $r\ge L-2$ for both. Their degrees are $2L$ and $L$, so the single finite gcd certifies $H>(\ln3)/6$ in both cases. In particular this certificate applies to infinite families with different real limits, even though their integer cyclic resultants agree at **every divisor of $L$**.

An odd-prime example occurs in the same family. The identity $P_{a,j}=X^j+1-aX(X^j-1)/(X^2-1)$ gives $\overline P_{3,j}=X^j+1$ over $\mathbb F_3$. At period $L=2j=2d$ its return gcd has full degree $d$. With $\ell=3,h=0$ both $b_0$ and $c_0$ equal $d$, and (4) gives $H\ge\ln(5/2)/4$. The same bound holds for every nontorsion degree-$`d`$ unit polynomial dividing $X^{2d}-1$ after reduction modulo three.

The two-period and gcd tests give uniform gaps on the stated classes. A lower bound uniform over Salem inputs that escape these conditions remains open.
