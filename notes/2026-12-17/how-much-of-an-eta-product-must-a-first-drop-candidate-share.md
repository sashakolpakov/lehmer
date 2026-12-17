# How much of an eta product must a first-drop candidate share?

A reciprocal candidate can be excluded even when its generating function agrees with an eta product on only half of its local roots. The unmatched roots can be arbitrary. Two bounds below measure overlap before taking a minimum over polynomials.

Let $`P`$ be the monic minimal polynomial of a nontorsion algebraic unit of degree $`d`$, and put $`H=\ln M(P)`$. Assume no quotient of two distinct conjugates is a root of unity. Every polynomial minimizing the powered coefficient score satisfies this hypothesis. The degree-ten benchmark has measure $`\tau<1.1763`$, and any winner at a first strict dyadic drop has measure below $`\tau`$. [First-drop and power-stability theorems](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

At each of finitely many distinct primes $`\ell`$ choose a nonconstant polynomial

~~~math
 A_\ell(T)=\prod_m(1-T^m)^{e_{\ell,m}},\qquad
 e_{\ell,m}\ge0,\qquad L_\ell=\sum_m m e_{\ell,m}.
~~~

The exponents are integers of finite support. Write $`r_\ell=\deg\gcd(\bar P,\bar A_\ell)`$ over $`\mathbb F_\ell`$, including multiplicities. Let $`\theta_\ell=r_\ell/d`$, $`\kappa_\ell=L_\ell/d`$ and $`E_\ell=(d+L_\ell-2r_\ell)/d`$. The last quantity counts the roots removed and added to go from one polynomial to the other, divided by $`d`$.

**Finite inequality.** For every integer $`k\ge2`$,

~~~math
 \sum_\ell \ln\ell\,
 \max\left\{0,\frac{k\theta_\ell^2}{\kappa_\ell}-\theta_\ell,
                (k-1)(1-E_\ell)\right\}
 \le \ln(dk)+\left(1-\frac1{dk}\right)k(k+1)H.                    \tag{1}
~~~

Here are two consequences for sequences of growing degrees. In either case $`\liminf H\ge25/144>\ln\tau`$, so every sufficiently large degree candidate in the class is excluded.

* The models have degree $`L_\ell\le d`$ and share at least $`d/2`$ roots with $`P`$ at primes whose total log weight is at least $`(10/3)\sqrt{\ln d}`$.
* The models have arbitrary degrees and the effective weight $`\sum_\ell (1-E_\ell)_+\ln\ell`$ is at least $`(5/6)\sqrt{\ln d}`$, where $`u_+=\max(u,0)`$.

There is no bound on the number of eta factors or their level.

For the unrestricted scores themselves, the centered dyadic generating series has best weight-two approximation error $`d_N`$ satisfying $`N d_N\to4(\ln\tau-\inf_P\ln M(P))`$ at dyadic levels. This detects the size of a possible drop. Inequality (1) can instead exclude a specified class of polynomials without knowing that infimum. [Exact distance to modular forms](../2026-12-16/a-quasimodular-limit-for-the-actual-dyadic-scores.md#the-exact-best-approximant-and-the-change-of-exponent)

## What the generating functions have in common

For reciprocal $`P`$ write $`F_P(q)=\prod_{n\ge1}P(q^n)`$. The comparison series $`F_A(q)=\prod_{n\ge1}A_\ell(q^n)`$ is the eta product $`\prod_m\eta(mz)^{e_{\ell,m}}`$ after removal of its leading power of $`q=e^{2\pi iz}`$. Möbius inversion of their ratio in $`\mathbb F_\ell[[T]]`$ gives

~~~math
 \prod_{j\ge1}\left(\frac{F_P(T^j)}{F_A(T^j)}\right)^{\mu(j)}
   =\frac{\bar P(T)}{\bar A_\ell(T)} .
~~~

All series have constant term one. At each degree only finitely many terms enter, and the exponent of each local factor is a divisor sum of $`\mu`$. The reduced numerator and denominator on the right have degrees $`d-r_\ell`$ and $`L_\ell-r_\ell`$. Their total degree divided by $`d`$ is exactly $`E_\ell`$. This definition of closeness allows the original Fourier coefficients to differ at arbitrarily many indices. [Dedekind eta product](https://dlmf.nist.gov/27.14.iv)

## Proof of the finite bound

Form $`B=\prod_{a=1}^kP^{[a]}`$, where $`P^{[a]}`$ raises the roots to their $`a`$th powers. Its $`dk`$ complex roots are distinct. The hypothesis on conjugates gives distinct roots at the same power, and the absolute logarithmic height $`aH/d`$ distinguishes different powers. Thus $`\mathop{\mathrm{disc}} B`$ is a nonzero integer. Hadamard's inequality on its Vandermonde matrix gives

~~~math
 \ln|\mathop{\mathrm{disc}}B|
 \le dk\ln(dk)+2(dk-1)\ln M(B),\qquad
 \ln M(B)=k(k+1)H/2 .
~~~

Fix a prime $`\ell`$. Write $`u_x,t_x`$ for the multiplicities of $`x`$ in $`\bar P,\bar A_\ell`$, respectively, in the residue field closure. In layer $`j\ge1`$ put $`C_j=\{x:\min(u_x,t_x)\ge j\}`$ and $`S_j=\{x:t_x\ge j\}`$. Then $`\sum_j|C_j|=r_\ell`$ and $`\sum_j|S_j|=L_\ell`$. Every positive power maps $`S_j`$ into $`S_j`$. Each binomial vanishing at $`x`$ still vanishes at its powers and gives each of its roots the same multiplicity, even when the characteristic divides its exponent.

Index the powered roots by the exponent and the residue of the original root. Two distinct labels $`(a,x),(b,y)`$ with $`x^a=y^b`$ contribute at least $`\min(u_x,u_y)`$ to the valuation from the ordered differences of roots between these groups. Indeed, lift the nonzero residues to their prime-to-$`\ell`$ roots of unity in an unramified extension. Hensel factorization gives a monic degree-$`u_x`$ factor congruent to the $`u_x`$th power of the lifted linear factor modulo $`\ell`$. Evaluation at an original root shows its difference from the lift has valuation at least $`1/u_x`$, normalized by $`v_\ell(\ell)=1`$. Taking positive powers preserves this bound, and the powered lifts of $`x,y`$ coincide. Summing over the $`u_xu_y`$ ordered differences gives the claim. [Valuation argument for consecutive powers](when-the-powers-of-residual-roots-fit-in-one-modular-product.md#a-finite-bound-using-consecutive-powers)

For each $`s\in S_j`$ count labels $`(a,x)`$ with $`x\in C_j`$ and $`x^a=s`$. Across all $`j,s`$ there are $`L_\ell`$ such counts $`t`$, including zeros, and their sum is $`kr_\ell`$. Counting ordered differences gives $`v_\ell(\mathop{\mathrm{disc}}B)\ge\sum t(t-1)`$. Each ordered pair of distinct labels is counted in at most $`\min(u_x,u_y)`$ layers, which its valuation pays for.

Cauchy–Schwarz gives $`\sum t(t-1)\ge k^2r_\ell^2/L_\ell-kr_\ell`$. Also each integer $`t`$ satisfies $`t(t-1)\ge(k-1)(2t-k)`$, since $`(t-k)(t-k+1)\ge0`$. Summing gives the second lower bound $`k(k-1)(2r_\ell-L_\ell)`$. Take the maximum with zero, sum over primes with weights $`\ln\ell`$, and divide the discriminant bounds by $`dk`$. This proves (1).

For both consequences take $`k=\lceil(12/5)\sqrt{\ln d}\rceil`$. In the first case the first expression inside the maximum after zero is at least $`k/4-1`$. In the second case use the effective weight directly. In either case the left side divided by $`\ln d`$ has lower limit at least two. Since $`\ln(dk)/\ln d\to1`$ and $`k(k+1)/\ln d\to144/25`$, the claimed bound follows.

## Two eta factors at one fixed prime

For $`A=(1-T^a)(1-T^b)`$ with $`a+b\le d`$, sharing half the degree modulo $`23`$ already implies $`M(P)\ge\sqrt{23}/4>1.1763`$ in every degree. Multiplication by $`A`$ on $`\mathbb Z[T]/(P)`$ has nonzero determinant $`\mathop{\mathrm{Res}}(P,A)`$ because $`P`$ has no root of unity. Its reduction modulo $`23`$ has nullity $`r=\deg\gcd(\bar P,\bar A)`$, so $`23^r`$ divides the determinant by Smith normal form. The complex roots give $`|\mathop{\mathrm{Res}}(P,A)|\le4^d M(P)^{a+b}`$ by the triangle inequality. Combining the two bounds proves the assertion for $`r\ge d/2`$. This argument allows repeated exponents and needs no hypothesis on quotients of conjugates.

To settle the unrestricted first drop with (1), one still needs sufficient overlap at enough primes for every remaining competitor, or a separate exclusion for those outside these classes. The benchmark's level-31 transformation determines its own parity series. A lower bound on the overlap for general competitors remains open. [Benchmark identity](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)
