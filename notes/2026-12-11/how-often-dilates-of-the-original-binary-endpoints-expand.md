# Expansion after adding a dilated copy of the original binary endpoints

At a prime $`p`$ put $`n=\lfloor\log_2 p\rfloor`$. Write $`S=S_n(y)`$ for the ordinary subset sums of $`1,y,\ldots,y^{n-1}`$, $`K=|S|`$ and $`h=(\ln K)/n`$. On a relative-density-one set of primes, consider any marks of multiplicative order greater than $`2(n-1)^2`$ along which $`h\to0`$. There are integers $`L\asymp\ln(1/h)/h`$ and $`m\sim n\ln2/\ln(2L-1)`$ such that for every nonempty $`A\subseteq\mathbb F_p`$ of size at most $`K`$ and every integer $`t`$,

```math
 |A+y^{t+2nj} S|\ge \tfrac12 L|A|
 \quad\text{for all but at most }\frac{\ln|A|}{\ln2}
 \text{ indices }0\le j\lt m.                                             \tag{1}
```

The fraction of exceptions tends to zero, uniformly in $`A,t`$. In particular one can take $`A=S`$ and use ordinary endpoints on both sides. The exponents of the second block extend beyond the original width. A lower bound for $`K`$ at that width remains open.

## An entropy bound for dilations

A list $`r_1,\ldots,r_m`$ in the prime field is $`(L-1)`$-dissociated when an integer relation with every coefficient of modulus less than $`L`$ has all coefficients zero. Suppose $`L\ge2`$ and $`B`$ contains a progression of $`L`$ distinct terms. For every nonempty $`A`$ and every nonzero $`c`$,

```math
 \sum_{j=1}^m\left[\ln\frac{L|A|}{|A+c r_j B|}\right]_+
       \le\ln |A|.                                                        \tag{2}
```

Take the indices $`J`$ with positive summand. Independently sample $`X`$ uniformly from $`A`$ and $`U_j`$ uniformly from the indicated progression. Put $`V_j=c r_j U_j`$. The sum of the $`V_j`$ over $`J`$ has entropy $`|J|\ln L`$ by the digit condition and the common nonzero step. Adding independent $`X`$ can only raise this entropy. For an independent sum $`Y`$ of earlier increments, the increment in entropy on adjoining $`V_j`$ to $`X+Y`$ equals $`I(V_j;X+Y+V_j)`$. By data processing this is at most $`I(V_j;X+V_j)\le\ln|A+c r_jB|-\ln|A|`$. Adding the inequalities proves (2). In particular the number of indices with expansion factor at most $`L e^{-\delta}`$ is at most $`\ln|A|/\delta`$ for any $`\delta>0`$.

## Wide digits at the actual prime

Let $`c_w(y)`$ be the collision probability of two independent fair binary words of width $`w`$ at $`y`$, and set $`u_w(y)=c_w(y)-2^{-w}`$. Fix an integer $`C\ge2`$. Outside $`O_C(2^n\ln(n)/n^4)`$ primes of each sufficiently large dyad $`[2^n,2^{n+1})`$, the following holds simultaneously for all eligible choices. Take $`2\le w\le n`$, $`1\le m\le n`$, integers $`2\le L\le n^C`$ and $`4(w-1)\log_2(L+1)\le q\le n^C`$, and a mark of order greater than $`2(w-1)^2`$. Then

```math
 u_w(y)>n^{3C+6}(2L-1)^m/2^n
 \quad\Longrightarrow\quad
 1,y^q,\ldots,y^{(m-1)q}\text{ are }(L-1)\text{-dissociated}.          \tag{3}
```

Take the difference polynomial $`F`$ of two independent fair words of width $`w`$. For nonzero $`F`$ normalize its leading sign, discard the initial monomial and all cyclotomic factors, and call the resulting monic polynomial $`D`$. It may be one. Its irreducible factors are algebraic-unit polynomials, since the nonzero end coefficients of $`F`$ have modulus one. A root of a removed $`\Phi_a`$ has order dividing $`a\le 2\varphi(a)^2\le2(w-1)^2`$. Indeed the product formula for $`\varphi(a)^2/a`$ has factors $`\ell^{v-2}(\ell-1)^2`$ over exact prime powers $`\ell^v`$, and only $`2^1`$ contributes less than one. Thus $`F(y)=0`$ implies $`D(y)=0`$ at these orders.

Each irreducible factor of degree $`d`$ in $`D`$ has a root $`z`$ with $`|z|\ge2^{1/(4d)}`$ by applying Dimitrov's theorem to its reversed polynomial. Thus $`|z^q|\ge L+1`$. If $`G`$ is nonzero of degree below $`m`$ with integer coefficients of modulus at most $`L-1`$, its leading term at $`z^q`$ exceeds the sum of the moduli of all lower terms. Consequently $`R=\mathrm{Res}(D,G(T^q))`$ is a nonzero integer. Take $`R=1`$ when $`D=1`$ or $`F=0`$. At an eligible mark, if the nonzero polynomials satisfy $`F(y)=G(y^q)=0`$, then $`p\mid R`$. [Dimitrov, Theorem 1](https://arxiv.org/abs/1912.12545)

Write $`M`$ for the multiplicative Mahler measure. Parseval and Jensen's inequality give $`M(D)\le M(F)\le\sqrt w`$ when $`F\ne0`$. The product of the evaluations at all roots of $`D`$ gives

```math
 \ln|R|\le(w-1)\ln(mL)+q(m-1)\ln M(D)
             \ll_C n^{C+1}\ln n .
```

Every sampled pair therefore has $`O_C(n^C\ln n)`$ distinct prime divisors in the dyad. For fixed parameters, average $`1_{p\mid R}`$ over $`F`$ and all $`(2L-1)^m`$ coefficient vectors of $`G`$, assigning the zero vector contribution zero. Sum these averages over the at most $`n^{2C+2}`$ admissible parameter tuples to obtain $`Z_p`$. The total over dyadic primes is $`O_C(n^{3C+2}\ln n)`$. Discard primes where $`Z_p>n^{3C+6}/2^n`$. If even one nonzero $`G`$ vanishes at $`y^q`$, its term contributes at least $`u_w(y)/(2L-1)^m`$. This proves (3), uniformly over marks. The exceptional count divided by the dyadic prime count tends to zero and also gives relative density zero through arbitrary cutoffs. [Earlier sieve for binary digits](../2026-12-09/how-quickly-the-powers-of-an-arbitrary-slow-generator-recover-binary-growth.md)

## Choosing the parameters from the observed support

Put $`E=-\log_2 c_n(y)\le\log_2 K`$ by Cauchy–Schwarz. Along the stated slow sequences, $`w=\lceil E\rceil+1`$ lies between two and $`n`$ for all sufficiently large $`n`$. Adding independent bits reduces collision probability, so $`u_w(y)\ge 2^{-E-1}`$. The progression bound for arbitrary subset sums supplies an arithmetic progression in $`S`$ of integer length $`L\asymp\ln(1/h)/h`$. We can choose $`L\le n^2`$ since $`1/h\le n/\ln2`$. As $`E=O(hn)`$, we have $`(w-1)\log_2(L+1)=O(nh\ln(1/h)+\ln n)=o(n)`$. Take $`C=2`$ and $`q=2n`$. Choose $`m`$ maximal with

```math
 (2L-1)^m\le 2^{n-E-2}n^{-(3C+6)} .
```

This gives $`m\sim n\ln2/\ln(2L-1)`$ and the strict hypothesis of (3). Apply (2) with $`c=y^t`$. The fraction of exceptional indices is $`O(h\ln L)=o(1)`$. At $`t=0`$ the later blocks can start as far out as $`O(n^2/\ln L)`$. [Progression length in the ordinary endpoints](the-logarithmic-factor-in-the-growth-of-progression-free-subset-sums.md)

## Additive energy on the same dilations

For any binary-dissociated list $`r_j`$ and nonempty sets $`A,B`$, write $`E^+(A,c r_jB)`$ for the number of ordered additive quadruples between the two sets. One also has

```math
 \sum_j\left(\frac{E^+(A,c r_jB)}{|A|\,|B|^2}-\frac1{|B|}\right)^2
       \le 2(1-1/|B|)^2\ln|A|.                                          \tag{4}
```

Here binary dissociation means that no nonzero signed relation exists. Let $`e_p(x)=\exp(2\pi i x/p)`$ and $`\widehat\mu_A(\xi)=|A|^{-1}\sum_{a\in A}e_p(a\xi)`$. Tilt the uniform frequency measure by density $`|A|\,|\widehat\mu_A|^2`$, which has mean one and relative entropy $`\kappa\le\ln|A|`$. For any $`v\ne0`$, real $`t_j`$ and phases $`\phi_j`$, the uniform exponential moment of $`\sum_j t_j\cos(2\pi v r_j\xi/p+\phi_j)`$ is at most $`\prod_j\cosh t_j\le\exp(\sum_j t_j^2/2)`$. Indeed convexity bounds each exponential on the interval $`[-1,1]`$ by the secant $`\cosh t_j+x\sinh t_j`$. In the product every nonconstant frequency averages to zero by dissociation. The relative entropy variational inequality, with phases chosen to make the tilted means real and nonnegative, and optimization over $`t_j`$ give $`\sum_j|\mathbb E_{\rm tilt}e_p(vr_j\xi)|^2\le2\kappa`$.

Expand $`|\widehat\mu_B|^2`$ as a nonnegative linear combination of characters with total coefficient one and constant coefficient $`1/|B|`$. Its tilted mean at $`c r_j\xi`$ is exactly $`E^+(A,c r_jB)/(|A|\,|B|^2)`$ by orthogonality. The Euclidean triangle inequality over its nonconstant characters proves (4).
