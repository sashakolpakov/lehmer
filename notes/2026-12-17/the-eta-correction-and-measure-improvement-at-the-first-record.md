# The eta correction and the measure improvement at the first record

Let $`\tau=1.1762808\ldots`$ be the degree-ten benchmark. Suppose $`d`$ is the least degree of a nontorsion algebraic unit with Mahler measure below $`\tau`$, and let $`\mu`$ be the least measure through degree $`d`$. Put $`g=\log(\tau/\mu)>0`$. The degree census and the nonreciprocal bound give even $`d\ge56`$. At cutoff $`d`$ let $`d_n`$ be the least degree minimizing $`S_n(P)=2^{\deg P}\lVert P^{[n]}\rVert_1`$ among minimal polynomials of these units of degree at most $`d`$. The polynomial $`P^{[n]}`$ has the $`n`$th powers of the roots of $`P`$, with multiplicity, and the norm sums absolute coefficients. Define

~~~math
 T=\{n\ge1:d_n\lt d\},\qquad e_n=d-d_n,\qquad
 F(q)=\prod_{n\ge1}(1-q^n)^{e_n},\qquad
 \Pi(q)=\prod_{n\ge1}(1-q^n)^{-d_n}.
~~~

At this cutoff $`F`$ is a polynomial and $`\Pi(q)=q^{d/24}\eta(z)^{-d}F(q)`$, with $`q=e^{2\pi iz}`$. [Saturation at the first record](a-prescribed-rational-cusp-for-the-winning-degree-partition-product.md#a-first-drop-forces-exact-saturation-at-one-degree)

The set $`T`$ is closed under divisors. Thus a primitive $`b`$th root is a zero of $`F`$ **exactly when degree $`d`$ loses at width $`b`$**, where a tied smaller degree counts as a loss. Write $`\nu_b`$ for the multiplicity at that root and $`m=\deg F`$. With

~~~math
 A=\left\lfloor\frac{(d-20)\log2}{g}\right\rfloor,\qquad
 B=\left\lfloor\frac{(2d-2)\log2}{g}\right\rfloor
~~~

one has $`[1,A]\cap\mathbb Z\subseteq T\subseteq[1,B]`$ and

~~~math
 (d-19)\lfloor A/b\rfloor\le\nu_b\le(d-2)\lfloor B/b\rfloor,\qquad
 (d-19)\frac{A(A+1)}2\le m\le(d-2)\frac{B(B+1)}2.                    \tag{1}
~~~

In particular $`m\asymp d^3/g^2`$ and $`\nu_1\asymp d^2/g`$, with absolute constants. Since $`g<\log\tau<(\log2)/4`$, we have $`A\ge4(d-20)`$. Hence $`m\ge8(d-19)(d-20)^2>2d^3`$, the last inequality following at $`d=56`$ and increasing after division by $`d^3`$. These bounds apply at every width, including those below 4096. [Benchmark polynomial and its real root](../2026-12-15/a-finite-degree-cutoff-when-capped-subset-sums-miss-one-residue.md)

## The exceptional widths and their multiples

For a degree-$`a`$ unit polynomial, $`2^aM(P)^n<S_n(P)<4^aM(P)^n`$. The lower strict inequality follows by averaging the logarithm of the boundary modulus, which is strictly below the log coefficient norm on an open arc. The upper one follows by multiplying $`1+|\alpha|^n\le2\max(1,|\alpha|^n)`$ over all roots, with a strict factor at a root off the unit circle. Comparing the degree-$`d`$ lower bound $`2^d\mu^n`$ with the benchmark upper bound $`2^{20}\tau^n`$ proves that all widths through $`A`$ lie in $`T`$. For $`n>B`$ a measure minimizer of degree $`d`$ has score below $`4^d\mu^n<4\tau^n`$. Every smaller degree has score above $`4\tau^n`$, since its measure is at least $`\tau`$ and its degree at least two. This proves the inclusions, and it also explains why $`F`$ is finite. At an exceptional width the winning degree is at most 19, since a smaller-degree competitor of degree at least 20 has score above the benchmark upper bound.

If $`d_n=d`$, choose a winner $`P`$ there. Multiplication of the $`k`$ rotated copies of $`P^{[n]}`$ and the coefficient triangle inequality give $`S_{kn}(P)\le2^{-d(k-1)}S_n(P)^k`$. Since $`S_n(P)<2^{20}\tau^n`$, for $`k\ge2`$ this is below $`2^{20k-d(k-1)}\tau^{kn}<4\tau^{kn}`$. It beats every smaller degree. Hence $`d_{kn}=d`$, which proves divisor closure of $`T`$. The identity $`\nu_b=\sum_{b\mid n}e_n`$ now gives $`\nu_b>0`$ exactly for $`b\in T`$. Using $`d-19\le e_n\le d-2`$ on $`T`$ and $`m=\sum_n n e_n`$ gives (1). [Rotated coefficient product](../2026-12-15/how-far-a-winning-graeffe-degree-can-fall-at-later-widths.md#comparison-by-the-exact-coefficient-loss)

Above the known ordinary-width threshold the description is sharper. For $`n\ge4096`$ the least winning degree among the old degrees is ten. Indeed all degrees at least 20 in the old family are excluded by the preceding score bound, and the benchmark wins among the smaller degrees at these widths. Thus $`e_n=(d-10)\mathbf1_T(n)`$ for every $`n\ge4096`$. If also $`ng\ge(2d-10)\log2`$, the new minimizer beats the benchmark's lower bound $`2^{10}\tau^n`$. For example both the exponent and degree of the correction can be written as sums with constant multiplicity $`d-10`$ over the old winning widths, with absolute errors at most $`10\cdot4095`$ and $`10\cdot4095\cdot4096/2`$, respectively. Here the exponent at $`1`$ is meant, and the errors come from $`|d_n-10|\le9`$ on early exceptional widths. [Benchmark at ordinary widths](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

## What a single fixed cusp measures

For every primitive $`b`$th root $`\xi`$, let $`Q(q)=q\,d\log\Pi(q)/dq`$. At this fixed cusp,

~~~math
 \mathop{\mathrm{Re}}Q(\xi e^{-t})
 =\frac{d\zeta(2)}{b^2t^2}
  -\frac{d/2+\nu_b}{t}
  +\frac d{24}+\frac m2+O_{d,b,F}(t)\qquad(t\downarrow0).              \tag{2}
~~~

The simple-pole coefficient detects the winner at width $`b`$. The constant term recovers the *entire* degree $`m`$, even at a cusp where $`F(\xi)\ne0`$. Thus the constant term is strictly larger than $`d/24+d^3`$. An independent upper bound at or below that threshold at one cusp for every possible first record would exclude a smaller measure.

To verify (2), the absolute value of the eta transformation at the rational cusp gives

~~~math
 \log|q^{d/24}\eta(z)^{-d}|
  =\frac{d\zeta(2)}{b^2t}+\frac d2\log\frac{bt}{2\pi}
       -\frac{dt}{24}+O_{d,b}(e^{-4\pi^2/(b^2t)}).
~~~

After the transformation the remaining eta product has nome of absolute value $`e^{-4\pi^2/(b^2t)}`$ with constant argument along the radius, so its differentiated error is exponentially small as well. Each exceptional Euler factor contributes

~~~math
 \frac{d}{dt}\log|1-\xi^ne^{-nt}|
 =\frac{\mathbf1_{b\mid n}}t-\frac n2+O_{n,b}(t).
~~~

For $`b\nmid n`$ use $`\mathop{\mathrm{Re}}(\xi^n/(1-\xi^n))=-1/2`$. For $`b\mid n`$ expand $`n/(e^{nt}-1)`$. Sum with weights $`e_n`$ and use $`-d\log|\Pi(\xi e^{-t})|/dt=\mathop{\mathrm{Re}} Q(\xi e^{-t})`$. [Dedekind eta transformation, DLMF §23.18](https://dlmf.nist.gov/23.18)

The real cusp also gives the exact last exceptional width $`N=\max T`$. The analytic germ

~~~math
     \frac{d}{dt}\log F(e^{-t})-\frac{\nu_1}{t}
~~~

has Taylor radius $`2\pi/N`$. Its nonzero poles come from the points $`2\pi i k/n`$ for $`n\in T`$ and $`k`$ a nonzero integer. At a shared pole all residues add with positive sign, and $`\pm2\pi i/N`$ are the nearest ones. Consequently

~~~math
 \frac{(d-20)\log2}{N+1}\lt g\le\frac{(2d-2)\log2}{N}.
~~~

In particular the radius is comparable to $`g/d`$ with absolute constants. Uniform analytic extension to a disk of radius strictly larger than $`2\pi/[4(d-20)]`$ for all possible first records would also suffice to rule them out. Neither that extension nor the required upper estimate in (2) follows from eta's transformation law.

## Later measure records

More generally suppose the least measure through degree $`d-1`$ is $`\tau'`$ and its least attaining degree is $`a`$. Suppose a strict measure record of degree $`d\ge4a-2`$ lowers it to $`\mu'`$. Set $`g'=\log(\tau'/\mu')`$. The same argument gives a divisor-closed exceptional set, with the estimates in (1) after replacing $`g`$ by $`g'`$, $`20`$ by $`2a`$ and $`19`$ by $`2a-1`$. The old test polynomial has score below $`2^{2a}\tau'^n`$. A new winner at $`n`$ therefore scores below $`2^{2ak-d(k-1)}\tau'^{kn}\le4\tau'^{kn}`$ at every $`kn`$ with $`k\ge2`$. The exponent bound follows at $`k=2`$ from $`d\ge4a-2`$ and is decreasing thereafter. Estimate (2) and the radius formula apply at these records as well. The first degree below the benchmark satisfies the required separation with $`a=10`$. Subsequent record degrees may be closer together.

## How closely a quasimodular form fits the real cusp

Put $`E(t)=\sum_{n\ge1}n/(e^{nt}-1)`$, so $`E(t)=(1-E_2(it/(2\pi)))/24`$. At the real cusp write $`\nu=\sum_n e_n`$ and $`m=\sum_n ne_n`$. At a first record the fixed level-two model

~~~math
 Q_2(t)=(d-2\nu)E(t)+8\nu E(2t)+m/2-\nu/4
~~~

matches $`Q(e^{-t})`$ through its constant term. Its error is

~~~math
 Q(e^{-t})-Q_2(t)=-\frac{t}{12}\sum_{n\in T}n^2e_n+O_F(t^3).
~~~

Indeed $`E(t)=\zeta(2)/t^2-1/(2t)+1/24`$ up to an exponentially small error times $`O(t^{-2})`$ by eta inversion. Substitute into the model and expand $`n/(e^{nt}-1)=1/t-n/2+n^2t/12+O_n(t^3)`$ in each finite correction. By (1) the magnitude of the linear coefficient is at least $`(d-19)A(A+1)(2A+1)/72`$. Every holomorphic weight-two quasimodular form on a congruence subgroup has at this cusp only terms of orders $`t^{-2},t^{-1}`$ up to exponentially small errors times a fixed power of $`t`$. This follows from its transformation law and the Fourier expansions at the cusp of the form and its depth-one coefficient. Allowing an additive constant thus gives the optimal order of approximation in this class. [Integer cusp test for the unrestricted series](a-quadratic-cusp-coefficient-and-a-jacobi-index-for-the-first-drop.md)

At any cutoff $`D`$, without a record assumption, there is also a global size identity. Set $`e_n=D-d_{D,n}\ge0`$, $`F_D=\prod_n(1-q^n)^{e_n}`$ and $`R_D=qF_D'/F_D`$. Then

~~~math
 \sup_{|q|<1}\mathop{\mathrm{Re}}R_D(q)=\frac12\sum_{n\ge1}n e_n,
~~~

allowing infinity. If $`F_D`$ is finite, write its roots $`\xi`$ with multiplicities. Each factor contributes $`2\mathop{\mathrm{Re}}(q/(q-\xi))=1-(1-|q|^2)/|\xi-q|^2`$. Letting $`q`$ approach any point of the unit circle outside the roots gives the equality. In general, if $`\mathop{\mathrm{Re}}R_D\le C`$, the nonnegative function $`C-\mathop{\mathrm{Re}}R_D(re^{i\theta})`$ has mean $`C`$. The modulus of each positive-index Fourier coefficient is at most that mean, giving $`r^k\sum_{n\mid k}ne_n\le2C`$. Let $`r`$ increase to one and take $`k=\mathrm{lcm}(1,\ldots,H)`$. Every partial sum through $`H`$ is at most $`2C`$. Since the exponents are integers, finite supremum forces a polynomial correction.
