# Scalar conjugates of the score ratio on the square torus

Write $`G_r`$ for the minimum of $`2^{\deg P}\|P^{[r]}\|_1`$ over the minimal polynomials of nontorsion algebraic units. The powered polynomial raises the roots to their $`r`$th powers with multiplicity. Write $`T_r`$ for the same score of the degree-ten Lehmer polynomial alone, $`h=\inf_P\log M(P)`$ and $`h_0=\log M(P_0)<\log(1.1763)`$. A first drop means $`\delta=h_0-h>0`$. At $`N=6X+3`$ take the positive algebraic number $`C_X`$ obtained as the quotient of the two score sums at the complex multiplication point $`i`$ below, and let $`f_X`$ denote its primitive integral minimal polynomial.

**Theorem.** A first drop forces, at every sufficiently large $`X`$,

~~~math
 \deg f_X\gg\varphi(N),\qquad
 \log M(f_X)\gg \delta X\varphi(N).
~~~

At the widths $`X=(p-1)/2`$ with $`p>3`$ prime the explicit estimates are

~~~math
 \deg f_X\ge (p-1)/2=X,\qquad
 \log M(f_X)\ge(\delta-o(1))X^2 .
~~~

Thus even $`\deg f_X<X`$ at infinitely many of these prime widths would rule out every first drop. An upper bound $`\log M(f_X)=o(X^2)`$ there along a subsequence would do the same. The required upper bounds remain open. If the benchmark is optimal then $`C_X=1`$ for all $`X\ge4096`$. [Definition and the original one-value height bound](approximating-the-raw-score-series-by-holomorphic-modular-forms.md#comparing-the-two-series-at-one-complex-multiplication-point)

## Positive conjugates

For $`a\in(\mathbb Z/N\mathbb Z)^\times`$ let $`|a|_N`$ be its distance to zero modulo $`N`$. Put $`q=e^{2\pi iz}`$ and

~~~math
 B^a_{r,N}(z)=\sum_{\substack{m,k\ge1\\m\equiv\pm ar\bmod N\\k\equiv\pm a\bmod N}} m q^{mk},
 \qquad D^a_A(z)=\sum_{X\lt r\le2X}(A_r/r)B^a_{r,N}(z),\qquad
 C(a)=D^a_G(i)/D^a_T(i).
~~~

All the $`C(a)`$ belong to a single Galois orbit over $`\mathbb Q(i)`$ under scalar reciprocity, with $`C(1)=C_X`$. The number of distinct values in this scalar orbit is $`\varphi(N)/|H_X|`$, where $`H_X=\{a:C(a)=C(1)\}`$ is a subgroup of the unit group. In particular $`u\in H_X`$ implies $`C(au)=C(a)`$ at every $`a`$.

Indeed $`D^1_G/D^1_T`$ has rational Fourier expansion and is modular on $`\Gamma_1(N^2)`$. Complex multiplication for the square lattice sends a scalar unit idele reducing to $`t`$ modulo $`N^2`$ to the action of $`tI`$ on this modular function at $`i`$, up to the choice of inverse Artin map. Every unit modulo $`N^2`$ has such a lift. For the usual right action write $`tI=\mathop{\rm diag}(1,t^2)\mathop{\rm diag}(t,t^{-1})`$. The first matrix acts trivially on the rational coefficients. Lift the second to a matrix with entries $`A,B,C,D`$ in $`\mathrm{SL}_2(\mathbb Z)`$ agreeing with it modulo $`N^2`$. Its action on $`Nz`$ has entries $`A,NB,C/N,D`$ and reduces to the same diagonal modulo $`N`$.

The two residue filters in $`B^1_{r,N}`$ come from the logarithmic derivatives of $`g_{(r/N,b/N)}(Nz)`$ averaged over $`b\bmod N`$ with weights $`(\zeta^b+\zeta^{-b})/N`$, $`\zeta=e^{2\pi i/N}`$. Under the weight-two slash action these Siegel indices become $`(tr/N,t^{-1}b/N)`$ modulo integers. Constant roots of unity in the transformation disappear on differentiation, and the dilation introduces the same factor $`N`$ in both descriptions of the derivative. The leading logarithmic derivative is independent of $`b`$, so it vanishes in the average. Fourier orthogonality on $`b`$ gives $`k\equiv\pm t\bmod N`$ and the Euler factors have $`m\equiv\pm tr\bmod N`$. Thus the transformed quotient is exactly $`D^a_G/D^a_T`$ for $`a=t\bmod N`$. This factors the scalar action on the orbit through the unit group modulo $`N`$. Positivity makes all the displayed evaluations finite. [Explicit Shimura reciprocity, Gee](https://www.numdam.org/item/JTNB_1999__11_1_45_0/) · [Siegel functions and their transformation](https://www.numdam.org/item/CM_1978__37_3_321_0/)

## Reading a specific width in a conjugate

The elementary score inequalities give $`G_r^{1/r}\to e^h`$ and $`T_r^{1/r}\to e^{h_0}`$. Since the weights are positive, every $`C(a)`$ is a weighted mean of $`G_r/T_r`$ on the block. After a drop,

~~~math
 0\lt C(a)\le\exp(-\delta X+o(X))
~~~

uniformly in $`a`$. A more precise formula holds if $`r_0=|a^{-1}|_N`$ is in $`(X,2X]`$ and $`b=|a|_N>N/200`$. Then

~~~math
 \log C(a)=-\delta r_0+o(X)
~~~

uniformly for these scalars.

For the proof the unique width in the block admitting $`m=1`$ is $`r_0`$. The term $`m=1,k=b`$ contributes $`e^{-2\pi b}`$ to its kernel. For other widths $`m\ge2`$, so each kernel at $`i`$ is bounded by $`\sum_{m\ge2,k\ge b}m e^{-2\pi mk}\ll e^{-4\pi b}`$ with an absolute constant. For either input $`A=G,T`$ the ratio of the largest $`A_r`$ on the block to $`A_{r_0}`$ is at most $`\exp(h_0X+o(X))`$. The factors $`1/r`$ vary by at most two. Including all other widths therefore changes the selected summand by a relative $`O(X\exp(h_0X-2\pi b+o(X)))`$, which tends to zero exponentially since $`2\pi(6/200)>h_0`$. The kernel at the selected width cancels in the quotient, giving the formula.

## The scalar stabilizer

Suppose along a sequence tending to infinity that $`|H_X|\to\infty`$. For a nonzero pair of integers $`(v,w)`$ call $`N/\gcd(N,v+wu)`$ the denominator of that frequency at $`u`$. One can choose $`u\in H_X`$ so these denominators tend to infinity for every fixed nonzero pair. Indeed when $`w\ne0`$, a denominator at most $`L`$ forces $`wu\equiv-v\bmod N/d`$ for some $`d\mid N`$ at most $`L`$. There are at most $`d|w|`$ residues modulo $`N`$ satisfying each such congruence, uniformly in $`N`$. When $`w=0`$ the assertion is automatic for fixed $`v\ne0`$. A diagonal choice avoids all the finitely many bounded-denominator exceptions at each stage.

For uniformly chosen units $`t`$ the pairs $`(t/N,ut/N)`$ then become equidistributed on the two-torus. At frequency $`(v,w)`$ the Fourier coefficient is the normalized Ramanujan sum $`\mu(d)/\varphi(d)`$ with $`d=N/\gcd(N,v+wu)`$. It tends to zero. The same calculation in one variable gives equidistribution of $`t^{-1}/N`$ and $`(ut)^{-1}/N`$ individually since each is a uniform unit. [Ramanujan sums](https://dlmf.nist.gov/27.10)

There is consequently a unit $`t`$ with

~~~math
 0.170< |t|_N/N<0.242,\qquad
 0.258< |ut|_N/N<0.330,\qquad
 |t^{-1}|_N,\ |(ut)^{-1}|_N>N/200 .
~~~

The first two constraints have limiting joint probability $`(2\cdot0.072)^2=0.020736`$. The two inverse exclusions together remove at most $`0.020+o(1)`$ by the union bound. Both widths selected are in $`(X,2X]`$ for large $`X`$, and their separation exceeds $`0.016N`$. The reading formula gives different values at $`t^{-1}`$ and $`(ut)^{-1}`$ for large $`X`$ after a drop. Since their quotient as group indices is $`u^{-1}\in H_X`$, the two values must agree. This contradiction bounds the size of the scalar stabilizer.

Thus there are $`\gg\varphi(N)`$ distinct roots of $`f_X`$ of absolute value at most $`\exp(-\delta X+o(X))`$. For a primitive integral polynomial with nonzero constant term, the product of the reciprocals of the absolute values of all roots inside the unit circle is $`M(f_X)/|f_X(0)|\le M(f_X)`$. This proves both all-width bounds.

## Prime widths

Now take $`N=3p`$ with $`p=2X+1`$ prime tending to infinity. Eventually every stabilizer element reduces to $`1`$ or $`-1`$ modulo $`p`$. Otherwise select $`u\in H_X`$ with neither reduction along a subsequence. Its order stays bounded by the preceding result, so pass to a subsequence of fixed order $`e`$. The denominator of each fixed nonzero frequency again tends to infinity. If it stayed bounded along a subsequence, we would have $`v+wu\equiv0\bmod p`$ there. A single nonzero coordinate cannot give this for large $`p`$. When $`v,w`$ are both nonzero, raising to the $`e`$th power gives $`p\mid(-v)^e-w^e`$. Infinitely many such primes force $`v=\pm w`$, which in turn forces $`u\equiv\pm1\bmod p`$. This contradiction justifies using the same equidistribution and separation argument. It excludes the selected stabilizer elements.

The units modulo $`3p`$ reducing to $`\pm1`$ modulo $`p`$ number four. Hence there are at least $`\varphi(3p)/4=(p-1)/2`$ distinct exponentially small conjugates. This gives the claimed constants at prime widths. The argument bounds the degree and measure **from below after a drop**. An independent upper bound small enough to contradict either conclusion would settle the sharp benchmark.

## A finite-scale consequence for the original ordinary subset sums

Let $`\ell`$ be a prime and $`x`$ a multiplier of order at least $`n=\lceil\log_2\ell\rceil`$. Put $`g=(\log Y)/n`$, where $`Y`$ counts distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. There is an absolute $`c>0`$ such that at every sufficiently large $`X=(p-1)/2`$ with $`p`$ prime,

~~~math
 \deg f_X\lt X\quad\Longrightarrow\quad
   g\ge c\min\!\left(1,\frac Xn\log(2+n/X)\right)
~~~

at every eligible input. The two primes are independent. In particular, one saving of one in the degree at such a width certifies a positive ordinary exponential rate for every $`n\le X`$. The saving for the actual CM values at arbitrarily large prime widths remains open.

To see this, on any sequence with $`g\to0`$ the finite-field inverse produces one unit of log measure $`O(g)`$ and degree $`O(ng/\log(1/g))`$. Testing it in the raw scores gives $`\log G_r=O(rg+ng/\log(1/g))`$. Thus if $`X\to\infty`$ and $`ng/\log(1/g)=o(X)`$, the bound $`\log G_r=o(X)`$ holds uniformly across the whole block. All preceding estimates of scalar values now apply on this sequence with local numerator slope zero and with $`\delta=h_0`$. In particular every width in the block has $`\log(G_r/T_r)=-h_0r+o(X)`$, and the argument with separated scalar residues first bounds the stabilizer and then gives, at prime widths,

~~~math
     \deg f_X\ge X,\qquad \log M(f_X)\ge (h_0-o(1))X^2 .
~~~

If the claimed finite-field inequality failed for every absolute $`c>0`$ and width cutoff, there would be $`X\to\infty`$ with $`\deg f_X<X`$ and $`g=o(\min(1,t^{-1}\log(2+t)))`$, $`t=n/X`$. Then $`g\to0`$ and $`tg/\log(1/g)\to0`$. For bounded $`t`$ the latter follows immediately, and for $`t\to\infty`$ use $`\log(1/g)\ge(1-o(1))\log t`$. Also $`n\to\infty`$ since $`Y\ge2`$. This gives the contradiction. [Simultaneous degree and measure bounds at slow multipliers](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)
