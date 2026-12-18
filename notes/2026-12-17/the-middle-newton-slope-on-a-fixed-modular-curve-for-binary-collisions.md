# The middle Newton slope on a fixed modular curve for binary collisions

For the minimal polynomial $`P`$ of a nontorsion algebraic unit, put $`d=\deg P`$ and $`H=\ln M(P)`$. A generating polynomial on $`X_0(2)`$ recovers $`H`$ to relative error tending to zero as the degree grows. Its Newton polygon uses one cusp and only odd cyclotomic orders through $`6d`$. In a prime field one short collision between ordinary binary words already specifies the input.

## A generating polynomial of modular functions

For odd $`t\le T=6d`$, let $`C_t=|\mathrm{Res}(P,\Phi_t)|`$, where $`\Phi_t`$ is the cyclotomic polynomial. Write $`\psi(t)=t\prod_{\ell\mid t}(1+1/\ell)`$ with primes in the product. Put

~~~math
 b_t=\sum_{\ell\mid C_t}\lfloor d\log_2\ell\rfloor v_\ell(C_t),\qquad
 a_t=\psi(t)\varphi(t),\qquad U(z)=\Delta(2z)/\Delta(z).
~~~

The weight at each prime is the binary length of $`\ell^d`$ minus one. Alternatively take $`b_t=\lfloor d\log_2 C_t\rfloor`$. Both conventions give $`(1-1/d)\ln C_t\le(\ln2)b_t/d\le\ln C_t`$. Form

~~~math
 \mathcal G_P(Y,z)=
 \prod_{\substack{t\le6d\\t\ {\rm odd}}}
       \left(1+Y^{a_t}U(z)^{\psi(t)b_t}\right).                      \tag{1}
~~~

The exponent $`\psi(t)`$ comes from a function-field norm. On $`X_0(2t)`$ the maps to $`X_0(2)`$ given by $`z\mapsto z`$ and $`z\mapsto tz`$ have degree $`\psi(t)`$. For the first map this counts the cyclic subgroups of order $`t`$ on a generic elliptic curve. The dual isogeny gives the same count for the second. At a cusp $`a/c`$ in lowest terms both maps preserve the parity of the reduced denominator because $`t`$ is odd. Thus both send it to the same one of the two cusps on $`X_0(2)`$. The divisor of $`U`$ is $`[\infty]-[0]`$ by its Fourier expansion and discriminant inversion. Pulling this divisor back by the second map and pushing forward by the first multiplies it by $`\psi(t)`$. Consequently the norm of $`U(tz)`$ equals $`U(z)^{\psi(t)}`$ up to a constant. Equation (1) normalizes the leading Fourier coefficient to one in each norm. [Degeneracy maps and cyclic subgroups, Stein](https://www.wstein.org/books/modform/modform/weight_two.html) · [Discriminant transformation](https://dlmf.nist.gov/23.18#E5)

Take the lower Newton polygon in $`Y`$ at the cusp zero. This is the lower convex hull of the points whose horizontal coordinates are indices of nonzero coefficients and whose vertical coordinates are their vanishing orders at that cusp, with negative order for a pole. Count each slope with multiplicity equal to its horizontal length. Let $`s(P)`$ be $`(\ln2)/d`$ times the median of the **negatives** of these slopes, including horizontal segments. Either middle convention works. Then

~~~math
                        s(P)/H\longrightarrow1                         \tag{2}
~~~

uniformly over all $`P`$ as $`d\to\infty`$. For $`H\le B`$ fixed one also has $`|s(P)-H|\ll_B\ln(3d)/\sqrt d`$. The normalized negative slopes are exactly $`(\ln2)b_t/(d\varphi(t))`$ with multiplicities $`a_t`$. Each binomial has geometric slope $`-b_t/\varphi(t)`$, and the slopes of a product concatenate in sorted order. Indeed for any supporting slope the product of the corresponding initial forms is nonzero in the associated graded polynomial ring, so the extremal exponents add.

## How much of the polygon can be exceptional

For odd $`t`$ one has $`a_t=t^2\prod_{\ell\mid t}(1-\ell^{-2})\le t^2`$. Their total through $`T`$ is

~~~math
 D_T=\sum_{\substack{t\le T\\t\ {\rm odd}}}a_t
 =\frac{4}{21\zeta(3)}T^3+O(T^2).
~~~

Expand the product as $`\sum_{e\mid t}\mu(e)/e^2`$ and use $`\sum_{k\le T/e,\ k\ {\rm odd}}k^2=(T/e)^3/6+O((T/e)^2)`$ for odd $`e\le T`$. The leading constant is $`\tfrac16\prod_{\ell>2}(1-\ell^{-3})`$.

For every fixed $`\epsilon>0`$ at most $`d/2+o_\epsilon(d)`$ orders have $`|\ln C_t-H\varphi(t)|>\epsilon H\varphi(t)`$, uniformly without a ceiling on $`H`$. Even if these were the largest odd integers in the window, their total horizontal length would be at most

~~~math
 \frac{T^3-(T-d)^3}{6}+o_\epsilon(d^3)
         =\left(\frac{91}{6}+o_\epsilon(1)\right)d^3 .
~~~

This is below $`D_{6d}/2`$ by a fixed positive proportion for large $`d`$, using $`\zeta(3)<5/4`$. Thus more than half the length has normalized negative slopes in $`[(1-1/d)(1-\epsilon)H,(1+\epsilon)H]`$. This proves (2). [Uniform exceptional-order bound](../../research/lehmer-mahler-measure/the-median-cyclotomic-resultant-at-the-degree-of-the-input.md#a-global-count-of-exceptional-cyclotomic-norms)

One has the following error bound with an absolute implied constant and $`L=\ln(3d)`$ for sufficiently large $`d`$.

~~~math
              |s(P)-H|\ll \sqrt{(L+H)L/d}+(L+H)/d .                   \tag{3}
~~~

Discard the at most $`d/2`$ orders marked by a unit-circle conjugate in the uniform subset bound. For a set of remaining orders with total totient $`N`$ its signed discrepancy is $`O(\sqrt{dN(L+H)L}+d(L+H))`$ at $`T=6d`$. For either sign of the deviation $`\ln C_t-H\varphi(t)`$, if at least $`0.02d`$ indices deviate by more than $`\eta\varphi(t)`$ with that sign, then $`N\gg d^2`$ for those indices. Indeed the number of integers with totient at most $`v`$ is $`O(v)`$, so any $`k`$ distinct integers have total totient $`\gg k^2`$. Dividing the discrepancy estimate by $`N`$ rules this out when $`\eta`$ is a sufficiently large absolute multiple of the right side of (3). There are then at most $`0.55d`$ bad orders altogether for large $`d`$. Their weight is at most $`(6^3-4.9^3)d^3/6+O(d^2)<D_{6d}/2`$. Rounding adds at most $`(H+\eta)/d`$ to the individual error on the retained orders. This proves (3). It also gives relative error $`O(\ln^4(3d)/\sqrt d)`$ by the degree-height bound. [Subset discrepancy in (3)](../../research/lehmer-mahler-measure/only-unit-circle-conjugates-contribute-a-linear-exceptional-order-count.md#counting-the-low-norms) · [Bateman's totient count](https://doi.org/10.4064/aa-21-1-329-345) · [Voutier's height bound](https://arxiv.org/abs/1211.3110)


## Reading the slope from one ordinary binary collision

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Let $`Y_n(x)`$ be the number of subset sums of $`1,x,\ldots,x^{n-1}`$ and $`g=\ln Y_n(x)/n`$. Take one nonzero signed difference $`F`$ of two equal binary sums at $`x`$, supported in an interval of length $`j`$ with $`j^2=o(n)`$. Translate the interval to the origin, trim zero coefficients from both ends and normalize the leading sign. Let $`w`$ count the nonzero coefficients.

Exactly one distinct irreducible monic factor $`P`$ of this row vanishes at $`x`$ modulo $`p`$ for all sufficiently large inputs. It is a nontorsion unit polynomial. Indeed each factor is monic up to sign and has unit constant coefficient. Its measure is at most $`M(F)\le\|F\|_2=\sqrt w`$ by Jensen's inequality. Two different such factors, even taken from two different rows of the stated width, would give a nonzero resultant divisible by $`p`$ with log modulus $`O(j^2+j\ln(2j))<\ln p`$. Use the coefficient bound $`\|P\|_1\le2^{\deg P}M(P)`$ in the resultant estimate. Any cyclotomic factor of degree below $`j`$ has root order at most $`2j^2<n`$, and a reduction root has order dividing that order. Here and below limits involving primes are as $`p\to\infty`$.

This constructs (1) from the single row and its multiplier using integer polynomials. Alternatively, on the earlier small-prefix domain the same inputs $`C_t`$ are obtained by divisor inversion from the finite digit-box counts through $`6d`$ in the original prime field. [Finite cyclic counts](reading-the-local-modular-forms-from-membership-in-prime-field-digit-boxes.md)

For a finite lower bound take the largest integer $`0\le k\le n`$ with $`d\ln(2n)+kH<\ln p`$, which exists eventually. Every two binary sums on the first $`k`$ positions are equal at $`x`$ exactly when they coincide at a root $`\alpha`$ of $`P`$. A nonzero norm of their difference would be divisible by $`p`$ and at most $`(2n)^d e^{kH}`$. Therefore

~~~math
 \frac{k}{n}I(H)\le g\le H+\frac{d\ln(8n)}{n},\qquad
 I(h)=v\,\mathrm{arctanh}(v)-h,\quad v=\sqrt{1-e^{-2h}} .
~~~

The first side uses the native largest-atom bound at width $`k`$. The second uses the native box count at width $`n`$ and reduction. In particular for a sequence with $`d\to\infty`$, $`H\le B`$ fixed and $`\liminf s(P)\ge h>0`$, one has $`\liminf g\ge\min(1,(\ln2)/B)I(h)>0`$. A fixed bound $`w\le w_0`$ permits $`B=\tfrac12\ln w_0`$. [Native binary fiber bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Native support upper bound](the-rate-of-the-ratio-of-two-consecutive-block-subset-counts.md#a-polynomial-error-at-a-fixed-algebraic-source)

Suppose now that $`g\to0`$. If

~~~math
            \limsup\frac{g\ln w}{\ln(1/g)}<\ln2 ,
~~~

then $`s(P)/g\to1`$ with this same single row. For reciprocal or antireciprocal trimmed rows the threshold doubles to $`2\ln2`$. The simultaneous full-width collision theorem below identifies $`P`$ with a factor of log measure at most $`g+o(g)`$. Its degree tends to infinity by bounded-degree finiteness. The upper bound for $`g`$ above gives $`H/g\to1`$ since $`d<j=o(\sqrt n)`$ and $`H\gg(\ln(3d))^{-3}`$. Apply (2). [Simultaneous collision theorem](a-common-factor-for-larger-families-of-ordinary-binary-collisions.md)

Finally the infimum of limiting lower slopes $`\liminf s(P)`$ over such single-row inputs with $`d\to\infty`$ (without any requirement on $`g`$) is the infimum of log Mahler measures of nontorsion units. This also holds on a prescribed set of primes of relative density one. Equation (2) gives the lower bound. For the reverse bound fix a unit of log measure $`H_0<1/4`$ and take prime radicals of increasing degree with the same measure. Each fixed radical admits a nonzero native binary collision, since $`(8j)^d e^{jH_0}<2^j`$ eventually at fixed $`d`$. At sufficiently large primes splitting completely in its splitting field a reduction has order at least $`n`$ because $`2^d e^{rH_0}<p`$ for $`r<n`$. Such primes have positive density. Choose these primes successively so the one fixed collision for each radical satisfies $`j^2=o(n)`$. Uniqueness of the reduction factor identifies it with the radical polynomial. Units below the stated ceiling suffice since the benchmark has log measure below $`1/4`$. [Prime radical irreducibility and fixed-source realization](a-weighted-sum-of-short-residual-orders-at-a-prime-multiplier.md#a-small-measure-family-using-many-orders-and-many-primes)

Thus an absolute positive lower bound on the middle slope, with the normalization in (2), suffices for a positive gap. The sharper threshold is $`\ln\tau`$, where $`\tau`$ is the degree-ten benchmark measure. An absolute lower bound above zero on the required family remains open. The modular coefficients of (1) live on one fixed curve throughout this reduction.
