# Ordinary subset growth from primes shared by cyclotomic resultants

Let $`P`$ be the minimal polynomial of a nontorsion algebraic unit. Write $`d=\deg P`$, $`H=\ln M(P)`$ and $`C_q=|\mathrm{Res}(P,\Phi_q)|`$, where $`\Phi_q`$ is the cyclotomic polynomial. For $`d\ge3`$ put $`T=d\ln d`$ and take the prime indices $`q\in[T,3T]`$. At each auxiliary prime $`\ell`$ count the indices $`q\ne\ell`$ for which $`\ell\mid C_q`$. Denote that count by $`r_\ell`$ and set

~~~math
                   S_d=\sum_\ell (r_\ell/d)^3 .
~~~

Along every sequence with $`d\to\infty`$ one has $`\liminf H\ge(2/9)\liminf S_d`$. The cubic contributions add across auxiliary primes. Conversely, on a sequence with $`H\to0`$ and $`d\to\infty`$, at least $`(1/\sqrt2-o(1))/\sqrt H`$ distinct auxiliary primes occur among prime indices with $`\tfrac12(q-1)H\lt\ln C_q\lt\tfrac32(q-1)H`$. Both statements follow from a finite inequality.

## The finite incidence bound

Take any real $`T>1`$ and any nonempty finite set $`Q`$ of primes $`q\ge T`$. Define $`r_\ell`$ using just $`Q`$. Over the same incidences put $`F_\ell=\sum_q\mathop{\rm ord}_q(\ell)`$. Omit terms with $`r_\ell=0`$. Then $`F_\ell\le d`$ and

~~~math
 \frac{8\ln T}{9d}\sum_\ell r_\ell^3
 \ \le\ \frac{8\ln T}{9}\sum_\ell\frac{r_\ell^3}{F_\ell}
 \ \le\ \sum_{q\in Q}\ln C_q
 \ \le\ H\sum_{q\in Q}q+|Q|d\ln2.                                    \tag{1}
~~~

Fix an auxiliary prime $`\ell`$. For each incidence the reductions of $`P`$ and $`\Phi_q`$ have a common root. Since $`q\ne\ell`$, that root has exact order $`q`$, and its Frobenius orbit has size $`f_q=\mathop{\rm ord}_q(\ell)`$. The orbits for distinct $`q`$ are disjoint subsets of the roots of $`P\bmod\ell`$. This proves $`F_\ell\le d`$, including when the latter polynomial has repeated roots.

Write $`n_j=\#\{q:f_q=j\}`$. The product of those distinct primes divides $`\ell^j-1`$, so $`n_j\ln T\le j\ln\ell`$. For any real $`u\ge1`$ it follows that

~~~math
 r_\ell-F_\ell/u
 \le \sum_{j\le u}(1-j/u)n_j
 \le \frac{\ln\ell}{\ln T}\sum_{1\le j\le u}j(1-j/u)
 \le \frac{\ln\ell}{\ln T}\frac{u^2}{6}.
~~~

For the last inequality put $`m=\lfloor u\rfloor`$ and $`a=u-m`$. Six times $`u`$ times the difference between $`u^2/6`$ and the finite sum is $`m(3a^2-3a+1)+a^3\ge0`$. Taking $`u=3F_\ell/(2r_\ell)`$ now yields $`F_\ell^2\ln\ell\ge(8/9)r_\ell^3\ln T`$.

There is a second use of the orbit degree. The integer $`C_q`$ is the absolute ideal norm of $`(P(\zeta_q))`$ in $`\mathbb Q(\zeta_q)`$ for any primitive $`q`$th root $`\zeta_q`$. Every prime over $`\ell\ne q`$ has residue degree $`f_q`$. Hence a positive $`v_\ell(C_q)`$ is at least $`f_q`$. Summing first over $`q`$ gives $`\sum_q\ln C_q\ge\sum_\ell F_\ell\ln\ell`$. This proves the middle inequality. Finally $`C_q=|\mathrm{Res}(P,X^q-1)|/|P(1)|`$ for prime $`q`$. The denominator is a positive integer in absolute value. Each conjugate $`\alpha`$ contributes at most $`2\max(1,|\alpha|)^q`$ to the numerator. Multiplication gives the last inequality in (1).

## Congruence restrictions at small measure

Return to $`T=d\ln d`$ and all prime $`q\in[T,3T]`$. The prime number theorem and partial summation give $`|Q|\sim 2d`$ and $`\sum_Q q\sim4dT`$. With these explicit finite sums, (1) gives

~~~math
 H\ \ge\ \frac{8d^2\ln T}{9\sum_Q q}\,S_d
                -\frac{|Q|d\ln2}{\sum_Q q}.                            \tag{2}
~~~

The coefficient tends to $`2/9`$ and the subtracted term is asymptotic to $`(\ln2)/(2\ln d)`$. This proves the stated lower bound. A single auxiliary prime occurring at $`\delta d`$ indices already gives $`\liminf H\ge2\delta^3/9`$ if the condition persists.

For the finer dispersal estimate suppose $`H\to0`$ and $`d\to\infty`$. Keep only indices with $`\tfrac12(q-1)H\lt\ln C_q\lt\tfrac32(q-1)H`$. The uniform exception bound discards at most $`d/2+o(d)`$ indices. Also remove each $`q\mid P(1)`$. This costs at most $`(H+d\ln2)/\ln T=o(d)`$ indices, by evaluating $`P`$ at one. Denote the remaining set by $`G`$. Then $`|G|\ge(3/2-o(1))d`$. Each $`C_q`$ on $`G`$ is greater than one and coprime to $`q`$, since $`\Phi_q(X)\equiv(X-1)^{q-1}\pmod q`$. Hence each such index has at least one incidence. [Uniform counts of exceptional orders](../../research/lehmer-mahler-measure/only-unit-circle-conjugates-contribute-a-linear-exceptional-order-count.md)

Count incidences only on $`G`$ and write them $`r_{\ell,G}`$. Equation (1) and the upper bound defining $`G`$ give

~~~math
 \sum_\ell(r_{\ell,G}/d)^3
 \le \frac{9}{8d^2\ln T}\sum_{q\in G}\ln C_q
 \le (27/4+o(1))H .                                                     \tag{3}
~~~

Any set of $`A`$ auxiliary primes meets at most $`d A^{2/3}((27/4+o(1))H)^{1/3}`$ indices of $`G`$, by Hölder's inequality. Covering $`G`$ therefore takes at least $`(1/\sqrt2-o(1))/\sqrt H`$ distinct primes. Erasing any $`o(H^{-1/2})`$ auxiliary primes leaves every factor of $`C_q`$ intact at all but $`o(d)`$ indices of $`G`$.

## A criterion at the original prime-field multiplier

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_b(x)`$ for the number of distinct subset sums of $`1,x,\ldots,x^{b-1}`$ and $`g=\ln Y_n(x)/n`$. Suppose $`j\to\infty`$, $`j^2=o(n)`$, and $`Y_j(x)\le e^{j/4}`$. The degree and digit-box theorem identifies a unique nontorsion unit polynomial $`P`$ as the monic irreducible factor of a short collision at this width that vanishes at $`x`$ modulo $`p`$. Its full-word bound gives $`g\ge I(H)`$, where

~~~math
       I(h)=s\,\mathop{\rm arctanh}(s)-h,\qquad s=\sqrt{1-e^{-2h}}.
~~~

Compute $`C_q`$ from $`P`$. Alternatively, if $`3d\ln d\le\lfloor\ln p/(32j)\rfloor`$, all these integers can be read from the digit boxes themselves. Each is the ratio of the cyclic resultants at $`q`$ and one. Combining (2) with the increasing continuous function $`I`$ shows that for $`d\to\infty`$,

~~~math
            \liminf S_d\ge\delta>0
       \quad\Longrightarrow\quad
            \liminf\frac{\ln Y_n(x)}{n}\ge I(2\delta/9)>0 .             \tag{4}
~~~

One may use any verified subset of the incidences for this lower bound. It is enough to test for a common factor of $`P`$ and $`\Phi_q`$ modulo each chosen $`\ell\ne q`$. The prime orders here reach $`3d\ln d`$. The earlier middle-slope recovery used orders through $`6d`$. [Finite cyclic data and full-word transfer](reading-the-local-modular-forms-from-membership-in-prime-field-digit-boxes.md) · [Middle Newton slope](the-middle-newton-slope-on-a-fixed-modular-curve-for-binary-collisions.md)

There is a limit to the coverage of (4). Fix the minimal polynomial $`B`$ of a nontorsion unit of degree $`e`$ and log measure $`H_B`$. Take prime radicals $`P=B(X^k)`$ with $`k`$ prime and $`d=ek\to\infty`$. These are irreducible for all sufficiently large $`k`$. For every prime $`q\in[T,3T]`$ one has $`q\ne k`$ eventually, and taking the $`k`$th power permutes the primitive $`q`$th roots. Thus $`C_q(P)=C_q(B)`$ and the counts $`r_\ell`$ are identical. Apply (1) to $`B`$ with the same prime window and degree $`e`$ to obtain

~~~math
 S_d(P)\le
 \frac{9e}{8d^3\ln T}\left(H_B\sum_Q q+|Q|e\ln2\right)=O_B(1/d).
~~~

The measure stays equal to $`H_B`$. This includes radicals of the degree-ten benchmark that occur as marked polynomials on the stated finite-field inputs. An absolute lower bound on the raw cubic incidence sum therefore fails on this family. A general positive gap would require information covering inputs with dispersed auxiliary primes. [Irreducibility and realization of the degree-ten radical family](a-weighted-sum-of-short-residual-orders-at-a-prime-multiplier.md#a-small-measure-family-using-many-orders-and-many-primes)
