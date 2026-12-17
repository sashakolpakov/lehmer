# The least level of the discriminant sum from doubling the score index

Let $`G_r=\min_P 2^{\deg P}\|P^{[r]}\|_1`$, where $`P`$ runs over the minimal polynomials of nontorsion algebraic units and $`P^{[r]}`$ raises each root to its $`r`$th power with multiplicity. Write $`c_m=(G_{64m^6}/1024)\bmod 2`$ with values in $`\{0,1\}`$. With $`\Delta(z)=q\prod_{j\ge1}(1-q^j)^{24}`$ and $`q=e^{2\pi i z}`$, form the characteristic-zero series

~~~math
 B(z)=\sum_{m\ge1}(c_m-c_{2m})\Delta(mz).
~~~

**Theorem.** The sum is always finite and defines a holomorphic cusp form of weight twelve with trivial character at some finite level. It is zero precisely when the degree-ten benchmark attains the least Mahler measure of a nontorsion unit. After a drop the least level $`L`$ on $`\Gamma_0(L)`$ is the least common multiple of **all** indices with $`c_m=1`$. If $`M`$ is the first missing index prime to $`31`$ and $`b=(17/6)^{1/6}`$, then

~~~math
 (1-o(1))M\ \le\ \ln L\ \le\ (b+o(1))M
 \qquad (M\to\infty).
~~~

## Recovering the level at the cusp zero

The arithmetic inputs are $`c_1=1`$, $`c_{31m}=0`$, and $`c_{km}\le c_m`$ for every positive $`k,m`$. At the benchmark all $`m`$ prime to $`31`$ are selected, so doubling preserves every bit and $`B=0`$. After a drop the selected set $`S=\{m:c_m=1\}`$ contains every index prime to $`31`$ below $`M`$ and none at or above $`bM`$. Thus the active set $`D=\{m:c_m-c_{2m}=1\}`$ is finite. Starting at any $`m\in S`$ and doubling until the last selected index gives an active multiple of $`m`$. Since $`1\in S`$, $`D`$ is nonempty, and $`\mathop{\mathrm{lcm}}D=\mathop{\mathrm{lcm}}S`$. In particular every $`m\in[bM/2,M)`$ prime to $`31`$ is active. [Score comparison and divisibility](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization) · [Finite transition interval](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

Each $`\Delta(mz)`$ is a cusp form on $`\Gamma_0(m)`$, so $`L=\mathop{\mathrm{lcm}}D`$ is a level. Its first Fourier term is $`q^m`$, so the sum is nonzero. Suppose $`N`$ is any level for the same weight-twelve form with trivial character. At the cusp zero the transform

~~~math
 z^{-12}B(-1/z)=\sum_{m\in D}m^{-12}\Delta(z/m)
~~~

has period $`N`$ because the conjugate of translation by $`N`$ under inversion belongs to $`\Gamma_0(N)`$. Let $`d=\max D`$. The unique smallest positive frequency on the right is $`1/d`$, with coefficient $`d^{-12}`$. Periodicity forces $`e^{2\pi i N/d}=1`$, hence $`d\mid N`$. Now $`d^{-12}\Delta(z/d)`$ is itself $`N`$-periodic. Subtract it and repeat with the remaining indices in decreasing order. Thus every $`m\in D`$ divides $`N`$, proving minimality. [Discriminant transformation law](https://people.mpim-bonn.mpg.de/zagier/files/tex/ECMHirzebruchLecture/ECMHirzebruchLectureCorrected.pdf#page=18)

When $`B`$ is nonzero, every summand is an oldform obtained from the same level-one newform $`\Delta`$. This gives $`T_\ell B=\tau(\ell)B`$ for every prime $`\ell\nmid L`$, where $`\tau(\ell)=[q^\ell]\Delta`$. The conductor of the underlying newform is already one. For example $`\Delta(mz)`$ has this same underlying newform and least level $`m`$ by the cusp calculation above.

The possible obstruction at the prime two has a sign. On Fourier series let $`U_2`$ take coefficient $`a_{2n}`$ to index $`n`$, and let $`V_2 f(z)=f(2z)`$. Using $`\tau(2)=-24`$ and the good-prime formula for $`\Delta`$ gives the identity

~~~math
 (U_2+2^{11}V_2+24)B(z)=
 \sum_{m\in D,\,2\mid m}
 \left(\Delta(mz/2)+24\Delta(mz)+2^{11}\Delta(2mz)\right).
~~~

Here $`D`$ is empty in the no-drop case. For odd $`m`$ the operators on the left commute with dilation by $`m`$ and kill $`\Delta(mz)`$ in this combination. For even $`m`$ one has $`U_2\Delta(mz)=\Delta(mz/2)`$. At any single $`z=iy`$, $`y>0`$, every term on the right is strictly positive by the discriminant product. Thus vanishing at that point is equivalent to $`B`$ admitting odd level. If $`c_2=1`$ as well, it rules out a drop. The odd-level identity for the actual score combination still needs an independent proof. [Hecke action on Fourier series](https://wstein.org/msri06/stein/Diamond-Im-Modular_forms_and_modular_curves.pdf)

## Reading the level from prime-power indices

After a drop, divisibility of the selected set gives the exact formula

~~~math
 \ln L=\sum_{p\ {\rm prime}}\sum_{j\ge1} c_{p^j}\ln p.
~~~

Indeed $`p^j\mid L`$ precisely when $`p^j`$ divides a selected index, equivalently when $`p^j`$ is itself selected. Put $`\Psi_{31}(t)=\sum_{p^j\le t,\,p\ne31}\ln p`$, with the sum over primes $`p`$ and integers $`j\ge1`$. For every possible $`M\ge2`$ the finite bounds are

~~~math
 \Psi_{31}(M-1)\ \le\ \ln L\ \le\ \Psi_{31}(\lceil bM\rceil-1).
~~~

For $`t\ge1`$, $`\Psi_{31}(t)=\psi(t)-\lfloor\ln t/\ln31\rfloor\ln31`$. The prime number theorem $`\psi(t)\sim t`$ gives the stated asymptotic bounds. [Prime number theorem in Chebyshev form](https://www.math.lmu.de/~forster/v/ann/annth_11.pdf#page=6)

## What a level bound would decide

Suppose an independent proof placed $`B`$ on $`\Gamma_0(N)`$ with trivial character for a specified integer $`N`$. Let $`q_0`$ be the smallest positive integer prime to $`31`$ that does not divide $`N`$. Then **one score bit decides the alternative**. At the benchmark $`c_{q_0}=1`$. After a drop every selected index divides $`L\mid N`$, so $`c_{q_0}=0`$. The tested index is a prime power because an integer with two distinct prime factors is the least common multiple of its proper divisors.

In particular a proof of level $`31^a`$ for any $`a\ge0`$ would leave just two possible forms, $`0`$ and $`\Delta(z)`$. In the drop case $`L`$ is coprime to $`31`$, so $`L\mid31^a`$ forces $`L=1`$. Then the only selected index is $`1`$ and $`B=\Delta`$. The deciding bit in this case is $`c_2=(G_{4096}/1024)\bmod2`$. More generally a proof that $`B`$ has any odd level would make the same single bit decisive, since $`2`$ is the smallest eligible nondivisor of an odd level.

If only an absolute numerical upper bound $`L\le K`$ in the drop case were available, let $`X`$ be the least positive integer with $`\Psi_{31}(X)>\ln K`$, where $`K\ge1`$. The finite lower bound forces $`M\le X`$. It suffices to check **one prime power per prime** $`p\le X`$ other than $`31`$, namely its largest power at most $`X`$. If all these bits are one, their least common multiple $`\exp(\Psi_{31}(X))>K`$ rules out a drop. Any zero bit among them rules out the benchmark.

Each prescribed bit is a finite calculation. At width $`r`$ the benchmark gives an explicit integer score $`T_r`$. A candidate with score at most $`T_r`$ has $`2^d M(P)^r\le T_r`$, hence bounded degree $`d`$ and bounded coefficients by $`|[X^i]P|\le\binom{d}{i}M(P)`$. The existence of a finite level for $`B`$ supplies neither a specified $`N`$ nor a uniform numerical cutoff. The finite inequalities apply also to small $`M`$, where a nonzero form can have level one under the stated arithmetic inputs.
