# Hankel determinants of the score parities at a first drop

Let $`G_u`$ minimize $`2^{\deg P}L(P^{[u]})`$ over monic irreducible integer polynomials of nontorsion algebraic units. Here $`P^{[u]}`$ has the $`u`$th powers of the roots with multiplicity, and $`L`$ sums the absolute coefficients. A first drop is a dyadic width $`u\ge64`$ at which the score of the degree-ten Lehmer polynomial strictly exceeds $`G_u`$. Define coefficients in $`\mathbb F_2`$ by

~~~math
c_m=(G_{64m^6}/1024)\bmod 2,\qquad
f_n=\begin{cases}\sum_{d\mid n} c_d&n\text{ odd},\\0&n\text{ even},\end{cases}
\qquad a_j=f_{8j+1}\quad(j\ge0).
~~~

Set $`T_k=k(k+1)/2`$. The following determinant distinguishes the two alternatives.

~~~math
D_k=\det\left(a_{T_k-k+1+i+j}\right)_{0\le i,j<k}
\quad\text{over }\mathbb F_2,\qquad k\ge1.
~~~

* With no drop, $`D_k=1`$ for every $`k`$.
* With a drop, let $`M`$ be the least index prime to $`31`$ with $`c_M=0`$. There is an explicit integer $`R`$ of order $`M^2`$, given below, such that $`D_k=0`$ for every $`k>R`$.

Thus a single vanishing determinant certifies a drop. Proving nonvanishing at arbitrarily large powers of two would rule out every drop. The nonvanishing for the unrestricted minima remains open.

The score comparison supplies the arithmetic input. With no drop, $`c_m=\mathbf1_{31\nmid m}`$ for every $`m`$. With a drop, the same identity holds for $`m<M`$, every multiple of $`31`$ has bit zero, and $`c_m=0`$ for $`m\ge bM`$, where $`b=(17/6)^{1/6}`$. [First parity failure and persistence](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

## The roots of the reduced denominators

Suppose there is a drop. Set $`S=\{d\text{ odd}:c_d=1\}`$, which is finite and contains $`1`$. Let

~~~math
\mathcal R=\{r\ge1:\#\{d\in S:r\mid d\}\ \text{is odd}\},
\qquad R=\sum_{r\in\mathcal R}\varphi(r).
~~~

The two series $`F(q)=\sum_{n\ge1} f_nq^n`$ and $`A(q)=\sum_{j\ge0} a_jq^j`$ are proper rational functions. For $`d\in S`$, let $`0\le u_d<d`$ satisfy $`8u_d+1\equiv0\pmod d`$, with $`u_1=0`$. Then

~~~math
F(q)=\sum_{d\in S}\frac{q^d}{1-q^{2d}},\qquad
A(q)=\sum_{d\in S}\frac{q^{u_d}}{1-q^d}.
~~~

Write $`\bar\Phi_r`$ for the reduction modulo two of the $`r`$th cyclotomic polynomial. The reduced denominators, normalized to have constant term one, are

~~~math
Q_A(q)=\prod_{r\in\mathcal R}\bar\Phi_r(q),\qquad Q_F(q)=Q_A(q)^2.
~~~

Indeed, fix a primitive root $`\zeta`$ of odd order $`r`$ in $`\overline{\mathbb F}_2`$ and write $`q=\zeta(1+t)`$. A summand is regular unless $`r\mid d`$. In that case $`q^d=1+t+O(t^2)`$ and $`1-q^{2d}=t^2+O(t^4)`$ because $`d`$ is odd. The principal part in $`F`$ is $`t^{-2}+t^{-1}`$ for each such $`d`$. In $`A`$ it is $`\zeta^{u_d}t^{-1}`$, independent of the multiple $`d`$ since $`8u_d\equiv-1\pmod r`$. Thus a pole survives exactly for $`r\in\mathcal R`$. All candidate denominators split at roots of odd order, and $`q^r-1`$ has simple roots for odd $`r`$. This proves the formulas, including all cancellations.

The sequence $`(a_j)`$ has minimum linear recurrence order $`R`$, and $`(f_n)_{n\ge0}`$ with $`f_0=0`$ has order $`2R`$. For any proper reduced fraction $`U/Q`$ with $`Q(0)=1`$, multiplication of series by $`Q`$ gives a recurrence of order $`\deg Q`$ starting at that index. Any other recurrence polynomial, including one holding only eventually, multiplies the series to a polynomial and must be divisible by $`Q`$. In particular all Hankel matrices for $`(a_j)`$ have rank at most $`R`$, giving $`D_k=0`$ for $`k>R`$.

The least periods are $`\operatorname{lcm}(S)`$ for $`(a_j)`$ and twice this integer for $`(f_n)`$. For a proper rational series a positive $`h`$ is a period exactly when the reduced denominator divides $`1-q^h`$. Each divisor-maximal element of $`S`$ lies in $`\mathcal R`$, and every element of $`\mathcal R`$ divides an element of $`S`$. This gives the required odd part of the period. The double poles for $`F`$ require one additional factor of two.

## The size of the recurrence

Every odd $`r`$ prime to $`31`$ with $`bM/3<r<M`$ belongs to $`S`$. Its next possible odd multiple is at least $`bM`$, so $`r\in\mathcal R`$. Conversely every member of $`\mathcal R`$ is prime to $`62`$ and smaller than $`bM`$. Consequently, with $`C=31/(16\pi^2)`$,

~~~math
C(1-b^2/9)M^2-O(M\log(2M))\ \le\ R\ \le\ Cb^2M^2+O(M\log(2M)).
~~~

For the constant, sum $`\varphi(r)=\sum_{sk=r}\mu(s)k`$ over $`r\le x`$ coprime to $`62`$. The inner sum over $`k\le x/s`$ coprime to $`62`$ is $`\varphi(62)(x/s)^2/124+O(x/s)`$ by inclusion and exclusion. Summing against $`\mu(s)`$ over $`s`$ prime to $`62`$ yields $`Cx^2+O(x\log(2x))`$, since $`C=(3/\pi^2)(2/3)(31/32)`$.

## A triangular gap and a matrix at each dyadic scale

With no drop, an odd $`n=31^h v`$ with $`31\nmid v`$ has $`f_n=1`$ precisely when $`v`$ is a square, by pairing divisors of $`v`$. Hence the support consists of the odd squares and $`31`$ times the odd squares. In the progression $`8j+1`$ only the first family occurs. Since $`(2m+1)^2=8T_m+1`$, we have $`a_j=1`$ precisely at triangular numbers. The gap $`T_k-T_{k-1}=k`$ makes every entry strictly before the anti-diagonal in $`D_k`$ zero and every anti-diagonal entry one. This proves the nonvanishing assertion. [The modular form for the no-drop coefficients](which-of-two-parity-series-is-an-integral-weight-modular-form.md#the-two-lifts-and-why-they-exclude-one-another)

There is also an exact rank formula that recovers $`R`$ from large dyadic blocks. For a power of two $`N\ge8`$ set

~~~math
H_N=\left(f_{Nu+8v+1}\right)_{0\le u<N,\ 0\le v<N/8}.
~~~

With no drop, $`H_N`$ has rank $`N/8`$ for every $`N`$. For each $`r=8v+1<N`$, choose an odd square root $`s`$ of $`r`$ modulo $`N`$ in $`(3N/4,N)`$. Starting with the root one modulo eight, a root modulo $`2^j`$ can be lifted to a root modulo $`2^{j+1}`$ by adding $`2^{j-1}`$ if needed, for $`j\ge3`$. The four residues $`\pm s`$ and $`N/2\pm s`$ occupy the four open quarters modulo $`N`$. In row $`u=\lfloor s^2/N\rfloor`$, the interval $`[Nu,Nu+N)`$ contains the square $`s^2`$. The distances to the adjacent odd squares exceed $`N`$, since $`4s-4>N`$. All columns are congruent to one modulo eight. This row therefore has a single one, in column $`v`$. These rows give an identity submatrix.

With a drop, $`H_N`$ has rank exactly $`R`$ at every $`N\ge8R`$. The simple poles of $`A`$ give $`a_j=\sum_{i=1}^R h_i\lambda_i^j`$ by partial fractions, with $`h_i\ne0`$ and distinct nonzero $`\lambda_i`$ over $`\overline{\mathbb F}_2`$. Thus $`H_N(u,v)=a_{(N/8)u+v}`$ factors as a Vandermonde matrix in the $`\lambda_i^{N/8}`$, the invertible diagonal matrix of the $`h_i`$, and a transposed Vandermonde matrix in the $`\lambda_i`$. Taking the $`N/8`$th power preserves distinctness by Frobenius. Both Vandermonde matrices have rank $`R`$ in the stated range, and field extension preserves the rank of $`H_N`$.

In particular the case with no drop gives $`N/8`$ linearly independent binary subsequences $`(f_{Nu+8v+1})_{u\ge0}`$ at each depth $`\log_2 N`$. The binary kernel, consisting of all subsequences $`(f_{2^e u+r})_{u\ge0}`$ for $`0\le r<2^e`$, is therefore infinite. Christol's theorem implies that $`F`$ is then transcendental over $`\mathbb F_2(q)`$, even though it has a modular lift of weight twelve. After a drop its reduced denominator above describes it exactly. [Adamczewski and Yassawi, *A note on Christol's theorem*](https://arxiv.org/abs/1906.08703)
