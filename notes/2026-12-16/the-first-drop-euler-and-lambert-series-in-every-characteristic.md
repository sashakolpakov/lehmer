# The first-drop Euler and Lambert series in every characteristic

Let $G_j$ minimize $2^{\deg P}\|P^{[j]}\|_1$ over minimal polynomials of nontorsion algebraic units, where $P^{[j]}$ raises the roots to the $j$th power with multiplicity. Put $c_m=(G_{64m^6}/1024)\bmod 2$, represented by zero or one, and $S=\{m\ge1:c_m=1\}$. Use the two integral power series

~~~math
      A(q)=\prod_{m\in S}(1-q^m)^4,\qquad
      L(q)=\sum_{m\in S}\frac{m q^m}{1-q^m}.
~~~

For **each prime** $\ell$, including $2$ and $31$, their reductions satisfy the same dichotomy. At the benchmark both are transcendental over $\mathbb F_\ell(q)$. After a first drop $A$ is a polynomial and $L$ is rational. Thus fixing any single prime, the unrestricted benchmark is equivalent to either series having an infinite Cartier orbit, the set of subsequences obtained by repeatedly selecting one coefficient class modulo $\ell$. The arithmetic input is that $S$ equals all positive nonmultiples of 31 at the benchmark and is finite after a drop. [First parity failure and persistence](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval) · [Christol's theorem and section operators](https://arxiv.org/abs/1906.08703)

At the prime $31$ there is also an explicit **first-order differential equation** that detects the first missing selector bit at its own coefficient or the next one. This statement only uses $1\in S\subseteq\{m\ge1:31\nmid m\}$. It applies even when the set of subsequent selected indices is infinite.

## A first-order equation and the first coefficient where it fails

Work over $\mathbb F_{31}$. Write $D_q=q\,d/dq$, $Y=1-24L$ and $X=Y^2-12D_qY$. Put

~~~math
 \begin{aligned}
 R(X,Y)={}&X^{40}-5X^{32}Y+14X^{25}-7X^{24}Y^2-6X^{17}Y\\
           &-7X^{16}Y^3+12X^{10}-8X^9Y^2+9X^8Y^4-3Y^5 .
 \end{aligned}
~~~

At the benchmark $R(X,Y)=0$. For a proper subset $S$ let $M$ be the first omitted nonmultiple of $31$ and $e=\mathbf1_{M+1\notin S}$. Then the order at $q=0$ and the leading coefficient of the defect are

~~~math
 \begin{array}{c|c|c}
   &\operatorname{ord}_q R(X,Y)&[q^{\operatorname{ord}_q R}]R(X,Y)\ \bmod31\\\hline
 M\not\equiv1\pmod{31}&M&288M(M-1)\\
 M\equiv1\pmod{31}&M+1&8+18e .
 \end{array}
~~~

Thus vanishing through $q^K$ forces the correct selector at every index through $K-1$. The benchmark transcendence proved below rules out an algebraic equation of order zero even with coefficients in $\mathbb F_{31}(q)$.

Indeed let $Y_0$ denote the benchmark series. Then $Y_0=E_2\bmod31$, since the terms removed from the full divisor sum have weight divisible by $31$. The Ramanujan identities give $X_0=E_4$ and, writing $Z=E_6$,

~~~math
       3D_q X_0=Y_0X_0-Z,\qquad 2D_qZ=Y_0 Z-X_0^2.
~~~

At weight thirty set $H(X,Z)=29X^6Z+30X^3Z^3+4Z^5$. The respective first three coefficient lists of these three monomials at $(E_4,E_6)$ are $(1,6,28)$, $(1,14,14)$, $(1,22,2)$ modulo $31$. Their indicated combination agrees with $E_{30}\equiv1$ through $q^2$, hence everywhere by the level-one Sturm bound $\lfloor30/12\rfloor=2$. Differentiating $H=1$ by the two identities and using its weighted degree thirty gives $30Y_0=4ZH_X+6X_0^2H_Z$. Eliminating $Z$ gives $R$. For example the following exact operations reproduce the elimination in Singular. [Sturm's theorem](https://www.wstein.org/msri06/refs/stein-book-on-modular-forms.pdf#page=182) · [Ramanujan's differential identities](https://archive.mpim-bonn.mpg.de/id/eprint/4145/1/preprint_2018_11.pdf#page=6)

~~~text
ring r=31,(x,y,z),lp;
poly h=29*x^6*z+30*x^3*z^3+4*z^5;
poly k=4*z*diff(h,x)+6*x^2*diff(h,z);
poly a=resultant(h-1,30*y-k,z);
1/leadcoef(a)*a;
~~~

For any two series with constant term one first differing by $bq^v$, their $X$ series differ by $(2-12v)bq^v$ at that order. Since $(R_X,R_Y)(1,1)=(-1,21)$, the change in $R$ at that order is $12(v-1)b$. At $v=M$ the change from $Y_0$ equals $24M q^M$ to leading order. This proves the first line.

In the second line $M\ge32$. Put $q'=q(1-q^{M-1})$. Since $31\mid M-1$, $D_q q'=q'$ in the residue field. Thus $Y_0(q')$ also solves the same autonomous equation. Its change from $Y_0(q)$ through degree $M+1$ equals $-q^{M-1}D_qY_0(q)$ at those coefficients, since the quadratic substitution error starts later. The changes at degrees $M$ and $M+1$ are $24$ and $144$ respectively, using $Y_0=1-24q-72q^2+O(q^3)$. The actual change at $M$ also equals $24$; at $M+1$ it is $48e$, since this index is below $2M$ and no proper divisor there has been omitted. Applying the variation formula to $Y$ and $Y_0(q')$ at $v=M+1$ gives $12(48e-144)=8+18e\bmod31$, nonzero for both allowable bits. This proves the second line.

## A degree bound for Frobenius certificates

For $s\ge1$ let $h_s$ be the least $\max_i\deg a_i$ over polynomial coefficients $a_i\in\mathbb F_\ell[q]$ satisfying

~~~math
         \sum_{i=0}^s a_i(q) A(q^{\ell^i})=0,\qquad a_0a_s\ne0 .
~~~

At the benchmark $h_s=\infty$. After a first drop,

~~~math
             h_s=(\ell-1)\ell^{s-1}D,\qquad D=4\sum_{m\in S}m .       \tag{1}
~~~

If a certificate of degree at most $h$ is proved, the first missing positive nonmultiple $M$ of 31 obeys

~~~math
   4\!\sum_{1\le m<M,\ 31\nmid m}\!m
       \le \frac{h}{(\ell-1)\ell^{s-1}} .                            \tag{2}
~~~

This bounds the search for $M$ by a finite sum. The other direction requires an independent proof of transcendence, or exclusion of all certificate degrees at one fixed $s$, for the unrestricted arithmetic series. Ordinary linear differential equations over $\mathbb F_\ell(q)$ alone give no such test, since the $\ell$th ordinary derivative of every formal Laurent series vanishes.

## The modular functions after reduction

Write $E(q)=\prod_{m\ge1}(1-q^m)$ and $\Delta(q)=qE(q)^{24}$. For every $\ell$, $E$ is transcendental over $\mathbb F_\ell(q)$. Indeed Euler's pentagonal identity has coefficients $\pm1$ on the integers $n=k(3k-1)/2$ with $k\in\mathbb Z$, and zero elsewhere. If $E$ were algebraic, Christol's theorem would make the base-$\ell$ expansions of this support a regular language. Keep just the $n$ with $\ell\nmid24n+1$, an intersection with a regular congruence condition. Infinitely many survive by taking $k$ divisible by $\ell$. Pump a repeated state after the leading nonzero digit of a sufficiently long accepted word. Repeating the nonempty intervening block of length $t$ gives accepted integers $n_j=B+C\ell^{tj}$, with $B,C$ rational and $C>0$. Their positive square roots $v_j=\sqrt{24n_j+1}$ are integers prime to $\ell$. But

~~~math
   (v_{j+2}-\ell^t v_j)(v_{j+2}+\ell^t v_j)
                   =(1-\ell^{2t})(24B+1).
~~~

The first factor is a nonzero integer by reduction modulo $\ell$, and the second tends to infinity. This contradicts the constant right side. Hence $\Delta$ is transcendental as well, since algebraicity of $qE^{24}$ would imply algebraicity of $E$ in every characteristic. [Euler's pentagonal identity](https://dlmf.nist.gov/27.14) · [Automatic sequences and partition functions](https://doi.org/10.1016/j.aam.2025.102869)

Use a level-one modular form $H$ of positive weight $w$ with $\ell$-integral coefficients and $H\equiv1\pmod\ell$. For $\ell\ge5$ take $H=E_{\ell-1}$ by the von Staudt–Clausen congruence. For $\ell=2,3$ use $E_4=1+240\sum_{n\ge1}\sigma_3(n)q^n$. The weight-zero function $\Delta^w/H^{12}$ is algebraically dependent with $j$ in characteristic zero. Both have rational Fourier expansions. A relation with complex coefficients gives a relation with rational coefficients on the same finite monomial list, by linear algebra on its rational Fourier coefficient rows. Clear denominators and remove the common integer content. The resulting primitive polynomial is nonzero modulo every prime. Here the two series reduce to $\Delta^w$ and $j=q^{-1}+O(1)$, each nonconstant. Consequently the relation makes each algebraic over the field generated by the other: no nonzero univariate polynomial over a finite field can kill a nonconstant Laurent series. It follows that $j$ is transcendental over $\mathbb F_\ell(q)$. The same reasoning applies to $j$ and any meromorphic congruence modular function with rational, $\ell$-integral Fourier expansion and nonconstant reduction, since both belong to the function field of a common modular curve. This argument also allows primes dividing the level. [Congruence for the weight $\ell-1$ Eisenstein series](https://warwick.ac.uk/fac/sci/maths/people/staff/phlee/tcc/lecture1.pdf#page=13)

## The Euler and Lambert series at any level

For any integer $N\ge2$ and positive integer $b$, put $A_{N,b}=\prod_{N\nmid m}(1-q^m)^b$, with the product over positive indices. Then

~~~math
       A_{N,b}^{24}
           =q^{b(N-1)}\left(\frac{\Delta(q)}{\Delta(q^N)}\right)^b.
~~~

The ratio is a modular function on $\Gamma_0(N)$, and its leading term $q^{1-N}$ survives at every prime. Hence $A_{N,b}$ is transcendental modulo every prime, including divisors of $24bN$. This proves the benchmark assertion for $A=A_{31,4}$ as well as for the level-three ordinary threshold product with $b=12$. [Level-three score dichotomy](a-cubic-modular-equation-at-any-fixed-growth-threshold.md)

For the Lambert series write $L_N=\sum_{m\ge1,\,N\nmid m} m q^m/(1-q^m)$. In characteristic zero the weight-two Eisenstein series $(NE_2(q^N)-E_2(q))/24$ on $\Gamma_0(N)$ has positive-index part $L_N$. Subtract its value at $q^2$ to cancel the constant. The resulting form $B_N=L_N(q)-L_N(q^2)$ has weight two at level $2N$ and **integral** Fourier expansion starting with $q$. Its weight-zero quotient $B_N^w/H^2$ therefore reduces to the nonconstant $B_N^w$ even at $2$ and $3$. The preceding argument with $j$ proves $B_N$ transcendental. If $L_N$ were algebraic then $L_N(q^2)$ and their difference would be algebraic, a contradiction. Subtracting before reduction handles the primes in the denominator $24$ and those dividing $N$. [Level-31 weight-two series and its coefficients](the-least-toeplitz-eigenvalue-of-the-first-drop-lambert-series.md) · [Eisenstein series of weight two](https://wstein.org/books/modform/modform/eisenstein.html)

At $N=31$, characteristic two also admits a direct check. At an odd index $n=31^a u$, $31\nmid u$, the coefficient of $L_{31}$ is the divisor count of $u$ modulo two, so it is one precisely when $u$ is a square. At $n\equiv1\pmod8$ this forces $a$ even, since $31\equiv7\pmod8$. Thus the subsequence at $8j+1$ is supported exactly on the triangular numbers $j$. It cannot be automatic by the same pumping argument with the odd squares $8j+1$. This extraction avoids differentiating the product, whose exponent four vanishes in characteristic two. [Binary Hankel matrices for this triangular subsequence](../2026-12-15/hankel-determinants-of-the-modular-parity-series-at-the-first-drop.md)

## Exact degree of a certificate

In characteristic $\ell$ one has $A(q^{\ell^i})=A(q)^{\ell^i}$. At the benchmark a relation would thus be a nonzero algebraic equation for a transcendental series. After a drop the leading coefficient of the finite product $A$ is one and its degree is $D$ over every residue field. Set $k=(\ell-1)\ell^{s-1}$. In a relation of coefficient degree at most $h$, the final term has degree at least $\ell^sD$, and every earlier term has degree at most $h+\ell^{s-1}D$. Hence $h\ge kD$. Equality at $s=1$ is given by $A^\ell-A^{\ell-1}A=0$, treating the middle power as a polynomial coefficient. At $s\ge2$ add the two identities

~~~math
        A^{\ell^s}-A^k A^{\ell^{s-1}}=0,\qquad
        A^{\ell^{s-1}}-A^{\ell^{s-1}-1}A=0 .
~~~

The first and last coefficients are both nonzero and no coefficient has degree above $kD$. This proves (1) and (2). All the same identities apply to the ordinary level-three threshold selector at each fixed positive threshold: nonautomaticity of that particular product at a single prime would certify the threshold for every source. This nonautomaticity for an actual positive threshold remains open.

## A cubic differential equation for an ordinary positive threshold

Fix $0<\lambda\le\ln2$. Use the ordinary scores and put

~~~math
 S_\lambda=\{m\ge1:3\nmid m,\ G_m\ge e^{\lambda m}\},\qquad
 L_\lambda=\sum_{m\in S_\lambda}\frac{m q^m}{1-q^m}\pmod3 .
~~~

Then every source has $\ln M(P)\ge\lambda$ **if and only if**

~~~math
                  q\frac{dL_\lambda}{dq}=L_\lambda-L_\lambda^3.        \tag{3}
~~~

At the full selector the coefficients $a_n$ of $L_\lambda$ equal $\sigma_1(n)$ modulo three, since the weights of multiples of three vanish. We have $a_{3n}=a_n$. At $n\equiv2\pmod3$ the divisors $d,n/d$ have opposite nonzero residues, so $a_n=0$. Comparing coefficients in (3) now proves the identity. If a first omission occurs, $S_\lambda$ is finite and contains one. At a primitive root $\zeta$ of order $\max S_\lambda$ only the summand at this maximal index has a pole. It is simple since $3\nmid\max S_\lambda$. The cube has pole order three, whereas the derivative has pole order two. This proves failure of (3).

In fact at any prime $t\equiv2\pmod3$, the coefficient of $q^t$ in $D_q L_\lambda-L_\lambda+L_\lambda^3$ equals $1+2\mathbf1_{t\in S_\lambda}$ in $\mathbb F_3$. If $M$ is the first omitted nonmultiple of three, the defect therefore has a nonzero coefficient at a prime $t\le(2+o(1))M$ as $M\to\infty$. Indeed a source of degree $d$ with score below $e^{\lambda M}$ has $\ln M(P)<\lambda-d(\ln2)/M$ by the lower score bound. At any $k\ge2M$ its score is at most $4^dM(P)^k<e^{\lambda k}$. Hence all those indices are omitted. The first prime $t\equiv2\pmod3$ at or above $2M$ is $(2+o(1))M$ by the prime number theorem in this fixed progression. If any source has measure below the threshold, the same upper score bound makes an omission inevitable. Verifying (3) from the unrestricted score definition at any fixed $\lambda>0$ would give the positive gap. [Ordinary score bounds and the fixed threshold](a-cubic-modular-equation-at-any-fixed-growth-threshold.md) · [Prime number theorem for arithmetic progressions](https://kskedlaya.org/ant/chapter-11.html)
