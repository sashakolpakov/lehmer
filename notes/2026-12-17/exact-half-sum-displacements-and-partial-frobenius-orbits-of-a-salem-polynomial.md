# Exact half-sum displacements and partial Frobenius orbits of a Salem polynomial

At an odd prime $`p`$, put $`n=\lceil\log_2p\rceil`$, let $`x\in\mathbb F_p^\times`$, and write $`S_n(x)`$ for its ordinary binary subset sums on exponents $`0,\ldots,n-1`$. Call $`j-i`$ a half-sum displacement if $`0\le i<j<n`$ and $`(x^i\pm x^j)/2\in S_n(x)-S_n(x)`$ for either sign.

There is a fixed real algebraic unit of Mahler measure $`\lambda=1.1762808\ldots`$ for which, at every sufficiently large prime root of its minimal polynomial, the set of half-sum displacements is **exactly the positive multiples of 29791 below $`n`$**. The binary support at those roots has logarithm $`(\ln\lambda+o(1))n`$. More generally one can replace 29791 by any $`31^{k+1}`$, $`k\ge2`$. The construction also works with growing periods on one fixed positive-density set of primes. Thus all the displacement gcds can simultaneously miss the small-value, small-odd-part and $`2^a3^b`$ criteria, even when the displacements are numerous and the exponent is positive. [Half-sum criteria and their hypotheses](half-sums-of-two-powers-in-the-ordinary-difference-set.md)

There is a different positive test using the same polynomial. Let $`L`$ be the minimal polynomial of $`\lambda`$, given below, and choose a stride $`1\le m\le n`$. For each of any finite set of distinct auxiliary primes $`\ell`$, take a monic factor $`B_\ell\mid L\bmod\ell`$. A single irreducible factor detects one Frobenius orbit. Require $`B_\ell(T^m)`$ to divide the reduction of every signed difference of binary words that agree at $`x`$. Put $`W=\sum_\ell(\deg B_\ell)\ln\ell`$. At **every prime** this gives

~~~math
       \ln |S_n(x)|\ge mt\ln\lambda
       \qquad\left(1\le t\le\lfloor n/m\rfloor,\quad
                    10\ln t+(t-1)\ln\lambda\lt W\right).                  \tag{1}
~~~

In fact the logarithm of the number of distinct joint readings modulo the selected factors is asymptotic to $`\min(n\ln\lambda,mW)`$ whenever $`n/m,W\to\infty`$. Thus for $`mW\gg n`$ in that range the readings force positive exponential growth. There is no bound on the orders of the residual roots. [Related criteria using cyclotomic readings](ordinary-subset-growth-from-simultaneous-reductions-at-one-primitive-order.md)

## A count for partial factors at several primes

The same proof gives (1) with $`\lambda`$ replaced by any fixed real algebraic integer $`1<\beta<2`$ whose other conjugates lie in the closed unit disk, and $`10,L`$ replaced by its degree $`d`$ and monic minimal polynomial $`P`$. For one residue class of exponents modulo $`m`$ write $`C(U)`$ for a signed difference of two words of length $`t`$. If their readings agree in all $`\mathbb F_\ell[U]/B_\ell`$ then every $`B_\ell`$ divides $`C\bmod\ell`$. Multiplication by $`C(\beta)`$ on $`\mathbb Z[\beta]`$ has cokernel of dimension at least $`\deg B_\ell`$ after reduction modulo $`\ell`$, by projection onto that quotient. If its determinant is nonzero, the Smith normal form gives

~~~math
          e^W\le |\mathrm{Norm}(C(\beta))|
                   \le t^d\beta^{t-1}.                                   \tag{2}
~~~

The upper bound follows by evaluation at the conjugates, since the coefficients of $`C`$ are in $`\{-1,0,1\}`$. Thus in the range of (1) the joint readings distinguish all native endpoints at $`\beta`$. The native support has size at least $`\beta^t`$. Its span is $`(\beta^t-1)/(\beta-1)`$ and its successive gaps are at most one. Indeed on adjoining the translate by $`\beta^i`$ the bridge gap is at most one by $`\beta^i\le1+\sum_{j<i}\beta^j`$. This also bounds the gaps when the two spans overlap.

The ring $`\mathbb F_\ell[T]/B_\ell(T^m)`$ has independent coordinates $`T^b`$, $`0\le b<m`$, over $`\mathbb F_\ell[U]/B_\ell`$ via $`U=T^m`$. A constant factor gives the trivial reading. Using just the first $`t`$ places in each residue class, the product of the $`m`$ support counts gives the joint lower bound in (1). Every original collision preserves the joint reading by hypothesis, proving (1) for the original support. One can test the hypothesis by divisibility of the common monic gcd of all nonzero collision differences at the auxiliary prime. If no collisions occur the support is exactly $`2^n`$.

Write $`h=\ln\beta`$ and $`u=\lfloor n/m\rfloor`$. As $`u,W\to\infty`$, one can take $`t=(1-o(1))\min(u,W/h)`$ in (1). For example cap $`u`$ at the integer part of $`(W-2d\ln(2+W/h))/h`$. The local rings give the upper bound $`mW`$ on the logarithmic support. There is a second upper bound $`nh+O_\beta(m\ln(2+n/m))`$ because all local coordinates factor through the native endpoints at $`\beta`$ on each residue class. At width $`v`$ their conjugate coordinates are bounded by $`O_\beta(\beta^v)`$ at the expanding place and $`O(v+1)`$ at all other places. Counting translates of a bounded fundamental cell of the fixed lattice $`\mathbb Z[\beta]`$ in its archimedean embedding gives $`O_\beta(\beta^v(v+1)^{d-1})`$ points. This proves the claimed asymptotic for the joint reading, also for varying selections of auxiliary primes and factors.

## The benchmark and its radicals

Take the degree-ten Salem polynomial

~~~math
 L(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1
~~~

and write $`\lambda`$ for its real root greater than one. It has measure $`\lambda<2`$. Modulo two it factors as

~~~math
       (T^5+T^3+T^2+T+1)(T^5+T^4+T^3+T^2+1).
~~~

The reciprocal quintics have neither a linear factor nor the unique irreducible quadratic, as substitution modulo $`T^2+T+1`$ shows. Hence both are irreducible and their roots have order 31. [Smyth, *Seventy years of Salem numbers*, §2](https://webhomes.maths.ed.ac.uk/~chris/papers/Salem_survey270814.pdf#page=5)

Fix $`m=31^k`$ and take $`\alpha=\lambda^{1/m}>1`$. The roots modulo two of $`L(T^m)`$ all have order $`31m`$ because their $`m`$th powers have order 31. The Frobenius orbit of each has length $`5m`$. Indeed $`2^5=1+31`$, and $`v_{31}(2^{5j}-1)=1+v_{31}(j)`$ by binomial expansion. The degree of every monic factor over the integers is therefore a multiple of $`5m`$. The minimal degree of $`\alpha`$ over the rationals is also divisible by ten since $`\lambda\in\mathbb Q(\alpha)`$. As $`5m`$ is odd, the degree must be $`10m`$. Thus $`L(T^m)`$ is irreducible and has measure precisely $`\lambda`$ by the full fibers over the roots of $`L`$.

At any prime root $`x`$ of $`L(T^m)`$, a nonzero value $`F(\alpha)`$ that reduces to zero has absolute norm at least $`p`$. For the width under consideration the upper bound is

~~~math
          |\mathrm{Norm}(F(\alpha))|
                \le(2n+2)^{10m}\lambda^n                                \tag{3}
~~~

for every ordinary collision, half-sum equality after clearing two, or order equation $`T^a=1`$ with $`1\le a\le n`$. Each corresponding polynomial has degree at most $`n`$ and coefficient one-norm at most $`2n+2`$. Whenever (3)'s right side is less than $`p`$, every such congruence holds at $`\alpha`$. The order of $`x`$ then exceeds $`n`$ by nontorsion. The bound holds eventually for fixed $`m`$, or uniformly along $`m\ln(2n)=o(n)`$, since $`\ln\lambda<\ln2`$.

The entire ordinary partition now agrees with its native partition. Because $`[\mathbb Q(\alpha):\mathbb Q(\lambda)]=m`$, the $`m`$ classes of powers modulo $`m`$ vary independently over $`\mathbb Q(\lambda)`$. The two native support estimates above consequently give

~~~math
        n\ln\lambda\le\ln |S_n(x)|
               \le n\ln\lambda+O(m\ln(2+n/m)).                          \tag{4}
~~~

For $`n>10m`$ the full collision gcd over every auxiliary prime is precisely $`L(T^m)\bmod\ell`$. Every collision lifts and is divisible by that polynomial over the integers, and $`L(T^m)`$ itself is a signed collision. The order of $`T`$ in the residual unit group is exactly $`mD_\ell`$, where $`D_\ell`$ is the order of $`U`$ in $`(\mathbb F_\ell[U]/L)^\times`$. In the coordinate decomposition used after (2), a power can be one only when its exponent is a multiple of $`m`$. For those exponents the condition reduces to the definition of $`D_\ell`$. This includes auxiliary characteristics dividing $`m`$ and all multiplicities. In (1) every local factor is therefore available. For example, one irreducible factor per prime $`\ell\le Cn/m`$ gives $`mW\gg n`$ for fixed $`C>0`$ and growing $`n/m`$ by the prime number theorem.

## Every displacement

Reduction modulo two of a lifted half-sum equality gives $`\alpha^{j-i}=1`$ in $`\mathbb Z[\alpha]/2`$. Since $`D_2=31`$, all displacements are multiples of $`31m`$. Conversely define

~~~math
 E=\{2,3,11,20,21,29,30\},\qquad
 F=\{8,9,13,14,15,16,17,18,23,24,25,26,27\}.
~~~

For $`U_A(T)=\sum_{a\in A}T^a`$, the integral identity

~~~math
 1-T^{31}-2U_E(T)+2U_F(T)
    =L(T)(1-U_J(T)),\qquad
 J=\{1,2,5,7,9,10,11,12,14,16,19,20,21\}
~~~

gives the displacement $`31m`$ at $`x`$ after substituting $`T=x^m`$. Translating this identity by successive multiples of $`31m`$ uses disjoint supports on the right of $`(1-x^{31m})/2=U_E(x^m)-U_F(x^m)`$. Adding the translates gives the displacement $`j`$ for every positive multiple $`j`$ of $`31m`$ below $`n`$. This proves the exact description. For $`k\ge2`$, every nonempty displacement gcd has odd part at least $`31^3`$ and is divisible by 31.

A fixed positive-density prime set realizes this description even for growing $`m`$. The polynomial discriminant of $`L`$ is $`1332031009\equiv7\bmod31`$, by its Sylvester determinant with $`L'`$. Thus its splitting field is unramified at 31 and intersects $`\mathbb Q(\zeta_{31})`$ trivially, since 31 is totally ramified there. Chebotarev supplies a positive-density set of primes splitting $`L`$ with $`p\equiv-1\bmod31`$. Every root of $`L`$ at such a prime has a unique $`m`$th root because $`\gcd(m,p-1)=1`$. Equations (3) and (4) and the exact period statement apply along any choices $`m=31^k`$ with $`m\ln(2n)=o(n)`$. Establishing that enough auxiliary factors are present at arbitrary eligible multipliers remains open. [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)
