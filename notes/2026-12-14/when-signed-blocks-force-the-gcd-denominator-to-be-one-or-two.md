# When signed blocks force the gcd denominator to be one or two

Take two nonzero polynomials $A,B$ with coefficients in $`\{-1,0,1\}`$, constant terms $\pm1$, degrees at most $b\ge1$, and nonconstant ratio. At an auxiliary prime $\ell$ let the first rational function in a simultaneous test be $F_1=X^N A/B$, with $N>b$. In the rank-one case with a common solution of the test equations, the common gcd degree is exactly $g=D/e$, where $D=\deg F_1$ after reduction and $e$ divides all the zero and pole orders of $F_1$. The following bounds determine $e$ from the signed blocks at every prime where their distinct roots stay distinct. They require no initial lower bound on $g$. [Rank-one hypotheses and fiber multiplicities](the-possible-degrees-of-a-common-gcd-for-many-two-block-tests.md#exact-count-at-rank-one)

Cancel common factors of $A,B$ over the rationals. Let $R$ be the monic squarefree product of the distinct irreducible factors remaining on either side, let $r=\deg R$, and set $`\Delta=|\mathop{\mathrm{disc}}R|`$, with $\Delta=1$ in degree one. These are computable from the integer blocks. For every prime $\ell\nmid\Delta$ the following conclusions hold.

* The only possible fractions $g/D$ are one and one half.
* If $N$ is odd, the fraction is one. It is also one if, after scaling both constant terms to one, the first coefficient where $A$ and $B$ differ has discrepancy of absolute value one.
* If the marked reduction divides the first test numerator $`\mathop{\mathrm{num}}(F_1-1)`$ and there is an additional nonconstant test $U/V$ with at most $k$ terms in total and degrees at most $Cd$, one common positive selection constant works for both cases. Here $d$ is the marked degree. The full marked reduction divides $U^e-V^e$, a nonzero polynomial of span at most $2Cd$ and at most $2k^2$ terms. Thus the sparse gcd theorem at detected fraction one applies, independently of $N,b,d,\ell$ and the coefficients of this additional test. [Full marked-factor divisibility](the-possible-degrees-of-a-common-gcd-for-many-two-block-tests.md#a-sparse-test-can-certify-marked-factors-outside-its-own-gcd) · [Uniform selection constants](../2026-12-13/a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md#finite-constants)

In fact the two cases use the **original sparsity and span**. One of $U-V,U+V$ catches at least half of the marked degree. For $e=1$ the minus sign catches it all. For $e=2$ the marked reduction divides $(U-V)(U+V)$, so the two gcd degrees add to at least $d$, by considering each irreducible multiplicity separately. This includes characteristic two, where the polynomials coincide. If the marked reduction is irreducible, one sign catches it all in either characteristic. Thus a three-term additional test of span at most $d$ in the sense that the supports of $U,V$ together lie in an interval of that span guarantees more than one retained position in $1.3$ trillion at every width, using the explicit sparse theorem at detected fraction one half. This constant applies to both denominators. [Three-term numerical bound](../2026-12-13/a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md)

## Why the first coefficient bounds a divisor order

Normalize the signs of the constant terms just for the following calculation of divisors. Write $E$ for the gcd of the absolute orders of all finite nonzero zeros and poles of $A/B$ over the complex numbers. Each primitive irreducible factor of either block has both end coefficients of absolute value one. Normalize its constant coefficient to one. Unique factorization gives $A/B=(U_0/V_0)^E$, with $U_0,V_0$ integral of constant coefficient one. The integral power series $U_0/V_0$ starts with $1+cX^s$ up to order $s$, for some nonzero integer $c$. Consequently the first nonconstant coefficient of $A/B$ is $Ec$. This coefficient is precisely the first nonzero coefficient of $A-B$. Its absolute value is either one or two. Thus $E\mid2$.

At $\ell\nmid\Delta$, the reductions of the distinct roots of $R$ are still distinct and nonzero in an algebraic closure of the residue field. Their signed orders in the reduced ratio are unchanged. The order of $F_1$ at zero is $N$. It follows that $e\mid\gcd(E,N)$. The sign normalization played no role in the equations defining the common fiber.

Both denominators occur. For denominator two take $A=(1-X)(1+X)^2=1+X-X^2-X^3$, $B=1-X$, and $N=2M>b$. With the additional test $F_2=X^M(1+X)$ we have $F_1=F_2^2$, and the common fiber has degree $D/2$, with multiplicity, at every prime. Here $R=X+1$ even at the prime where the original blocks acquire extra common roots.

## How many primes can admit a large denominator?

For each nonzero signed order $v$ of a root in the reduced ratio over the complex numbers, let $r_v$ count the distinct roots of that order. For an integer $e\ge2$ put

```math
                    u(e)=\sum_{e\nmid v} r_v .
```

If a rank-one test at $\ell$ has denominator $e$, then

```math
                    2v_\ell(\Delta)\ \ge\ u(e).                     \tag{1}
```

In fact reduce the $r$ distinct characteristic-zero roots at a fixed prime over $\ell$ in their splitting field. A residue class with just one such root retains its original order $v$, which must be divisible by $e$. Hence all $u(e)$ indicated roots belong to classes of size $s\ge2$. Each such class contributes at least $s-1\ge s/2$ to $\deg\gcd(\bar R,\bar R')$, even when $\ell\mid s$. That gcd degree is the nullity of multiplication by $R'$ modulo $\ell$ in the integral power basis for $\mathbb Z[X]/R$. Its determinant has absolute value $\Delta$, so the nullity is at most $v_\ell(\Delta)$ by Smith normal form. This proves (1).

If at several primes denominators $e_\ell$ occur on the same first blocks, this gives a single constraint on all of them,

```math
       \sum_\ell u(e_\ell)\ln\ell\le 2\ln\Delta
              \le 2r\ln r+(4r-4)\ln(b+1).                           \tag{2}
```

Indeed the Vandermonde matrix on the roots of $R$ has row norm at most $\sqrt r\max(1,|z|)^{r-1}$ at root $z$. Squaring Hadamard's bound gives $\Delta\le r^r M(R)^{2r-2}$. By multiplicativity and the coefficient norm bound, $M(R)\le M(A)M(B)\le b+1$.

In particular, if each zero and pole of the reduced ratio is simple over the complex numbers, **all primes admitting a denominator greater than one together have product at most**

```math
                        r^2(b+1)^{4-4/r}.
```

Here $u(e)=r$ for every $e\ge2$. Thus if rank-one tests with a common solution are supplied at primes whose product exceeds that explicit bound, at least one of them has $g=D$. With a sparse additional test as above at each candidate prime, this gives a single positive fraction. The individual primes can vary with the input. The same argument works whenever a fixed positive proportion of the roots have orders indivisible by the proposed denominators.

## A certificate at every prime from one integer value

A simple integer root can settle the denominator even at primes dividing the discriminant. Suppose $A(z)=0$ at $z=1$ or $-1$, and $c_z=A'(z)B(z)$ is nonzero. At every prime outside the divisors of $c_z$ the same $z$ is a simple zero of the reduced ratio, so $e=1$. Interchanging $A$ and $B$ gives the pole version. In particular, $|c_z|=1$ forces $g=D$ at **every** auxiliary prime admitting the rank-one common fiber. More generally, several such witnesses whose nonzero integers have gcd one cover all primes. The witnesses may be evaluated on the reduced numerator and denominator over the integers.

For example let $A=(1-X)(1+X^u-X^v)$ with $u\ge2$ and $v\ge u+2$. Its coefficients are signed, $A'(1)=-1$, and every signed block $B$ with $B(0)=1$ and $B(1)=\pm1$ qualifies. The support and degree of $B$ can grow without bound. For $N>b$ and an additional sparse test in the rank-one setting, these blocks have one uniform selection estimate in all characteristics.

## When a single common root forces rank one

The rank hypothesis can itself be deduced from the first test at a prime. Suppose the block widths of all the tests are at most $b$, their shift exponents are at most $C_0N$, and every irreducible factor of the reduced first numerator $`\mathop{\mathrm{num}}(F_1-1)`$ over $\mathbb F_\ell$ has degree greater than $4\sqrt{C_0Nb}+2b$. Then one common root forces rank one. Its minimal polynomial already contributes more to $g$ than the maximum possible gcd degree at rank two or higher. Thus at a prime where $R$ remains squarefree, one common root suffices for the two-case selection bound above, with no initial hypothesis on rank or relative gcd degree. It also suffices for the all-prime degree criteria below. It is enough that **one** common root have degree above this threshold, even if the first numerator has smaller factors. [Upper bound at rank two](the-possible-degrees-of-a-common-gcd-for-many-two-block-tests.md#counting-common-solutions-at-higher-rank)

## At every prime when one irreducible factor leaves a small cofactor

Let $m$ be the degree of **any irreducible divisor** of the numerator of $F_1-1$ at the auxiliary prime. Every common gcd, at any rank, satisfies $g\le D-m$ or $g\ge m$. Indeed a common divisor over the base field either contains that irreducible divisor or divides the complementary factor. If $m=D$, any one common root already forces $g=D$ and every test detects the entire marked reduction if it divides the first numerator.

In the rank-one case, when the reduced ratio $A/B$ is nonconstant, **the only possible denominator is one** as soon as

```math
                              b(D-m)\lt D .                              \tag{3}
```

The permitted cofactor degree can grow with $D$. For a proof, $e$ divides the nonzero order of some finite nonzero zero or pole of $A/B$, so $e\le b$. If $e\ge2$, then $g=D/e\le D/2$ and $b\ge2$. Condition (3) gives $g>D-m$ and $m>D/2$, contradicting the preceding alternative. Therefore $g=D$. If the block ratio becomes constant, the first test already has binomial numerator.

A further restriction relates $e$ to divisors of $m$ even when (3) fails. The rank-one generator $W$ can be chosen as an integer-power product of the original rational functions, so it is defined over the base field. The common point normalizes this product to have value one there. Thus $F_1=W^e$ exactly and $\deg W=D/e$. At a root $\xi$ of the degree-$`m`$ factor put $z=W(\xi)$ and $f=[\mathbb F_\ell(z):\mathbb F_\ell]$. Then

```math
              z^e=1,\qquad f\mid m,\qquad
                        \frac{me}{D}\le f\le e .                      \tag{4}
```

Indeed $\xi$ solves the degree-at-most-$`D/e`$ equation $W(X)=z$ over $\mathbb F_\ell(z)$. After clearing the denominator this is a nonzero polynomial since $W$ is nonconstant. For $e>1$ in fact $f\le e-1$, since $Y^e-1$ has the root one. Hence an actual denominator greater than one forces $D-m\ge D/e$.

The strict boundary is attained. Over $\mathbb F_2$ set $W=X^4(1+X)$, $F_1=W^3$, $F_2=W$ and $G=W^2+W+1=X^{10}+X^8+X^5+X^4+1$. The first test has signed lifts of block width $b=3$, and $D=15$, $e=3$. The degree-ten factor $G$ is irreducible, as may be checked by $X^{1024}=X\bmod G$ and $\gcd(G,X^{32}-X)=\gcd(G,X^4-X)=1$. Here $b(D-m)=D$.

## All denominators when the marked degree is twice a large prime

Keep the rank-one, common-fiber and sparse additional test assumptions above. Suppose the marked reduction is irreducible of degree $d=2q$ for a prime $q>b$, and assume $N\le 2Cd$ if the ratio becomes constant at the prime under consideration. Then **at every auxiliary prime**, including every bad prime for $R$, a polynomial of at most $3k^2$ terms and span at most $2Cd$ detects the whole marked reduction. There is one positive selection constant for all such inputs, independently of the gcd denominator. When $b=o(N)$ and $D=O(d)$, the inequality $q>b$ holds eventually along these degrees.

To see this, if the reduced $A/B$ is constant then $F_1-1$ itself has a binomial numerator of span $N$. In this case the span hypothesis for this binomial is $N=O(d)$. Otherwise the ratio has a finite nonzero zero or pole of multiplicity at most $b$, since both of its reduced end values at zero are units. Its order in $F_1$ is divisible by $e$, so $e\le b$ at this prime too.

Let $\xi$ be a root of the marked reduction. Since $F_1=W^e$ and $F_j=U/V=W^{e_j}$, the value $\zeta=F_j(\xi)$ exists, is nonzero and satisfies $\zeta^e=1$. Write $s$ for its order, coprime to $\ell$. Its degree $f$ over $\mathbb F_\ell$ divides $d$, since $\xi\in\mathbb F_{\ell^d}$, and it is at most $\varphi(s)\le e$. These facts follow from its Frobenius orbit, with $f=1$ for $\zeta=1$. Thus $f<q$ and $f\mid 2q$, which forces $f\le2$. If $H$ is the monic minimal polynomial of $\zeta$, the marked reduction divides

```math
                         V^f H(U/V).
```

This is nonzero since $U/V$ is nonconstant. Its at most $f+1$ homogeneous terms give at most $(f+1)k^f$ monomials after expansion and span at most $fCd$. In particular a quadratic suffices even when $s$ grows without bound with $\ell$. In the constant-ratio case the claimed term count still holds, and its span is at most $2Cd$ by the stated assumption.

In these degrees the denominator itself also has a finite list whenever $D\le Ld$ for a fixed $L$. Apply (4) to the base-field generator $W$: the resulting $f$ divides $2q$ and satisfies $f\le e\le b<q$. Hence $e\le 2D/d\le 2L$ in the nonconstant case. More generally a degree-$`m`$ factor with $m=k_0 q$ and $q>b$ forces $e\le k_0 D/m$. This bound on the possible denominators uses no sparsity assumption on an additional test.

More generally, suppose a single irreducible residue factor has degree $m\ge\eta d$ for fixed $\eta>0$. The same argument detects at least $m$ degrees. In the nonconstant case one may use any uniform upper bound on the part of $m$ supported on primes at most $b$, since $f$ divides that part. In particular, for $m=k_0 q$, $q>b$ prime and fixed $k_0$, degree $f\le k_0$ suffices. One may also use $\gcd(m,\varphi(e'))$ where $e'$ is the prime-to-$`\ell`$ part of $e$, since the order of $\ell$ modulo $s$ divides $\varphi(e')$. These statements allow the other factors and their multiplicities to vary freely.

For a reciprocal degree-22 example, work over $\mathbb F_2$, set $U=X^9(1+X+X^3)$ and $V=1+X^2+X^3$, and use $F_1=(U/V)^3$, $F_2=U/V$. The first exponent is $27$ and the two blocks have degree nine. Their binary coefficients lift to signed integer blocks. Take

```math
                 G=(U^2+UV+V^2)/(X^2+X+1).
```

This is a reciprocal polynomial of degree $22=2\cdot11$. Its occupied exponents are $0,1,3,5,7,8,9,10,11,12,13,14,15,17,19,21,22$. Direct binary powering gives $X^{2049}=1\bmod G$, and division gives $\gcd(G,X^4-X)=1$. The first equality puts the degrees of all irreducible factors among the divisors of 22, since $2049$ divides $2^{22}-1$. It excludes factors of degree dividing eleven except for $X-1$, since $\gcd(2049,2^{11}-1)=1$. The displayed gcd excludes degrees one and two. Thus $G$ is irreducible. At its root $U/V$ satisfies $Y^2+Y+1=0$, so no linear polynomial in that value over the base field can detect it. The reciprocal signed lift with negative interior coefficients is irreducible and has a real root above one. This gives a nontorsion example for the selection criterion.

## An unbounded list covered by one certificate

Let $m=2^j$, $j\ge2$, set $A=1+X+\cdots+X^{m-1}$, $B=1$, and take $N=(m-1)M$ with $M\ge2$. All characteristic-zero roots of $A$ are simple. At two, $F_1=(X^M(1+X))^{m-1}$. Taking $F_2=X^M(1+X)$ gives exact denominator $m-1$ and fraction $1/(m-1)$, tending to zero.

Yet for every geometric block $A=1+X+\cdots+X^{m-1}$, at every prime and every $N>b=m-1$, the same identity holds,

```math
             (X-1)(X^N A-1)=X^{N+m}-X^N-X+1 .
```

The right side has at most four terms and is nonzero. It catches every marked divisor of $X^NA-1$ with its full multiplicity. When $N+m\le Cd$, a single positive fraction depending only on $C$ follows for every $m$ and every gcd denominator. This illustrates why grouping by the identity that supplies the estimate can cover infinitely many numerical fractions.

The general finite-cover question still includes higher-rank tests with small gcd, the absence of a suitable sparse additional test, and bad reductions outside the classes covered above. A bound on their total number of primes does not ensure that a particular marked input admits a certificate at any of the other primes.
