# The degree coefficients for all Pisot shifts of at least three

Let $\mathcal F$ consist of the distinct monic noncyclotomic irreducible factors of $`X^j H\pm H^*`$, for every shift $j\ge3$ and every Pisot minimal polynomial $H$. Here a Pisot number is a real algebraic integer greater than one whose other conjugates have modulus less than one, and $`H^*(X)=X^{\deg H}H(1/X)`$. At degree $d=2n$, let $\Delta_i(P)$ be the Gram determinant of the coefficient vectors of $P,XP,\ldots,X^{i-1}P$. Put

~~~math
 R(P)=\frac{\Delta_{d^2}(P)}{\Delta_{d^2-1}(P)},\qquad
 B_n=\max\left(1,\sum_{\substack{P\in\mathcal F\\\deg P=2n}}
                              \left\lfloor(2/R(P))^{2n}\right\rfloor\right),
 \qquad U(z)=\sum_{n\ge1} B_n (z/4)^n .
~~~

Write $\rho$ for the positive root of $X^3-X-1$. There is a positive integer sequence $c_n$ with least period 180 and mean four such that, uniformly through all sufficiently large integers $n$,

~~~math
 B_n=e^{-1}c_n(2/\rho^2)^{2n}\bigl(1+O(1/n)\bigr).
 \tag{1}
~~~

In particular $U$ has radius $\rho^4>1$ and $(1-r)U(r\rho^4)\to4/e$ as $r\uparrow1$. The two limiting extremes of $B_n/(B_{\lfloor n/2\rfloor}B_{\lceil n/2\rceil})$ are $e/25$ and $5e$. This proves a bounded multiplicative error at half the degree on this family. One concrete finite search is known here. At the threshold $R(P)\le(61/50)^2$ the degree generating polynomial that counts the qualifying factors exactly is $z^{10}+z^{18}$, so the last degree is 18. The unrestricted problem also includes the shifts one and two and reciprocal polynomials with several exterior roots. [Finite search and exact determinants](../2026-12-14/the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md) · [Half-degree test for the unrestricted polynomial list](a-degree-cutoff-from-counts-at-half-the-degree.md)

## Counting the plastic seed in each degree

Set $A=X^3-X-1$, $`T=A^*=1-X^2-X^3`$ and $f=T/A$. For $\sigma=\pm1$ let $F_{j,\sigma}=X^j A+\sigma T$. For every $j\ge97$ this host has exactly one exterior root $\lambda$, real and positive, and one noncyclotomic factor containing it. Its remaining factors are cyclotomic. Two hosts cannot contribute the same $\lambda>1$. Dividing their equations would give $\lambda^{j-j'}=\sigma/\sigma'$, forcing both the shifts and signs to agree. The division is legitimate since $A$ and $T$ are coprime. In fact their sum is $-X(X+1)$ and neither zero nor minus one is a root of $A$. [Exterior root isolation and factorization](../2026-12-14/the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md#the-minimum-at-each-exact-even-degree)

Suppose that a primitive root $\zeta$ of order $q$ is a root of $F_{j,\sigma}$. Then $\zeta^j=-\sigma f(\zeta)$. Apply the following automorphism of the cyclotomic field, displayed by its exponent $a$ modulo $q$.

| Order | Exponent $a$ | Image of $\zeta$ |
| --- | --- | --- |
| $q$ odd | $2$ | $\zeta^2$ |
| $q\equiv2\pmod4$ | $2+q/2$ | $-\zeta^2$ |
| $4\mid q$ | $1+q/2$ | $-\zeta$ |

In the middle row $q/2$ is odd and coprime to $2$. In the last row $q/2$ is even and coprime to $1+q/2$, which is odd. Thus all three exponents are units modulo the indicated order. Write the image as $v\zeta^l$ with $`v\in\{1,-1\}`$ and $l=1$ or $2$. The equation and its conjugate force $f(v\zeta^l)=\pm f(\zeta)^l$. After clearing denominators the polynomial has degree at most 12. For $l=2$ the poles on the left are simple, whereas those on the right are double. This uses separability, coprimality and the nonzero constant term of $A$. For $l=1$ we have $v=-1$, and the poles of $f(-X)$ differ from those of $f(X)$ since $A$ and $A(-X)$ have different root sets. Thus $\varphi(q)\le12$. The bound $\varphi(q)^2\ge q/2$ follows by multiplying the prime-power factors $\varphi(p^a)^2/p^a=p^{a-2}(p-1)^2$, all at least one except for $p^a=2$. Hence only $q\le288$ need testing.

For each such $q$ the verifier computes in $\mathbb Q[X]/(\Phi_q)$, with $z$ the image of $X$. It retains exactly the shifts $`s\in\{0,\ldots,q-1\}`$ with $z^s=-\sigma f(z)$. The occurring orders are $1,2,3,5,8,12,18,30$, with least common multiple 360. A multiple root would also give $j=z(T'/T-A'/A)(z)$. Testing the latter residue rules out all integers $j\ge97$ in each retained congruence class. Thus the removed degree $D_\sigma(j)$ is the sum of $\varphi(q)$ over the matching orders, with no repetitions. The noncyclotomic factor has degree $j+3-D_\sigma(j)$. [Exact PARI/GP verifier](verify_pisot_shift_degree_multiplicities.gp)

For every sufficiently large $n$, its multiplicity $c_n$ is therefore the number of pairs $(s,\sigma)$ with $0\le s<360$ and $s+3-D_\sigma(s)\equiv2n\pmod{360}$. Each such pair gives precisely the shift $j=2n-3+D_\sigma(s)$. The verifier gives the following histogram and checks the least period by testing the divisors of 180.

| Multiplicity $c_n$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Number of residues $n\bmod180$ | 7 | 23 | 36 | 47 | 43 | 15 | 6 | 3 |

## Why other seeds give a smaller contribution

Apart from finitely many factors, every $P\in\mathcal F$ with $M(P)\le4/3$ already occurs for the plastic seed. Here $M$ denotes Mahler measure. To prove this use the previously established screens at $4/3$. For nonplastic seeds every shift $j\ge11$ has an exterior root above $4/3$, by the separation between the first and second Pisot numbers. For $3\le j\le10$ the seed screen leaves the integer two and the effective classification below $39/20$. This consists of finitely many individual seeds and finitely many families for which the shifted outputs occur, after removing monomials and cyclotomic factors, in $`X^l D\pm D^*`$ with $D$ fixed and monic. [Large shifts for nonplastic seeds](../2026-12-14/the-critical-determinant-degree-cutoff-for-pisot-shifts.md#why-the-other-seeds-give-a-finite-computation) · [The seed screen and the finite list of families](../2026-12-14/the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md#where-the-large-degree-tail-begins)

If $D$ has at least two exterior roots counted with multiplicity, Rouché's theorem on disks around them excludes large $l$, since a Pisot host has at most one. A unique negative exterior root also excludes such hosts eventually, and a unique positive exterior root above $4/3$ eventually places their measure above $4/3$. If $D$ has no exterior root, its factors are monomials or cyclotomic. Otherwise consider its unique positive exterior root at most $4/3$. The noncyclotomic irreducible factor containing it either is reciprocal or has all its other roots strictly in the disk. Indeed a unit-circle conjugate gives a shared root with the reversed polynomial and hence reciprocity. In the reciprocal case this factor divides every outer host, whose other factors are monomials or cyclotomic. In the remaining case the exterior root is Pisot. The second-smallest Pisot number exceeds $11/8>4/3$, so that factor is $A$. Now $D=X^u C A$ with $C$ a cyclotomic product, and $`X^l D\pm D^*=C(X^{l+u}A\pm T)`$ up to choice of sign. This proves the stated separation.

Every positive integer weight at degree $d$ needs $M(P)\le\sqrt2$, since $R(P)\ge M(P)^2$. The count of all such polynomials at the fixed cap is $\exp(o(d))$. Consequently in large degree the combined weights outside the plastic family are at most $(2/(4/3)^2)^d\exp(o(d))$. Since $\rho<4/3$, this is exponentially smaller than $(2/\rho^2)^d$. [Fixed-measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## The coefficient and the half-degree comparison

For each large plastic factor the finite Gram calculation gives $R(P)/M(P)^2=1+1/d+O(d^{-2})$, and $M(P)=\rho+O(c^{-d})$ for some $c>1$. The constants are uniform in the two signs and all shifts. Hence $(2/R(P))^d=e^{-1}(2/\rho^2)^d(1+O(1/d))$. Rounding down costs at most one per factor and $2/\rho^2>1$. The count $c_n$ and the bound for other seeds give (1). [Finite Gram expansion using the separation of the circle roots](two-terms-for-the-gaussian-degree-sum-of-the-plastic-seed.md)

For $0<r<1$, substitute $z=r\rho^4$ into $U$. By (1) its difference from $e^{-1}\sum_{n\ge1}c_n r^n$ is $O(1+\log(1/(1-r)))$. The mean of the periodic coefficients is $720/180=4$, giving the asserted radial limit. For $a=\lfloor n/2\rfloor$ and $b=\lceil n/2\rceil$, formula (1) gives

~~~math
           \frac{B_n}{B_aB_b}= e\,\frac{c_n}{c_a c_b}\bigl(1+O(1/n)\bigr).
~~~

The remaining factor is periodic in $n$ with period dividing 360. Enumerating one period gives minimum $1/25$ and maximum $5$. Run the exact checks from this directory with `gp -q -f verify_pisot_shift_degree_multiplicities.gp`.
