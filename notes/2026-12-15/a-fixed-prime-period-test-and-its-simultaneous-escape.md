# A degree cutoff from short periods at a fixed prime

Let $P$ be the monic irreducible polynomial of a nontorsion algebraic unit, let $d=\deg P$, and set $H=\log M(P)$. Fix a prime $p$. For $t\ge1$ put $s(t)=\deg\gcd(\bar P,X^t-1)$ over $\mathbb F_p$, counting multiplicities. For every integer $j\ge0$,

~~~math
 H\ \ge\ \frac{(j+1)s(t)\log p-d\log 2}{p^j t}.                         \tag{1}
~~~

Consequently if $t\le C d$ and $s(t)\ge\delta d$ for fixed $C,\delta>0$, all degrees in this class have
$H\ge \delta\log(p)/(C p^j)$ with $j=\lceil\log(2)/(\delta\log p)\rceil$. The determinant ratio at width $d^2$ is at least $e^{2H}$. The exceptional-degree indicator series for any margin below this bound is identically zero on the class. Earlier estimates give the positive-fraction criterion at two by a Vandermonde argument and pool distinct primitive orders. Formula (1) uses a single period, allows repeated residue factors and gives an elementary optimized constant at any prime. [Binary period estimates](../2026-12-14/shortening-odd-prime-power-periods-in-signed-relations.md#every-factor-can-use-its-own-shorter-period) · [Several primitive orders at one prime](../2026-12-14/a-mahler-bound-from-many-short-primitive-orders-at-one-prime.md)

Indeed, $X^{p^jt}-1$ factors over the integers as $X^t-1$ times the $j$ factors $\Phi_{p^i}(X^t)$ for $1\le i\le j$. Each latter factor reduces modulo $p$ to $(X^t-1)^{(p-1)p^{i-1}}$. Multiplication by each factor, including $X^t-1$, on $\mathbb Z[X]/(P)$ has nullity at least $s(t)$ after reduction modulo $p$. The nullity equals the degree of the gcd by polynomial division. Smith normal form gives divisibility of each determinant by $p^{s(t)}$. Their product is the nonzero resultant with $X^{p^jt}-1$, of absolute value at most $2^d e^{p^jtH}$ by taking the product over the complex roots. This proves (1). If $s(t)>0$, maximizing the right side over integers gives

~~~math
 j=\max\left(0,\left\lceil\frac{d\log2}{s(t)\log p}-1+
                                         \frac{1}{p-1}\right\rceil\right).
~~~

This follows by comparing successive terms. For Lehmer's degree-ten polynomial $L=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$, its reduction at two consists of two irreducibles of degree five and order 31. Thus $s(31)=10$ and (1) gives $H\ge5\log(2)/31$. At three its reduction has factors of degrees two and eight of orders four and 82. Hence $s(4)=2$ and $j=3$ gives $H\ge\log(3^8/2^{10})/108$.

## The finite generating function and its blind spots

Write $\bar P=\prod_f f^{a_f}$ with irreducible factors $f$, and let $q_f$ be the multiplicative order of a root of $f$. Put $u_{f,-1}=0$ and $u_{f,i}=\min(a_f,p^i)$ for $i\ge0$. Then

~~~math
 \sum_{t\ge1}s(t)z^t
   =\sum_f \deg(f)\sum_{i\ge0}(u_{f,i}-u_{f,i-1})
                            \frac{z^{q_fp^i}}{1-z^{q_fp^i}}.              \tag{2}
~~~

The inner sum has finitely many nonzero summands. A root of $f$ occurs in $X^t-1$ exactly when $q_f\mid t$, with multiplicity $p^{v_p(t)}$ in that case. This proves (2), including the contributions from nonsquarefree reductions. One can test the first $\lfloor Cd\rfloor$ coefficients by modular gcds alone.

**Every fixed finite menu of primes can miss all these periods simultaneously.** Given a nonempty finite set of primes $\mathcal S$, for every sufficiently large even degree $d=2g$ there is an admissible $P$ whose coefficients are bounded solely in terms of $\mathcal S$ and whose series (2) at every $p\in\mathcal S$ is exactly

~~~math
                 \frac{d z^{p^g+1}}{1-z^{p^g+1}}.                        \tag{3}
~~~

To see this, take at each $p$ an element of order $p^g+1$ in $\mathbb F_{p^{2g}}^\times$. Every proper subfield has multiplicative group size at most $p^g-1$, and the $p^g$-power map sends the element to its inverse. Its degree-$`d`$ minimal polynomial is therefore monic reciprocal with constant term one. Lift the coefficients in reciprocal pairs by the Chinese remainder theorem, writing $S=\prod_{p\in\mathcal S}p$ and choosing the interior coefficients of indices $2$ through $d-2$ in $[0,S)$. Choose the coefficients at indices $1$ and $d-1$ to equal $-A$ in the prescribed residue class with $4S+10\le A<5S+10$. The resulting $P$ is irreducible by reduction. On $|X|=2$, the terms other than $-AX^{d-1}$ have sum of moduli divided by $2^{d-1}$ at most $2+S+(2A+1)/2^{d-1}<A$ for $d\ge4$. Rouché's theorem gives just one root outside this circle. If two different conjugates had torsion quotient, a Galois automorphism sending the first to the unique exterior root would give a second root of the same modulus. Thus $P$ has no torsion quotient, and for large $d$ its bounded coefficients meet the required $2^{d+1}$ restriction. Irreducibility at each marked prime gives (3).

The menu may even grow linearly with the degree. For any fixed $0<b<\log 2$ take every prime $p\le bd$. The prime number theorem gives $\log S=(b+o(1))d$, so $5S+10<2^{d+1}$ for all sufficiently large $d$. The same construction still meets the coefficient restriction and every one of those primes has zero coefficients in (2) through $t=2^{d/2}$.

For a smaller example with $M(P)<31/25$, take $P=X^{10}+X^7+X^5+X^3+1$. Its reductions at two and three are irreducible, with orders 33 and 244 respectively. Neither detects a period $t\le3d$. Its trace polynomial $Y^5-5Y^3+Y^2+5Y-1$ has four roots in $(-2,2)$, and the unique exterior root of $P$ lies in $(-31/25,-123/100)$. The following exact checks cover both examples.

~~~gp
L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
profile(P,p)={my(F=factormod(P,p));vector(matsize(F)[1],i,[poldegree(F[i,1]),fforder(ffgen(F[i,1])),F[i,2]])};
if(profile(L,2)!=[[5,31,1],[5,31,1]]||profile(L,3)!=[[2,4,1],[8,82,1]],error("Lehmer periods"));
P=x^10+x^7+x^5+x^3+1; G=x^5-5*x^3+x^2+5*x-1;
if(profile(P,2)!=[[10,33,1]]||profile(P,3)!=[[10,244,1]],error("missed periods"));
if(polsturm(G,[-2,2])!=4||polsturm(P,[-31/25,-123/100])!=1,error("root counts"));
~~~

The growing family (3) has a conjugate of modulus greater than two. Whether a fixed finite menu captures a positive fraction for every *sufficiently small-measure* candidate remains open.
