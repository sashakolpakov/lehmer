# Which weighted determinant margins have a finite degree search?

Take the original admissible list: monic irreducible noncyclotomic reciprocal integer polynomials $P$ of even degree $d\ge8$, with coefficients bounded by $2^{d+1}$ and no torsion quotients between distinct roots. Write $R_k=\Delta_k/\Delta_{k-1}$ for the Gram determinant ratio of coefficient shifts and put $n=\lceil\log_2 d\rceil$. The following bound applies to the entire list, including every signature:

~~~math
                         R_{d^2}(P)>1+\frac{15}{2n^3}.
~~~

The degree-dependent margin permits a complete calculation. For each positive rational $b$ form the degree generating function

~~~math
 E_b(z)=\sum_{d\ge8} e_d(b) z^d,\qquad
 e_d(b)=\#\left\{P:\deg P=d,\quad
 n^3(\Delta_{d^2}-\Delta_{d^2-1})\le b\,\Delta_{d^2-1}\right\}.
~~~

Each coefficient is an exact finite count. **The entire series is a polynomial:** every nonzero coefficient satisfies

~~~math
                    d<\exp\!\left(2^{(2b)^{1/3}}\right).
~~~

At $b=4$ and even at $b=15/2$ the polynomial is identically zero. In particular the weighted inequality above is fully decided. For the original unweighted margin $1+\epsilon$, the analogous finite cutoff is open.

## The tail estimate and the finite calculation

Voutier's effective lower bound and the Gram inequality give

~~~math
 n^3(R_{d^2}-1)> 2n^3\log M(P)
 >\frac{(\log\log d)^3}{2(\log 2)^3}.
~~~

Indeed $R_{d^2}\ge M(P)^2$ and $n\ge\log d/\log2$. Comparing the right side with $b$ gives the stated last-degree bound. This is information about the asymptotics of the coefficients in the degree variable: every coefficient past a known index is exactly zero. The arithmetic input is Voutier's bound. Rationality of the separate series $\sum_k\Delta_k(P)z^k$ at each fixed $P$ does not provide this estimate. [Voutier's theorem](https://arxiv.org/pdf/1211.3110#page=3) · [Gram inequality and exact admissibility tests](what-is-finite-in-the-determinant-gap.md)

At $b=4$ the cutoff is $e^4<55$. The exhaustive degree minima of Mossinghoff, Rhin and Wu give $M(P)>7/6$ throughout the remaining even degrees $8,10,\ldots,54$. Their primitivity condition holds here: a substitution $Q(X^m)$ with $m>1$ has two distinct roots with root-of-unity quotient. As $n\ge3$, we have $1+4/n^3\le31/27<49/36$. Thus the determinant test has no passing entry in the finite range either. [Published degree minima, Theorem 1 and Table 1](https://www.tandfonline.com/doi/abs/10.1080/10586458.2008.10128872) · [Exact checks of the smallest entries](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

The stronger budget $b=15/2$ also has no exceptions. In the census range the weighted ratio exceeds $27(49/36-1)>15/2$. In degrees $56\le d\le190$, Voutier proves the sharper coefficient $0.56$ in place of $1/4$. Thus $n^3(R_{d^2}-1)>1.12(\log\log56/\log2)^3>8.96$, since $56>e^4$. [Voutier, Section 3](https://arxiv.org/pdf/1211.3110#page=12)

For $192\le d\le256$, $n=8$ and $f(d)=\log\log d/\log d\ge f(256)$. For $d\ge256$ use the increasing lower bound from the tail estimate. Both ranges give

~~~math
 n^3(R_{d^2}-1)>\frac12\left(\frac{\log\log256}{\log2}\right)^3
 >\frac{15}{2}.
~~~

For the last strict comparison, $\log2>56/81$ by the first two terms of twice the series for $\mathop{\rm arctanh}(1/3)$. The integer comparisons $448^{15}>2^{37}81^{15}$ and $37^3>15^4$ give $\log_2(8\log2)>37/15>\sqrt[3]{15}$. Thus only the published degree minima through 54 enter this stronger finite verification.

## A consequence for the original cyclic subset sums

At a prime $p$ put $v=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 v\rfloor$ and $m=\lceil\log_2 a\rceil$. For $x$ of order at least $v$, let $Y_a(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{a-1}$. At every sufficiently large prime and every such multiplier,

~~~math
                   \log Y_a(x)\ge\frac{15a}{4m^3+30}.
~~~

If all sums are distinct, the claim follows from $\log Y_a=a\log2$. Otherwise the short-width transfer produces a nontorsion algebraic unit of degree $d<a$ at which the same binary equalities hold. Its measure $M$ gives $a^{-1}\log Y_a\ge(1-M^{-2})/2$. For $d\ge192$ the preceding argument used $2\log M$ alone and applies in every signature, with $\lceil\log_2 d\rceil\le m$. It gives $M^2>1+15/(2m^3)$. For $d<192$ Voutier's Corollary 2 gives a fixed positive lower bound for $\log M$, which yields the same inequality at all sufficiently large $a$. Substitution gives the displayed rate. [Exact binary transfer and the atom bound](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

## The best weighted constant is a finite rational optimization

The infimum of $n^3(R_{d^2}-1)$ over all admissible $P$ is attained and is rational. For a numerical search limit one may use the octic $P_0=X^8-X^5-X^4-X^3+1$. It is Salem: writing $y=X+1/X$ gives its trace polynomial $y^4-4y^2-y+1$. Modulo two this is the irreducible $y^4+y+1$ (no linear factor and no factor $y^2+y+1$). Alternating signs give roots in $(-2,-1),(-1,0),(0,1),(2,3)$. In the resulting totally real quartic field $y^2-4$ is negative at a real embedding, proving irreducibility of $X^2-yX+1$ over this field. The unique exterior conjugate precludes a torsion quotient: conjugating one member of a proposed pair to the exterior root would produce a second conjugate of its modulus.

Exact integer determinants give

~~~math
 R_{64}(P_0)=\frac{6699930380939695}{3764070142747764},
 \qquad 27(R_{64}(P_0)-1)
 =\frac{26422742143727379}{1254690047582588}<22.
~~~

For example the following PARI/GP calculation reproduces the comparison.

```gp
P = x^8-x^5-x^4-x^3+1;
a = Vec(P); d = poldegree(P);
corr(j) = if(j>d, 0, sum(i=1,d+1-j,a[i]*a[i+j]));
delta(k) = matdet(matrix(k,k,i,j,corr(abs(i-j))));
r = delta(64)/delta(63);
if(r != 6699930380939695/3764070142747764, error("octic ratio"));
```

Consequently every minimizer appears below $\exp(2^{\sqrt[3]{44}})$, approximately $104216.21$. Any integer upper bound on this explicit number gives a finite search, with a finite coefficient box at every degree. The octic supplies a search limit. The exact minimizer of the weighted problem has not been identified here.

For a constant margin $\epsilon>0$ the allowed numerator in this calculation would be $b=\epsilon n^3$, which grows with $d$. The constants for the infinitely many integer values of $n$ have infimum zero in the proved bound. Deciding the original conjecture by a finite search still requires a tail estimate at a fixed positive margin. A different coefficient, in the power-sum generating function of a Salem polynomial, gives a separate finite cutoff when a single signed sum of traces is small. [Salem trace cutoff](an-effective-degree-cutoff-from-one-coefficient-of-a-salem-trace-series.md)
