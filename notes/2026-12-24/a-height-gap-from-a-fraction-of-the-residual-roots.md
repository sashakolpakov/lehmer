# A height gap from a fraction of the residual roots

## A modular common divisor

Let $\alpha$ be a nontorsion algebraic unit, $P$ its monic minimal polynomial, $d=\deg P$, $H=\ln M(P)$ and $h=H/d$. Fix an integer $k\ge2$ and $`0<\delta\le1`$. Take any prime $\ell$ and write a bar for reduction modulo $\ell$. Use integers $q\ge b\ge1$ and the two quantities

~~~math
             J=\ln(2b),\qquad A=1+\frac{J}{\ln\ell}.
~~~

**Theorem.** There are constants $C,c>0$ depending only on $k,\delta$ such that if $d\ge C b J A$ and $`0\ne f\in\mathbb F_\ell[T,U]`$ with $`\deg_T f<b`$ and $`\deg_U f<k`$, then

~~~math
 \boxed{\displaystyle
        \deg\gcd\big(\bar P(T),f(T,T^q)\big)\ge\delta d
                       \quad\Longrightarrow\quad qh\ge c .}        \tag{1}
~~~

The gcd counts multiplicity. In particular, if $q\le Kd$ for fixed $K$, the conclusion is a positive lower bound on $H$. There is no bound on the number of nonzero coefficients of $f$. The width allowed uniformly in $\ell$ is of order $d/\ln^2(2d)$, and for $\ell\ge d^\epsilon$ with fixed $\epsilon>0$ it is of order $d/\ln(2d)$.

The [full congruence theorem](a-uniform-height-gap-for-regular-grids-at-every-prime.md#a-direct-summand-from-a-fixed-number-of-intervals) required the entire reduction of $P$ and used $`d\ge C_k b\ln^4(2b)`$. We use the determinant on a fraction of its rows. Dividing a small value by only part of its available power of $\ell$ lets us stop the polynomial reductions at two boundaries.

For instance, over any prime, suppose a nonzero multiple of $\bar P$ has the form

~~~math
                   T^v W(T) f(T,T^q),\qquad
                 \deg W\le(1-\delta)d .
~~~

Then (1) applies. Indeed $\bar P(0)\ne0$, so after removing the monomial and the gcd with $f(T,T^q)$ the remaining factor divides $W$. The extra factor $W$ may have degree proportional to $d$.

## From polynomial gcd to small values at embeddings

It suffices to rule out sequences with the gcd hypothesis and

~~~math
                        d/(bJA)\to\infty,\qquad qh\to0.              \tag{2}
~~~

In particular $d\to\infty$. Take coefficient lifts of $f$ in $[0,\ell)$, denoting the lift also by $f$, and put $`r=\deg_U f`$. Since $q\ge b$, substitution gives distinct exponents, and $rq+b-1\ge\delta d$. Hence eventually $`1\le r<k`$, $`d=O_{k,\delta}(q)`$. If needed enlarge $b$ to $\max(b,\lfloor\sqrt d\rfloor)$ and recompute $J,A$, preserving (2) and $q\ge b$. We may thus take $J\to\infty$.

View the $d$ conjugates $`z_i`$ in an algebraic closure of $`\mathbb Q_\ell`$, using valuation $`v_\ell(\ell)=1`$. We have

~~~math
             \sum_{i=1}^d\min(1,v_\ell f(z_i,z_i^q))\ge\delta d.    \tag{3}
~~~

Indeed multiplication by $f(\alpha,\alpha^q)$ on $\mathbb Z[\alpha]$ has integral matrix $B$. Its nullity modulo $\ell$ is exactly the gcd degree $g$ by division in $`\mathbb F_\ell[T]/(\bar P)`$. Every coefficient of $`\det(B+\ell Z\,\mathrm{Id})`$ is divisible by $\ell^g$. To see this, row reduce $B$ modulo $\ell$, lifting the row operation to a matrix of determinant prime to $\ell$. At least $g$ rows of the transformed polynomial matrix vanish modulo $\ell$. Now take the Gauss norm, the maximum absolute value of the coefficients. The determinant factors as $`\prod_i(f(z_i,z_i^q)+\ell Z)`$ and the Gauss norm is multiplicative. This proves (3), including multiple roots after reduction.

Call a row good when $`v_\ell f(z_i,z_i^q)\ge\delta/2`$. At least $\rho d$ rows are good, where $\rho=\delta/2$. Choose $s=\lceil4/\delta\rceil$ and work with $\pi=\ell^{1/s}$. The ring of integers of $`\mathbb Q_\ell(\pi)`$ has uniformizer $\pi$ by Eisenstein's criterion. In particular at a good row,

~~~math
             \gamma_i=f(z_i,z_i^q)/\pi,\qquad v_\ell(\gamma_i)\ge1/s.
                                                                         \tag{4}
~~~

## A rectangle with only some good rows

Evaluate the $N=XY$ monomials $T^uU^v$, $`0\le u<X,\ 0\le v<Y`$, at $(\alpha,\alpha^q)$. Use

~~~math
                       D(X,Y)=\tfrac12\ln N+(X+qY)h .
~~~

Suppose that on **all good rows together**, the column vectors of values can be generated modulo $\pi^a$ by $`B_*`$ integral columns. This means the errors have valuation at least $a/s$ in each good coordinate, and all coefficients of combination are integral for the valuation. If the original readings are rationally independent, we claim

~~~math
                (\rho-B_*/N)(a/s)\ln\ell\le D(X,Y).                 \tag{5}
~~~

Choose $N$ embedding rows giving a nonzero minor of the original readings. Its determinant is an algebraic integer. For any Galois translate of this minor let $g'$ be the number of good rows in it. Expand along these rows. Each term has valuation at least $`(g'-B_*)_+a/s`$, by multilinearity in the good-row minors, with all other entries integral. By transitivity the average $g'$ over the Galois group of the normal closure is at least $\rho N$. The log of the absolute norm divided by the group size is thus at least $`(\rho N-B_*)(a/s)\ln\ell`$. Hadamard on the original complex rows and averaging gives an upper bound $ND(X,Y)$, proving (5). The auxiliary columns and the root $\pi$ are only used to bound valuations.

Fix large constants $`C_1,C_2`$ depending on $k,\delta$, with $`C_1`$ large enough that $`2/C_1<\rho/4`$ and $`C_2>10s/\rho`$. Take

~~~math
            a=\lceil C_2 A\rceil,\qquad X_0=\lceil C_1ab\rceil,
                  \qquad Y_0=\lceil C_1ar\rceil .
~~~

In this rectangle the fitting translates of $f^a$ vanish modulo $\pi^a$ on all good rows. Distinct leading monomials with unit coefficients eliminate all but at most a fraction $`1/C_1+1/C_1`$ of the columns. As $`a=O_{k,\delta}(J)`$ and $qh\to0$, we have $`D(X_0,Y_0)\le J/2+o(J)`$. The lower bound in (5) would exceed $J$. Thus there is a nonzero rational relation. Choose a primitive irreducible integral factor $F(T,U)$ vanishing at the mark and write

~~~math
             B_1=1+\deg_T F=O_{k,\delta}(bA),\qquad
             m=\deg_U F=O_{k,\delta}(A).
~~~

Here $m\ge1$ as $`X_0<d`$. The factor cannot be cyclotomic in a Laurent monomial since $`\deg_T F<q`$ and $\alpha$ is nontorsion. In any further rectangle satisfying

~~~math
                            Xm+YB_1\lt d,                              \tag{6}
~~~

all rational relations are divisible by $F$, since their resultant with $F$ in $U$ vanishes at $\alpha$ and has degree less than $d$.

## Stopping the elimination at two boundaries

Form

~~~math
      G(T,V)=\pi^{-c_0}\mathop{\mathrm{Res}}_U(F(T,U),\pi V-f(T,U)),
~~~

choosing $`c_0`$ so that $G$ has integral coefficients in the valuation ring and nonzero reduction modulo $\pi$. This polynomial has degree $m$ in $V$. Put $`B_2=\deg_T G\le rB_1+mb`$, and denote the degree in $V$ of the reduction by $e$, with $`C_0`$ the degree in $T$ of its leading coefficient. At every good row $`G(z_i,\gamma_i)=0`$. We claim

~~~math
                             e\ge \rho m/(2r).                       \tag{7}
~~~

Take $Y=m$ and

~~~math
                 X=\left\lceil C_3
                  \left(bm+b+\frac{r a B_2}{m}\right)\right\rceil
~~~

for $`C_3>20/\rho`$. Then $`Xm+mB_1=O_{k,\delta}(bA^2)=o(d)`$ by (2), so the rectangle has independent readings by (6) and $Y=m$. Also $D(X,m)\le J/2+o(J)$, since $X=o(d)$, $`d=O_{k,\delta}(q)`$ and $`m=O_{k,\delta}(J)`$.

For $`0\le v<m`$ write $v=jr+i$ with $`0\le i<r`$. Replace the monomial basis by columns

~~~math
                   T^u U^i f^j,\qquad 0\le u\lt X-jb,
~~~

together with the missing monomial columns. This change is invertible over the valuation ring. In the order comparing $U$-degrees first, the indicated columns have distinct leading terms of $U$-degree $v$ and unit leading coefficients. At most $bm^2$ extra monomial columns are needed. On good rows the new columns read $\pi^j z^{u+qi}\gamma^j$, with $`z=z_i`$ and $\gamma=f(z,z^q)/\pi$ at the row in question.

Keep the factor $z^{qi}$ fixed. Reduce $z^u\gamma^j$ by $G$ modulo $\pi^a$. Discard every term as soon as $j\ge a$, by (4). Stop at $`u<C_0`$, $u\ge X$ or $`j<e`$. Otherwise eliminate using $`T^{C_0}V^e`$, whose coefficient is a unit. Along every surviving path there are fewer than $a$ steps involving a nonunit coefficient. The other steps strictly decrease $(j,u)$ in lexicographic order, ensuring termination. On first exit through $u\ge X$ one has $`u<X+B_2`$. Hence for each fixed $i$ the possible terminals number at most

~~~math
                          eX+2aB_2 .
~~~

This bound uses the low and high $u$ strips only up to the cutoff $`j<a`$. The same reductions work simultaneously on the good rows. All columns there are generated modulo $\pi^a$ by at most $`reX+2raB_2+bm^2`$ columns. If $`e<\rho m/(2r)`$ this is less than $3\rho Xm/4$, contradicting (5). This proves (7).

## The discriminant and the final rectangle

At the Gauss absolute value of $`\mathbb Q_\ell(\pi)(T)`$ let $`w_1,\ldots,w_m`$ be the roots of $F$ in $U$. The product formula for $G$ shows that exactly $e$ of them have $`|f(T,w_i)|_\ell\le|\pi|_\ell`$. Indeed the roots of $G$ are $`f(T,w_i)/\pi`$ with multiplicities, and each linear factor of unit Gauss norm contributes one to the reduction degree precisely for an integral root. The leading coefficient of $f$ is a Gauss unit, so all selected $`w_i`$ are integral. Each lies within distance $\ell^{-1/(sr)}$ of one of the $r$ roots of $f$.

Use the [discriminant product (6)](a-uniform-height-gap-for-regular-grids-at-every-prime.md#a-discriminant-with-quadratic-divisibility) on these $e$ roots. Writing $\mathfrak m$ for log Mahler measure in all variables, we obtain

~~~math
     \frac{e^2/r-e}{sr}\ln\ell
       \le \mathfrak m(\mathop{\mathrm{disc}}_U F)
       \le m\ln m+2(m-1)\mathfrak m(F).
~~~

For the first inequality assign each selected root to a nearby root of $f$. At least $e^2/r-e$ ordered pairs of distinct roots lie in the same ball, while the other distances after normalization by the heights at $\ell$ cost nothing. The discriminant is a nonzero integral polynomial. The upper bound is Hadamard on the squared Vandermonde, integrated in $T$. By (7), for large $m$ we get $`\mathfrak m(F)\gg_{k,\delta} m`$. For bounded $m$ the [one-variable lower bound](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives the same conclusion since $F$ is outside the cyclotomic exception.

Finally take $K$ large but fixed and put

~~~math
          L=\left\lceil K(1+J/m)\right\rceil,\qquad X=LB_1,\quad Y=Lm.
~~~

This choice of aspect gives $`Xm+YB_1=O_{K,k,\delta}(bAJ)=o(d)`$. The [rectangular lattice comparison](a-uniform-height-gap-for-regular-grids-at-every-prime.md#a-larger-rectangle-gives-the-contradiction) therefore applies. Explicitly all integral relations are generated freely by the fitting monomial translates of $F$ by (6) and primitivity. The reading rank $R$ is at most $2XY/L$. The log covolume of the relation lattice lies between $(XY-R)\mathfrak m(F)$ by Gram–Schmidt and Jensen, and $R D(X,Y)$ by the embedding minors. Thus

~~~math
        \mathfrak m(F)\le \frac4L
               \left(\tfrac12\ln(XY)+L(B_1+qm)h\right)
                   \le (2+o(1))m/K+o(m).
~~~

Here $`\ln(XY)\le J+O_{K,k,\delta}(\ln J)`$ and $`B_1=o(q)`$. Choosing $K$ sufficiently large gives the contradiction. This completes (1).
