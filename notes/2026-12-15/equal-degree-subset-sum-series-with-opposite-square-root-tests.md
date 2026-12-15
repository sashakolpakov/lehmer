# Equal-degree subset-sum series with opposite square-root tests

For a real algebraic unit $x$ let $Y_n(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$, with $Y_0=1$. For every $d=360t+10$ with $t\ge1$ there are two Salem units $a_d,b_d$ of degree $d$. Their series $\sum_{n\ge0}Y_n(x)z^n$ agree through degree $d$, where every coefficient is $2^n$. At the same later index their growth rates have different limits,

```math
 \frac{\ln Y_{d^2}(a_d)}{d^2}\longrightarrow\ln\rho,
 \qquad
 \frac{\ln Y_{d^2}(b_d)}{d^2}\longrightarrow\ln\varphi.
```

Here $\rho=1.324717\ldots$ is the plastic number and $\varphi=1.618033\ldots$ is the golden ratio. At every indicated degree, starting at $370$, the first support is strictly smaller than $2^{d^2/2}$ and the second strictly larger. The radii of the complete series tend to $1/\rho$ and $1/\varphi$, respectively. Thus the degree and even the first $d$ nonconstant support coefficients together cannot decide the square-root test on all high-degree inputs. This obstruction concerns inference from a width prefix. A cutoff obtained from independent arithmetic estimates on the degree tail is a separate possibility.

## A common degree in Salem's construction

Use $A=X^3-X-1$ and $B=X^2-X-1$ with positive roots $\rho$ and $\varphi$. Each polynomial has just one root outside the closed unit disk. For $A$ the other two roots are complex conjugates with product $1/\rho$, and for $B$ the other root is $-1/\varphi$. For either seed $E$ put $`E^*(X)=X^{\deg E}E(1/X)`$ and $`H_m^E=X^mE-E^*`$. These are the minus-sign polynomials of Salem's construction. [Salem, *Power series with integral coefficients*, §6](https://doi.org/10.1215/S0012-7094-45-01213-0)

For $0\le c<1$, Rouché's theorem on the unit circle shows that $`X^mE-cE^*`$ has exactly one exterior root, counting multiplicity. The limit at $c=1$ has at most one strictly exterior root. For all $m\ge369$ the plastic host has opposite signs at $5/4$ and $\rho$, and the golden host has opposite signs at $3/2$ and $\varphi$. At the Pisot root $\theta$ the host equals $`-E^*(\theta)>0`$. At the left endpoint the negative term $X^mE$ already dominates at $m=369$ and increases in absolute value thereafter. The unique exterior root approaches $\theta$, since the same dominance holds eventually at every fixed point just below $\theta$. The host is monic, has constant term $-1$, and is anti-reciprocal. By Kronecker's theorem each noncyclotomic irreducible factor must contain an exterior root. There is exactly one such factor, occurring once. Its unit constant term forces it also to contain the unique interior root, the reciprocal of the exterior one.

To fix its degree exactly, let $q$ be the order of a root of unity $\xi$ of $H_m^E$. The point $(\xi,\xi^m)$ belongs to the curve $`YE(X)-E^*(X)=0`$. This polynomial is irreducible in the Laurent polynomial ring, since it is linear in $Y$ and $`E,E^*`$ are coprime. It has more than two terms and its Newton polygon is the rectangle of area $\deg E$. The torsion-point theorem of Beukers and Smyth bounds the number of cyclotomic points by $22\deg E$. The conjugates of $\xi$ alone give $\phi(q)$ distinct points. Thus $\phi(q)\le22\deg E$ and $q\le2(22\deg E)^2$, using $\phi(q)^2\ge q/2$ from the prime-power formula. [Beukers and Smyth, *Cyclotomic points on curves*, §4](https://webhomes.maths.ed.ac.uk/~chris/preprints/beukers_smyth.pdf#page=7)

The complete lists of pairs $(q,m\bmod q)$ for the two seeds are

| Seed | Pairs |
| --- | --- |
| $A$ | $(1,0),(2,1),(3,1),(5,2),(8,3),(12,4),(18,5),(30,6)$ |
| $B$ | $(1,0),(2,0),(3,1),(6,2),(12,3)$ |

For $m=360t+9$ only the factors $X-1,X+1$ survive for $A$ and only $X-1$ for $B$. Their simplicity follows by evaluating the derivative at each such root $z$. Its term $mz^{m-1}E(z)$ has magnitude at least $m$, whereas $`|z^mE'(z)-(E^*)'(z)|\le8`$. The Salem minimal polynomials are therefore $H_m^A/(X^2-1)$ and $H_m^B/(X-1)$, both of degree $m+1$. They are reciprocal. Their coefficients have absolute values at most $2^{d+1}$ by the elementary symmetric bounds and $M<2$. If a quotient of distinct conjugates were a root of unity, a Galois automorphism sending its numerator to the unique exterior conjugate would produce a second conjugate of the same modulus. Thus the units also satisfy the quotient condition in the determinant problem.

## Growth at a common index

At widths $n\le d$ a collision would give a nonzero polynomial of degree less than $d$ vanishing at the unit. For larger widths, let $1<x<2$ be a Salem number of degree $d$ and put $L_n=(x^n-1)/(x-1)$. The real subset sums range from $0$ to $L_n$. Their largest consecutive gap is at most one. Indeed adjoining $x^j$ takes the union of the previous set and its translate, and the gap between the two spans is at most $x^j-L_j\le1$. Conversely, two distinct sums differ by a nonzero signed polynomial value of nonzero integer norm. At every conjugate other than $x$ that value has magnitude at most $n$, hence at $x$ its magnitude is at least $n^{-(d-1)}$. We obtain

```math
                      1+L_n\le Y_n(x)\le1+n^{d-1}L_n.
```

For fixed $x$ this gives the series radius $1/x$ by the root test. For the two families, $5/4<x<5/3$ uniformly, so at $n=d^2$ it gives $n^{-1}\ln Y_n(x)=\ln x+O((\ln d)/d)$. The determinant ratio $R_{d^2}=\Delta_{d^2}/\Delta_{d^2-1}$ at the same degree also converges to $\rho^2$ for the first family and $\varphi^2$ for the second, by its finite error bound. The identical initial coefficients above belong to the subset-sum series. [Degree-squared determinant estimate](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

For the strict support comparisons throughout the progression, the golden root exceeds $3/2$ and $1+L_n>x^n$ for $1<x<2$. At the plastic root $a_d<4/3$ and $a_d-1>1/4$, so $Y_n(a_d)<5n^{d-1}(4/3)^n$. At $n=d^2$ this gives a normalized logarithm at most $\ln(4/3)+2\ln d/d+(\ln5)/d^2$. The bound decreases for $d\ge370$ and the check below puts it strictly below $(\ln2)/2$ at $370$.

## Exact checks in PARI/GP

The order computation tests $`X^kE=E^*`$ in the quotient by each eligible cyclotomic polynomial. The remaining checks verify irreducibility at $m=369$, both root brackets and the support and determinant bounds at $n=370^2$. The upper support bound uses $L_n<4(4/3)^n$. For the golden family both lower bounds follow from $b_{370}>3/2>\sqrt2$.

```gp
torsionorders(E)={
  my(d=poldegree(E), result=List());
  for(q=1, 2*(22*d)^2,
    if(eulerphi(q)<=22*d,
      my(f=polcyclo(q), z=Mod(x,f), e=Mod(E,f), target=Mod(polrecip(E),f));
      for(k=0, q-1, if(e*z^k==target, listput(result,[q,k]); break))));
  Vec(result)
}
A=x^3-x-1; B=x^2-x-1;
if(torsionorders(A)!=[[1,0],[2,1],[3,1],[5,2],[8,3],[12,4],[18,5],[30,6]],error("plastic orders"));
if(torsionorders(B)!=[[1,0],[2,0],[3,1],[6,2],[12,3]],error("golden orders"));
m=369; d=m+1; n=d^2; F=x^m*A-polrecip(A); G=x^m*B-polrecip(B);
P=F/(x^2-1); Q=G/(x-1);
if(poldegree(P)!=d || poldegree(Q)!=d || !polisirreducible(P) || !polisirreducible(Q),error("degrees or factors"));
if(!(subst(F,x,5/4)<0 && subst(F,x,4/3)>0 && subst(G,x,3/2)<0 && subst(G,x,5/3)>0),error("root brackets"));
if(5*d^(2*d)*4^n>=3^n*2^(n/2),error("square-root support upper bound"));
if(4^(2*(n+d-1))*(n+d)^d>=3^(2*(n+d-1))*2^n,error("determinant upper bound"));
```
