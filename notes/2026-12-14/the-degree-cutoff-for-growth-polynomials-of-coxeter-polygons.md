# The degree cutoff for growth polynomials of compact hyperbolic Coxeter polygons

For each compact hyperbolic Coxeter polygon take the minimal polynomial $P$ of its growth rate with respect to reflections in its sides. Count each distinct polynomial once. Write $d=\deg P$ and $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$, with $\Delta_k$ the coefficient Gram determinant of $P,XP,\ldots,X^{k-1}P$. Let $\rho$ be the real root of $A=X^3-X-1$. Define the degree series

```math
 C_T(z)=\sum_{P\, :\, R(P)\le T^2} z^{\deg P}.
```

At the critical threshold, **$`C_\rho(z)=3z^{10}`$**. For every $1<T<\rho$ it suffices to test those same three decics. For every $\rho<T\le4/3$ the coefficients are eventually periodic with period 360 and their sum through degree $D$ is $D+O_T(1)$. Thus $\rho$ is the exact transition from a finite degree list to an infinite one in this family.

The determinant approaches the threshold from above along the accumulating triangle family. If $P_n$ comes from $(2,3,n)$ and $d=\deg P_n$, then
```math
 \frac{R(P_n)}{\rho^2}=1+\frac1d+O(d^{-2}).
 \tag{1}
```
The largest degree in this family with $R(P_n)>\rho^2(1+\epsilon)$ is $\epsilon^{-1}+O(1)$ as $\epsilon\downarrow0$.

## Which polygons can contribute

For a polygon with corner labels $p_1,\ldots,p_k\ge2$, put $[m]_t=1+t+\cdots+t^{m-1}$. After clearing the factors $[p_i]_t$, the function
```math
 f(t)=t+1-k+\sum_{i=1}^k\frac1{[p_i]_t}
```
gives the growth denominator up to cyclotomic factors. Hyperbolicity gives $f(1)<0$. The denominator has just one root $\tau>1$ there, and $M(P)=\tau$. Consequently $f(t)<0$ for $t>1$ implies $\tau>t$. Also $R(P)\ge M(P)^2$. [Cannon–Wagreich, Floyd–Plotnick and Parry's formula, in Ghate and Hironaka, Theorem 14](https://www.math.fsu.edu/~hironaka/papers/salem.pdf#page=18) · [Variational formula for the Gram ratio](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Increasing a label strictly decreases $f(t)$ for $t>1$. Adding a label decreases it by $1-1/[p]_t>0$. For $k\ge5$ it suffices to test five labels equal to two. For $k=4$ at least one label is at least three. A sorted hyperbolic triangle outside $(2,3,n)$ and $(2,4,5)$ dominates one of $(3,3,4),(2,5,5),(2,4,6)$ coordinatewise. At $t=4/3$ the five respective evaluations are
```math
 -11/21,\qquad -107/777,\qquad
 -503/19425,\qquad -503/16401,\qquad -2939/252525 .
```
This excludes all of them at once at every $T\le4/3$.

Let $`A^*(X)=1-X^2-X^3`$. Clearing denominators for $(2,3,n)$, $n\ge7$, gives
```math
 E_{n+3}(X)=\frac{X^{n+1}A(X)-A^*(X)}{X-1}.
```
At $(2,4,5)$ the cleared polynomial is $(X+1)(X^8-X^5-X^4-X^3+1)$. Its octic is already the growth factor for $(2,3,10)$. Thus each contributing factor comes from the single sequence $P_n$. The exterior roots $\tau_n$ are distinct, since two different values of $n$ at the same root $t>1$ would force $`A(t)=A^*(t)=0`$.

For $n+1\ge40$ the recorded plastic-seed estimate gives $0<\rho-\tau_n<(13/10)^{-(n+1)}$ and $R(P_n)>\rho^2$. One can see the last conclusion from a single unit-circle root of $P_n$, which gives $R(P_n)\ge\tau_n^2(1+1/(d^2+d-1))$. The exponential error is smaller than this correction. For $8\le n+1<40$ exact integer Gram comparisons leave $n=7,8,9$, all of degree ten. Their polynomials are respectively
```math
 \begin{split}
 &X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1,
 \\ &X^{10}-X^7-X^5-X^3+1,
 \\ &X^{10}-X^8-X^5-X^2+1 .
 \end{split}
```
This proves the exact degree polynomial, including equality in the test. [Plastic-seed estimates and exact finite determinant census](the-critical-determinant-degree-cutoff-for-pisot-shifts.md#the-plastic-seed-at-the-endpoint)

In particular $C_{6/5}=0$ and $C_{61/50}=z^{10}$. The following exact comparisons use $x(x-1)^2=1$ at $x=\rho^2$, with the left side increasing for $x>1$.

```gp
den(p)={my(k=#p,b=vector(k,i,(x^p[i]-1)/(x-1)));prod(i=1,k,b[i])*(x+1-k)+sum(i=1,k,prod(j=1,k,if(j==i,1,b[j])))};
screen(p,t)=t+1-#p+sum(i=1,#p,(t-1)/(t^p[i]-1));
gram(P)={my(d=poldegree(P),k=d^2,Z=P*polrecip(P),G=matrix(k,k,i,j,polcoef(Z,d+abs(i-j))));matdet(G)/matdet(G[1..k-1,1..k-1])};
{
  bounds=[[2,2,2,2,2],[2,2,2,3],[3,3,4],[2,5,5],[2,4,6]];
  if(apply(p->screen(p,4/3),bounds)!=[-11/21,-107/777,-503/19425,-503/16401,-2939/252525],error("polygon bounds"));
  A=x^3-x-1; B=polrecip(A); octic=x^8-x^5-x^4-x^3+1;
  if(den([2,4,5])!=(x+1)*octic || den([2,3,10])!=(x+1)*(x^4+1)*octic,error("octic"));
  for(n=7,38,if((x-1)*den([2,3,n])!=x^(n+1)*A-B,error("triangle")));
  for(n=7,9,v=factor(den([2,3,n]))[,1];
    for(i=1,#v,P=v[i];if(poliscyclo(P),next);
      R=gram(P);
      if(poldegree(P)!=10 || R*(R-1)^2>1 || R<=36/25 || ((R<=(61/50)^2)!=(n==7)),error("decic"))));
}
```

## The first-order determinant correction

Gross, Hironaka and McMullen prove that $d=n+O(1)$, all roots are simple, and $d(n+360)=d(n)+360$ for $d(n)=\deg P_n$. [Theorem 1.1 and Corollaries 1.2–1.3](https://people.math.harvard.edu/~ctm/papers/home/text/papers/en/en.pdf#page=2)

The $r=d-2$ roots $\zeta_j$ of $P_n$ on the circle have circular angular separation at least $c/d$ for some $c>0$. Indeed they solve $`z^{n+1}=A^*(z)/A(z)`$. The right-hand side is smooth and unimodular on the circle, with bounded angular derivative of its argument. Subtract a lifted argument from $(n+1)\theta$. For large $n$ the difference is strictly increasing with derivative at most $n+O(1)$. Between two consecutive solutions on the lifted line it increases by $2\pi$, proving the bound, including across the end of a full turn. Deleting the cyclotomic solutions preserves the lower bound.

Reflect the root $\tau_n$ into the unit disk. The resulting monic polynomial $P_0$ has the same compact roots and a double root $b=1/\tau_n$. On the circle $|P|=\tau_n |P_0|$. Put $W=d^2+d$. In coefficient space on indices $0,\ldots,W-1$, the multiples of $P_0$ are the common kernel of evaluation at the compact roots and of evaluation and differentiation at $b$. If $h$ is the last diagonal entry of the orthogonal projection onto the span of these evaluation vectors, the least squared norm of a monic multiple is $1/(1-h)$. Indeed the projection of the last coordinate vector onto the kernel represents its last-coordinate functional and has squared norm $1-h$. Parseval and projection of the last shift in the original Gram matrix give
```math
 R(P_n)=\tau_n^2/(1-h).
```

First keep just the compact evaluation vectors. Their Gram matrix $G$ satisfies $`\|G-WI\|=O(d)`$. To see this, put $L=d$ and convolve the uniform probability on the integers $[-L,L]$ with each of the indicators of $[-L,W-1+L]$ and $[L,W-1-L]$. The first weight is pointwise above the indicator of $[0,W-1]$ and the second is below it. Thus their weighted Gram matrices, formed on the full integer line at the same unit-circle nodes, bound $G$ on either side as quadratic forms. Their diagonal entries are $W+2L$ and $W-2L$. At angular difference $t$ the off-diagonal entries are products of two geometric series divided by $2L+1$, so their absolute values are at most $4/((2L+1)|1-e^{it}|^2)$. Ordered in either direction around the circle out to angular distance $\pi$, the $`j`$th point is at distance at least $cj/d$. Hence the off-diagonal absolute row sums are $O((d^2/L)\sum_{j\ge1}j^{-2})=O(d)$ for both matrices, which gives the claim. The vector $v$ of evaluations of the last monomial has $`\|v\|^2=r`$. The compact part of the projection has last diagonal
```math
 h_c=v^*G^{-1}v=\frac{d-2}{W}\bigl(1+O(d/W)\bigr).
```

To add the two remaining vectors, their entries at site $j$ are $b^j$ and $jb^{j-1}$ (the derivative entry at zero is zero). For large $n$, $b$ is bounded above by a fixed $b_0<1$. Both vectors have uniformly bounded one-norm. Their $2\times2$ Gram matrix $B$ is uniformly bounded below by a positive multiple of the identity, already from sites zero and one. The matrix $U$ of their inner products with the compact vectors has norm $O(\sqrt d)$ since every entry is bounded. After projecting off the compact vectors the remaining Gram matrix is $`B-U^*G^{-1}U`$, still bounded below, since the subtracted term has norm $O(d/W)$. The last-coordinate readings of these two residual vectors have norm $O(Wb_0^{W-2}+d/W)$, using $`\|U^*G^{-1}v\|=O(d/W)`$. Their contribution to $h$ is therefore $O(d^2/W^2)$. It follows that $h=1/d+O(d^{-2})$. The exponential estimate for $\rho-\tau_n$ now proves (1).

For the inverse estimate put $y=1/\epsilon$. Formula (1) puts all sufficiently large attained degrees below $y-C$ on the side $R>\rho^2(1+\epsilon)$, and all above $y+C$ on the other side, for a suitable fixed $C$. This follows by bounding the error by a fixed multiple of $1/d^2$ and inverting the two resulting eventually decreasing bounds. Since $d(n)=n+O(1)$, there is an attained degree within bounded distance below $y-C$. This proves the stated estimate for the last failing degree.

## What the same estimate gives for other Salem polynomials

Fix $c>0$. For **any** degree $d$ Salem minimal polynomial whose $d-2$ compact conjugates have pairwise circular angular distance at least $c/d$, one has, uniformly,
```math
                  R(P)=M(P)^2\bigl(1+1/d+O_c(d^{-2})\bigr).
                  \tag{2}
```
Here the exterior conjugate may approach one. In particular, for a fixed threshold $T>1$ and fixed $\delta>0$, only bounded degrees in this class can satisfy both $R(P)\le T^2$ and $M(P)\ge T(1-(1/2-\delta)/d)$. Expanding (2) shows the positive excess is at least $(2\delta+o(1))/d$ relative to $T^2$. If instead $M(P)\le T(1-(1/2+\delta)/d)$, the comparison reverses in large degree. Taking the inverse square root in (2) locates the transition at $M(P)/T=1-1/(2d)+O_c(d^{-2})$.

To justify uniformity put $b=1/M(P)$. Voutier's explicit bound gives $-\log b\ge 1/(4(\log d)^3)$ for sufficiently large $d$, hence $1-b\gg(\log d)^{-3}$. Take an orthonormal basis of the two interior evaluation vectors' span on the $W$ sites. Each basis vector has the form $y_j=u b^j+vjb^{j-1}$. Its first two entries give $|u|\le1$ and $|v|\le2$. Uniformly in $P$, the one-norm on sites $j\ge d$ is smaller than any fixed negative power of $d$ for sufficiently large $d$, by summing the two geometric tails using the bound on $b$. [Voutier, height bound](https://arxiv.org/abs/1211.3110)

On the first $d$ sites the compact evaluation matrix has operator norm $O_c(\sqrt d)$. Indeed the upper weighted Gram bound above applies to a window of length $d$ with $L=d$, giving a diagonal of $3d$ and absolute off-diagonal row sums $O_c(d)$. Thus sampling each normalized $y$ at all compact nodes costs $O_c(\sqrt d)$ in two-norm, including its negligible tail. The cross Gram matrix with the orthonormal pair now has norm $O_c(\sqrt d)$ and their own Gram matrix is the identity. Their last entries are negligible. The projection argument therefore again gives $h-h_c=O_c(d^2/W^2)$, proving (2).

## The degree series above the transition

For $\rho<T\le4/3$, (1) admits all sufficiently large $n$. The series differs by a finite polynomial from
```math
 \frac{\sum_{n=7}^{366}z^{d(n)}}{1-z^{360}} .
```
The precise finite correction can be computed for any specified algebraic $T$ in this interval. For example, choose $d_0\ge8$ with $(\log d_0+1)/d_0<\log(T/\rho)$. For $d\ge d_0$ the monotone error bound $\tfrac12\log R(P_n)-\log\tau_n\le(\log d+1)/d$ follows from the general Gram inequality and $\tau_n<\rho$. The degree formula gives $n\le d+12$, leaving only finitely many $n$ to test. The numerator has 360 terms counted with multiplicity, so the eventual coefficients have mean one and the cumulative count is $D+O_T(1)$. [Uniform finite Gram error](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [Cyclotomic degree formula](../../research/lehmer-mahler-measure/how-often-the-degree-count-grows-at-the-plastic-number.md#a-salem-unit-for-each-of-the-required-degrees)

The unrestricted determinant list includes polynomials outside these growth denominators. Kellerhals and Liechti exhibit Salem numbers outside even the larger class of cocompact hyperbolic Coxeter growth rates. To cut off the unrestricted tail one still needs an estimate for the exceptional degrees across that full list. [Kellerhals and Liechti, Theorem 1](https://arxiv.org/pdf/2008.10965#page=2) · [An exact moment criterion for the full list](reading-the-last-exceptional-degree-from-derivatives-at-one-point.md)
