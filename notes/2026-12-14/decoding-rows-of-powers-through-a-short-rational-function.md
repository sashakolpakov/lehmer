# Decoding rows of powers through a short rational function

Let $P$ be the monic irreducible polynomial of a nontorsion algebraic unit $\alpha$, of degree $d\ge2$. Put $H=\ln M(P)$, $`D=|\mathop{\mathrm{disc}}P|^{1/d}`$ and $q=\max(0,\ln(d/D))$. The discriminant here is that of the integral power basis. Two sufficient conditions for positive fractions are

* If $\alpha^d=B(\alpha)/C(\alpha)$ for rational polynomials of degrees at most $d/[256(1+q)]$, then $H>1/1000$.
* If $D/d\ge e^{-1/500}$, then $H>1/10000$. This holds whether or not every prime power of the mark preserves the degree.

At a marked prime prefix either bound gives a fraction at least $0.67/\lceil\ln23/(2H)\rceil$ with distinct subset sums. The second condition, for example, gives more than one site in 24,000. The first condition permits arbitrary rational coefficients, a growing number of terms, and $D/d$ tending to zero. The second follows from a determinant bound that produces the first type of rational equation. Neither condition requires a polynomial gcd over a finite field. Matveev's refinement of Dobrowolski gives a discriminant-dependent measure bound under the hypothesis $\deg(\alpha^p)=d$ for every prime $p$. [Matveev's theorem](https://www.mathnet.ru/eng/mzm1729) · [Selection at the original prime](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

## A grid of genuinely independent binary choices

Assume a relation $\alpha^d=B(\alpha)/C(\alpha)$ of maximum degree $t$ with $2t<d$. Reduce $B/C$ in $\mathbb Q(X)$ first. Nonreciprocal $P$ already has $M(P)$ at least the plastic number by Smyth, so take $P$ reciprocal. Evaluating the relation at $\alpha^{-1}$ shows that

```math
                 B(X)B(1/X)=C(X)C(1/X).
```

Indeed, after subtraction and multiplication by $X^t$ the difference is a polynomial of degree at most $2t$ vanishing at $\alpha$. If $C$ is a monomial, so is $B$ by comparison of the extreme exponents, giving $\alpha^d=\pm\alpha^h$ with $|h|\le t$. This would make $\alpha$ torsion. Consequently $C$ has an irreducible factor $U$ over $\mathbb Q$ different from $X$. Such a factor must be nonreciprocal. Otherwise it also divides $B$ by the displayed identity in the Laurent polynomial ring and reciprocal symmetry, contradicting coprimality.

At a root of $U$, retain a set $I$ of at least $\theta m$ dissociated powers in the first $m$ positions, with $\theta=67/600$. If the root is not an algebraic unit, every position passes since an integer signed zero would give a monic polynomial with unit constant after translation. If the root is an algebraic unit, Smyth gives $M(U)\ge\rho>13/10$, where $\rho^3=\rho+1$. As $(13/10)^{12}>23$, the all-signature selection bound gives the stated fraction. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [All-signature selection](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

For every integer $L\ge1$ and $m\ge1$ with $m+(L-1)t\le d$, the $K=L|I|$ sites

```math
                    jd+i,\qquad 0\le j\lt L,\quad i\in I
```

are dissociated at $\alpha$. Indeed a signed collision gives row polynomials $F_j$ supported in $I$. After multiplying by $C(\alpha)^{L-1}$ it gives a zero at $\alpha$ of the polynomial $\sum_{j=0}^{L-1}F_j B^j C^{L-1-j}$. Its degree is below $d$, hence it vanishes identically. Reduction modulo $U$ shows $U\mid F_{L-1}$ since $U\nmid B$. The choice of $I$ forces $F_{L-1}=0$. Cancel $C$ and successively recover every remaining row. This constructs one dissociated selection on the whole grid.

## A bound with the full discriminant deficit

Write $z=K/d$ and take independent fair bits on the selected sites. In the integral power basis the endpoint has discrete entropy $K\ln 2$ by dissociation. In Minkowski coordinates for each conjugate $w$, the coordinate variance is at most $(K/4)\max(1,|w|)^{2(Ld-1)}$. Smoothing by centered independent uniform noise in the fundamental parallelepiped of $1,\alpha,\ldots,\alpha^{d-1}$ adds at most $(d/12)\max(1,|w|)^{2(Ld-1)}$ to this variance. The translates for distinct endpoints are disjoint up to boundaries. Bounding the smoothed differential entropy by a Gaussian in each coordinate and subtracting the log cell volume gives

```math
         z\ln2\ \le\ L H+\tfrac12\ln\big(\pi e(z+1/3)d/D\big).       \tag{1}
```

The real-coordinate cell volume is $`|\mathop{\mathrm{disc}}P|^{1/2}/2^{r_2}`$ for $r_2$ complex pairs, and $r_2\le d/2$. This accounts for the factor in (1). [Detailed power-basis smoothing bound](how-long-the-shortest-return-can-be-at-small-dissociated-density.md#counting-one-sparse-layer)

Suppose $t\le d/[256(1+q)]$. Take $L=\lceil 128(1+q)\rceil$ and $m=d-(L-1)t>d/2$. Put $v=1+q\ge1$. Then $z\ge(67/600)64v>7v$ and $L\le129v$. If $H\le1/1000$, (1) implies

```math
           z\ln2-\tfrac12\ln\big(\pi e(z+1/3)\big)\le0.629v .
```

The left side is increasing for $z\ge7v$. At $z=7v$ it exceeds $(14/3)v-(\ln 66+\ln v)/2>0.629v$, since $\pi e<9$, $\ln2>2/3$, $\ln66<5$ and $\ln v\le v-1$. This proves the first sufficient condition. In particular a single equation with $t\le d/[256(1+\ln d)]$ suffices in every discriminant range.

## Finding the rational equation in the power basis

Let $A$ be multiplication by $\alpha$ in the integral power basis. For $1\le s<d$ evaluate the two blocks of columns $I_d,A^s$ at all conjugates by left multiplication by their common Vandermonde matrix. Each of the $d$ row norms is at most $\sqrt{2d}\max(1,|\alpha_i|)^{d+s-1}$. The Gram determinant and Hadamard's inequality give

```math
 \ln\det(I_d+A^s(A^s)^{\mathsf T})-d\ln 2
                \le E=d\ln(d/D)+2(d+s-1)H .                       \tag{2}
```

For $S=(A^s)^{\mathsf T}A^s$, positive definite and integral of determinant one, let $`u=\mathop{\mathrm{rank}}(S-I_d)`$. Then

```math
 \ln\det(I_d+S)-d\ln2\ge (u/2)\ln(5/4).
```

For $u>0$ the product of the nonzero eigenvalues of $S-I_d$ is a nonzero integer, as a coefficient of its characteristic polynomial. The product of the corresponding positive eigenvalues $\lambda$ of $S$ is one. Hence the geometric mean of $(\lambda-1)^2/(4\lambda)$ is at least $1/4$. The identity $(1+\lambda)^2/(4\lambda)=1+(\lambda-1)^2/(4\lambda)$ and convexity of $y\mapsto\ln(1+e^y)$ prove the bound. For $u=0$ it is equality. The constant is attained, for example, by the Gram matrix of the two-by-two integral shear with a single off-diagonal one. [Related singular values for two full bases](../../research/lehmer-mahler-measure/how-the-outer-factor-controls-adjacent-windows-of-the-original-recurrence.md)

Partition output rows after $s$ and input columns after $d-s$. The shift on the first $d-s$ basis vectors gives

```math
 A^s=\begin{pmatrix}0&U\\ I_{d-s}&V\end{pmatrix},\qquad
 S-I_d=\begin{pmatrix}0&V\\ V^{\mathsf T}&U^{\mathsf T}U+V^{\mathsf T}V-I_s\end{pmatrix}.
```

If $`r=\mathop{\mathrm{rank}} V`$, then $u\ge2r$, by taking the rows and columns of an invertible $r$-minor of the off-diagonal block on each side. Thus $r\ln(5/4)\le E$. If $E<s\ln(5/4)$, choose a nonzero integral vector $v$ in $\ker V$. Its coefficients define a polynomial $C$ of degree below $s$, and the vector $Uv$ gives $B$ of degree below $s$ satisfying $\alpha^d C(\alpha)=B(\alpha)$. Both are nonzero because $A^s$ is invertible and their degrees are below $d$.

Suppose now $D/d\ge e^{-1/500}$ and $H\le1/10000$. Set $s=\lceil d/96\rceil<d$. In (2) we have $E/d\le1/500+2(1+1/96)/10000<\ln(5/4)/96$, using $\ln(5/4)\ge7/32$. The reduced rational equation therefore has $t\le s-1<d/96$. Use $L=48$, $m=d-47t>49d/96$, and obtain $z\ge(67/600)48(49/96)>2.7$. Inequality (1) would give

```math
       z\ln2-\tfrac12\ln\big(\pi e(z+1/3)\big)\le48/10000+1/1000.
```

Its left side is increasing from $z=2.7$ and exceeds $1.8-(\ln28)/2>0.05$ there. This contradiction gives the stated lower bound. Nontorsion inputs with smaller discriminant and larger rational degree remain open.

For a degree-ten example the grid identity comes from $X^{10}(X^3-X-1)=1-X^2-X^3$ at a zero of $P=X^{10}-X^8-X^5-X^2+1$. On three rows, all nine sites with column indices zero, one and two give distinct subset sums. The next column on both of the first two rows carries the stated signed relation.

~~~gp
P=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1; d=poldegree(P); A=matrix(d,d,i,j,if(j<d,i==j+1,-polcoef(P,i-1)));
for(s=1,d-1,my(T=A^s,V=vecextract(T,Str(s+1,"..",d),Str(d-s+1,"..",d)),r=matrank(V),S=T~*T,u=matrank(S-matid(d)));if(u<2*r || (matdet(matid(d)+S)/2^d)^2<(5/4)^u,error("integral Gram bound")));
rho=x^3-x-1; B=1-x^2-x^3; P=x^10-x^8-x^5-x^2+1; d=10; if(!polisirreducible(P)||lift(Mod(x^10*rho-B,P))!=0,error("native grid equation")); L=3; m=4; words=List();
for(mask=0,2^(L*m)-1,my(F=sum(j=0,L-1,sum(i=0,m-1,bittest(mask,j*m+i)*x^i)*B^j*rho^(L-1-j)));listput(words,F));
if(lift(Mod(x^3,rho))!=x+1||#Set(Vec(words))>=2^(L*m),error("unfiltered block check"));
words=List(); sites=[0,1,2]; for(mask=0,2^(L*#sites)-1,my(F=sum(j=0,L-1,sum(i=1,#sites,bittest(mask,j*#sites+i-1)*x^sites[i])*B^j*rho^(L-1-j)));listput(words,F));
if(#Set(Vec(words))!=2^(L*#sites)||2+(L-1)*3>=d||#Set(vector(2^(L*#sites),h,lift(Mod(sum(j=0,L-1,sum(i=1,#sites,bittest(h-1,j*#sites+i-1)*x^(j*d+sites[i]))),P))))!=2^(L*#sites),error("three rows decoded modulo the denominator"));
~~~
