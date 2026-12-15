# A degree cutoff from the gaps between four coplanar powers

Let $P$ be an admissible polynomial for the determinant test: a monic irreducible reciprocal integer polynomial of degree $d\ge8$, with nontorsion roots and no torsion quotient between distinct roots. Suppose four distinct powers of a root $\alpha$ lie in a rational affine plane in $\mathbb Q(\alpha)$. Pair the four sites and write the two positive gaps as $gm,gn$, with $m>n\ge1$ and $\gcd(m,n)=1$. The locations of the pairs, their common stride $g$, and the rational affine coefficients are unrestricted. Then

```math
                                 d\le 2(m-1).                              \tag{1}
```

Thus for $m\le K$ the degree generating series for this class at any fixed rational determinant threshold is a computable polynomial of degree at most $2K-2$. **At threshold $36/25$ the polynomial is identically zero for $K\le28$.** Through degree 54 the bounded-measure census leaves only the two Salem polynomials of degrees ten and eighteen and their reflections at $M\le6/5$. Each has $\Delta_{d^2}/\Delta_{d^2-1}>36/25$, while the Gram ratio is at least $M(P)^2$ for every input. Earlier bounds for nonreciprocal quadrinomials depend on coefficient height. Here the observed gaps alone bound the degree, including for reciprocal or antireciprocal hosts. [Census and exact determinants](a-degree-cutoff-from-the-spectrum-of-an-integral-symmetric-matrix.md) · [Coefficient-height bound](../../research/lehmer-mahler-measure/a-degree-bound-in-the-coefficient-height-for-reciprocal-factors-of-quadrinomials.md)

For a **positive Salem number** there is a cutoff even if neither reduced gap is bounded. For each fixed $\delta>0$, any gap ratio $m/n\ge1+\delta$ gives a computable bound on $d$ depending only on $\delta$. At $m/n\ge11/10$ one has $d\le54$, and at $m/n\ge6/5$ one has $d\le26$. The determinant series counting failures at $36/25$ is zero throughout the first range. The proof uses the discriminant of a single power trace and exact coefficient comparisons.

## Three identities from a single affine relation

Let $j_i$ be the four exponents and choose $c_i\in\mathbb Q$ with $\sum c_i=\sum c_i\alpha^{j_i}=0$, not all zero. Every three distinct powers are affinely independent: use the embeddings $\alpha\mapsto\alpha,\alpha^{-1}$ and the hyperbola $(u,1/u)$. Thus each $c_i\ne0$. Write $C_k(Z+Z^{-1})=Z^k+Z^{-k}$ and $D_h=\alpha^h+\alpha^{-h}-2$. For each of the three partitions $ij\mid kl$ the signed pair sums at $\alpha$ are negatives of each other, and likewise at $\alpha^{-1}$. Multiply the two equalities and subtract $(c_i+c_j)^2=(c_k+c_l)^2$. This gives

```math
                   c_i c_j D_{|j_i-j_j|}=c_k c_l D_{|j_k-j_l|}.           \tag{2}
```

In particular $R=D_{gm}/D_{gn}$ is nonzero and rational. Put $y=\alpha^g+\alpha^{-g}$ and $B_k(Y)=(C_k(Y)-2)/(Y-2)$. Then $B_m(y)=R B_n(y)$. The polynomial on the left after subtraction is nonzero of degree $m-1$. Since $\mathbb Q(\alpha^g)=\mathbb Q(\alpha)$ by admissibility and $\alpha^g$ satisfies a quadratic over $\mathbb Q(y)$, (1) follows. Without power stability this bounds the **stable degree**, the least degree among positive powers. The product of each torsion-quotient class of conjugates gives a noncyclotomic unit of that stable degree with exactly the original measure. For example $m=2$ forces measure at least the golden ratio and ordinary log subset-sum rate at least $(1-((1+\sqrt5)/2)^{-2})/2>0.30$. [Class products and the native binary bound](testing-binary-growth-when-every-dilated-interval-meets-at-most-four-powers.md#retaining-every-failed-exponent)

If $m,n$ are odd, each $B_k$ in this calculation is a square: for $k=2b+1$ its square root is $1+\sum_{i=1}^b C_i(Y)$. Hence $\sqrt R\in\mathbb Q(y)$. If $c_1c_2c_3c_4$ is a rational square, then $R$ is a rational square by (2). This also holds automatically when $[\mathbb Q(y):\mathbb Q]$ is odd. Taking the appropriate sign of the square root gives **$`d\le m-1`$**. The zero generating polynomial at $36/25$ thus holds through $m=55$ under these hypotheses.

This last degree bound is attained at every odd prime $m\ge5$. Put $b=(m-1)/2$ and $P_m(T)=\sum_{i=0}^{2b}T^i-2mT^b$. The shift $P_m(T+1)$ is Eisenstein at $m$, since the geometric sum reduces to $(T-1)^{m-1}$ modulo $m$ and $P_m(1)=-m$. At some real $z>1$ one has $\sum_{i=-b}^b z^i=2m$. Equality in the triangle inequality on $|T|=z$ forces $T=z$, since the terms with exponents zero and one must have the same argument. Thus the conjugate $z$ is unique on its modulus circle and no two distinct conjugates have torsion quotient. Finally $(T-1)P_m=T^m-1-2m(T^{b+1}-T^b)$ gives the coplanar powers, gap ratio $m:1$, square coefficient product and degree $m-1$. For the degree-at-least-eight test take $m\ge11$.

## An unrestricted gap ratio at a Salem number

Let $\lambda>1$ be Salem, put $t=m/n>1$, $y=\lambda^{gn}$ and $l=d/2-1$. The ratio in (2) satisfies

```math
 \sqrt R=\frac{\sinh(t\log(y)/2)}{\sinh(\log(y)/2)}
             >\max(t,y^{(t-1)/2}).
```

The first inequality uses strict convexity of the hyperbolic sine on the positive axis, the second its exponential formula. If $\zeta$ is a compact conjugate of $\lambda$, the same rational quotient gives $|\zeta^{gn}-1|^2=|\zeta^{gm}-1|^2/R\le4/R$. Thus all $l$ compact conjugates of the trace $y+1/y$ lie in $[2-4/R,2]$. Its degree is $l+1$, since distinct conjugates of a Salem number have nontorsion quotient and the trace identifies precisely the inverse pairs.

The Vandermonde on this compact interval is at most $l^{l/2}2^{l-1}R^{-l(l-1)/2}$, by using monic Chebyshev columns and Hadamard's inequality. Each difference from the exterior trace is bounded by $y+1/y-2+4/R\le y\max(1,4/R)$. The full Vandermonde has absolute value at least $(l+1)^{l+1}/(l+1)!\ge2^l$ by Minkowski's discriminant bound for totally real fields. Consequently

```math
 1\le \max(1,4/t^2)\sqrt l\,R^{1/(t-1)-(l-1)/2},
 \qquad (l-1)\log t<2+\log(4\sqrt l).                              \tag{3}
```

For the second inequality, if the exponent of $R$ is negative, use $R>t^2$ and $\log t<t-1$. If it is nonnegative the conclusion follows from $(l-1)\le2/(t-1)$. Formula (3) gives the effective cutoff for $t\ge1+\delta$ by elementary comparison of linear and logarithmic growth. For $t\ge6/5$ and $l\ge26$ the first upper bound is strictly below $`(25/9)\sqrt l\,(5/6)^{l-11}`$, which decreases with $l$ and is below one at 26. Hence $d\le52$. If $n=1$ then no such Salem quartet exists for any $m>1$: at a compact conjugate $\sqrt R=|1+\zeta^g+\cdots+\zeta^{(m-1)g}|<m$, contrary to the exterior inequality. [Chebyshev and discriminant comparison](which-reciprocal-factors-can-occur-in-a-directed-ring-of-loops.md#two-loops-and-one-exterior-root)

In particular, write $u,v,w$ for the successive gaps between the four sites in increasing order. Apply (3) both to $\max(u,w)/\min(u,w)$ when the gaps differ and to $(u+v+w)/v$. For growing $d$ the outside gaps have ratio $1+O((\log d)/d)$, and $u+w\ll v(\log d)/d$. If the outside gaps are unequal, integrality then gives total span $\gg d^2/(\log d)^2$.

## A finite coefficient calculation at a ten percent gap

Keep the exterior trace and the length of the compact interval as functions of the same variable. For a fixed integer $q\ge1$ with $t\ge(q+1)/q$, put $v=y^{1/(2q)}$, $z=v+v^{-1}>2$ and

```math
 A=U_q(z/2),\quad B=U_{q-1}(z/2),\quad C=2T_{2q}(z/2),\quad
 \rho=(A/B)^2 .
```

Here $T_j,U_j$ are the Chebyshev polynomials. Their recurrences give the polynomials used below, or equivalently $\sum_{j\ge0}U_j(z/2)s^j=(1-zs+s^2)^{-1}$. The hyperbolic sine formula and monotonicity in $t$ give $R\ge\rho\ge((q+1)/q)^2$. The exterior trace equals $C$. All compact traces therefore belong to $[2-4/\rho,2]$, and their distances from $C$ are at most $C-2+4/\rho$.

Let $D_l$ be the maximum absolute Vandermonde determinant of $l$ points in $[-2,2]$, and $M_l=(l+1)^{l+1}/(l+1)!$. Setting $c_l=(D_l/M_l)^{1/l}/\sqrt l$, the discriminant comparison above gives

```math
       1\le c_l\sqrt l\,(C-2+4/\rho)\,\rho^{-(l-1)/2}.                 \tag{4}
```

Indeed scaling the compact interval divides its maximum Vandermonde by $\rho^{l(l-1)/2}$, and the full Vandermonde is at least $M_l$. The elementary Chebyshev bound above gives $c_l\le1$. For $13\le l\le31$ we use the exact bound $c_l<3/5$. On $[-1,1]$ the maximizing points are the zeros of $(x^2-1)L'_{l-1}(x)$, where $L_j$ is the Legendre polynomial. If $f_l$ is this polynomial made monic, then $`D_l^2=2^{l(l-1)}\mathop{\mathrm{disc}}(f_l)`$. The first loop below checks all nineteen rational comparisons. [Interval Fekete points and their discriminant](https://doi.org/10.1007/s00365-023-09673-x)

For $l\ge k$ the factor $`\sqrt l\,\rho^{-(l-1)/2}`$ decreases provided $`\sqrt{1+1/k}\,q/(q+1)<1`$. With an upper bound $c$ for $c_l$, a certificate that (4) fails throughout the range is strict positivity at $z>2$ of

```math
    A^{2k+2}-c^2 k B^{2k-2}\big((C-2)A^2+4B^2\big)^2 .
```

At $(q,k,c)=(10,32,1)$ every coefficient after the shift $z=2+x$ is positive. This excludes all $l\ge32$ at $t\ge11/10$. For $13\le l\le31$ the same certificate with $c=3/5$ works at $(q,k)=(5,13),(8,21),(10,27)$. Hence the degree bounds $d=2(l+1)\le26,42,54$ at gap ratios at least $6/5,9/8,11/10$, respectively. The degree-54 census and the two exact Gram comparisons above finish the determinant test for every one of these ratios. No gap ratio is imposed in the fixed-source recognition problem below.

```gp
for(l=13,31,H=(x^2-1)*deriv(pollegendre(l-1));H=H/pollead(H);M=(l+1)^(l+1)/(l+1)!;if(2^(l*(l-1))*poldisc(H)>=(3/5)^(2*l)*l^l*M^2,error("Fekete bound")));
cert(q,k,c)={my(z=x+2,A=polchebyshev(q,2,z/2),B=polchebyshev(q-1,2,z/2),C=2*polchebyshev(2*q,1,z/2));my(V=A^(2*k+2)-c^2*k*B^(2*k-2)*((C-2)*A^2+4*B^2)^2);if((k+1)*q^2>=k*(q+1)^2 || vecmin(Vec(V))<=0,error("coefficient bound"));poldegree(V)};
if([cert(10,32,1),cert(5,13,3/5),cert(8,21,3/5),cert(10,27,3/5)]!=[660,140,352,560],error("degrees"));
```

## Computing every coplanar shape at a fixed Salem number

For fixed $\lambda$, all three successive gaps have an effective upper bound depending only on $\lambda$. This removes the gap-ratio hypothesis from **recognition of the four sites** at that source. For the exterior pair of lengths $u+v+w$ and $v$, choose a compact conjugate $z$ of $\lambda$. As above the rational ratio satisfies

```math
            \lambda^{u+w}\lt R\le4/|z^v-1|^2 .
```

The effective linear-forms bound at fixed $z$ gives $u+w\ll_\lambda\log(v+1)$. For $s=u+v$ consider $0,u,s,s+w$. The pair coefficient sums on the first and second pair cannot both be zero: inversion of that relation would force $2s=u-w$. Hence for some $b,e\in\mathbb Q$,

```math
             1+b(\lambda^u-1)=\lambda^s(1+e(\lambda^w-1)).
```

Put $b_0=1/(1-\lambda^{-u})$ and $e_0=-1/(\lambda^w-1)$. Use the equation at $\lambda$ divided by $\lambda^s$ and its inverse embedding. The off-diagonal coefficients have magnitude at most $\lambda^{-v}$ after ordering the equations, whereas both diagonal coefficients have magnitude at least $\min(1-\lambda^{-1},\lambda-1)$. The right sides are perturbations of the limiting ones by at most $\lambda^{-v}$. Since $b_0,e_0$ are uniformly bounded, the solution satisfies $(b,e)=(b_0,e_0)+O_\lambda(\lambda^{-v})$ uniformly in $u,w$ for large $v$. The reading at $z$ now implies

```math
 |z^s-\kappa|\ll_\lambda\lambda^{-v},\qquad
 \kappa=\frac{(z^u-\lambda^{-u})/(1-\lambda^{-u})}
              {(\lambda^w-z^w)/(\lambda^w-1)} .
```

Both displayed factors have modulus at least one. This nonzero algebraic number lies in the fixed splitting field and has absolute logarithmic height $h(\kappa)\ll_\lambda u+w$. For $z^s\ne\kappa$, Baker–Wüstholz gives $\log|z^s-\kappa|\ge-C_\lambda(1+h(\kappa))\log(s+2)$: apply the theorem to logarithms of $z,\kappa,-1$, with coefficients $s,-1$ and the even integer of size $O(s+1)$ placing the imaginary part nearest zero. Omit any zero logarithm. The case of a difference already bounded away from zero needs no estimate. Thus $v\ll_\lambda(\log(v+2))^2$. If $z^s=\kappa$, then $s h(z)=h(\kappa)\ll_\lambda\log(v+1)$ with $h(z)>0$. In either case one can enumerate all shapes after translating the first index to zero. The constants are effective. This also decides membership in the degree series under (3) for any fixed ratio margin. [Baker and Wüstholz, effective linear forms in logarithms](https://doi.org/10.1515/crll.1993.442.19)

## Finite recognition when the four sites are unspecified

For a positive rational ratio threshold $S$, enumerate the monic polynomials through (1) with $M\le\sqrt S$ by their coefficient bounds, and test the determinant, irreducibility, reciprocity and torsion quotients. Torsion quotients are decidable from the polynomial of pairwise quotients and the bounded order of roots of unity of bounded degree. For each survivor and each possible $m,n$ both missing site parameters can also be bounded effectively. We use the effective linear-forms estimate: for fixed algebraic $\xi,z\ne0$ with $|\xi|=1$ and $\xi$ nontorsion, $|\xi^k-z|\ge c(k+1)^{-C}$ whenever the difference is nonzero. When $|z|=1$ this follows by taking logarithms with the nearest multiple of $2\pi i$ and applying Baker–Wüstholz; otherwise the reverse triangle inequality suffices. Exact equality can occur only at $k=h(z)/h(\xi)$ in terms of absolute logarithmic heights. [Baker and Wüstholz, *Logarithmic forms and group varieties*](https://doi.org/10.1515/crll.1993.442.19)

Choose an exterior conjugate $a$. For $g\to\infty$ its quotient $R$ equals $a^{(m-n)g}(1+O(|a|^{-ng}))$, by $D_j(a)=a^j(1-a^{-j})^2$. At a circle conjugate the same quotient grows at most polynomially in $g$ by the preceding estimate. An exterior conjugate of different modulus gives a different exponential rate. If every other exterior conjugate has the same modulus and there are no circle roots, choose a second such conjugate $a'$, which exists since $d\ge8$ and roots come in inverse pairs. Equality of their quotients makes $(a/a')^{(m-n)g}$ exponentially close to one, contradicting the effective polynomial lower bound for large $g$. Thus enumerate the finitely many $g$ and check rationality exactly.

For fixed pair lengths $M,N$ from $gm,gn$, translate the sites to $0,M,t,t+N$ with $t\ge0$, allowing either assignment to $M,N$. If the two coefficient sums within pairs are zero, inversion gives $2t=M-N$. Otherwise normalize the coefficient sum on each side to one. There must be $b,e\in\mathbb Q$ with

```math
       1+b(a^M-1)=a^t(1+e(a^N-1))
```

and the corresponding equality at every conjugate. Use $a$ and $a^{-1}$ to solve for $b,e$. After dividing the first equation by $a^t$, this linear system converges to a nonsingular diagonal system up to exchanging its rows. Hence $b=b_0+O(|a|^{-t})$ and $e=e_0+O(|a|^{-t})$, with $b_0=1/(1-a^{-M})$, $e_0=-1/(a^N-1)$. At another exterior conjugate these limits differ by power stability. At a circle conjugate $v$, its reading requires $v^t$ exponentially close to the fixed algebraic number $(1+b_0(v^M-1))/(1+e_0(v^N-1))$. Both numerator and denominator are nonzero: their vanishing would give $v^M=a^{-M}$ or $v^N=a^N$. The same effective logarithmic estimate bounds $t$. All exponential-comparison error constants here are computable from the fixed algebraic parameters by geometric estimates. Checking affine rank for the remaining integer sites finishes the enumeration.
