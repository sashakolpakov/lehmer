# Two short end blocks and Pisot generators of norm two

Let $\Delta$ be the infimum of $b+b^{-1}-2$ over Salem numbers $b$. For a positive integer $M$, consider all monic integral polynomials $U$ of degree $h\ge3$ with the following properties. The constant coefficient is 2, the coefficient of $X^{h-1}$ is $-M$, the coefficient of $X$ is $M$, and $`U+U^*`$ has all coefficients divisible by 3. Here $`U^*=X^h U(1/X)`$. There is one root $\lambda\in(M,M+1)$ and every other root lies strictly inside the unit circle. Such a polynomial is irreducible because every monic factor missing $\lambda$ has nonzero constant term of absolute value below one.

**Theorem.** For any prescribed function $f(M)\to\infty$, let $U$ range over this class with $h\le f(M)$. The class is nonempty for all sufficiently large $M$, and

```math
 \lim_{M\to\infty}\min_U(\lambda-M)
 =\lim_{M\to\infty}\min_U\frac{3+u_2-2u_{h-2}}{3M}=\Delta,
 \qquad U(X)=\sum_{j=0}^h u_j X^j.
```

In the original [pinned coefficient problem](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md), the same limits hold after requiring every polynomial of degree $m$ to have only two possibly nonzero end blocks, each of width at most any prescribed $f(m)\to\infty$. Its trace and constant term can still follow any prescribed integer sequence $M_m\to\infty$. Both parities of $m$ are covered. These conclusions concern the Salem case. Positivity of $\Delta$ is open.

## Going from norm two to the pinned class

Write $`G=(U+U^*)/3`$ and $`V^*=G-U`$, using reversal in degree $h-1$ for $V$. The polynomial $G$ is integral, monic and reciprocal, with zero next-to-leading coefficient. Thus $V$ has degree $h-1$, leading coefficient $-1$, constant coefficient $M$, and linear coefficient $(u_2-2u_{h-2})/3$. On the unit circle we have

```math
 |U|^2-|V|^2=2|G|^2 .
```

Indeed $|V|=|G-U|$ and $`2\mathop{\mathrm{Re}}(U\overline G)=3|G|^2`$ by reciprocity. Set $A_N=X^N U+V$. At a circle zero $\zeta$ of $G$ we have $`U^*(\zeta)=-U(\zeta)`$, so $V(\zeta)=\zeta^{-1}U(\zeta)$. Thus $A_N$ cannot have a circle root unless $\zeta^{N+1}=-1$ for a root of unity of $G$. Choose $N+1$ divisible by the orders of all such roots of unity. Then $A_N$ has exactly one exterior root by applying Rouché to $X^N U+rV$ for $0\le r<1$ and passing to $r=1$. As $N$ increases along this progression the exterior root converges to $\lambda$ by uniform convergence of $X^{-N}A_N$ on compact subsets of $|X|>1$. In particular it is real and lies in $(M,M+1)$ for sufficiently large $N$. The trace and constant of $A_N$ both equal $M$. The pinned coefficient theorem therefore gives

```math
 \Delta\le\lambda-M,\qquad
 (M-2-1/M)(\lambda-M)
 \le 1+(u_2-2u_{h-2})/3
 \le (M+2+1/M)(\lambda-M).
```

The first assertion uses the Salem trace extracted from each individual pin. The reciprocal polynomial is explicitly $`XA_N+A_N^*=(1+X^{N+1})G`$.

## Making the two blocks

Fix a Salem trace $t=b+b^{-1}$ with $t-2<1$. Such traces exist, for example the larger root of $Y^2-Y-3$. Fix $\epsilon>0$. Start with the minimal polynomial of $t$ and multiply by distinct real cyclotomic trace polynomials of odd orders to obtain $P(Y)=(Y-t)r(Y)$, of degree $s$. Here and below a real cyclotomic trace polynomial is the minimal polynomial of $\zeta+\zeta^{-1}$ for a primitive root $\zeta$ of the indicated order. The compact nodes, the roots of $r$, are distinct and nonzero. Arrange that the least is close to $-2$ by using a large odd prime order. Arrange that the sum of the roots of $P$ is zero for odd final degree and one for even final degree. Odd prime orders add trace $-1$, products of two distinct odd primes add trace $+1$. Each order can be chosen unused. To switch the parity of $s$ while preserving its trace, use one further order $p^2$ for an unused prime $p\equiv3\pmod4$. Its trace is zero and its degree $p(p-1)/2$ is odd. This gives two fixed preparations in each final parity.

Choose an integral polynomial $K$ with leading coefficient $C_0>0$ and one rational root in each consecutive gap of the compact nodes. The weights $K(v)/(C_0 r'(v))$ at compact nodes $v$ are positive and sum to one. Their mean $\bar v$ equals the sum of the compact nodes minus the sum of the roots of $K$, by partial fractions. Choosing the roots near the right endpoints gives

```math
             t-2\lt t+\bar v<\min(1,t-2+\epsilon).
```

For all sufficiently large final degrees choose the preparation making $k=\lfloor m/2\rfloor-s$ even. Set $g(Y)=2T_k(Y/2)$, where $T_k$ is the degree-$`k`$ Chebyshev polynomial of the first kind, and $I=g'/k$. Both $g$ and $I$ are monic integral, with zero next-to-leading coefficient. The roots of $g$ are distinct and lie strictly between $-2$ and 2. Their oriented roots of unity satisfy $X^{2k}=-1$ and have order divisible by four. None coincides with an old node or zero since $k$ is even.

Set $C=M$ for odd $m$, and $C=M-1$ for even $m$. Write $C=lC_0+e$ with $0\le e<C_0$. Put

```math
 H=(P-P(0))/Y,\qquad B=lK+eY^{s-2}+H,\qquad L=Bg-PI.
```

The two leading terms in $Hg-PI$ cancel, so $L$ has degree $s+k-2$ and leading coefficient $C$. At an old compact node $v$, the residue of $L/(rg)$ equals $B(v)/r'(v)$ and is positive for all sufficiently large $C$, independently of $k$. At a new node $v$ it equals $(t-v)/k>0$. The residues sum to $C$, and their normalized mean is $\bar v+O_{P,K,t}(1/C)$ uniformly over $k$, since the total new unnormalized mass is at most $t+2$.

Write $y=X+X^{-1}$, $S_0=X^sP(y)$, $S=X^{s+k}(Pg)(y)$. Apply the [pinned interlacer construction and exterior-root estimate](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md#realizing-every-sufficiently-large-degree) to these nodes and residues. In odd degree it gives $A=XS-X^{s+k}(X-X^{-1})yL(y)$, and in even degree $A=S-(X-1)X^{s+k-1}(y+2)L(y)$. The trace choices above give trace and constant term $M$ in each case. All roots except the single positive exterior root $\theta$ lie strictly inside the circle. The expansion at the exterior root gives, uniformly in even $k$,

```math
                    \theta-M=t+\bar v+O_{P,K,t}(1/M).
```

The special choice of Chebyshev polynomial makes $X^k g(y)=1+X^{2k}$ and $X^{k-1}I(y)=(X^{2k}-1)/(X^2-1)$. Substitution and cancellation of $X^2-1$ yield

```math
 A=X^{2k-1}U+V,\qquad U=X(E+F),\qquad V=E-F .
```

For odd degree use

```math
 E=XS_0-X^s(X-X^{-1})yB(y),\quad F=yS_0,\quad G=(X^2+1)S_0 .
```

For even degree use

```math
 E=S_0-(X-1)X^{s-1}(y+2)B(y),\quad F=(1+X^{-1})S_0,\quad G=(X+1)S_0.
```

The Laurent terms of degree $-1$ in $E$ and $F$ both have coefficient one. Thus $U,V$ are ordinary polynomials and $U(0)=2$. The leading terms cancel in $E$, and $F$ has leading coefficient one. Consequently $U$ is monic of degree $h=2s+2$ in the odd case and $h=2s+1$ in the even case, and $V$ has degree $h-1$ with leading coefficient $-1$. These widths depend only on the preparation. So restricting to two blocks of width at most $f(m)$ preserves the limiting minima by the exterior-root and coefficient estimates above.

To finish identifying $U$, compare the two ends of $`XA+A^*=(1+X^{2k})G`$ at large separation to get $`U+V^*=G`$. On the circle $`|U|^2-|V|^2=4\mathop{\mathrm{Re}}(E\overline F)=2|G|^2`$. Indeed in odd degree the real part is $y^2P(y)^2/2$ and in even degree it is $(y+2)P(y)^2/2$. It follows that $`U+U^*=3G`$, first at nonzero circle values of $G$ and hence identically. The top two coefficients of $G$ are 1 and 0. The trace of $U$ agrees with that of $A$, so $u_{h-1}=-M$ and $u_1=M$.

Every circle zero of $U$ must be a zero of $G$ by the squared-modulus identity. At any circle zero with $P(y)=0$, the factor $B(y)$ is nonzero by the positive old residue, and the other factors multiplying $B$ in $E$ are nonzero. The additional circle zeros of $G$ have $y=0$ in odd degree or $X=-1$ in even degree. In either case $F=0$ and $E\ne0$. This rules out all circle zeros of $U$. For fixed sufficiently large $M$, let even $k$ grow with the preparation fixed. The uniform estimate keeps $\theta$ in a compact subinterval of $(M,M+1)$, and $X^{1-2k}A\to U$ locally uniformly outside the circle. Thus $U$ has exactly one exterior root counting multiplicity, and its root obeys the same estimate. The degree bound $h\le f(M)$ eventually accommodates this fixed preparation. Taking $t-2$ near $\Delta$ and then $\epsilon$ small proves both limits.

## The gcd at every prime

Write $Q=1+X^{N+1}$ and suppose $A=X^NU+V$ is a pinned polynomial as above. Comparing ends gives two exact identities,

```math
          XA=QU-2G,\qquad XA+A^*=QG .
```

In particular $`2G^2=U(XA+A^*)-XAG`$ belongs to the integral ideal generated by $`A,A^*`$. Thus for every odd prime the monic gcd of the reductions of $`A,A^*`$ in $\mathbb F_p[X]$ divides $G^2$. Its degree is at most $2h$, regardless of the separation. Over $\mathbb F_2$ the constant coefficient of $U$ vanishes, so the identities give exactly

```math
             \gcd(A,A^*)=Q\gcd(U/X,G)\quad\text{in }\mathbb F_2[X]
```

with monic gcds throughout. One can choose $N+1=2k$ to be a power of two in the construction. Then $Q$ is one cyclotomic factor in characteristic zero and becomes the single power $(X+1)^{N+1}$ in characteristic two. In either final parity this restricted subsequence still attains $\Delta$, since the root approximation was uniform for all sufficiently large even $k$.

**One exact dyadic gcd suffices.** In the odd-degree construction one can enforce

```math
 \gcd(A,A^*)=(X+1)^{2k+4}\quad\text{in }\mathbb F_2[X],
 \qquad k=2^j,\quad m=2(s+k)+1,\quad M=m.
```

The infimum along sequences of these rows is still $\Delta$. Indeed append the trace polynomial of primitive 16th roots, $Y^4-4Y^2+2$, to the preparation $P$. It has trace zero and its reduction is $Y^4$. There is no common root with the remaining preparation or with $g_k$ for $k=2^j\ge8$, since the roots of unity generating $g_k$ have exact order $4k$. We can also add distinct odd trace-zero orders to arrange $s\ge9$.

After fixing $P,K$ as above, add a correction of degree at most $s-3$ with coefficients in $`\{0,1\}`$ to $B$, chosen so that $B$ modulo two is irreducible and coprime to $P$. To justify the choice, put $d=s-1\ge8$. There are $2^{d-1}$ elements of either prescribed absolute trace in $\mathbb F_{2^d}$. At most $\sum_{i=1}^{\lfloor d/2\rfloor}2^i$ elements lie in proper subfields. More than $2d$ elements of the chosen trace remain, producing at least two distinct degree-$`d`$ irreducibles with the prescribed next-to-leading coefficient. At most one can divide $P$, since $\deg P=d+1$. Any remaining lower coefficients of $B$ may be set freely modulo two by the bounded correction, without changing its two leading coefficients. This correction changes each old residue by $O_P(1)$ and gives zero additional new mass. Thus the positivity for sufficiently large $M$ and the limiting root estimate still hold.

In characteristic two, direct substitution of the odd formula for $U$ gives

```math
           U=X^s\big(P(y)+Xy^2 B(y)\big),\qquad
           G=(X+1)^2 X^s P(y).
```

Here $y=(X+1)^2/X$. At a nonzero root of $G$ other than $X=1$, the nonzero trace $y$ cannot be a common root of $P,B$. Thus $U,G$ cannot vanish together there. At $X=1$, the term $P(y)$ vanishes to order at least eight, whereas $Xy^2 B(y)$ vanishes to order exactly four since $B(0)$ is odd. Since $G(0)=1$, the monic gcd of $U/X$ and $G$ is precisely $(X+1)^4$. Multiplying by $Q$ gives the claimed single power. In particular, a uniform positive coefficient fraction under just this exact dyadic condition would give a Salem gap. Deriving the positive fraction on this restricted class remains open.

The same witnesses can satisfy a finite list of gcd forms simultaneously at all odd primes $p\le L_m=\lfloor(\log m)/4\rfloor$. More precisely,

```math
        \gcd(A,A^*)\mid (X^2-1)(X^2+1)^2
        \qquad\text{in }\mathbb F_p[X],\quad 2\lt p\le L_m.
```

For each such prime choose an irreducible reduction for $B$ coprime to $P$ with its two leading coefficients prescribed. The preceding count applies with $p^{d-1}$ elements of the prescribed trace and at most $\sum_{i=1}^{\lfloor d/2\rfloor}p^i$ elements in proper subfields. Choose the low coefficients by the Chinese remainder theorem, enforcing the dyadic condition simultaneously. The correction can have coefficients bounded by $\prod_{p\le L_m}p\le4^{2L_m}\le m^{(\log4)/2}=o(m)$. For the elementary primorial bound, cover the primes by the dyadic intervals $(2^{i-1},2^i]$ up to the first power of two at least $L_m$. The product in each interval divides $\binom{2^i}{2^{i-1}}\le 2^{2^i}$, and the sum of the dyadic endpoints is less than $4L_m$. Hence for fixed preparation the change to each old residue is $o(m)$, and the normalized mean still tends to the same value. There is no change to the new residues.

Each root of $Q$ in odd characteristic has multiplicative order exactly $4k$. Any nonzero root of $G$ over $\mathbb F_p$ has order less than $p^h$. Since $h$ is fixed for each preparation, $L_m^h<4k$ for all sufficiently large $m=2(s+k)+1$. Thus $Q,G$ are coprime at all these primes. The identities $XA=QU-2G$ and $`XA+A^*=QG`$ give $`\gcd(A,A^*)=\gcd(U,G)`$ there. For the latter use

```math
       X^{-s-1}U=(X+y)P(y)-(X-X^{-1})yB(y).
```

At a root of $G$ with $X^2\ne\pm1$, we have $P(y)=0$ and the remaining factors are nonzero, by coprimality. At $X=\pm1$ a common root requires $P(\pm2)=0$. The first term then vanishes to order at least two and the second to order exactly one, since $B(\pm2)\ne0$. At $X^2=-1$ a common root requires $P(0)=0$. For $`\mathop{\mathrm{ord}}_Y P=1`$, the multiplicity in $G$ itself is two. For $`\mathop{\mathrm{ord}}_Y P\ge2`$, the first term vanishes to order at least two and the second to order one, since $B(0)\ne0$. This proves the displayed bound. The gcd has equal multiplicities at inverse roots, since the reciprocal polynomials interchange those roots and zero is never a common root. The two roots of $X^2+1$ are inverses. Thus at most twelve forms occur at each of these odd primes, namely $(X-1)^a(X+1)^b(X^2+1)^c$ with $`a,b\in\{0,1\}`$ and $`c\in\{0,1,2\}`$. At larger odd primes the general divisor $G^2$ still applies.

For an exact odd-degree example, take $P=(Y^3-4Y-1)(Y^4-4Y^2+2)$ and $B=Y^6+143Y^5+82Y^4-526Y^3-252Y^2+238Y+73$. Here $k=64$, $m=M=143$, and $B$ reduces modulo two to the irreducible $Y^6+Y^5+1$. In the formulas above $U$ has degree 16 and $A=X^{127}U+V$. Direct polynomial gcd gives $(X+1)^{132}$ modulo two and $\gcd(Q,G)=1$ over the rationals. The Schur recursion on $`U^*-2U`$ passes all 15 strict inequalities. The signs of $A$ at $143$ and $144$ are respectively negative and positive, and $a_1+1=90$.

There is a corresponding exact integer identity,

```math
 |\mathop{\mathrm{Res}}(A,A^*)|
 =2^{N+1}|\mathop{\mathrm{Res}}(U,G)|\,|\mathop{\mathrm{Res}}(Q,G)|^2 .
```

Indeed the left side is $`|\mathop{\mathrm{Res}}(QG,A)|`$. At a root of $G$ evaluate $XA=QU$, and at a root of $Q$ evaluate $XA=-2G$. Both $Q$ and $G$ are monic of constant term one, so taking products gives the formula.

For odd $m$ in the construction, the bulk contribution to the [original trace-matrix gcd estimate](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md#a-gcd-that-certifies-a-positive-fraction-in-an-odd-degree-row) can be summed exactly. Write $P_G$ for the monic trace polynomial of $G$, $g_j(Y)=2T_j(Y/2)$, and use $d=g_k P_G,r$ for the trace polynomials of the original estimate. At a root $\zeta$ of $Q$, disjoint from $G$, the two identities give $A(\zeta)/(QG)'(\zeta)=2/(N+1)=1/k$. Hence at each of the $k$ trace roots $v$ of $g_k$, the residue of $r/d$ is $(4-v^2)/k$. At roots of $G$ the quotient is $U(\zeta)/(\zeta G'(\zeta))$, independent of $k$. Since $Yg_k+(4-Y^2)g_k'/k=2g_{k-1}$, the complete partial-fraction decomposition into these two supports reads

```math
           \frac r d=\frac{2g_{k-1}}{g_k}+\frac{r_0}{P_G}
```

for an integral polynomial $r_0$, obtained by monic division. The first fraction has sum of residues exactly 2. All of the remaining sum $a_1-1$ lies on the short factor $P_G$.

## One negative conjugate carries the entire radial loss

The norm and the linear coefficient force localization when $M\ge8h$. Write $z_i$ for the $h-1$ interior roots, $x_i=|z_i|^{-1}-1$, and $S=\sum_i x_i$. Then

```math
 \prod_i(1+x_i)=\lambda/2,\qquad
 \sum_i z_i^{-1}=-M/2-1/\lambda,\qquad S\ge M/2-(h-1).
```

The first two equations follow from the constant and linear coefficients. Expanding the product now gives $\sum_{i<j}x_ix_j\le h$. If $`x_*`$ is the maximum, the pair sum is at least $`S(S-x_*)/2`$. Hence $`S-x_*\le6h/M`$. The maximum is unique since $S\ge3M/8$. The corresponding conjugate $`z_*`$ is real, and is negative by the reciprocal-trace equation since the other reciprocal moduli sum to at most $h-2+6h/M<M/2$. Explicitly,

```math
 \frac2\lambda\le |z_*|\le\frac{2e^{6h/M}}\lambda,
 \qquad
 \sum_{i\ne *}-\log|z_i|\le6h/M .
```

One can now remove $h$ from the radial estimate. Write $`L=\sum_{i\ne *}-\log|z_i|`$, $q=1-e^{-L}$, $`r=|z_*|=2e^L/\lambda`$, and $\delta=\lambda-M$. The difference $`E=\sum_{i\ne *}(1/z_i-z_i)`$ is real by conjugation. Writing the sum with $\overline{z_i}$ in place of $z_i$ gives

```math
 |E|\le\sum_{i\ne *}(|z_i|^{-1}-|z_i|)
 \le e^L-e^{-L}=(e^L+1)q.
```

The second inequality follows from superadditivity of $\sinh$ on the positive axis. Subtracting the trace identities gives $E=1/r-M/2-1/\lambda-r+\delta$. Substituting $r=2e^L/\lambda$ yields

```math
 3\delta-6/\lambda=\lambda q+4e^L q/\lambda+2E .
```

We have $L\le3/4$ and $\lambda>24$ when $M\ge8h$. Therefore

```math
       (\lambda-7)q\le 3\delta-6/\lambda\le(\lambda+7)q.
```

In particular $\delta>2/\lambda$, and the remaining radial loss is determined to relative error $O(1/\lambda)$ by the displacement above this lower bound. A uniform positive lower bound for $\delta$ would require a lower bound for $q$ of order $1/\lambda$.

For a concrete even-degree example take $P=Y^3-Y^2-4Y+1$, $K=5Y-1$, $M=206$, $k=100$. The compact roots of $P$ bracket $1/5$ and the exterior trace exceeds 2. Direct substitution gives the degree-206 polynomial $A=X^{199}U+V$ with the following two blocks.

```math
 \begin{aligned}
 U&=X^7-206X^6-163X^5+41X^4-47X^3+157X^2+206X+2,
 \\ V&=-X^6-206X^5-159X^4+45X^3-43X^2+161X+206.
 \end{aligned}
```

The exterior root of $U$ is approximately $206.7872960$ and its negative real conjugate is approximately $-0.0097819$.

For an exact root count, apply the Schur recursion to $`U^*-2U`$, taking primitive parts at each step. The successive pairs of constant and leading coefficients are $(-3,618)$, $(-42275,42435)$, $(328661,2710720)$, $(805740545,853067617)$, $(-2461542868,48269176527)$ and $(690530,788441)$. The strict absolute inequalities put all six roots in the disk, and Rouché gives six interior roots for $U$. Both $U$ and $A$ change sign from negative to positive between $206$ and $207$, and $\gcd(G,X^{200}+1)=1$ excludes any circle root of $A$.
