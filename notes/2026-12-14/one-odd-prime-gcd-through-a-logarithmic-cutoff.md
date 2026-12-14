# One odd-prime gcd through a logarithmic cutoff

Let $A$ be monic integral of odd degree $m$, with trace and constant coefficient $m$, one root $\theta\in(m,m+1)$, and all other roots strictly in the unit disk. Put $a_1=[X]A$. Fix $0<\lambda<1$. The infimum of the limiting values of $(a_1+1)/m$ is unchanged if one requires, on the same input,

```math
 \gcd(A,A^*)=X^4-1\text{ in }\mathbb F_p[X]
 \quad\text{for every odd prime }p\le\lambda\log m,
 \qquad
 \gcd(A,A^*)=(X+1)^{2k+4}\text{ in }\mathbb F_2[X],
```

where $k$ is a power of two and $m=2(k+s)+1$ with $s=O((\log m)^2/\log\log m)$. Here $`A^*=X^m A(1/X)`$. The unrestricted limiting infimum equals $\Delta=\inf_b(b+b^{-1}-2)$ over Salem numbers. The assertion gives one simultaneous gcd profile at all the indicated primes; a uniform positive coefficient fraction for that profile remains open. [Pinned coefficient theorem](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md) and [two-block construction](two-short-end-blocks-and-pisot-generators-of-norm-two.md)

## Preparing the old nodes

Fix a Salem trace $t=b+b^{-1}$ with $t-2<1$. Use the odd-degree preparation in the two-block construction, with zero sum of trace roots, distinct nonzero compact roots, and the trace polynomial $Y^4-4Y^2+2$ of order 16 included. Let $F$ be a fixed finite set containing all odd prime divisors of the cyclotomic orders in this preparation. For each $p\in F$ include trace factors of orders $p^a,2p^a,4p^a$ for a fixed $a\ge2$ making all three orders fresh. Denote the resulting fixed polynomial by $P_0$.

For dyadic $k\to\infty$ set $L=\lceil\lambda\log(2k)\rceil+1$. For every remaining odd prime $p\le L$ append trace polynomials of orders $p,2p,4p$. Their root sums are $-1,+1,0$, respectively. The triple at $p\in F$ has all three sums zero. Write $P$ for the resulting monic trace polynomial, $s=\deg P$, and $r=P/(Y-t)$. Each added triple at a varying prime has total degree $2(p-1)$. Thus $s=O(L^2/\log L)$, $m=2(k+s)+1$, and $L\ge\lambda\log m$ for all large $k$. The trace roots are distinct, and the growing factors involve roots of unity of order at most $4L$. They cannot meet the roots of order $4k$ furnishing the Chebyshev padding. The least compact root tends to $-2$ since primes up to $L$ are included.

For any odd prime power $p^a$, if $w$ is on the circle and $v=w+w^{-1}$, each of the three trace factors has absolute value at $v$ equal to its cyclotomic polynomial's absolute value at $w$. The cyclotomic polynomials, with variable $X$, are

```math
  \Phi_{p^a}(X),\qquad \Phi_{p^a}(-X),\qquad
  \Phi_{p^a}(-X^2).
```

The last equals $\Phi_{4p^a}(X)$. Modulo $p$ it is $(X^2+1)^{\varphi(p^a)}$, so its trace polynomial reduces to $Y^{\varphi(p^a)}$. The three trace polynomials have absolute values $(p,1,1)$, $(1,p,1)$, $(1,1,p)$ at $(2,-2,0)$, respectively. This follows by substituting $1,-1,i$ into the displayed formulas and using $\Phi_{p^a}(X)=(X^{p^a}-1)/(X^{p^{a-1}}-1)$. In particular $P$ vanishes at $2,-2$ modulo every odd $p\le L$, and to order at least two at zero.

## Uniform lower bound for the derivatives

We claim that

```math
          \max_{r(v)=0}|r'(v)|^{-1}\le \exp(o(L))
```

along this preparation. The little-oh may depend on the fixed initial data. Set $\ell(z)=\max(0,-\log|1-z|)$ for $z\ne1$ on the unit circle. The following estimates control small cyclotomic values.

* For a root of unity $w$ of order $n\le8L$, the sum of $\ell(w^j)^2$ over $1\le j\le L$ with $w^j\ne1$ is $O(L)$ with absolute constant. In a full period the sum is $O(n)$, since $|1-e^{2\pi i u/n}|\ge4\min(u,n-u)/n$ for $1\le u<n$ and $`\int_0^1\log^2 x\,dx=2`$. At most $1+L/n$ periods suffice.
* For any fixed algebraic $w$ on the circle of infinite order, the corresponding sum is $O_w(L)$. Baker's theorem gives $|1-w^j|\ge c_w j^{-C_w}$. If two distinct powers up to $L$ are within $e^{-u}$ of 1, their exponents differ by at least $(c_w e^u/2)^{1/C_w}$. There are at most $1+O_w(L e^{-u/C_w})$ such powers and none for $u>C_w\log L+O_w(1)$. Integrating the count against $`2u\,du`$ proves the bound. [Chothi, Everest and Ward, statement of Baker's bound](https://durham-repository.worktribe.com/preview/1502418/10069.pdf#page=12)

Given a compact node $v=z+z^{-1}$, let $w$ run over $z,-z,-z^2$. The factors for a varying prime $p$ have absolute values $|1-w^p|/|1-w|$, and the denominators are at most 2. Here $w\ne1$ since all compact nodes are nonzero and strictly between the endpoints. Apply Cauchy–Schwarz to the $O(L/\log L)$ primes, omitting a vanishing factor when evaluating a derivative. The two estimates bound the logarithmic loss of all nonvanishing varying factors by $O(L/\sqrt{\log L})=o(L)$, uniformly in the node. Every moving $z$ is torsion of order at most $4L$. At fixed nodes there are only finitely many $z$.

At a moving node of oriented order $n\le4L$, the loss from all fixed factors of $P_0$ is $O_{P_0}(\log L)$. Indeed the reciprocal lift of $P_0$ has finitely many roots $\alpha$. Roots off the circle are a fixed distance away. A fixed root of unity distinct from $z$ is separated by $\gg_{P_0}1/n$. At a nontorsion circle root, $|z-\alpha|\ge |1-\alpha^n|/n\gg_{P_0} n^{-C-1}$ by Baker's bound. The varying factor that vanishes at this node has derivative in $Y$ of absolute value at least $p/4$ at its simple zero: differentiating $(w^p-1)/(w-1)$ in $X$ there gives modulus at least $p/2$, the monomial relating the lift to the trace has modulus one, and $|dY/dX|\le2$ on the circle. At a fixed node the derivative of the fixed polynomial is a nonzero fixed number. These estimates bound the inverse derivative of $P$ by $\exp(o(L))$, and $r'(v)=P'(v)/(v-t)$ gives the claim.

## Allocating positive weights and imposing the gcds

Fix $0<\eta<1$. Give each of the $s-1$ compact nodes weight $\eta/(s-1)$ and assign the remaining weight $1-\eta$ to the least node. Write $w_v$ for the resulting weights, and form the real monic polynomial

```math
 K(Y)=\sum_v w_v\frac{r(Y)}{Y-v},\qquad
 B_0=r+(m-t)K .
```

Its defining properties are $K(v)=w_v r'(v)$ and mean $\sum_v w_v v\le\min v+4\eta$. The top two coefficients of $B_0$ are exactly $1,m$, since $r$ has next-to-leading coefficient $t$.

At every prime $p\le L$, including two, choose a monic irreducible polynomial in $\mathbb F_p[Y]$ of degree $s-1$, with prescribed subleading coefficient $m$, coprime to $P$. Such a choice exists for large $s$: in $\mathbb F_{p^d}$, $d=s-1$, there are $p^{d-1}$ elements of the prescribed trace, at most $\sum_{i\le d/2}p^i$ in proper subfields, and at most one degree-$`d`$ irreducible divides $P$. Use the basis $1,D_1,\ldots,D_{s-1}$ for $D_j=2T_j(Y/2)$. It is monic integral, upper unitriangular by degrees. Thus the two leading basis coefficients of $B_0$ match the target polynomials, and all the other coefficients can be rounded independently to the nearest allowed residue class modulo $W=\prod_{p\le L}p$. The prime number theorem gives $W=\exp((1+o(1))L)=m^{\lambda+o(1)}$. Denote the resulting integral polynomial by $B$. Since $|D_j(v)|\le2$ on the compact interval,

```math
        |B(v)-B_0(v)|\le sW .
```

The residue $B(v)/r'(v)$ therefore differs from $(m-t)w_v$ by at most $m^{\lambda+o(1)}$. There are only $s=O((\log m)^2)$ such nodes and $w_v\ge\eta/(s-1)$. Thus the residues are strictly positive and their total absolute error is $o(m)$.

Take $g=D_k$, $I=g'/k$, and use the two-block construction with the interlacer $Bg-PI$. Its residues at the $k$ new nodes are $(t-v)/k>0$ and their total mass is $t$. Its leading coefficient is $m$ by the two leading coefficients of $B$. The old normalized mean differs from the prescribed mean by $o(1)$, and the exterior-root estimate uniform in the compact nodes gives

```math
     t-2-o(1)\le \theta-m\le t-2+4\eta+o(1).
```

Take $\eta$ small enough that the right endpoint stays below one. The pinned coefficient estimate gives $(a_1+1)/m=\theta-m+O(1/m)$. Sending $\eta$ to zero and choosing $t-2$ approaching $\Delta$ proves the limiting claim once the gcds are verified.

In the odd two-block formulas, let $S_0=X^s P(y)$, $y=X+X^{-1}$, $G=(X^2+1)S_0$ and $Q=X^{2k}+1$. Then $`XA+A^*=QG`$, $XA=QU-2G$, and

```math
        X^{-s-1}U=(X+y)P(y)-(X-X^{-1})yB(y).
```

For odd $p\le L$, all roots of $Q$ have order $4k$. The oriented torsion roots of $G$ have order $O(L)$ even after reduction, since reduction cannot increase their order. A reduction of any fixed factor of bounded degree $d_0$ has its roots in extensions of individual degrees at most $d_0$, where orders are less than $p^{d_0}<4k$ for large $k$. Thus $Q,G$ are coprime. The two identities for $A$ give $`\gcd(A,A^*)=\gcd(U,G)`$ in characteristic $p$. This gcd is exactly $X^4-1$. Away from $X^2=\pm1$ no root can be common, since $P,B$ are coprime. At $X=\pm1$ the term with $P$ vanishes at least quadratically and the term with $B$ has a simple zero. At $X^2=-1$ the zero of $P(y)$ has order at least two by the triple construction; the factor $y$ in the second term has a simple zero, and $B(0)\ne0$.

In characteristic two $Q=(X+1)^{2k}$ and $U=X^s(P(y)+Xy^2B(y))$. The order-16 trace factor makes $Y^4\mid P$ modulo two. Only $X=1$ can be a common root of $U/X,G$, and its multiplicity in their gcd is four, since $B(0)\ne0$ and $y=(X+1)^2/X$. The identity $XA=QU-2G$ now yields the claimed dyadic gcd.

At every larger odd prime the same identities give $`\gcd(A,A^*)\mid G^2`$, of degree $4s+4$. Moreover, the minors index in the [dyadic index calculation](the-salem-infimum-on-rows-with-large-index-at-one-prescribed-prime.md#a-single-dyadic-gcd-class-suffices) is divisible by $k^k/4$. Since $s=O((\log k)^2)$, its dyadic part has $`((m+1)/2)`$th root at least $(m+1)/4$ eventually.

## An elementary proof up to one quarter of the logarithm

For $\lambda=1/4$ the following elementary derivative estimate suffices in the same construction. Use $S_0$ for the oriented polynomial of the fixed preparation $P_0$.

Write $P=(Y-t)r$ for the enlarged trace polynomial of degree $s$. For each nonexceptional prime the increment in degree is $2(q-1)$, giving $s\sim L^2/\log L$ by the prime number theorem. With $y=X+X^{-1}$, the oriented polynomial is
```math
  S(X)=X^sP(y)=S_0(X)\prod_q F_q(X),\qquad
  F_q(X)=\frac{X^{4q}-1}{X^4-1}.
```
The product ranges over the nonexceptional odd primes through $L$, and $S_0$ is fixed. The geometric quotient contains exactly the ordinary cyclotomic polynomials of orders $q,2q,4q$.

Uniformly over compact nodes $v$, we claim
```math
        |r'(v)|^{-1}\le \exp\big((1+2\log b+o(1))L\big).       \tag{1}
```
At an oriented root $\zeta$ of $S$ with trace $v$, $`|S'(\zeta)|=|1-\zeta^{-2}|\,|v-t|\,|r'(v)|\le10|r'(v)|`$. It suffices to bound the first derivative of $S$.

At a fixed root of unity $\alpha$ of $S_0$, the values $|F_q(\alpha)|$ are bounded below by a positive fixed constant since $\alpha^4\ne1$, there are only finitely many values, and duplicates were removed. At a fixed Salem circle conjugate $\alpha$ of $b$, write $\alpha^4=\exp(2\pi i\gamma)$. For sufficiently large $L$ there is at most one prime $q\le L$ having $`\|q\gamma\|<1/(3L)`$, where the norm denotes distance to the nearest integer. Indeed for two different such primes the nearest integers $h_q$ would satisfy $|qh_p-ph_q|<1$, so their fractions $h_p/p,h_q/q$ would coincide in an integer. The fixed irrational $\gamma$ cannot be this close to an integer for large $L$. All other primes therefore give $|F_q(\alpha)|\gg 1/L$. At the possible exceptional prime, the nonzero integer norm of $1-\alpha^{4q}$ gives
```math
                  |1-\alpha^{4q}|\gg_{S_0} b^{-2q}.             \tag{2}
```
The norm contains two factors of this absolute value, one from $\alpha$ and one from its complex conjugate. The unique exterior conjugate contributes at most $1+b^{4q}$, and all remaining factors are at most two. Since $\pi(L)\log L=(1+o(1))L$, multiplying at each fixed root proves (1) there.

At a new root $\zeta$ of $F_q$, $\zeta^4$ is primitive of order $q$. Thus $|F_q'(\zeta)|=4q/|\zeta^4-1|\ge2q$ and $|F_p(\zeta)|\gg1/L$ at every other prime $p$ in the product. Among the fixed roots of $S_0$, at most one lies within one third of their minimum mutual separation from $\zeta$. A fixed root of unity of order $D$ distinct from $\zeta$ is at distance $\gg_D1/q$ by angular spacing. For a fixed Salem circle conjugate $\alpha$, the telescoping identity for powers of exponent $4q$ and (2) give $|\alpha-\zeta|\ge|1-\alpha^{4q}|/(4q)\gg_{S_0} b^{-2q}/q$. The fixed exterior and interior real roots have a positive distance from the circle. Therefore $|S_0(\zeta)|\gg_{S_0} b^{-2q}/q$, and multiplying the derivative factors gives (1) also at the new nodes.

In the coefficient rounding above the error in each old residue is therefore at most $\exp((2+2\log b+o(1))L)$. Since $b<(3+\sqrt5)/2$, the exponent coefficient is strictly less than four. Taking $L=\lceil(\log(2k))/4\rceil+1$ again gives error $o(m/s)$, proving the same positivity and infimum statement at this cutoff. The prime estimates used here and for the coefficient rounding follow by partial summation from the prime number theorem. [NIST, distribution of primes](https://dlmf.nist.gov/25.16#i)

## An exact row

Take $k=2^{24}$, $P=(Y^3-4Y-1)(Y^4-4Y^2+2)$ times the three trace factors of orders $p,2p,4p$ for each $p=3,5,7$. Then $s=31$ and $m=33554495$. The following exact check uses the ordinary monomial coefficients of $B$ in descending order.

```gp
dc(i)=2*polchebyshev(i,1,y/2);
P=(y^3-4*y-1)*(y^4-4*y^2+2)*prod(i=2,4,my(p=prime(i));1+sum(j=1,(p-1)/2,dc(4*j)));
k=2^24; s=poldegree(P); m=2*(k+s)+1; z=x+1/x;
B=Pol([1, 33554495, 18150370, -919983745, -489621167, 11353788692, 5930331670, -83344151752, -42608572184, 405153226368, 202137805279, -1374416802551, -667045503959, 3340795117061, 1571656728245, -5882227008917, -2671897144974, 7498148780564, 3274257506516, -6844437452648, -2859364212519, 4373964942768, 1738668554195, -1882544639061, -707673563495, 510876235170, 180357126574, -77262965368, -25415819601, 4826041525, 1466342231],y);
T=simplify(x^s*subst(P,y,z)); G=(x^2+1)*T;
E=x*T-x^s*(x-1/x)*z*subst(B,y,z); F=z*T; U=simplify(x*(E+F)); V=simplify(E-F);
if(U+Polrev(Vec(U))!=3*G||x*V!=U-2*G||poldegree(U)!=64,error("blocks"));
if(polcoef(U,63)!=-m||polcoef(V,0)!=m||polcoef(V,1)+1!=18150402,error("coefficients"));
f=Polrev(Vec(U))-2*U; steps=0;
while(poldegree(f)>0,my(a=pollead(f),b=polcoef(f,0));if(abs(b)>=abs(a),error("Schur"));f=(a*f-b*Polrev(Vec(f)))/x;f=f/content(f);steps++);
if(steps!=63||subst(U,x,m)>=0||subst(U,x,m+1)<=0,error("exterior"));
for(c=m,m+1,if(abs(subst(V,x,c))>=c^67*abs(subst(U,x,c)),error("pin signs")));
if(gcd(Mod(1,2)*U,Mod(1,2)*G)!=Mod(1,2)*(x+1)^4,error("dyadic"));
forprime(p=3,7,my(g=Mod(1,p)*G,h=gcd(Mod(1,p)*U,g),w=Mod(Mod(1,p)*x,g));if(poldegree(gcd(lift(w^(2*k))+1,g))!=0||h/pollead(h)!=Mod(1,p)*(x^4-1),error("odd gcd")));
```

With the odd formulas for $U,V$, one has $A=X^{2k-1}U+V$ and $a_1+1=18150402$. The [integer Schur recursion](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md#exact-checks-in-both-parities) on $`U^*-2U`$ gives 63 successful strict inequalities. Integer evaluation gives $U(m)<0<U(m+1)$ and $|V(c)|<c^{67}|U(c)|$ at $c=m,m+1$, locating the large root of $A$. Ordinary finite-field gcd gives $\gcd(U,G)=X^4-1$ and $\gcd(X^{2k}+1,G)=1$ at $3,5,7$, and $\gcd(U,G)=(X+1)^4$ at two. The coprimality in odd characteristic also ensures the two factors $Q,G$ have no common root over the rationals, so the two-block argument excludes circle roots of $A$. Thus the reciprocal gcd at two has multiplicity $33554436$, and all odd primes through $(9/20)\log m$ have the claimed quartic gcd.
