# The Salem infimum on rows with large index at one prescribed prime

In an odd pinned row $m=2n-1$, take the index $J$ defined by the minors of the two integer multiplication matrices in the [coefficient theorem](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md#a-gcd-that-certifies-a-positive-fraction-in-an-odd-degree-row). A bound $J^{1/n}\le K$ gives $(a_1+1)/m>1/(2K)$. What happens to the infimum if the index grows?

Fix **any one odd prime** $p$ and any real $0<c<2$. Restrict to the rows satisfying
```math
                        p^{v_p(J)/n}\ge c n .
```
The limiting infimum of $(a_1+1)/m$ over these inputs as $m\to\infty$ is exactly
```math
                      \inf_{b\ {\rm Salem}}(b+b^{-1}-2).
```
Thus a uniform positive coefficient percentage in this single class suffices for the Salem case. One can fix $p=3$ and $c=1$ in advance. This statement concerns the limiting infimum over the degrees at which the class is populated. The construction below populates infinitely many degrees. In the unrestricted odd rows the same infimum persists even after imposing $J^{1/n}\ge c n$ in **every** sufficiently large degree.

## A quotient of the index lattice

Fix $b$ with $t=b+b^{-1}<3$ and an approximation tolerance. Use the [odd-degree interlacing construction](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md#prescribing-the-trace-and-degree-without-losing-the-limit) with initial trace polynomial $P$ of fixed degree $s$. The constructed polynomials have $n=k+s+1$, with $k$ free to grow through all sufficiently large integers. Their normalized coefficients eventually lie within the prescribed tolerance of $t-2$. The full trace polynomial $d$ is $YPg$ for $g=H_k-H_{k-1}$ with $H_j(2\cos\phi)=\sin((j+1)\phi)/\sin\phi$. Write $I=H_{k-1}-H_{k-2}$ and $q=2k+1$.

Let $w=r/d'$ in the rational algebra $\mathbb Q[Y]/d$. On the roots $v$ of $g$, the construction gives
```math
                       w(v)=(4-v^2)I(v)/g'(v)=(4-v^2)^2/q .
```
Indeed the circle weight $A(\zeta)/D'(\zeta)$ at $v=\zeta+\zeta^{-1}$ equals $I(v)/g'(v)$, by the residue formula at a new node. For the last equality write $g(2\cos\phi)=\cos(q\phi/2)/\cos(\phi/2)$. At a zero, $I(2\cos\phi)=\sin(q\phi/2)\sin\phi/\cos(\phi/2)$, giving $I(v)/g'(v)=4\sin^2\phi/q$. Also $g(2)=1$ and $g(-2)=(-1)^k q$. Consequently multiplication by $w$ on $\mathbb Q[Y]/g$ has determinant
```math
                    \prod_{g(v)=0}\frac{(4-v^2)^2}{q}=q^{2-k}.
```

Write $O_d=\mathbb Z[Y]/d$ and $O_g=\mathbb Z[Y]/g$. The lattice quotient $(O_d+wO_d)/O_d$, of order $J$, maps onto $(O_g+wO_g)/O_g$ by polynomial reduction. The map uses no coprimality assumption modulo $q$. In the power basis of $O_g$ the lattice $wO_g$ has covolume $q^{2-k}$. Since $O_g+wO_g$ contains it, the latter index $[O_g+wO_g:O_g]$ is an integer multiple of $q^{k-2}$. In particular
```math
                             q^{k-2}\mid J .
```
At all sufficiently large odd degrees $q^{(k-2)/n}/n\to2$ since $s$ is fixed. This proves the claim for the unrestricted choice of $q$. For the prescribed prime take $q=p^j$, $k=(p^j-1)/2$. Along these degrees $p^{v_p(J)/n}\ge q^{(k-2)/n}$, as required. The lower bound for the limiting infimum follows from the [coefficient inequality](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md#from-one-integer-coefficient-to-a-salem-number) on every row. For its upper bound take $t-2$ arbitrarily close to the Salem infimum and then choose the tolerance arbitrarily small.

The same rows obey a second arithmetic restriction. For any fixed preparation $P,K$, the [reciprocal resultant estimate](a-reciprocal-resultant-bound-for-the-pinned-coefficient.md#size-of-this-resultant-on-the-unscaled-padding) gives $`|\mathrm{Res}(A,A^*)|^{1/(m-1)}=O_P(1)`$. In particular one can impose $`|\mathrm{Res}(A,A^*)|^{1/(m-1)}\le u(m)`$ in the prescribed-prime class for **any** positive function $u(m)\to\infty$, preserving the same limiting infimum. The uniform percentage for this class remains open.

## A single dyadic gcd class suffices

There is another choice of rows in which the exceptional prime for both the minors index and the reciprocal polynomial gcd is **two**. Fix any positive $u(m)\to\infty$. Restrict odd rows $m=2n-1$ by all three conditions below.

1. In characteristic two, $`\gcd(A,A^*)`$ equals $(X+1)^{2k+4}$ for some power of two $k$ satisfying $m-u(m)\le2k+4$.
2. At **every** odd prime, $`\deg\gcd(A,A^*)\le u(m)`$.
3. The minors index satisfies $2^{v_2(J)/n}\ge n/2$.

The limiting infimum on this class is still the full Salem infimum. In particular, it would suffice to prove one coefficient percentage on this class alone. Here the polynomials whose gcds are tested are the auxiliary Pisot polynomial and its reversal. The associated Salem factor need not have this factorization modulo two.

To prove this use the [two-block construction](two-short-end-blocks-and-pisot-generators-of-norm-two.md) in odd degree and take $k=2^j$ for the growing Chebyshev degree. The fixed preparation has degree $s$ and $n=s+k+1$. Now $g(Y)=2T_k(Y/2)$, $I=g'/k$, and $w(v)=(4-v^2)/k$ at each root of $g$. Since $g(2)=g(-2)=2$ for even $k$, the determinant on this quotient is $4/k^k$. The lattice projection above gives $(k^k/4)\mid J$. Consequently $2^{v_2(J)/n}/n$ has lower limit at least one.

In this construction $`X A+A^*=CG`$ and $XA=CU-2G$, where $C=1+X^{2k}$ and $U,G$ have degrees bounded in terms of the fixed preparation. Use one extra trace factor $Y^4-4Y^2+2$ of order 16 in the fixed preparation. Its trace sum is zero and it reduces to $Y^4$ modulo two. For $k=2^j\ge8$ it is disjoint from $g$, whose oriented roots have order $4k$. The bounded parity correction to the interlacer in the [two-block construction](two-short-end-blocks-and-pisot-generators-of-norm-two.md) gives $\gcd(U/X,G)=(X+1)^4$ modulo two, where $U/X$ is taken after reduction. Since $C=(X+1)^{2k}$ and $XA=CU$ modulo two, the full gcd is exactly $(X+1)^{2k+4}$. At an odd prime $\gcd(A,C)$ divides $G$, and hence $`\gcd(A,A^*)=\gcd(A,CG)`$ divides $G^2$, with multiplicities. Since $m-2k$ and $\deg G$ are fixed as $k$ grows, all three conditions hold for sufficiently large $j$. For each $t$ the preparation again achieves any prescribed accuracy in the normalized coefficient at unbounded $k$. This proves the infimum statement. The argument permits imposing any diverging upper bound on the width of either end block as well.

## Only two gcds at all odd primes up to a growing cutoff

The same infimum persists if **every** odd prime $p\le(\ln m)/4$ must give one of the two monic gcds
```math
                              1,\qquad X^4-1 .
```
Moreover, prescribe **any finite set of odd primes** in advance. One may require the second gcd at every one of these primes. The other odd primes above the cutoff still satisfy the degree bound in condition 2.

To see this, fix a preparation $P$ as in the dyadic construction, after all trace balancing and the order-16 factor. Let $S$ be the union of the prescribed primes and the odd primes dividing $P(2)P(-2)P(0)$. These three values are nonzero. For every prime $p\in S$, add to $P$ the three monic real cyclotomic trace factors of orders $p^a,2p^a,4p^a$, choosing $a\ge2$ sufficiently large to avoid previous orders. The trace sums are zero since all three orders contain a square prime factor. These factors have no zero trace node in characteristic zero and have no common node with the growing factor of order $4k$ for dyadic $k$. Choose the compact interlacer after these additions. Its normalized mean can still be taken as close as desired to the least compact node.

The absolute values of each new trace factor at $(2,-2,0)$ are respectively $(p,1,1)$, $(1,p,1)$ and $(1,1,p)$. Indeed these values are the absolute values of the ordinary cyclotomic polynomial at $1,-1,i$. For the three orders the ordinary polynomials are $\Phi_{p^a}(X)$, $\Phi_{p^a}(-X)$ and $\Phi_{p^a}(-X^2)$. Evaluate the geometric quotient for $\Phi_{p^a}$, using $|i^{p^a}-1|=|i^{p^{a-1}}-1|$. In particular the additions introduce no odd primes outside $S$. At each $p\in S$ the enlarged $P$ has roots at $2,-2,0$ modulo $p$. The third added trace factor is $Y^{\varphi(p^a)}$ modulo $p$, since the corresponding ordinary polynomial reduces to $(1+X^2)^{\varphi(p^a)}$. Thus the root at zero has multiplicity at least two.

Use the [simultaneous coefficient correction](two-short-end-blocks-and-pisot-generators-of-norm-two.md#the-gcd-at-every-prime) so that $B$ is coprime to the enlarged $P$ at every prime up to $(\ln m)/4$, with the required dyadic correction as before. At an odd prime in range, $C$ and $G$ are coprime for all sufficiently large $k$. Each reduced root of $C$ has order exactly $4k$ since $k$ is dyadic. Every root of $G$ has degree at most $\deg G$, fixed with the preparation, and hence order less than $p^{\deg G}<4k$ eventually, uniformly over this range. The two polynomial identities above now give $`\gcd(A,A^*)=\gcd(U,G)`$ up to a monic normalization: modulo $C$ a zero of $A$ would force a zero of $2G$, and modulo $G$ multiplication by $C$ and $X$ is invertible.

For $y=X+X^{-1}$, the odd-degree construction gives
```math
  U=X^{s+1}\left[(X+y)P(y)-(X-X^{-1})yB(y)\right],
  \qquad G=(X^2+1)X^sP(y).
```
At a nonzero root of $G$ with $X^4\ne1$, the term involving $B$ is nonzero. At $X=1,-1$, if $P(y)=0$ then it vanishes to order at least two in $X$ since the trace map has a double fiber there. The term involving $B$ vanishes simply. If $P(y)\ne0$ then $G$ is nonzero there. At $X^2=-1$, $y$ vanishes simply. If $p\notin S$, $P(0)\ne0$ and $U$ is nonzero there. If $p\in S$, the first term has order at least two and the term involving $B$ has order one. This proves the exact gcd $X^4-1$ at the primes of $S$ in range and the exact gcd one at all others in range. The fixed preparations still realize every Salem trace to arbitrary accuracy, which proves the strengthened infimum claim.

The stronger [logarithmic cutoff theorem](one-odd-prime-gcd-through-a-logarithmic-cutoff.md) makes the odd-prime gcd equal to $X^4-1$ at **every** odd prime up to $\lambda\ln m$ for any fixed $0<\lambda<1$. This version uses a growing preparation and still preserves the same infimum. Its degree above the dyadic part is $O((\log m)^2/\log\log m)$.

## An exact combined index and gcd

In degree $m=143$, use $k=64$, $P=(Y^3-4Y-1)(Y^4-4Y^2+2)$ and

```math
 B=Y^6+143Y^5+82Y^4-526Y^3-252Y^2+238Y+73 .
```

The two-block formulas give $a_1+1=90$, dyadic reciprocal gcd $(X+1)^{132}$, and $v_2(J)=393$. Here $n=72$ and $2^{393}>36^{72}$. The following calculation checks both integer matrices and the exact gcd. The [two-block certificate](two-short-end-blocks-and-pisot-generators-of-norm-two.md#the-gcd-at-every-prime) gives the pinned root count. A [larger row](one-odd-prime-gcd-through-a-logarithmic-cutoff.md#an-exact-row) also realizes the odd gcd at three distinct primes.

```gp
k=64; s=7; m=143; n=72; z=x+1/x;
P=(y^3-4*y-1)*(y^4-4*y^2+2); B=y^6+143*y^5+82*y^4-526*y^3-252*y^2+238*y+73;
g=2*polchebyshev(k,1,y/2); S0=simplify(x^s*subst(P,y,z)); E=x*S0-x^s*(x-1/x)*z*subst(B,y,z); F=z*S0;
U=simplify(x*(E+F)); V=simplify(E-F); A=x^(2*k-1)*U+V; Ar=Polrev(Vec(A)); d=y*P*g;
if(polcoef(A,1)+1!=90||gcd(Mod(1,2)*A,Mod(1,2)*Ar)!=Mod(1,2)*(x+1)^132,error("gcd"));
R=simplify(((1-m*x)*A+(x-m)*Ar)/x); r=0;
forstep(i=n-1,0,-1,my(c=polcoef(R,n-1+i));r+=c*y^i;R=simplify(R-c*x^(n-1)*z^i));
if(R!=0||(k*r-(4-y^2)*deriv(d))%g!=0,error("residues"));
T=matcompanion(d); M=subst(deriv(d),y,T); N=subst(r,y,T);
J=abs(matdet(M)/matdet(mathnf(matconcat([M,N]))));
if(valuation(J,2)!=393||2^393<=36^72,error("index"));
```

For a separate positive condition on the coefficients at the trace nodes, [an endpoint identity](a-gcd-fiber-at-the-exterior-trace-gives-a-positive-percentage.md) gives an explicit retained fraction from a gcd inside the Salem trace field even when $J$ is large.

```gp
for(k=3,21,my(u=1,v=y);for(i=2,k-1,[u,v]=[v,y*v-u]);my(ip=v-u,g=(y-1)*v-u,q=2*k+1);if((q*ip-(4-y^2)*deriv(g))%g!=0,error("node weights"));if(abs(polresultant(g,(4-y^2)^2))!=q^2,error("pad determinant")));
```
