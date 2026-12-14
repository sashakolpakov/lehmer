# One low coefficient of a Pisot polynomial with trace and constant term equal to its degree

Consider a monic integer polynomial of degree $m\ge3$ of the form
```math
         A(X)=X^m-mX^{m-1}+\cdots+a_1X+m
```
with one real root $\theta\in(m,m+1)$ and all $m-1$ other roots strictly inside the unit disk. **Must $a_1+1\ge c m$ for one absolute $c>0$?** This question involves one integer coefficient. There are only finitely many candidates in any given degree by the elementary symmetric bounds, and each is irreducible because a factor missing $\theta$ would have a nonzero integer constant term of absolute value below one.

Let $c_m$ be the minimum of $(1+a_1)/m$ in that row, taken as infinity for an empty row. Then
```math
              \lim_{m\to\infty} c_m
                =\inf_{b\ {\rm Salem}}(b+b^{-1}-2).                  \tag{1}
```
The same limit holds for the minima of $\theta-m$ and of $-A(m)/m^{m-1}$. Both parities have the same limit and every sufficiently large row is nonempty. Thus a positive lower bound on any unbounded sequence of degrees, including prime degrees alone, suffices. A uniform positive answer is equivalent to a gap for Salem numbers. This covers the Salem case of the cyclic subset-sum problem; other reciprocal signatures remain.

## From one integer coefficient to a Salem number

Write $\delta=\theta-m$. The monic reciprocal integral polynomial $`D=XA+A^*`$, $`A^*(X)=X^m A(1/X)`$, has a real root $b\in(1,\theta)$. Indeed $D(1)=2A(1)<0$ and $D(\theta)=\theta^m A(1/\theta)>0$. Each interior root has modulus at least $m/\theta>1/\theta$ by their absolute product, so $A$ stays positive from zero to $1/\theta$. Rouché applied first to $`XA+uA^*`$, $0<u<1$, and then continuity gives at most one exterior root. The minimal polynomial of $b$ contains its inverse by the unit norm. The other conjugates have modulus one. If $t=b+b^{-1}$, the two Schwarz–Pick inequalities give
```math
       \delta(1+1/\theta)-2\le t\le \delta(1-1/\theta)+2 .
```
In particular $2<t<3$ excludes a quadratic reciprocal factor, so $b$ is Salem and $\delta>t-2$. [Proof of the disk inequalities](an-integer-coefficient-test-at-four-for-salem-subset-sums.md#computing-the-supremum-by-an-integer-evaluation) · [Boyd's earlier relation between a Pisot root, its norm and an associated Salem root](https://doi.org/10.1090/S0025-5718-1978-0491587-8)

For the interior roots $\alpha$, the prescribed trace gives $\sum\alpha=-\delta$. The reciprocal trace on all the roots is $-a_1/m$. Thus
```math
 \left|m\delta-a_1-m/\theta\right|
   =m\left|\sum_\alpha(\alpha^{-1}-\bar\alpha)\right|
   \le m\sum_\alpha(|\alpha|^{-1}-|\alpha|)
   \le \theta-m^2/\theta<2\delta .
```
For the penultimate inequality set $x_i=-\ln|\alpha_i|$ and use $\sum\sinh(x_i)\le\sinh(\sum x_i)$ for nonnegative $x_i$. In particular
```math
       (m-2-1/m)\delta\le a_1+1\le(m+2+1/m)\delta .                 \tag{2}
```
The coefficient $a_1$ is always nonnegative. Also $-A(m)/m^{m-1}=\delta\prod_\alpha |1-\alpha/m|=\delta(1+O(1/m))$ uniformly: expand the log with error $O(1/m^2)$ per root and use $\sum\alpha=-\delta$. These inequalities prove the lower half of (1) and compare all three finite row minima. The existing unconditional estimate already forces $a_1+1\gg m(\ln\ln m/\ln m)^6$ at all sufficiently large degrees, using $t-2\ge(\ln b)^2$ and Voutier's bound for the Salem factor of degree at most $m+1$. Bounded factor degrees have a uniform gap by finiteness below trace three. The absolute constant fraction required above remains open. [Voutier's bound](https://arxiv.org/abs/1211.3110)

There is also a positive bound from the factorization of one reciprocal polynomial. Set
```math
            R(X)=\frac{(1-mX)A(X)+(X-m)A^*(X)}{X}.
```
It has degree $m-1$, is reciprocal, and has leading and constant coefficient $a_1+1$. All its zeros are simple and on the unit circle. Indeed the map $`(1-mX)A/((m-X)A^*)`$ on that circle has winding number $m-1$ by the argument principle. It takes the value one at least $m-1$ distinct times. The canceled numerator leaves exactly that degree after division by $X$. Every noncyclotomic primitive irreducible factor of this polynomial has leading coefficient of absolute value at least two by Kronecker's theorem. If there are $j$ such factors, then $a_1+1\ge2^j$. Thus the desired linear bound holds wherever $j\ge\log_2m-O(1)$. It remains to control polynomials with fewer such factors.

## Prescribing the trace and degree without losing the limit

Fix a Salem number $b$ with $t-2<1$, where $t=b+b^{-1}$. These suffice for the infimum since the degree-ten example has $t-2<1$. Begin with the monic minimal polynomial of $t$. Add finitely many distinct cyclotomic trace factors of **odd order** so the resulting sum of roots is $-1$ for the odd-degree construction, or zero for the even one. Odd prime orders contribute $-1$ each; products of two distinct odd primes contribute $+1$ by inclusion-exclusion on the sum of all roots of unity of that order. Use distinct orders as needed. Also add the trace polynomial of a primitive $`2^j`$th root, $j\ge3$, with its least root as close to $-2$ as desired. Its trace sum is zero. All these compact roots are simple, nonzero and distinct, with no coincidences with the original roots. Denote the resulting polynomial by $P$ of degree $s$ and write $P=(Y-t)r$.

Choose a fixed integral polynomial $K$ of degree $s-2$ strictly interlacing the $s-1$ compact roots, with leading coefficient $C_0>0$. Place its roots close to the **right** endpoints of the compact gaps by choosing rational points and clearing denominators. For each compact node $v$ set $w_v=K(v)/(C_0 r'(v))$. These weights are positive and sum to one by partial fractions. Their mean $\bar v$ approaches the least compact root as the placements approach the right endpoints: the $Y^{-2}$ coefficient of $K/(C_0 r)$ is the sum of the compact roots minus the sum of the roots of $K$. Thus $t+\bar v$ can be fixed arbitrarily close to $t-2$.

To vary the degree, let $H_j$ be the monic Chebyshev polynomials of the second kind on $[-2,2]$, with $H_0=1$, $H_1=Y$, $H_{j+1}=Y H_j-H_{j-1}$. For each $k\ge3$ put $g=H_k-H_{k-1}$ and $I=H_{k-1}-H_{k-2}$. They are monic in consecutive degrees and both have next-to-leading coefficient $-1$. The roots of $g$ are
```math
         2\cos((2i-1)\pi/(2k+1)),\qquad i=1,\ldots,k .
```
This follows by the sine formula for $H_k$. None is zero or an endpoint. Their oriented roots of unity have orders divisible by two and indivisible by four, so none of these nodes coincides with a node of $P$. The analogous formula for $I$ gives strict interlacing. The positive numbers $I(v)/g'(v)$ at the roots of $g$ sum to one.

For a target leading coefficient $C$, divide $C=lC_0+e$ with $0\le e<C_0$. Put $H=(P-P(0))/Y$ and
```math
            K_C=(lK+eY^{s-2})g+Hg-P I .
```
The top two terms in $Hg-P I$ cancel by the two equal next-to-leading coefficients of $g,I$ and the leading terms of $H$. Thus $K_C$ has degree $s+k-2$ and leading coefficient $C$. The residues of $K_C/(rg)$ at old compact nodes $v$ are $(lK+eY^{s-2}+H)(v)/r'(v)$, positive for all sufficiently large $C$, independently of $k$. At a new node $v$ the residue is $(t-v)I(v)/g'(v)>0$. All poles are simple and their residues sum to $C$. Positivity gives strict interlacing since the sum of the simple fractions decreases from $+\infty$ to $-\infty$ in each gap. Normalize these residues by $C$. Their mean $\bar v_C$ tends to $\bar v$ as $C\to\infty$, uniformly over $k$. The old weights converge by their formula, and the total new mass is at most $(t+2)/C$. In particular arbitrarily many new trace roots can be inserted for bounded total unnormalized mass.

## Realizing every sufficiently large degree

Let $n=s+k$, $y=X+X^{-1}$ and $S=X^n(Pg)(y)$. For odd $m=2n+1$ choose $C=m$ and set
```math
         A=XS-X^n(X-X^{-1})y K_C(y),\qquad XA+A^*=(X^2+1)S .
```
This is the compact interlacing construction. Its constant term is $m$, and its next-to-leading coefficient is $-m$ since the roots of $Pg$ sum to zero. All circle weights $A(\zeta)/[(X^2+1)S]'(\zeta)$ are positive, the added roots $\pm i$ have weights $1/2$, and the exterior weight is negative. Hence $A$ is monic irreducible Pisot with exterior root $\theta>b$. [Weight identities and winding proof](an-integer-coefficient-test-at-four-for-salem-subset-sums.md#computing-the-supremum-by-an-integer-evaluation)

For even $m=2n$, choose $C=m-1$ and use
```math
      A=S-(X-1)X^{n-1}(y+2)K_C(y),\qquad XA+A^*=(X+1)S .
```
Its constant term is $1+C=m$. The sum of the roots of $Pg$ is one, giving next-to-leading coefficient $-1-C=-m$. At each root $\zeta$ of $S$, with trace $v$, the weight $A(\zeta)/[(X+1)S]'(\zeta)$ is $-K_C(v)/(Pg)'(v)$, by $(\zeta-1)/[(\zeta+1)(\zeta-\zeta^{-1})]=1/(v+2)$. At $-1$ the weight is one. These weights are strictly positive at each circle root, and negative at the exterior pair. To see the root count for either parity, the map $`XA/A^*`$ has no circle pole or zero: one there would be a common zero of $`A,A^*`$ and $`XA+A^*`$, excluded by the nonzero weights. Its preimages of $-1$ are the $m-1$ simple circle roots of $`XA+A^*`$, each a positive crossing by its weight (the reciprocal of the angular derivative). Its winding number is therefore $m-1$. The argument principle gives $m+1-2e$ for winding if $A$ has $e$ exterior roots. Thus $e=1$, and $A(b)<0$ gives $\theta>b$. The positive integral constant and the location of the other roots give irreducibility as above.

For $y=\theta+\theta^{-1}$, the normalized weights of $K_C/(rg)$ give exact equations for this exterior root. In odd degree,
```math
       y-t=m(1-\theta^{-2})\sum_v w_v\,y/(y-v).
```
In even degree the prefactor is $(m-1)(1-1/\theta)(1+2/y)$. In both cases $\theta>m$ by the product of its interior moduli, and the Schwarz–Pick inequalities imply $\theta\le m+t+2$. For $y\ge4$ the sum is $1+\bar v_C/y+O(1/y^2)$ with an absolute constant, since all $|v|\le2$. The even prefactor is $m+O_b(1/m)$ using $\theta=m+O_b(1)$, as is the odd prefactor. Therefore
```math
                       \theta-m=t+\bar v_C+O_b(1/m).
```
For sufficiently good fixed initial choices this eventually lies in $(0,1)$ and approaches $t-2$ to the prescribed accuracy. At fixed parity every sufficiently large degree is realized by taking $k=(m-1)/2-s$ or $k=m/2-s$, respectively. This bounds the limsup of the row minima by $t-2$. Taking the infimum over $b$ proves (1).

More generally the interlacer construction can prescribe any positive integer sequence $M_m\to\infty$ as the common trace and constant coefficient, even if it tends to infinity arbitrarily slowly. Use $C=M_m$ or $M_m-1$ as appropriate. The exterior-root estimate still has error $O_b(1/M_m)$ independently of the degree. The reciprocal-trace argument (2), with $M_m$ in place of $m$, shows that the minima of $(1+a_1)/M_m$ still converge to the same number. The specialization $M_m=m$ keeps a single canonical finite class in each degree.

## A gcd that certifies a positive fraction in an odd-degree row

Take $m=2n-1$, put $y=X+X^{-1}$, and form the integer trace polynomials $d,r$ of $D$ and $R$ from above:
```math
         D=X^n d(y),\qquad R=X^{n-1}r(y).
```
The polynomial $d$ is monic of degree $n$, and $r$ has degree $n-1$ and leading coefficient $a_1+1$. In the integral power basis of $\mathbb Z[Y]/d$, let $T$ be multiplication by $Y$. Put $M=d'(T)$ and $N=r(T)$. Define $g$ to be the positive gcd of all $n$-rowed minors of the horizontal concatenation $[M\ N]$. Then the positive integer $J=|\det M|/g$ gives
```math
               a_1+1\ge n J^{-1/n}.
```
Thus one fixed condition $J\le K^n$ gives $(a_1+1)/m>1/(2K)$ throughout its class. If the coefficient fraction tends to zero, then $(\ln J)/n$ must tend to infinity. A dimension-independent bound on this index per degree over the remaining cases is unproved.

To prove the estimate, the winding number of $`XA/A^*`$ is $m-1$, so all $m-1$ circle roots of $D$ are simple and are positive crossings of $-1$. Neither $1$ nor $-1$ is a root, by direct substitution for odd $m$. At a root $\zeta$ of $D$ with trace $v$, the identity $XR=(1-X^2)A+(X-m)D$ gives
```math
            \frac{A(\zeta)}{D'(\zeta)}
                 =-\frac{r(v)}{(v^2-4)d'(v)} .
```
The left side is positive on the circle by the angular derivative and negative at $b$, since $A(b)<0$ and $D'(b)>0$. Thus $r(v)/d'(v)>0$ at all $n$ traces. These are the eigenvalues of $M^{-1}N$. Their sum is $a_1+1$ by partial fractions of $r/d$. The lattice $\mathbb Z^n+M^{-1}N\mathbb Z^n$ has covolume $1/J$ by the minors formula for an integral lattice index. The nonzero determinant of $M^{-1}N$ is an integer multiple of that covolume. The arithmetic-geometric mean inequality proves the bound.

For the degree-five example $A=X^5-5X^4-3X^3-X^2+2X+5$, these polynomials are $d=Y^3-4Y-2$ and $r=3Y^2-Y-2$. The minors have gcd two and $|\det M|=148$, hence $J=74$. The coefficient test also admits a separate calculation by the Schur algorithm, with a sum-of-squares bound on all coefficient errors and an exact check of this degree-five input. [Schur test and example](an-integer-schur-test-for-the-low-pisot-coefficient.md)

## Exact checks in both parities

In degree 36 the even construction gives $a_1=15$. In degree 73 the odd construction gives $a_1=23$. The following PARI/GP check verifies all coefficient and root conditions directly. For a real polynomial $f$ with leading and constant coefficients $a,b$ satisfying $|b|<|a|$, the Schur step replaces $f$ by $`(af-bf^*)/X`$ and preserves strict disk stability by Rouché. Applied to $`A^*-mA`$, stability means $A$ has exactly $m-1$ roots in the open disk: there are no common circle zeros, and on the circle $`|mA|>|A^*|`$. The two integer signs locate the last root.

```gp
pinned(m)={
  my(P,K,n=m\2,C=if(m%2,m,m-1));
  if(m%2,P=y^5+y^4-5*y^3-5*y^2+4*y+3;K=(2*y+3)*(3*y+2)*(6*y-5),P=y^3-4*y-1;K=2*y+1);
  my(s=poldegree(P),k=n-s,c=pollead(K),u=1,v=y);
  for(i=2,k-1,[u,v]=[v,y*v-u]); my(I=v-u,g=(y-1)*v-u);
  my(KC=((C\c)*K+(C%c)*y^(s-2))*g+(P-subst(P,y,0))/y*g-P*I);
  my(z=x+1/x,S=simplify(x^n*subst(P*g,y,z)),U=simplify(x^(n-1)*subst(KC,y,z)));
  if(m%2,x*S-(x^2-1)*z*U,S-(x-1)*(z+2)*U)
};
schur(f)={
  while(poldegree(f)>0,my(a=pollead(f),b=polcoef(f,0));
    if(abs(b)>=abs(a),return(0));
    f=(a*f-b*Polrev(Vec(f)))/x; f=f/content(f));
  1
};
for(i=1,2,m=[36,73][i];A=simplify(pinned(m));if(poldegree(A)!=m||polcoef(A,m-1)!=-m||polcoef(A,0)!=m||polcoef(A,1)!=[15,23][i],error("coefficients"));if(subst(A,x,m)>=0||subst(A,x,m+1)<=0||!schur(Polrev(Vec(A))-m*A),error("location")));
d=y^3-4*y-2; r=3*y^2-y-2; T=matcompanion(d); M=subst(deriv(d),y,T); N=subst(r,y,T);
if(abs(matdet(M))!=148||abs(matdet(mathnf(matconcat([M,N]))))!=2,error("lattice index"));
```
