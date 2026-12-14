# One endpoint of a norm-two Pisot polynomial recovers the Salem trace

Let $G=(X+1)S$ be monic, integral and reciprocal of odd degree $h$, with trace zero. Suppose its roots are simple, with one exterior Salem root $b$, its inverse and all remaining roots on the unit circle. The only real circle root is $-1$. Write $t=b+b^{-1}$ and suppose $2<t<3$. Every Salem trace in this interval admits such a fixed $G$. Start with the minimal polynomial of $b$ and adjust the sum of its oriented roots to one by adjoining distinct cyclotomic polynomials of odd prime order (trace $-1$) or order the product of two distinct odd primes (trace $+1$). Then multiply by $X+1$.

There is an explicit sequence of monic integral polynomials $U$ on this **same** $G$ with constant term two, coefficients $[X^{h-1}]U=-M$ and $[X]U=M$, and $`U+U^*=3G`$. Here $`U^*`$ means reversal in degree $h$. Along the sequence $M\to\infty$, and eventually $U$ is Pisot with exterior root $\lambda\in(M,M+1)$. With
```math
       R=\frac{2-2U(-1)/G'(-1)}{M+1},\qquad
       \ell=1+\frac{[X^2]U-2[X^{h-2}]U}{3},
```
one has
```math
       0\le \frac4{t+2}-R\le\frac{10(h-3)}{M+1},\qquad
       0\le\ell-M(t-2)-t\le\frac{125}{8}(h-3).                 \tag{1}
```
In particular a single constructed row gives a two-sided estimate for the native trace. As $M$ grows with $G$ fixed, all other compact residues stay between one and five. The limit of $\lambda-M$ is exactly $t-2$. No adjustable degree or interlacing tolerance is required after choosing $G$. The [norm-two coefficient reduction](two-short-end-blocks-and-pisot-generators-of-norm-two.md) gives the original pinned polynomial formulation.

At width $a$, if $M+1\ge10000h$ and $100R\le93$, the full weighted prime list passes and at least $\lceil2a/3\rceil$ original positions have distinct subset sums. Indeed (1) gives $4/(t+2)\le931/1000$. Since $4000/931-2>17/10+10/17$, the real root $b$ exceeds $17/10$. The largest-term selections at this radius give both fractions. [Proof and transfer of the selections](quadratic-exterior-labels-force-quadratic-traces.md#the-sharp-trace-bound-and-the-original-positions)

## Endpoint identities for an arbitrary associate

At a root $z$ of $G$ set $v_z=z+z^{-1}$ and $c_z=U(z)/(zG'(z))$. The reciprocal relation implies $c_z=c_{1/z}$ and makes the circle residues real. The partial fractions
```math
            U(X)/G(X)=1+\sum_{G(z)=0}\frac{c_z z}{X-z}
```
give $\sum c_z=-1$ at zero. The first two coefficients at infinity give $\sum c_z z=-M$ and $\sum c_z z^2=1-\ell$. Pairing inverses yields
```math
     \sum c_z(t-v_z)=2M-t,\qquad \sum c_z(t^2-v_z^2)=2\ell-t^2.
```
The exterior pair contributes zero to both identities. Subtracting $(t-2)$ times the first from the second gives the exact formula
```math
         2\ell=2M(t-2)+2t+\sum_{|z|=1,\ z\ne-1}c_z(t-v_z)(2+v_z).
```
Keeping the $-1$ term separate in the first identity gives
```math
   \frac4{t+2}-\frac{2+2c_{-1}}{M+1}
      =\frac2{M+1}\sum_{|z|=1,\ z\ne-1} c_z\frac{t-v_z}{t+2}.     \tag{2}
```
For any norm-two Pisot associate satisfying the pins, every circle residue is positive. Indeed $`U/U^*`$ has winding $h-2$ on the circle. Its only preimages of $-1$ are the $h-2$ simple compact roots of $G$. Each is a positive crossing; the logarithmic angular derivative there is $3/c_z$. Conversely, when all the circle residues are strictly positive, $U$ has no circle root, the same positive crossings give winding $h-2$, and the argument principle puts exactly one root of $U$ outside the circle. Equations (2) and (1) show that the supremum of this rational endpoint statistic in the limit, over Pisot associates of this fixed $G$, is $4/(t+2)$. Taking the union over the admissible fixed polynomials gives $4/(4+\Delta)$ for the limiting supremum, where $\Delta$ is the Salem trace infimum. A uniform upper bound strictly below one remains open.

## Integral construction by power sums

For any integer $n\ge2$ prescribe
```math
   c_z=3-z^n-z^{-n}\quad (S(z)=0),\qquad
   c_{-1}=-1-\sum_{S(z)=0}c_z .
```
Define $U$ by the partial fractions above, multiplied by $G$. All coefficients are algebraic integers, since $G/(X-z)$ has algebraic integer coefficients and $z$ is a unit. Every Galois automorphism permutes the terms, so $U$ is integral. It is monic, and $U(0)=2$. The equality $c_z=c_{1/z}$ and $G'(1/z)=-z^{2-h}G'(z)$ imply that $`U+U^*`$ vanishes at the roots of $G$. Its leading coefficient is three, giving $`U+U^*=3G`$. The first and last linear coefficients are therefore opposite.

At each compact root other than $-1$, the prescribed $c_z$ lies in $[1,5]$. The exterior pair has residue $3-b^n-b^{-n}$, so $c_{-1}$ is positive for large $n$. This proves the root count above. The exterior root is real, since it is unique and the coefficients are real. The first identity at infinity gives $M=(t+2)b^n+O_G(1)$, and the trace pin gives $|\lambda-M|\le h-1$, making this root positive eventually. For the second bound in (1) use $(t-v)(2+v)\le(t+2)^2/4<25/4$ and the $h-3$ compact roots other than $-1$. Equation (2) gives the first bound. These bounds also hold before the limiting argument whenever $M+1>0$ for this explicit construction.

The trace of the squares of the roots of $U$ is $M^2-2[X^{h-2}]U$, and $[X^{h-2}]U=[X^{h-2}]G+1-\ell$. The sum of the squares of the interior roots has absolute value at most $h-1$. Substituting (1) shows that for fixed $G$,
```math
                           \lambda-M=t-2+O_G(1/M).
```
As $0<t-2<1$, the root eventually lies in the specified pin interval.

The test can be made without constructing $U$. Put $F_j=\sum_{S(z)=0}z^j$, computed over the integers by Newton sums. Reciprocity and trace zero of $G$ give $F_{-j}=F_j$ and $F_1=1$. Substitution of the prescribed residues gives
```math
 \begin{aligned}
 c_{-1}&=2F_n-3h+2,
 \\ M+1&=F_{n+1}+2F_n+F_{n-1}-3h,
 \\ \ell&=F_{n+2}-2F_n+F_{n-2}+3h-1-3F_2 .
 \end{aligned}
```
Thus three consecutive integer power sums suffice to test the endpoint percentage. The uniform conclusion over all sources would require one number $c>0$ bounding $R$ above by $1-c$ along all sufficiently large rows; (1) alone gives no such $c$.

For $S=X^4-X^3-X^2-X+1$ and $n=20$, the resulting associate is
```math
   X^5-226362X^4-68548X^3+68542X^2+226362X+2 .
```
Its endpoint statistic is $210424/226363$, which passes the stated test. The following PARI/GP commands check the entire polynomial from the prescribed residues and verify the integer inequalities.

```gp
S=x^4-x^3-x^2-x+1; G=(x+1)*S; h=5; n=20; W=matcompanion(S);
f(j)=trace(W^j);
M=f(n+1)+2*f(n)+f(n-1)-3*h-1; c=2*f(n)-3*h+2;
z=Mod(x,G); r=lift(3-z^n-z^(-n)); r+=(c-subst(r,x,-1))*S/subst(S,x,-1);
U=G+lift(Mod(x*r*deriv(G),G));
if(U!=x^5-226362*x^4-68548*x^3+68542*x^2+226362*x+2||U+Polrev(Vec(U))!=3*G,error("associate"));
if(2+2*c!=210424||M+1!=226363||M+1<10000*h||100*(2+2*c)>93*(M+1),error("endpoint"));
if(subst(U,x,M)>=0||subst(U,x,M+1)<=0,error("pin"));
t=Mod(y,y^2-y-3); v=1-t; cv=3-2*polchebyshev(n,1,v/2);
Re=(2+2*c)/(M+1); ep=1+(polcoef(U,2)-2*polcoef(U,3))/3;
if(4/(t+2)-Re!=4*cv*(t-v)/((M+1)*(t+2)),error("endpoint identity"));
if(ep-M*(t-2)-t!=cv*(t-v)*(2+v),error("coefficient identity"));
if(4000/931-2<=17/10+10/17,error("site selection"));
```

## Three native power sums for arbitrary real trace signatures

There is a version requiring only the native reciprocal polynomial $S$, with no balancing or Pisot construction. Write $d=\deg S$ and $F_j=\sum_z z^j$ on its roots with multiplicity. Suppose all the traces $v_z=z+1/z$ are real; the number of exterior pairs is unrestricted. Choose any positive even $n$ and compute
```math
    Z=F_{n+1}+2F_n+F_{n-1}-2(d+F_1),\qquad
    R_n=\frac{4F_n-4d}{Z}\quad (Z>0).
```
If $Z>0$, some positive real exterior root exists. Write $b$ for the largest such root and $t=b+b^{-1}$. Then
```math
                  \frac4{t+2}\le R_n+\frac{8d}{Z}.                \tag{3}
```
In particular $Z\ge8000d$ and $100R_n\le93$ certify the full weighted list and two thirds of the ordinary sites, including for polynomials with multiple exterior pairs.

Set $c_z=2-z^n-z^{-n}$. For compact roots we have $0\le c_z\le4$. For either sign of real exterior pair we have $c_z<0$ by evenness of $n$. By pairing inverses,
```math
 Z=-\tfrac12\sum c_z(v_z+2),\qquad
 4/(t+2)-R_n=\frac2Z\sum c_z\frac{t-v_z}{t+2}.
```
If no trace were above two, every summand in the formula for $-2Z$ would be nonnegative. Once $Z>0$, every noncompact summand in the second identity is nonpositive, while each compact term before the prefactor is at most four. This proves (3).

For a native Salem polynomial the exterior terms vanish in the second identity. Hence $R_n\le4/(t+2)$ as well, and a single predetermined polylogarithmic index gives a two-sided estimate:
```math
    n=2\left\lceil10\frac{(\ln d)^4}{(\ln\ln d)^3}\right\rceil,
    \qquad 0\le4/(t+2)-R_n\le3d^{-4}.
```
Indeed $\ln b>\tfrac14(\ln\ln d/\ln d)^3$ by the degree-height bound, so $b^n>d^5$. The first identity for $Z$ gives $Z\ge(t+2)(b^n+b^{-n}-2)-8(d-2)>3d^5$ for $d\ge4$. Thus a gap below one in these three-integer ratios in unbounded native Salem degree is equivalent to a positive Salem gap. [Voutier, effective height bound](https://arxiv.org/abs/1211.3110)

For a signed irreducible example beyond Salem, take
```math
 S=X^{12}-X^{11}-X^{10}-X^8-X^6-X^4-X^2-X+1 .
```
Its real trace polynomial has one root below $-2$, one above $2$ and four inside. At $n=18$ we obtain $Z=173798$, $R_n=159612/173798$, so this actual signed mark satisfies the full weighted and two-thirds distinct-sum tests.
```gp
S=x^12-x^11-x^10-x^8-x^6-x^4-x^2-x+1;
Q=y^6-y^5-7*y^4+5*y^3+12*y^2-5*y-3;
if(!polisirreducible(S)||S!=x^6*subst(Q,y,x+1/x),error("native mark"));
if(polsturm(Q,[-oo,-2])!=1||polsturm(Q,[-2,2])!=4||polsturm(Q,[2,oo])!=1,error("signature"));
W=matcompanion(S); f(j)=trace(W^j);
d=12; n=18; Z=f(n+1)+2*f(n)+f(n-1)-2*(d+f(1)); num=4*f(n)-4*d;
if(Z!=173798||num!=159612||Z<8000*d||100*num>93*Z,error("native percentage"));
```
