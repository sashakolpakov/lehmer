# The first injective two-row stride at a positive Salem number

Let $\alpha>1$ be a Salem number. For a stride $b\ge2$ put $q=\alpha^b$ and write $S_k(q)$ for the ordinary subset sums on $1,q,\ldots,q^{k-1}$. Call an offset $1\le j<b$ permanently injective if addition from $S_k(q)\times\alpha^j S_k(q)$ is injective for every positive $k$. A collision between two distinct pairs persists at every larger width.

For $1<\alpha<2$, the first stride admitting a permanently injective offset is one of the two integers
```math
             \left\lceil\frac{\log4}{\log\alpha}\right\rceil,\qquad
             1+\left\lceil\frac{\log4}{\log\alpha}\right\rceil.       \tag{1}
```
A delay to the second value can occur only when the first is odd. It occurs at both three and five, for two explicit Salem numbers below. Every smaller stride has all offsets failing at sufficiently large width, and every larger stride has a permanently injective offset.

## The lower threshold from counting all words

For a positive Salem power $u$,
```math
           \lim_{k\to\infty} k^{-1}\log |S_k(u)|=\log\min(u,2).
```
If $1<u\le2$, consecutive sorted subset sums have gap at most one. Inductively the two copies at the next step are separated by at most $u^k-(u^k-1)/(u-1)\le1$ when their enclosing intervals are disjoint. When they overlap their union still has gaps at most one. The span is $(u^k-1)/(u-1)$, giving the lower rate. An upper bound $C_u(1+k)^d u^k$, with $d=\deg u$, follows by embedding the sums in the lattice of $\mathbb Z[u]$. Only the real exterior coordinate expands. A fundamental parallelepiped of fixed diameter thickens the coordinate box by a fixed amount, yielding this count. For $u\ge2$ the largest differing digit distinguishes all the words. [Spacing and lattice arguments for Salem powers](four-exceptional-offsets-for-two-rows-of-binary-powers.md#how-a-complete-set-of-collisions-tests-the-exponential-bound)

For every $j$ the joint list is contained in the full list of $bk$ original bits, which has at most $C_\alpha(1+bk)^{\deg\alpha} q^k$ values. If $1<q<4$, then $\min(q,2)^2>q$. The number of pairs of row values therefore exceeds the number of available joint values for every sufficiently large $k$. This is simultaneous at all offsets. Equality $q=4$ cannot occur since a power of an algebraic unit is an algebraic unit.

## The upper threshold from the gaps between four digits

Set $t=\alpha^j$. The joint base-$`q`$ digits are $0,1,t,1+t$. If
```math
          q> 2,\qquad \frac q{q-2}\le t\le q-2,                      \tag{2}
```
then $\min(1,t-1)\ge(1+t)/(q-1)$. At the largest differing column the separation of its digits is strictly larger than the entire finite tail of possible opposing contributions. Thus every one of the $4^k$ pairs of binary words is distinct, simultaneously at all lengths. In particular *every* offset is permanently injective whenever $q\ge2\alpha/(\alpha-1)$. For $\alpha\ge2$ the full original binary list already has distinct sums.

For even $b$ the midpoint $j=b/2$ meets (2) exactly when $q\ge4$. This proves the exact even threshold. For odd $b$ the nearest offsets to the midpoint meet (2) exactly when
```math
                     \alpha^b\ge 2+\alpha^{(b+1)/2}.                  \tag{3}
```
Indeed (2) is equivalent to $\max(\alpha^j,\alpha^{b-j})\le q-2$. For a fixed odd $b$ the threshold in (3) is the unique $r_b>1$ with $r_b^b-r_b^{(b+1)/2}-2=0$. Its logarithm is
```math
               \log r_b=\frac{\log4}{b}+\frac{2\log2}{3b^2}
                                      +O(b^{-3}).
```
Writing $u=b\log r_b/2$ gives $e^{2u}-e^{u(1+1/b)}=2$. At $1/b=0$ its solution is $\log2$, and its derivative with respect to $1/b$ there is $(\log2)/3$.

Viewed as a condition on the stride, (3) says $b\ge B_1$, where
```math
    B_0=\frac{\log4}{\log\alpha},\qquad
    B_1=\frac{2}{\log\alpha}\log\frac{\sqrt\alpha+\sqrt{\alpha+8}}2 .
```
Here $0<B_1-B_0<1$ since $4<\sqrt\alpha+\sqrt{\alpha+8}<4\sqrt\alpha$. In fact $B_1-B_0<1/2$ for $1<\alpha<2$: writing $v=\alpha^{1/4}$, the inequality $\sqrt{v^4+8}<4v-v^2$ is equivalent to $(v-1)(v^2-v-1)<0$ in this range. The difference tends to $1/3$ as $\alpha$ decreases to one. Since $B_0$ cannot be an integer, there is at most one integer strictly between $B_0$ and $B_1$, proving (1).

A uniform Salem gap is equivalent to the existence of a single prime stride at which every positive Salem number has a permanently injective pair. If this holds at $b$, the lower threshold gives $\log\alpha>(\log4)/b$ for every source. Conversely any uniform lower bound on $\log\alpha$ makes (3) hold simultaneously at every sufficiently large odd prime. A family of genuine delays at unbounded odd primes would itself refute a uniform Salem gap. Indeed for any delay at $b$ one must have $4^{1/b}<\alpha<r_b$, and both bounds tend to one. The estimates leave open whether such a family exists.

## Nearly all of the exponential rate at the ambiguous stride

For either central offset $j=(b\pm1)/2$ at an odd stride $B_0<b<B_1$ with $b\ge65$, one has at every width $k$

```math
                 |S_k(q)+\alpha^j S_k(q)|\ \ge\ (4-24/b)^k.         \tag{4}
```

This finite estimate comes with an explicit set of distinguishable words. It works for every real $1<\alpha<2$ in the specified interval. Put $t=\alpha^j$, $M=1+t$, $g=\min(1,t-1)$ and $\delta=M/(q-1)-g$. If $q^{-\ell}>\delta$ for an integer $\ell\ge1$, retain all words in the four column digits $0,1,t,M$ which avoid $\ell$ consecutive copies of $M$. Take the highest column where two retained words differ. After division by that power of $q$, the leading difference is at least $g$. The lower columns of the word with the smaller leading digit sum to at most $M/(q-1)-q^{-\ell}$, since one of the next $\ell$ digits falls at least one short of $M$. Padding the low end with zeros includes the first $\ell$ columns in this argument. Thus all the retained words have distinct values.

Their number at width $k$ is at least $\rho^k$, where $\rho$ is the positive solution of $\rho^\ell=3\sum_{h=0}^{\ell-1}\rho^h$. Indeed the counts are $4^k$ for $k<\ell$ and thereafter obey the corresponding recurrence by sorting words according to their terminal run of maximal digits. In particular $\rho\ge 4-6/4^\ell$. To see this, evaluate $(4-u)u^\ell$ at $u_0=4-6/4^\ell$. Its value is $6(1-3/(2\cdot4^\ell))^\ell\ge6(1-3\ell/(2\cdot4^\ell))>3$, whereas it vanishes at four. The root between $u_0$ and four solves the displayed recurrence equation.

For (4) let $h=\log\alpha$. The stride bounds give $h<(\log4)/(b-1/2)$ and $4<q<4e^{h/2}$. For the lower central offset, $2e^{-h/2}<t<2$, giving $\delta\le2(2-t)/3\le2h/3<0.95/b$. For the upper central offset, $2<t<2e^{3h/4}$, giving $\delta\le(t-2)/3\le(h/2)e^{3h/4}<0.95/b$. Take $\ell=\lfloor\log_4 b\rfloor$. Then $q^{-\ell}\ge b^{-1}\exp[-(\log b)/(2b-1)]>0.96/b$, using that $(\log b)/(2b-1)$ decreases for $b\ge64$. Since $4^{-\ell}\le4/b$, the explicit word count gives (4). Hence even a genuine delay at a large odd stride would cost only $O(1/b)$ in the exponential rate per column at each central offset.

## A delay at stride three

Let $\alpha$ be the real exterior root of
```math
         P=X^6-2X^5+2X^4-3X^3+2X^2-2X+1 .
```
Its trace cubic $z^3-2z^2-z+1$ is irreducible by the rational-root test and has roots in $(-1,0),(0,1),(2,3)$. These are the values of $X+X^{-1}$ at its inverse pairs. The quadratic extension is nontrivial since $z^2-4$ is negative at an embedding of the totally real cubic field. Hence $P$ is irreducible and $\alpha$ is Salem. Direct evaluation gives $P(8/5)<0$ and $P(2)>0$, so $\alpha^3>4$. On the other hand
```math
         (X+1)P=1-X-X^3-X^4-X^6+X^7 .
```
For $q=\alpha^3$ this gives $A(q)=\alpha B(q)$ with $A=1-Y-Y^2$, $B=1+Y-Y^2$. The values are nonzero since $q>4$. The second identity $\alpha^2A(q)=qB(q)$ certifies the other offset. All four polynomials appearing in these two comparisons are ternary of degree at most three, hence differences of binary row words of width four. Since $\alpha<2$ and $\alpha^3>4$, the first candidate in (1) is three and the first success is four.

## A delay at stride five

Now let $\alpha$ be the real exterior root of
```math
                 P=X^{16}-X^{15}-X^{10}-X^6-X+1 .
```
Its trace polynomial is $z^8-z^7-8z^6+7z^5+20z^4-14z^3-17z^2+7z+4$. The exact irreducibility and Sturm checks below give seven roots in $(-2,2)$ and one above two. Thus $\alpha$ is Salem. Put
```math
       A=1-Y^2-Y^3,\qquad B=1+Y-Y^3,\qquad C=1-Y+Y^2 .
```
We have $P(X)=A(X^5)-XB(X^5)$. At $X=4^{1/5}$ this is $59X-79<0$, giving $\alpha^5>4$. Also $P(4/3)>0$, whence $\alpha<4/3<4^{1/4}$. Thus the first candidate stride is five.

Write $q=\alpha^5$. The ratios $A/B$ and $(A^2C)/(B^2C)$ at $q$ represent $\alpha$ and $\alpha^2$. Their numerators and denominators are ternary polynomials of degrees at most eight. Multiplying the inverses by $q$ yields the offsets four and three with degrees at most nine. The row differences all have nonzero values because $q>4$, $A(q)B(q)\ne0$, and $C$ has no real zero. Consequently all four offsets fail for $k\ge10$ even though $q>4$, and the first success is six. [Related squared ternary ratios](lifting-two-row-sums-and-attaining-four-exceptional-offsets.md#sharpness-at-reciprocal-sources)

```gp
{
P3=x^6-2*x^5+2*x^4-3*x^3+2*x^2-2*x+1; F3=y^3-2*y^2-y+1;
P5=x^16-x^15-x^10-x^6-x+1; F5=y^8-y^7-8*y^6+7*y^5+20*y^4-14*y^3-17*y^2+7*y+4;
if(x^3*subst(F3,y,x+1/x)!=P3||x^8*subst(F5,y,x+1/x)!=P5,error("trace"));
if(!polisirreducible(P3)||!polisirreducible(P5)||polsturm(F3,[-2,2])!=2||polsturm(F5,[-2,2])!=7||polsturm(F5,[2,4])!=1,error("Salem"));
if(subst(P3,x,8/5)>=0||subst(P3,x,2)<=0||79^5<=4*59^5||subst(P5,x,4/3)<=0,error("interval"));
A3=1-y-y^2; B3=1+y-y^2; A=1-y^2-y^3; B=1+y-y^3; C=1-y+y^2;
if(subst(A3,y,x^3)-x*subst(B3,y,x^3)!=(x+1)*P3||subst(A,y,x^5)-x*subst(B,y,x^5)!=P5,error("offset"));
if(vecmax(abs(Vec(A^2*C)))!=1||vecmax(abs(Vec(B^2*C)))!=1,error("squared ternary words"));
}
```

## Reading the outcome at finite primes

Fix a Salem source and a stride. At every sufficiently large prime $p$ with a scalar reduction $y$ of this source, put $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. At every $k$ with $bk\le a$, all the one-row and two-row equality partitions agree with their native partitions. A signed comparison $V$ of two-row words has degree below $a$ and coefficient length at most $a$. A nonzero native value has a nonzero integer norm with magnitude at most $a^{\deg\alpha}\alpha^a<p$; it cannot vanish at the reduction. Native equalities always reduce. The fixed-width collision witnesses eventually fit inside the original prefix, and a permanently injective offset stays injective through that prefix.

These conclusions are realized at eligible scalar reductions at a positive proportion of primes in every sufficiently large dyad, with a proportion depending on the fixed source. Take completely split primes in its normal closure. To impose order at least $\lceil\log_2p\rceil$, exclude the primes in $[X,2X]$ dividing any nonzero norm of $\alpha^i-1$ for $i\le\lceil\log_2(2X)\rceil$. The logarithm of the product of the absolute norms is $O_\alpha(\log^2 X)$, so at most $O_\alpha(\log X)$ dyadic primes are excluded. [Splitting and order estimate](lifting-two-row-sums-and-attaining-four-exceptional-offsets.md#sharpness-at-reciprocal-sources)
