# The sharp binary count for a reciprocal ten-term return

Let $h=5^v$ with $v\ge1$, and set
```math
 f(Y)=Y^4+Y^3+Y^2+Y-1,\qquad g(Y)=Y^4 f(1/Y),\qquad
 F_h(X)=f(X^h)+Xg(X^h),\qquad P_h=-F_h/(X+1).
```
Write $Y_N(\alpha)$ for the number of distinct sums of subsets of $1,\alpha,\ldots,\alpha^{N-1}$. For a root $\alpha$ of $P_h$, $N=hL$, and the real tetranacci number $\theta\in(1,2)$ satisfying $\theta^4=1+\theta+\theta^2+\theta^3$, one has
```math
 \ln Y_{hL}(\alpha)\ge hL\ln\theta-O(L^2\ln(2h)).
```
In fact $\ln Y_N(\alpha)/N\to\ln\theta=0.6562559792\ldots$ along **every** sequence with $h\to\infty$ and $N/h\to\infty$. Writing $s_h=\inf_{N\ge1}N^{-1}\ln Y_N(\alpha)$, there are absolute constants such that
```math
 \ln\theta-O\!\left(\frac{\ln h}{\sqrt h}\right)\le s_h
 \le\ln\theta+O\!\left(\frac{\ln h}{h}\right).
```
The lower bound for $s_h$ applies at every width. The first colliding binary width is exactly $4h+2$.

In particular take $a=h\lceil\ln(4h)\rceil$, $n=2^a$. For all sufficiently large $h$, the dyad $2^{n-1}<p<2^n$ contains primes with a root $x$ of $P_h$ of multiplicative order at least $n$. At every such mark, $a$ is the prescribed double-logarithmic width and $\ln Y_a(x)/a\to\ln\theta$. The same conclusions hold for any sequence of widths $a$ with $a/h\to\infty$ and any dyads with $2^a\le n<2^{a+1}$. The first-collision width holds at these marks as well.

## The field and the first collision

The reciprocal polynomial $F_h$ vanishes at $-1$ since $h$ is odd. Thus $P_h$ is monic integral with degree $4h$ and constant coefficient one. Modulo two, $P_h$ equals $\Phi_5(X^h)=\Phi_{5^{v+1}}(X)$. The order of two modulo $5^{v+1}$ is $4h$, since $2^4-1=15$ has 5-adic valuation one and $v_5(2^{4b}-1)=1+v_5(b)$ by binomial lifting. Hence this reduction is irreducible, proving irreducibility over the rationals. The coefficient of $X$ in $P_h$ is $-2$, by multiplying by $X+1$ and comparing the two lowest coefficients of $-F_h$. Every root has infinite multiplicative order because the irreducible $P_h$ has a real root greater than one. Indeed $F_h(1)=6$ and its leading coefficient is negative. All conjugates have the same binary equality pattern. A nonzero signed word vanishing at a root has degree at least $4h$. At degree exactly $4h$ it would be $\pm P_h$, impossible by the coefficient $-2$. The ten distinct signed terms of $F_h$ give the first collision at degree $4h+1$.

The monic polynomial $-g$ has exactly one zero outside the unit circle, namely $\theta$. Indeed $(Y-1)(-g)=Y^5-2Y^4+1$. For $r>1$ sufficiently close to one, $2r^4>r^5+1$, so Rouché counts four roots in the circle of radius $r$. A unit-circle root of the displayed polynomial must have $Y^5=Y^4=1$ by equality in the triangle inequality, and $-g(1)\ne0$. Thus $f$ and $g$ have no circle zeros, $\ln M(f)=\ln M(g)=\ln\theta$, and $f(1/\theta)=0$.

## Distinct formal sums and the specialization cost

Write an ordinary word uniquely as $\sum_{i=0}^{h-1}X^i A_i(X^h)$ with binary polynomials $\deg A_i<L$. For each row choose one representative for every distinct residue of such a polynomial modulo $f$. There are at least $\theta^L$ choices. In fact, for $q=1/\theta$ the interval $I=[0,1/(1-q)]$ is covered by $qI$ and $1+qI$ since $q>1/2$. After $L$ iterations the distinct row values at $q$ translate intervals of length $q^L|I|$ to cover $I$.

Set $y=\alpha^h$. The polynomials $f,g$ are coprime since $f-g=2(Y^4-1)$ and no fourth root of unity vanishes at $f$. Consequently $g(y)\ne0$ and $\alpha=-f(y)/g(y)$. The $\theta^{hL}$ or more chosen tuples give pairwise different integral polynomials
```math
 W(Y)=\sum_{i=0}^{h-1}(-f(Y))^i g(Y)^{h-1-i} A_i(Y).
```
Indeed equality implies congruence of the first rows modulo $f$ because $g$ is invertible in $\mathbb Q[Y]/(f)$. By the choice of representatives those rows agree. Subtract, divide by $-f$, and repeat. The formal sum at $\alpha$ equals $W(y)/g(y)^{h-1}$.

The fields $\mathbb Q(y)$ and $\mathbb Q(\alpha)$ agree. The polynomial
```math
 Q_h(Y)=\pm\frac{Yg(Y)^h-(-f(Y))^h}{Y+1}
```
is monic with a suitable sign and has degree $4h$. The numerator vanishes at $-1$ and at $y$. Here $y\ne-1$ by nontorsion. Therefore $Q_h$ is the minimal polynomial of $y$. In one specialized fiber, subtract a fixed representative. Every difference is $Q_h C$ for an integral polynomial $C$ of degree at most $L-5$, since $\deg W\le4h+L-5$. If $L<5$ each such difference is zero.

For $L\ge5$ use common reversal degrees $M=4h+L-5$ for the numerator difference, $4h$ for $Q_h$ and $L-5$ for $C$, so their polynomial identity still holds, including leading zeros. On $|z|\le1/(32h)$ both $g(z)$ and $-f(z)$ differ from one by at most $2|z|$. Their powers of exponents up to $h$ have modulus at most $e^{1/16}$. Reversing a row and interchanging $f,g$ shows that each reversed $W$ has magnitude at most $2h e^{1/16}$. Up to sign the reversed $Q_h$ is $(f(z)^h-z(-g(z))^h)/(1+z)$. It has magnitude at least $1/2$ there, since $|f(z)|^h\ge(1-1/(16h))^h\ge15/16$. Cauchy's coefficient estimate bounds the coefficient of $z^j$ in the reversed $C$ by $10h(32h)^j$. Hence the integer quotients number at most $\exp(O(L^2\ln(2h)))$. Each quotient determines its difference, proving the claimed lower bound.

## Elementary upper bound on growing rectangles

Consider a tile of $k$ consecutive row indices and $l$ consecutive powers of $Y$. Its formal values are represented, after translation and clearing its common denominator, by the polynomials $W$ above with $h,L$ replaced by $k,l$. Tile counts bound specialized counts from above because equality of the formal values implies equality after specialization. Choose $m=2^t$, $k=\lfloor\sqrt m\rfloor$, $l=m-4k>0$, and let $\eta$ be a primitive $`2m`$th root of unity. Each numerator has degree below $m$, so distinct numerators remain distinct at $\eta$ by irreducibility of $Y^m+1$.

At each of its $m$ conjugates $\eta_j$, the numerator has absolute value at most $R_j=kl|f(\eta_j)|^{k-1}$ because $|f|=|g|$ on the circle. Put $`R_*=(\prod_jR_j)^{1/m}\ge1`$, using the nonzero integer norm of $f(\eta)$. For one member of each nonreal conjugate pair, partition each real and imaginary coordinate into intervals of length $`R_j/(2R_*)`$. The number of product boxes intersecting the bounding disks is at most $`(6R_*)^m`$. Two distinct numerators in the same box would give an algebraic integer difference with nonzero integer norm of absolute value at most $2^{-m/2}$, an impossibility. Thus the formal count per tile has logarithm divided by $kl$ at most
```math
 \frac{m\ln(6kl)}{kl}
  +\frac{k-1}{kl}\sum_{j=1}^m\ln|f(\eta_j)|.
```
The midpoint Riemann sum divided by $m$ tends to $\ln\theta$, since $f$ has no circle zeros. The displayed upper bound tends to $\ln\theta$ as $m\to\infty$. For each fixed tile, cover the $h$-by-$`L`$ rectangle with its disjoint translates, allowing fewer than $kL+lh$ uncovered sites at a cost of at most $\ln2$ per site. Since $h,L\to\infty$, the limsup of the rate is at most the tile bound. Sending $m$ to infinity proves the upper estimate. For arbitrary $N$ with $N/h\to\infty$, pad by fewer than $h$ zeros to compare with the next full rectangle.

For the quantitative upper bound on $s_h$, use the same tile proof with $k=h$, $h^2\le m<2h^2$ a power of two and $l=m-4h$. Along arbitrarily many vertical copies of this tile the normalized logarithm is at most the displayed tile bound. Its first term is $O((\ln h)/h)$ and $m/l=1+O(1/h)$. The circle function $\ln|f|$ is Lipschitz, so the midpoint Riemann sum divided by $m$ differs from $\ln\theta$ by $O(1/m)$. This gives the upper bound for $s_h$ as $h\to\infty$.

## How one block bounds every width

For any nonzero algebraic integer $\beta$ of degree $d$, write $S_b$ for its binary endpoints at width $b$, $Y_b=|S_b|$ and $s=\inf_{b\ge1}b^{-1}\ln Y_b$. Concatenation makes $\ln Y_b$ subadditive, so this infimum is its limiting rate. For each integer $m\ge1$,
```math
 \frac{\ln Y_m-d\ln(10m)}m\le s\le\frac{\ln Y_m}m .
```
To prove the lower estimate, fix $t\ge1$ and one value $u+\beta^t v$ with $(u,v)\in S_t\times S_m$. Relative to one pair $(u_0,v_0)$ in its fiber, another pair determines $b=v-v_0=\beta^{-t}(u_0-u)$. Conversely $b$ determines that pair. It is an algebraic integer. At a conjugate of modulus $r\le2^{1/m}$ the short expression bounds its magnitude by $2m$. For $r>2^{1/m}$ the long expression uses negative powers of absolute values $r^{-1},\ldots,r^{-t}$, so its magnitude is at most $1/(r-1)\le m/\ln2$. Therefore the real coordinates of $b$ in each real embedding, and the real and imaginary coordinates in one embedding per complex pair, lie in $[-2m,2m]$. Partition each into at most $10m$ intervals of length at most $1/2$. Two different $b$ in the same box would have nonzero integral difference of absolute norm below one. Every fiber thus has at most $(10m)^d$ members, uniformly in $t$. Iterating $Y_{t+m}\ge Y_tY_m/(10m)^d$ and taking the limit along multiples of $m$ proves the claim.

Use $d=4h$ and $m=hL$ with $L=\lfloor\sqrt h\rfloor$. The cofactor estimate costs $O(L\ln(2h)/h)$ per site, and the block bound costs $O(\ln(hL)/L)$ per site. Both are $O((\ln h)/\sqrt h)$. This proves the lower bound for $s_h$ and, with the rectangular upper estimate, the convergence at every $N/h\to\infty$.

## Transfer and numerical checks

On each stated schedule, $4h+2\le a$ eventually. The entire signed partition is faithful because a signed word $U$ of degree below $a$ not divisible by $P_h$ has nonzero resultant of absolute value at most $a^{4h}M(P_h)^{a-1}<p$. Here $M(P_h)\le\sqrt{10}$ by the coefficient two-norm of $F_h$. The dyadic realization theorem supplies marks preserving this partition with order at least $n$. Such a mark is a root of $F_h$ because the ten-term word occurs on the list, and it differs from $-1$ by its order, so it is a root of $P_h$. Conversely every qualifying root in this dyad gives the same partition by the resultant bound. [Dyadic realization at the actual width](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#one-prescribed-partition-at-the-actual-width)

These PARI/GP checks verify irreducibility of the two minimal polynomials, the specialization identity and the first-collision coefficient.

```gp
f=x^4+x^3+x^2+x-1; g=polrecip(f); h=5;
F=subst(f,x,x^h)+x*subst(g,x,x^h); P=-F/(x+1);
Q=-(x*g^h-(-f)^h)/(x+1);
if(!polisirreducible(P) || !polisirreducible(Q),error("irreducibility"));
if(subst(Q,x,Mod(x,P)^h)!=0 || polcoef(P,1)!=-2,error("specialization"));
print([poldegree(P), poldegree(Q), sum(j=0,poldegree(F),abs(polcoef(F,j)))])
```
