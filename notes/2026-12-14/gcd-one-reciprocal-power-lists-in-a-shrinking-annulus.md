# Gcd-one reciprocal power lists with nearly all subset sums distinct in a shrinking annulus

There are explicit irreducible reciprocal signed polynomials $P_k$ for which every conjugate approaches the unit circle, a minimal signed zero word has spacing gcd one, and the following estimate holds at **every** width $a$:
```math
       D_a\ge\big(1-O(k(4/9)^k)\big)a .
```
Here $D_a$ counts the maximum number of original positions with distinct binary subset sums. For each $k$ the same estimates and the minimal word occur at unbounded eligible primes, and their multiplicative orders can exceed $(\ln p)^4$. The bound allows widths arbitrarily large compared with the degree. The measures of these marks grow exponentially in $k$; the uniform lower bound for marks of arbitrarily small logarithmic measure remains open.

A second family has limiting measure below two and retains at least one quarter. A larger class of signed words with two reversed blocks retains more than 14.72 percent, with unrestricted block degree and number of terms. A gcd counting the multiplicities above a finite menu of residue orders gives an explicit percentage for arbitrary marked polynomials. An independent estimate bounds the measure of two reversed blocks purely in terms of the block measure, its degree and the stride.

## Construction and irreducibility

Let $k\ge1$, $E=2^{k+3}$, $e_j=E8^{j-1}$ for $1\le j\le k$, $e=e_k$, and $N=e^4$. Put
```math
 \begin{split}
 f(X)&=1+X+X^2,\qquad g(X)=1+X+X^3+X^5+X^6,
 \\ A(X)&=f(X)\prod_{j=1}^k g(X^{e_j}),\qquad D=\deg A=2+6\sum_j e_j,
 \\ P_k(X)&=A(X)(1+X^N+X^{2N})-2X^N(1+X^D).
 \end{split}
```
The digit choices in $A$ give distinct exponents, since the degree contributed by all preceding factors is less than the next $e_j$. Also $D<7e<N$. The support of $P_k$ consists of three translates of the support of $A$, with precisely two negative coefficients, at the ends of the middle translate. It has $s_k=9\cdot5^k$ terms and is monic, reciprocal and constant-one. Its first two exponents are zero and one.

Modulo two, $g=f^3$. Frobenius at the powers of two $e_j,N$ therefore gives
```math
                   \overline P_k=\overline f^{\,1+3\sum_j e_j+N}.
```
The quadratic $\overline f$ is irreducible. For a primitive third root $\omega$, the degree satisfies $D\equiv2\bmod 3$, and
```math
             P_k(\omega)=-2\omega^N(1+\omega^2)
                        =2\omega^{N+1}.
```
If $P_k$ had two nonconstant monic integral factors, each would reduce to a positive power of $\overline f$ and evaluate to a multiple of two in $\mathbb Z[\omega]$. Their product would be divisible by four there, contradicting the displayed identity. Thus $P_k$ is irreducible. It is nontorsion, for instance by the exterior zero count below for large $k$, and for every $k$ also by Kronecker's theorem and the following cyclotomic exclusion. A cyclotomic polynomial reducing to a power of $\overline f$ must have order $3\cdot2^j$: after removing the two-part the odd-order roots retain their exact order in characteristic two. For $j\ge1$ its degree is a power of two, and at $j=0$ its degree is two. Here $\deg P_k=2+6\sum_j e_j+2N$ is twice an odd integer greater than one.

The word $P_k$ is itself minimal at a root. A zero signed subword would be a polynomial multiple of $P_k$ of degree at most $\deg P_k$, hence it would be the whole word up to sign. Consequently at every width greater than $\deg P_k$ the minimal signed relations have spacing gcd one. Each intact translate of its support precludes dissociation; a single omitted site meets at most $s_k$ translations. Thus
```math
                 a-D_a\ \ge\ (a-\deg P_k)/s_k
                 \qquad(a>\deg P_k).
```
In particular the limiting deficit as a function of $k$ has exponential upper and lower bounds, although the list remains genuinely colliding.

## All conjugates lie in a shrinking annulus

Put $r=\exp(-3/E)$. For $|z|\le r$ we have $|f(z)|\ge(1-r)^2>E^{-2}$ by its two circle roots. Also $|z|^{e_j}\le16^{-8^{j-1}}$, since $\exp(3)>16$. The total of $|g(z^{e_j})-1|$ over $j$ is at most $(16/15)\sum_{i\ge1}16^{-i}<1/2$. The product of the absolute values is therefore at least one half. Since $N\ge E^4$, $1-r^N-r^{2N}>1/2$ and $4r^N<1/(4E^2)$. Hence
```math
 |A(z)(1+z^N+z^{2N})|>1/(4E^2)>|2z^N(1+z^D)|.
```
This excludes zeros throughout the closed disk. Reciprocity puts every conjugate strictly between $r$ and $1/r$ in modulus.

## A lower bound from the leading block

For any monic polynomial $J$ let $M(J)$ be its Mahler measure. The exterior root of $g$ has magnitude $b>3/2$. Indeed $g(X)/X^3=t^3+t^2-3t-1$ with $t=X+X^{-1}$. This cubic has one root below $-2$ and one in each of $(-2,0),(0,2)$ by its signs. Also $g(-3/2)=-5/64$ and $g(-2)>0$. Thus $g$ has exactly one exterior root and $M(A)=b^k$.

Use $R=2^{1/(4e)}$. Each exterior root of $A$ has modulus at least $b^{1/e}>R^2$. All its remaining roots have modulus at most one. Consequently, at every $|z|=R$,
```math
                     |A(z)|\ge (R-1)^D\ge(8e)^{-D}.
```
Dividing $P_k(z)$ by $z^{2N}A(z)$ on the same circle gives absolute difference from one bounded by
```math
             R^{-N}\big(1+R^{-N}+2(1+R^D)(8e)^D\big)<1/2 .
```
For the last inequality $R^D<4$ and $R^N=2^{e^3/4}>32(8e)^{7e}$ for dyadic $e\ge16$. The exponent inequality holds at 16 and persists on doubling.

For a monic $B$ of degree $l$, the circular mean of $\ln |B(Re^{it})|-l\ln R$ equals $\sum_{B(z)=0}\ln^+(|z|/R)$ by Jensen's formula. It lies between $\ln M(B)-l\ln R$ and $\ln M(B)$. The leading-block comparison proves
```math
              \ln M(P_k)\ge\ln M(A)-D\ln R-\ln2
                          > k\ln(3/2)-\tfrac{11}{4}\ln2.
```
In the other direction Parseval gives $M(P_k)\le\sqrt{s_k}=3\cdot5^{k/2}$. Applying the signed-support covering bound $1-D_a/a=O((1+\ln M)/M^2)$ yields the stated fraction uniformly in width. [Signed-support covering inequality on the original positions](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md#numerical-constant-and-integer-amplification)

For each fixed $k$, the completely splitting primes have positive density. On a dyad $T<p\le2T$, the log product of the nonzero norms of $\alpha^j-1$ up to $j=\lceil(\ln(2T))^4\rceil$ is $O_k((\ln T)^8)$ for a root $\alpha$ of $P_k$. It follows that only $O_k((\ln T)^7)$ primes in the dyad can reduce any of these powers to one. At the remaining splitting primes all reductions have order above $(\ln p)^4$. For $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, any nonzero native signed reading has norm at most $a^{\deg P_k}M(P_k)^a<p$ eventually at fixed $k$. All binary equalities agree with the native ones. In particular one may take $a/\deg P_k$ arbitrarily large first, or along a diagonal sequence with $k\to\infty$. Euler's totient of the order divided by $\lceil\log_2p\rceil$ also tends to infinity, since $\phi(u)\ge\sqrt{u/2}$. [Splitting-prime and order estimate](../2026-12-13/the-worst-primitive-relation-count-at-high-order-prime-multipliers.md#why-the-sieve-threshold-disappears-from-the-final-equality)

The following certificate checks the fixed building blocks and a smaller instance of the same irreducibility argument, with $e_1=4$ and $N=32>D$.

~~~gp
f=x^2+x+1; g=x^6+x^5+x^3+x+1; w=Mod(x,f);
if(Mod(1,2)*(g-f^3)!=0||subst(g,x,-3/2)!=-5/64,error("building blocks"));
A=f*subst(g,x,x^4); D=poldegree(A); N=32; P=A*(1+x^N+x^(2*N))-2*x^N*(1+x^D);
if(D!=26||Mod(1,2)*(P-f^(1+3*4+N))!=0,error("Frobenius"));
if(subst(P,x,w)!=2*w^(N+1)||!polisirreducible(P)||Polrev(Vec(P))!=P,error("irreducibility"));
if(sum(i=0,poldegree(P),abs(polcoef(P,i)))!=45||vecmax(abs(Vec(P)))!=1,error("signed support"));
~~~

## A bounded-measure family below two

For dyadic $N\ge4$ let $A(Y)=1+Y+Y^2-Y^3$, let $`A^*(Y)=Y^3A(1/Y)`$, and form
```math
           T_N(X)=A(X^N)+XA^*(X^N),\qquad S_N(X)=T_N(X)/(1+X).
```
These give irreducible reciprocal marks with all conjugate moduli tending to one, with both gcds equal to one, and with limiting measure strictly below two. For all sufficiently large $N$, **at least one quarter** of the positions have distinct sums at every width. The minimal eight-term collision at each mark gives limiting dissociated fraction at most $7/8$.

Indeed $T_N$ is monic reciprocal of odd degree and vanishes at $-1$. Modulo two the polynomial $S_N$ equals $(1+X)^{3N}$. Differentiation at $-1$ gives $S_N(-1)=T'_N(-1)=2+6N$. Hence $S_N(X-1)$ is Eisenstein at two. Its constant is one before translation. Its degree $3N$ and its reduction show it cannot be cyclotomic: the only cyclotomic polynomials whose roots all reduce to one modulo two have two-power order and two-power degree. The first two coefficients of $S_N$ are 1 and $-2$, so its exponent gcd is one. Through position $N-1$ its coefficients after the constant alternate between $-2$ and 2, since $T_N$ begins $1-X$. A signed multiple of $S_N$ of degree at most $3N+1$ must be $(u+vX)S_N$ with integral $u,v$. The interior of the alternating run forces $2|u-v|\le1$, so $u=v$. Only the whole word $\pm T_N$ can give a nonzero signed subword of the host. It is minimal and has spacing gcd one. Counting translates gives the asserted upper bound, and the splitting-prime construction above applies verbatim.

For every fixed $r<1$, the polynomials $T_N$ tend uniformly to $1-X$ on $|X|\le r$. The same zero exclusion and reciprocity put the roots of $S_N$ in an arbitrarily thin annulus about the unit circle. The logarithmic Mahler measures of $T_N$ converge to that of $`A(Y)+XA^*(Y)`$ by the Boyd–Lawton specialization theorem. On $|Y|=1$ the two coefficients of the linear polynomial in $X$ have equal absolute values. Jensen's formula in $X$ therefore gives $\ln M(A)$ for the bivariate mean. Since the discarded factor $1+X$ has measure one, $M(S_N)\to M(A)$. The unique positive real root $b$ of $Y^3-Y^2-Y-1$ lies between $11/6$ and 2; the two other roots are conjugate nonreal of modulus $b^{-1/2}$. Thus $M(A)=b$. [Boyd–Lawton theorem and quantitative specialization estimates](https://aif.centre-mersenne.org/articles/10.5802/aif.3611/)

In the signed-support covering inequality take $q=4/5$ and $t=29/30$. Eventually $M(S_N)>11/6$ and $M(S_N)^6>37$. With $z=q^{37}$ the exact inequality
```math
      \left(\frac{1+q(1-t)}{1+2z/(1-z^3)}\right)^4t^3>1
```
certifies more than $3/4$ before threefold amplification, giving the quarter of the original sites. [Covering bound and integer amplification](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md#numerical-constant-and-integer-amplification)

~~~gp
N=8; A=1+y+y^2-y^3; B=Polrev(Vec(A),y); T=subst(A,y,x^N)+x*subst(B,y,x^N); S=simplify(T/(1+x));
if(poldegree(S)!=3*N||S!=Polrev(Vec(S))||!polisirreducible(S)||subst(S,x,-1)!=2+6*N,error("bounded family"));
if(Mod(1,2)*(S-(1+x)^(3*N))!=0||polcoef(S,2)!=2||polcoef(S,3)!=-2,error("bounded profile"));
if(polsturm(A)!=1||subst(A,y,11/6)<=0||subst(A,y,2)>=0,error("measure interval"));
q=4/5; t=29/30; z=q^37; if((11/6)^6<=37||((1+q*(1-t))/(1+2*z/(1-z^3)))^4*t^3<=1,error("quarter"));
~~~


## A positive percentage for every signing with a specified pair of reversed blocks

Let $N\ge4$ be a power of two and $d$ a positive integer. Take any signed polynomial $A$ of degree $d$ with constant 1, leading coefficient $-1$, reduction $(1+Y)^d$ modulo two, and $A(1)\equiv2\bmod4$. Its support consists of all binary submasks of $d$. For every eligible input having the signed zero word $`T_N(X)=A(X^N)+XA^*(X^N)`$ on its prefix, more than **14.72 percent** of its original positions have distinct binary sums. For an algebraic root of $S_N=T_N/(1+X)$ the same bound holds at every width. The bound is independent of $N$, $d$, and all coefficient signs.

Indeed $S_N$ is monic reciprocal and $\overline S_N=(1+X)^{dN}$. Differentiating gives $S_N(-1)=A(1)+N(dA(1)-2A'(1))\equiv2\bmod4$. Hence $S_N(X-1)$ is Eisenstein at two. A cyclotomic polynomial with this reduction must have two-power order and two-power degree. This would force $d$ to be a power of two. But the support of $A$ would then consist of just its endpoints of opposite signs, forcing $A(1)=0$. Thus $S_N$ is nontorsion. Its first coefficients are 1 and $-2$, and the same alternating run as in the cubic example forces minimality of the signed host and spacing gcd one. At the eligible prime input the mark is $S_N$, since $x\ne-1$. For any fixed $r<1$, the bounds $`|A(z^N)-1|,|A^*(z^N)+1|\le r^N/(1-r^N)`$ hold at $|z|\le r$ independently of $d$. Thus the shrinking annulus persists uniformly as $N\to\infty$.

## A percentage from one polynomial gcd, including multiplicities

For any monic nontorsion irreducible unit polynomial $P$ of degree $D$ and an odd positive integer $m$, define
```math
 f=\deg\gcd\big(\overline P,(X^m-1)^D\big),\qquad \eta=f/D,
 \qquad J=\left\lceil8\eta^{-1}\log_2(4/\eta)\right\rceil .
```
When $f>0$ the following bounds hold simultaneously:
```math
       m\log_2 M(P)\ge
       \max\{2^{-\lceil1/\eta\rceil},1/J\}.
```
For a finite menu of odd orders one can take $m$ to be their least common multiple. The gcd then counts every marked degree belonging to those orders even if the remaining degrees are spread among distinct roots of unbounded orders. These bounds are quantitative versions of the sparse-gcd approach. [Sparse gcd bounds at any prime](../2026-12-13/a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md)

Take all conjugates $\beta$ of a root of $P$ over $\overline{\mathbb Q}_2$, with $v(2)=1$, and put $\gamma=\beta^m$. The monic power polynomial on the $\gamma$ has integral coefficients, and its reduction has 1 as a root of multiplicity exactly $f$. Hensel's factorization separates the factor reducing to $(X-1)^f$ from the coprime remainder over $\mathbb Z_2$. Every root of this factor satisfies $v(\gamma-1)\ge1/f$, by evaluating the congruence modulo two at its integral root. Write $q$ for the least power of two at least $f$, so $f\le q<2f$. For each of the $f$ selected conjugates,
```math
            v(\gamma^{2^jq}-1)\ge q/f+j\qquad (j\ge0).
```
Indeed one squaring changes a lower bound $u$ on the depth to at least $\min(2u,1+u)$. Use the successive lower bounds $2^s/f$ up to $q/f$, then increase by one at each remaining step. The nonzero integer norm of $\gamma^{2^jq}-1$, taken over the original $D$ embeddings, has valuation at least $q+jf$. Its archimedean absolute value is at most $2^D M(P)^{m2^jq}$. Taking $j=\lceil D/f\rceil$ proves the first estimate.

For the second use the polynomial $V(X)=\prod_{i=1}^{J-1}(X^i-1)^{J-i}$ of degree $K=J(J^2-1)/6$. On the circle $|V(X)|\le J^{J/2}$ by the Vandermonde determinant on $1,X,\ldots,X^{J-1}$ and Hadamard's inequality. At general $z$ the bound gains only $\max(1,|z|)^K$ by the maximum modulus principle. For each chosen conjugate and every $i\ge1$ we have $v(\gamma^{iq}-1)\ge q/f$ by divisibility. Comparing the two estimates for the norm of $V(\gamma^q)$ gives
```math
       m\log_2 M(P)\ge
       \frac{3\left(J-1-(D/q)\log_2 J\right)}{J^2-1}.
```
For $u=1/\eta\ge1$ and $L=\log_2(4u)$ we have $J\le9uL\le(4u)^3$, using $L\le2u$. Hence $(D/q)\log_2 J\le3uL\le3J/8$. Since $J\ge16$ the last display exceeds $1/J$.

For the preceding signings $f=D$ and $m=1$. The first inequality gives $M(S_N)\ge\sqrt2$. With $q=39/50$, $t=97/100$, $z=q^{32}$, the comparison below gives more than $92/125$ in the covering inequality after fivefold amplification. Division by five gives the asserted 14.72 percent. [Covering inequality and integer amplification](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md#numerical-constant-and-integer-amplification)

~~~gp
q=39/50; t=97/100; z=q^32; if(((1+q*(1-t))/(1+2*z/(1-z^3)))^125*t^92<=1,error("14.72 percent"));
N=4; A=1+y+y^4-y^5; B=Polrev(Vec(A),y); T=subst(A,y,x^N)+x*subst(B,y,x^N); S=simplify(T/(1+x));
if(!polisirreducible(S)||Mod(1,2)*(S-(1+x)^20)!=0||subst(S,x,-1)%4!=2,error("second signing"));
~~~

## Combining finitely many gcd classes at the original width

For each odd $r$ let $\eta_r$ be the fraction of $D$ belonging to roots of exact order $r$ in the reduction of $P$ over $\overline{\mathbb F}_2$, with multiplicities. It is computable as $`\deg\gcd(\bar P,\bar\Phi_r^{\,D})/D`$. The fractions sum to one since $P$ has unit constant term.

Suppose a finite set $E$ of odd orders accounts for a total fraction $\eta>0$, and let $S=\sum_{r\in E}r$. Set
```math
         h_E=\frac{\eta}{9S\log_2(4S/\eta)}.
```
Then $\log_2 M(P)\ge h_E$. Indeed for some $r\in E$ we have $\eta_r/r\ge\eta/S$. In the single-gcd bound take $m=r$ and count at least $\eta_rD$ degrees. The estimate $J\le9\eta_r^{-1}\log_2(4/\eta_r)$ proves the claim. This bound only charges the sum of the orders. The single test at their least common multiple can give a stronger value when the orders share factors.

More generally, write $U=\sum_r\eta_r/r$ for the mean reciprocal order over all $D$ roots. There is a bound in terms of this single number even when the list of actual orders varies:
```math
              \log_2 M(P)\ge h_U=\frac{U^2}{36\log_2(16/U^2)} .
```
In fact $L=\lceil1/U\rceil$ gives $1/(2L+1)<U/2$. The $L$ odd orders up to $2L-1$ therefore contribute at least $U/2$ to the sum. Some such $r$ has $\eta_r/r\ge U/(2L)\ge U^2/4$. Apply the same one-order estimate. This argument requires no restriction on the orders of the other roots.

Every proved lower bound $h>0$ on $\log_2 M(P)$ gives at least
```math
        \frac{0.736}{\lceil5/(2h)\rceil}\,a
```
positions with distinct subset sums at each original prime width $a$ marked by $P$. Indeed choose the amplification integer $k=\lceil5/(2h)\rceil$, so that $M(P)^{2k}\ge32$. The rational covering estimate above gives $92/125=0.736$ at the amplified measure and division by $k$ gives the fraction at the original powers. In particular if all reduced roots have order dividing $m$, the bound with $f=D$ gives at least $0.1472a/m$ sites. Every sequence with a vanishing fraction of dissociated sites must have $U\to0$. Equivalently, for each fixed bound on residue order the total degree fraction at or below that bound must tend to zero. The general positive fraction on sequences with this last property remains open. [Integer amplification and prime transfer](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md#numerical-constant-and-integer-amplification)

## A measure bound for two reversed blocks with arbitrary reduction

For any real integer polynomial $A$ with nonzero constant and leading coefficients and degree $d\ge1$, write $`A^*(Y)=Y^d A(1/Y)`$ and $h(A)=\ln M(A)$. For even $N\ge2$ put $`T(X)=A(X^N)+XA^*(X^N)`$. Then
```math
 (1-2/N)h(A)-\frac2N\ln\!\left(\tfrac32(Nd+1+\sqrt N d)\right)
       \le h(T)\le h(A)+\frac{\ln2}{N}.
```
This bound allows every coefficient and every support, including reciprocal $A$ and roots on the unit circle. In particular the difference tends uniformly to zero for blocks with $h(A)=O(1)$ and $\ln(d+1)=o(N)$. For arbitrary blocks with a nontorsion nonreciprocal irreducible factor, Smyth's bound $M(A)\ge\theta$, where $\theta$ is the real root of $Y^3-Y-1$, gives a uniform positive lower bound for $h(T)$ as soon as $N\to\infty$ and $\limsup(\ln d)/N<(\ln\theta)/2$. This lower bound transfers to a specified irreducible factor when it supplies the whole positive measure of $T$ and its multiplicity is bounded. [Smyth's nonreciprocal measure theorem](https://doi.org/10.1112/blms/3.2.169)

For the proof put $`B=A^*`$ and $F(Y)=A(Y)^N-YB(Y)^N$. Multiplication over the $N$ roots of $X^N=Y$ gives $F(Y)=\prod_{X^N=Y}T(X)$. Integrating on the circle gives $h(F)=Nh(T)$. Also $|A|=|B|$ there, proving $h(F)\le Nh(A)+\ln2$. For the reverse inequality use
```math
 W=AF'-N A'F=B^{N-1}\left(-AB+NY(A'B-AB')\right).
```
The bracket is a nonzero integral polynomial by its constant term. Its logarithmic measure is nonnegative, giving $h(W)\ge (N-1)h(A)$. On the other hand $W/(AF)=F'/F-NA'/A$. Each logarithmic derivative is a sum of reciprocal linear terms counted with multiplicity. With normalized circle integration, every complex $z$ satisfies
```math
  \int |e^{it}-z|^{-1/2}\,\frac{dt}{2\pi}\le\tfrac32 .
```
Rotate $z$ to the nonnegative real axis. On $|t|\le\pi/2$ the distance is at least $|\sin t|\ge2|t|/\pi$. On the rest of the circle it is at least one. Apply $|\sum u_i|^{1/2}\le\sum |u_i|^{1/2}$ followed by Jensen's inequality for the logarithm. Since $\deg F=Nd+1$, this gives
```math
   h(W)-h(A)-h(F)\le
        2\ln\!\left(\tfrac32(Nd+1+\sqrt N d)\right).
```
The logarithms and half powers are integrable at the finitely many exceptional points. Combining the two estimates for $W$ proves the claim.

~~~gp
N=4; A=1+2*y-y^3; B=Polrev(Vec(A),y); F=A^N-y*B^N; T=subst(A,y,x^N)+x*subst(B,y,x^N);
if(polresultant(x^N-y,T,x)!=F||A*deriv(F,y)-N*deriv(A,y)*F!=B^(N-1)*(-A*B+N*y*(deriv(A,y)*B-A*deriv(B,y))),error("power product and derivative"));
~~~
