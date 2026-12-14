# Shortening an odd prime-power period modulo two

Let $P$ be the monic irreducible polynomial of a nontorsion algebraic unit, $d=\deg P$, $H=\ln M(P)$, and use bars for reduction modulo two. There is a short binary period test that covers **every marked factor** of certain signed relations. For example, if a positive Salem mark divides either sign of
```math
 X^{3^s}(X^{2u}-X^u-1)\ \pm\ (1-X^u-X^{2u}),\qquad 3^s>2u,
```
then $H>1/35$. Thus **every 25th position** has distinct binary subset sums and **every 17th** passes the weighted cap. A single signed collision with these positions suffices at the original prime. Both the end stride $u$ and the separation exponent $3^s$ are unbounded, including coprime choices. All irreducible nontorsion factors in any signature satisfy the same logarithmic measure bound. [Positive-real selections](full-weighted-subset-bounds-below-the-golden-ratio.md) · [Transfer from every eligible prime prefix](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

The same period argument gives a positive fraction for signed words of unbounded length and support. The lower bound depends on how the support factors modulo two. Whether all eligible inputs have a uniform positive fraction remains open.

## Every factor can use its own shorter period

Fix an odd prime $q$. Let $`e=\mathop{\mathrm{ord}}_q(2)`$, $w=v_q(2^e-1)$ and $C_q=q^w/e$. For any positive integers $c$, $m=cq^s$ with $s\ge0$, there is a positive $L\le c C_q d$ for which
```math
     \deg\gcd(\bar P,X^L-1)\ \ge\ \deg\gcd(\bar P,X^m-1).
```
Indeed choose $t$ to be the largest integer for which $q^t$ divides the multiplicative order of some common root of $\bar P$ and $X^m-1$, taking $t=0$ when there is none. For $t>0$ the corresponding root belongs to a field of degree at most $d$ over $\mathbb F_2$. The order of 2 modulo $q^t$ divides that degree. For $t\ge1$ this order is $e q^{\max(t-w,0)}$, since $v_q(2^{ej}-1)=w+v_q(j)$ for every positive integer $j$. Thus $q^t\le C_q d$, which also holds at $t=0$. Every common root has order dividing $L=cq^t$. The multiplicity of each such root in both binomials is exactly $2^{v_2(c)}$, proving the inequality. For $q=3$ the constant is $3/2$ and for $q=5$ it is $5/4$. This also proves the result when $q$ varies over primes for which $C_q$ is uniformly bounded.

Two previously derived estimates convert the shortened periods to positive constants. Writing $r=\deg\gcd(\bar P,X^L-1)$ and $y=r/d$, one has
```math
          H\ge \frac{d}{4L}\ln\!\left(\frac{4^y(1+4^y)}4\right).
```
For every fixed $\eta>0$, if $r\ge\eta d$ and $L\le B d$, choose any $J\ge2$ with $\ln J/(J-1)\le\eta\ln2/2$. Then $H\ge3\eta\ln2/(2B(J+1))$, which is positive even for small $\eta$. The first estimate comes from the norms of $1\pm\alpha^{2L}$ at a root $\alpha$ of $P$. The second uses the Vandermonde determinant on the first $J$ powers of $\alpha^L$. [Two cyclic resultants, equations (2) and (5)](two-cyclic-resultants-bound-the-real-salem-pair.md)

## Two blocks with equal binary supports

Let $A,B$ be signed integer polynomials of degree $k\ge1$ with $\bar A=\bar B$ and take
```math
                F=X^m A(X^u)+B(X^u),\qquad m=cq^s>ku,
```
where $c$ and the odd prime $q$ are fixed. For fixed $k$ there is a positive measure bound on every nontorsion irreducible factor of $F$, uniform over $s,u$, the supports and the signs. On reduction $\bar F=(X^m-1)\bar A(X^u)$. A factor $P$ with $d>2ku$ therefore has $\deg\gcd(\bar P,X^m-1)\ge d-ku>d/2$, even if the two displayed factors share roots. One shortened period captures that much of $P$, so the first estimate with $y\ge1/2$ gives $H\ge\ln(3/2)/(4c C_q)$.

For $d\le2ku$ write $R$ for the largest absolute value of a conjugate of the mark and $T=R^u>1$. At this conjugate the leading term exceeds the sum of the others unless
```math
  1\le\sum_{j=1}^k T^{-j}+R^{-m}\sum_{j=0}^k T^{-j}
       <\frac1{T-1}+T^{-k}.
```
The right side is less than one at $T=3$ for every $k\ge1$ and decreases thereafter. Hence $d\ln R<2k\ln3$. The house and logarithmic measure inequality $1\le(6+10d\ln R)H$ now gives $H>1/(6+20k\ln3)$. This comparison is independent of the number of occupied sites within either block. For an arbitrary signature a lower bound $H\ge h>0$ retains at least $0.67a/\lceil\ln(23)/(2h)\rceil$ of the $a$ original positions with distinct sums. [House and measure inequality](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) · [Selection at the original width](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

For $k=2$, $q=3$, $c=1$, use a split at $d=7u/2$. At $T=9/4$ the last comparison has right side $4/5+16/81<1$, so $T<9/4$. If $d\le7u/2$, then $H>1/(6+35\ln(9/4))>1/35$. If $d>7u/2$, more than $3d/7$ degrees survive at the shortened period $L\le3d/2$. Thus
```math
           H\ge\frac16\ln\!\left(\frac{4^{3/7}(1+4^{3/7})}{4}\right)>1/35.
```
For instance $4^{3/7}>9/5$, giving an argument of the logarithm exceeding $63/50$. The inequality $\ln(63/50)>13/63>6/35$ suffices. The threshold $H>1/35$ gives $25H>\ln2$ and $17H>\ln((1+\sqrt5)/2)$. The argument applies to every signing of the two equally spaced triples.

## One period with arbitrarily many prime divisors

The period can have an unrestricted prime factorization. The following condition involves only the orders which actually occur. Let $m$ be a positive integer and consider the prime-power factors $\pi^v$ of $\gcd(\bar P,X^m-1)$ over $\mathbb F_2$, including their exact multiplicities in that gcd. The odd multiplicative order $r$ of any root of $\pi$ gives $`\deg\pi=\mathop{\mathrm{ord}}_r(2)`$, with degree one for $r=1$. Fix $I,B,\lambda>0$ and $0<\eta\le1$. Suppose
```math
       \sum_{\pi^v:\,r/\deg\pi\le I}v\deg\pi\ \ge\ \eta d,
                   \qquad m/d\le B H^{-\lambda}.
```
Then $H$ has a positive lower bound depending only on these four constants. The period $m$ may grow faster than $d$. Its number of distinct prime divisors and the indices at every omitted residue root can both be arbitrarily large.

For the proof we may assume $I\ge1$ and argue along a putative sequence $H\to0$. Each selected power $\pi^v$ divides $X^l-1$ with
```math
           l=2^{\lceil\log_2 v\rceil}r,\qquad l\mid m,\qquad l\le 2Id.
```
The root has exact order $r$ and the two-part supplies the required multiplicity. Put $t=2+\lfloor\log_2 I\rfloor$. Then $l$ has at most $t$ distinct prime divisors. Indeed for odd $r>1$ the multiplicative order of 2 divides the least common multiple of the totients of the prime powers exactly dividing $r$. All those totients are even. Their product divided by their least common multiple is at least $2^{\omega(r)-1}$, where $\omega(r)$ counts distinct prime divisors. Hence $r/\deg\pi\ge2^{\omega(r)-1}$. The case $r=1$ is immediate.

We cover all selected powers by binomials of periods at most $2Id$. Write $T=m/(2Id)$. When $T\le1$ the period $m$ itself works. When $T>1$ and $m$ has $t+1$ pairwise coprime divisors $K_j\ge T$, every $l$ is coprime to some $K_j$ and divides $m/K_j$. This gives a cover with at most $t+1$ short periods.

In the remaining case at most $t$ full prime powers of $m$ are of size at least $T$. The product $b$ of its smaller full prime powers is less than $T^{2t+1}$. Indeed greedily group the small prime powers until each group product reaches $T$. Every completed group has product below $T^2$, the uncompleted group has product below $T$, and $t+1$ completed groups would give the excluded coprime divisors. Extend each $l$ to a divisor $L$ of $m$ maximal under divisibility with $L\le 2Id$. If a prime $p$ occurs to exponent $a>0$ in $m/L$, then $pL>2Id$ and $p^{a-1}\le m/(pL)<T$. The missing exponent at each large prime thus has at most $2+\log_2 T$ choices. All small prime powers together supply at most $\tau(b)$ choices for the remaining factor of $m/L$. For every $\delta>0$ the resulting number of short periods is $O_{I,\delta}(T^\delta)$. Here one uses the elementary divisor bound $\tau(b)=O_\epsilon(b^\epsilon)$ at an exponent depending on $t,\delta$. It follows by bounding $a+1\le p^{\epsilon a}$ for all sufficiently large primes and absorbing the finitely many remaining factors into a constant after decreasing $\epsilon$.

In all cases the number of periods is $O_{B,I,\lambda}(H^{-1/8})$ for $H\le1$, by choosing $\delta=1/(8\lambda)$ when $T>1$. One short period $L\le2Id$ therefore captures at least a fraction $y\gg_{B,I,\lambda,\eta} H^{1/8}$ of the degree. The Vandermonde estimate above permits $J=O(y^{-1}\ln(2/y))$ and gives $H\gg_I y^2/\ln(2/y)$. This contradicts $H\to0$.

In particular the conclusion for two blocks with equal binary supports still holds when the odd part $m_o$ of $m$ satisfies $`m_o/\mathop{\mathrm{ord}}_{m_o}(2)\le I`$ for fixed $I$, with the ratio defined as one at $m_o=1$. For $r\mid m_o$, reduction of the group of units modulo $m_o$ to that modulo $r$ has kernel of size at most $m_o/r$, by counting lifts of one. Thus $`r/\mathop{\mathrm{ord}}_r(2)\le I`$. In the branch $d>2ku$ above, the covered degree fraction is at least one half, and
```math
           (m-ku) H/d\le\ln(k+1)
```
by the height of $\alpha^m=-B(\alpha^u)/A(\alpha^u)$. The denominator cannot vanish in this branch because its degree is smaller than $d$. This gives the schedule required for $H\le1$, and the previous house estimate handles $d\le2ku$. More generally only a fixed positive fraction of the degree needs to meet the index condition in the gcd. Every fixed finite set of allowed prime divisors of $m$ gives a bounded index, regardless of their exponents: for its odd primes $q$ the coprime powers $q^{\max(0,v_q(m)-w_q)}$ all divide $`\mathop{\mathrm{ord}}_{m_o}(2)`$ by the valuation formula above.

## Removing a common divisor of the two exponents

For fixed $k$, it suffices that $m/\gcd(u,m)$ have odd part of bounded binary order index as in the preceding section. In particular this includes arbitrary powers of every prime in any fixed finite set. This gives a uniform positive fraction with no restriction on the size or prime divisors of $g=\gcd(u,m)$. The explicit constants for a single prime-power period concern $m$ itself.

Write $m_0=m/g$, $u_0=u/g$, and $y=\alpha^g$ at a nontorsion root of the original signed relation. Thus $y$ satisfies the same relation with exponents $m_0,u_0$ and has a logarithmic measure bounded below as above. It has measure at most $2(k+1)$ by the coefficient norm of this relation. Unless $A(y^{u_0})=B(y^{u_0})=0$, the normalized relation has span bounded by a constant times $d_y=[\mathbb Q(y):\mathbb Q]$. Indeed the previous house estimate and Dimitrov's bound $d_y\ln\mathrm{house}(y)\ge\ln2/4$ give $u_0\ll d_y$. If $m_0\le2ku_0$ this suffices. Otherwise the equation $y^{m_0}=-B(y^{u_0})/A(y^{u_0})$ gives
```math
      (m_0-ku_0)\,\mathrm h(y)\le\ln(k+1).
```
Here $\mathrm h$ denotes absolute logarithmic height. At each archimedean place the maximum of the two polynomial evaluations is at most $(k+1)\max(1,|y|)^{ku_0}$, and the same bound without $k+1$ holds at finite places. Using $d_y\mathrm h(y)=\ln M(y)$ proves $m_0\ll_{k,I} d_y$ as claimed. The sparse division-line theorem now supplies a uniform positive lower bound on $\ln M(\alpha)$, since $y$ satisfies a relation of at most $2(k+1)$ terms and span $O_{k,I}(d_y)$. In the common-zero case $\alpha^u$ is one of finitely many nonzero nontorsion numbers $z$ at fixed $k$. Their radicals have a uniform measure gap as well. If $w$ is the norm of $\alpha$ to $\mathbb Q(z)$, then $w^u=z^{[\mathbb Q(\alpha):\mathbb Q(z)]}$, so $w$ is nontorsion of bounded degree and $\ln M(\alpha)=[\mathbb Q(z):\mathbb Q]\mathrm h(w)$. Northcott's finiteness theorem proves the bound. [Sparse division-line theorem](../../research/lehmer-mahler-measure/a-sparse-division-line-gap-without-field-torsion-bounds.md) · [Dimitrov's house theorem](https://annals.math.princeton.edu/articles/22975)

## An arbitrary number of terms with no penalty in the fraction

More generally, suppose at least $\eta d$ degrees of $\bar P$, counted with multiplicity, divide
```math
               \prod_{i=1}^v(X^{c_i q_i^{s_i}}-1)
```
in the sense that its gcd with the displayed product has at least that degree. For fixed $v,\eta>0$ and uniformly bounded $c_iC_{q_i}$ there is a uniform positive fraction. The sum of the individual gcd degrees is at least the gcd degree with the product. Some factor therefore captures $\eta d/v$. Shorten its period and apply the Vandermonde estimate. This works even when the orders and the number of occupied sites tend to infinity.

For example let $k=3^j-1$ with $j\ge1$ and $m=5^s>k$. Take any two polynomials $A,B$ with a sign $\pm1$ at every site from zero through $k$. At every nontorsion factor of $X^m A+B$ one has
```math
                         3H>\ln(13/8).
```
Thus every positive Salem mark allows every fifth ordinary position, or every third position for the weighted cap, at every width. In arbitrary signature at least $0.067a$ sites have distinct sums. The total number $2\cdot3^j$ of terms, the block separation and all signs are unrestricted. A refined bound for these same words retains every fourth ordinary position and at least $\lceil4a/11\rceil$ weighted positions at positive Salem marks. [Refined bound and gcd-one examples](a-quarter-of-the-original-sites-from-two-families-of-binary-residue-orders.md)

Indeed $\bar A=\bar B=(X^{3^j}-1)/(X-1)$. The degree of $\bar P$ is distributed over the two binary binomials of periods $3^j$ and $5^s$. Consequently in at least one of the two periods the captured fraction $y=r/d$ is at least $11/20$ or $9/20$, respectively. For this selected binomial the period shortens to $L\le C_q r$, where $C_3=3/2$ and $C_5=5/4$. The top $q$-power order present has an orbit of size $L/C_q$ already counted in $r$. If only order one occurs use $L=1\le C_q r$.

For any such period $L$ use $W(Z)=(1-Z^4)^4(1+Z^4)$, of degree 20. The absolute integral norm of $W(\alpha^L)$ is divisible by $2^{13r}$. The reduced gcd of degree $r$ divides each of $1\pm X^L,1+X^{2L},1+X^{4L}$ modulo two, and the first three divide $1-X^{4L}$ in product up to sign over the integers. Each norm gains a factor of $2^r$ by the determinant kernel argument of the cyclic-resultant estimate. On the unit circle the supremum of $|W|$ is $C=512/(25\sqrt5)$, by maximizing $2^5|\sin t|^4|\cos t|$. At a general complex $z$ the maximum modulus principle bounds $|W(z)|$ by $C\max(1,|z|)^{20}$. Therefore
```math
          20LH\ge13r\ln2-d\ln C,\qquad
          H\ge (13\ln2-y^{-1}\ln C)/(20C_q)
```
whenever the numerator is positive. At the two displayed fractions the last lower bound exceeds $\ln(13/8)/3$ by the exact inequalities below. Since $13/8$ exceeds the golden ratio and $(13/8)^5>2^3$, the claimed periodic selections follow.

Genuine Salem marks of unbounded degree occur on these supports. As one choice take $A=X^k-\sum_{i=0}^{k-1}X^i$ and $`B=A^*`$. The polynomial $A$ has precisely one exterior zero, positive and less than two. In fact $(X-1)A=X^k(X-2)+1$, and on $|X|=1+\epsilon$ for small positive $\epsilon$ one has $(1+\epsilon)^k(1-\epsilon)>1$. Rouché counts $k$ zeros inside that circle. The factor $X-1$ accounts for the only circle root of $(X-1)A$, by $|2-z|=1$ at a circle root. The signs $A(1)<0<A(2)$ give the exterior root. For $0<t<1$, Rouché on the unit circle shows $`X^m A+tA^*`$ has only one exterior zero. At $t=1$ the limit has at most one. Its values at one and two are $2(1-k)<0$ and $2^m+3-2^{k+1}>0$, so its unique exterior root $b$ lies in $(1,2)$. Reciprocity leaves just one interior root $b^{-1}$. The minimal polynomial of $b$ has constant term of modulus one by being a monic factor of a unit polynomial, hence must contain $b^{-1}$ and is reciprocal. Its degree cannot be two because $2<b+b^{-1}<5/2$. Thus $b$ is Salem. For fixed $k$ distinct $m$ give distinct $b$ by the root equation, since $A$ and $`A^*`$ have no common positive root. Their degrees are unbounded by Northcott. Taking $j$ and then $s$ large gives both arbitrarily long support and arbitrarily large marked degree. The all-signings bound applies to the whole class.

~~~gp
C20=(512^2/3125)^10; b=13/8;
if(2^143<=C20*b^110||2^117<=C20*b^75||b^5<=2^3||b^2-b-1<=0,error("two periods"));
if((9/5)^7>=4^3||13/63<=6/35||4/5+16/81>=1,error("golden ends"));
k=8; m=25; A=x^k-sum(i=0,k-1,x^i); F=x^m*A+Polrev(Vec(A)); P=simplify(F/(x+1));
if(poldegree(P)!=32||!polisirreducible(P)||polsturm(P,[1,2])!=1||P!=Polrev(Vec(P)),error("Salem example"));
if(poldegree(gcd(P*Mod(1,2),Mod(1,2)*(x^9-1)))!=8||poldegree(gcd(P*Mod(1,2),Mod(1,2)*(x^25-1)))!=24,error("degree shares"));
~~~
