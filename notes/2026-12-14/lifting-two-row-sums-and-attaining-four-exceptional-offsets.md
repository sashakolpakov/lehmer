# Lifting two-row sums and attaining four exceptional offsets

For $b\ge2$, $k\ge1$ and a nonzero scalar $x$, let $S$ be the set of binary sums on $1,x^b,\ldots,x^{(k-1)b}$. Call an offset $1\le j<b$ exceptional if two **different pairs of values** in $S\times S$ have the same value under $(u,v)\mapsto u+x^jv$. This definition permits different binary representations of one row value. The results below concern collisions between the pairs themselves.

## One lift for every offset at a prime

Put $M=bk-1$, and let $x\in\mathbb F_p^\times$ have order $r$. Assume
```math
          p>(2k)^{3M/2},\qquad
          r>M\prod_{\ell\le 2k,\ \ell\ {\rm prime}}(1-1/\ell)^{-1}.
                                                                    \tag{1}
```
If there is any exceptional offset, one nontorsion algebraic unit $\alpha$ reducing to $x$ preserves the whole binary equality partition of the two rows **at every offset**, including the one-row partition. Thus every bound for the exceptional offsets at nontorsion units applies directly at this prime. With the usual eligibility $r\ge\lceil\log_2 p\rceil$, (1) holds eventually whenever $bk\ln(2k)=o(\ln p)$, even if $(bk)^2$ exceeds $\ln p$.

Indeed an exceptional offset supplies a nonzero signed word $F=A(T^b)+T^jB(T^b)$ with nonzero row differences at $x^b$, where the coefficients of $A,B$ belong to $`\{-1,0,1\}`$ and their degrees are less than $k$. There are at most $2k$ occupied sites, and the two residue classes are distinct. Trim its initial monomial and leading sign. The resulting monic polynomial has constant coefficient $\pm1$ and measure at most $\sqrt{2k}$ by Jensen and Parseval. Choose an irreducible factor which vanishes at $x$ modulo $p$. If $\alpha$ is a root, there is a reduction $\mathbb Z[\alpha]\to\mathbb F_p$ sending $\alpha$ to $x$.

To exclude torsion, a root of unity $\zeta$ of any nonzero rational polynomial of span $M$ and at most $t$ occupied sites satisfies
```math
               \mathop{\mathrm{ord}}(\zeta)
                 \le M\prod_{\ell\le t,\ \ell\ {\rm prime}}(1-1/\ell)^{-1}.
```
Choose a minimal vanishing subsum of the occupied terms, translate its lowest exponent to zero, and let $g$ be the gcd of the remaining exponents. The sum has at least two terms. By Mann's theorem every ratio of its roots of unity has order dividing the product of the distinct primes at most $t$. By Bézout the same is true of $\zeta^g$. For $`h=\mathop{\mathrm{ord}}(\zeta^g)`$ the normalized subsum gives $\varphi(h)\le M/g$. Since $`\mathop{\mathrm{ord}}(\zeta)\le gh`$, the bound follows from $h/\varphi(h)=\prod_{\ell\mid h}(1-1/\ell)^{-1}$. Reduction cannot increase multiplicative order, so (1) rules out a torsion $\alpha$. Mertens' product theorem bounds the displayed prime product by $O(\ln(2t))$. [Mann, *On linear relations between roots of unity*](https://doi.org/10.1112/S0025579300005210) · [Mertens' prime product formula](https://math.dartmouth.edu/~carlp/races4.pdf#page=6)

The degree $d$ of the chosen unit is at most $M$ and its logarithmic measure is at most $\tfrac12\ln(2k)$. For **any** signed difference $G$ of either one-row words or two-row words, at **any** offset, the norm satisfies
```math
           |N_{\mathbb Q(\alpha)/\mathbb Q}G(\alpha)|
                \le (2k)^d M(\alpha)^M\le (2k)^{3M/2}\lt p .
```
Consequently a difference vanishing at $x$ vanishes at $\alpha$, because otherwise its nonzero integral norm would be divisible by $p$. Conversely native equality reduces. This proves the simultaneous assertion and also preserves the distinction between two different row values.

## Exactly four exceptions

For every $4\le k\le b/2$, take a root $\alpha$ of $T^b-T-1$ and set $\beta=\alpha^b=1+\alpha$. This is a nontorsion unit, and $\beta$ has degree $b$ by Selmer's irreducibility theorem and the translation by one. The exceptional offsets are precisely
```math
                           1,\quad 2,\quad b-2,\quad b-1.            \tag{2}
```
Thus four exceptions occur even with both row width and stride tending to infinity. [Selmer, *On the irreducibility of certain trinomials*](https://doi.org/10.7146/math.scand.a-10478)

An exceptional offset gives nonzero ternary polynomials $A,B$ of degree less than $k$ with $A(\beta)=\alpha^j B(\beta)\ne0$. For $j\le b/2$, the polynomial $A(Y)-(Y-1)^j B(Y)$ has degree less than $b$, so it vanishes identically. If $B$ first has a nonzero coefficient at index $i$, the absolute value of the coefficient of $(Y-1)^jB$ at $i+1$ is at least $j-1$, by the first two binomial coefficients. Ternary coefficients on the other side force $j\le2$. For $j>b/2$ the same argument applies to $(Y-1)^{b-j}A(Y)=Y B(Y)$; both sides again have degree less than $b$. This gives $b-j\le2$.

Conversely, the identities $\alpha=\beta-1$ and
```math
              \alpha^2(1+\beta)=1-\beta-\beta^2+\beta^3
```
give signed row differences at offsets one and two. Reversing them by $\alpha^{b-j}=\beta/\alpha^j$ only multiplies the former denominator by $\beta$, keeping both degrees at most three. All the associated row values are nonzero, and every ternary polynomial is the difference of two binary words. This proves (2).

For each fixed $b,k$ there are infinitely many prime divisors of values of $T^b-T-1$ by Schur's theorem. At all sufficiently large such primes every scalar root has the same four exceptional offsets. Indeed all finitely many native nonzero differences remain nonzero by their norms. The order requirement is automatic here: $M(\alpha)\le\sqrt3<2$, hence $2^b M(\alpha)^t<p$ for all $1\le t\le\lceil\log_2p\rceil$ once $p$ is sufficiently large for $b$. Applied to the nonzero norm of $\alpha^t-1$, this excludes every such order. One can therefore first choose $b$ and $k$ arbitrarily large with $2k\le b$, and then a prime satisfying (1) and realizing (2).

For an exact finite example let $b=8$, $k=4$, $x=1000009$ and $p=x^8-x-1$. This is a 160-bit prime. Condition (1) holds: $p>8^{47}$ and the order exceeds $160$, while $31\prod_{\ell\le8}(1-1/\ell)^{-1}=1085/8$. There are 16 row values and 256 ordered endpoint pairs. In increasing offset order the numbers of different two-row values are $164,252,256,256,256,252,164$.

```gp
{
a=1000009; p=a^8-a-1; if(!isprime(p)||p<=8^47,error("prime"));
x=Mod(a,p); for(i=1,160,if(x^i==1,error("order")));
v=vector(16,n,sum(i=0,3,bittest(n-1,i)*x^(8*i)));
if(#Set(lift(v))!=16,error("one row"));
counts=vector(7,j,#Set(vector(256,n,lift(v[1+(n-1)\16]+x^j*v[1+(n-1)%16]))));
if(counts!=[164,252,256,256,256,252,164],error("two rows"));
}
```

## Sharpness at reciprocal sources

Four exceptions also occur at nontorsion units **on the unit circle**, with arbitrarily large prime stride $b$ and growing row width. Set
```math
 A(Y)=1-Y^2+Y^3,\qquad B(Y)=1-Y+Y^3=Y^3A(1/Y),\qquad C(Y)=1+Y+Y^2 .
```
The polynomials $A,B$ are coprime: their difference is $Y(1-Y)$ and neither has a root at zero or one. Let $R=A/B$. Both $A^2C$ and $B^2C$ are ternary polynomials of degree eight. Indeed
```math
          A^2C=1+Y-Y^2+Y^4+Y^5-Y^7+Y^8
```
and $B^2C$ is its reversal. Take any nontorsion root $\alpha$ of $T B(T^b)-A(T^b)$ and write $\beta=\alpha^b$. Then $\alpha=R(\beta)$. Neither $A,B$ nor $C$ vanishes at $\beta$. The two ratios $A/B$ and $(A^2C)/(B^2C)$, together with their reciprocals multiplied by $Y$, show that all four offsets in (2) are exceptional at any $k\ge10$. The reciprocal witnesses have degrees at most nine. Because $1$ is exceptional, the generated subgroup of offsets has order $b$. For $b$ greater than the effective bound $C_0\ln^8(2k)$, the four-offset theorem excludes any further exceptions. [The upper bound and offset shape](four-exceptional-offsets-for-two-rows-of-binary-powers.md#why-just-four-offsets-survive)

Such roots can be chosen on the unit circle. The cubic $B$ has negative discriminant and a real root below $-1$. Its two complex conjugate roots have modulus less than one by their product, and $A$ reverses the three roots of $B$. Hence $R$ maps the unit circle to itself without a pole, with winding number $1-2=-1$ by the argument principle. The map $z\mapsto R(z^b)/z$ has winding number $-b-1$ and therefore takes the value one at least $b+1$ distinct times. Indeed a continuous lift of its argument on one revolution traverses at least that many successive multiples of $2\pi$, counting the two ends as a single point if needed.

The number of torsion solutions in these counts is bounded independently of $b$. At a torsion pair $(u,v)$ on $u B(v)-A(v)=0$, partition the six occupied terms into minimal vanishing subsums. Their within-part exponent differences span rank two in $\mathbb Z^2$. Otherwise there is a nonzero integral vector perpendicular to every difference. Writing it as $(h,j)$, each part would still vanish throughout $(uT^h,vT^j)$. If $j=0$ this is impossible since $B(v)\ne0$. If $j\ne0$, this would give the identity $R(vT^j)=uT^h$ although $R$ has a nonzero finite zero and no cancellation there. Choose two independent differences. Each is in $[-1,1]\times[-3,3]$, so their determinant has absolute value at most six. Mann's theorem makes the corresponding two character values roots of order dividing $2\cdot3\cdot5=30$. Inverting the integer matrix after multiplication by its determinant shows that $u$ has order at most $180$. There are at most $\sum_{i\le180}\varphi(i)$ choices for $u$. Consequently for every sufficiently large $b$, a unit-circle solution with $u=\alpha$, $v=\alpha^b$ is nontorsion. It is an algebraic unit by the endpoints of its defining polynomial and its minimal polynomial is reciprocal since complex conjugation sends $\alpha$ to $\alpha^{-1}$.

There is also a small exact example independent of the asymptotic bound. At $b=k=10$, the host divided by $T-1$ is an irreducible noncyclotomic polynomial of degree 30, as the check below verifies. At least one of its roots lies on the unit circle by the winding count. For any of its roots $\alpha$, the power $\beta$ has the same degree since $\alpha=R(\beta)$. If ternary nonzero row differences $D,E$ of degree at most nine gave $D(\beta)=\alpha^j E(\beta)$, then for $j\le5$ the comparison $DB^j=A^j E$ would be an identity of polynomials: both sides have degree at most $9+3j<30$. For $j>5$ the comparison is $A^{10-j}D=Y B^{10-j}E$, of degree at most $10+3(10-j)<30$. Since $R(Y)=1+Y+O(Y^2)$, the first coefficient after the initial nonzero term of $R^t$ times any nonzero ternary polynomial has magnitude at least $t-1$. Both comparisons therefore require $\min(j,10-j)\le2$. Thus the four exceptions are exactly $1,2,8,9$.

```gp
{
A=1-x^2+x^3; B=1-x+x^3; C=1+x+x^2;
if(A^2*C!=1+x-x^2+x^4+x^5-x^7+x^8,error("first square"));
if(B^2*C!=x^8*subst(A^2*C,x,1/x),error("second square"));
f=(x*subst(B,x,x^10)-subst(A,x,x^10))/(x-1);
if(poldegree(f)!=30||!polisirreducible(f)||poliscyclo(f),error("factor"));
}
```

For each fixed $b,k$ and chosen reciprocal source, the same four offsets occur on a positive proportion of primes in every sufficiently large dyad. Take primes splitting completely in the fixed normal closure and discard primes dividing any nonzero tested row or two-row difference norm. These exclusions are finite. For $X<p<2X$, also discard prime divisors of the product of $|N(\alpha^h-1)|$ for $1\le h\le\lceil\log_2(2X)\rceil$. Its logarithm is $O_\alpha(\ln^2 X)$ from the bound $2^{\deg\alpha}M(\alpha)^h$, so only $O_\alpha(\ln X)$ dyadic primes are lost. Chebotarev gives a fixed positive proportion of completely split primes there. All remaining reductions have order at least $\lceil\log_2p\rceil$ and preserve every tested partition. The proportion is allowed to depend on the source. [Fixed-field dyadic splitting and the norm sieve](which-divisor-sets-can-occur-at-the-original-binary-width.md#many-gcds-on-primes-at-the-prescribed-width)

## Seven exceptions at arbitrarily large composite strides

The order of the subgroup generated by the exceptional offsets matters. Let $\lambda$ be the classical degree-ten Salem number between $1.17$ and $1.18$, the real root above one of
```math
 T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1 .
```
For every sufficiently large prime $g$, put $b=8g$ and take $\alpha=\lambda^{1/g}$. For **every $k\ge2000$** the exact exceptional set is
```math
                          \{g,2g,3g,4g,5g,6g,7g\}.
```
The physical stride can be arbitrarily large while its generated subgroup has order eight. [The degree-ten source and its real interval](a-56-position-collision-forces-sharp-binary-growth.md)

Indeed $X^g-\lambda$ is irreducible over $K=\mathbb Q(\lambda)$ for these $g$. Otherwise a root in an extension of degree $e<g$ has relative norm $u$ satisfying $u^g=\lambda^e$. Bézout would make $\lambda$ a $`g`$th power in $K$. Such roots have bounded degree and positive heights $h(\lambda)/g$ tending to zero, contradicting Northcott's theorem. Thus $\alpha$ is a reciprocal unit with minimal polynomial given by substitution $T\mapsto T^g$ in the Salem polynomial. At $g\nmid j$ one has $\alpha^j\notin K$ by Bézout since $\alpha^g=\lambda$. Both rows use values from $K$ before scaling by $\alpha^j$, so the addition is injective.

For $j=ig$ with $1\le i\le7$, the two rows use the ratio $\lambda^i$ and base $\lambda^8>2$. Each row has $2^k$ distinct values by the real leading digit, whereas the joint values lie in $S_{8k}(\lambda)$. Two different sums in the latter set have real separation at least $[\lambda(8k)^8/(\lambda-1)]^{-1}$: their difference has nonzero integral norm, its contracting conjugate has magnitude at most $\lambda/(\lambda-1)$, and each of its eight unit-circle conjugates has magnitude at most $8k$. The real span is below $\lambda^{8k}/(\lambda-1)$. Hence
```math
 |S_{8k}(\lambda)|\le1+\frac{\lambda}{(\lambda-1)^2}
                             (8k)^8\lambda^{8k}<4^k\qquad(k\ge2000).
```
For the last comparison use $\lambda/(\lambda-1)^2<41$, $\lambda^8<3.76$ and $\ln(4/3.76)>0.06$. At $k=2000$ one has $0.06k>\ln42+8\ln(8k)$, and the difference is increasing thereafter. Thus all seven offsets give genuine collisions between row values. For each fixed $g,k$ the same finite profile occurs at arbitrarily large eligible primes by the fixed-field reduction argument above.
