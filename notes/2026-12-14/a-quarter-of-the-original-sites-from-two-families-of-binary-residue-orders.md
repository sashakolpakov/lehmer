# A quarter of the original sites from two families of binary residue orders

Let $P$ be any monic irreducible nontorsion unit polynomial of degree $d$. Count **distinct** roots of its reduction over $\overline{\mathbb F}_2$, even when the reduction has multiple roots. Write $r_3$ for the number of roots whose order is a positive power of three, and $r_5$ for the number whose order is a power of five, including order one. If
```math
                         r_3+r_5\ \ge\ 29d/30,
```
then $M(P)>6/5$. The exponents of three and five are unrestricted. The remaining roots may have any order or multiplicity.

For the prime problem take $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$ and a multiplier $x$ modulo $p$ of order at least $n$. Site $i$ represents $x^i$ for $0\le i<a$. A mark is a root of an irreducible factor $P$ of a signed relation with $P(x)=0$ modulo $p$. The weighted cap requires the sum of $2^{-|S|}$ over the nonempty subsets $S$ representing each residue to be at most one.

For a positive Salem mark this retains **every fourth original position with distinct binary sums**, and at least $\lceil4a/11\rceil$ positions satisfying the weighted cap on the same prefix. In arbitrary signature at least $0.67a/9$ positions have distinct sums. An example directly in the prime cycle is any signed zero word consisting of two completely occupied disjoint intervals, each of length $3^j$, whose starting positions differ by $5^s$. All signs are arbitrary. The length, separation, prime and degree can grow, and the whole prefix receives the stated bound. There are positive Salem marks of unbounded degree on these supports. [Mark transfer at eligible prime prefixes](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix) · [Unbounded-degree examples and the two-block factorization](shortening-odd-prime-power-periods-in-signed-relations.md#an-arbitrary-number-of-terms-with-no-penalty-in-the-fraction)

## Counting the highest primitive order separately

Let $\alpha$ be a root of $P$ and $H=\ln M(P)$. We use the elementary norm comparison for an integer polynomial $W$ and an integer $m\ge1$,
```math
       |N_{\mathbb Q(\alpha)/\mathbb Q} W(\alpha^m)|
          \le \|W\|_{\{|z|=1\},\infty}^{d}\exp(m\deg(W) H).
```
This follows by the maximum modulus principle inside and outside the circle. For the lower bound, if the reduction of $W(X^m)$ kills $f$ distinct residue roots of $P$, the multiplication matrix on $\mathbb Z[X]/P$ has nullity at least $f$ modulo two. Its determinant is divisible by $2^f$. All auxiliary polynomials below are products of cyclotomic polynomials, so these determinants are nonzero.

First suppose $r_3\ge d/2$. Let $L=3^t$ be the largest order present in this group. All $f=2L/3$ primitive $`L`$th roots occur, since 2 has multiplicative order $2\cdot3^{t-1}$ modulo $3^t$. The order formula follows from $v_3(4^j-1)=1+v_3(j)$. Set $m=L/3=f/2$. Raising to $m$ takes these $f$ roots to primitive third roots and the other $g=r_3-f$ counted roots to one. There are at most $m$ distinct roots of order dividing $m$, so $0\le\sigma=g/f\le1/2$.

Use the degree-64 polynomial
```math
 U(Z)=(1-Y)^4(1+Y+Y^2)^7(1+Y)^2(1-Y+Y^2)^4(1-Y^2+Y^4),
                         \qquad Y=Z^2 .
```
The $f$ primitive-root positions contribute at least $19f$ to the $2$-adic valuation of the norm. Indeed $1+Z^2+Z^4=\Phi_3(Z)\Phi_6(Z)$ contributes twice per copy, and each $\Phi_{12}(Z)=1-Z^2+Z^4$ and $\Phi_{24}(Z)=1-Z^4+Z^8$ contributes once. The $g$ positions reduced to one contribute at least $10g$. Here each $1-Z^2$ contributes twice using $1-Z$ and $1+Z$, and $1+Z^2$ contributes once per copy. The exact unit-circle bound is $`\|U\|_\infty<35`$, as checked below. Consequently
```math
     32 H > (19+10\sigma)\ln2-(d/f)\ln35
            \ge (19+10\sigma)\ln2-2(1+\sigma)\ln35
            \ge 24\ln2-3\ln35 .
```
The last expression uses $10\ln2-2\ln35<0$ at the endpoint $\sigma=1/2$. The integer comparison $2^{24}>35^3(6/5)^{32}$ gives the result.

Otherwise $r_5\ge7d/15$. Let $L$ be the largest five-power order counted, with $L=1$ allowed. Here $L\le5r_5/4$ since the largest nontrivial orbit has $4L/5$ roots. This uses $v_5(2^{4j}-1)=1+v_5(j)$. The degree-32 polynomial
```math
       W(Z)=(1-Y)^8(1+Y)^4(1+Y^2)(1+Y+Y^2),\qquad Y=Z^2 ,
```
has $`\|W\|_\infty<29`$. At $Z=\alpha^L$ the first three factors contribute at least $21r_5$ to the $2$-adic valuation of the norm, by factoring $1-Z^2$ as above. Thus
```math
               40H>21\ln2-(15/7)\ln29>40\ln(6/5).
```
Here the last comparison follows from $2^{147}>29^{15}(6/5)^{280}$.

## Returning to the original sites

For the two full blocks the binary polynomial is, up to an initial monomial,
```math
                       (X^{5^s}-1)(X^{3^j}-1)/(X-1).
```
Its roots are simple and have exactly the two allowed sorts of orders. Every marked factor therefore satisfies the criterion, including at inputs where every signed return is long. At a positive Salem root $b=M(P)>6/5$, $b^4>2$ gives ordinary dissociation by the largest term. For the weighted cap take sites $e_i=\lfloor11i/4\rfloor$, $i\ge0$. Uniformly in $i$ the sum of the powers on sites at least two selected positions before $i$, divided by $b^{e_i}$, is less than
```math
          \sum_{j\ge2}(5/6)^{\lfloor11j/4\rfloor}
          =\frac{11264815625}{11302881516}<1 .
```
Each positive target therefore admits at most two choices for the largest site in a representing subset: the intervals from the largest power to the sum of all powers through that site have overlap at most two. Summing weights after removing that site proves the cap by induction at odds $1/2$, counting the empty subset at zero before the induction. Native equality of subset sums transfers the same bound at the prescribed prime width. In arbitrary signature the extraction bound at $H>\ln(6/5)$ gives the stated $0.67a/9$. [Largest-site interval test](the-density-of-a-mask-from-largest-term-comparisons.md#the-optimal-mask-for-a-largest-digit-interval-test) · [All-signature selection](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

## Gcd-one examples where the shortest signed relation grows

Take $k=3^j-1$ with $j\ge1$, $m=5^s>k$, and
```math
             A(X)=X^k-\sum_{i=0}^{k-1}X^i,\qquad
             F(X)=X^m A(X)+X^k A(1/X).
```
Write $\rho$ for the positive root of $A$ and $b$ for the Salem root of $F$. The two-block construction gives $1<\rho<2$, $F(2)>0$, and a unique root $b>1$. At $\rho$, the second term of $F$ is $1-\sum_{i=1}^k\rho^i<0$. Thus $b>\rho$ and
```math
                      \sum_{i=1}^k b^{-i}<\sum_{i=1}^k\rho^{-i}=1 .
```
In any signed relation with at most $k+1$ sites the largest power would exceed the sum of all smaller powers. Every signed relation therefore uses at least $k+2$ sites at every width. The explicit word $F$ has $2k+2$ sites. It is primitive, since two nonempty complementary zero subwords would together require at least $2k+4$ sites. Its support contains consecutive sites, so the spacings of minimal signed relations have gcd one on every prefix containing $F$. [Salem root and signature](shortening-odd-prime-power-periods-in-signed-relations.md#an-arbitrary-number-of-terms-with-no-penalty-in-the-fraction)

In fact at least $\lceil(1-1/k)a\rceil$ of the original sites have distinct subset sums. Omit one residue class of positions modulo $k$, choosing a smallest class. At a retained position divide all earlier powers by the current one, and write $q=1/b$. In each preceding block of $k$ positions one distance class $`t\in\{1,\ldots,k-1\}`$ is missing. The total is bounded by
```math
                 \frac{q+\cdots+q^k-q^t}{1-q^k}<1,
```
because $q+\cdots+q^k<1$ and $q^t>q^k$. Thus the retained powers form a superincreasing sequence. The weighted cap holds on the entire prefix since $b>\rho\ge(1+\sqrt5)/2$. [Full weighted cap above the golden ratio](full-weighted-subset-bounds-below-the-golden-ratio.md)

For each $j,s$ these conclusions occur at arbitrarily large eligible primes. At completely splitting primes the reduction of $b$ has order $r$ with $p\le 2^{\deg b}b^r$, from the nonzero norm of $b^r-1$. Since $b<2$, this implies $r\ge\lceil\log_2 p\rceil$ for sufficiently large such primes. When the prescribed prefix contains $F$, every signed relation in it lifts to $b$: its field norm if nonzero has absolute value at most $a^{\deg b}b^{a-1}<p$ for large $p$ at fixed $b$. Conversely each native relation specializes at the chosen residue. In particular the minimum support at these gcd-one inputs grows without bound with $j$, even as the retained fraction tends to one.

These examples distinguish a finite list of orders from a finite list of conditions on orders. For each $j$, choose $s$ large enough that the marked degree $d$ exceeds $j$, using the unbounded-degree construction above. The binary reduction is squarefree. Any fixed finite set $E$ of order values therefore accounts for at most $\sum_{r\in E}\varphi(r)$ roots, a fraction tending to zero. The two conditions “a power of three” and “a power of five” together still account for every root.

## Exact numerical checks

The exact supremum tests below use $x=\cos(\arg Y)$. The polynomials $D_3,D_5$ are the squared moduli of $U,W$ there. Sturm root counts and the positive values of the differences at $x=1$ establish the two strict bounds on the full interval.

~~~gp
D3=(2-2*x)^4*(1+2*x)^14*(2+2*x)^2*(2*x-1)^8*(4*x^2-3)^2;
D5=(2-2*x)^8*(2+2*x)^4*(2*x)^2*(1+2*x)^2;
if(polsturm(35^2-D3,[-1,1])||subst(D3,x,1)>=35^2,error("three-order envelope"));
if(polsturm(29^2-D5,[-1,1])||subst(D5,x,1)>=29^2,error("five-order envelope"));
b=6/5; if(2^24<=35^3*b^32||2^147<=29^15*b^280||b^4<=2||b^18<=23,error("degree and selection constants"));
q=1/b; if((q^5+q^8+q^11+q^13)/(1-q^11)!=11264815625/11302881516,error("weighted mask"));
~~~
