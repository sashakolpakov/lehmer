# Selection from the Boolean degree and reflection of a coefficient mask

Two tests use only the coefficient parities. All logarithms are natural. For a monic irreducible nontorsion unit polynomial $P$ put $d=\deg P$ and $H=\ln M(P)$. A bound $H\ge(\ln3)/k$ for a positive integer $k$ retains at least $2a/(5k)$ original powers with all subset sums distinct at every algebraic width $a$. At a prime this applies on the original prefix when its signed collisions lift to the marked factor. [Selection and marked-factor transfer](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

* Pad the coefficient parities of $P$ to length $N=2^b$ with $d<N\le 2d$. Regard the resulting vector as a Boolean function of the $b$ bits of the exponent. If its algebraic degree is at most a fixed $r$, there is a positive selection fraction depending only on $r$. For every **quadratic** function and $d\ge128$ the fraction is at least $1/35$. The coefficients of all the Boolean interactions can vary with the input.
* Alternatively pad a signed collision polynomial $F$ to any dyadic length $N$ at least its length. Suppose exactly one of each reflected pair of sites $e,N-1-e$ is occupied. **Every nontorsion irreducible unit factor** of every such signing retains at least one in ten original positions. For reciprocal factors the fraction is at least $2/15$. The test permits all $2^{N/2}$ choices across the pairs, with arbitrary Boolean degree and no comparison between $N$ and the marked degree.

## Reading the repeated root from a Boolean function

For $0\le e<N$, let $e_i$ be its bit at position $i$, starting at zero. Write the unique multilinear representation of the coefficient parity function in the form $f(e)=\sum_{u<N}c_u\prod_{i:u_i=1}e_i$ over $\mathbb F_2$. If $F_f=\sum_{e<N}f(e)X^e$ is nonzero and $`u_*=\max\{u:c_u=1\}`$, then
```math
                  v_{X+1}(F_f)=N-1-u_* .                             \tag{1}
```
Indeed one monomial of mask $u$ contributes $X^u\prod_{i:u_i=0}(1+X^{2^i})=X^u(1+X)^{N-1-u}$. These terms have distinct orders at one. This is the binomial representation formula for the linear complexity of a period-$`N`$ binary sequence, since the monomial at $e$ equals $\binom eu$ modulo two. [Binomial representation and its largest index](https://www.mdpi.com/2227-7390/10/5/794)

Degree at most $r\le b$ forces $`u_*\le N-2^{b-r}`$, and hence multiplicity at least $2^{b-r}-1$. This bound also holds at arbitrary Boolean degree if no monomial uses **all** of the highest $r$ bits. In that case the stronger $`u_*<N-2^{b-r}`$ gives multiplicity at least $2^{b-r}$. This latter condition means that in every column indexed by the low $b-r$ bits, the sum over the high $r$ bits is zero. All other interactions in the column can vary freely.

For a host of degree $D$ with $P\mid F$ and full-degree reduction, the marked multiplicity is at least $v_{X+1}(\bar F)-(D-d)$, or one can compute the multiplicity of $\bar P$ directly. To use a large host multiplicity alone, the loss to its other factors has to be included.

## A stride chosen from the multiplicity

For a power of two $q\ge1$ put $g=\min(q,v_{X+1}(\bar P))$. For an integer $J\ge2$ write
```math
 A_J=\sum_{i=1}^{J-1}(J-i)(1+v_2(i)),\qquad D_J=J(J^2-1)/6 .
```
Then
```math
        qD_J H\ \ge\ g A_J\ln2-\tfrac12 dJ\ln J.                    \tag{2}
```
Indeed for odd $w$ and $i=2^t w$, factor $X^{qi}-1$ as $X^{qw}-1$ times $X^{2^j qw}+1$ for $0\le j<t$. Each binomial has a gcd of degree at least $g$ with $\bar P$ at two. Its nonzero integer resultant with $P$ is divisible by $2^g$ by the nullity of multiplication on the reduced power order and Smith normal form. On the unit circle the product $\prod_{i=1}^{J-1}(1-X^{qi})^{J-i}$ has modulus at most $J^{J/2}$ by Hadamard on the Vandermonde at $1,X^q,\ldots,X^{(J-1)q}$. Its degree is $qD_J$. The maximum principle inside the circle and reversal outside give (2) by taking the product over the roots of $P$. [Consecutive-point Vandermonde estimate](a-mahler-bound-from-many-short-primitive-orders-at-one-prime.md#a-finite-inequality)

Take $q=2^{b-r}$ when $b\ge r+1$, so $g\ge q-1\ge q/2$ and $d/q<2^r$. Since $A_J\ge J(J-1)/2$, choosing $J$ large enough in terms of $r$ gives the uniform positive bound. For $b\le r$ there are only bounded degrees, and Northcott finiteness gives a gap in these degrees by applying it below a fixed measure threshold. In the quadratic case and $d\ge128$, $q\ge64$ and $d/q<4$. With $J=21$, $A_J=378$ and $D_J=1540$, (2) gives
```math
             H\ge\frac{(63/64)378\ln2-42\ln21}{1540}
                       >\frac{\ln3}{14}.                            \tag{3}
```

For an example with interactions across widely separated binary digits, split $2h$ bits into two halves $u,v$ of $h$ bits each. Use the reciprocal mask
```math
                  f(u,v)=1+\sum_{i=1}^{h-1}(u_i+u_0)(v_i+v_0).
```
An automaton reading the low $h$ bits first needs at least $2^{h-1}$ states even if its transitions vary by digit position. The $2^{h-1}$ possible vectors $(u_i+u_0)_{i>0}$ define distinct functions of the remaining bits, as is seen by taking $v_0=0$. Bitwise complementation in both halves preserves the function. At $h=4$ take the signed host with both endpoints positive and every occupied interior coefficient negative. The quotient by $X+1$ is reciprocal, irreducible of degree $254$ and has a positive real root above one by the sign at one. Formula (1) gives multiplicity $118$ for that quotient. Taking $q=128$, $J=10$ in (2) gives $H>(\ln3)/8$, so at least $a/20$ positions survive.

## Complementary reflection covers every reciprocal factor

Write $F^{\rm rev}=X^{N-1}F(1/X)$ using the padded length. For a reciprocal marked factor both $\bar F$ and $\bar F^{\rm rev}$ are multiples of $\bar P$. Under the complementary reflection condition their sum is $1+X+\cdots+X^{N-1}=(1+X)^{N-1}$ in characteristic two. Consequently $\bar P=(1+X)^d$. Arbitrary simultaneous toggles at a site and its reflected partner preserve this conclusion.

For any nontorsion unit polynomial with this reduction, let $q$ be the least power of two at least $d$ and put $s=q/d$. The resultant of $X^q-1$ with $P$ has valuation at two at least $q$. Indeed $X-1$ and all the factors $X^{2^i}+1$ for $2^i<q$ divide $\bar P$ after reduction, and their degrees sum to $q$. The resultants of $X^q+1$ and $X^{2q}+1$ each have valuation at least $d$. Thus $X^{2q}-1$ has resultant valuation at least $q+d$. For either $m=q$ or $m=2q$, folding each root into the closed unit disk and applying the parallelogram identity and Hölder gives
```math
 H\ge\frac d{2m}\ln\frac{
 |\mathrm{Res}(P,X^m-1)|^{2/d}+|\mathrm{Res}(P,X^m+1)|^{2/d}}4.
```
This is the two-cyclic-resultant inequality. [Proof by folding all conjugates](two-cyclic-resultants-bound-the-real-salem-pair.md#separating-the-two-real-roots)

Using both strides gives the maximum of $\ln(1+4^{s-1})/(2s)$ and $\ln(1+4^s)/(4s)$. The first function increases on $[1,2]$ because the convex numerator $g(s)$ has $sg'(s)-g(s)=0$ at one and the derivative of this expression is $sg''(s)>0$. The second decreases since $s\mapsto(1+4^s)^{1/s}$ is the decreasing two-coordinate power norm. Both values at $s=3/2$ equal $(\ln3)/3$, proving the stated reciprocal fraction. Nonreciprocal nontorsion irreducibles have measure at least the plastic number $\theta$, with $\theta^4>3$, by Smyth's bound. This gives the fraction $1/10$ also for those factors. [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

For complementary pairs at an even length $N=2^b m$ with $m$ odd, every residue root of a reciprocal factor has order dividing $m$, since $\bar P$ divides $X^N-1$. Thus every conjugate of $\alpha^m$ reduces to one at a chosen prime over two. Its minimal polynomial reduces to a pure power of $X+1$, so $\ln M(\alpha^m)\ge(\ln3)/3$. As $\ln M(\alpha^m)=mH[\mathbb Q(\alpha^m):\mathbb Q]/d$, this gives $H\ge(\ln3)/(3m)$ even if the power drops the degree. Any fixed bound for the odd part of the padded length therefore works for every factor. More generally the same loss uses any known common multiple of the residue orders of the marked factor. For comparison the odd-coefficient theorem gives a lower bound on the measure of an entire polynomial with odd coefficients and no cyclotomic factors. Here the pure-power reduction gives a bound on each marked factor separately even in the presence of other factors. [Borwein, Dobrowolski and Mossinghoff](https://annals.math.princeton.edu/2007/166-2/p02)

Nontorsion reciprocal factors actually occur. The degree-seven Littlewood polynomial $L=X^7+1-\sum_{i=1}^6X^i$ has an irreducible reciprocal quotient $L/(X+1)$ with a real root above one. For any dyadic $T\ge2$ and any binary polynomial $B$ with complementary reflected coefficients at length $T$, the signed polynomial $L(X)B(X^8)$ satisfies the same reflection test at length $8T$ and contains this quotient.

## A single residue root at an arbitrary odd prime

For a signed integer host with both endpoints nonzero there is an exhaustive classification when its reduction at an odd prime $\ell$ has just one distinct geometric root. Remove any initial monomial and normalize the constant sign to one. Either the host is a product of cyclotomic polynomials up to sign, or $\ell=5$ and for a nonempty set of digit positions $I$ and a common sign $\epsilon$ the host is exactly
```math
                \prod_{i\in I}(1+\epsilon X^{5^i}-X^{2\cdot5^i}).
```
In the latter case **every irreducible factor has Mahler measure $(1+\sqrt5)/2$**, so at least $2a/15$ positions survive at every marked width. The statement makes no assumption on the host degree relative to the factor degree.

Indeed the unique residue root is fixed by Frobenius and belongs to the prime field. Write the normalized reduction as $(1-cX)^D$, with $c\ne0$, and $D=\sum_i D_i\ell^i$ in base $\ell$. Its factorization into $(1-cX^{\ell^i})^{D_i}$ has unique digit exponents, since $D_i<\ell$. For a nonzero digit $j=D_i$, every coefficient of $(1-cX)^j$ is $\pm1$ in the field because it is nonzero and is a coefficient of the host at a single digit index. Its first nonconstant coefficient gives $jc=\pm1$. Its last two coefficients have ratio $-j/c$, giving $j/c=\pm1$. Thus $c^2=\pm1$.

When $c=\pm1$, the first condition forces $j=1$ or $\ell-1$. For $j=1$ the signed lift is $1-cX$ with $c$ represented by its integer sign. For $j=\ell-1$ the lift is $\sum_{v=0}^{\ell-1}(cX)^v$ by reducing the binomial coefficients. These factors, also after substituting $X^{\ell^i}$, have only roots of unity. Their product is signed by the uniqueness of digit exponents, so the injectivity of $`\{-1,0,1\}`$ modulo the odd prime determines the integer host.

If $c^2=-1$, then $j^2=-1$ in the prime field, so $j\ne1$. The quadratic coefficient gives $j(j-1)=\pm2$. Subtracting $j^2=-1$ forces $j=1$ or $-3$ in the field. Hence $j=-3$, $\ell\mid10$, and $\ell=5$, $j=2$. Conversely $(1-cX)^2$ at either solution of $c^2=-1$ modulo five lifts exactly to $1+\epsilon X-X^2$. Again the integer coefficients of the entire lift are determined by the individual digit positions.

For completeness write $\phi=(1+\sqrt5)/2$. For an integer $n=5^i$ a root $\alpha$ of $1+\epsilon X^n-X^{2n}$ has $\alpha^n=\beta$ a quadratic unit of measure $\phi$. Every unit $u$ of $K=\mathbb Q(\sqrt5)$ has absolute value $\phi^t$ in the real embedding, for some integer $t$. To see this, multiply by a power of $\phi$ and a sign to bring it into $[1,\phi)$. For $1<v<\phi$, the norm-one trace $v+1/v$ lies strictly between two and three, while the norm-minus-one trace $v-1/v$ lies strictly between zero and one. Neither can be an integer. Now take $u=N_{K(\alpha)/K}(\alpha)$, with relative degree $e\le n$. Since $u^n=\beta^e$ and the absolute value of $\beta$ is $\phi$ or $\phi^{-1}$, we obtain $n\mid e$. Thus $e=n$, the substitution is irreducible, and its Mahler measure equals that of the quadratic base.

~~~gp
A(J)=sum(i=1,J-1,(J-i)*(1+valuation(i,2)));
if(A(21)!=378 || A(10)!=75,error("stride weights"));
if(2^(63*378*14)<=21^(42*64*14)*3^(1540*64),error("quadratic margin"));
h=4; N=2^(2*h);
a(t)=1-sum(i=1,h-1,bitxor(bittest(t,i),bittest(t,0))*bitxor(bittest(t,h+i),bittest(t,h)))%2;
F=x^(N-1)+1-sum(i=1,N-2,a(i)*x^i); P=F/(x+1);
if(poldegree(P)!=254 || !polisirreducible(P) || subst(F,x,1)!=-140,error("factor"));
if(valuation(P*Mod(1,2),(x+1)*Mod(1,2))!=118,error("multiplicity"));
if(2^(118*75*8)<=10^(254*5*8)*3^(128*165),error("example margin"));
L=x^7+1-sum(i=1,6,x^i);
if(!polisirreducible(L/(x+1)) || subst(L,x,1)>=0,error("Littlewood example"));
~~~

The general coverage question includes reductions with many residue roots and masks with unconstrained highest Boolean interactions and unconstrained reflection pairs. Neither test supplies a lower bound for every such input.
