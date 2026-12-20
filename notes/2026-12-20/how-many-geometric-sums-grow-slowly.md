# How many geometric sums grow slowly

Let $\beta$ be a fixed nontorsion algebraic unit with $H=\ln M(\beta)\le 1/100$. At an $n$-bit prime $p$ take any reduction $x$ of $\beta$ into the prime field. Put

~~~math
 S=\left\{\sum_{i=0}^{n-1}b_i x^i:b_i\in\{0,1\}\right\},\quad s=|S|,
 \qquad A_t(y)=S+yS+\cdots+y^{t-1}S,\quad y\in\mathbb F_p^\times .
~~~

All estimates are for sufficiently large $n$. Constants may depend on $\beta$ and the fixed integer $t\ge2$. In particular they are uniform in $y$ and the prime and reduction. By [the embedding box count](the-critical-moment-of-ratios-of-binary-differences.md#one-slope-and-all-its-collisions), $\ln s=nH+O_\beta(\ln n)$.

## The size of the exceptional set

If **one** pair of slots collides, in the sense $|A_2(y)|<s^2$, then

~~~math
     \boxed{\displaystyle
     |A_t(y)|\asymp \min\left\{p,\ s
                       \left(\frac{|A_2(y)|}{s}\right)^{t-1}\right\}.} \tag{1}
~~~

This includes the range past the usual threshold $\ln p/\ln s$. There is also a count in which no pair collision is assumed. For $t\ge3$ put $u_t=4-6/(t+1)$. For a sufficiently large constant $C$ and every real $X$ with $C\le X\le s^{u_t-1}$,

~~~math
       \boxed{\displaystyle
         \#\{y: |A_t(y)|\le s X\}\asymp X^{2/(t-1)} .}                \tag{2}
~~~

For example at $t=205$ the exponent is $1/102$, even up to $X=s^{3-6/206}$. For $X\le s$ every slope counted in (2) already has a pair collision. Indeed otherwise $|A_2|=s^2<p$ and adding the next slot strictly increases its size, since $S$ contains $0,1$ and any nonzero translation generates the additive group.

The proof of (2) must also handle slopes with no pair collision when $X>s$. We bound their number via relations of degrees two and three. For $C\le X\le s^{u_t-1}$ the number of these slopes is

~~~math
            \ll \sum_{\substack{2\le r\le3\\r\lt t}}
                       (X/s^{r-1})^{(r+1)/(t-r)} .                     \tag{3}
~~~

In particular, throughout $X\le s^{u_t-1-\epsilon}$ for fixed $\epsilon>0$ they give a vanishing fraction of the count, whenever the range is nonempty.

## Heights and polynomial multiples

Use $K=\mathbb Q(\beta)$, its ring of integers $O$, the native binary sums $A$ and radii $R_\sigma$ from [the slope calculation](the-critical-moment-of-ratios-of-binary-differences.md#one-slope-and-all-its-collisions). Thus $|A|=s$, the box radii for $A-A$ are $O(R_\sigma)$, and $\prod_\sigma R_\sigma\asymp s$. Let $\mathfrak p$ be the reduction prime. For a nonzero polynomial $P\in K[Y]$ put

~~~math
         J_P=\sum_i P_i O,\qquad
         M_\sigma(P)=\max_i|\sigma P_i|,\qquad
         B(P)=\frac{\prod_\sigma M_\sigma(P)}{\mathrm N J_P}.
~~~

This is the [projective height](the-critical-moment-of-ratios-of-binary-differences.md#a-projective-count-with-constants) of the coefficient vector. At finite places taking the minimum coefficient valuation is additive under multiplication, by removing the contents and multiplying the nonzero reductions. At infinity, on polynomials of bounded degree, the maximum coefficient norm of a product is comparable to the product of the norms. This follows by compactness on the unit spheres since a product of nonzero polynomials is nonzero. Thus

~~~math
           J_{P Q}=J_P J_Q,\qquad B(P Q)\asymp B(P) B(Q).
~~~

Say $P$ marks $y$ if after scaling its minimum coefficient valuation at $\mathfrak p$ to zero its reduction vanishes at $y$. This is well defined and makes every integral multiple of $P$ in $K[Y]$ vanish at $y$ on reduction. Here an integral multiple means a polynomial with coefficients in $O$ divisible by $P$ over $K$. If it has positive content valuation it vanishes identically, and otherwise one uses the product rule.

Let $P$ mark $y$ and have degree $1\le r<j\le t$. Then

~~~math
                   |A_j(y)|\ll s^r B(P)^{j-r}.                        \tag{4}
~~~

To see this, there are $\gg s/B(P)$ scalars $a\in J_P^{-1}$ with $|\sigma a|\le R_\sigma/M_\sigma(P)$. Indeed translate the half-size symmetric box to get at least its volume divided by the covolume by averaging over a fundamental domain. Subtract one point to get the stated lower bound in the centered box, which always contains zero. Choose $j-r$ such scalars independently as the coefficients of $Q$. The distinct products $P Q$ are integral, with coefficient bounds $O(R_\sigma)$, and vanish at $y$ modulo $\mathfrak p$.

Select one polynomial with coefficients in $A$ per element of $A_j(y)$. Adding all the products to each representative gives disjoint sets for distinct representatives by reduction. There are $O(s^j)$ possible outputs in the enlarged box by [ideal packing (5)](the-critical-moment-of-ratios-of-binary-differences.md#a-projective-count-with-constants). Division by the number of products proves (4).

Conversely assume $B(P)\ll s$ and every difference polynomial with coefficients in $A-A$, degree less than $j$ and zero value at $y$ on reduction is divisible by $P$. In one fiber subtract a fixed representative. Each difference is $P Q$ with each coefficient of $Q$ in $J_P^{-1}$, and with embedding bounds $O(R_\sigma/M_\sigma(P))$ by the product norm comparison. Thus there are $O(1+s/B(P))=O(s/B(P))$ choices per coefficient, so

~~~math
                    |A_j(y)|\asymp s^r B(P)^{j-r}.                    \tag{5}
~~~

Both bounds allow arbitrary denominators of $P$.

## Past saturation for a linear relation

A pair collision gives a lift $z$ of $y$ with $B(1,z)\ll s$ by taking the ratio of two differences. Write $B=B(1,z)$. Use $P=Y-z$. In characteristic zero the same argument as (5) gives

~~~math
                    |A+zA+\cdots+z^{t-1}A|\asymp s B^{t-1}.
~~~

Indeed the divisibility of differences follows from evaluation at $z$, and all the multiples used for the upper bound vanish at $z$.

Put $I=O\cap z^{-1}O$. The entire sum lies in $I^{1-t}$ with radii $O(R_\sigma\max(1,|\sigma z|)^{t-1})$, and $I$ is prime to $\mathfrak p$ since $z$ has finite reduction. In a single modular fiber the differences therefore lie in $\mathfrak p I^{1-t}$. Applying (5) of the linked slope calculation to this ideal bounds each fiber by $O(1+sB^{t-1}/p)$. Consequently

~~~math
                      |A_t(y)|\asymp\min(p,sB^{t-1}).
~~~

At $t=2$ we have $sB\ll s^2=o(p)$, so this proves (1).

For the lower bound in (2) take all nonzero $z\in K$ with $B(1,z)\le c X^{1/(t-1)}$. These heights are at most $s$ since $u_t<t$ for $t\ge3$ and $c$ is small. The [projective count and distinct reductions](the-critical-moment-of-ratios-of-binary-differences.md#a-projective-count-with-constants) give $\gg X^{2/(t-1)}$ different slopes once $X\ge C$. Estimate (4) gives $|A_t(y)|\le s X$ on choosing $c$ sufficiently small.

## Why at most three degrees enter

Suppose now $|A_t(y)|\le s X\le s^{u_t}$. At width $m=\min(t,4)$ there must be a collision since $u_t<m$ and the sums are nested. Thus there is a nonzero polynomial $F$ of degree less than $m$ with coefficients in $A-A$ and zero value at $y$ on reduction. Its reduction is nonzero by distinctness of $A$ modulo $\mathfrak p$. Some irreducible factor $P$ over $K$ marks $y$, by the content rule. We have $1\le r=\deg P\le3$ and $B(P)\ll B(F)\ll s$. We will also show that $r=1$ forces a pair collision.

For any nonzero polynomial $G$ of degree less than $j\le t$ with coefficients in $A-A$ vanishing at $y$ on reduction, if $P$ does not divide $G$ then

~~~math
                       p\ll B(P)^{j-1}s^r .                            \tag{6}
~~~

Indeed the resultant is nonzero. At each prime its valuation is at least the sum of the two content valuations weighted by the opposite degrees, with at least one extra at $\mathfrak p$. Indeed each nonzero difference in $A-A$ survives at $\mathfrak p$, so $G$ has content valuation zero there. After normalizing $P$, both reductions have the common finite root $y$, making the Sylvester determinant zero modulo $\mathfrak p$. Thus the norm of the resultant divided by $\mathrm N(J_P)^{\deg G}\mathrm N(J_G)^r$ is at least $p$. The determinant formula bounds this quotient by $O(B(P)^{\deg G}B(G)^r)$, which proves (6).

We can now use (5) successively from $j=r+1$ through $j=t$. At the first step the right side of (6) is $O(s^{2r})=o(p)$ since $r\le3$. At each later step (5) at $j-1$ gives

~~~math
            s^r B(P)^{j-1-r}\ll |A_{j-1}(y)|\le s^{u_t}.
~~~

Thus the right side of (6) is $O(s^{u_t+r})=o(p)$, using $u_t+r<7$ and $H\le1/100$. This excludes a nonmultiple at every step. In particular

~~~math
                  B(P)\ll (X/s^{r-1})^{1/(t-r)} .                     \tag{7}
~~~

For each $r$, the projective count in $r+1$ coordinates and at most $r$ roots per nonzero reduction give an upper bound

~~~math
                     O\big((X/s^{r-1})^{(r+1)/(t-r)}\big).            \tag{8}
~~~

If the height allowance is below one there are no such polynomials. For $r=1$ this is the upper bound in (2). Moreover in this case (4) at $j=2$ gives $|A_2(y)|\ll s X^{1/(t-1)}=o(s^2)$ since $u_t<t$. Therefore a slope with no pair collision has $r\ge2$, proving (3).

For $r\ge2$ the ratio of (8) to $X^{2/(t-1)}$ increases with $X$. At $X=s^{u-1}$ it is bounded for

~~~math
                      u\le\frac{(r+2)t-r}{t+1}.
~~~

For $r=2$ this is $u_t$, and for $r=3$ the threshold is larger. With a fixed positive margin the ratio tends to zero. This proves (2) and the last assertion following (3).

Thus the very small images among the geometric sums at a fixed small unit can be counted at each scale, including at the first covering integer for the typical slope. The argument supplies no positive uniform lower bound on $H$.
