# When two ordinary centered subset sums can occur arbitrarily late

Let $y$ be a nontorsion algebraic unit, let $q\ge1$ be an integer, and consider the sums of $1-y^i$ using each positive position at most once. A pair means that two such sums have respective values $t,y^q t$, with $t\ne0$. Allow the two supports to overlap. For every fixed reciprocal $y$ except conjugates of positive Salem numbers in $(1,2)$, one can decide the existence of a pair at $q=1$ **at all widths by one effectively bounded finite search**. A fixed weight bound gives an effective finite search at every $y,q$, including Salem numbers. These statements concern ordinary subsets.

For any fixed $y,q$, a pair supported entirely on sites at least $s$, with both weights at most $k$, necessarily satisfies
```math
                  (s-q)\ln M(y)\le [\mathbb Q(y):\mathbb Q]\ln(2k).       \tag{1}
```
This also holds with repeated sites. Thus disjoint blocks starting a fixed positive fraction of the width eventually cannot supply such pairs at any fixed label. When $M(y)<2$ this conclusion transfers to the ordinary finite-field problem at *every* sufficiently large reducing prime. The three-point test concerns sums that can use the entire word. [Three-point test and its order-six exception](three-nearby-powers-with-a-common-multiplier-force-binary-growth.md#numerical-exponent-for-three-consecutive-ordinary-sums)

## The counts at a contracting conjugate

Write $V,U$ for the word polynomials on the supports giving $t,y^qt$, and $a,b$ for their cardinalities. Omit site zero throughout since its summand vanishes. The pair gives
```math
                   U(y)-y^q V(y)= b-a y^q.                               \tag{2}
```
Conversely if two nonempty words on positive sites satisfy (2), both centered sums are nonzero: at any contracting conjugate every selected summand has positive real part. A nontorsion unit has a conjugate strictly inside the circle by Kronecker and the product formula. Write $d=[\mathbb Q(y):\mathbb Q]$ and $H=\ln M(y)>0$.

For each contracting conjugate $z$, binary digits give
```math
               |b-a z^q|\le\frac{1+|z|^q}{1-|z|}.                      \tag{3}
```
Let $C$ be the maximum of these right sides and let
```math
  D=\min_{0\le v\le1}\max_{|z|<1}|1-v-v z^q|,
```
where the maximum ranges over the contracting conjugates. Then $(a+b)D\le C$ by taking $v=a/(a+b)$. All the constants can be calculated or bounded by real algebraic arithmetic. Compactness gives $D>0$ unless every $z^q$ on this list equals the same positive real number. Indeed $v=0,1$ cannot be minimizers with zero value, and at any interior zero the common value is $(1-v)/v$.

For sites $i\ge s$, including repeated sites, one has instead
```math
                 |b-a z^q|\le (b+a|z|^q)|z|^s .                         \tag{4}
```
Hence if $D>0$, the start $s$ is bounded even without any weight restriction, since $D\le (\max_{|z|<1}|z|)^s$. For arbitrary $D$, $b-a y^q$ is a nonzero algebraic integer: a rational power value $y^q\in\mathbb Q$ would be a rational unit and force torsion. Use (4) at contracting places and $|b-a z^q|\le 2k\max(1,|z|)^q$ elsewhere. The product of the contracting moduli is $M(y)^{-1}$. The absolute norm is at least one, proving (1).

For reciprocal $y$, the condition $D=0$ means that $y^q$ is conjugate to a positive Salem number or a positive reciprocal quadratic unit. Indeed the distinct contracting conjugates of $y^q$ are precisely the distinct $z^q$ in the displayed list. The minimal polynomial of $y^q$ is reciprocal, so a unique positive contracting conjugate corresponds to exactly one expanding conjugate, and all the others have modulus one. Conversely the indicated classes have $D=0$.

For repetitions this classification is exact for the existence of pairs arbitrarily far out. If $D=0$, write $\beta>1$ for the expanding conjugate of $y^q$. Use the real vectors $g_i=1-\beta^i$ and $-\beta g_i$ with $i\ge s$, in the Minkowski space of $\mathbb Q(\beta)$. No nonzero real linear functional is nonnegative on all of them. The dual proof for the full sequence uses only the two tail inequalities $\ell(\beta^i)\le\ell(1)$ and $\ell(\beta^{i+1})\ge\ell(\beta)$ for large $i$: they kill the expanding coefficient and force equality at opposite endpoints of the sum of independent neutral phases. In the quadratic case the remaining sequence is $c\beta^{-i}$. Its limiting inequalities give $c\ge0$ and $c\le0$. The rational positive-dependence argument consequently gives a pair with repetitions on the tail in both cases. Transfer by conjugation and take sites divisible by $q$ to pass from $y^q$ to $y$. [The dual inequalities and rational positive dependence](three-nearby-powers-with-a-common-multiplier-force-binary-growth.md#a-test-using-ordinary-subset-sums-alone)

## A bound on the largest necessary binary position

Suppose $a+b\le K$. Put
```math
                  G=1+\left\lceil d\ln(2K)/H\right\rceil .
```
If a pair exists, one exists with largest site at most $q+KG$ and the same two weights. To see this, form the polynomial
```math
                  F=U-T^qV-b+aT^q .
```
Mark the positions $0,q$, the positions of $U$ and the shifted positions of $V$, retaining marks even when coefficients cancel. At a gap from $l\ge q$ to $h>l+G$, write $F=F_0+T^h F_1$ with $\deg F_0\le l$. Suppose $F_0(y)\ne0$. Its conjugate value has modulus at most $2K|z|^h$ at $|z|<1$, by $F(y)=0$ and the upper part. At every other conjugate the lower part gives the bound $2K\max(1,|z|)^l$. Consequently its nonzero integral norm is at most $(2K)^d M(y)^{l-h}<1$, a contradiction. Both pieces vanish at $y$. Translate the entire upper group of marked sites down until its first mark is $l+G$. Binary supports stay disjoint *within each word*, and actual sites in $V$ remain positive since every moved mark stays above $q$. Both words keep their cardinalities and the centered sums stay nonzero by (3)'s positive-real-part observation. Compress each oversized gap in this way. At most $K$ marks lie beyond $q$, proving the claimed width. With an additional prescribed lower bound $s$ on the actual sites, use the cutting point $q+s$ in place of $q$ and retain every mark below it; the largest site then need not exceed $q+s+KG$.

When $D>0$, take $K=\lceil C/D\rceil$ and apply this search. A second argument works whenever some conjugate $w$ has $|w|>2$, including when $D=0$. The polynomial $P=U-T^q V$ has coefficients in $`\{-1,0,1\}`$ and is nonzero by (2). Its leading term, of degree $m$, dominates all lower terms at $w$, giving
```math
  \frac{|w|-2}{|w|-1}|w|^m\le |P(w)|=|b-a w^q|\le (1+|w|^q)(a+b).
```
On the other hand $|a-b|=|P(1)|\le m+1$. At any fixed contracting $z$, writing $r=|z|^q<1$, (3) gives $b\le ar+C$, so
```math
               |a-b|\ge \frac{1-r}{1+r}(a+b)-\frac{2C}{1+r}.
```
The logarithmic upper bound on $m$ and the linear lower bound on $|a-b|$ yield an effective upper bound on $a+b$. For example use the preceding inequalities to find an integer cutoff beyond which the linear lower bound exceeds the logarithmic upper bound and has larger derivative. This proves the finite search in this case as well.

At $q=1$, the $D=0$ case for reciprocal $y$ was classified above. A positive expanding reciprocal quadratic unit has trace at least three and exceeds two. A Salem number cannot equal two. The only remaining class is therefore the one stated at the beginning. The conclusion gives a decision for each indicated fixed input polynomial. The cutoff depends on that polynomial and supplies no uniform positive lower bound on ordinary growth along varying labels.

## An exact criterion using differences of two ordinary words

For $q=1$, put $u_i=1+y+\cdots+y^{i-1}$ for $i\ge1$. An ordinary pair exists at some width if and only if there is a **nonzero** finitely supported sequence $`c_i\in\{-1,0,1\}`$ on $i\ge2$ such that
```math
               k=\sum_{i\ge2}c_i u_i\in\mathbb Z,\qquad
               k\ge \#\{i:c_i=1\}.                                      \tag{5}
```
The location of the integer on the right of the comparison is important. An arbitrary equality of projected sums modulo the rational line gives only the first condition.

Indeed $y u_i=u_{i+1}-1$. Write $I,J$ for the two binary supports giving $t,yt$. Cancelling the common factor $1-y$, a pair satisfies
```math
              \sum_{i\in J}u_i + |I|=\sum_{i\in I} u_{i+1}.
```
Take $c_i=1_{i-1\in I}-1_{i\in J}$ for $i\ge2$. Then $k=|I|+1_{1\in J}$ and there are at most $|I|$ positive coefficients. They cannot all cancel with zero negative coefficients, since that would give $0=k>0$. Conversely any nonzero solution to (5) has $k>0$: if $k=0$, all coefficients are nonpositive, and multiplying their sum by $1-y$ gives strict real part of one sign at a contracting conjugate. Use the positive coefficients for the shifted positions $I+1$ and the negative coefficients for $J$. At $`k-\#\{i:c_i=1\}`$ fresh positions $i\ge2$, add $i$ to both $I+1$ and $J$. This keeps their difference and gives $|I|=k$, so the required identity holds. Every selected site is positive and $I$ is nonempty, giving $t\ne0$.

This criterion rules out a pair at **every width** when $y$ has real conjugates $w\ge2$ and $0<r<1$. In particular no positive reciprocal quadratic unit, or Salem number exceeding two, admits an ordinary pair at $q=1$. For $u_i$ evaluated at these two places write $D_i=u_i(w)-u_i(r)>0$ for $i\ge2$. With $b_j=w^j-r^j$, one has $b_{j+1}> w b_j\ge2 b_j$ for $j\ge1$ and $D_i=\sum_{j=1}^{i-1}b_j$. Thus $b_i>D_i$, $D_{i+1}>2D_i$, and the sequence $D_i$ is superincreasing. An integer sum in (5) gives $\sum c_i D_i=0$ by subtraction at the two real embeddings. The largest nonzero term dominates all its predecessors, so (5) is impossible.

## How many sites an ordinary pair at a Salem number can occupy

Fix a Salem number $\beta$, write $z_1,\ldots,z_m$ for one member of each pair of neutral conjugates, and put $z_j=e^{i\theta_j}$. Here $m=(d-2)/2$. At every width $n$, maximize $a+b$ over ordinary pairs at gap $q$ in the first $n$ sites, assigning zero if none exists. Then
```math
        \limsup_{n\to\infty}\frac{a+b}{2n}
                  \le \exp\left(-\sum_{j=1}^m\sin^2(q\theta_j/2)\right). \tag{6}
```
In particular along Salem numbers below two of growing degree, with $q$ fixed, the upper bound is $\exp(-(1/4+o(1))d)$. Indeed Bilu's theorem applies since their logarithmic heights are at most $(\ln2)/d$, so the mean of $\cos(q\theta_j)$ tends to zero. This concerns the limit in width for each fixed label. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

The Salem angles are multiplicatively independent; hence the empirical distribution of $Z_i=(z_1^i,\ldots,z_m^i)$ along $0\le i<n$ tends to Haar probability on the $m$-torus. For a sequence of masks of densities tending to $h>0$, pass to a weak limit $\mu$ of their conditional measures on the $Z_i$. Its density with respect to Haar is at most $1/h$, since the masked sum of any nonnegative continuous function is bounded by its full sum. Its relative entropy is therefore at most $\ln(1/h)$. Put $`v_j=\int Z_j\,d\mu`$. For a Haar unit phase $Z$ one has $\int e^{\mathrm{Re}(\bar\lambda Z)}\le e^{|\lambda|^2/4}$, by termwise integration of the exponential series. Independence and the entropy variational inequality, at $\lambda_j=2v_j$, give
```math
                      \sum_j |v_j|^2\le \ln(1/h).
```
The variational inequality follows by comparing $\mu$ to the probability obtained by exponentially tilting Haar and using nonnegativity of relative entropy. [Multiplicative independence of the Salem angles](forcing-a-quadratic-return-by-choosing-the-stride.md#exactly-how-many-strides-work-at-a-salem-number)

For a pair write $W=a+b$, and let $v_{A,j},v_{B,j}$ be the averages of $z_j^i$ over the two respective masks of sizes $a,b$. Equation (2) and convexity imply
```math
 \sin^2(q\theta_j/2)
 \le \frac{|b-a z_j^q|^2}{W^2}
 \le \frac bW |v_{B,j}|^2 +\frac aW |v_{A,j}|^2 .
```
Pass to a subsequence where both densities converge and $W/n$ tends to a positive upper limit. A mask of limiting density zero contributes zero to the limiting right side, since $m$ is fixed. Summing over $j$ and applying the entropy bound leaves at most the limit of $(b/W)\ln(n/b)+(a/W)\ln(n/a)\le\ln(2n/W)$. This proves (6).

The full circular entropy cost gives a stronger exponent. Put
```math
  I_0(t)=\int_0^{2\pi} e^{t\cos u}\,\frac{du}{2\pi},\qquad
  L(v)=\sup_{t\ge0}\big(tv-\ln I_0(t)\big),\qquad 0\le v\le1 .
```
In the same entropy tilt, optimize the magnitude of every coordinate separately, directing its phase along the conditional mean. This gives $\sum L(|v_j|)\le\ln(1/h)$. Since $L$ is convex and nondecreasing, the triangle inequality in (2) gives
```math
 L\left(\frac{|b-a z_j^q|}{W}\right)
          \le\frac bW L(|v_{B,j}|)+\frac aW L(|v_{A,j}|).
```
Apply this directly to the limiting positive-density masks. If the limiting total density is positive, (3) at $r=\beta^{-1}$ forces $b/a\to r^q$, so both limiting densities are positive. Write $\lambda=r^q/(1+r^q)$. This sharpens (6) to
```math
 \limsup_{n\to\infty}\frac{a+b}{n}\le
    \exp\left(H_{\rm bin}(\lambda)-
          \sum_{j=1}^m L(|\lambda-(1-\lambda)z_j^q|)\right) ,
```
where $H_{\rm bin}(v)=-v\ln v-(1-v)\ln(1-v)$. The bound also holds trivially if the maximal total density tends to zero. In particular $H_{\rm bin}(\lambda)\le\ln2$ and $|\lambda-(1-\lambda)z_j^q|\ge |\sin(q\theta_j/2)|$.

Consequently, for any sequence of Salem labels below two of growing degree and fixed $q$, the upper bound on $(a+b)/(2n)$ after taking the limit superior in width is at most $\exp(-(c_{\rm circ}-o(1))d)$, with
```math
        c_{\rm circ}=\frac1\pi\int_0^{\pi/2} L(\sin u)\,du>0.45753 .
```
Indeed apply angular equidistribution to bounded continuous truncations of $L(|\sin(\cdot/2)|)$, then increase the truncation. The integral is finite: integrating near zero in the definition of $I_0(t)$ gives $I_0(t)\gg e^t/\sqrt{1+t}$, and therefore $L(v)\le C+\tfrac12\ln(1/(1-v))$ for $v<1$. For the numerical lower bound take 1,024 equal subintervals of $[0,\pi/2]$ and use the left endpoint of each, by monotonicity. At each endpoint the verifier tests a single nonnegative dyadic tilt, a lower bound in the defining supremum. Its interval evaluation gives a lower sum above $0.45753581$. [Certified Riemann sum](verify_circular_entropy_cost_at_salem_angles.py)

There is also a finite bound, simultaneous for varying Salem labels with $\beta<2$, at a named width. Select any $1\le l\le m$ neutral angles indexed by $J$ and define
```math
    D_l=\max_{1\le k\le l}2^k\binom{d/2}{k},\qquad
    E_l=2^{l+1}3^{D_l}/n .
```
For every ordinary pair,
```math
       \frac{a+b}{2n}\le
          (1+E_l)\exp\left(-\tfrac12\sum_{j\in J}\sin^2(q\theta_j/2)\right). \tag{7}
```
In particular the relative error factor is at most two as soon as $n\ge 2^{l+1}3^{D_l}$. This threshold can use a small number of selected angles even at larger degrees.

To check (7), a nontrivial product $\gamma=\prod_{j\in J} z_j^{e_j}$ with $`e_j\in\{-1,0,1\}`$ is an algebraic unit different from one. With $k$ nonzero exponents, each Galois conjugate selects $k$ distinct reciprocal pairs and one member of each, so $\deg\gamma\le D_l$. At most one selected factor is off the circle, and every conjugate of $\gamma$ has modulus at most $\beta<2$. The nonzero integral norm of $1-\gamma$ gives $|1-\gamma|\ge 3^{1-D_l}$. Thus the average of $\gamma^i$ over $0\le i<n$ has modulus at most $2\cdot3^{D_l}/n$.

For real $|s|\le1$ convexity gives $e^{ts}\le\cosh(t)(1+s\tanh(t))$. Majorize the exponential tilt at $Z_i$ separately in its $l$ coordinates with $t_j=|v_{A,j}|$ and the phase directed along $v_{A,j}$. After factoring out $\prod\cosh(t_j)$, the resulting trigonometric polynomial has constant term one, total coefficient one-norm at most $2^l$, and exponent at most one per variable in absolute value. The spacing estimate bounds its time average by $1+E_l$. The relative entropy of the uniform law on the selected indices against the uniform law on all indices equals $\ln(n/a)$. The same tilt inequality on this finite index space, using $\ln\cosh t\le t^2/2$, now yields
```math
                  \tfrac12\sum_{j\in J}|v_{A,j}|^2
                              \le\ln(n/a)+\ln(1+E_l).
```
Apply this on both masks and use the weighted square inequality above to get (7). Both (6) and (7) apply unchanged when the chosen label is a Galois conjugate of $\beta$. In contrast, when $D>0$ in (3), every pair has bounded total weight at every width.

## Reduction to prime fields

Fix $y,q$ with $1<M(y)<2$. For $n=\lfloor\log_2p\rfloor$, a nonzero native evaluation $F(y)$ from (2) has absolute norm at most $(4n)^d M(y)^{n+q}$ for ordinary words on the first $n$ sites, also for repeated words of weights at most $n$. This is below $p$ for all sufficiently large $p$. Thus any modular pair lifts exactly at the chosen label, and uses the same weights and actual sites. Conversely a fixed nonzero native pair survives at every sufficiently large reducing prime by its norm. In particular (1) excludes any nonzero modular pair supported beyond $(d/H)\ln(2n)+q$ for all sufficiently large reducing primes, even if the number of permitted sites after that cutoff grows proportionally to $n$. Short initial positions cannot be removed by translating a centered witness through the word.
