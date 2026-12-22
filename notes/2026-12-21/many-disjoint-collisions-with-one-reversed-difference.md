# Many disjoint collisions with one reversed difference

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$. Use the short prefix in the [reversal test (8)–(10)](the-first-drop-of-binary-rank-in-one-prime-cycle.md#one-pair-of-binary-words-separated-by-reversal). Thus with $`Y_l`$ the set of ordinary binary sums on $1,x,\ldots,x^{l-1}$ we assume

~~~math
             v=\lceil\ln n\rceil,\qquad \ln|Y_v|\le v/1000.
~~~

For a finite set $I$ of nonnegative positions put

~~~math
    D(I)=\left\{\sum_{j\in I} c_j x^{-j}:
           c_j\in\{-1,0,1\},\ \sum_{j\in I}c_j x^j=0\right\},
       \qquad D_W=D([0,W)\cap\mathbb Z).
~~~

Every member comes from the difference of two binary words agreeing in the forward reading. Multiplication by $x^{W-1}$ gives the actual difference after reversing both words of length $W$. Write $`J_*`$ for the first $W$ with $`|D_W|>1`$, and $\lambda=\ln p$.

## Common values on disjoint sets of positions

For all large $n$ there are $`b\asymp J_*/n`$ pairwise disjoint sets $`M_1,\ldots,M_b`$ of nonnegative positions with **at most $300n$ positions each**. They can be chosen once for all widths $W\ge1$. Write

~~~math
               D'_W=\bigcap_{a=1}^b D(M_a\cap[0,W)).
~~~

Then uniformly in $W$, for either $`D=D'_W`$ or $`D=D_W`$,

~~~math
   \boxed{\displaystyle
       \ln|D|
        =\lambda\min\{1,(W/J_*-1)_+\}
             + O\big((J_*/n)(\ln n)^2\big).}                        \tag{1}
~~~

In particular at $`W=2J_*`$ the same $p^{1-o(1)}$ reversed differences are available on every one of the disjoint sets. Already at

~~~math
                    W=J_*+\lceil(\ln n)^3\rceil                     \tag{2}
~~~

there is a common nonzero difference. Even after deleting any $b-1$ positions, every member of $`D'_W`$ remains available on an untouched set. The span $W$ of positions in (2) could still be much larger than $n$.

There is a consequence for ordinary exponential growth. Let $B=B(p,x)$ be the largest number of disjoint sets of at most $300n$ sites in $`[0,2J_*)`$ on each of which **the same** $\lceil\sqrt p\rceil$ reversed differences can be obtained. Then

~~~math
          \boxed{\displaystyle
           B\asymp J_*/n,\qquad \ln|Y_n|\asymp n/B .}                   \tag{3}
~~~

In particular uniform exponential growth is equivalent to an absolute upper bound on this number of disjoint sets for all the indicated inputs at arbitrarily large bit lengths. One may use every sufficiently large bit length instead. The upper bound on $B$ remains open.

## Preparing the positions

By the cited reversal proof there is a reciprocal nontorsion unit $\beta$ of degree $d\le v$ reducing to $x$. Write $O=\mathbb Z[\beta]$, $H=\ln M(\beta)$ and let $\iota$ be the involution sending $\beta$ to its inverse. The estimates there give

~~~math
       0\lt H\le1/1000,\qquad \ln|Y_n|\ge nH,\qquad
       \lambda-d\ln J_*\le J_* H\le\lambda+H,
       \qquad J_*/n\ll(\ln\ln n)^3.                                 \tag{4}
~~~

Thus $`1/H\asymp J_*/n`$, and $`\lambda/H<n^2`$ for large $n$.

Choose the largest power of two $k\le1/(50H)$, so $`1/100<kH\le1/50`$ and $k\ge16$. Let $q$ be the first power of two for which

~~~math
           \frac{q}{[\mathbb Q(\beta):\mathbb Q(\beta^q)]}=k,
                    \qquad e=q/k .
~~~

It exists because the ratio starts at one and either stays unchanged or doubles at each squaring, with denominator at most $d$. In particular $e\le d$, and $\gamma=\beta^q$ has log measure $kH$ by counting the conjugates with multiplicity $e$. This choice allows arbitrary degree drops under powering.

For $`0\le a<k`$ put $`I_a=[ae,(a+1)e)\cap\mathbb Z`$. Set

~~~math
   m_\infty=q\left\lfloor\frac{\lambda}{qH}\right\rfloor,\qquad
   b=k/2,\qquad
   M_{a+1}=\{0\le j<2m_\infty:j\bmod q\in I_a\cup I_{k-1-a}\}
                          \quad(0\le a\lt b).
~~~

The sets are disjoint, and each contains $`4m_\infty/k\le 4\lambda/(kH)<300n`$ sites. For width $W$ use

~~~math
                 m=q\left\lfloor\frac{\min(W/2,\lambda/H)}q
                                      \right\rfloor .
~~~

This places $[0,2m)$ inside the width and makes its reflection $j\mapsto2m-1-j$ interchange the two classes of packets in each $`M_{a+1}`$. Call $L=\ln(2n)$ and note $qH\le d/50$. If $m=0$ the lower bound in (1) is trivial. Below take $m>0$.

For $`0\le a<k`$ form the set $`U_a`$ of native binary sums $`\sum_{0\le i<m}\epsilon_i\beta^i`$ supported on $`i\bmod q\in I_a`$. Then

~~~math
                            \ln|U_a|\ge mH.                         \tag{5}
~~~

Indeed the $e$ powers with exponents in $`I_a`$ are linearly independent over $\mathbb Q(\gamma)$ since they are a common scalar times the first $e$ powers of $\beta$. For each residue class we have a full word of length $m/q$ at $\gamma$, whose log count is at least $(m/q)kH$ by the [contracting volume estimate (5)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) since $kH\le1/50$. Multiply the counts.

## The two reflected readings

We use the following elementary packing estimate in $O$. Suppose a set has bounds $`|\sigma z|\le R_\sigma`$ in all embeddings with equal radii on complex conjugates. Suppose distinct members have differences of absolute norm at least $`P_0\ge1`$. Its log count is at most

~~~math
             \left(\sum_\sigma\ln R_\sigma-\ln P_0\right)_++O(d).
                                                                         \tag{6}
~~~

In fact take $`t=\max(1,(\prod_\sigma R_\sigma/P_0)^{1/d})`$. Partition each real interval, and the two coordinate intervals for one root in each complex pair, into $O(t)$ pieces of length at most $`R_\sigma/(3t)`$. Two points in a cell have difference of norm strictly below $`P_0`$.

Use the additive involution $Rz=\beta^{-1}\iota(z)$ and the native sets $`U_a^\pm=(1\pm R)U_a`$. Let $`A_a^\pm`$ be their reductions at $x$, with the same signs. We claim

~~~math
    \begin{aligned}
       \ln |A_a^\pm| &\ge mH-O(dL),
       \\ \ln |A_a^\pm-A_c^\pm| &\le mH+O(dL)
                               \qquad(0\le a,c\lt k),
    \end{aligned}                                                      \tag{7}
~~~

where the signs in the second line agree.

First the projection to either sign loses at most $O(dL)$ in log count natively. Differences $z$ in a fiber satisfy $Rz=\mp z$. At an embedding with $`|\sigma\beta|\le1`$ the ordinary polynomial gives $`|\sigma z|\le m`$. At one with $`|\sigma\beta|>1`$ the same bound follows from $z=\mp\beta^{-1}\iota z$ at that embedding. Subtract a fixed member of the fiber and use (6) with $`P_0=1`$.

Every element of $`U_a^\pm`$ has absolute value at most $`2m\exp(m|\ln|\sigma\beta||)`$ at $\sigma$, since its exponents are in $[-m,m)$. If two such values coincide modulo $p$ at $x$, their difference also vanishes at $x^{-1}$ by reflection. These are distinct roots of the minimal polynomial modulo $p$, so the two reductions together map $O$ onto $`\mathbb F_p^2`$ by interpolation. The principal ideal of any nonzero difference is contained in the kernel, and its index equals the absolute norm. Thus (6) with $`P_0=p^2`$ bounds the extra log loss by

~~~math
                (2mH-2\lambda)_++O(dL)=O(dL)
~~~

using $`\sum_\sigma|\ln|\sigma\beta||=2H`$. This proves the first line of (7) from (5).

For the second line let $`V=U_a^\pm-U_c^\pm`$. It lies in a single eigenspace of $R$. The sum $V+\beta V$ has cardinality $`|V|^2`$. Indeed if $z$ and $\beta z$ both belong to this eigenspace, then $R(\beta z)=\beta^{-1}Rz$ forces $(\beta-\beta^{-1})z=0$. All sums have exponents in $[-m,m]$ with total absolute coefficients at most $8m$. Applying (6) with $`P_0=1`$ gives $`2\ln|V|\le2mH+O(dL)`$. Reduction can only decrease the size.

## A common difference in all the sets

Take the product of all $2k$ sets $`A_a^\pm`$. Record the differences of every positive-sign coordinate from the positive-sign coordinate at $a=0$ and likewise for the negative-sign coordinates. Finally record the difference of those two reference coordinates in $`\mathbb F_p`$. By (7) the log count of all records is at most

~~~math
                     (2k-2)(mH+O(dL))+\lambda .
~~~

The log count of input tuples is at least $2k(mH-O(dL))$. Inside a largest fiber subtract a fixed tuple. Every resulting tuple has all coordinates equal to one common $`z\in\mathbb F_p`$, and these $z$ are distinct. Consequently

~~~math
       \ln\left|\bigcap_{a,\pm}(A_a^\pm-A_a^\pm)\right|
                         \ge (2mH-\lambda)_+-O(kdL).                  \tag{8}
~~~

Fix such a $z$. For any $`0\le a<b`$, take signed polynomials $f,g$ of width $m$ with supports in the residue classes $`I_a,I_{k-1-a}`$ respectively, giving

~~~math
               f(x)+x^{-1}f(x^{-1})=g(x)-x^{-1}g(x^{-1})=z .
~~~

The polynomial

~~~math
        F(T)=T^m\big(f(T)+T^{-1}f(T^{-1})
                        -g(T)+T^{-1}g(T^{-1})\big)
~~~

has signed coefficients since its four lists of positions are disjoint. Its support belongs to $`M_{a+1}\cap[0,W)`$ because $q\mid m$ and reflection exchanges the paired packets. It satisfies

~~~math
                 F(x)=0,\qquad F(x^{-1})=2 x^{1-m}z .
~~~

The factor is nonzero and independent of $a$. This proves the lower estimate for $`D'_W`$, since $2mH$ is within $2qH$ of $\min(WH,2\lambda)$.

## Upper estimate and consequences

For $W\le2\lambda/H$, take all native values $F(\beta)$ of signed words of width $W$ vanishing at $x$. Each native value determines its reversed reading by applying $\iota$ and reducing. Distinct native values have differences of absolute norm at least $p$ since their reductions agree. At each embedding use radius $`W\max(1,|\sigma\beta|)^W`$ in (6). This gives

~~~math
                    \ln|D_W|\le(WH-\lambda)_++O(dL).
~~~

For larger widths use $`|D_W|\le p`$. Thus (8) and the upper estimate give both logarithms in (1) within $O(kdL)$ of $`\min(\lambda,(WH-\lambda)_+)`$. Replacing $H$ by $`\lambda/J_*`$ costs $O(dL)$ by (4), since it suffices to consider $`W\le 2\max(J_*,\lambda/H)`$. This proves (1).

At (2) the main term dominates the error and tends to infinity, since $`(J_*/n)^2\ll(\ln\ln n)^6=o(\ln n)`$. At $`2J_*`$ the lower estimate gives $`\ln|D'_{2J_*}|\ge\lambda-o(n)`$. Hence $`B\ge b\asymp J_*/n`$. For the opposite estimate any set of $l$ sites has at most $3^l$ signed readings. Each of the disjoint sets counted by $B$ therefore has at least $\lambda/(2\ln3)$ positions, giving $`B\le4J_*\ln3/\lambda`$. Finally (6) with $`P_0=1`$ and radii $`n\max(1,|\sigma\beta|)^n`$ bounds the log count of the native binary values by $nH+O(dL)$, and reduction only decreases the count. Together with (4) and $dL=o(nH)$ this proves (3).

The equivalence now follows from the reversal test. A bound on $B$ forces $`J_*=O(n)`$ at these inputs, and conversely such a linear bound forces $B=O(1)$. In the absence of any qualifying inputs at a given length the bound there is vacuous. The disjoint constructions by themselves guarantee witnesses on $O(n)$ sites each, with no absolute linear bound proved for the interval containing those sites.
