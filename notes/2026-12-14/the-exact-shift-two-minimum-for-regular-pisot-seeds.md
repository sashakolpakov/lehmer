# The exact shift-two minimum for regular Pisot seeds

Let $P$ be the monic minimal polynomial of a regular Pisot number in $(1,2)$, including the limit points, and put $`P^*(X)=X^{\deg P}P(1/X)`$. Across the irreducible noncyclotomic factors of $`X^2P\pm P^*`$ there are exactly **two** Mahler measures at most $127/100$. The smaller is $1.216391661\ldots$, and both are attained. The minimum of the determinant ratio $R_{d^2}$, evaluated at each factor's own degree $d$, is also attained by the first polynomial in the table. [Definition of the determinant ratio and its measure bound](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [Exact PARI/GP verifier](verify_regular_pisot_shift_two.gp)

| Factor | Mahler measure | $R_{d^2}$ |
| --- | --- | --- |
| $X^{10}-X^6-X^5-X^4+1$ | $1.216391661\ldots$ | $4295416174858593882605385/2694838366466057274805114$ |
| $X^{10}-X^8-X^5-X^2+1$ | $1.261230961\ldots$ | $1.712781259\ldots$ |

An independent search below $\theta=1.933$ includes the irregular Pisot seeds. Over **all** Pisot seeds in $(1,1.933]$, the smallest measure at shift two is Lehmer's number, $1.176280818\ldots$. The smallest determinant ratio there is $1.479652613\ldots$, attained by the degree-18 factor with measure $1.188368147\ldots$. The same two minima already occur below $\theta=1.89$. The calculations below keep the Pisot seed $\theta$ distinct from the Mahler measure of its shift-two factor.

## Removing the two unbounded parameters

Write $\Phi_r=X^r(X-2)+X-1$, $\Psi_r=X^{r+1}-\sum_{j=0}^rX^j$ and $\chi=X^4-X^3-2X^2+1$. In addition to the limits $\Phi_r,\Psi_r,\chi$, all regular seeds arise as factors of $H=X^mf+u g$, for $m,r\ge1$ and $u=\pm1$, with the rows in the table below. Each $H$ with a Pisot root has only cyclotomic factors besides its Pisot factor, since the defining pairs obey $|g|\le|f|$ on the unit circle. The same Rouché argument shows each shift-two host contains at most one exterior root and it is positive. [Panju, Theorem 6 and Table 1](https://cs.uwaterloo.ca/journals/JIS/VOL14/Panju/panju2.pdf#page=4) · [Circle inequalities](a-uniform-shift-three-bound-for-every-regular-pisot-seed.md#the-regular-families-and-their-cyclotomic-factors) · [Exterior-root proof](a-finite-pisot-tree-for-the-shift-three-gap-above-one.md#why-a-finite-search-below-189-suffices)

The sign opposite to $`\mathop{\mathrm{sgn}}P(0)`$ gives a positive root at least $\theta$. Indeed every interior conjugate has absolute value at least $1/\theta$, since their product has absolute value $1/\theta$. Thus $P(1/\theta)$ has sign $P(0)$ or is zero, so this host is nonpositive at $\theta$. Every Pisot seed exceeds $127/100$. In the remaining sign, multiplying $P$ by a monic cyclotomic product multiplies its signed host by the same product, with the sign adjusted according to the constant coefficient.

Put $C=X^3-2X^2+X-1$ and $d=\deg f$. For $g(0)\ne0$ put $`B=X^2 f+\mathop{\mathrm{sgn}}(g(0))X^dg(1/X)`$. Direct expansion gives $`X^2H+\mathop{\mathrm{sgn}}(H(0))H^*=X^mB+\mathop{\mathrm{sgn}}(H(0))B^*`$. The entries in the third column give $B$ except for the explicitly indicated multiplication by $X-1$.

| $f$ | $g$ | Reduced polynomial |
| --- | --- | --- |
| $\Phi_r$ | $X^r-X^{r-1}+1$, $r\ge2$ | $X(X-1)^2(X^r+1)$ |
| $\Phi_r$ | $X^r-X+1$ | $X^r C+X(X^2-X+1)$ |
| $\Phi_r$ | $(X^r+1)(X-1)$ | $X^r C+(X-1)(X^2+1)$ |
| $\Psi_r$ | $X^{r+1}-1$ | $(X-1)B=X^{r+1}C+(X^2-X+1)$ |
| $\Psi_r$ | $(X^r-1)/(X-1)$ | $X^{r+2}(X-1)$ |
| $\chi$ | $X^3+X^2-X-1$ | $X^6-X^5-X^4+X^3-X$ |
| $\chi$ | $X^4-X^2+1$ | $X^6-X^5-X^4+1$ |

For $\Phi_1$ in the first row $g=X$. Removing a monomial reduces the seed to the second row with $g=1$ and shift $m-1$. When $m=1$, the resulting polynomials $\Phi_1\pm1$ have only the possible exterior root 2. The first and fifth displayed rows are cyclotomic up to monomials, so every normalized host in them is cyclotomic. Multiplication by $X-1$ in the fourth row reverses one sign, and both signs of the resulting host are tested.

For the three rows of the form $B_j=X^j C+V$, write $V^\dagger=X^3V(1/X)$, set $t=127/100$ and $K=24$. The three rational inequalities

~~~math
 t^K\left(-C(t)-\frac{|V(t)|}{t^K}\right)
   >|V^\dagger(t)|+\frac{|C^*(t)|}{t^K}
~~~

give $`t^m(-B_j(t))>|B_j^*(t)|`$ whenever $j,m\ge K$. Both signed hosts are then negative at $t$, so their exterior root is greater than $t$. For $1\le j<K$ use $D=X^jC+V$. For $1\le m<K$ instead collect powers of $X^j$, giving $D=X^mC\pm V^\dagger$ and a remaining term $`\pm D^*`$. For every such $D$ the verifier establishes either $`t^K(-D(t))>|D^*(t)|`$ or that $D$ is a monomial times a product of cyclotomic polynomials. In the latter case $`X^kD\pm D^*`$ is again cyclotomic up to monomials. The two fixed $\chi$ rows pass the same test. For the individual limits one has $`X^2\Phi_r-\Phi_r^*=X^rC-C^*`$ and $`(X-1)(X^2\Psi_r-\Psi_r^*)=(X^{r+2}+1)(X-1)^2`$.

The finite remainder lies in $1\le r,m\le24$ and includes the individual limits. After removing roots at one, exact Sturm counts and factorization give the two entries above. The first occurs at $P=X\Phi_7+(X^7+1)(X-1)=X^9-X^8-X^7+X^2-1$. The second occurs at $P=X^5\chi+X^3+X^2-X-1$. Each seed is irreducible and Pisot, and $`X^2P-P^*`$ equals $X-1$ times its listed factor. For every other factor $S$ the bound $R_{d^2}\ge M(S)^2>t^2$ exceeds the first ratio.

## All seeds through 1.933

The finite tree for $b=1.89$ retained 630 integral Pisot polynomials in addition to the regular branches. To reach $b=1933/1000$, append four regular Taylor series $`A/f^*`$ to its list. For $f=\chi$ take $A=1+X-X^2-X^3$ and $1-X^2+X^4$. For $f=\Psi_3$ take $A=1-X^4$ and $1+X+X^2$. At levels $33,44,19,32$, respectively, the exact width of the next-coefficient interval is less than $9/4$. Boyd's lemma identifies every continuation of these prefixes as regular by the argument in the original tree. In the four rows, the first nonzero coefficient of $`ff^*-A X^{\deg f}A(1/X)`$ has absolute value one and order below the stopping level. This ensures the two explicitly constructed regular continuations realize the two possible first deviations. [Tree recurrence and pruning proof](a-finite-pisot-tree-for-the-shift-three-gap-above-one.md#the-search-tree) · [Allouche, Frougny and Hare, Lemma 5.3](https://arxiv.org/html/math/0610681#S5.SS3)

The enlarged tree exhausts its branches after 11,260 nodes. It stops ten regular prefixes and 22 nodes inside Boyd's regular interval around $\Phi_3$. It retains 1,145 distinct integral Pisot polynomials, with maximum degree 45. Exact root-squaring verifies the Pisot property for all 1,145 terminals in at most 19 iterations. Checking both hosts at all terminals yields exactly the following five factors at measure at most $61/50$. All five already occur in the $b=1.89$ search. Half-coefficients run from the leading coefficient to the middle coefficient inclusive. The ratios in this table are rounded to nine decimal places. [Boyd's table of Salem polynomials](https://www.cecm.sfu.ca/organics/papers/boyd/paper/html/Salem.html)

| Boyd index | Half-coefficients | $R_{d^2}$ |
| --- | --- | --- |
| 1 | $1,1,0,-1,-1,-1$ | $1.487382613$ |
| 2 | $1,-1,1,-1,0,0,-1,1,-1,1$ | $1.479652613$ |
| 3 | $1,0,0,-1,-1,0,0,1$ | $1.525801835$ |
| 5 | $1,0,0,0,-1,-1$ | $1.593942044$ |
| 6 | $1,-1,0,0,0,0,0,0,-1,1$ | $1.559085658$ |

The regular-family census adds only index 5 below $61/50$. Index 1 is the only factor in this list with a root in $(1,59/50]$. Index 2 has the smallest exactly computed ratio, and its ratio is below $(61/50)^2$, which covers all factors outside the table. The test leaves irregular seeds in $(1.933,2)$ and the possible seeds above two for the general shift-two question. For sequences of seeds tending to two and outputs tending to one, the first discrepancy from the Taylor coefficients $1,2,4,8,\ldots$ must eventually be $\pm1$. An absolute positive fraction of the following row then has an explicit coefficient formula. [Dyadic discrepancy and the coefficient formula](the-first-dyadic-coefficient-error-at-shift-two.md)
