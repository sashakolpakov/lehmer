# One binary array lifting arbitrary torus data on every coordinate line

The [progression estimate](the-two-block-loss-on-arbitrary-selections-of-stride-rows.md) gives near independence in log counts on the coordinate lines of a box, by using mixed radix indices for the sites. Here we obtain **exact simultaneous solvability for every assignment** in a related recurrence problem. It applies also to units with conjugates on the unit circle. The bound on the lifts is independent of the size of the box.

## The integer equations

Let $`P(X)=\sum_{j=0}^d p_j X^j`$ be a monic irreducible integer polynomial with $`|p_0|=1`$ and a root of modulus greater than one. Use $H=\ln M(P)$ and write $`S_i f(n)=f(n-e_i)`$ on $\mathbb Z^r$. Prescribe independently for each axis $i$ an arbitrary array

~~~math
             z_i:\mathbb Z^r\to\mathbb R/\mathbb Z,
              \qquad P(S_i)z_i=0 .
~~~

Thus on each coordinate line one may prescribe any $d$ successive phases. Call dimension $r$ admissible if there is $C=C(P,r)\lt\infty$ such that for **all** these data there are real lifts and one common binary array satisfying

~~~math
          u_i\bmod1=z_i,\qquad |u_i|\le C,\qquad
          P(S_i)u_i=b\quad(1\le i\le r),\qquad b\in\{0,1\}^{\mathbb Z^r}.  \tag{1}
~~~

**Theorem.**

~~~math
      \boxed{\displaystyle
        rH\le1/50\quad\Longrightarrow\quad
        r\text{ is admissible}\quad\Longrightarrow\quad rH\le\ln2 .} \tag{2}
~~~

Consequently a uniform positive gap for $H$ is equivalent to a uniform finite upper bound on the admissible dimensions. To prove the gap it would suffice to find one absolute $r$ at which every such polynomial fails (1).

There is a formulation entirely in terms of finite arrays. On $[0,L)^r\cap\mathbb Z^r$ choose $`c_i`$ taking values in $[0,1)$, with $`a_i=P(S_i)c_i`$ integral wherever all arguments are in the box. Is there one integer $K$ independent of $L$ and the data such that one can always solve

~~~math
               b=a_i+P(S_i)n_i,\qquad
                 b\in\{0,1\},\quad n_i\in[-K,K]\cap\mathbb Z           \tag{3}
~~~

on those sites for every axis? This is equivalent to admissibility. The phases extend line by line in both directions by the two unit coefficients, and (1) gives (3) with $K=\lceil C\rceil+1$. Conversely solve on increasing centered boxes and use a diagonal subsequence, getting (1) with $C=K+1$. At fixed $K,L$ there are only finitely many integer right sides to consider, since $`|a_i|\le\sum_j|p_j|`$. Realizability of a right side is a rational linear feasibility test, including the strict upper bounds on $`c_i`$.

## Volume of a window of phases

Let $X$ be the compact group of all tuples of phase arrays in (1), with product Haar probability over the axes and their individual lines. On a line the group is a $d$-torus in the first $d$ coordinates. For fixed sufficiently small $\epsilon\gt0$ the probability that $L$ consecutive phases are all within $\epsilon$ of zero is

~~~math
                           \exp(-LH+O_{P,\epsilon}(1)).                \tag{4}
~~~

Indeed take $`\epsilon\sum_j|p_j|\lt1/2`$. The representatives near zero satisfy the real recurrence within the window, since the computed integers have magnitude below one. Its modes are $\beta^{-n}$ for the distinct roots $\beta$ of $P$. The first and last $d$ entries bound each mode coefficient in modulus by $`O_P(\epsilon)\min(1,|\beta|^L)`$ by Vandermonde inversion. A box with these radii times a sufficiently small positive constant works in reverse. Counting conjugate pairs by two real dimensions gives (4), as $`\prod_{|\beta|\lt1}|\beta|=e^{-H}`$.

On the box $`Q_L=[0,L)^r\cap\mathbb Z^r`$ the corresponding probability for all axes, around any fixed element of $X$, is

~~~math
                       \exp(-rHL^r+O(L^{r-1})).                       \tag{5}
~~~

From now on constants may depend on $P,r$ and fixed window tolerances. To prove necessity in (2), fix $b$ on $`Q_L`$. On each line differences of real lifts obey the homogeneous recurrence and have sup norm at most $2C$. A ball in this $d$-dimensional normed space can be covered to accuracy $\epsilon$ by $`O_{C,d,\epsilon}(1)`$ balls, by packing disjoint balls of half the radius. Thus the admissible lift windows for one $b$ need at most $\exp(O(L^{r-1}))$ phase balls, enlarging the radius by a constant if necessary to use actual centers. There are only $2^{L^r}$ possible $b$. Apply (5) and let $L$ grow.

## Simultaneous rounding with bounded lifts

Suppose $rH\le1/50$. Write $c$ for the number of contracting roots, counting conjugate pairs twice. Use the real polynomials and rational functions

~~~math
  V(z)=\prod_{|\zeta|=1}(1-z/\zeta),\qquad
  A(z)=\prod_{|\beta|\lt1}\frac{1-z/\beta}{1-\bar\beta z}
              \prod_{|\zeta|=1}\frac{1-z/\zeta}{1-\rho z/\zeta},
~~~

where the products run over roots of $P$ and $0\lt\rho\lt1$. For $\rho$ close enough to one, the sum of squared coefficients of $`\prod_i A(z_i)`$, excluding its constant term one, is less than

~~~math
                  \Lambda=211/5000-128^{-2}.
~~~

Indeed by Parseval it tends to $e^{2rH}-1\le e^{.04}-1\lt\Lambda$. Each neutral factor tends to one almost everywhere on the circle and is uniformly bounded there as $\rho$ tends to one. Fix such a $\rho$.

Take any real seed $f$ supported on $`Q_L`$ with $`\|f\|_\infty\le\delta`$ for a small fixed $\delta\gt0$. Then $`v=\prod_j V(S_j)f`$ has sup norm at most $1/500$ if $\delta$ is small enough. The matrix of $`\prod_j A(S_j)`$ restricted to $`Q_L`$ is lower triangular in lexicographic order, with diagonal one and squared column tails bounded by $\Lambda$. By [triangular rounding (1)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md), there are signs $s$ on $`Q_L`$ and an array $w$ supported there with

~~~math
             s=v+\prod_j A(S_j)w\quad\text{on }Q_L,
                         \qquad \|w\|_\infty\le300.                   \tag{6}
~~~

The quotient $A/P$ has absolutely summable Taylor coefficients since all poles on and inside the circle cancel. The quotient $V/P$ has an absolutely summable **two-sided** Laurent expansion on the circle since it has no pole there. Therefore the real arrays

~~~math
    u_i=\frac12\left(
           \frac1{P(1)}
        + (V/P)(S_i)\prod_{j\ne i}V(S_j)f
        + (A/P)(S_i)\prod_{j\ne i}A(S_j)w\right)
~~~

are bounded by one constant $C$ independent of $L,f$. They satisfy $`P(S_i)u_i=b=(1+s)/2`$ on $`Q_L`$. The phases on this box extend to elements of $X$. The factor $V$ in the seed permits the uniform bound even in the presence of neutral roots.

## Many separated windows from disjoint sets of seeds

Let $a=c+\deg V$ and take $L\gt a$. In direction $i$ use the lines whose other indices all belong to $[a,L)$. On each such line put independent seeds in $[-\delta,\delta]$ at sites $0,\ldots,c-1$ in coordinate $i$, and set all remaining seeds to zero. These sets of sites are disjoint. On a selected line in direction $i$ only the seeds for that direction contribute to $v$, since every other family stays below $a$ in its own coordinate after convolution with $V$.

Read $v$ on each selected line at all contracting roots, using $`\sum_{n=0}^{L-1} v_n\beta^n`$ and conjugate symmetry. The linear map from the seeds to these readings is block triangular in the lexicographic order of the transverse coordinates. Its diagonal blocks are the same invertible real map

~~~math
          (f_0,\ldots,f_{c-1})\mapsto
               \left(V(\beta)\sum_{n=0}^{c-1}f_n\beta^n\right)_{|\beta|\lt1}.
~~~

Indeed $V(0)=1$ and the longitudinal supports end before $a$. Thus the image of all allowed seeds has volume at least $\exp(-O(L^{r-1}))$.

On each such line the reading of the signs differs from that of $v$ by $`O_{P,r}(|\beta|^L)`$. To see this extend the convolution term in (6) to the full line. It vanishes at negative indices by causality and has infinite reading zero at $\beta$ since $A(\beta)=0$. Its coefficients are uniformly bounded by absolute summability. The tail beginning at $L$ gives the stated error.

Consequently the number of distinct joint tuples of sign readings, equivalently binary readings, is at least

~~~math
       \exp\left(r(L-a)^{r-1}LH-O(L^{r-1})\right)
                  =\exp\left(rHL^r-O(L^{r-1})\right) .              \tag{7}
~~~

Indeed for a fixed tuple the possible seed readings lie in a product of boxes of volume $O(e^{-LH})$ per selected line.

Choose one phase window from (6) for every tuple in (7). If two windows are within $3\epsilon$ on $`Q_L`$, round the differences of their real lifts to integers on each line. Call the resulting integer sequence $n$. Taking $`3\epsilon\sum_j|p_j|\lt1/2`$ gives $`P(S_i)n=b-b'`$ at every interior site of that line. The entries of $n$ are uniformly bounded. Hence the polynomial of the difference of the two binary words on the line differs from $P$ times the polynomial of $n$ only in the first $d$ positions and at positions $L,\ldots,L+d-1$, with bounded integer coefficients. Its values at all contracting roots therefore have only $O(1)$ possibilities per line. Each window has at most $\exp(O(L^{r-1}))$ neighbors in this list. Greedy selection retains the lower bound (7) with an adjusted constant and separation greater than $3\epsilon$.

By (5) the union of the disjoint $\epsilon$-neighborhoods of the selected windows in $X$ has Haar probability at least $\exp(-O(L^{r-1}))$.

## A missing pattern costs volume in the whole box

Suppose (1) fails for the constant $C$ above. By compactness some phase data already admit no real lifts bounded by $C$ and common bits on a finite centered box, testing the equations where all arguments lie inside. Otherwise a diagonal limit gives a solution on the lattice. The locally feasible set of phase windows is compact as a projection of a compact set. Choose a nonempty open cylinder $U$ around the forbidden data disjoint from this set even after perturbing its phases by $\epsilon$, decreasing the fixed $\epsilon$ in the preceding estimates if necessary.

Thus all the neighborhoods just constructed avoid $U$ at every translate of this finite box inside $`Q_L`$. We show such avoidance has probability at most $`\exp(-c_0 L^r)`$ with $`c_0\gt0`$. This will contradict (7).

Choose a nonnegative trigonometric polynomial $G$ in finitely many phases with $G\ge1$ outside $U$ and Haar mean $\gamma\lt1$. Indeed approximate a nonzero continuous bump with values in $[0,1]$ supported in $U$ by a real trigonometric polynomial, subtract it from one and add the uniform approximation error. This uses just approximation on a finite product of line tori.

For translations by vectors in $M\mathbb Z^r$, with $M$ sufficiently large depending on $G,P$, the mean of the product of any finite number of **distinct translates** of $G$ is exactly the product of the means. Here is a direct verification. On each coordinate line a character is a Laurent polynomial in the backward shift modulo $P$. This follows by reducing to $d$ consecutive free coordinates using both unit ends. Expand the product into characters, discarding terms with zero coefficient. If a nontrivial character occurs in one factor, choose a line on which it is nontrivial. Take $M$ larger than the transverse diameter of the supports. Other translates contributing on that line then differ from the chosen translate only in its longitudinal coordinate.

Evaluate the line polynomials at a fixed root $\xi$ with $`|\xi|\gt1`$. A character is nontrivial on the line exactly when this value is nonzero by irreducibility. Before translation the nonzero moduli lie in a fixed finite subset of $(0,\infty)$, with minimum $`b_0`$ and maximum $`b_1`$. Longitudinal translations multiply the values by powers of $\xi$ with exponents separated by at least $M$. Choose $M$ also satisfying

~~~math
                         b_1/(|\xi|^M-1)\lt b_0.
~~~

The largest exponent then dominates every other term together. The product character is nontrivial, so its integral vanishes. Only the constant characters survive, proving the factorization. If $G$ is constant the assertion is immediate.

There are $\gg L^r$ such translates with the cylinder inside $`Q_L`$. Their product majorizes the indicator of avoidance and integrates to $\gamma$ raised to their number. This proves the claimed exponential bound and completes (2).

The finite equations (3) therefore give a different remaining problem. Find an absolute number of axes for which every polynomial in the stated class, at every integer bound $K$, admits a finite incompatible assignment. The theorem does not supply that obstruction.

## Unbiased binary solutions on every finite box

There is a stronger obstruction using the same finite equations. Let $r\ge1$, $s\ge0$ be integers. Suppose dimension $2r+s$ is admissible with bound $C$. In particular this holds if $(2r+s)H\le1/50$. Put

~~~math
             K=\left\lceil C+1+1/|P(1)|\right\rceil .
~~~

For every $L\ge1$ and every legal input $`c_1,\ldots,c_r`$ to (3) on $Q=[0,L)^r\cap\mathbb Z^r$, let $\mathcal F$ be the set of binary arrays $b$ on $Q$ for which (3) has integer solutions $`n_1,\ldots,n_r`$ with this $K$. There is a **single probability law** on $\mathcal F$ satisfying

~~~math
    \boxed{\displaystyle
       \Pr(b_x=1)=\tfrac12\quad(x\in Q),\qquad
       \mathsf H((b_x)_{x\in J})\ge sH |J|\quad(J\subseteq Q).}       \tag{8}
~~~

Entropy is in nats. For $s=0$ this says precisely that the constant array $1/2$ lies in the convex hull of the binary solutions. Thus a single linear functional strictly separating this array from the solutions forbids admissibility in twice the dimension at the indicated bound.

### The complement and the two sets of slices

Extend the prescribed phases $`c_i\bmod1`$ to $`z_i`$ on $\mathbb Z^r$ by the line recurrence. The complement data are

~~~math
                      z_i'=1/P(1)-z_i\pmod 1 .
~~~

They satisfy the same recurrence since $`P(S_i)`$ sends the constant $1/P(1)$ to one. On a slice prescribed $`z_i`$ call its sign $+1$ and keep its bits and lifts. On a slice prescribed $`z_i'`$ call its sign $-1$ and replace each bit $b$ by $1-b$ and each corresponding lift $`u_i`$ by $`1/P(1)-u_i`$. In either case the resulting lifts reduce to $`z_i`$ and their readings are the resulting common bits. Subtracting $`c_i`$ on $Q$ gives integer carries of absolute value at most $`C+1/|P(1)|+1\le K`$. Thus every resulting binary slice belongs to $\mathcal F$.

Fix an arbitrary nonzero vector $w\in\mathbb R^Q$ and define $\sigma(x)=1$ for $`w_x\ge0`$ and $-1$ otherwise. Use coordinates $(x,y,v)$ of $\mathbb Z^r\times\mathbb Z^r\times\mathbb Z^s$. For every $v$ and $y\in Q$, prescribe on the first $r$ axes of the $x$-slice the data of sign $\sigma(y)$. For every $v$ and $x\in Q$, prescribe on the second $r$ axes of the $y$-slice the data of sign $-\sigma(x)$. Outside the indicated slices take zero phases. These prescriptions concern different axes and can be made independently.

For any joint solution write $B(x,y,v)$ for its common bit. At fixed $v$, after applying the indicated complements let $`X_{y,v}`$ be the resulting binary array on the $x$-slice and $`Y_{x,v}`$ that on the $y$-slice. Write $`W(b)=\sum_{x\in Q} w_x(b_x-1/2)`$. The following identity holds for every $v$,

~~~math
       \sum_{y\in Q}|w_y|W(X_{y,v})+
       \sum_{x\in Q}|w_x|W(Y_{x,v})=0.                               \tag{9}
~~~

The first sum is $`\sum_{x,y}w_x w_y(B(x,y,v)-1/2)`$ and the second is its negative. Choose a slice with probability proportional to the indicated weight, dividing by $`2\sum_x|w_x|`$. This gives a law on $\mathcal F$ with $\mathbb E W=0$. For $s=0$ there are no other axes. The compact convex hull of $\mathcal F$ then contains the constant array $1/2$ by separation, proving that case.

### Entropy on every subset from the remaining axes

Let $s\ge1$ and take $`V_M=[0,M)^s\cap\mathbb Z^s`$. At each $(x,y)\in Q^2$ prescribe on the last $s$ axes an independent uniform choice from a finite list of phase targets on $\mathbb Z^s$ separated by more than $3\epsilon$ on $`V_M`$. Such a list has log size at least $sHM^s-O(M^{s-1})$ by taking a maximal separated set and applying (5) in dimension $s$. Use zero phases elsewhere on these axes. For every list of choices take one joint solution with lift bound $C$, possible by hypothesis.

For any one vertical slice $(x,y)$ its binary array on $`V_M`$ leaves at most $\exp(O(M^{s-1}))$ possibilities for the chosen target. Indeed the bounded real lifts on every vertical line with fixed bits have differences in the homogeneous recurrence space. The covering argument after (5) applies with radius $\epsilon$, so each ball meets at most one target of the separated list. This estimate is uniform over all choices on the other slices.

Consequently for every $y\in Q$ and every $J\subseteq Q$ the entropy of all the bits at $(x,y,v)$ for $x\in J$, $`v\in V_M`$ is at least

~~~math
                  |J|\big(sHM^s-O(M^{s-1})\big).
~~~

This follows by subtracting the log number of remaining possibilities from the entropy of the independent target choices at these sites. Complementing the slice when required preserves entropy. By subadditivity over $v$, the average entropy of $`X_{y,v}`$ restricted to $J$ is at least $`|J|(sH-O(1/M))`$. The same reasoning holds for every $`Y_{x,v}`$.

Choose $v$ uniformly in $`V_M`$ and then use the weighted choice in (9). Concavity gives the same entropy lower bounds for this law on $\mathcal F$, and (9) gives $\mathbb E W=0$. A subsequential limit as $M$ grows achieves all the entropy inequalities of (8) exactly and still has $\mathbb E W=0$.

Finally, the laws satisfying the entropy inequalities form a compact convex set by continuity and concavity. Its image under the map taking the vector of bit means is compact and convex as well. Every linear functional takes its value at the constant array $1/2$ somewhere on that image, by the argument for the arbitrary $w$ above. Separation proves (8).
