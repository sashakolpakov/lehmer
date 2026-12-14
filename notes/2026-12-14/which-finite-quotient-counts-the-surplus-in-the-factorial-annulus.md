# Which finite quotient counts the surplus in the factorial annulus?

One integer matrix gives a finite subset-sum test for the surplus above one half at each individual input. Its columns are the original power positions with a row of ones appended. Taking the quotient by the columns of a largest minor removes the contribution from the dimension.

Use the factorial schedule $D=j!$, $a=D\lceil\ln D\rceil$ and the retained prime and multiplier pairs of the [finite half-rate theorem](a-finite-half-rate-threshold-in-factorial-dimension.md). Write $F$ for the fraction of frequencies with $|\sum_{i<a}e_p(vx^i)|\ge a-1$, where $e_p(t)=\exp(2\pi it/p)$, and put $T=-\ln F$. Define $P$ from any collision with digits from zero through $3^a$ on the first $D+1$ powers. Take the difference polynomial, divide out its coefficient gcd, and choose its leading coefficient positive. For sufficiently large $j$ this always gives the same monic polynomial of degree $D$. Indeed the lifting theorem identifies a nontorsion unit of degree $D$ at the mark. A polynomial of degree at most $D$ and height $3^a$ vanishes at the mark precisely when it vanishes at this unit. Every nonzero such relation is a scalar multiple of its minimal polynomial.

For $0\le i<a$, let $v_i\in\mathbb Z^D$ be the coefficient vector of the remainder of $X^i$ modulo $P$, in increasing order of degree. Set $w_i=(1,v_i)$ and $d=D+1$. Choose $d$ columns $B$ of the matrix $W=(w_0,\ldots,w_{a-1})$ with largest absolute determinant. The rank is $d$: the polynomials $X^i(X-1)$ for $i<D$ evaluate to a rational basis of the degree-$`D`$ field, so the consecutive differences span $D$ dimensions in the last coordinates. The initial column supplies the first coordinate. Form the finite abelian group
```math
 G=\left(\sum_{i\lt a}\mathbb Z w_i\right)\big/\left(\sum_{i\in B}\mathbb Z w_i\right).
```
For an integer $s\ge1$ let $K_s$ count the elements of $G$ represented by $\sum_{i<a}u_i w_i$ with $0\le u_i<s$ integers. Define $r=\lfloor\sqrt D/(\ln D)^2\rfloor$. For all sufficiently large $j$, uniformly in the retained pair and every choice of maximizing columns,
```math
 \ln K_r-O(D\ln\ln D)
 \ \le\ T-\tfrac12 a
 \ \le\ (1+O(\varepsilon_D))\ln K_r+O(D\ln\ln D).                                       \tag{1}
```
Here $\varepsilon_D=(\ln\ln D/\ln D)^{1/6}$. On every sequence with bounded $T/a$, the single count recovers the normalized surplus up to $o(1)$. In particular a fixed exponential lower bound for $K_r$ at every retained input on infinitely many factorial widths is necessary and sufficient for the fixed surplus. On any sequence of individual marks, the decay rate tends to one half exactly when $\ln K_r=o(a)$. The unresolved inequality in this formulation is $K_r\ge e^{ca}$ with one absolute $c>0$. The size of the group alone gives the upper bound $K_r\le |G|$.

## From represented classes to frequency decay

Set $q=\lfloor\sqrt D/\ln D\rfloor$ and $\eta=1/\ln D$. At each site independently draw $A_i$ from $0,\ldots,q-1$ with probabilities proportional to $\exp(-\eta A_i/q)$. Its largest atom is at most $e^\eta/q$. For a single draw the finite geometric series gives
```math
 |\mathbb E e^{itA_i}|^2\ge
  \exp[-2q^2(1-\cos t)/\eta^2].
```
At a counted frequency let $u$ be the argument of $\sum_{i<a}e_p(vx^i)$. For $|h|\le1/\sqrt a$, set $t_i=2\pi v x^i/p-u+h$. Then $\sum_i(1-\cos t_i)=a-|\sum_i e_p(vx^i)|\cos h\le3/2$. Integrating the common phase over a full turn and averaging over $v$ gives the collision probability of $(\sum_i A_i,\sum_i A_i x^i\bmod p)$. The intervals just exhibited give a lower bound $F e^{-3q^2/\eta^2}/(\pi\sqrt a)$ for it. This same collision probability is obtained using the integral columns $w_i$. Indeed word differences have height below $q$, and their scalar readings at the prime preserve all native equalities since a nonzero native difference has absolute norm at most $(aq)^D M(P)^{a-1}<p$, using $M(P)\le\sqrt a$ for the marked factor of a signed return. Here $M(P)$ is the product of $\max(1,|z|)$ over its roots. [Geometric digit bound](bounded-coefficient-returns-at-every-scale-of-the-factorial-annulus.md#counting-through-the-residues-of-a-digit)

Write $m=a-d$. On the $m$ sites outside $B$, any fiber of the $q$-digit cube in $G$ contains at most $(q+r-1)^m/K_r$ words. Translate that fiber separately by one $r$-digit representative for each of the $K_r$ group elements. The translates are disjoint in the cube of side $q+r-1$. Representatives need only use the outside sites, since all basis columns vanish in $G$. Under the tilted law the largest outside endpoint probability in $G$ is at most $e^{\eta m}(1+r/q)^m/K_r$. A full integral collision requires the two outside endpoints to agree in $G$. Conditional on the outside words, linear independence fixes the difference of the remaining $d$ digits coordinate by coordinate, if a collision is possible. The chance of any prescribed difference in one coordinate is at most its largest atom $e^\eta/q$. The upper bound on the full collision and the preceding lower bound give
```math
 T\ge d\ln q+\ln K_r-\eta a-m\ln(1+r/q)-3q^2/\eta^2-\ln(\pi\sqrt a).
```
The last four costs together are $O(D)$, and $d\ln q=a/2-D\ln\ln D+O(D)$. This proves the first inequality in (1).

## From frequency decay to represented classes

Take $k=a\lceil 1+T\rceil$ independent uniform draws from the $a$ sites, with replacement. The collision probability of the sum at the prime is at most $F+(1-1/a)^{2k}\le 2F$ by its Fourier formula. Also $T=O(a\ln(2a))$. For this elementary bound divide the circle into $\lceil 2\pi\sqrt a\rceil$ equal arcs and pigeonhole the $a-1$ phases relative to the first one. Subtracting a fixed frequency in a most populated box puts the others in the counted annulus, including the zero difference.

Let $N_i$ be the occupancy of site $i$. With probability at least $1/2$ all $|N_i-k/a|$ are at most $L=\lceil C\sqrt a\ln(2a)\rceil$ for an absolute $C$. In fact each occupancy is binomial with mean $k/a=O(a\ln(2a))$, and the binomial tail bound $2\exp[-t^2/(2(k/a+t))]$ and a union bound suffice. Subtracting $k/a$ at every site translates all endpoints by a fixed vector. The centered integral sums on this event belong to the zonotope $Z=\sum_i[-L,L]w_i$ and occupy at most $K_{2L+1}$ cosets of the basis lattice.

Inside any one coset, the number of points in $Z$ is at most $(2L)^d\binom{a+d}{d}$. The translates of the half-open fundamental parallelotope on $B$ by these points have disjoint interiors and are contained in its sum with $Z$. The volume of a zonotope is the sum of its absolute maximal minors. Here every unscaled minor has determinant at most $|\det W_B|$, including minors that use copies of basis columns. Its scaling factor is at most $(2L)^d$. Dividing the resulting volume bound by $|\det W_B|$ proves the count. [Zonotope volume formula, from Theorem 1.2 with the base polytope a point](https://www.numdam.org/article/ALCO_2019__2_6_1159_0.pdf#page=4)

Cauchy–Schwarz now gives $T\le \ln K_{2L+1}+d\ln(2L)+\ln\binom{a+d}{d}+\ln8$. The dimension term is $a/2+O(D\ln\ln D)$ and the binomial term is $O(D\ln\ln D)$. It remains to compare the two digit ranges in the *same* finite group.

Write $A$ for its binary subset sums, so $K_{h+1}=|hA|$, where $hA$ denotes the sum of $h$ copies. Put $N=\lceil\log_2(2L)\rceil$, $I=\lfloor\log_2(r-1)\rfloor$ and $f_i=\ln|2^i A|$. The polynomial growth bound for images of integer boxes gives
```math
 f_N-f_i\le(1+6(N-i))(f_{i+1}-f_i)\qquad(0\le i\lt I).
```
Indeed $2^i A$ itself is a box image, and its doubling ratio is exactly $\exp(f_{i+1}-f_i)$. Put $d_i=f_N-f_i$. Iteration and the elementary harmonic sum give
```math
 d_I\le f_N\prod_{s=N-I+1}^N\left(1-\frac{1}{1+6s}\right)
       \le C f_N\left(\frac{N-I+1}{N+1}\right)^{1/6}.
```
Since $N\asymp\ln D$ and $N-I=O(\ln\ln D)$, we have $\ln K_{2L+1}\le f_N\le (1+O(\varepsilon_D))f_I\le(1+O(\varepsilon_D))\ln K_r$. This proves (1). [Box growth inequality with absolute constant six](../../research/lehmer-mahler-measure/polynomial-growth-and-rectification-of-binary-subset-sums.md#growth-at-dyadic-scales)

## What this group retains about ordinary subsets

In the same quotient each coset contains at most $\binom{a+d}{d}$ distinct augmented binary endpoints, by the parallelotope argument with the segments $[0,w_i]$. The augmented count includes the cardinality of a subset and therefore lies between the original number $Y_a$ of binary sums and $(a+1)Y_a$. Native and prime binary equalities agree. Consequently
```math
  \ln Y_a-\ln\binom{a+d}{d}\ \le\ \ln K_2\ \le\ \ln Y_a+\ln(a+1).       \tag{2}
```
This single group preserves the exponential rate of the original binary count, uniformly over the inputs. Equations (1) and (2) give $T\ge a/2+\ln Y_a-O(D\ln\ln D)$ at the very same mark. In particular every sequence attaining the half rate has subexponential ordinary binary support.

## When one integer determinant suffices

Put $R(X)=(X-1)P(X)$ and let $C$ be the $d$-by-$`a`$ integer matrix whose column $i$ is the power-basis coefficient vector of $X^i\bmod R$, starting at $i=0$. Its first $d$ columns are the identity. A polynomial reads zero on the augmented columns precisely when it is divisible by $R$, since $P(1)\ne0$. The first $d$ augmented columns therefore form an integral basis of their entire column lattice, and $C$ expresses all columns in this basis. In particular $|G|$ is the largest absolute $d$-column minor of $C$. Cauchy–Binet gives
```math
 \ln|G|\le \tfrac12\ln\det(CC^{\mathsf T})
        \le \ln|G|+\tfrac12\ln\binom{a}{d}.                            \tag{3}
```

If $`r\ge 2+\|R\|_1`$, where the norm sums absolute coefficients, then every group element is represented and $K_r=|G|$. To see this, subtract integer multiples of the maximizing columns to put an integral representative in their half-open fundamental parallelotope. It has a real coefficient word $f$ with all digits in $[0,1)$ on those columns and zero elsewhere, and an integral coefficient word $g$ on the full list. The polynomial $g-f$ is $R u$ for a real polynomial $u$ of degree less than $a-d$, by real division and the full rank of the first $d$ columns. Replace $u$ by its coefficientwise nearest integers. The new word $g-R\lfloor u\rceil$ is integral with the same reading and lies coefficientwise between $`-\|R\|_1/2`$ and $`1+\|R\|_1/2`$. Translating this single integer digit interval to start at zero permutes the group classes. This proves coverage. [Rounding coefficients of a recurrence](../../research/lehmer-mahler-measure/digit-height-for-covering-geometric-powers-and-their-local-quotients.md#the-real-box-of-words-at-an-algebraic-integer)

The restriction $`2+\|R\|_1\le r`$ still includes the families that attain the limiting worst rate. For each fixed normalized base polynomial $Q$ used in the factorial theorem, its substitutions $P(X)=Q(X^{D/\deg Q})$ satisfy $`\|R\|_1\le2\|Q\|_1`$ for all $D$ in that family, whereas $r\to\infty$. It follows that on the restricted retained pairs
```math
 \lim_{j\to\infty}\min_{p,x}\frac{\ln\det(CC^{\mathsf T})}{2a}=H_0,
 \qquad H_0=\inf_{\alpha}\ln M(\alpha)
```
over nontorsion algebraic units. Indeed every bounded normalized determinant sequence has the same limit points as $(T-a/2)/a$ on those same inputs, by (1) and (3). The factorial lower bound applies to all pairs. For the upper bound take fixed bases of measure arbitrarily close to the infimum and use their realized rates in every sufficiently large dyad. Thus proving $\det(CC^{\mathsf T})\ge\exp(2ca)$ for all pairs in this restricted class, on infinitely many widths and with one absolute $c>0$, suffices. This is a positive integer computable by polynomial division and one determinant. A uniform lower bound of that strength remains open. [Attainment in each dyad](a-finite-half-rate-threshold-in-factorial-dimension.md#attaining-the-bounds-in-each-prescribed-dyad)

The same limiting minimum holds if the prime, multiplier and binary collision tests are all removed. Minimize over **all** monic irreducible integer polynomials $P$ of degree $D$ with constant coefficient $\pm1$, with $P$ dividing no $X^m-1$, and with $`2+\|(X-1)P\|_1\le r`$. For the lower bound let $V$ denote multiplication by $X$ in the power basis modulo $R$, and put $s=a-d$. The first and last $d$ columns of $C$ are disjoint copies of $I$ and $V^s$, respectively. Therefore
```math
 \tfrac12\ln\det(CC^{\mathsf T})
 \ge\tfrac12\ln\det(I+V^s(V^s)^{\mathsf T})\ge s\ln M(P).
```
For the last inequality take $k$ equal to the number of roots of $P$ outside the unit circle. The product of the $k$ largest singular values of $V^s$ is the operator norm of its $`k`$th exterior power, at least its spectral radius $M(P)^s$. The determinant on the right is the product of $1+\sigma_i^2$ over all singular values. This proves the lower limit because $s/a\to1$. The same fixed-base examples already give the upper limit in the larger class. Thus the unrestricted polynomial statement uses only integer matrices specified by their first columns and one monic recurrence.

There is also a formula using only the coefficients $R(X)=\sum_{k=0}^d r_k X^k$. Extend $r_k$ by zero outside $[0,d]$, set $b_h=\sum_k r_k r_{k+h}$, and take the $(a-d)$-by-$`(a-d)`$ matrix $H=(b_{i-j})_{0\le i,j<a-d}$. Then
```math
                              \det H=\det(CC^{\mathsf T}).                 \tag{4}
```
Indeed the coefficient rows of $R,XR,\ldots,X^{a-d-1}R$ form a matrix $S$ with $SS^{\mathsf T}=H$ and $SC^{\mathsf T}=0$. Complementary maximal minors of matrices spanning orthogonal subspaces are equal in absolute value up to a common factor, by the exterior-product formula for the orthogonal complement. Here that factor is one. The first $d$ columns of $C$ form the identity, and the complementary last $a-d$ columns of $S$ form a triangular matrix with diagonal one. Summing squares of complementary minors proves (4).

For this last theorem one may even allow any monic integer $R$ of degree $D+1$ with unit constant term, $R(1)=0$, $`2+\|R\|_1\le r`$, and at least one root outside the unit circle. The exterior-power lower bound applies verbatim to its multiplication matrix, including repeated roots. At least one irreducible unit factor contains an exterior root and has measure at least $e^{H_0}$, and all other factors have measure at least one. The examples realizing the upper limit already belong to this class. Therefore the assertion $\det H\ge e^{2ca}$ for all these coefficient sequences at infinitely many $j$, for some absolute $c>0$, is equivalent to the fixed surplus.

## An exponential bound from the signs of the autocorrelations

Suppose $b_k\le0$ for all $k\ge1$. Put $t_k=-b_k$ and $W_+=\sum_{k\ge1}t_k$. Since $R(1)=0$, we have $b_0=2W_+$. In this case the integer matrix in (4) satisfies the explicit bound
```math
                                 \det H\ge W_+^{a-d}\ge2^{a-d}.           \tag{5}
```
To see this, on the integer line put $t_k$ parallel edges between each pair of sites at distance $k$. Retain $a-d$ consecutive vertices and identify all their exterior neighbors with a single root. Then $H$ is the reduced Laplacian of this finite multigraph. Every retained vertex has $W_+$ choices of an edge leading left, possibly directly to the root. Every such assignment is a spanning tree directed toward the root, since an interior step strictly decreases the coordinate. The matrix-tree theorem gives (5). The last inequality uses integrality. If $W_+=1$, then $\sum_k r_k^2=2$ and $R(1)=0$ forces a binomial whose roots all have modulus one.

There is a further positive test even when the signs on $R$ itself are mixed. If a monic cyclotomic product times $R$ has all its off-diagonal autocorrelations nonpositive, use its corresponding weights $t_k$. On the unit circle its squared modulus is $\sum_k t_k|1-z^k|^2$. Weighted arithmetic–geometric mean and the zero circle mean of $\ln|1-z^k|$ give $2\ln M(R)\ge\ln W_+$, since multiplication by the cyclotomic product preserves the measure. The exterior-power argument above gives (5) for the original $H$ as well. For example $R_0=X^4+X^2-X-1$ has $t_3=t_4=1$ and all other weights zero. For every sufficiently large $j$, set $h=D/3$, $Q=R_0/(X-1)$ and $R=(X-1)Q(X^h)$. Multiplication by $(X^h-1)/(X-1)$ gives $R_0(X^h)$, with weights at $3h,4h$. These are actual degree-$`D+1`$ instances of the coefficient problem, with bounded coefficient norm and $\det H\ge2^{a-d}$. The general determinant inequality also includes inputs with noncyclotomic zeros on the unit circle. Such a zero would force every $1-z^k$ with positive weight to vanish in this decomposition.

## An exact finite calculation

At the degree-six example $P=X^6-X^3-1$ and $a=12$, there are $\binom{12}{7}=792$ maximal minors. The largest absolute value is eight, attained three times. The first maximizing index set in lexicographic order is $0,1,2,3,9,10,11$. The quotient for it is $(\mathbb Z/2\mathbb Z)^3$, and columns $6,7,8$ represent a basis modulo two in this quotient. Thus $K_2=K_3=8$. Here $\det(CC^{\mathsf T})=1458$. These finite counts illustrate the construction at small degree. The following PARI/GP commands verify them exactly.

```gp
P=x^6-x^3-1; R=(x-1)*P;
C=matrix(7,12,i,j,polcoef(lift(Mod(x,R)^(j-1)),i-1));
m=0; c=0; forsubset([12,7],s,z=abs(matdet(vecextract(C,[1..7],s)));if(z>m,m=z;c=0);if(z==m,c++));
B=vecextract(C,[1..7],[1,2,3,4,10,11,12]);
if([m,c,abs(matdet(B)),matdet(C*C~)]!=[8,3,8,1458],error("minor count"));
S=matrix(5,12,i,j,if(j<i || j>i+7,0,polcoef(R,j-i)));
if(matdet(S*S~)!=1458,error("Toeplitz determinant"));
if(matsnf(B)!=[2,2,2,1,1,1,1],error("Smith invariants"));
if(matrank(Mod(2*B^-1*vecextract(C,[1..7],[7,8,9]),2))!=3,error("binary generators"));
```
