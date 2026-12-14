# The integer discriminant in the Salem Toeplitz determinant

Let $P$ be the minimal polynomial of a Salem number $\lambda>1$, $D=\deg P$, $h=\ln\lambda$ and $`\Delta=|\mathop{\mathrm{disc}}P|`$. Write $R=(X-1)P=\sum_k r_k X^k$ and $d=D+1$. For $a\ge d$, let $H_a$ be the $(a-d)$-by-$`(a-d)`$ Toeplitz matrix with $(i,j)$ entry $\sum_k r_k r_{k+i-j}$, treating missing coefficients as zero. Measure the minimum circular separation $\delta$ between the $D-2$ unit-circle conjugates of $\lambda$ in turns. If $a\delta\ge12$, then
```math
 \ln\det H_a=2(a-1)h+(D-1)\ln a-\ln\Delta+O(D(1+h)),                 \tag{1}
```
with an absolute constant. The upper bound in (1) holds at every width $a\ge d$ without a spacing hypothesis. In particular (1) applies when noncyclotomic circle roots occur and the off-diagonal autocorrelations have both signs.

The earlier Salem volume bound uses a neutral Fourier matrix at a spacing-dependent width. Two changes give (1) at the specified width. The first and last columns capture the expanding real conjugate while the same determinant captures all neutral rows. The nonzero integer $P(1)$ controls the real-to-neutral factors uniformly as $\lambda\downarrow1$. [Earlier finite Salem volume test](../../research/lehmer-mahler-measure/neutral-conjugate-separation-and-finite-salem-volume.md)

## Two real rows and the complete neutral determinant

Let $C$ have as its columns the power-basis coefficients of $1,X,\ldots,X^{a-1}$ modulo $R$. Its first $d$ columns form the identity. The complementary minors of the shifts of $R$ give $\det H_a=\det(CC^{\mathsf T})$. Let $F$ evaluate the same $a$ monomials at all $d$ roots of $R$. Its first $d$ columns give a Vandermonde matrix $V$ and $F=VC$. Thus
```math
 \det H_a=\frac{\det(FF^*)}{|P(1)|^2\Delta}.                          \tag{2}
```
[Complementary-minor identity (4)](which-finite-quotient-counts-the-surplus-in-the-factorial-annulus.md#when-one-integer-determinant-suffices)

Put $A=(X-\lambda)(X-\lambda^{-1})$ and $S=P/A$. Change the columns of $F$ to the evaluations of $1,X^{a-1},A,XA,\ldots,X^{a-3}A$. The coefficient matrix $B$ of this change has operator norm at most $L=\sqrt{1+(2+\lambda+\lambda^{-1})^2}$ because the two endpoint columns are orthonormal and convolution by $A$ has norm at most its coefficient one-norm. The last $a-2$ columns vanish at both real places. In Cauchy–Binet retain the minors of $FB$ using both endpoint columns. Let $z$ range over the $u=D-1$ roots of $(X-1)S$, and let $E=(z^j)_{z,0\le j<a-2}$. Factoring the determinants on their real and neutral rows yields
```math
 L^{2d}\det(FF^*)\ge
 (\lambda^{a-1}-\lambda^{-(a-1)})^2
 \prod_z |A(z)|^2\,\det(EE^*).                                       \tag{3}
```

On the unit circle $|A(z)|=|1-z|^2+(\lambda-1)^2/\lambda$. At the roots of $S$ the product is at least $|S(1)|^2$. The extra factor at $z=1$ has modulus $(\lambda-1)^2/\lambda$. Since $|S(1)|=\lambda |P(1)|/(\lambda-1)^2$,
```math
 \prod_z|A(z)|\ge\frac{\lambda |P(1)|^2}{(\lambda-1)^2}.               \tag{4}
```
Combining $1-\lambda^{-2(a-1)}\ge1-\lambda^{-2}$ with (2)–(4) leaves the factor $|P(1)|(\lambda+1)/(\lambda(\lambda-1))\ge1/\lambda$ in the square root, in addition to $\lambda^{a-1}/\sqrt\Delta$.

Adding $1$ to the neutral conjugates leaves separation at least $\delta/2$, since each nonreal unit root has its inverse among the original conjugates. Put $m=\lfloor(a-1)/2\rfloor$. To bound $`EE^*`$ from below weight the first $2m-1$ columns by the triangular weights $1-|j-m+1|/m$ in the Gram sum. The weighted Gram is positive semidefinite and bounded above by $`EE^*`$. Its diagonal is $m$ and an off-diagonal magnitude at circular distance $v$ is at most $1/(4m v^2)$ by the finite Fejér kernel formula. On each side, the $`k`$th point is at distance at least $k\delta/2$. Summing the two tails shows that the off-diagonal row sum is at most $4/(m\delta^2)$, using $\sum_{k\ge1}k^{-2}<2$. We have $m\delta\ge4$ under $a\delta\ge12$, since $\delta\le1/2$. Hence $`EE^*\succeq(3m/4)I`$. Substituting into (3), using $\ln L=O(1+h)$, proves the lower bound of (1).

For the upper bound apply Hadamard directly in (2). Each neutral row has squared norm $a$, and the real rows give two geometric sums. Hence
```math
 \det H_a\le
 \frac{a^{D-1}\lambda^{2(a-1)}}
 {|P(1)|^2\Delta(1-\lambda^{-2})^2}.                                  \tag{5}
```
Since $|S(1)|\le2^{D-2}$, the integer $|P(1)|\ge1$ gives $1\le2^{D-2}(\lambda-1)^2/\lambda$. For $\lambda\le2$ this implies $-\ln(1-\lambda^{-2})=O(D)$, and for $\lambda\ge2$ that expression is bounded. This proves the upper bound.

## The exact remaining Gram matrix when angles cluster

Let $G_b=(\sum_{j=0}^{b-1}(z\bar w)^j)_{z,w}$ on the same $u=D-1$ neutral frequencies, including $1$. At every $a\ge D+1$, for arbitrary angular spacings,
```math
 \ln\det H_a=2(a-1)h-\ln\Delta+\ln\det G_a+O(D(1+h)).                 \tag{6}
```
For the upper bound in (5), replace $a^{D-1}$ by $\det G_a$ using the block determinant inequality for the real and neutral rows. Equation (3) already gives the lower bound with $G_{a-2}$. To compare the two lengths, write $v_j$ for column $j$ of the neutral evaluation matrix. For $b\ge u$, the monic neutral polynomial $(X-1)S$ expresses $v_b$ in terms of the last $u$ columns of $G_b$'s underlying evaluation matrix. Its coefficient vector has norm at most $2^u$ since all its roots have modulus one. If $`G_b=VV^*`$ and $v_b=Vc$, then $`v_b^*G_b^{-1}v_b\le\|c\|^2`$ because $`V^*(VV^*)^{-1}V`$ is a projection. The matrix determinant lemma now gives $\det G_{b+1}/\det G_b\le1+4^u$. Using this twice costs $O(D)$ in the log, as asserted. Thus even when two angles almost coincide, the whole effect on (1) is given, up to its stated error, by $\ln\det(G_a/a)$.

## The factorial width

Take $D=j!$, $a=D\lceil\ln D\rceil$, and a sequence of Salem polynomials with bounded $h$ and $a\delta\ge12$. Equation (1) becomes
```math
 \frac{\ln\det H_a}{2a}
 = h+\frac{1}{2\ln D}\ln\!\left(\frac D{\Delta^{1/D}}\right)+o(1).     \tag{7}
```
Here $1\le\Delta\le D^D e^{2(D-1)h}$ by integrality and Hadamard on the power-basis Vandermonde. This bounds the error incurred by replacing $\lceil\ln D\rceil$ by $\ln D$. For example, $\Delta^{1/D}\le D^{1-\epsilon}$ forces $\ln\det H_a/(2a)\ge h+\epsilon/2-o(1)$. A sequence with the left side tending to zero must have $h\to0$ and $\ln(\Delta^{1/D})/\ln D\to1$. Conversely those last two limits already imply determinant rate zero without spacing, by (5) and $\det H_a\ge1$.

At retained prime marks on this schedule with $`2+\|R\|_1\le\lfloor\sqrt D/(\ln D)^2\rfloor`$, the full digit quotient is represented. The quotient-count theorem therefore gives the actual annulus rate
```math
 \frac{-\ln F_a}{a}
 =\frac12+h+\frac{1}{2\ln D}\ln\!\left(\frac D{\Delta^{1/D}}\right)+o(1)
```
under the hypotheses of (7). Here $F_a$ is the proportion of frequencies where the sum of the $a$ original character values has modulus at least $a-1$. Both the spacing and polynomial discriminant can be checked on the given polynomial. [Finite quotient and coverage, equations (1) and (3)](which-finite-quotient-counts-the-surplus-in-the-factorial-annulus.md#when-one-integer-determinant-suffices)

For a finite example use the Salem polynomial $P=X^4-X^3-X^2-X+1$. Its two trace roots are $(1\pm\sqrt{13})/2$, one above two and the other in $(-\sqrt2,-1)$. The latter gives a conjugate pair on the circle of separation greater than $1/4$ in turns. The two traces are conjugate over the rationals and a square discriminant of the quadratic for $X$ in the real quadratic trace field would remain a square at both real embeddings, which is impossible at the trace in $(-2,2)$. Thus $P$ is irreducible, and the circle conjugates have infinite order. At $a=64$ the spacing test applies. This recurrence has autocorrelations $(10,-4,0,-4,4,-1)$ and $`|\mathop{\mathrm{disc}}P|=507`$. The two integer determinant computations below agree.

```gp
P=x^4-x^3-x^2-x+1; R=(x-1)*P; d=poldegree(R); a=64;
C=matrix(d,a,i,j,polcoef(lift(Mod(x,R)^(j-1)),i-1));
b=vector(d+1,h,sum(k=0,d-h+1,polcoef(R,k)*polcoef(R,k+h-1)));
H=matrix(a-d,a-d,i,j,if(abs(i-j)<=d,b[1+abs(i-j)],0));
if(matdet(C*C~)!=matdet(H) || abs(poldisc(P))!=507,error("determinant"));
print([b,matdet(H)])
```

The common determinant is $562575004770312359772614170215100$.
