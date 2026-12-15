# A degree tail test from angular moments and close conjugates

The leading pole of a single Gram generating function gives a degree-uniform determinant bound for a class defined by the positions of the conjugates. The test uses the first $2d$ angular power sums and a product over pairs closer than the typical spacing $1/d$. It gives a quantitative necessary condition on every sequence approaching measure one.

Let $P$ be a monic irreducible reciprocal noncyclotomic integer polynomial of degree $d\ge2$ with no root-of-unity quotient between distinct roots. Write its roots as $\alpha_j=r_j u_j$, with $r_j>0$ and $|u_j|=1$. Define

~~~math
 S_k=\sum_{j=1}^d u_j^k,\qquad A=\sum_{k=1}^{2d}\frac{|S_k|^2}{k},
 \qquad D_{ij}=\frac{|\alpha_i-\alpha_j|}{\sqrt{r_i r_j}},
 \qquad J=\sum_{i\ne j}\log^+\!\frac1{d D_{ij}}.
~~~

Pairs are ordered. Two conjugates can have the same argument and different radii. Their contribution to $J$ uses their actual complex separation. All sums in the test are finite.

**Theorem.** Put $B=(10A+J)/d$. With $H=\log M(P)$, one has

~~~math
       |\mathrm{disc}(P)|^{1/d}\ge d e^{-5/2-B},\qquad
       2U_k H\ge \log k-9/2-B\quad(k\ge2),
       \qquad U_k=1+\sum_{i=1}^{k-1}p_i,                              \tag{1}
~~~

where $p_i$ is the $`i`$th prime. In particular the following two cutoffs hold.

- Every input with $B\le37$ has $R(P)>1001/1000$ in every degree. Here $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ and $\Delta_m$ is the Gram determinant of the coefficient vectors of the first $m$ shifts of $P$.
- If $B\le B_0$ holds for every input in a family above a specified degree $D$, take any integer $k\ge e^{11/2+B_0}$. In every degree above $D$ the ratio is at least $e^{1/U_k}$. The minimum of this number and the ratios through $D$ gives a uniform bound above one on the usual coefficient-bounded list. This uses a single prime list independent of degree.

On the explicit class where the $d$ roots can be assigned one per closed sector of the regular $d$-gon with vertices the roots of $X^d-1$ or $X^d+1$, there is a stronger conclusion. For every $d\ge4$ in that class,

~~~math
                                R(P)>28/27.
~~~

This includes inputs of unbounded degree. No lower bound on individual root spacings is needed. The proof below uses the integral resultant to control the closest pairs.

Any sequence with $H\to0$ must have $B\to\infty$. Quantitatively the dyadic discriminant inequality gives

~~~math
          B\ge\left(\frac{1}{3\log2}-o(1)\right)(\log(1/H))^2.          \tag{2}
~~~

The estimates impose a restriction on the remaining degree tail. A proof that all possible low-measure inputs obey a bounded $B$, or a second estimate covering those with growing $B$, is still needed for an unrestricted finite search.

## Smoothing the angular product at one radius

The geometric mean of the $r_i$ is one. Consequently $\log|\mathrm{disc}(P)|=\sum_{i\ne j}\log D_{ij}$. We also have

~~~math
 D_{ij}^2=|u_i-u_j|^2+\frac{(r_i-r_j)^2}{r_i r_j}.
~~~

Put $q=1-1/d$ and $E_t=\sum_{k\ge1}t^k |S_k|^2/k$ for $0<t<1$. Expanding $\log|1-q u_i\bar u_j|$ in its absolutely convergent Fourier series and removing the diagonal gives

~~~math
     \sum_{i\ne j}\log|1-q u_i\bar u_j|=d\log d-E_q.
~~~

Since $|1-q u_i\bar u_j|^2=d^{-2}+q|u_i-u_j|^2$, the loss on replacing $|1-q u_i\bar u_j|$ by $D_{ij}$ is at most $\tfrac12\log(1+x^2)$, with $x=1/(dD_{ij})$. This is at most $\log^+ x+\tfrac12\min(1,x^2)$. Write $K_q(u)=(1-q^2)/|1-qu|^2$ for the Poisson kernel. The inequality $D_{ij}\ge|u_i-u_j|$ gives

~~~math
 \min(1,x^2)\le \frac{1+q}{1+d^2q|u_i-u_j|^2}
                    =\frac{K_q(u_i\bar u_j)}{d}.
~~~

Indeed $\min(1,y^{-2})\le(1+q)/(1+qy^2)$ for $y\ge0$, with value one at zero on the left. Summing the kernel over all pairs gives $d^2+2\sum_{k\ge1} q^k|S_k|^2$. For $k\ge1$, $kq^{k/2}/d\le(k/d)e^{-k/(2d)}\le2/e<1$. We conclude that

~~~math
          d\log d-\log|\mathrm{disc}(P)|\le J+d/2+2E_{\sqrt q}.          \tag{3}
~~~

## Truncating the Fourier sum at frequency $2d$

For each integer $h\ge2$ the sum of $|S_k|^2$ over $hd<k\le(h+1)d$ is at most

~~~math
       2\left(d^2+2\sum_{k=1}^{2d-1}|S_k|^2\right)\le 2(d^2+4dA).
~~~

Indeed the triangular weights $1-|j|/(2d)$ for $|j|<2d$ are at least $1/2$ on this block after centering at $hd$. Their Fourier polynomial is the nonnegative Fejér kernel $|\sum_{l=0}^{2d-1}u^l|^2/(2d)$. Expanding the shifted weighted sum over pairs and discarding the unit-modulus factor $(u_i\bar u_j)^{hd}$ bounds it by the same weighted sum centered at zero.

The contribution of the block to $E_{\sqrt q}$ is therefore at most $2(d+4A)e^{-h/2}/h$. Also $\sum_{h\ge2} e^{-h/2}/h\le e^{-1}/[2(1-e^{-1/2})]<1/2$. For the last inequality $e>8/3>(3+\sqrt5)/2$ suffices. The terms through $2d$ contribute at most $A$, proving $E_{\sqrt q}\le d+5A$. Substitution in (3) proves the first inequality in (1).

One sufficient geometric hypothesis for $B$ to stay bounded is a bounded mean square error in counting the arguments and a lower bound $D_{ij}\ge c/d$ with fixed $c>0$. In fact, on $0\le t<1$ let $F(t)$ count the arguments in $[0,2\pi t)$, in the convention $\arg u_j\in[0,2\pi)$, and subtract $dt$. Its nonconstant Fourier coefficients have absolute value $|S_k|/(2\pi |k|)$ by integration by parts on the circle. Thus $A\le4\pi^2d\int_0^1|F-\bar F|^2$. Furthermore the bound on $\tfrac12\min(1,x^2)$ above counts all ordered pairs with $D_{ij}<1/d$ at a cost of $1/2$ each. Their number is at most $d+2E_{\sqrt q}\le 3d+10A$, so $J\le (3d+10A)\log^+(1/c)$ under the stated spacing hypothesis.

## Reading the estimate at the pole

For $G_P(z)=\sum_{m\ge0}\Delta_m(P) z^m$, the rational continuation satisfies

~~~math
   \left|\lim_{z\to1}(1-z)^{d+1}G_P(z)\right|=\frac{d!}{|\mathrm{disc}(P)|}.
~~~

The first part of (1) therefore bounds the leading Laurent coefficient by $`d!\,(e^{5/2+B}/d)^d`$. For a root $\alpha$ of $P$, every positive power $\alpha^j$ has degree $d$ by the torsion-quotient hypothesis. The inclusion $\mathbb Z[\alpha^j]\subseteq\mathbb Z[\alpha]$ is between orders of full rank. Writing $P_j$ for the minimal polynomial of $\alpha^j$ gives $|\mathrm{disc}(P_j)|=|\mathrm{disc}(P)|[\mathbb Z[\alpha]:\mathbb Z[\alpha^j]]^2$. Thus one leading coefficient controls all the power discriminants used in the confluent Vandermonde bound. [Laurent coefficient identity](../2026-12-14/what-the-pole-at-one-and-the-ratio-poles-of-a-gram-series-determine.md#two-pole-orders-with-exact-coefficients) · [Powered discriminant inequality and integer certificate](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md#cutting-off-degrees-using-the-generating-functions-at-one)

When $B\le37$, every power has root discriminant at least $de^{-40}>22d/10^{19}$. The strict comparison follows from $22(2719/1000)^{40}<10^{19}$ and $e<2719/1000$. The integer certificate just cited gives $2H>1/1000$, hence $R(P)\ge e^{2H}>1001/1000$.

For general $B$, use multiplicity one at exponent one and at the first $k-1$ primes. The powered determinant bound with the actual discriminants gives

~~~math
        2U_k H\ge \frac2k\sum_{i=1}^{k-1}\log p_i
                   +\log\frac{|\mathrm{disc}(P)|^{1/d}}{dk}.
~~~

Using $p_i\ge i+1$, $\log(k!)\ge k\log k-k$ and the first bound of (1) proves the second. For (2), the dyadic resultant bound gives $\log(d/|\mathrm{disc}(P)|^{1/d})\ge(1/(3\log2)-o(1))(\log(1/H))^2$ as $H\to0$. Combine this with (1). [Dyadic discriminant estimate, equations (1) and (2)](../2026-12-11/dyadic-resultants-and-the-discriminant-of-the-original-unit.md)

As a normalization check, the exact $`d`$th roots of unity have $S_k=0$ unless $d$ divides $k$. They give $A=3d/2$, $J=0$ and absolute discriminant $d^d$. This checks the scale of the estimate on the equally spaced configuration. Those roots are outside the nontorsion list.

## One conjugate per sector gives an unconditional cutoff

Suppose $d\ge4$ and put $\epsilon=1$ or $-1$. Each root is assigned to a different closed angular sector between consecutive roots of $X^d-\epsilon$. Number these assignments cyclically. In grid units the arguments can be written $j+t_j$ up to a common rotation, with $0\le t_j\le1$. Write $f(k)=\log(2\sin(\pi k/d))$. For $2\le k\le d-2$ the normalized distance $D_{i,i+k}$ is at least the angular chord. Concavity of $f$ on $[k-1,k+1]$ bounds its value at $k+t_{i+k}-t_i$ below by linear interpolation between its endpoint values. Since $\sum_i(t_{i+k}-t_i)=0$ we obtain

~~~math
      \sum_i\log D_{i,i+k}\ge\tfrac d2(f(k-1)+f(k+1)).
~~~

Summing over $k$ telescopes. The loss from the regular polygon on all these ordered pairs is at most $d(f(2)-f(1))=d\log(2\cos(\pi/d))$.

For the adjacent pairs put $a_i=|\alpha_i^d-\epsilon|/\max(1,r_i)^d$. We claim that $a_i\le dD_{i,i+1}$ throughout. Let $\omega$ be the vertex shared by the two assigned sectors. Their combined angular length is at most $\pi$, so $|u_i-\omega|\le |u_i-u_{i+1}|$. Factoring the difference of $`d`$th powers gives $a_i\le d|\alpha_i-\omega|/\max(1,r_i)$. If $r_i=1$, this proves the claim. If $r_{i+1}=1$, use

~~~math
 \frac{|\alpha_i-\omega|^2}{\max(1,r_i)^2}
    \le \frac{(r_i-1)^2}{r_i}+|u_i-\omega|^2\le D_{i,i+1}^2.
~~~

If both roots are off the circle, reciprocity provides a distinct root on the same ray as each, namely $1/\bar\alpha$. Such a ray must be a grid vertex because two different assigned sectors contain it. If the two rays differ, $dD_{i,i+1}\ge2d\sin(\pi/d)\ge 2\ge a_i$. If they agree, the two roots form a reciprocal pair at $\omega$. Then $|\alpha_i-\omega|/\max(1,r_i)\le|r_i-r_i^{-1}|=D_{i,i+1}$. This proves the claim, including boundary ties.

The resultant $|\mathrm{Res}(P,X^d-\epsilon)|$ is a positive integer. Thus $\prod_i a_i\ge e^{-dH}$. The adjacent pairs in the two orientations have total log distance at least $-2d(\log d+H)$. The regular polygon has log distance $2d f(1)$ on those pairs and total log distance $d\log d$ on all pairs. Combining the two estimates,

~~~math
 \log\frac d{|\mathrm{disc}(P)|^{1/d}}
 \le \log(2\cos(\pi/d))+2\log(2d\sin(\pi/d))+2H
 <\log(8\pi^2)+2H .
~~~

The dyadic discriminant inequality at $k=7$ gives a lower bound of $16\log2-\log7-254H$ for the same left side. Consequently $256H>\log(2^{16}/(56\pi^2))$. This yields $R(P)\ge e^{2H}>28/27$, using $2^{16}\cdot49\cdot27^{128}>56\cdot22^2\cdot28^{128}$ and $\pi<22/7$. The argument also works for reciprocal irreducible units with torsion quotients. For this entire sector class the degree series counting ratios at or below $28/27$ has zero coefficients starting at degree four.

Here is an infinite family on the admissible list. For any odd prime $p\ge5$ take $d=p-1$ and

~~~math
                    P_d=X^d+1-\sum_{j=1}^{d-1}X^j .
~~~

One has $P_d(1)=3-d<0$, and $P_d(\omega)=3$ at every other $`d`$th root of unity. On the upper circle $e^{-id\theta/2}P_d(e^{i\theta})$ is real and alternates sign at the grid angles $2\pi j/d$, $1\le j\le d/2$. There is one root in each intervening open sector and one in its reflected sector. The two remaining roots are a positive real root above one and its inverse. They take the two sectors adjoining one. Each irreducible monic factor is an algebraic unit polynomial. A factor containing the exterior root must also contain the unique interior root by the product of the moduli, so any additional factor is cyclotomic by Kronecker's theorem. Modulo two, $P_d=\Phi_p$. A cyclotomic divisor $\Phi_m$ would then have $m$ with its power of two removed equal to $p$, since all roots of $\Phi_m$ in characteristic two have that odd order. Its degree would be at least $p-1=d$, which is impossible because $P_d$ has an exterior root. Thus $P_d$ is irreducible. Its exterior root is unique in modulus, excluding torsion quotients by Galois transitivity. Taking primes $p\ge11$ gives unbounded degrees in the normalized list.

## An integer matrix test for the sector hypothesis

Let $C$ be the cyclic shift on $d$ coordinates for even $d\ge4$. Reciprocity makes $P(C)$ a symmetric integer matrix. Let $V$ be the orthogonal complement of the constant vector and the vector $(1,-1,1,-1,\ldots)$. **Positive definiteness of $P(C)$ on $V$ implies $R(P)>28/27$.** This is an exact test on the coefficients. For example, the $d-2$ differences of basis vectors $e_j-e_{j+2}$ for $0\le j\le d-3$ are a rational basis of $V$. One may check the leading principal minors of the restricted quadratic form in this basis.

Indeed the Fourier eigenvalues on $V$ are $P(\omega)$ at the nonreal $`d`$th roots of unity. Under the stated hypothesis all are positive. At $1$ and $-1$ the values are nonzero by irreducibility and nontorsion. On the angular grid the real function $e^{-id\theta/2}P(e^{i\theta})$ therefore alternates sign across each sector except those adjoining a vertex where $P(1)$ or $P(-1)$ is negative. These exceptional vertices are nonadjacent. For each negative value at $1$ or $-1$, the positive leading term at the corresponding end of the real line gives an exterior real root, and reciprocity gives its interior partner. Assign that pair to the two sectors adjoining the vertex. Each remaining sector has a unit-circle root by the sign change. These assignments account for the whole degree and establish the hypothesis.

The degree-ten polynomial $L=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$ passes this test. At $1$ and $-1$ its values are $-1$ and $1$. At the primitive fifth roots its values solve $y^2-3y+1=0$. At the primitive tenth roots they solve $y^2-7y+1=0$. Both quadratics have positive roots. The relations can be checked by reducing $L^2-3L+1$ modulo $\Phi_5$ and $L^2-7L+1$ modulo $\Phi_{10}$. In the integer basis above the eight leading principal minors are $4,12,20,33,54,84,50,25$, giving an independent coefficient-only verification. Thus the sector result covers the known small-measure example as well as the family in unbounded degrees.

The integer test also applies at a bounded set of powers. Fix $K\ge1$ and take the minimal polynomial $P_j$ of $\alpha^j$ for $1\le j\le K$. These are computed over the integers as $\mathrm{Res}_T(P(T),X-T^j)$ on the list without torsion quotients. Each has the same degree, is reciprocal, and satisfies $\log M(P_j)=jH$. If even one $P_j(C)$ is positive definite on $V$, the sector proof gives

~~~math
             R(P)\ge e^{2H}>(28/27)^{1/K}.
~~~

In particular a sequence with $H\to0$ must have a negative eigenvalue on $V$ for every $1\le j\le K$, simultaneously, for each fixed $K$ once $H$ is sufficiently small. A zero eigenvalue there is impossible because $P_j$ has no root of unity. This gives a finite search if a fixed $K$ covers all the remaining candidates for a specified small margin beyond a proved degree threshold.

There is a structural obstruction to imposing that coverage on the entire admissible list. If an exterior conjugate $z$ is nonreal, $z/\bar z$ is a nontorsion quotient, so no power of $z$ has argument on a root-of-unity ray. But $z^j$ and $1/\bar z^j$ have the same argument and would require adjacent cells at a grid vertex. Hence every power fails the sector condition, and the restricted matrix has a negative eigenvalue at every power.

This obstruction occurs in unbounded degrees. For even $m\ge4$ put $Q(Y)=Y^m-10Y^{m-1}-2$ and $P(X)=X^mQ(X+X^{-1})$. Eisenstein at two gives irreducibility of $Q$. On $|Y|=1$ the term $-10Y^{m-1}$ dominates the sum of the other two, so $m-1$ roots are in the disk. The derivative and the signs at $-1,0,10$ show that exactly two roots are real, one in $(-1,0)$ and the other above $10$. At the first real embedding the element $Y^2-4$ is negative. Thus it is a nonsquare in the trace field, and $P$ is irreducible of degree $2m$. For each of the trace roots in the disk the outer solution of $X+X^{-1}=Y$ has modulus $r$ with $r-r^{-1}<1$. The large real trace gives a single root above $9$, unique of its modulus. This excludes torsion quotients by transitivity. The nonreal trace roots supply nonreal exterior conjugates. The coefficient bound follows from $2^m+10\cdot2^{m-1}+2<2^{2m+1}$. The exterior root already gives this family's gap. On the unrestricted list it is the possible combination of small measure with failure at every bounded power that still needs to be controlled.
