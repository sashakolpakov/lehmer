# The index of two-block power sums from the resultant of the blocks

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with monic minimal polynomial $P$, log Mahler measure $H$ and absolute polynomial discriminant $\Delta$. Suppose a binary collision, or more generally an integral relation, gives
```math
                    \alpha^m V(\alpha)=U(\alpha).
```
Take $U,V\in\mathbb Z[T]$ coprime over $\mathbb Q$, with $b=\max(\deg U,\deg V)\ge1$, $V(\alpha)\ne0$ and $m>b$. Assume a block of degree $b$ is monic up to sign. A pair of signed blocks with unit end coefficients has this property after removal of common factors. Set $R=|\mathrm{Res}(U,V)|$ and $N_V=|\mathrm{Res}(P,V)|$.

An integer observable of the two blocks gives an all-width bound on the marked factor, including when both blocks are dense and their degrees grow linearly with $d$. For example suppose $b\to\infty$, $6b\le d$, $m\le C d$ for fixed $C$, and
```math
                       \ln R\ \ge\ (1/2-o(1))b\ln b.                 \tag{1}
```
Then $H\ge d\ln b/(50m)$ for all sufficiently large inputs. Consequently the fraction of original positions that can be kept with all subset sums distinct tends to one, simultaneously at every width. This holds for **each** such irreducible factor of the collision polynomial. It involves one integer resultant, allows arbitrary other factors, and uses no assumption on a gcd at an auxiliary prime. [From growing measure to all-width binary selection](how-many-original-positions-survive-at-large-mahler-measure.md)

## An explicit determinant in the original powers

Choose $j\ge1$ with $w=d-jb\ge b$. If $U$ is monic up to sign of degree $b$, take the powers in rows $0,\ldots,j-1$ at positions $sm+i$ for $0\le i<b$, and one last row $jm+i$ for $0\le i<w$. If only $V$ is monic of degree $b$, put the longer row first. These $d$ positions are distinct since the relation implies $d\le m+b$ and hence $w\le m$. Their integer span has the following **exact index** in the power order $\mathbb Z[\alpha]$:
```math
                          J=\frac{R^{j(j+1)/2}}{N_V^j}.              \tag{2}
```
Moreover $N_V$ divides $R$. Thus even the weaker estimate $J\ge R^{j(j-1)/2}$ can be read from the two blocks alone.

To prove (2), multiply every selected power by $V(\alpha)^j$. The resulting columns are the evaluations of polynomials $T^i U^s V^{j-s}$ of degree below $d$. Their coefficient vectors are their coordinates in the power basis. In the case of a monic $U$ of degree $b$, reduce these columns modulo $U$. The first row gives the image of multiplication by $V^j$ on $\mathbb Z[T]/U$ in its full power basis. This image has index $R^j$ and these $b$ images are independent, since $R\ne0$. The remaining rows are divisible by $U$. After division they form the array for $j-1$, with the same final row of width $w$. Division by a monic polynomial identifies the kernel of reduction in the ambient coefficient lattice with all polynomials of degree below $d-b$. At $j=0$ the longer row is a full unit basis. Induction gives index $R^{1+\cdots+j}$ before dividing the evaluated columns by $V(\alpha)^j$. Monic $V$ gives the same proof in the opposite row order. Multiplication by $V(\alpha)^j$ on the entire power order has determinant of absolute value $N_V^j$, proving (2). Changing a leading sign has no effect on the index.

For the divisibility, the ring $\mathbb Z[T]/(U,V)$ has exactly $R$ elements, by multiplication on the quotient by the monic block. It maps onto $\mathbb Z[T]/(P,V)$, since the relation and Gauss's lemma give $U\in(P,V)$. The latter quotient has $N_V$ elements. This argument also works for a constant block. The triangular exponent in (2) is consistent with the associated graded ring of a two-generator complete intersection. Here monic division identifies the actual finite list of power columns attaining that exponent. [Regular sequences and their associated graded rings](https://stacks.math.columbia.edu/tag/061M)

Let $L=jm+w-1$, an upper bound for every selected exponent. Multiplying the integer coordinate matrix by the Vandermonde matrix of the conjugates of $\alpha$ gives their evaluations at the selected powers. The Vandermonde determinant has modulus $\sqrt\Delta$. At a conjugate $z$, the new row has Euclidean length at most $\sqrt d\max(1,|z|)^L$. Hadamard gives
```math
 L H\ \ge
 \ \frac{j(j+1)}2\ln R-j\ln N_V
            -\frac d2\ln\!\left(\frac{d}{\Delta^{1/d}}\right).        \tag{3}
```
All terms can be evaluated using ordinary univariate integer polynomials.

For (1) set $r=d/b\ge6$, $j=\lfloor r\rfloor-1$, so $b\le w<2b$. After dividing (3) by $dj$ and using $\Delta\ge1$, the lower bound is at least
```math
             \frac{j-1}{2r}\frac{\ln R}{b}
                    -\frac{\ln b+\ln r}{2j}.
```
Here $(j-1)/r\ge1/2$, $j\ge5$, and $(\ln r)/j$ is bounded uniformly. The lower bound is at least $(1/40-o(1))\ln b$. Since $L\le(j+1)m$ and $j/(j+1)\ge5/6$, this proves the stated constant. If $b=o(d)$, $j/r\to1$ and $(\ln d)/j=o(\ln b)$ when $b\to\infty$. Under (1) the sharper conclusion is $\liminf (m/d)H/\ln b\ge1/4$.

## A test using many small gcds of the same collision polynomial

Now allow $E(T)=T^m V-U$ to have a nonzero value at the marked unit. Choose any distinct primes $\ell$, and put $g_\ell=\deg\gcd(\bar P,\bar E)$ at each. If $E(\alpha)\ne0$, one has
```math
   (m+b)H\ \ge\ \sum_\ell g_\ell\ln\ell
                     -d\ln(\|U\|_1+\|V\|_1).                        \tag{4}
```
Indeed the integer determinant of multiplication by $E(\alpha)$ in the power basis has nullity $g_\ell$ on reduction modulo $\ell$, so its absolute value is divisible by $\prod_\ell\ell^{g_\ell}$. At each conjugate its value is bounded by $`(\|U\|_1+\|V\|_1)\max(1,|z|)^{m+b}`$. If $E(\alpha)=0$, (3) applies instead. Thus one can take the smaller of the two resulting lower bounds **without first deciding whether the collision lifts**. The tested degree fractions can all be small if their logarithmically weighted sum supplies the margin in (4). For signed blocks the coefficient cost is at most $d\ln(2b+2)$.

## A reciprocal signed family in the linear-width range

For a prime $s\equiv1\bmod4$, $s\ge5$, write $\chi$ for the quadratic character modulo $s$, and let
```math
 C(T)=\sum_{i=1}^{s-1}\chi(i)T^i-T-T^{s-1},\qquad
 U=T^s-1+C,\qquad V=1-T^s+C .
```
Both blocks are signed, $b=s$, and $V=T^s U(1/T)$ because $\chi(-1)=1$. Their difference is $2(T^s-1)$. At $T=1$ one has $U(1)=-2$. At every other $`s`$th root $\zeta^k$ the quadratic character sum has modulus $\sqrt s$. Indeed its Galois translates differ by a sign, its value at one is zero, and discrete Parseval makes the sum of its squared moduli $s(s-1)$. Therefore $|U(\zeta^k)|\ge\sqrt s-2>0$. By multiplicativity of the resultant and monicity of $U$,
```math
            R=2^s\prod_{\zeta^s=1}|U(\zeta)|
                   \ge 2^{s+1}(\sqrt s-2)^{s-1}.                    \tag{5}
```
In particular the two blocks are coprime and satisfy (1).

Choose $m$ to be the least power of three at least $9s$. The signed polynomial $T^mV-U$ is reciprocal up to sign. Modulo two its factorization starts from $(T^m+1)\bar U$, since $\bar U=\bar V$. The cyclotomic polynomial $\Phi_m$ is irreducible over $\mathbb F_2$ of degree $2m/3$. Indeed $2$ has order $2\cdot3^{a-1}$ modulo $3^a$, by $v_3(4^{3^i}-1)=i+1$ and reduction modulo three. This factor occurs exactly once since $m$ is odd and $\deg U=s<2m/3$. Exactly one integral irreducible factor $P$ reduces to a multiple of $\Phi_m$. It is reciprocal, because its reciprocal must contain the same self-reciprocal residue factor. It has $d\ge2m/3\ge6s$ and $m<27s$. The determinant proof uses only integrality and the marked relation, so (3) itself guarantees that this factor is nontorsion for large $s$. In consequence $6\le d/b<28$ and $H\to\infty$. This example has growing blocks with a fixed positive width relative to the marked degree.

At $s=13$ the selected factor has $d=254$ and $m=243$. With $j=18$ and $w=20$, (3) certifies $M(P)>9/4$, giving at least one position in five at every width. These integer operations reproduce the strict inequality without approximating a root or a logarithm.

~~~gp
s=13; m=243;
c=sum(i=1,s-1,kronecker(i,s)*x^i)-x-x^(s-1);
u=x^s-1+c; v=1-x^s+c; fs=factor(x^m*v-u);
g=polcyclo(m)*Mod(1,2);
marks=select(i->poldegree(gcd(fs[i,1]*Mod(1,2),g))>0,vector(matsize(fs)[1],i,i));
if(#marks!=1,error("marked factor"));
P=fs[marks[1],1]; d=poldegree(P); j=18; w=d-j*s; L=j*m+w-1;
R=abs(polresultant(u,v)); nv=abs(polresultant(P,v));
if([d,w,L,R,nv]!=[254,20,4393,3215343616,803835904],error("data"));
J=R^binomial(j+1,2)/nv^j;
if(J^2*abs(poldisc(P))*4^(2*L)<=d^d*9^(2*L),error("measure"));
~~~

The example also has a large binary gcd with $T^m-1$. The bound tending to full retention comes from (3) and (5).

## When the block resultant gives little information

A second bound uses the discriminant of the marked factor directly. Here the leading-coefficient hypothesis on the blocks can be dropped. Scale the coprime pair to a primitive integral representative, and let $S$ be the logarithmic Mahler measure on the two-dimensional unit torus of $G(T,Y)=YV(T)-U(T)$. For $j,w$ as above with $w>b$, take the whole rectangle of $K=w(j+1)$ columns. Its integral kernel has as a basis the $(w-b)j$ translates of $G$ fitting in the rectangle. Indeed substitution $Y=U/V$ and multiplication by $V^j$ leaves a polynomial of degree less than $d$, so a vanishing at $\alpha$ is a formal identity. Gauss's lemma gives integral divisibility and degrees add in each variable.

In lexicographic order every Gram–Schmidt residual of this basis has the form $G A$, where $A$ has lexicographic leading coefficient one. Iterated Jensen gives nonnegative logarithmic Mahler measure for $A$, even with real coefficients. Parseval and Jensen then give Euclidean length at least $e^S$ for each residual. Thus the covolume of the integral kernel is at least $\exp((w-b)jS)$. This rectangle and the Gram–Schmidt estimate also occur in the earlier moving-section bound. [Exact kernel and Jensen estimate](../2026-12-09/which-short-arrays-of-power-relations-can-survive-at-a-slow-endpoint.md)

For a full-row-rank integral coordinate matrix $B$ the square root of $\det(BB^{\mathsf T})$ equals the covolume of its integral kernel times the index of its integer image. Indeed the row wedge and the orthogonal dual of a primitive kernel wedge are proportional. The latter is primitive and the gcd of the maximal minors of $B$ is its image index by Smith normal form. Here the row rank equals $K-(w-b)j=d$. The Vandermonde row bound for the entire rectangle, now using the complex Gram matrix, gives
```math
          L H\ \ge\ (w-b)j S
                 -\frac d2\ln\!\left(\frac{K}{\Delta^{1/d}}\right).   \tag{6}
```
When the monic hypothesis of (2) holds its $\ln J$ can also be added on the right side. In fact the full rectangle generates the same integer lattice as the selected columns. In the reduction modulo the monic block, reduce each extra coefficient polynomial by monic division. The removed multiple $U D$ in the first row can be moved to the next row as $V D$ of degree below $w$. Repeat on successive rows, or reverse the row ordering when $V$ is monic.

Write $D_+=\max(0,\ln(d/\Delta^{1/d}))$. Along any sequence with $d\to\infty$, $b=o(d)$ and $m=O(d)$, put $A=\limsup b D_+/d$. If $A<(\ln\theta)/2$, where $\theta=1.324717\ldots$ is the real root of $X^3-X-1$, then
```math
              \liminf (m/d)H\ \ge
                          \ \ln\theta-\sqrt{2A\ln\theta}>0.             \tag{7}
```
Indeed $S\ge\ln\theta$ for a rational graph distinct from a signed monomial graph. A signed monomial is impossible at the marked unit in a genuine relation with $m>b$. The rational-graph bound follows from Smyth's nonreciprocal estimate and reciprocal reversal of the two blocks. [Mahler bound for rational graphs](../2026-12-13/binary-subset-sums-on-every-rational-graph-over-the-integers.md#an-explicit-bound-of-one-third-of-a-bit-per-site)

For $0<x<1$ fixed take $j=\lfloor xd/b\rfloor$ and $w=d-jb$. Then $w/d\to1-x$, $j\to\infty$, $L/(jm)\to1$ since $m\ge d-b$, and $\ln(K/\Delta^{1/d})\le D_++\ln(j+1)$. Equation (6) gives $\liminf(m/d)H\ge(1-x)\ln\theta-A/(2x)$. Optimize over $x$, taking $x$ arbitrarily small after the limit when $A=0$. If $D_+$ stays bounded, every sublinear block width qualifies. Without discriminant information, $D_+\le\ln d$ recovers the $b=o(d/\ln d)$ range of the earlier monic-section estimate. For example $A=0$ and $m\le2d$ eventually imply $H>(\ln3)/8$ for large $d$ and at least one original position in twenty at every width. [Earlier factorwise estimate](../2026-12-09/how-an-irreducible-moving-section-distributes-mahler-measure-among-its-factors.md) · [Selection constant](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

The all-width conclusions at a prime refer to a marked occurrence, where every signed equality on the original prefix holds at the marked factor. The determinant test does not require locating an auxiliary prime, and can certify a factor even when tested sparse gcds are small. The universal problem remains to produce a sufficient collision or another positive bound for each input.
