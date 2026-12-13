# When neutral Salem conjugates determine a cyclotomic moment of the binary word

Let $P$ be the degree-$d$ minimal polynomial of a Salem number $\beta$, and let $S_n(P)$ be the distinct ordinary binary words of width $n$ evaluated at $\beta$. An integral binary-word collision is a polynomial $F$ with coefficients in $\{-1,0,1\}$, of degree less than $n$, divisible by $P$. Distinct embeddings preserve exactly the same collision partition. Their angular positions can still give inequalities on real polynomials vanishing at these positions. Integrality then makes some inequalities exact conditions on binary words.

## A finite test from several clusters

Fix $q\ge1$, and let $Z$ consist of the conjugates on the unit circle. For each primitive $q$-th root $\zeta$ and each $j\ge0$ set

$$
 L_j(\zeta)=\min_{U\subseteq Z}
       \binom n{j+|U|+1}\prod_{u\in U}|\zeta-u| .
$$

If $\prod_{\zeta}L_j(\zeta)<1$ for $0\le j<e$, then every width-$n$ signed collision is divisible by $\Phi_q^e$. To compute the minimum for a given size, use the nearest roots. The choices at different centers may overlap.

Indeed assume inductively $\Phi_q^j\mid F$. For distinct $u_1,\ldots,u_m\in U$, the confluent divided difference on these points and $j+1$ copies of $\zeta$ is the sole surviving Taylor term,
$$
 \frac{F^{(j)}(\zeta)}{j!}
  =\prod_{i=1}^m(\zeta-u_i)\,
       F[u_1,\ldots,u_m,\underbrace{\zeta,\ldots,\zeta}_{j+1}].
$$
This follows by writing $F(X)=(X-\zeta)^j\prod_i(X-u_i)G(X)$ and using Hermite interpolation; the divided difference is $G(\zeta)$. For the monomial $X^h$ the divided difference of order $m+j$ is a complete homogeneous polynomial of degree $h-m-j$ in its nodes, or zero for $h<m+j$. Its modulus is at most $\binom h{m+j}$ on the closed unit disk. Summing over the coefficients yields $\binom n{m+j+1}$. The Taylor value is an algebraic integer in the cyclotomic field. The hypothesis makes its integer norm zero, completing the induction.

If several orders pass with multiplicities $e_q$, the entire binary word is distinguished on the first $\min(n,d+\sum_qe_q\varphi(q))$ positions. A signed difference supported there would otherwise have degree smaller than the degree of its required divisor. This test requires quantitative clustering. For a minimal polynomial already signed, $P$ itself prevents every proposed extra cyclotomic factor as soon as $n>d$.

## An exact example using the whole neutral list

Here is an angular certificate that uses all the neutral conjugates without the triangle inequalities in the cluster test. Suppose the initial coefficients of $P$ are $(1,-2,1)$, $|P(-1)|=1$, and $2<s=\beta+\beta^{-1}<(3+\sqrt{129})/6$. Any **real** polynomial $F$ of width $d+2$, with coefficient magnitudes at most one, vanishing on all neutral conjugates satisfies

$$
 |F(-1)|\le \frac{2(1+|s^2-s-3|)}{(s+2)(3-s)}<1.                 \tag{1}
$$

To see this, divide by the real neutral-root polynomial $R=P/(X^2-sX+1)$. Antisymmetrize $F$ with respect to reversal across degree $d+1$. Since $d+1$ is odd, this preserves $F(-1)$ and the coefficient bound. The new polynomial is still divisible by the reciprocal $R$, and its cubic cofactor has coefficients $(a,b,-b,-a)$. The first three coefficients of $R$ are $1,s-2,s(s-2)$. Thus the coefficients of the product at zero and two are $a$ and $s(s-2)a+(s-3)b$. Bound both by one and use $|R(-1)|=1/(2+s)$ to obtain (1). For $s^2-s-3\le0$ strictness reduces to $(s-2)(s+1)>0$. For the other sign it reduces to $3s^2-3s-10<0$.

Take the reciprocal $P$ whose ascending coefficients are
$$
 (1,-2,1,0,-1,1,-1,1,-1,1,-1,0,1,-2,1).
$$
Its trace polynomial is $Q(U)=U^7-2U^6-6U^5+12U^4+8U^3-17U^2+3$. This is irreducible modulo five. It has sign changes in the six intervals with endpoint pairs $(-2,-1.9),(-1.4,-1.3),(-0.5,-0.4),(0.5,0.6),(1.2,1.3),(1.8,1.9)$ and in $(2.179,2.180)$. These locate all its roots. The quadratic preimage of the last root cannot already lie in its totally real trace field, since the discriminant is negative at the other real embeddings. Thus $P$ is an irreducible Salem polynomial, $\beta\approx1.52203036$, and (1) is smaller than $0.835$ at its trace.

At width 16 every signed collision therefore vanishes at $-1$. The only nonzero ones are $\pm(1+X)P$, which have ten nonzero coefficients. Indeed any integral width-16 multiple is $(a+bX)P$, and evaluation at $-1$ gives $a=b$; the endpoint coefficient gives $|a|\le1$. Each positive orientation gives $2^{16-10}=64$ pairs, and there are no fibers of size three. The exact counts are $|S_{15}(P)|=32768$ and $|S_{16}(P)|=65472$, with 65,408 singletons and 64 doubletons at width 16. For integral multiples alone the two edge inequalities $|a-2b|,|b-2a|\le1$, together with $|a|,|b|\le1$, already force $a=b$. The stronger conclusion in (1) uses real coefficients and only the neutral vanishing conditions. It does not require vanishing at either real conjugate.

## How long extra cyclotomic observations can persist

Suppose now $1<\beta\le 2^{1/3}$, $H=\ln\beta$. Let $C$ be any squarefree product of cyclotomic polynomials, $t=\deg C$. At width $n$ let $S_n(P,C)$ consist of the joint evaluations of one binary polynomial modulo $P$ and $C$. With absolute implied constants and every $n\ge1$,
$$
 \ln |S_n(P,C)|=nH+(d-2+t)\ln n+O((d+t)\ln(2(d+t))).               \tag{2}
$$
Consequently the mean number of distinct $C$-values over the *distinct native endpoints*, each endpoint weighted equally, is at least $n^t\exp[-O((d+t)\ln(2(d+t)))]$. The order, number, and mutual clustering of the prescribed torsion angles can vary.

For the lower bound apply the three-residue real balancing argument to all neutral roots of $PC$. The expanding update still has the single multiplier $\beta$. All other coordinates being steered are rotations by distinct frequencies. Take one real coordinate for $1$ or $-1$ when either is present, and one complex coordinate per nonreal conjugate pair. For a real unit direction $w$ the exponential expansion of its projection onto the power vector has squared coefficient sum between $1/2$ and one and absolute coefficient sum at most $\sqrt{d+t}$. The diagonal terms at the two real roots occur only once. Thus the same geometric-sum bound and block steering work, with the same absolute constants after enlarging them. Each real coordinate contributes a target interval of length comparable to $n/(d+t)$, and each complex coordinate a disk of that radius. Write $D=d+t$, $\delta_j$ for the smaller of one and the distance to the nearest other neutral root, and $G=\lceil\ln(4)/H\rceil$. The final errors are at most $O(D^3(G+1/\delta_j))$ in each coordinate and an absolute constant in the expanding place. The product-volume comparison yields the lower bound in (2) once the sum of the logarithms of these error bounds, with complex coordinates counted twice, is $O(D\ln(2D))$. [Real balancing and neutral-coordinate estimates, (2)–(7)](../../solved-conjectures/research/lehmer-mahler-measure/a-degree-uniform-count-for-binary-sums-at-every-width-of-a-small-salem-number.md)

Indeed $PC$ is monic and squarefree, with logarithmic Mahler measure $H$. The nearest-neighbor edges on the circle split into at most three matchings, and each edge is counted at most twice. Subtract the two corresponding columns of the full Vandermonde for each edge of a matching. Each difference column has norm at most $D^{3/2}$ times its edge length. The other columns have norms at most $\sqrt D\max(1,|z|)^{D-1}$. The nonzero integer discriminant gives $\sum_j\ln(1/\delta_j)\ll D\ln(2D)+DH$. Dobrowolski's bound gives $\ln(1+G)\ll\ln(2d)$. For the upper bound use $|S_n(P)|\ll \beta^n n^{d-2}/H^2$. For $C$ alone, choose a complex coordinate for each nonreal pair and real coordinates for its real roots. All endpoint coordinates have modulus at most $n$. A nonzero difference has at least one coordinate of modulus at least one, since on some irreducible factor its nonzero evaluation is an algebraic integer with nonzero integer norm. Cube packing gives $|S_n(C)|\le (1+4n)^t$. Multiplication of the two bounds finishes (2). [Native upper bound and separation product](../../solved-conjectures/research/lehmer-mahler-measure/a-degree-uniform-count-for-binary-sums-at-every-width-of-a-small-salem-number.md)

Let $T$ be the degree of the squarefree cyclotomic part of the gcd of all nonzero signed collisions of width $n$. For some absolute $A$ and $n\ge(2d)^A$,
$$
                         T\ll \frac{d\ln(2d)}{\ln n}.                  \tag{3}
$$
In particular $T=0$ once $n>\exp(C_0d\ln(2d))$ for a sufficiently large absolute $C_0$. The native upper bound and $H\le(\ln2)/3$ guarantee a signed collision already at width $O(d\ln(2d))$ by pigeonhole. Hence $T\ll d\ln(2d)$. Take its entire squarefree cyclotomic part as $C$ in (2). When $C$ divides every collision, $|S_n(P,C)|=|S_n(P)|$, so $T\ln n\ll(d+T)\ln(2(d+T))\ll(d+T)\ln(2d)$. Absorb the term involving $T$ on choosing $A$ sufficiently large. This bound concerns finite widths uniformly as the degree varies. At a fixed Salem source below $\sqrt2$, the archive already proves the stronger eventual equality between the integer spans of the signed returns and of all integral relations. Its onset depends on the source. [Fixed-source saturation](when-cyclic-rotations-of-binary-relations-recover-the-entire-salem-period-quotient.md)

These estimates identify a finite-width contribution from angular clustering and put a uniform limit on the cyclotomic information it can supply. A degree-independent positive lower bound for $H$ remains open.
