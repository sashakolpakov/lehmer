# Counting primitive signed returns at nonreciprocal factors of polynomials of bounded coefficient norm

Fix $H>0$. Let a nonzero integer polynomial $f$ satisfy $\sum_i |f_i|^2\le H^2$. Let $P$ be a primitive irreducible factor with nonzero constant term such that $P$ is not associated to $`P^*(X)=X^{\deg P}P(X^{-1})`$, and let $\alpha$ be a root of $P$. A primitive signed return on $j$ sites is a sum of $j$ different powers of $\alpha$ with coefficients $\pm1$ which vanishes with no proper nonempty vanishing subsum. Normalize by moving its least exponent to zero, and count the two overall signs separately. An absolute function $C(H)$ bounds the number of normalized returns by

```math
                           C(H)^j.                                      \tag{1}
```

In particular (1) holds uniformly for every nonreciprocal factor of every signed pentanomial. The constant for all signed polynomials on $k$ sites depends only on $k$. The other irreducible factors of the host, their multiplicities, its degree and the conjugate moduli are unrestricted. The proof uses two sparse polynomials having the same absolute value on the unit circle. Reversing any chosen factors produces such polynomials, called variations in the factorization literature. [Filaseta, Murphy and Vincent, pp. 247–248](https://doi.org/10.4064/bc118-15)

## Two sparse polynomials isolating the chosen factor

Write $f=P^m Q$, where $P\nmid Q$. Constants and an initial monomial may be included in $Q$. Set

```math
                 U=P(P^*)^{m-1}Q,\qquad V=(P^*)^m Q .
```

Then $V(\alpha)\ne0$ by irreducibility and nonreciprocity. On $|X|=1$ one has $`|P^*(X)|=|P(X)|`$, so $|U(X)|=|V(X)|=|f(X)|$. Parseval gives $\sum_i|U_i|^2=\sum_i|V_i|^2\le H^2$. Since the coefficients are integers, each polynomial has at most $H^2$ terms and coefficient magnitudes at most $H$.

For any integer polynomial $W$ divisible by $P$ over the rationals, Gauss's lemma gives $W/P\in\mathbb Z[X]$. Therefore for any integer $r\ge1$ the quotient $Z=V^r W/U$ has integer coefficients. The essential point is a bound

```math
                    \|Z\|_1\le C_0(H)\|W\|_1                         \tag{2}
```

for a suitable $r$ depending only on $H$, where $`\|\cdot\|_1`$ sums absolute coefficient values.

## Preserving the identity of absolute values on a bounded-dimensional torus

Give the individual monomials of $U$ and $V$ separate labels with standard basis vectors $e_1,\ldots,e_M$, where $M\le2H^2$. Let $n_i$ be the original exponent of label $i$. Expand $|U|^2-|V|^2$ as a sum over ordered pairs of labels in the same polynomial, with the minus sign on pairs from $V$. The frequency of the pair $(i,j)$ is $n_i-n_j$; the signed coefficient sum of each class of equal frequencies is zero.

In $\mathbb Z^M$ impose the relations $e_i-e_j=e_k-e_l$ for all pairs whose frequencies agree. Quotient by the saturation of the subgroup these relations generate, giving a free abelian group $L$. The exponents define a homomorphism $L\to\mathbb Z$, since a homomorphism to $\mathbb Z$ killing a subgroup also kills its saturation. In $\mathbb Z[L]$ replace every label by the monomial given by its class. Denote the resulting polynomials by $U_0,V_0$. On the unit torus of $L$ one has

```math
                              |U_0|^2=|V_0|^2 .
```

Indeed each frequency class in the original identity still cancels there. The original $U,V$ are recovered by a one-dimensional monomial specialization. For fixed $H$ there are finitely many choices of labels, integer coefficients and partitions of the ordered pairs. For each corresponding $L$ fix a basis. This gives a finite list of pairs $U_0,V_0$ regardless of the original exponents.

Let $s>H^2$ be an integer, so $2s>\dim L$, and take $r=s+2$. Define $G=V_0^r/U_0$ off the zero set of $U_0$, and put $G=0$ on that set. This function is $C^s$. In fact the quotient and product rules bound each derivative of order $k\le s$ near the zero set by a constant times $|U_0|^{r-1-k}$, using $|V_0|=|U_0|$ and bounded derivatives of $U_0,V_0$. The derivatives extend by zero. Inductively they are the derivatives of the extended function: at a zero, $|U_0|$ is at most a constant times the distance to that point, and the order-$`(k-1)`$ bound vanishes faster than the distance for $k\le s$. The finite list makes all constants uniform in the original exponents.

Cauchy–Schwarz and the Sobolev norm of order $s$ now bound $\sum_{v\in L}|\widehat G(v)|$ uniformly, since $\sum_{v\in L}(1+|v|^2)^{-s}$ converges. Specialization to the unit circle groups frequencies and can only decrease this absolute sum. The resulting function agrees with $V^r/U$ wherever $U\ne0$. Multiplication by $W$ therefore agrees everywhere by continuity with the polynomial $Z$. The convolution inequality proves (2).

## Connected coefficient supports

In the coefficient identity $UZ=V^rW$, attach the translate $i+\mathrm{supp}(U)$ to each position $i$ of $Z$ and $i+\mathrm{supp}(V^r)$ to each position of $W$, using separate vertex types. Join any two vertices whose translates intersect. The ambient degree is bounded in terms of $H$ alone, since $U,V^r$ each have a bounded number of monomials. Each connected component satisfies a separate identity $UZ'=V^rW'$ because different components contribute to disjoint output positions. A component cannot contain only $Z$-vertices since then $UZ'=0$. Evaluating at $\alpha$ and using $V(\alpha)\ne0$ gives $W'(\alpha)=0$ in every component. Thus the graph is connected for each primitive $W$.

By (2) and integrality it contains at most $(1+C_0(H))j$ vertices. Its normalized $W$-vertex at zero is prescribed. In a graph of bounded degree the number of connected sets of at most $m$ vertices containing a prescribed vertex is at most exponential in $m$, by traversing a spanning tree in at most $2m$ steps. A vertex set gives all the $W$-positions, leaving at most $2^j$ sign choices. This proves (1).

When $P$ is reciprocal the reversal cannot produce $V(\alpha)\ne0$. At a fixed small Salem number even the coefficient-norm estimate (2) on primitive signed returns can fail for every fixed rational Laurent numerator that is nonzero at the root. [The signed-input obstruction, (4)](counting-primitive-returns-at-all-roots-of-signed-trinomials-and-quadrinomials.md#primitive-signed-returns-with-large-quotient-norm-at-one-fixed-salem-number)
