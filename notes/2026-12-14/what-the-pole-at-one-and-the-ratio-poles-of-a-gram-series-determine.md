# What the pole at one and the ratio poles of a Gram series determine

Let $P$ be a monic squarefree reciprocal integer polynomial of degree $d\ge2$ with nonzero constant term. Write $\Delta_k$ for the Gram determinant of the coefficient columns of $P,TP,\ldots,T^{k-1}P$, with $\Delta_0=1$. Its rational generating function in the number of shifts is

```math
                        G_P(z)=\sum_{k\ge0}\Delta_k z^k .
```

The pole at one has order **exactly $d+1$**, in every signature. Its leading coefficient gives the absolute discriminant and the parity of the number of exterior roots. The poles of order exactly $d-1$ give all nonidentity quotients of roots, including their multiplicities as ordered quotients. On the normalized irreducible list, these poles recover the input polynomial up to the reflection $T\mapsto-T$, and hence its Mahler measure. The assertions concern the rational continuation of $G_P$; its original Taylor series generally has radius below one. [Fixed-input rationality and relation to the determinant test](what-is-finite-in-the-determinant-gap.md#an-exact-generating-function-at-fixed-degree)

## Two pole orders with exact coefficients

Write $\alpha_1,\ldots,\alpha_d$ for the roots, $e$ for the number with modulus above one, and $`D=|\mathop{\mathrm{disc}}P|`$. Put $`m(\beta)=\#\{(i,j):\alpha_i/\alpha_j=\beta\}`$. One has

```math
 \lim_{z\to1}(1-z)^{d+1}G_P(z)=\frac{(-1)^e d!}{D}.               \tag{1}
```

For each distinct quotient $\beta\ne1$, one also has

```math
 \lim_{z\to1/\beta}(1-\beta z)^{d-1}G_P(z)
        =\frac{(-1)^e (d-2)!}{D}\,
                    \frac{\beta^d m(\beta)}{2-\beta-\beta^{-1}}.     \tag{2}
```

Every pole other than these and the pole at one has order at most $d-2$.

To prove the formulas, let $N=k+d$ and let $C$ contain the power-basis coefficient columns of the remainders of $1,T,\ldots,T^{N-1}$ modulo $P$. Then $\Delta_k=\det(CC^{\mathsf T})$. Indeed the rows of $C$ are orthogonal to the coefficient shifts, their complementary maximal minors agree up to individual signs, and the proportionality factor has magnitude one from the first $d$ basis columns and the complementary monic triangular minor. Apply Cauchy–Binet. Evaluating $C$ at the roots gives the $d$-by-$`N`$ matrix $F=(\alpha_i^j)_{0\le j<N}$. The squared modulus of the evaluation Vandermonde determinant is $D$, so $`D\Delta_k=\det(FF^*)`$. [Complementary-minor and Vandermonde formulas](the-integer-discriminant-in-the-salem-toeplitz-determinant.md#two-real-rows-and-the-complete-neutral-determinant)

Permute the columns of $`FF^*`$ by the involution $\alpha\mapsto1/\bar\alpha$. Each unit-circle root is fixed and each exterior root is paired with one interior root. The new matrix has entries

```math
 K_{ii}=N,\qquad K_{ij}=\frac{(\alpha_i/\alpha_j)^N-1}{\alpha_i/\alpha_j-1}
                    \quad(i\ne j),\qquad
             \Delta_k=\frac{(-1)^e}{D}\det K .
```

In the determinant expansion the identity permutation gives $N^d$. Every other permutation fixes at most $d-2$ indices. Its product therefore expands into exponentials $\gamma^N$ times polynomials in $N$ of degree at most $d-2$. This also gives a direct proof of rationality. A term $N^t\gamma^N$ contributes a pole of order $t+1$ at $z=1/\gamma$ with coefficient $t!\gamma^d$ in the normalization of (2), since $N=k+d$. Only the identity term can supply the pole of order $d+1$. This proves (1), including the absence of a polynomial term of degree $d-1$ in the base-one mode when expressed in $N$.

Only transpositions can have $d-2$ fixed indices. The transposition of $i$ and $j$, with $\beta=\alpha_i/\alpha_j$, contributes exactly

```math
              N^{d-2}\frac{\beta^N+\beta^{-N}-2}{2-\beta-\beta^{-1}} .
```

All appearances of the same base $\beta\ne1$ have the same nonzero coefficient, including both orientations when $\beta=-1$. All further permutations fix at most $d-3$ indices. This proves (2) and the bound on the other pole orders. Several multiplicative coincidences among different products of roots cause no cancellation at either of the two stated orders.

## Recovery of the squared roots

Assume no two distinct roots of $P$ have a root-of-unity quotient and $P$ is irreducible and noncyclotomic. Read $d$ and $(-1)^e/D$ from (1), and then read each integer $m(\beta)$ from (2). Reciprocity identifies the multiset of all ordered quotients with the multiset of all ordered products $\alpha_i\alpha_j$. Each product with $i\ne j$ occurs in a reversed ordered pair with the same value. The squares $\alpha_i^2$ are all distinct, since equality of two would give a quotient $-1$, and none is one. Consequently

```math
      \prod_{i=1}^d(T-\alpha_i^2)
         =\prod_{\substack{\beta\ne1:\ m(\beta)\ {\rm odd}}}(T-\beta).
                                                                    \tag{3}
```

The product of the moduli above one of the roots on the right gives $M(P)^2$. The largest modulus of any quotient is also the square of the largest root modulus, since the multiset is closed under inversion. These determinations use the orders and leading Laurent coefficients; knowing just the set of distinct quotient values would omit the multiplicities needed in (3).

In fact write $P^{[2]}$ for the recovered polynomial in (3). Then

```math
                P^{[2]}(T^2)=P(T)\,(-1)^dP(-T).
```

These are distinct monic irreducibles, since coincidence would give two roots differing by a sign. Factoring over $\mathbb Q$ therefore recovers the unordered pair consisting of the original polynomial and its reflection. Conversely reflection multiplies coefficient rows and shift columns by signs, which preserves every Gram determinant. Thus reflection is the full ambiguity of the two Laurent layers on the normalized list.

## Consequences for recurrences and degree cutoffs

Let $q$ be the number of distinct nonidentity quotients. On the same normalized list, $q\ge2d-2$. To see this, pass from the multiplicative group generated by the roots to its quotient by torsion. This is a finitely generated free abelian group and the root images are distinct. Order them using a linear functional injective on their finite difference set. Subtracting the least element from all others and then reversing these differences gives at least $2d-2$ distinct nonzero differences. Each is represented by a distinct actual quotient.

The reduced denominator of $G_P$ thus has degree at least

```math
            d+1+(d-1)q\ \ge\ 2d^2-3d+3.                            \tag{4}
```

This lower bounds the span of every eventual constant-coefficient recurrence for $\Delta_k$. For an eventual polynomial-coefficient recurrence of span $s$, at least $s\ge q+1\ge2d-1$ is necessary, irrespective of the polynomial degrees or the starting index. Indeed write the recurrence as $\sum_{j=0}^s p_j(k)\Delta_{k+j}=0$ and let $`p_j^*`$ be the coefficients of the largest degree appearing in the $p_j$. For each distinct exponential base $\gamma$ of the sequence, take its highest power of $k$ after substitution of the exponential-polynomial formula. Its coefficient is a nonzero multiple of $`\sum_{j=0}^sp_j^*\gamma^j`$. Distinct exponential-polynomial modes are linearly independent on every tail: powers of the shift minus each rival base annihilate those rivals while preserving a nonzero polynomial at the remaining base. Hence this nonzero polynomial of degree at most $s$ vanishes at every reciprocal pole, giving the claim. [Corresponding span bound via the differential equation](the-shortest-recurrence-that-bounds-the-exceptional-degrees.md)

For a class of candidates, a proved common upper bound $L$ on the order of the pole at one gives the explicit last degree $L-1$. A common upper bound $S$ on polynomial-recurrence span gives $d\le\lfloor(S+1)/2\rfloor$. At a fixed measure threshold the remaining bounded degrees can be checked by the usual finite coefficient enumeration. Rationality of each individual $G_P$ supplies neither of these uniform upper bounds. In particular the pole at one can grow in order even in an unbounded-degree family with measures separated from one. [An explicit Salem family with unbounded degree](what-is-finite-in-the-determinant-gap.md#an-exact-generating-function-at-fixed-degree)

## An admissible octic

For $P=T^8-T^5-T^4-T^3+1$, the trace polynomial $U^4-4U^2-U+1$ at $U=T+T^{-1}$ has three roots in $(-2,2)$ and one above two. Thus $e=1$. The octic is irreducible, and since it is Salem no distinct conjugates can have a torsion quotient: a Galois automorphism carrying one to the unique exterior conjugate would have to carry the other to another of the same modulus. Its discriminant is $-11489547$. The pole at one has order nine and (1) gives $-13440/3829849$.

There are 32 other poles of order seven. Eight of their reciprocal values have multiplicity one in the quotient multiset, and the remaining 24 have multiplicity two. Formula (3) recovers

```math
       T^8-2T^6-T^5+T^4-T^3-2T^2+1 .
```

Thus the denominator degree is at least $9+32\cdot7=233$. The following exact calculation uses a resultant to check the quotient multiplicities without any approximate root matching. It also verifies the identities for a quadratic where the full rational function is known. [Exact quadratic Gram series](what-is-finite-in-the-determinant-gap.md#an-exact-generating-function-at-fixed-degree)

```gp
{
P=x^8-x^5-x^4-x^3+1; U=y^4-4*y^2-y+1;
if(!polisirreducible(P)||x^4*subst(U,y,x+1/x)!=P,error("trace polynomial"));
if(polsturm(U,[-2,2])!=3||polsturm(U,[2,4])!=1,error("exterior roots"));
if(poldisc(P)!=-11489547||8!/poldisc(P)!=-13440/3829849,error("residue"));
a=subst(P,x,y); Q=polresultant(a,subst(P,x,x*y),y); fs=factor(Q);
sq=x^8-2*x^6-x^5+x^4-x^3-2*x^2+1;
if(matsize(fs)[1]!=3||fs[1,1]!=x-1||fs[1,2]!=8,error("identity ratio"));
if(fs[2,1]!=sq||fs[2,2]!=1||poldegree(fs[3,1])!=24||fs[3,2]!=2,error("ratios"));
if(polresultant(a,x-y^2,y)!=sq||subst(sq,x,x^2)!=P*subst(P,x,-x),error("square recovery"));
G=(1+x)/((1-x)^3*(1-7*x+x^2));
if(subst(simplify((1-x)^3*G),x,1)!=-2/5,error("quadratic pole at one"));
b=Mod(y,y^2-7*y+1);
if(subst(simplify((1-b*x)*G),x,1/b)!=b^2/25,error("quadratic ratio residue"));
}
```
