# Removing noncyclotomic cofactors from a sparse multiple

Suppose an integral polynomial with at most five terms factors as

~~~math
                 F(X)=(aX^g-b)C(X)P(X),
                 \qquad ab\ne0,\quad |a|\ne|b|,\quad g\ge1 .
~~~

Here $C$ is any cyclotomic product and $P$ is monic, irreducible, reciprocal and noncyclotomic, with no torsion quotient between distinct roots. **The only such targets with $M(P)\le25/16$ are the sextic $S$ below and $S(-X)$. Both pass the strict determinant bound $R_{d^2}(P)>625/256$.** Thus the generating series counting determinant exceptions in this class by degree is zero. The binomial can have arbitrarily large degree and coefficients.

More generally, if a $K$-term multiple has as its extra cofactors a product of $J$ substitutions $Q_i(X^{g_i})$ of primitive irreducible polynomials of degrees at most $D$, there is a computable positive gap depending only on $K,D,J$. The exponents $g_i$ and the coefficients of the $Q_i$ are unrestricted. A finite moment calculation supplies a lower bound for the gap. When every substituted factor has a positive real root, $K$ alone bounds $J$.

## The five-term calculation

Put $G=CP$. Remove monomial factors and normalize the leading sign. Then $G$ is reciprocal up to sign. Let $n$ be its number of nonzero terms and $r$ the number of maximal runs of its support with step $g$. A run is a string $u,u+g,\ldots,u+vg$ that cannot be extended within the support. The union of the supports of $G$ and $X^gG$ has $n+r$ sites, of which $n-r$ lie in both. Write $c_i$ for the coefficients of $G$ and reflect a site $i$ to $g+\deg G-i$. On the overlap, cancellation in $F$ requires $c_i/c_{i-g}=a/b$. Reflection inverts this ratio. A reflected pair therefore loses at most one term, and a fixed site cannot cancel. Consequently the number of terms of $F$ is at least

~~~math
                         n+r-(n-r)/2=(n+3r)/2 .
~~~

If $r\ge2$, this leaves $n\le4$. The complete reciprocal four-term calculation at $25/16$ gives precisely $S(\pm X)$ as eligible noncyclotomic parts. The restriction on root quotients excludes their further power substitutions. The smaller term counts give only cyclotomic polynomials in this measure range. [Four-term catalogue and the factor restriction](../2026-12-14/the-degree-cutoff-for-reciprocal-polynomials-with-three-coefficient-runs.md#every-admissible-polynomial-with-a-four-term-cyclotomic-multiple)

If $r=1$, then $G=X^u H(X^g)$ with $H$ fully supported, reciprocal up to sign, and of degree $e=n-1\le6$. Substitution preserves its measure. At $M(H)\le25/16$ its leading and constant coefficients have absolute value one. Writing $H=\sum c_iX^i$, the two endpoints of $(aX-b)H$ survive, so at least $e-3$ adjacent ratios $c_i/c_{i-1}$ must take the same value outside $`\{1,-1\}`$. For $e\le3$ this condition is automatic. Enumerating the coefficients with $|c_i|\le(25/16)\binom ei$ gives the following exact counts.

| Degree $e$ | Fully supported candidates | Pass the ratio test | Pass the root-squaring bounds |
| ---: | ---: | ---: | ---: |
| 1 | 2 | 2 | 2 |
| 2 | 6 | 6 | 4 |
| 3 | 16 | 16 | 8 |
| 4 | 216 | 212 | 10 |
| 5 | 840 | 32 | 4 |
| 6 | 51,336 | 26 | 0 |

Every survivor is a cyclotomic product. The verifier squares the roots successively, using the coefficient bound $|c_i^{(j)}|\le\binom ei(25/16)^j$ at powers $j=1,2,4,\ldots,256$. It checks survivors against explicit products of cyclotomic polynomials of degree at most six. All comparisons use integers. [Reproducible census and determinant calculation](verify_binomial_cofactor_cutoff.py)

The remaining sextic and one of its witnesses are

~~~math
 \begin{aligned}
 S(X)&=X^6-X^5-X^4+X^3-X^2-X+1,
 \\ (X^2+2)(X+1)S(X)&=X^9-4X^5-2X^4-3X^2+2 .
 \end{aligned}
~~~

Its Mahler measure is $1.5560301913\ldots$, the exact minimum above one in this class. The trace polynomial of $S$ is $Y^3-Y^2-4Y+3$ with $Y=X+X^{-1}$. It has one root in each of $(-2,-1),(0,1),(2,3)$ by sign changes. Thus $S$ has a unique root of largest modulus. Its irreducibility from the four-term catalogue excludes any torsion quotient between distinct roots, by sending one root to the largest in the splitting field. Reflection gives the second witness. At $d=6$ the exact Gram calculation gives

~~~math
       \frac{\Delta_{36}(S)}{\Delta_{35}(S)}
                =\frac{10936068133556871}{4083088192941926}
                >\frac{625}{256}.
~~~

The Gram ratio is invariant under $X\mapsto-X$ by diagonal sign changes of the shift vectors and coefficient coordinates. At every larger measure, $R_{d^2}(P)\ge M(P)^2$ proves the stated margin. [Gram ratio and Mahler measure](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

There is a shorter bound for a single nonreciprocal seed of any fixed degree. Suppose $F=Q(X^g)G$ with $G=CP$ reciprocal up to sign and $`Q,Q^*`$ coprime over the rationals, both of degree $D$. After removing monomials, choose rational polynomials $U,V$ of degrees below $D$ with $`UQ+VQ^*=1`$. Substitution and reversal give $`G=U(X^g)F\pm V(X^g)F^*`$, so $G$ has at most $2DK$ terms. The argument applies to a product of seeds at a common stride whenever the seed product is coprime to its reversal.

## Removing a product of substituted factors

Let $F=CP\prod_{i=1}^s Q_i(X^{g_i})$ have at most $t$ terms, where $C$ is a cyclotomic product up to sign and monomials, $g_i\ge1$, and the $Q_i$ are primitive irreducibles with nonzero constant term, degree at most $D$ and positive log measure. They may repeat, and their substitutions may be reducible. It suffices to consider $1<M(P)<2$. Choose a remaining seed $Q$ of largest $H=\log M(Q)$ and write $g$ for its stride. The length bound of Akhtari and Vaaler and invariance of measure under power substitutions give

~~~math
             \log\|F\|_1\le(t-1)\log2+\log M(F)
                       < t\log2+sH .
~~~

Indeed their bound on the coefficient at the $i$-th occupied exponent is $\binom{t-1}{i}M(F)$, with indexing from zero. [Akhtari and Vaaler, Theorem 1.1](https://arxiv.org/pdf/1810.12413#page=2)

We use the following gap estimate. If $Q$ divides an integer polynomial $V=A+X^N B$, with $w=N-\deg A>0$ and $Q\nmid B$, then

~~~math
                      w\log M(Q)\le (\deg Q)\log\|V\|_1.                 \tag{1}
~~~

Let $q$ be the absolute leading coefficient of $Q$, let $\alpha$ be a root and let $d_0=\deg Q$. The nonzero rational number $u=N_{\mathbb Q(\alpha)/\mathbb Q}(B(\alpha))$ is the product of $B$ over the conjugate roots. At infinity, use $B(\alpha)=-\alpha^{-N}A(\alpha)$ on roots of modulus greater than one and bound $B$ directly on the others. This gives $`|u|\le\|V\|_1^{d_0}(M(Q)/q)^{-w}`$. At a rational prime $p$ normalize $|p|_p=p^{-1}$. The same two estimates over the $p$-adic roots use coefficient bound one. By multiplicativity of the polynomial Gauss norm and primitivity of $Q$, the product of $\max(1,|\alpha_i|_p)$ over these roots equals $|q|_p^{-1}$. Consequently $|u|_p\le|q|_p^w$. The product formula for $u$ gives (1), including nonmonic $Q$.

Split $F=\sum_{a=0}^{g-1}X^aF_a(X^g)$. Since $Q(X^g)\mid F$, the polynomial $Q$ divides each $F_a$. In each nonempty residue class, split the occupied exponents at every gap larger than

~~~math
                    G=\left\lceil D\left(s+\frac{t\log2}{v_D}\right)\right\rceil ,
                    \qquad v_D=3^{-2^D}.
~~~

Here $H\ge v_D$. For $1<M(Q)<2$ the normalized leading coefficient is one. The positive number $M(Q)$ is an algebraic integer given up to sign by a product of conjugate roots. It has at most $2^D$ conjugates and every conjugate has modulus at most $M(Q)$. The nonzero integer norm of $M(Q)-1$ implies $M(Q)-1\ge3^{1-2^D}$, giving the claim by $\log(1+x)\ge x/2$ for $0\le x\le1$. For $M(Q)\ge2$ the claim is immediate.

Equation (1) implies that both sides of every split are divisible by $Q$. Apply it recursively since the coefficient norms of all pieces are at most $`\|F\|_1`$. A resulting piece with $u$ terms has exponent width at most $(u-1)G$. After division by $Q$ it has at most $(u-1)G$ terms, since $Q$ has positive degree and nonzero constant coefficient. Gauss's lemma gives integer quotients. Summing over all pieces and residue classes shows that $F/Q(X^g)$ has at most $(t-1)G$ terms.

Start at $t=K$ and iterate this integer bound at $s=J,J-1,\ldots,1$, or use any rational upper bounds for its ceilings. This produces a bound $B=B(K,D,J)$ on the number of terms of $U=CP$. Dobrowolski's fixed-term theorem now gives a positive effective lower bound for $M(P)=M(U)>1$. For example, a single factor $X^g-A$ with integral $|A|\ge2$, a five-term host and $M(P)<2$ permits gaps strictly below $1+5\log2/\log|A|\le6$ inside each piece. The resulting $U$ has at most twenty terms even without assuming reciprocity. [Dobrowolski, Theorem 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=2)

For an independent finite moment certificate, remove the initial monomial from $U$ and normalize $`UU^*`$ up to sign, where $`U^*(X)=X^{\deg U}U(1/X)`$. Since $M(U)<2$, both endpoints of $U$ have magnitude one. The product is monic reciprocal of even degree, has at most $L=B(B-1)+1$ terms and has measure $M(P)^2$. For $L\ge3$ the reciprocal moment test encloses the least positive log measure on this larger $L$-term family in an interval of width at most $24L(L-1)(N+1)^{-1/(L-1)}$, using representatives of degree at most $2h(2N)^{h-1}$ with $h=\lfloor L/2\rfloor$. Increasing $N$ eventually makes the lower endpoint positive by the fixed-term theorem. That endpoint bounds $\log R_{d^2}(P)$ at every degree and half of it bounds $\log M(P)$. This calculates a margin for the class through a finite search over auxiliary polynomials. [Finite moment certificate](a-finite-degree-search-from-the-moments-of-a-reciprocal-polynomial.md)

Finally, a $K$-term polynomial has at most $K-1$ positive real roots counted with multiplicity by Descartes' rule. If every substituted factor contributes one, use $J=K-1$ regardless of how the factorization was presented. For a nonzero real root of either sign the same argument applied to $F(X)$ and $F(-X)$ gives $J=2(K-1)$. In particular the bound applies to an arbitrary product of $X^{g_i}-A_i$ with integers $A_i\ge2$. The unrestricted determinant problem still includes targets with no sparse multiple of the displayed form.
