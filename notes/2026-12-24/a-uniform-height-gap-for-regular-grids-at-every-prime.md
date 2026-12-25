# A uniform height gap for blocks on a regular grid at every prime

## A direct summand from a fixed number of intervals

Let $\alpha$ be a nontorsion algebraic unit with minimal polynomial $P$ of degree $d$. Write $H=\ln M(P)$ and $h=H/d$. In this note a congruence means a congruence in the full order $\mathbb Z[\alpha]$. In particular for a prime $\ell$ the ring modulo $\ell$ is $`\mathbb F_\ell[T]/(\bar P)`$, also when $\bar P$ has repeated factors.

**Theorem.** For each fixed integer $k\ge2$ there are constants $`C_k,c_k>0`$ depending only on $k$ with the following property. Take integers $b\ge1$, $q\ge b$ and assume

~~~math
                          d\ge C_k b\ln^4(2b).
~~~

If the powers on the union of the $k$ intervals $[jq,jq+b)$ for $`0\le j<k`$ are linearly dependent modulo **even one** prime $\ell$, then

~~~math
                           \boxed{q h\ge c_k.}                        \tag{1}
~~~

Consequently when $`qh<c_k`$ these $kb$ powers extend to a $\mathbb Z$-basis of $\mathbb Z[\alpha]$. Indeed the integral coordinate matrix in the ordinary power basis has full column rank at every prime. Its Smith invariant factors are therefore all one. The powers span a direct summand and are independent modulo every integer $Q\ge2$.

**Two-block corollary.** For any fixed $K>0$ and $H\to0$, the powers in any two intervals of length up to an absolute multiple of $d/\ln^4(2d)$ at distance between starts at most $Kd$ extend to an integral basis, counting each site once. Translation preserves this conclusion since $\alpha$ is a unit. Take $b$ to be the longer length. For $`q<b`$ both intervals fit inside a single interval of length less than $d$. In particular any nonzero multiple of $\bar P$ over $`\mathbb F_2`$ supported in two such disjoint blocks requires separation at least $`c_2d/H`$. The number of nonzero coefficients in each block is unrestricted.

## Two determinant comparisons

Fix $k$ throughout. We work by contradiction along a sequence with

~~~math
                    d/(bJ^4)\longrightarrow\infty,\qquad
                qh\longrightarrow0,\qquad J=\ln(2b).
~~~

This suffices by taking $`C_k\to\infty`$ and $`c_k\to0`$ if necessary. The prime $\ell$ may vary arbitrarily along the sequence. A dependence gives a nonzero polynomial $f$ with coefficients in $`\{0,\ldots,\ell-1\}`$ satisfying

~~~math
     \deg_T f\lt b,\qquad 1\le r=\deg_U f\lt k,\qquad
                        f(\alpha,\alpha^q)\equiv0\bmod\ell .
~~~

Indeed any single block is independent. Since $q\ge b$, the substitution $U=T^q$ leaves distinct monomials distinct, so $rq+b-1\ge d$ by the degree of $\bar P$. We may enlarge $b$ to $\max(b,\lfloor\sqrt d\rfloor)$ and redefine $J$, preserving the limits and $q\ge b$. Thus $J\to\infty$ and $`d=O_k(q)`$.

For positive integers $X,Y$ use the rectangle of $N=XY$ monomials $T^uU^v$ for $`0\le u<X`$, $`0\le v<Y`$ at the mark $(\alpha,\alpha^q)$. Put

~~~math
                        D(X,Y)=\tfrac12\ln N+(X+qY)h .
~~~

If the readings are independent over $\mathbb Q$ and modulo $\ell^a$ lie in the $\mathbb Z/\ell^a\mathbb Z$-span of $s\le N$ elements of the order, then

~~~math
                   (1-s/N)a\ln\ell\le D(X,Y).                       \tag{2}
~~~

In fact choose $N$ embeddings giving a nonzero determinant on these columns, possible by separability. Multilinearity gives divisibility by $\ell^{a(N-s)}$ in the ring of integers of a normal closure, since terms using more than $s$ of the spanning columns vanish. On taking the mean log modulus over the Galois group, the lower bound follows by the norm. Hadamard on the rows gives the upper bound $N D(X,Y)$, since for each row embedding $\sigma$ the mean of $`\ln^+|\sigma\alpha|`$ over the group is $h$.

We also use an upper bound for the log covolume of the full lattice $\Lambda$ of exact integral relations. If the rational rank of the readings is $R$, then

~~~math
                            \ln\det\Lambda\le R D(X,Y).              \tag{3}
~~~

Take $R$ independent embedding rows. Their exterior product is a scalar times the complementary primitive exterior vector of $\Lambda$, since they annihilate its rational span. The scalar is an algebraic integer by integrality of the minors and primitivity of that vector. Primitivity follows by saturation and extension of a lattice basis to an integral basis. The same norm and row comparison proves (3).

## An equation of small degree in the second coordinate

Put $a=\lceil100J\rceil$, $`X_0=16ab`$, $`Y_0=16ar`$. The translates of $f^a$ fit inside this rectangle for $`0\le u<X_0-ab`$ and $`0\le v<Y_0-ar`$. Each vanishes at the mark modulo $\ell^a$. Their leading monomials in lexicographic order are distinct with coefficient invertible modulo $\ell^a$, so triangular elimination leaves at most $`N_0/8`$ generators, where $`N_0=X_0Y_0`$. But

~~~math
                        D(X_0,Y_0)=\tfrac12 J+o(J),
~~~

since $b\le q$ and $qh\to0$. By (2) and $\ln\ell\ge\ln2$ there is an exact rational relation. Take a primitive irreducible integral factor $F(T,U)$ vanishing at the mark. Write

~~~math
            b_1=1+\deg_T F\le X_0,\qquad 1\le m=\deg_U F\lt Y_0 .
~~~

The second degree is positive since $`X_0<d`$. The polynomial is nonzero at $U=0$ as a polynomial in $T$. It cannot be cyclotomic in a monomial up to a Laurent unit. Such an equation would require $\alpha^{i+qj}$ torsion with $j\ne0$ and $`|i|\le\deg_T F<q`$.

We will use the following uniqueness observation for a rectangle $X,Y$. If

~~~math
                            Xm+Yb_1\lt d,                              \tag{4}
~~~

every rational relation on this rectangle is divisible by $F$ in $\mathbb Q[T,U]$. Its resultant against $F$ in $U$ has degree in $T$ less than $d$ and vanishes at $\alpha$. Thus the resultant is zero, and the claim follows by irreducibility and Gauss's lemma.

## Counting integral branches after division by the prime

The next step uses the integral element

~~~math
                \gamma=f(\alpha,\alpha^q)/\ell\in\mathbb Z[\alpha].
~~~

Set

~~~math
       G(T,V)=\ell^{-c_0}\mathop{\mathrm{Res}}_U(F(T,U),\ell V-f(T,U)),
~~~

choosing $`c_0`$ maximal so all coefficients are integral. The resultant has degree $m$ in $V$ by the product over the roots of $F$. Put

~~~math
       L_0=\deg_T G\le rb_1+mb,\qquad
         e=\deg_V\bar G,\qquad C_0=\deg_T[V^e]\bar G ,
~~~

where a bar denotes reduction modulo $\ell$. We claim

~~~math
                                 e\ge m/(2r).                       \tag{5}
~~~

Use $`X=1000ram(L_0+b)`$, $Y=m$. Condition (4) holds since $`L_0=O_k(bJ)`$, $`m=O_k(J)`$ and $`Xm+mb_1=O_k(bJ^4)`$. Thus the $N=Xm$ readings are independent, by their degrees in $U$. We have $D(X,m)=J/2+o(J)$ since $X=o(d)$, $`d=O_k(q)`$ and $qh\to0$.

Write $B(T)=[U^r]f$. For each $`0\le v<m`$ write $v=jr+i$ with $`0\le i<r`$. Use the columns $T^u U^i f^j$ for $`0\le u<X-jb`$. These fit in the rectangle. In the order comparing $U$-degrees first, their leading monomials are $T^{u+j\deg B}U^v$ with coefficient invertible modulo $\ell^a$. Adding the missing monomial columns gives a change of basis invertible modulo $\ell^a$ with at most $bm^2$ added columns. At the mark each new column is $\ell^j(\alpha^q)^i\alpha^u\gamma^j$.

We bound the number of generators of these columns modulo $\ell^a$. Keep $i$ fixed. Whenever $`u\ge C_0`$ and $j\ge e$, use $G(\alpha,\gamma)=0$ to eliminate $\alpha^u\gamma^j$ using the term $`T^{C_0}V^e`$, whose coefficient is invertible modulo $\ell^a$. Every other term with unit coefficient decreases $j$, or keeps $j$ fixed and decreases $u$. A nonunit coefficient costs at least one power of $\ell$. Hence on any surviving path of substitutions there are fewer than $a$ nonunit steps. Between them the decreasing lexicographic order ensures termination.

Starting from $`j<m`$, the total increase in $j$ is at most $am$, so at most $(a+1)m$ unit steps can decrease $j$. Only these and the nonunit steps can increase $u$, each by at most $`L_0`$. Thus all terminal monomials satisfy

~~~math
        j<(a+1)m,\qquad u\lt X+((a+1)m+a)L_0,\qquad
                     (j\lt e\ \text{or}\ u\lt C_0).
~~~

Their number over all $i$, including the extra cost of the unchanged columns, is at most

~~~math
        reX+5ram^2 L_0+bm^2\ \le\ reX+N/100 .
~~~

If $`e<m/(2r)`$ this contradicts (2), proving (5). Here the substitutions use actual elements of the order. They may run outside the original rectangle.

## A discriminant with quadratic divisibility

Use the $\ell$-adic Gauss absolute value on $\mathbb Q(T)$, given on polynomials by the maximum coefficient absolute value, with $`|\ell|_\ell=1/\ell`$. Extend it to the algebraic closure. Denote the roots of $F(T,U)$ by $`u_i`$. The number of them satisfying

~~~math
                          |f(T,u_i)|_\ell\le1/\ell
~~~

is exactly $e$. Indeed the roots of $G$, counted with multiplicity, are $`f(T,u_i)/\ell`$. Normalize each linear factor to Gauss norm one. Its reduction has degree one for an integral root and degree zero otherwise. Multiplicativity of the Gauss norm and $\bar G\ne0$ give the degree count.

All selected $`u_i`$ are integral for this absolute value since $f$ has unit leading coefficient in $U$ and integral coefficients. By the product formula over its $r$ roots, each selected $`u_i`$ lies within distance $\ell^{-1/r}$ of at least one root of $f$. Assign each to one such root. If the group sizes are $`n_1,\ldots,n_r`$, there are at least $e^2/r-e$ ordered pairs of distinct indices within groups, by Cauchy–Schwarz. Their root distances are at most $\ell^{-1/r}$ by the ultrametric inequality.

Write $`\Delta(T)=\mathop{\mathrm{disc}}_U F`$. This is a nonzero integral polynomial by separability. Write $m(F)$ for log Mahler measure in both variables. We have

~~~math
        \frac{e^2/r-e}{r}\ln\ell\le m(\Delta)
                       \le m\ln m+2(m-1)m(F).                       \tag{6}
~~~

Indeed in the discriminant product divide each distance $`|u_i-u_j|_\ell`$ by $`\max(1,|u_i|_\ell)\max(1,|u_j|_\ell)`$. The ratios are at most one, and at most $\ell^{-1/r}$ on the pairs counted above. The extracted factors together with the leading coefficient give the Gauss norm of $F$ to power $2m-2$, at most one. Hence all coefficients of $\Delta$ are divisible by $\ell^{\lceil(e^2/r-e)/r\rceil}$, with a nonpositive exponent giving a vacuous estimate. The remaining nonzero integral factor has nonnegative log measure. For the upper bound apply Hadamard to the ordinary Vandermonde matrix at each circle point outside the finite exceptional set, multiply by the leading coefficient to power $m-1$, then square the modulus and integrate its logarithm using Jensen in $U$.

For $m$ sufficiently large depending only on $k$, (5) and (6) imply $`m(F)\gg_k m`$. For bounded $m$ use the [one-variable lower bound (1)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) of $\ln2/(18m)$. Thus with $`c'_k>0`$ depending only on $k$ we have

~~~math
                                m(F)\ge c'_k m .                     \tag{7}
~~~

## A larger rectangle gives the contradiction

Fix a large $K$ depending only on $k$ and take $L=\lceil KJ\rceil$, $`X=Lb_1`$, $Y=Lm$. Now $`Xm+Yb_1=2Lb_1m=O_{K,k}(bJ^3)<d`$. By (4) all integral relations are multiples of $F$ with integral coefficients by primitivity. Their lattice has as basis all monomial translates of $F$ fitting in the rectangle, since degrees add in each variable. Thus the reading rank $R$ satisfies

~~~math
        N-R=(X-b_1+1)(Y-m),\qquad R\le 2N/L .
~~~

The log covolume of this lattice is at least $(N-R)m(F)$. Indeed order the translates lexicographically and apply Gram–Schmidt. Each new vector is $F$ times a polynomial with leading coefficient one, hence log measure at least $m(F)$ by successive Jensen inequalities. Its log coefficient norm is at least its log measure by Parseval and Jensen.

Combining with (3) gives for large inputs

~~~math
     m(F)\le \frac4L\left(\tfrac12\ln N+L(b_1+qm)h\right)
                     \le \frac{2+o(1)}K+o(m).
~~~

Here $`\ln N\le J+O_{K,k}(\ln J)`$, $`b_1=o(q)`$ and $qh\to0$. Choosing $`K>4/c'_k`$ contradicts (7), completing the proof.
