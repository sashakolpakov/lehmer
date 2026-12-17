# Two independent relations on five power positions force ordinary binary growth

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Let $Y_n(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$. Take any five distinct integer exponents $e_1,\dots,e_5$ of span at most $24n$. Suppose there are two rows $a,b\in\mathbb Z^5$, linearly independent over $\mathbb Q$, each of $\ell^1$ norm at most $32$, such that

~~~math
                  \sum_{i=1}^5 a_i x^{e_i}=\sum_{i=1}^5 b_i x^{e_i}=0
                  \quad\text{in }\mathbb F_p.
~~~

Then at **every** such prime,

~~~math
                                Y_n(x)>\exp(n/55).                         \tag{1}
~~~

The two equalities can each involve all five powers. Their sides may contain repeated summands. Only the two row norms, the span of the positions, and rational independence enter the test. For any fixed bounds $L$ on the row norms and $An$ on the span, the conclusion holds with a positive exponent depending only on $L,A$, at every sufficiently large eligible prime.

## Five powers over the rationals

Suppose $\alpha$ is a nontorsion algebraic unit conjugate over $\mathbb Q$ to $\alpha^{-1}$. If five distinct powers $\alpha^{e_i}$ span a rational vector space of dimension at most three, then **some positive power of $\alpha$ has degree at most six**. In particular

~~~math
                              \ln M(\alpha)\ge \frac{\ln 2}{24}.          \tag{2}
~~~

Write $t$ for the dimension. Choose a rational basis $z_1,\ldots,z_t$ of this space, put $z=(z_1,\ldots,z_t)$, and write $\alpha^{e_i}=\ell_i(z)$ for rational linear forms $\ell_i$. The automorphism of $\mathbb Q(\alpha)$ taking $\alpha$ to $\alpha^{-1}$ takes $z$ to a vector $w$ with $\ell_i(w)=\alpha^{-e_i}$. On column vectors of coefficients define the symmetric matrix

~~~math
                      S=(zw^{\mathsf T}+wz^{\mathsf T})/2.
~~~

We regard $z,w$ as columns and write each form as the column of its coefficients when multiplying by $S$. Thus $\ell_i^{\mathsf T}S\ell_i=1$ and

~~~math
          2\ell_i^{\mathsf T}S\ell_j=\alpha^{e_i-e_j}+\alpha^{e_j-e_i}. \tag{3}
~~~

No two forms can be proportional. Otherwise a nonzero power of $\alpha$ would be a rational algebraic unit, hence $1$ or $-1$. If three forms span a plane, their three squares span its space of binary quadratic forms. Indeed, take two of them as coordinates $U,V$. The third has the form $aU+bV$ with $ab\ne0$, so its square determines $UV$ modulo $U^2,V^2$. The restriction of $S$ to this plane is therefore rational, since its values on the three specified vectors are one. Equation (3) gives a power of degree at most two. This also covers $t\le2$.

We can now take $t=3$ and every triple of the five forms independent. The five conditions $\ell_i^{\mathsf T}S\ell_i=1$ on a symmetric three-by-three matrix are independent. For each specified projective point $[\ell_i]$, pair the other four points and take the product of the lines through the two pairs. This quadratic vanishes at the four and is nonzero at $[\ell_i]$. The solution set for $S$ is consequently a rational affine line $S_0+uS_1$. The matrix supplied by the two power evaluations belongs to this line and is singular. If $\det(S_0+uS_1)$ is a nonzero polynomial, its degree is at most three and $[\mathbb Q(u):\mathbb Q]\le3$. Equation (3) puts every pair trace in that field, so any one of its corresponding nontrivial powers has degree at most six.

Here the entire pencil cannot be singular. The concrete quadratic form defined by $S$ is the product of the linear forms with coefficient vectors $z,w$. These are independent, since proportionality would give $\alpha^{2(e_i-e_j)}=1$. A pencil of singular plane conics containing a rank-two member either has a common kernel vector or a common linear factor. To verify this over the algebraic closure, write a rank-two member as $2XY$. With another generator $AX^2+2BXY+CY^2+2DXZ+2EYZ+FZ^2$, the first determinant coefficient of the pencil is $-F$. Once $F=0$ the second is $2DE$. If $D=E=0$ all members have the kernel vector $(0,0,1)$. If $D=0$, $E\ne0$, the last coefficient is $-AE^2$, so all members share the factor $Y$. If $D\ne0$, $E=0$, they similarly share $X$.

A common nonzero kernel descends to $\mathbb Q$ by rational linear equations for $S_0,S_1$. Such a vector annihilates both $z,w$ for our rank-two member, contradicting rational independence of the coordinates of $z$. In the other case the common factor is unique up to a scalar because distinct members of the pencil are not proportional. Its projective coefficients are fixed by Galois and are rational. It must be one of the factors given by $z,w$. If $z$ or $w$ is proportional to a rational vector, the quotient of two corresponding power values is a rational unit, which again gives torsion. This proves the assertion on the degree.

Let $\beta=\alpha^v$ have degree at most six with $v>0$, let $K=\mathbb Q(\beta)$, and take $\gamma=N_{\mathbb Q(\alpha)/K}(\alpha)$. This is a nontorsion unit because $\gamma^v=\beta^{[\mathbb Q(\alpha):K]}$. Multiplying the archimedean inequality $\max(1,|\prod z_j|)\le\prod\max(1,|z_j|)$ over the embeddings of $K$ gives $M(\gamma)^{[K:\mathbb Q(\gamma)]}\le M(\alpha)$. The house bound for a nontorsion algebraic integer of degree $d$ gives $\ln M(\gamma)\ge (\ln2)/(4d)$, proving (2). [Dimitrov, *The Schinzel–Zassenhaus conjecture*](https://annals.math.princeton.edu/articles/22975)

## Transfer at the given prime

Shift the lowest exponent to zero. For $n\le255$, successively adding a nonzero direction increases any nonempty proper subset of $\mathbb F_p$ by at least one element until it fills the field. Thus $Y_n(x)\ge\min(p,n+1)>\exp(n/55)$. For $n\ge256$, suppose $\ln Y_n(x)/n\le1/55$. The explicit original-width inverse estimate gives an irreducible marked nontorsion unit polynomial $P$ with $P(x)=0\bmod p$, degree $d\le(\ln p)/12$, and $H=\ln M(P)<3/160$. Smyth's nonreciprocal bound makes $P$ reciprocal. [Explicit inverse estimate at $1/55$](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Let $Q$ be the integer polynomial of either row. If $P$ does not divide $Q$, the nonzero integer resultant is divisible by $p$, while its logarithmic absolute value satisfies

~~~math
 \ln|\operatorname{Res}(P,Q)|\le d\ln32+24nH
 <\left(\frac{\ln32}{12}+\frac{24\cdot3}{160}\frac{256}{255\ln2}\right)\ln p
 <\ln p .
~~~

Here $\ln p>(n-1)\ln2$ for these primes. Thus both rows vanish at the same root $\alpha$ of $P$. Independence of the rows bounds the rational span of the five powers by three. Equation (2) contradicts $H<3/160$, proving (1).

For arbitrary fixed $A,L$, if $\ln Y_n(x)/n\to0$, the all-prime inverse gives one marked nontorsion unit with $d=o(n)$ and $H=o(1)$. Hence $d\ln L+AnH=o(n)<\ln p$. All rows lift simultaneously, and (2) again gives a contradiction. [Inverse estimate with a varying observed exponent](../2026-12-16/the-span-of-a-sparse-relation-at-a-large-fair-binary-atom.md#the-arithmetic-cost-of-a-relation)

## A test on any number of positions

For a finite set $E=\{e_1,\ldots,e_k\}$ of distinct exponents take an integer matrix $R$ of observed relations, so that $R(x^{e_i})_{i=1}^k=0$. On the rational space $V=\ker R$ let $\ell_i$ denote its coordinate forms. All products in the following test belong to $\operatorname{Sym}^2(V^*)$. The test asks if, for some $i\ne j$,

~~~math
               \ell_i\ell_j\in D,\qquad D=\operatorname{span}_{\mathbb Q}
                                   \{\ell_1^2,\ldots,\ell_k^2\}.          \tag{4}
~~~

Row norms at most $32$ and exponent span at most $24n$ imply (1) whenever (4) holds, uniformly in the dimensions of $R$. Indeed all rows lift by the same resultant bound. Evaluate the symmetric bilinear forms on the two elements $(\alpha^{e_i})_i,(\alpha^{-e_i})_i$ of $V\otimes\mathbb Q(\alpha)$. Each square evaluates to one, so (4) and polarization make the pair trace (3) rational. A power has degree at most two and norm descent gives the contradiction. This argument requires no estimates on denominators of the rational linear certificate.

Another sufficient test on this same matrix is that **any five coordinate forms span at most three dimensions**. After all the original rows lift, evaluation at $(\alpha^{e_i})_i$ bounds the rational rank of those five powers by three. The preceding conic proof applies even when eliminating the other coordinates would give two five-site rows with very large integer coefficients.

More generally put $q=\dim(\operatorname{Sym}^2(V^*)/D)$. At a reciprocal lift, the rational span of **all** pair traces has dimension at most $q+1$, by the same linear evaluation. If $E-E$ contains $0,v,\dots,(q+1)v$ for some $v>0$, then $\alpha^v$ has degree at most $2(q+1)$. In fact $\alpha^{jv}+\alpha^{-jv}$ is a polynomial of exact degree $j$ in $\alpha^v+\alpha^{-v}$ for $j\ge1$. These $q+2$ traces, including the constant two, are linearly dependent. For fixed $q$, norm descent gives $H\ge (\ln2)/(8(q+1))$, yielding exponential growth at bounded row norm and linear span. The explicit $1/55$ rate applies under the same numerical bounds whenever $q\le3$.

The five-position result covers the full rank-three case even when test (4) fails. The argument supplies no absolute upper bound on the number of positions or on $q$ required to certify an arbitrary multiplier.
