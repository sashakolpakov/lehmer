# How the degree of a recurrence can bound the last degree to search

Fix an integer $j\ge1$. Let $d_j$ be the least degree of a nontorsion algebraic unit of Mahler measure below $1+2^{-j}$. Give it value $\infty$ if there is no such unit. Define a generating function in polynomial degree by

~~~math
 U_j(z)=(1-z)\sum_{D\ge1}
 \mathbf 1_{\{\text{an eligible unit of degree at most }D\text{ exists}\}}z^D.
~~~

Here eligible means $1<M<1+2^{-j}$. Each coefficient test in the sum is finite. For each degree $d\le D$ enumerate the monic irreducible unit polynomials with coefficient magnitudes at index $i$ at most $(1+2^{-j})\binom di$. Compare the product of the outer root moduli to the threshold using real algebraic arithmetic, and discard cyclotomic inputs. The coefficient bound follows by expanding the elementary symmetric polynomials in the roots. The series telescopes exactly:

~~~math
 U_j(z)=
 \begin{cases}
 z^{d_j},&d_j<\infty,
 \\0,&d_j=\infty .
 \end{cases}
~~~

In particular $U_1=z^3$ and $U_2=z^{10}$. No quadratic unit has measure strictly between one and $3/2$, as one sees from its integral trace and norm $\pm1$. The plastic cubic qualifies at $3/2$. For $5/4$ the degree-through-nine census excludes every candidate and Lehmer's degree-ten polynomial qualifies. At level 11 the proved initial degree bound gives $U_{11}=0$ or $d_{11}>10{,}233{,}881{,}290{,}511{,}792{,}007$, since $\log(1+2^{-11})<1/2000$. [Low-degree census and witnesses](when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md) · [Powered-discriminant degree certificate](an-all-prime-binary-subset-bound-through-four-septillion-positions.md#what-the-next-window-requires-of-the-conjugates)

## A finite search from an identity in the threshold index

Suppose that, for every integer $j\ge J$, one proves a polynomial identity

~~~math
 P_j(z,U_j(z),U_{j+1}(z),\ldots,U_{j+r}(z))=0 .
~~~

Assume the $P_j$ are polynomials in $z,X_0,\ldots,X_r$ over the rationals, of $z$-degree at most $R$ and $X_0$-degree at most $a$, both independent of $j$. Require that $P_j(z,X,0,\ldots,0)$ be a nonzero polynomial for each $j\ge J$. The coefficients may vary with $j$. Then **every finite $d_j$ with $j\ge J$ is at most $R$**. In particular, the exact cutoff in polynomial degree supplied by the identity is at most its degree in $z$. Its order $r$, the sizes of its scalar coefficients and the degrees in the other $X_i$ do not enter the cutoff. An identity linear in the $U$'s with a nonzero first coefficient meets the nonvanishing condition. The assertion also covers nonlinear identities.

To prove the claim, suppose $R<d_j<\infty$ at any $j\ge J$. In the pure part $P_j(z,X,0,\ldots,0)$ substitute $X=z^{d_j}$. The powers of $z$ coming from different powers $X^i$ now belong to the disjoint intervals $[i d_j,i d_j+R]$. The resulting polynomial is nonzero and its lowest degree is at most $a d_j+R$. Every remaining monomial uses at least one future section. Since the finite $d_i$ are nondecreasing and all sections after a zero are zero, cancellation at that degree requires

~~~math
                  d_j\le d_{j+1}\le a d_j+R .
~~~

This forces every subsequent $d_i$ to be finite and greater than $R$. Iteration bounds $d_{j+t}$ by a constant times $(a+2)^t$. On the other hand Voutier gives $\log M>2/\log^3(3d)$ for any nontorsion unit of degree $d$. At a witness for level $i$ one has $\log M<2^{-i}$, hence

~~~math
                d_i>\tfrac13\exp\!\left(2^{(i+1)/3}\right).
                \tag{1}
~~~

This contradiction proves the cutoff. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

Given the identity, enumerate the finite coefficient boxes for degrees at most $R$ at threshold $1+2^{-J}$. Let $m$ be the least qualifying measure, with $m=1+2^{-J}$ if the list is empty. Choose the first $i\ge J$ with $1+2^{-i}\le m$. A unit below this threshold in any degree would have a witness within the enumeration by the cutoff. Consequently every nontorsion unit has $M\ge1+2^{-i}$. For a positive margin alone one can skip the enumeration. When $R\ge2$, any $i\ge J$ with $2^{-i}\le2/\log^3(3R)$ suffices by Voutier. For $R<2$ there is no eligible unit through the cutoff. In particular a proved identity valid from level 11 with $R\le10{,}233{,}881{,}290{,}511{,}792{,}007$ would give $M\ge2049/2048$ immediately. The initial degree exclusion for this application is already proved.

## The stronger conclusion for a linear recurrence

Suppose the identity supplied is $\sum_{i=0}^r A_i(j,z)U_{j+i}(z)=0$ for $j\ge j_0$, where $A_i\in\mathbb Q[j,z]$ and $A_0$ is not the zero polynomial. Let $J$ be the first integer at least $j_0$ after every index $j\ge j_0$ at which $A_0(j,z)$ is the zero polynomial in $z$. These exceptional indices are computable from the common integer roots of its coefficient polynomials. Then **$`U_J=0`$ and every nontorsion unit has $M\ge1+2^{-J}$**. Indeed, the degree cutoff just proved and (1) force the sections to vanish eventually. If any section from $J$ onward were nonzero, take the last such index $s$. The recurrence would give $A_0(s,z)U_s(z)=0$, a contradiction. This works even when the coefficient of the last shift has zeros.

For example there cannot be a homogeneous linear recurrence with coefficients in $\mathbb Q[z]$, nonzero first coefficient and onset at level one or two, regardless of its order or degree. It would give $U_2=0$, contradicting $U_2=z^{10}$. A recurrence with polynomial dependence on $j$ valid from level two must have a singular first coefficient at some integer $j\ge2$. This is a test of a proposed recurrence that can already be applied to the known sections.

## How far apart the first degrees must be

There is a quantitative restriction on any proposed counterexample sequence, even without a recurrence. If every $d_j$ is finite, put $b=2^{1/3}$. Then

~~~math
 \limsup_{j\to\infty}
 \frac{\log(d_{j+1}/d_j)}{j\,2^{j/3}}
 \ \ge\ (b-1)\frac{\log 2}{3\,4^{1/3}} .
~~~

Indeed, with $y_j=\log d_j$, Voutier's stronger height theorem gives $y_j>4^{-1/3}b^j\log y_j$ for all large $j$. Bound (1) gives $\liminf (\log y_j)/j\ge\log b$. Thus $\liminf y_j/(j b^j)\ge4^{-1/3}\log b$. If all sufficiently late increments $y_{j+1}-y_j$ were at most $c j b^j$ for some $c<(b-1)4^{-1/3}\log b$, summing and using $\sum_{i<j}i b^i\sim j b^j/(b-1)$ would contradict that lower limit. [Voutier, main theorem](https://arxiv.org/pdf/1211.3110#page=3)

The open step is a cross-threshold relation for the actual sections. Even though each individual $U_j$ is unconditionally a polynomial, the definition leaves its exponent unrestricted across $j$. A Wilf–Zeilberger calculation would need a summand or counting identity that supplies such a relation. Fitting the first two monomials supplies neither an identity nor a degree cutoff. [Petkovšek, Wilf and Zeilberger, *A=B*](https://www2.math.upenn.edu/~wilf/AeqB.html)
