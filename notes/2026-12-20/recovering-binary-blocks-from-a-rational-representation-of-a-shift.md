# Recovering binary blocks from a rational representation of a shift

Let $\alpha$ be a nontorsion algebraic unit with minimal polynomial $P$ of degree $d$. For a positive integer $t$ put

~~~math
   r_t=\min\{\max(\deg f,\deg g):
       f,g\in\mathbb Q[X],\ f(\alpha)\ne0,\quad
                             \alpha^t f(\alpha)=g(\alpha)\}.
~~~

This is a finite linear algebra test. The subspaces spanned by $1,\ldots,\alpha^k$ and their translates by $\alpha^t$ intersect nontrivially for $k=\lfloor d/2\rfloor$, since both have dimension $k+1$. Hence $r_t\le\lfloor d/2\rfloor$. Also $r_t\ge1$ since a rational algebraic unit is a sign.

For independent fair bits $B_i$ and a finite set of nonnegative positions $S$, write

~~~math
    A(S)=-\ln\max_y\Pr\left(\sum_{i\in S} B_i\alpha^i=y\right),
             \qquad A_N=A(\{0,\ldots,N-1\}).
~~~

The logarithm of the number of distinct readings is at least $A(S)$. Adding independent bits can only increase this lower bound.

## A bound for consecutive powers

For all integers $N\ge d$ and $t\ge d/2$,

~~~math
           \boxed{\displaystyle
               A_N\gg d\min\left\{\frac Nt,\frac d{r_t}\right\}.}    \tag{1}
~~~

The constant is absolute. For example, a displacement $t=O(d)$ with $r_t=O(d^2/N)$ gives an exponential bound in $N$.

Write $R=N/d$ and $V=R^{1/4}(\ln R)^{3/4}$ for large $R$. The [degree-uniform fourth-root bound](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives $A_N\gg d V$. If $A_N\le C d V$ along a sequence, (1) requires

~~~math
          r_t\ge c_C d/V
            \qquad(d/2\le t\le c_C N/V)                              \tag{2}
~~~

simultaneously, for some $c_C>0$. In particular, two intervals of length at most $c_C d/V$ with their starts separated by such a $t$ support no nonzero rational relation. Any single interval here has length at most $d$ for large $R$, and a relation using both would give a quotient of smaller degree. The same necessary condition applies if $`\ln|\mathop{\mathrm{supp}}(\sum_{i<N}B_i\alpha^i)|\le C d V`$.

There is also a determinant consequence. Let $F$ be a monic integer polynomial of degree $D$ with $F(\alpha)=0$, and let $T_F(N)$ be the Euclidean volume of the coefficient vectors of $F,XF,\ldots,X^{N-1}F$. These are $N$ independent integral relations at width $N+D$. The [projected cube bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) gives

~~~math
             A_N\le A_{N+D}\le D\ln 2+2\ln T_F(N).
~~~

Thus (2) holds, with a change of $c_C$, whenever $D+\ln T_F(N)\le C d V$.

## Recovering successive blocks

It suffices for (1) to treat reciprocal $P$. Indeed for a nonreciprocal minimal polynomial [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) gives $M(P)\ge\theta$, where $\theta>1$ is the real root of $X^3-X-1$. The [finite binary atom inequality](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) then gives $`A_N\ge c_* N`$ with $`c_*=I(\ln\theta)>0`$. In fact for every monic integer polynomial with unit constant term and Mahler measure at least $\theta$, a fixed residue of a length-$`w`$ fair binary word has probability at most $`e^{-c_*w}`$.

Suppose now $P$ is reciprocal and $r=r_t<d/2$ with $t\ge d/2$. Take a minimizing pair $f,g$, clearing denominators and cancelling common factors. Applying the involution $\alpha\mapsto\alpha^{-1}$ and multiplying gives

~~~math
                    f(X)f(X^{-1})=g(X)g(X^{-1}).                       \tag{3}
~~~

Indeed the difference after multiplication by $X^r$ vanishes at $\alpha$ and has degree at most $2r<d$. This is the [two-interval autocorrelation argument](../2026-12-11/what-an-actual-binary-collision-in-two-short-intervals-forces.md#the-quotient-determined-by-a-pair-of-intervals) applied to rational coefficients.

The polynomial $f$ has a nonconstant irreducible factor other than $X$. Otherwise (3) makes both polynomials monomials, since the Laurent product of a polynomial with at least two terms has a nonzero coefficient at its largest positive exponent. The ratio would be $\pm X^b$ with $|b|\le r<t$, contradicting nontorsion. Any irreducible factor of $f$ other than $X$ must be nonreciprocal, since otherwise (3) would give the same factor in $g$.

Choose one such factor $Q$ in primitive integer form. A given class of binary words of length $w$ modulo $Q$ over $\mathbb Q[X]$ has at most $`2^w e^{-c_*w}`$ members. If either extreme coefficient of $Q$ has modulus greater than one, each class contains at most one word. Indeed by Gauss's lemma a nonzero signed difference divisible by $Q$ would have its leading and lowest nonzero coefficients divisible by the respective extreme coefficients. Otherwise normalize $Q$ to be monic and use Smyth and the finite atom inequality as above.

For any positive integers $w,J$ with $w\le t$ and $w+(J-1)r\le d$, put

~~~math
        S=\bigcup_{j=0}^{J-1}\{jt,\ldots,jt+w-1\}.
~~~

Then

~~~math
                 A(S)\ge (J-1)c_*w+w\ln 2.                           \tag{4}
~~~

Represent a word on these disjoint blocks by polynomials $B_j(X)$ of degree below $w$. After multiplication by $f(\alpha)^{J-1}$ its reading is the evaluation at $\alpha$ of the polynomial

~~~math
                     \sum_{j=0}^{J-1} B_j(X)g(X)^j f(X)^{J-1-j}.
~~~

Its degree is below $d$, so the reading determines this polynomial exactly. Reducing modulo $Q$ leaves only the term $B_{J-1}g^{J-1}$. As $g$ is invertible modulo $Q$, the residue of the last block is determined. For each of the at most $`2^we^{-c_*w}`$ possible last blocks, subtract its entire term and divide by $f$. The same argument applies again with one fewer block. The final block $B_0$ is determined exactly. This proves (4) by counting the possible words in a single fiber. In the case of an extreme coefficient of $Q$ of modulus greater than one, all $Jw$ bits are recovered uniquely.

Take $w=\lfloor d/2\rfloor$ and

~~~math
    J=1+\min\left\{
            \left\lfloor\frac{d-w}{r}\right\rfloor,
            \left\lfloor\frac{N-w}{t}\right\rfloor\right\}.
~~~

The blocks lie within the first $N$ positions, and $J\ge\frac12\min(d/r,N/t)$. This proves (1) when $r<d/2$. If $r=d/2$, the first $d$ positions alone give $d\ln2$, sufficient for (1).

## A test by integer minors

The same quantity $r_t$ can be detected by the displacement of two blocks under multiplication by $\alpha^t$. Let $C$ be the matrix of multiplication by $\alpha$ in the power basis, acting on coefficient columns. Define

~~~math
          L(t)=\sum_{j=1}^d\ln^+\sigma_j(C^t),
           \qquad H=\ln M(P),
~~~

using singular values. If $H>0$ is sufficiently small then for every $t\ge1$,

~~~math
                   \boxed{\displaystyle L(t)\gg r_t H^{-1/3}.}       \tag{5}
~~~

To prove this put $k=r_t$ and take any coprime minimizing pair $f,g$. Let $R_i$ be the remainder of $X^{t+i}$ modulo $P$. Consider the $d-k$ polynomials

~~~math
                   X^k R_i-R_{i+k}\qquad(0\le i\lt d-k).
~~~

All are integer multiples of $P$ of degree below $d+k$. They span a space of dimension exactly $k$. In fact a linear combination with coefficient polynomial $b$ of degree below $d-k$ vanishes precisely when $a=X^t b\bmod P$ also has degree below $d-k$, since the combination is $X^k a$ minus its remainder. Then $fa-gb$ has degree below $d$ and vanishes at $\alpha$. Thus $b=fu$, $a=gu$, with $\deg u<d-2k$ by coprimality and the definition of $k$. Conversely all these choices work, giving kernel dimension $d-2k$, also when it is zero.

Choose $k$ independent columns from the display. Their volume is at least $T_P(k)$, the volume of the first $k$ coefficient shifts of $P$, by the nonzero integral determinant of their cofactors. By multilinearity of the exterior product their volume is at most $2^k e^{2L(t)}$. Indeed each term is a product in the exterior algebra of two groups of columns of $C^t$, one group shifted up by $k$ places. Each group has volume at most $e^{L(t)}$ by the singular value bound, and the joint volume is at most the product.

Finally $\ln T_P(k)\ge(k/d)\ln T_P(d)$ because each successive orthogonal length is at most the preceding one by shifting a best approximation by one place. The [angular energy estimate](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#two-comparisons-for-the-energy) gives $\ln T_P(d)\gg dH^{-1/3}$. Explicitly the excess at $\lceil dH^{-9}\rceil$ is $\gg dH^{-1/3}\ln(1/H)$, the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) reduces to a large fixed multiple of $d$ at cost $O(\ln(1/H))$, and subadditivity of the log volumes reduces to $d$ at constant cost. Taking logs in the two volume bounds proves (5).

For $1\le t\le d/2$ we have $r_t=t$. Indeed $f=1,g=X^t$ give $r_t\le t$, while any smaller pair would give a nonzero $X^tf-g$ of degree below $d$ vanishing at $\alpha$. Moreover $L$ extends to an even subadditive function on the integers by unimodularity of $C$ and the operator norms of its exterior powers. Thus each interval of $\lfloor d/2\rfloor+1$ consecutive integers contains at most $1+O(\epsilon d)$ shifts with $L(t)\le\epsilon dH^{-1/3}$. Two such shifts must differ by $O(\epsilon d)$ by (5). This constraint and the binary bound do not establish a uniform gap.
