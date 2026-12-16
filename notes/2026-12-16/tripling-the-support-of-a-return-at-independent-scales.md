# Tripling the support of a return at independent scales

At a prime $p$, write $n=\lceil\log_2p\rceil$ and take $x\in\mathbb F_p^\times$ of order at least $n$. Let $Y_n(x)$ count the ordinary binary subset sums of $1,x,\ldots,x^{n-1}$, and put $g=\ln Y_n(x)/n$. We give a test at every sufficiently large prime. Both the positions and the number of tests may depend on $p,x$.

Use any nonempty finite list of integer polynomials $R_i$ with $R_i(x)=0$, each with exponent span at most $An$ for fixed $A$ and coefficient one-norm at most $J$. Remove initial monomials and suppose that, over $\mathbb F_2$, their parities have the form

~~~math
        \overline R_i=F_i B_i,\qquad
        B_i(T)=\prod_{h\in I_i}(1+T^{3^h}+T^{2\cdot3^h}),
        \qquad I_i\subseteq\mathbb Z_{\ge0}.
~~~

Each $I_i$ is finite, with no repeated index. Each base mask $F_i$ is nonzero. One factor gives three translated copies of the base mask, with overlaps counted modulo two. Consecutive factors with indices $a,\ldots,a+b-1$ give $3^b$ copies spaced by $3^a$. The indices and the signs in the copies can differ between tests. Write $G=\gcd_i F_i$ over $\mathbb F_2$, and $q=\deg G$.

* For fixed $J$ and bounded $q$, the tests imply $Y_n(x)\ge\exp(c n)$, with $c>0$ depending only on $A,J$ and the bound on $q$. For fixed $J$ and $q\to\infty$, $g\ge(9/4-o(1))(\ln\ln q/\ln q)^3$.
* There is a separate criterion independent of $q$. Suppose the symmetric difference of some translated base masks is an entire interval of length $3^b$, with $b\ge0$. For $A=1$ and $J\le2^{16}$ this implies $Y_n(x)>e^{n/55}$. In particular the base masks can be an arbitrary partition of that interval. Neither its length nor the number of parts enters the constant.
* For this interval criterion with fixed $A$ and unbounded $J$, along $J\to\infty$ one still has

  ~~~math
             g\ge (\ln2-o(1))\frac{\ln\ln J}{\ln J}.                 \tag{1}
  ~~~

  For signed words of span at most $An$, $J\le An+1$, so this gives a lower bound of order $\ln\ln n/\ln n$ even with arbitrary signs throughout arbitrarily dense masks. If all the words have bounded norm after applying one first difference, the positive constant bound for fixed cost applies again, as explained below.

## What survives after removing the repeated copies

The all-prime inverse, at small enough $g$, supplies a single monic irreducible polynomial $P$ of a nontorsion unit with $P(x)=0$ modulo $p$. Write $d=\deg P$, $H=\ln M(P)$ and $v=\ln(1/g)$. Along $g\to0$ it gives

~~~math
  H\le g+O(e^{-c/g}),\qquad d/n\le(1+o(1))g/v .
~~~

If $P\nmid R_i$, evaluation on the conjugates of its root gives $\ln p\le d\ln J+AnH$. The integer resultant is nonzero and divisible by $p$, and the absolute value of a trimmed word at $z$ is at most $J\max(1,|z|)^{An}$. In particular along $g\to0$ all words of fixed cost lift simultaneously, regardless of their number. [All-prime inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Suppose they all lift. Set $L=\operatorname{lcm}_i B_i$ and $U=\deg\gcd(\overline P,L)$. Since $\overline P\mid B_i F_i$ for every $i$,

~~~math
                 \frac{\overline P}{\gcd(\overline P,L)}\mid G .       \tag{2}
~~~

The factors of $L$ are distinct cyclotomic polynomials $\Phi_{3^{h+1}}$. Each is irreducible modulo two since the order of two modulo $3^a$ is $2\cdot3^{a-1}$, by $v_3(4^j-1)=1+v_3(j)$. When $U>0$, let $r$ be the largest root order captured by this gcd. It captures all $2r/3$ primitive roots of that order, so $r\le3U/2$. Every one of the $U$ roots is killed by $T^r-1$.

In fact, $U/d\ll H\ln(2/H)$ as $H\to0$, uniformly over all the repetitions. To check this put $\eta=U/d>0$. For $b\ge2$ use $V_b(T)=\prod_{j=1}^{b-1}(1-T^j)^{b-j}$. Hadamard on the Vandermonde of $1,T,\ldots,T^{b-1}$ gives $\|V_b\|_\infty\le b^{b/2}$ on the circle. For a root $\alpha$ of $P$, $N(1-\alpha^{rj})$ is nonzero and divisible by $2^U$ by the modular kernel dimension. Applying the two bounds to $V_b(\alpha^r)$ gives

~~~math
         H\ge\frac{3d}{r(b+1)}
                    \left(\eta\ln2-\frac{\ln b}{b-1}\right).
~~~

Choose $b\asymp\eta^{-1}\ln(2/\eta)$ with a sufficiently large absolute constant. Using $r\le3\eta d/2$ gives $H\gg\eta/\ln(2/\eta)$ and the claimed inversion. [Partial-period Vandermonde estimate](../2026-12-14/shortening-odd-prime-power-periods-in-signed-relations.md)

It follows from (2) that $q\ge (1-O(H\ln(2/H)))d$. At bounded $q$, a sequence with $g\to0$ would therefore have bounded degree and measure tending to one, contradicting finiteness of bounded-degree unit polynomials of bounded measure. At growing $q$, combine $d\le(1+o(1))q$ with Louboutin's degree bound on $H$ and the displayed bound on $g$. If $g$ stays bounded away from zero, the claimed asymptotic is immediate. [Louboutin's degree bound, Smyth §4.2](https://arxiv.org/pdf/math/0701397#page=5)

## An entire interval from arbitrarily many base masks

For the second criterion the translations give, up to a monomial, $S=1+T+\cdots+T^{3^b-1}$ in the ideal generated by the $F_i$. Since $P$ has unit constant coefficient, (2) yields $\overline P\mid LS$. Both $L$ and $S$ have only simple roots of positive three-power order. Every root of $\overline P$ occurs with multiplicity at most two. If $LS=1$ this is already impossible. Otherwise, when there is a root of $\overline P$, let $r$ be its largest root order. Irreducibility of the corresponding cyclotomic factor gives $r\le3d/2$. Thus $\overline P\mid T^{2r}-1$ with $k=2r\le3d$.

One obtains the native gap $H\ge(\ln2)/6$. Indeed multiplication by $\alpha^k$ on $\mathbb Z[\alpha]$ is the identity modulo two. Both $\alpha^k-1$ and $\alpha^k+1$ belong to $2\mathbb Z[\alpha]$, and their nonzero product gives $4^d\le |N(\alpha^{2k}-1)|\le2^d e^{2kH}$. For fixed $A,J$ the earlier resultant bound excludes $g\to0$. For the stated numerical test, $g\le1/55$ would give $H<3/160$ and $d\le(\ln p)/12$. The log of every nonzero tested resultant is at most $d\cdot16\ln2+nH<\ln p$, so all tests lift. The native gap now gives a contradiction. [Explicit all-prime inverse constants](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

For (1) it suffices to rule out $g\le(\ln2-\epsilon)\ln\ln J/\ln J$ as $J\to\infty$, for each $0<\epsilon<\ln2$. This hypothesis forces $g\to0$ and $v\ge(1-o(1))\ln\ln J$. The native gap precludes all tests lifting. An unlifted test would give $\ln p/n\le(d/n)\ln J+AH\le\ln2-\epsilon+o(1)$, contradicting $\ln p/n\to\ln2$.

The same proofs allow any common integral first-difference filter $T-1$ with the budget imposed on $(T-1)R_i$. In the interval argument this introduces just the single extra root of order one in $(T+1)LS$, with no increase at the other roots. One can still take $k\le3d$, also when the only root is one. In (2) the filter costs at most one additional degree. Thus boundedly many sign changes in each of several long dense masks can be tested at fixed cost whenever the actual first-difference one-norms are bounded.

## Three odd coefficients at arbitrary spacings

There is a complementary observation even when the three positions are unrelated to powers of three. Take any number of returns of span at most $n$ and one-norm at most $2^{16}$, each with exactly three odd coefficients. If $g\le1/55$, there is **one** integer $t\ge0$ such that for every triple of odd positions $a,b,c$ in the list,

~~~math
                  v_3(a-b)=v_3(a-c)=v_3(b-c)=t .                       \tag{3}
~~~

Indeed all returns lift to the same reciprocal $P$, which is reciprocal by Smyth's bound at $H<3/160$. Fix a root $z$ of $\overline P$ and put $u=z^a$, $v=z^b$, $w=z^c$. Reciprocity gives $u+v+w=0$ and $u^{-1}+v^{-1}+w^{-1}=0$. Hence their cubic polynomial is $T^3-uvw$. Its three roots are distinct in characteristic two and every pairwise ratio has order exactly three. Thus (3) holds with $t=v_3(\operatorname{ord}z)-1$ for every tested triple. In particular one unbalanced triple or two triples at different scales gives $Y_n(x)>e^{n/55}$, with arbitrary even terms in the tests.

These criteria do not require finding the inverse polynomial. Whether every eligible multiplier admits enough of the indicated returns for a uniform positive exponent is open.
