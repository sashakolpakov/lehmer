# A cubic modular equation at any fixed growth threshold

Fix a real number $t>1$. Let $G_m$ be the minimum of $2^{\deg P}\|P^{[m]}\|_1$ over minimal polynomials of nontorsion algebraic units. Here $P^{[m]}$ raises each root to the $m$th power with multiplicity, and the norm sums the absolute coefficients. Define

~~~math
 X_t(q)=q^{-1}\!\!\prod_{\substack{m\ge1,\ 3\nmid m\\G_m\ge t^m}}(1-q^m)^{12},
 \qquad \Phi(X,Y)=(X+Y)^3-XY(X+27)(Y+27).
~~~

**Every nontorsion unit has Mahler measure at least $t$ if and only if**

~~~math
                    \Phi(X_t(q),X_t(q^2))=0 \pmod 5 .
~~~

The identity is in the field of formal Laurent series over $\mathbb F_5$. If it fails, let $M$ be the first positive integer prime to three with $G_M<t^M$. Over the integers the first term of the defect is exactly $-24q^{M-6}$. The same test works at one argument in $\mathbb Q_5$, with

~~~math
                v_5\!\left(\Phi(X_t(5),X_t(25))\right)=M-6
~~~

when there is a first failure and value $+\infty$ otherwise. Thus an identity at **one fixed rational threshold** $t>1$ would prove a positive uniform gap. Taking $t$ equal to the degree-ten benchmark tests the stronger assertion that it is optimal.

This product uses the scores at ordinary widths and a chosen threshold. The original series of minimum-score parities has its own level-31 modular equation. [Equation for the original score parities](a-symmetric-modular-equation-for-the-first-drop-product-and-its-square-argument.md)

## The level-three identity

Write

~~~math
 X_0(q)=q^{-1}\prod_{3\nmid m}(1-q^m)^{12}
       =\left(\frac{\eta(z)}{\eta(3z)}\right)^{12},\qquad q=e^{2\pi i z}.
~~~

Here and below Euler products use positive indices. This is a coordinate on $X_0(3)$. The eta quotient is a modular unit, its unique pole is simple at infinity, and it vanishes at the other cusp by eta inversion. The two degeneracy maps from $X_0(6)$ to $X_0(3)$ have degree three. Their coordinates are $X=X_0(q)$ and $Y=X_0(q^2)$. The three values over $X$ are $X_0(q^2),X_0(q^{1/2}),X_0(-q^{1/2})$, from the three cyclic order-two quotients. They are distinct from their leading terms. These are the usual genus-zero modular equations in Hauptmodul coordinates. [Maier, *On Rationally Parametrized Modular Equations*](https://arxiv.org/abs/math/0611041)

The monic equation in $Y$ has polynomial coefficients in $X$. The displayed branches show that the poles of $Y$ are above $X=\infty$: a degree-two isogeny preserves whether the order-three subgroup at a cusp is multiplicative. Equivalently the cusps with denominator divisible by three map to infinity under both degeneracy maps. Isogeny duality interchanges the two coordinates, so the irreducible equation is symmetric. Its constant term in $Y$ is $X^3$. Indeed the product of the three branches is $-X^3$, by pairing the factors at opposite square roots and using that $3\nmid m$ is invariant under doubling. The sign comes from the leading monomials. A symmetric equation monic in both coordinates must therefore have the form

~~~math
    X^3+Y^3+A X^2Y^2+BXY(X+Y)+CXY=0 .
~~~

The expansion $X_0(q)=q^{-1}-12+54q-76q^2+O(q^3)$ follows by multiplying the first two Euler factors. The sum of the three branches is $q^{-2}+O(1)$ with zero coefficient at $q^{-1}$. Its negative is $AX^2+BX$, giving $A=-1$ and $B=-24$. The sum of their pairwise products is $-24q^{-2}-153q^{-1}+O(1)$. The two square-root branches sum to $-24-152q+O(q^2)$ and have product $-q^{-1}+O(1)$. Equating this pairwise sum to $-24X^2+CX$ gives $C=-729$. This is the polynomial $\Phi$ above.

## The first missing factor

For every $P$ of degree $d$ the coefficient norm satisfies

~~~math
      M(P)^m\le \|P^{[m]}\|_1\le 2^d M(P)^m .
~~~

Thus if every unit has measure at least $t$, all the eligible factors occur and $X_t=X_0$. If a fixed $P$ has measure below $t$, then $G_m\le 4^d M(P)^m<t^m$ at every sufficiently large $m$. This proves finiteness of the product after its leading monomial in this case. [Graeffe scores and measure comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

For any selection of factors with first omission $M$ one has $X_t(q)/X_0(q)=1+12q^M+O(q^{M+1})$. The corresponding relative error at $q^2$ starts at $2M$. Only $Y^3$ and $-X^2Y^2$ in $\Phi$ start at $q^{-6}$, and only the latter changes at relative order $M$. All the other monomials start later. Subtracting the benchmark identity proves

~~~math
                \Phi(X_t(q),X_t(q^2))=-24q^{M-6}+O(q^{M-5}).
~~~

Every coefficient is integral and $5\nmid24$. Substitution of $q=5$ converges in $\mathbb Q_5$ and gives the claimed valuation. The identity over $\mathbb F_5$ and its single-value version therefore have exactly the same implications.

## How close to a reversible equation suffices

There is also a criterion allowing the equation itself to change with the precision. Work in characteristic zero. Set $u(q)=1/X_t(q)=q+O(q^2)$. For $N\ge1$, let $h_N$ be the least $h$ admitting an irreducible polynomial over $\mathbb C$, of equal degree $h$ in its two variables, whose value at $u(q),u(q^2)$ vanishes to order greater than $N$. At the benchmark $h_N\le3$ for every $N$ by the reciprocal form of $\Phi$. The following bounds hold if a unit of measure below $t$ exists. Put $A=\sum_{3\nmid m,\ G_m\ge t^m}m$ and $d=\max(1,12A)$. Then

~~~math
                         \frac{N}{3d}<h_N\le N+1 .
~~~

In fact $u$ is rational of degree $d$ in this branch. For $K=\mathbb C(u(q),u(q^2))$ put $e=[\mathbb C(q):K]$. The irreducible relation for the two coordinates has degrees $2d/e$ in its first variable and $d/e$ in its second by the tower formula. Every irreducible equal-degree polynomial consequently gives a nonzero result on substitution. Clearing the two denominators in bidegree $(h,h)$ produces a numerator of degree at most $3dh$, and the denominators of $u(q)$ and $u(q^2)$ are units at zero. This proves the lower bound. For the upper bound set $h=N+1$ and take $X^h+Y^h+X^hY^h$. Its value has order $h$. It is irreducible since inversion in both variables gives the smooth irreducible Fermat curve $1+X^h+Y^h=0$ on the torus, and neither coordinate divides the polynomial.

Consequently $\liminf h_N/N=0$ suffices for the bound at the chosen $t$. The same proof gives this sublinear-degree criterion for the original level-31 parity product, using its irreducible relation of bidegree $(15,15)$ at the benchmark and its rational finite-product alternative. In that normalization $u$ starts at $q^5$, so the upper bound from the same Fermat curves is even smaller. Irreducibility matters since multiplying an asymmetric relation by its transpose gives a symmetric equation for free.

The modular curve supplies the identity when all factors occur. A proof for the unrestricted minima requires an arithmetic reason for the identity at a fixed $t>1$, or for sublinear degrees along unbounded precisions at that same threshold. Allowing $t$ to approach one as the precision increases permits agreement on any prescribed finite prefix.

## The same equation directly in a prime cycle

For a prime $p$, $x\in\mathbb F_p^\times$ and $0<\delta<1$, let $Y_m(x)$ count the distinct subset sums of $1,x,\ldots,x^{m-1}$. In the definition of $X_t$ replace the condition $G_m\ge t^m$ by $Y_m(x)<p^\delta$, and call the resulting series $V$. If $w$ is the first width reaching $p^\delta$, the first missing eligible factor has index $M=w+\mathbf1_{3\mid w}$. Indeed $Y_m$ is nondecreasing, and $w$ exists since sufficiently many full multiplicative periods supply at least $p-1$ copies of $1$. The defect formula gives

~~~math
         v_5\bigl(\Phi(V(5),V(25))\bigr)=w+\mathbf1_{3\mid w}-6 .
~~~

For any specified family of prime-field multipliers, uniform exponential subset-sum growth at $n=\lceil\log_2p\rceil$ is equivalent to an $O(\log p)$ upper bound on this valuation for some fixed $\delta>0$. One direction follows by taking a smaller $\delta$ than the given growth exponent expressed to base $p$. In the other, $w\le Cn$ yields $p^\delta\le Y_w\le Y_n^{\lceil C\rceil}$ by cutting a word into consecutive blocks. Here the nonzero modular-equation defect measures a finite width. Estimating its valuation uniformly from the field arithmetic remains open.
