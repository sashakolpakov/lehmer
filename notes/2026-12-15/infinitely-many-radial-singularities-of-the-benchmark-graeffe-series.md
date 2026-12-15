# Infinitely many radial singularities of the benchmark Graeffe series

Let $`T_n=2^{10}L(P_0^{[n]})`$ be the benchmark integer score, where $`P_0`$ is the degree-ten Lehmer polynomial, $`P_0^{[n]}`$ raises its roots to the $`n`$th powers, and $`L`$ is the sum of absolute coefficients. Put $`\tau=M(P_0)`$. The circle $`|q|=1/\tau`$ contains a dense set of points $`q_0`$ at which the radial limit

~~~math
                  \lim_{r\uparrow1}(1-r)\sum_{n\ge1} T_n(rq_0)^n
~~~

exists and is nonzero. In particular the series cannot extend meromorphically to a neighborhood of this entire circle. In fact the circle is a natural boundary. The density proof uses a hypersurface on which an explicit four-variable function has a jump in its first derivative.

For the **unrestricted** integer scores $`G_n`$, if the benchmark attains the infimum of Mahler measures, then $`G_n=T_n`$ for every $`n\ge4096`$. Hence the same radial limits hold for the unrestricted series in this case. [The ordinary-width comparison and the definition of the scores](a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

## The leading coefficient norm as a function on a torus

The roots of the benchmark are $`\tau,\tau^{-1}`$ and four pairs $`z_j,z_j^{-1}`$ on the unit circle. The selected $`z_1,\ldots,z_4`$, one from each pair, are multiplicatively independent even modulo roots of unity. Indeed, for any $`j`$ an automorphism of the splitting field sends $`z_j`$ to $`\tau`$, by irreducibility. The preimages of both off-circle roots are exactly $`z_j`$ and its inverse. All other selected roots are sent to the unit circle. If $`\prod_j z_j^{v_j}`$ is a root of unity, taking absolute values after this automorphism gives $`\tau^{v_j}=1`$. This proves $`v_j=0`$ for each $`j`$.

Write $`z_j=e^{i\theta_j}`$ and define the continuous function

~~~math
 f(v)= L\left(\prod_{j=1}^4(X^2-2\cos(v_j)X+1)\right),
 \qquad v\in(\mathbb R/2\pi\mathbb Z)^4 .
~~~

Let $`Q_n`$ denote the polynomial inside $`L`$ at $`v=n\theta`$. Multiplying $`Q_n`$ by $`X^2-(\tau^n+\tau^{-n})X+1`$ gives $`P_0^{[n]}`$. After division by $`\tau^n`$ the product differs from $`-XQ_n`$ by $`\tau^{-n}(X^2+1)Q_n-\tau^{-2n}XQ_n`$. The norms $`L(Q_n)`$ are uniformly bounded. The triangle inequality therefore gives

~~~math
                    \tau^{-n}T_n=2^{10} f(n\theta)+O(\tau^{-n}).
~~~

In particular the series of $`T_n`$ has radius $`1/\tau`$, since $`f`$ is bounded above and is at least one.

The Fourier coefficients of $`f`$ have infinite support. In fact fix $`v_2=v_3=v_4=\pi/2`$. Then the polynomial in $`f`$ equals $`(X^2+1)^4-2\cos(v_1)X(X^2+1)^3`$. The even and odd powers have disjoint supports, giving $`f(v_1,\pi/2,\pi/2,\pi/2)=16+16|\cos(v_1)|`$. This slice is not differentiable at $`v_1=\pi/2`$. A continuous function with finite Fourier support would be a trigonometric polynomial, by Fourier uniqueness.

## Abel limits and consequences for the unrestricted series

For $`v\in\mathbb Z^4`$, write $`\widehat f(v)=\int f(t)e^{-iv\cdot t}\,dt`$ with normalized Haar measure on the torus. Independence gives the equidistribution of $`n\theta`$: every nonconstant exponential has limiting average zero by the geometric-sum formula, and trigonometric polynomials uniformly approximate continuous functions. Thus $`f(n\theta)e^{-in v\cdot\theta}`$ has Cesàro mean $`\widehat f(v)`$. Abel averaging has the same limit, by summation by parts. At $`q_v=\tau^{-1}e^{-iv\cdot\theta}`$ one obtains

~~~math
       \lim_{r\uparrow1}(1-r)\sum_{n\ge1}T_n(rq_v)^n=2^{10}\widehat f(v).
~~~

Distinct $`v`$ give distinct $`q_v`$ by independence. The nonzero limits give infinitely many points of radial divergence, each of which would have to be a pole of any meromorphic extension around the circle. A meromorphic function has only finitely many poles in a compact subset of its domain. Changing finitely many scores adds a polynomial and does not affect these limits.

## Why the singular points are dense

Let $`C_k(X_1,\ldots,X_4)`$ be the coefficient at exponent $`k`$ in the degree-eight polynomial defining $`f`$, with $`2\cos(t_j)`$ replaced by $`X_j+X_j^{-1}`$. Each $`C_k`$ is a nonzero Laurent polynomial: setting the four variables to one gives the coefficients of $`(X-1)^8`$. Its exponents in each variable range from at least $`-1`$ to at most $`1`$. In particular $`C_7=-L`$ for

~~~math
                      L(X)=\sum_{j=1}^4(X_j+X_j^{-1}).
~~~

This $`L`$ is irreducible in the complex Laurent ring. After multiplying by $`X_4`$, it is the monic quadratic $`X_4^2+S_3 X_4+1`$, where $`S_a=\sum_{j\le a}(X_j+X_j^{-1})`$. Its discriminant $`S_3^2-4`$ is not a square in $`\mathbb C(X_1,X_2,X_3)`$. As a rational function of $`X_3`$, its numerator has the two coprime squarefree factors $`X_3^2+(S_2\pm2)X_3+1`$ over $`\mathbb C(X_1,X_2)`$, and its denominator is $`X_3^2`$. Gauss's lemma and the unit constant term give irreducibility in the Laurent ring.

Work on a real smooth patch of $`L(e^{it})=0`$ around $`(\pi/2,\ldots,\pi/2)`$, with $`\partial_{t_4} L(e^{it})\ne0`$ throughout. For each integer $`m\ne0`$, none of the Laurent polynomials $`C_k(z_1^m X_1,\ldots,z_4^m X_4)`$ vanishes on an open subset of this patch. Indeed vanishing would imply divisibility by $`L`$: after clearing powers of $`X_4`$, the resultant in that variable vanishes on an open subset of the unit three-torus, since the projection onto the first three angles is open on the patch. A Laurent polynomial that vanishes there is identically zero, so there is a common factor over $`\mathbb C(X_1,X_2,X_3)`$ and the irreducibility argument applies. The width of the exponent support in each coordinate is additive under multiplication. The width of $`L`$ is two in every coordinate, so a Laurent quotient would be a scalar times a monomial. The exponent bounds on $`C_k`$ then force the monomial to be constant. But the translate of $`C_k`$ is invariant under $`X_i\mapsto z_i^{-2m}X_i^{-1}`$ for every $`i`$. The polynomial $`L`$ is not invariant, since $`z_i^{2m}\ne1`$.

These zero sets in the patch are closed and have empty interior. By the Baire category theorem there is a point $`t`$ of the patch at which all the functions $`f(t+m\theta)`$, viewed as functions of $`t`$, are differentiable for $`m\ne0`$. At $`m=0`$, the difference between right and left derivatives in the $`t_4`$ coordinate is strictly positive. The term $`|C_7|`$ contributes $`2|\partial_{t_4}L|>0`$ and each other absolute value contributes a nonnegative difference. The function $`f`$ is globally Lipschitz.

Suppose all $`v\cdot\theta`$ with $`\widehat f(v)\ne0`$, viewed modulo $`2\pi`$, miss a nonempty open arc. Choose a nonnegative smooth function $`w`$ supported in that arc with $`\widehat w(0)>0`$. Its Fourier coefficients are absolutely summable and the continuous function

~~~math
                        \sum_{m\in\mathbb Z}\widehat w(m) f(t+m\theta)
~~~

has all Fourier coefficients zero: its coefficient at $`v`$ is $`\widehat f(v) w(v\cdot\theta)`$. Hence this function vanishes identically. At the point just chosen, termwise right and left derivatives may be taken by dominated convergence, using the global Lipschitz bound. Their difference is $`\widehat w(0)`$ times the strictly positive derivative jump. This contradiction proves density of the frequencies, hence density of the points of nonzero radial Abel limit. Every open arc of the convergence circle thus contains a singularity.

## Consequences of a modular form or a differential equation

Let $`M_*`$ be the infimum over nontorsion units. The ordinary series of unrestricted scores has radius $`1/M_*`$. If $`M_*=1`$, it is holomorphic in the open unit disk and its coefficients grow faster than $`\exp(C\sqrt n)`$ for every fixed $`C`$. A finite-level meromorphic modular form representing it would therefore have no interior poles, and finite cusp poles give the incompatible coefficient bound $`O(n^A\exp(C\sqrt n))`$. If $`M_*=\tau`$, the radial singularities just proved already lie inside the open unit disk, where any such modular form would have to be meromorphic. Consequently a finite-level meromorphic modular realization of the raw series, allowing interior poles and finite poles at cusps, would imply $`1<M_*<\tau`$. No such realization is known. [Radius of the score series](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-integer-minimum-and-its-binary-relation) · [Coefficient-growth obstruction](a-theta-lift-of-the-first-dyadic-drop-and-its-modular-weight.md#the-generating-function-of-the-unmodified-integer-scores)

At any one prescribed point of the benchmark circle, for instance $`-1/\tau`$, the raw series admits a holomorphic continuation across that point exactly when a first drop exists. A smaller unit makes its convergence radius strictly larger than $`1/\tau`$. In the alternative, density of the singularities precludes continuation across every individual point.

The same strict inequalities would follow if the raw series were D-finite, meaning that it satisfies a nonzero linear differential equation with polynomial coefficients. Such a power series can have singularities in the finite plane only at zeros of the leading coefficient. At $`M_*=\tau`$ there would be infinitely many singularities by the benchmark theorem. At $`M_*=1`$ the integer series cannot be rational: a rational function of radius one has coefficients of at most polynomial growth, by partial fractions. The Pólya–Carlson theorem then makes the unit circle a natural boundary. Thus a polynomial-coefficient recurrence of fixed finite order for the unrestricted scores would likewise have arithmetic consequences in both directions. [The Pólya–Carlson theorem and its extensions](https://arxiv.org/abs/2206.00862)
