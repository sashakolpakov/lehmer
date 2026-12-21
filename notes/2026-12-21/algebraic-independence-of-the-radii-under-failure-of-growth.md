# Algebraic independence of the radii under failure of growth

## A recurrence with an allowed error

Use the [finite rational averages with independent copies](the-curvature-at-the-square-from-two-rational-collision-counts.md#an-exact-formula-with-finitely-many-independent-copies) at $d=1$. To display the order index, put

~~~math
       c_k(N)=1+\mathbb E_p\sum_x\sum_{b=1}^N
          2^{-\lceil N/b\rceil} U^{b(k^2-1)} R(W^b),
       \qquad C_k(z)=\sum_{N\ge1}c_k(N)z^N .
~~~

Here $p$ has $kN$ bits and $\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2$. With independent fair binary polynomials $f,g$ starting at degree zero, $U$ is the probability of equality at $x$ at length $N$ and $W$ is the probability of equality modulo $(T-x)^k$ at length $kN$. The rational waiting time is

~~~math
          R(w)=\mathbb E\frac1{w+(1-w)2^{-L}},
~~~

where $L$ counts distinct labels before the first repeat among uniform independent samples from $k^2N$ labels, capped at $kN$.

**Theorem.** Uniform exponential growth of ordinary binary subset sums is equivalent to the following statement. For some finite nonempty set $S$ of sufficiently large orders there are polynomials $p_{k,i}\in\overline{\mathbb Q}[X]$, not all zero, with $0\le i\le m$ for a fixed $m$, such that

~~~math
     \boxed{\displaystyle
       \limsup_{N\to\infty}
        \left|\sum_{k\in S}\sum_{i=0}^m p_{k,i}(N)c_k(N+i)
               \right|^{1/N}\le1 .}                                  \tag{1}
~~~

One may replace $c_k(N)$ throughout by its integer part. No effective threshold on the order is required if the assertion is made for sets $S$ with arbitrarily large minimum. Proving even one such relation beyond the threshold remains open.

For the integer parts there is also a precise alternative for exact recurrences. Under growth their generating functions are rational for all sufficiently large $k$. Under failure, for any finite set of sufficiently large distinct orders their generating functions and **all** their derivatives are linearly independent over $\mathbb C(z)$. The same independence holds for the original $C_k$ under failure. In particular none of those series would be D-finite, meaning that no nonzero linear differential operator with polynomial coefficients annihilates it.

## Computing the radii

If growth holds, the [large ordinary rate estimate](the-curvature-at-the-square-from-two-rational-collision-counts.md#upper-bounds-for-every-prime) gives $c_k(N)=1+O_k(e^{-c_k' N})$ for every sufficiently large fixed $k$, with $c_k'>0$. Thus $C_k$ has radius one and is the sum of $z/(1-z)$ and a function analytic past the closed disk. The integer parts are eventually one. The first difference of either sequence satisfies (1).

If growth fails, [formula (5)](the-curvature-at-the-square-from-two-rational-collision-counts.md#an-exact-formula-with-finitely-many-independent-copies) and the root test give, for each sufficiently large $k$,

~~~math
        \rho_k=\mathop{\mathrm{rad}} C_k
          =\frac12\exp\big(k^2(1-2^{-1/k^2})\big)<1 .                 \tag{2}
~~~

Indeed the normalized log has limit $k^2(e^{-v}+v-1)>0$ with $v=(\ln2)/k^2$. Rounding down changes the generating function by a series analytic on the open unit disk, so preserves this radius.

These radii are algebraically independent. For any finite set of distinct orders $k>1$ take $D$ to be the least common multiple of their squares, and $t=2^{1/D}$. The polynomial $X^D-2$ is Eisenstein at two. The algebraic numbers

~~~math
             \alpha_k=k^2(1-2^{-1/k^2})
                       =k^2(1-\tfrac12 t^{D-D/k^2})
~~~

are therefore linearly independent over $\mathbb Q$. Each has a distinct nonconstant power from the basis $1,t,\ldots,t^{D-1}$. By the [Lindemann–Weierstrass theorem](https://encyclopediaofmath.org/wiki/Lindemann%E2%80%93Weierstrass_theorem), the exponentials $\exp(\alpha_k)$ are algebraically independent. Equivalently, the monomials in them have distinct algebraic exponents and are linearly independent over the algebraic numbers. Dividing each by two preserves algebraic independence.

In particular, proving that even one radius is algebraic beyond the threshold would suffice. This arithmetic conclusion uses the particular finite waiting rule in (2) through its computed rate. It does not assert transcendence for the unmodified collision comparison.

## Why subexponential errors are allowed

Suppose growth fails. Each $C_k$ is singular at the positive real point $\rho_k$. To recall the elementary argument, if it were regular there, every derivative from the left would have a finite limit there, given by the coefficient sum by nonnegativity. Expanding in a Taylor series about $\rho_k$ at a point slightly to its right and interchanging the nonnegative sums would give convergence of the original series beyond its radius.

Write $`\vartheta=z\,d/dz`$. If (1) holds, summing it as a generating series for the residual and multiplying by $z^m$ shows that

~~~math
            \sum_{k\in S}D_k C_k
                 \quad\text{extends analytically to }|z|<1,\qquad
            D_k=\sum_{i=0}^m z^{m-i}p_{k,i}(\vartheta-i).
~~~

The finitely many initial coefficients contribute only a polynomial. If any $p_{k,i}$ at order $k$ is nonzero, then $D_k$ is a nonzero differential operator, as is seen by applying it to $z^l$ for large integers $l$. Different shifts give different output degrees.

Choose the smallest radius among the orders with nonzero operators. It is attained at a unique $k$. All other terms are analytic near $\rho_k$, so $D_k C_k$ extends analytically across this point. The leading coefficient of $D_k$ is a nonzero polynomial over the algebraic numbers. It cannot vanish at the transcendental point $\rho_k$. A solution of a linear differential equation with analytic forcing extends across an [ordinary point of the equation](https://algo.inria.fr/flajolet/Publications/book.pdf#page=535), by local analytic existence and uniqueness. For an operator of order zero this is just division. Thus $C_k$ extends as well, a contradiction.

This proof works unchanged for the integer parts. Finally, any exact linear dependence among finitely many derivatives over $\mathbb C(z)$ gives one with rational polynomial coefficients. Clear denominators and fix all the degrees and orders of differentiation. Equating coefficients gives homogeneous equations with rational rows in finitely many unknowns, so a finite set of rows spans the row space and a nonzero complex solution implies a nonzero rational one. The same smallest-radius argument excludes this relation. The reduction to algebraic coefficients here uses exact vanishing. For (1) the algebraic coefficients are part of the hypothesis.

For the extension to **nonlinear** polynomial relations and arbitrary complex coefficients with the same allowed error, see [the differential equation argument at the smallest radius](one-ordinary-collision-series-and-a-local-differential-equation.md#simultaneous-nonlinear-independence-at-different-orders).
