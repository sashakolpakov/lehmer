# One ordinary collision series and a local differential equation

## A test without a higher collision order

For each $n\ge2$ use the $n$-bit primes $p$ and the nonzero residues $x$ of multiplicative order at least $n$. Put

~~~math
 \begin{aligned}
     U_n(p,x)
       &=4^{-n}\#\left\{a,b\in\{0,1\}^n:
                      \sum_{i=0}^{n-1}(a_i-b_i)x^i=0\bmod p\right\},
     \\ a_n&=\mathbb E_p\sum_x U_n(p,x)^2,\qquad
     A(z)=\sum_{n\ge2}a_n z^n .
 \end{aligned}
~~~

The coefficient uses two independent ordinary equalities at the same multiplier. There is no change of alphabet, weight on the positions or auxiliary stopping rule.

**Theorem.** Uniform exponential growth of ordinary binary subset sums is equivalent to the existence of an integer $r\ge0$ and a nonzero polynomial

~~~math
                    Q(z,Y_0,\ldots,Y_r)
~~~

in the $Y_i$ with coefficients analytic in a neighborhood of $z=1$, such that

~~~math
                 Q(z,A(z),A'(z),\ldots,A^{(r)}(z))=0                 \tag{1}
~~~

on a real interval immediately to the left of one. It suffices for every left derivative of the expression in (1) to vanish at one. All these derivatives exist unconditionally.

In particular it would suffice to find a single nonconstant polynomial in $A,A',\ldots,A^{(r)}$ with polynomial coefficients in $z$ whose coefficients of $z^n$ are exponentially small. This allows a nonlinear recurrence with convolutions, complex constants and an exponentially small error. Proving such an identity or estimate is open.

## Unconditional smoothness

A nonzero difference polynomial has at most $n-1$ roots modulo $p$ since its coefficients are $0,\pm1$ and its degree is less than $n$. The identical pairs have probability $2^{-n}$. Consequently at every prime

~~~math
               \sum_x U_n(p,x)\le n-1+(p-1)2^{-n}\le n .
~~~

The ordinary collision probability is bounded by the largest atom. The [prime-cycle estimate (2)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#statements-for-a-prime-cycle) and the [degree estimate (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) thus give, uniformly for large $n$,

~~~math
                 a_n\le n\exp\left(-c n
                          \left(\frac{\ln\ln n}{\ln n}\right)^3\right).
                                                                         \tag{2}
~~~

In particular the Taylor coefficients at the boundary satisfy

~~~math
       \left(\frac{A^{(m)}(1)}{m!}\right)^{1/m}
                         \ll(\ln m/\ln\ln m)^3.                       \tag{3}
~~~

Indeed sum $\binom nm a_n$ up to $m^2$ using a geometric bound $\exp(-c' n(\ln\ln m/\ln m)^3)$ and the binomial series. Beyond $m^2$ even $n^{m+1}$ is absorbed with $\exp(-\sqrt n)$ left over. This is the [derivative estimate](convergence-at-the-exact-square-after-averaging-collision-orders.md#a-tauberian-test-using-any-subsequence-of-derivatives) with the third power in the exponent.

## From a formal identity to a positive radius gain

Uniform growth gives $U_n(p,x)\le e^{-c n}$ by the [comparison of binary support and peak probability (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Therefore $a_n\le n e^{-c n}$ and $A$ extends analytically to a larger disk. This gives (1) immediately, taking the local analytic function itself for the constant coefficient with reversed sign.

Conversely suppose growth fails. There are nontorsion algebraic units of arbitrarily small positive log Mahler measure $H$ by the [ordinary growth criterion](the-number-of-ordinary-collisions-needed-for-convergence.md#why-one-fewer-collision-would-suffice). Fix such a unit of degree $d$ with $H<1/4$. For a positive proportion of the primes at every sufficiently large bit length it has a [reduction of order greater than the square root](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction). For this multiplier the support is at most $(6n)^d e^{nH}$ by the [embedding count](a-common-spacing-for-the-counts-at-powers-of-one-multiplier.md#reading-a-small-unit-at-the-full-length) and reduction. Cauchy–Schwarz gives $U_n\ge(6n)^{-d}e^{-nH}$. Thus $\liminf a_n^{1/n}\ge e^{-2H}$. Letting $H\downarrow0$ and using (2) shows that the roots tend to one.

It follows that the formal series

~~~math
                    \widehat A(w)=\sum_{m\ge0}
                             \frac{A^{(m)}(1)}{m!}w^m
~~~

has zero radius. Otherwise at some $w>0$ summing its nonnegative terms by the binomial theorem would give convergence of $A(1+w)$. But by (3) it is Gevrey of every positive order. Explicitly, for every $\epsilon>0$ its coefficients are bounded by $C_\epsilon^{m+1}(m!)^\epsilon$.

Use [Sibuya's exact Gevrey order theorem, stated by J.-P. Ramis on page 42](https://www.cmls.polytechnique.fr/xups/xups91.pdf#page=43). A formal power series solving a nontrivial analytic ordinary differential equation is convergent or has a strictly positive exact Gevrey order. In applying this to a polynomial relation one can choose a relation of least differential order, then of least degree in the highest derivative. Its derivative with respect to that variable does not vanish on the formal solution, by minimality in characteristic zero. Thus the linearization used in the theorem is nontrivial, even if its leading coefficient vanishes at the center.

Taking all left derivatives in (1) gives precisely such a formal equation for $\widehat A$, with analytic coefficients in $w=z-1$. Both alternatives have been excluded. Finally, an exponentially small residual as in the statement defines an analytic function in a larger disk, which can be subtracted from the constant coefficient of $Q$. This proves the criterion.

## Simultaneous nonlinear independence at different orders

Here is a strengthening of the [recurrence test for the radii](algebraic-independence-of-the-radii-under-failure-of-growth.md). Use either the series $C_k(z)$ defined there or, for each $k$, its version with coefficients rounded down. Under failure, for any finite set of distinct sufficiently large orders,

~~~math
                \{C_k^{(j)}: k\in S,\ j\ge0\}
~~~

is **algebraically independent over the field of meromorphic functions on the open unit disk**, as germs at the origin. In particular the residual in (1) of the recurrence test can be allowed for polynomial expressions in the series and their derivatives, with arbitrary complex coefficients, provided some nonconstant coefficient is nonzero after collecting the formal terms. Multiplication of series here means convolution of the coefficient sequences.

To prove this, the radii $\rho_k<1$ under failure are distinct by [formula (2)](algebraic-independence-of-the-radii-under-failure-of-growth.md#computing-the-radii). Distinctness alone also follows since $s(1-e^{-B/s})$ is strictly increasing for $s>0$ and $B=\ln 2$. Write $c_k(N)$ for the coefficient at length $N$. We need some control at the radius in addition to its exact value. The [upper estimate for the finite experiment](the-curvature-at-the-square-from-two-rational-collision-counts.md#upper-bounds-for-every-prime) gives

~~~math
              c_k(N)\rho_k^N\le
                        \exp\left(-c_k^* N
                         \left(\frac{\ln\ln N}{\ln N}\right)^3\right)
                                                                    \tag{4}
~~~

for some $`c_k^*>0`$ and all sufficiently large $N$. Indeed terms with $bt>2/k$ decay exponentially even before normalization. In the remaining terms the factor $\exp(-BN/(2b))$ was discarded in computing the rate. Here $1/b\ge kt/2$ and $t\gg(\ln\ln N/\ln N)^3$. After normalization by $\rho_k^N=\exp(-N G(1))$ we can keep this factor and absorb the sum over $b\le N$. The constant term one in the coefficient is also exponentially small after normalization. The same bound holds after rounding down.

Thus each $C_k$ has all derivatives at $\rho_k$ from the left. Its formal Taylor series there is divergent by nonnegativity, yet Gevrey of every positive order by applying (3) after rescaling the argument. By Sibuya's theorem it satisfies no nonzero polynomial differential equation with coefficients analytic at that point.

Suppose there is a polynomial relation, and choose one involving as few different orders as possible. Use the unique smallest radius among the orders present. View the relation as a polynomial in the derivatives for that order. Its coefficients are meromorphic near this radius since every other series has larger radius. Some nonconstant term has coefficient not identically zero there, by minimality and analytic continuation of meromorphic functions. Clear local poles by multiplying by a suitable power of $z-\rho_k$. The relation then gives an analytic ordinary differential equation on the left of the radius, contradicting the preceding paragraph.

Consequently, a single nonlinear polynomial expression with complex constant or polynomial coefficients involving these generating functions and derivatives, whose resulting series has radius at least one, would imply uniform growth. This implication even allows subexponential coefficient errors. Under growth the series themselves have radius one, so the criterion is an equivalence.
