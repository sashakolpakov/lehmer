# What the cubic defect detects after powering

Consider reciprocal nontorsion units $\alpha$ with $H=\ln M(\alpha)\to0$. Assume that no quotient of two distinct conjugates is a root of unity. In particular every positive power preserves degree and $\ln M(\alpha^a)=aH$. For each power let $B_a$ be the Blaschke product with positive constant term and zeros the reciprocals of the expanding conjugates of $\alpha^a$. With $c_j(a)$ the coefficients after dividing by the constant term, put

~~~math
           R(a)=\frac{\sum_{j\ge1}c_j(a)^4}{4(aH)^3}.
~~~

The [cubic defect formula](the-signed-cubic-defect-and-the-whole-translation-profile.md#the-test-on-the-counts) gives $R(a)=(C_1^4-C_2)/e^3+o(1)$ at $aH\to0$ for the ordinary return clock with cost at most $aH+(aH)^4$. The right side can be taken at a common prime for any finite list of powers, by the norm and box tests after the units and exponents are fixed.

## The law at the endpoint

Suppose $R(1)\to1$. Let $q,\sigma$ be the size and sign of the polygon supplied by the [stability theorem](stability-at-the-negative-end-of-the-cubic-defect.md#statement). For integers $g\ge1$ define

~~~math
 \begin{aligned}
     f_g(x)&=e^{-x/g}\sum_{i=0}^{g-1}
                   \binom{g-1}i\frac{(-2x/g)^i}{(i+1)!},
     \\ f_\infty(x)&=\sum_{i\ge0}\frac{(-2x)^i}{i!(i+1)!},\qquad
     c(g)=4\int_0^\infty f_g(x)^4\,dx .
 \end{aligned}
~~~

**Theorem.** For every varying positive integer $a$ with $aH\to0$,

~~~math
             \boxed{\displaystyle R(a)=c(\gcd(a,q))+o(1).}            \tag{1}
~~~

Here $c(1)=1$, $c(2)=15/16$, $c(g)\to c(\infty)$ as $g\to\infty$ and $\sup_{g\ge2} c(g)<1$. Thus a single squaring detects the parity of the polygon to vanishing error. Every common divisor greater than one causes a loss bounded away from zero, even if the divisor grows. In particular the full endpoint persists through **all** powers with $aH\to0$ exactly when $H$ times the smallest prime divisor of $q$ stays bounded away from zero, taking this product to be infinite if $q=1$.

The assumption on conjugate quotients is important. For an exact substitution $P(X^q)$ all $q$ points above a root become one after taking the power $q$, and the field degree drops. Here the distinct conjugates stay distinct. We will have $g$ factors near each new vertex.

## Moving many zeros with a single error bound

Normalize each factor for a zero $e^{-s+\mathrm i\theta}$ by

~~~math
             b_{s,\theta}(z)=\frac{e^{-s}-e^{-\mathrm i\theta}z}
                                      {1-e^{-s-\mathrm i\theta}z}.
~~~

If two products $B,\widetilde B$ have their zeros matched, their squared distance in boundary $L^2$ with normalized circle measure satisfies

~~~math
        \|B-\widetilde B\|_2^2
            \ll \sum_{\rm pairs}(|\Delta s|+|\Delta\theta|)
                             +\sum_{\rm unmatched}s .                \tag{2}
~~~

Use the shorter angular travel. In particular there is no factor for the number of pairs.

Unmatched products can be deleted on either side since $`\|1-B_0\|_2^2=2(1-B_0(0))\le2\sum s`$ for such a product, and multiplying by an inner function preserves the norm. A change of angle costs at most $|\Delta\theta|$ in first norm for each factor since its angular derivative on the boundary has modulus the Poisson kernel, of mean one. Telescope using unit boundary moduli and bound the square of the difference by twice its modulus.

For the radial moves, split into increasing and decreasing log radii, comparing in the increasing direction in each group. On $|z|=1$,

~~~math
        \partial_s\log b_{s,\theta}(z)
                =-\mathrm i\,\mathop{\mathrm{Im}}
                       \frac{1+e^{-s-\mathrm i\theta}z}
                            {1-e^{-s-\mathrm i\theta}z} .
~~~

Let $F$ be the sum of the integrals of the analytic fractions over the radial intervals of the group. It has nonnegative real part in the closed disk and $F(0)=\sum|\Delta s|$ in this group. The squared change of the product on the boundary is at most $\min(4,|F|^2)$. Since

~~~math
          \mathop{\mathrm{Re}}\frac{F}{1+F}
          =\frac{\mathop{\mathrm{Re}}F+|F|^2}{|1+F|^2}
                     \ge\frac{|F|^2}{2(1+|F|^2)},
~~~

integration and the mean value property bound the squared norm by $O(F(0))$. Combining the fixed number of moves proves (2).

Use the matching in the stability theorem. Discard pairs with $\rho(w,u)>1/2$ as well as unmatched vertices. On the remaining pairs the sum of the angular and log radius differences is $O(\mathcal C H)$ by the distance estimate there. The deleted model vertices have total log radius $O(\mathcal C H)$ and the deleted true zeros do also by equality of total masses. Raising all points to $a$ multiplies the total costs by at most $a$. The model points become $g=\gcd(a,q)$ copies of each solution of $z^{q/g}=\sigma^{a/g}e^{-aH/g}$. By (2), writing $h=aH$,

~~~math
           \left\| B_a-
                 \left(\frac{e^{-h/g}-\sigma^{a/g} z^{q/g}}
                          {1-\sigma^{a/g}e^{-h/g}z^{q/g}}\right)^g
              \right\|_2^2=o(h).
~~~

The [fourth moment comparison](stability-at-the-negative-end-of-the-cubic-defect.md#the-converse) then gives an $o(1)$ error in $R(a)$. Neither the sign nor the power substitution changes the sum of fourth powers, so it remains to compute this sum for $((e^{-h/g}-z)/(1-e^{-h/g}z))^g$.

## A repeated zero

Write $r=e^{-h/g}$, $A=e^{2h}-1$ and let $-A s_j$ be the nonconstant coefficients of the model after division by $e^{-h}$. Expanding $(1-(e^{2h/g}-1)r z/(1-rz))^g$ gives

~~~math
       s_j=\frac{g(e^{2h/g}-1)}{A}\,r^j
             \sum_{i=0}^{g-1}(-1)^i
                  \binom{g-1}{i}\binom{j-1}{i}
                   \frac{(e^{2h/g}-1)^i}{i+1}.                      \tag{3}
~~~

Take a sequence $h\to0$ with $g\to G$, where $G$ is a positive integer or infinity. Uniformly on $0<jh\le R$ for fixed $R$, $s_j=f_G(jh)+o(1)$. In fact the summands are bounded in absolute value by $(3R)^i/(i!)^2$ for small $h$. At any fixed $i$ the uniform comparison follows by expanding $\binom{j-1}i$ as a polynomial in $j$.

We need the normalization

~~~math
                          \int_0^\infty f_G(x)^2\,dx=\tfrac12 .       \tag{4}
~~~

For a finite $G$ take $g=G$ in (3). Then $|s_j|\ll_G(1+(jh)^{G-1})e^{-jh/G}$, so (4) follows from $h\sum_{j\ge1}s_j^2=h/A$ by Riemann summation. For $G=\infty$ take the uniform probability density on the unit disk in $\mathbb R^2$. Its Fourier transform at a vector of length $t$ with phase $e^{-\mathrm i \xi\cdot x}$ is $f_\infty(t^2/8)$. Indeed the angular average of the exponential at radius $r$ has series $\sum_{i\ge0}(-t^2r^2/4)^i/(i!)^2$, then integrate against $`2r\,dr`$. Plancherel gives

~~~math
              2\pi\int_0^\infty t f_\infty(t^2/8)^2\,dt
                                      =(2\pi)^2/\pi=4\pi,
~~~

proving (4).

Since $h\sum s_j^2\to1/2$, local convergence and (4) give tightness of the squared sums with mesh $h$. Also $|s_j|\le1$ by the correlation identity (2) of the stability theorem. Thus

~~~math
          \frac{A^4}{4h^3}\sum_{j\ge1}s_j^4
                       \longrightarrow 4\int_0^\infty f_G(x)^4\,dx .
~~~

The same reasoning gives $c(g)\to c(\infty)$ from local convergence of $f_g$, the common integral (4) and $|f_g|\le1$. Taking subsequences proves (1) for arbitrary varying $g$.

For strictness, pass to the limit in $s_j^2\le1-A\sum_{i=1}^j s_i^2$ to obtain

~~~math
             f_G(x)^2\le L(x)=1-2\int_0^x f_G(u)^2\,du .
~~~

Thus $c(G)\le4\int f_G^2 L=1$ by (4). Equality requires $f_G^2=L$ everywhere near zero by continuity and $f_G(0)=1$. Then $L'=-2L$ forces $f_G=e^{-x}$ there. But the series gives

~~~math
            f_G(x)=1-x+\left(\tfrac13+\tfrac1{6G^2}\right)x^2
                            +O_G(x^3),
~~~

using $1/G=0$ for $G=\infty$. Only $G=1$ qualifies. The strict gap is uniform over $g\ge2$ by convergence at infinity. Integration of $f_1=e^{-x}$ and $f_2=e^{-x/2}(1-x/2)$ gives the two stated values. Finally a common divisor greater than one at $aH\to0$ exists along a subsequence exactly when the smallest prime divisor times $H$ tends to zero along a subsequence, by using that prime as the exponent.
