# A periodic orbit bound at the actual binary width

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $\alpha$. For any $n\ge1$, with independent fair bits, put

~~~math
          A_n(\alpha)=-\ln\max_y\Pr\left(\sum_{j=0}^{n-1}B_j\alpha^j=y\right).
~~~

On a cycle of length $q\ge2$ write $`(St)_j=t_{j+1}`$ and take a centered real vector $t$ with $`|t_j|\le1/2`$, $P(S)t$ integral, and $t$ nonconstant modulo one. Put

~~~math
           E=\sum_{j=0}^{q-1}t_j^2,\qquad
           r=\#\{0\le j\lt q:\widehat t(j)\ne0\}.
~~~

**Theorem.** With absolute constants,

~~~math
        \boxed{\displaystyle
           A_n(\alpha)\gg
             \min\left\{r,\frac n{1+E},\frac q{(1+E)^2}\right\}.}        \tag{1}
~~~

At prime $q$ the entry $r$ can be omitted. In particular a bounded energy at even one prime period $q\gg n$ gives exponential ordinary binary growth at width $n$. The degree of $P$ and the size of its coefficients do not appear in (1).

Here is a stronger local estimate. For each integer $1\le W\le\min(q,n)$ let $e_W$ and $E_W$ be the minimum and maximum of $\sum_{j\in J}t_j^2$ over all consecutive arcs $J$ of $W$ sites. Then

~~~math
                 e_W\le1/4 \quad\Longrightarrow\quad
             A_n(\alpha)\gg \min\{r,\ W/(1+E_W)\}.                    \tag{2}
~~~

For prime $q$ the entry $r$ can again be omitted. For instance suppose $q=n$ is prime and $E_W\le C(1+WE/q)$ at every scale. Then $A_n(\alpha)\gg_C n/(1+E)$ by taking $W$ of order $n/(1+E)$ with sufficiently small constant. When this width is less than one use $A_n(\alpha)\ge\ln2$ from a single site.

The argument uses the full optimizing polynomial, including all its auxiliary factors. Passing once around the cycle tests every such factor simultaneously. The [common recurrence theorem](a-common-cyclotomic-recurrence-for-small-character-carries.md#statement) controls errors using the degree and the measure. Here we start from the unknown binary growth itself and use the endpoint projection only at one extracted width.

## A relation lattice at a shorter width

Write $A=A_n(\alpha)$ and $u=\ln\sqrt2$. Assume $e_W\le1/4$. We may assume $`A<cW`$ for a sufficiently small absolute $`c>0`$, or (2) is immediate. Thus $W$ is sufficiently large. At each integer $w$ between $W/2$ and $W$ use the greatest-rank minimizer $M_w$ of

~~~math
                 (w-\mathop{\mathrm{rank}}M)u+\ln\det M
~~~

over lattices of integer relations on $1,\alpha,\ldots,\alpha^{w-1}$, with Euclidean covolume and determinant one at rank zero. By the [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) this cost is at most $48A$ since adding independent sites cannot increase the largest atom.

At some such $w$ the minimizer has as a basis all fitting shifts of one integral polynomial $F$, of degree $D$, with

~~~math
              P\mid F,\qquad D\le48A/u,\qquad
              \ln T_F(w-D)\le48A,\qquad |F(0)|=1,                     \tag{3}
~~~

where $F$ is monic and $T_F(k)$ is the Euclidean volume of the first $k$ coefficient shifts. Indeed the [consecutive shift argument](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#returning-to-ordinary-binary-words) applies. The minimizing spans are nonzero by the cost bound, and the codimensions are nonincreasing by padding the minimizers in both positions. They are $O(A)$, so two successive ones agree. At the first of the two widths the primitive generator of the span has both end coefficients nonzero. The relation kernel is saturated and optimality gives saturation of the minimizer, hence the shifts are an integer lattice basis. Jensen on the Gram–Schmidt residuals gives $`\ln M(F)\le48A/(w-D)<\ln2`$ for the primitive generator. Thus both end coefficients are units and we choose the sign to make it monic.

Choose $w$ consecutive sites inside the arc with energy $e_W$, giving a vector $v$. Since $P(S)t$ is integral, $v$ pairs integrally with $M_w$. In fact it annihilates $M_w$ over the reals. If the pairing is nonzero, its kernel in $M_w$ has rank one less. By optimality the orthogonal quotient of $M_w$ by this kernel has determinant at most $e^u=\sqrt2$. A generator pairs to a nonzero integer with $v$, contradicting $`\|v\|_2\le1/2`$. Hence $F(S)t=0$ on every fitting row of this arc.

## Extending around the cycle

For real sequences satisfying $F(S)v=0$ on every fitting row of $w+1$ sites, the squared last coordinate is at most $`\beta\|v\|_2^2`$ where

~~~math
       \beta=1-\frac{T_F(w-D)^2}{T_F(w+1-D)^2}
              \le \frac{2\ln T_F(w-D)}{w-D}
              \ll A/W .                                               \tag{4}
~~~

Indeed the projection of the last coordinate vector onto the shift span has squared norm equal to the displayed ratio of Gram determinants, by the last diagonal entry of the inverse Gram matrix. The logarithmic volume increments are nonincreasing by projection off one more earlier shift, proving the inequality. This is the [endpoint formula](a-common-cyclotomic-recurrence-for-small-character-carries.md#extending-the-recurrence-in-two-steps). We may assume $\beta\le1/2$ by the choice of $c$.

Continue from the matching arc in the forward direction, predicting the next site by the real recurrence. Since $F$ is monic and $F(S)t$ is integral, at the first mismatch the predicted value $a$ differs from the centered actual value by a nonzero integer. Thus $`|a|\ge1/2`$. Apply (4) to the preceding $w$ sites followed by $a$. Those sites have total energy at most $E_W$, so

~~~math
                  1/8\le(1-\beta)a^2\le\beta E_W\ll (A/W) E_W .
~~~

This proves (2) if any mismatch occurs. Otherwise $F(S)t=0$ around the entire cycle. The discrete Fourier transform then gives at least $r$ distinct roots of $F$ among the $`q`$th roots of unity. By (3), $r\le D\ll A$, proving (2) in this case too. If $q$ is prime, a nonconstant $t$ requires a primitive $`q`$th root as a zero of $F$. This forces $D\ge q-1$, so the same proof gives the bound without $r$.

Finally take $W=\min(n,\lfloor q/(4(1+E))\rfloor)$. For positive $W$, averaging all arcs gives $e_W\le WE/q\le1/4$, and $E_W\le E$. This proves (1). For $W=0$ the last term of the minimum is bounded and a single site suffices.

## The original finite reading and its periodic tests

Let $p$ be sufficiently large, $n=\lceil\log_2 p\rceil$ and $x$ of order at least $n$ modulo $p$. Write $A_n(x)$ for the corresponding negative log binary peak. Put $b=B_n(x,u)/n$, using the same cost minimized over the modular relation lattice. Either $A_n(x)\gg n$ already, or $b$ is sufficiently small to use the [exact mask theorem (2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). In the second case take its single unit $\alpha$ reducing to $x$. With $P$ its minimal polynomial, **simultaneously for every prime period $q$**, one has

~~~math
        \boxed{\displaystyle
           A_n(x)\gg\min\left\{\frac n{1+\tau_q(P)},
                                   \frac q{(1+\tau_q(P))^2}\right\},}   \tag{5}
~~~

where $\tau_q(P)$ is the least energy of a nonconstant centered periodic character with $P(S)t$ integral, using infinity if there is none. Indeed $A_n(\alpha)\le2B_n(\alpha,u)=2B_n(x,u)\le96 A_n(x)$ by the exact mask theorem and the binary comparison. Thus (1) gives (5), using only width $n$ for the transfer. In particular $q$ can exceed the entire interval of the exact mask theorem.

At any prime $q$ with $`|\mathop{\mathrm{Res}}(P,\Phi_q)|>q`$, one may replace $\tau_q(P)$ by the [first nonconstant eigenvalue of the weighted cycle Laplacian](a-periodic-character-minimum-and-a-weighted-prime-cycle-laplacian.md#the-two-finite-tests),

~~~math
              L_q(P)=\min_{1\le j\lt q}\frac1q
                \sum_{k=1}^{q-1}\frac{|1-\zeta^{jk}|^2}{|P(\zeta^k)|^2},
                         \qquad \zeta=e^{2\pi i/q}.
~~~

Indeed $P(S)^{-1}(e_0-e_j)$ has squared norm equal to the corresponding sum by Parseval. If it were constant modulo one, its evaluation as a polynomial at $\zeta$ would be an algebraic integer. Multiplying that value by $P(\zeta^{-1})$ gives $1-\zeta^j$, of absolute norm $q$. This contradicts the resultant condition. Centering the entries preserves the recurrence modulo one and can only lower the norm. Thus $\tau_q(P)\le L_q(P)$.

For example, writing $a=A_n(x)/n$, for every prime $q\ge n$ equation (5) forces

~~~math
                1+\tau_q(P)\gg
                        \min\{a^{-1},\sqrt{q/(na)}\}.
~~~

The period can be chosen on the basis of the binary width alone. The proof does not supply a prime period with a uniformly bounded energy.

## A primitive mode at any period

The condition that $q$ be prime in (1), (2) and (5) can be replaced by requiring a nonzero Fourier coefficient of $t$ at an index coprime to $q$. In (5) use the minimum over characters satisfying this extra condition.

Indeed the only obstruction in the proof was a real annihilator $F$. The primitive Fourier coefficient would force $F(\zeta)=0$ at a primitive $`q`$th root. But the $w$ powers $1,\zeta,\ldots,\zeta^{w-1}$ are distinct since $w\le q$. All the rows in (3) annihilate these powers, so the [full cycle determinant theorem (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) gives

~~~math
              48A\ge\ln T_F(w-D)>(w-D)(\ln2)/3 .
~~~

This contradicts the choice of $c$ in $`A<cW`$. Thus composite orders with small totient are included.

## The excess over the measure of the late common divisor

Write $S_n$ for the logarithm of the ordinary binary support, either at the unit $\alpha$ or at the original modular multiplier $x$ as in (5), and use the same model to define $A_m$ for each $m\le n$. Suppose $s=S_n/n$ is sufficiently small. Set $\sigma=10^6 s$. Use the greatest-rank minimizer at threshold $\sigma$ in width $n$, with codimension $`D_*`$ and primitive common divisor $`F_*`$. In the modular case take $\alpha$ from the exact mask theorem as in (5).

Let $H$ be any number between $\ln M(P)$ and $`\ln M(F_*)`$, and put $X=S_n-nH$. These endpoints are ordered. In the native case all rows are multiples of $P$. In the modular case $\sigma\le u$ for sufficiently small $s$, so the exact mask theorem gives the same conclusion for the minimizing rows. For $q\ge n$ and a periodic character as above with a primitive Fourier mode we have

~~~math
       \boxed{\displaystyle
                H E+X\max\left\{\frac En,\frac{E^2}q\right\}\gg1 .}      \tag{6}
~~~

In particular at prime $q=n$ and sufficiently small $HE$ the support satisfies

~~~math
                        S_n\ge nH+c n/E^2 .
~~~

To see this, write $`H_*=\ln M(F_*)`$, $`X_*=S_n-nH_*`$. The [earlier entropy comparison (1)](all-earlier-entropies-and-the-full-common-measure-in-one-binary-reading.md) applied first at the empty width gives

~~~math
             X_*\ge (D_*/2)\ln(1/\sigma)-C D_*\gg D_* .
~~~

Here $`D_*\ge1`$ since the common divisor has positive log measure. At width $m$ the same comparison bounds the fair binary Shannon entropy $h_m$ by

~~~math
          A_m\le h_m\le S_n-(n-m)H_*+CD_*
                   \le mH+C'X \qquad(0\le m\le n),                   \tag{7}
~~~

since $`X\ge X_*`$. In particular $`0<H\le s`$ and $0\le X\le ns$.

Apply (1) at width $n$, using $A_n(\alpha)\le96A_n(x)$ in the modular case. Since $q\ge n$ and $s$ is small we must have $E\ge1$. Now set $m=\min(n,\lfloor q/(1+E)\rfloor)$. This is positive since $E\le q/4$, and $m\asymp\min(n,q/E)$. Applying (1) at this width gives $A_m\gg m/E$. In the modular case the exact mask comparison with the same unit is valid at every width through $n$, so this step costs at most the same factor 96. Combining with (7) proves (6).

## The orbit of the multiplier itself

In the finite case set $`q=\mathop{\mathrm{ord}}_p(x)\ge n`$. For every $h\ne0$ modulo $p$ put $t_j=\langle h x^j/p\rangle$ in centered turns. This is a periodic character as above whenever the lift is in use, since $P(x)=0\bmod p$. There is a primitive Fourier mode. In fact

~~~math
        B(Z)=\sum_{j=0}^{q-1}p t_j Z^j\in\mathbb Z[Z],
                       \qquad B(x^{-1})=qh\ne0\bmod p .
~~~

Since $\Phi_q(x^{-1})=0\bmod p$ and $p\nmid q$, this excludes $\Phi_q\mid B$. Thus (6) applies to the energy of every such orbit.

For sufficiently small $s$ we have $q\gg n/s$. Indeed $b=B_n(x,u)/n\ll s$ by the binary comparison. In the [short relation assertion (3)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md), the relation $Z^q-1$ would lift to the nontorsion unit if $`q<\lfloor n/(256b)\rfloor`$. Consequently (6) implies $s E+(s E)^2\gg1$. In particular, without a smallness restriction on $s$, one obtains at the original multiplier

~~~math
  \boxed{\displaystyle
       A_n(x)\gg
          \frac{n}{1+\displaystyle\min_{h\ne0}
                \sum_{j=0}^{q-1}\left\|\frac{h x^j}p\right\|^2}.}       \tag{8}
~~~

Here the norm inside the sum is distance to the nearest integer. We used $S_n\le96 A_n(x)$ in both ranges of $s$. Thus an absolute energy bound on one complete orbit suffices even if every entry is small. The existence of such a bound in general is not asserted.
