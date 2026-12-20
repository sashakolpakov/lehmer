# Adding the masses of finitely many angular grids

The [one-grid theorem](the-critical-pressure-from-a-moving-gaussian-covariance.md#the-grid-test) controls the pressure by the log mass on one grid. Here the cost is the **sum** over any fixed number of pieces if their grid parameters decay as a power of the log measure. The denominators can have unrelated sizes. We count each root only once.

## The inequality at a differentiability point

Let $\alpha$ run through nontorsion algebraic units with $H=\ln M(\alpha)\to0$. With $P_\alpha(t)$ the [exponential cosine pressure](the-critical-pressure-and-the-decay-of-a-character.md#one-set-for-all-choices-of-the-powers), pass to a locally uniform limit

~~~math
              p(\lambda)=\lim P_\alpha(\lambda H)/H,\quad \lambda\ge0 .
~~~

Take a conjugation-invariant set of contracting roots covered by $K$ conjugation-invariant pieces, each with [grid parameter](the-critical-pressure-from-a-moving-gaussian-covariance.md#the-grid-test) at most $H^a$ on its own grid. Here $K$ and $a>0$ are fixed. Let $h$ be the log mass of the union.

**Theorem.** At every differentiability point $\lambda>0$ with $p(\lambda)>0$,

~~~math
            \boxed{\displaystyle
              \limsup\frac hH\le\lambda p'(\lambda)-p(\lambda).}       \tag{1}
~~~

Consequently if $`\lambda_*=\inf\{\lambda:p(\lambda)>0\}`$ and $`m_*=p'_+(\lambda_*)`$, then $`\limsup h/H\le\lambda_* m_*`$. Indeed approach $`\lambda_*`$ from above through differentiability points and use continuity and convexity. If $h/H\to1$ this proves $`p(\lambda)=(\lambda-1)_+`$, since $0\le p'\le1$ wherever defined and $p(\lambda)\ge(\lambda-1)_+$ by the [binary lower bound](the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit).

## The operators and the labels

Fix $0<\epsilon<1/2$. Put $t=\lambda H$ and choose $0<b<p(\lambda)/\lambda$, so $P_\alpha(t)>bt$ eventually. We use the [integer polynomial separation](separating-finitely-many-grids-with-integer-polynomials.md) with this $b$. We record precisely the inputs needed.

* Disjoint retained parts indexed by nonempty masks $M\subseteq[1,K]$ have masses $h_M$, with total $h'\ge h-2^K\epsilon H$. Each part has grid denominator $m_M$ and grid parameter at most $`H^{a_*}`$ for some fixed $`a_*>0`$. We may decrease $`a_*`$ to be at most one.
* In the [coordinates of a part](grid-transfer-for-the-continuous-covariance.md#statement), $S_M$ is multiplication by the unit in these coordinates, with block matrices $e^{2\pi\mathrm i b'/m_M}e^{-A_{M,b'}/m_M}$ indexed by the grid cells $b'$. The vectors $v_M(s)$ have norm $\sqrt2$ and $S_M^jv_M(0)=e^{-j A_M/m_M}v_M(s)$ when $j\equiv s\bmod m_M$.
* There are integer polynomials $F_M$ and commuting operators $L_M$ on the respective parts, commuting there with $A_M,S_M$. Write $G_M=L_M A_M F_M(S_M)$. Uniformly in $s$ we have

~~~math
    \|G_M\|\le2,\qquad
    \|(G_M-I)v_M(s)\|^2\le C_K\epsilon+o(1),\qquad
    \|L_N F_M(S_N)\|\le H^2\quad(N\ne M).                             \tag{2}
~~~

Write $f_W(y)$ for the mean of the character at $y$ under the exponential weight of coupling $t$ on $[0,W)$. There are $b'>0$ independent of the unit and a common offset $k_0$ with

~~~math
       f_W(\alpha^{k_0+j}F_M(\alpha))\ge b'\qquad(0\le j\lt n)
~~~

for every retained part, with $W=n+O(1)$ where the overhead may depend on the unit. The polynomials are fixed when choosing the exponents. All limits in the proof take $n\to\infty$ first at a fixed unit.

## A joint covariance in the original exponent variable

Use the real direct sum over the retained parts. Let $r$ be the sum of their dimensions. In time $u$ measured in positions of the original word put

~~~math
     D_N(u)=e^{-u A_N/m_N}e^{-u A_N^*/m_N},\qquad
     D(u)=\bigoplus_N D_N(u),\qquad
     w_{N,s}=e^{-u A_N/m_N}v_N(s).
~~~

We omit the time argument on the vectors and embed each by zero on the other parts. The [one-grid identities (3)](the-critical-pressure-from-a-moving-gaussian-covariance.md#coordinates-at-the-grid-spacing) give

~~~math
        -D'(u)=\sum_N h_N\,\mathbb E_{s\bmod m_N}w_{N,s}w_{N,s}^*,
        \qquad \ln\det D(u)=-2u h'.
~~~

Write $`w'_{M,s}=G_M w_{M,s}`$. For any $V\succeq D(u)$,

~~~math
  \|V^{-1/2}(w_{M,s}-w'_{M,s})\|^2
       \le\|(I-G_M)v_M(s)\|^2\le C_K\epsilon+o(1).                   \tag{3}
~~~

There is no inverse-semigroup loss because the operators commute on their part.

Set $`\delta=H^{-a_*/4}`$, and fix $u$ and a part $M$ and residue $s$ modulo $m_M$. Round $u/m_M+\delta x$, for $x$ uniform on $[0,1]$, up to $j/m_M$ with $j\equiv s\bmod m_M$. Thus $j\ge u$. Use the random step $\sigma\alpha^j F_M(\alpha)$, with prescribed sign $\sigma$. Evaluate it on each part $N$, transform by $-L_N$ and allow a deterministic translation on part $M$. Specifically, the resulting vector $Y$ has components

~~~math
 \begin{aligned}
    Y_M&=-\sigma L_M F_M(S_M)
        (S_M^jv_M(0)-w_{M,s})
       =\sigma\int_0^{(j-u)/m_M} e^{-y A_M}w'_{M,s}\,dy,
    \\ Y_N&=-\sigma L_N F_M(S_N) S_N^j v_N(0)\qquad (N\ne M).
 \end{aligned}                                                       \tag{4}
~~~

For a fixed schedule and signs, equality of sums of the original steps implies equality of sums of these vectors. In particular the operator on part $N$ is the same $-L_N$ for every choice of $M$.

## The density comparison

Use $\varphi_V$ for a centered Gaussian density. For either sign in (4) there is a common deterministic update $`W_M\succeq\delta^2 w'_{M,s}(w'_{M,s})^*`$ with

~~~math
  \mathbb E_x\varphi_V(z-Y)\le C\varphi_{V+W_M}(z),\qquad
                          \mathop{\mathrm{tr}} W_M\le C\delta^2 .        \tag{5}
~~~

Here and below constants may depend on the fixed choices, independently of the dimension and $n$. We verify the new point about simultaneous observations on different grids.

The error $`d_M=Y_M-\sigma\delta x w'_{M,s}`$ has $`d_Md_M^*\preceq E_M`$ for one matrix with $`\mathop{\mathrm{tr}}E_M+\mathop{\mathrm{tr}}(V^{-1}E_M)=O(1)`$. Use the [one-exponent estimate](the-critical-pressure-from-a-moving-gaussian-covariance.md#one-random-exponent) with initial vector $G_Mv_M(s)$ of norm at most $2\sqrt2$. The Taylor terms beyond the constant in the integrand cost $`O(H^{2a_*}(\delta+1)^4)`$ in these traces. The whitening bound follows from $V\succeq D(u)$.

For the other components of $Y$, the number of possible values of their joint vector is at most $\lceil\delta\rceil+2$, since the rounding uses only the grid of $M$. Each value has both ordinary and whitened norm $O_K(H^2)$. Indeed $j\ge u$ and on part $N$ the commuting operator $L_N F_M(S_N)$ has norm at most $H^2$. The semigroup after time $u$ is contractive and the cell rotations preserve the norm. Thus the sum $E'$ of the outer products of these joint values has both traces $O_K((\delta+2)H^4)$. The same matrix works for the negative sign.

The full error has outer product bounded by $E=2E_M+2E'$. As in the one-exponent estimate, translation by any such error is dominated by increasing the covariance by $E$ at cost $`\exp((1+\mathop{\mathrm{tr}}(V^{-1}E))/2)`$. Dominate the uniform variable in the linear term by a constant times a standard Gaussian to get (5) with $`W_M=E+\delta^2w'_{M,s}(w'_{M,s})^*`$.

## Accounting for every part

If no part is retained the mass to bound is at most $2^K\epsilon H$. Otherwise start at $U=n-2\delta\max_M m_M$, positive for sufficiently large $n$, with a Gaussian of covariance $D(U)$. As in the [one-grid comparison](the-critical-pressure-from-a-moving-gaussian-covariance.md#moving-the-covariance), move $u$ backwards to zero with

~~~math
                    V=D(u)+\sum_{\text{earlier choices}} W_M .
~~~

Whenever any $`\|V^{-1/2}w'_{M,s}\|\ge\sqrt\epsilon`$, take this part and residue, apply (5) and add the update. Repeat at the same time until all the norms are below threshold. Move backwards to the next equality or to the end. The schedule is deterministic with fixed tie breaking. Each update gains at least $\ln(1+\delta^2\epsilon)$ in log determinant. At every prefix of $l$ choices the trace bound gives

~~~math
          l\ln(1+\delta^2\epsilon)
                    \le 2Uh'+r\ln(1+C l\delta^2/r).
~~~

For late units the log on the left exceeds two. Using $1+C l\delta^2/r\le(1+C\delta^2)e^{l/r}$ proves termination. It also gives

~~~math
           \limsup_{n\to\infty}\frac l{nH}
                          \ll\frac1{\ln(1+\delta^2\epsilon)-1}
                          \longrightarrow0                            \tag{6}
~~~

as $H\to0$ for fixed $\epsilon$. All the exponents are below $n$ by the definition of $U$.

Between choices the continuous increase in log determinant per unit of backward time is at most

~~~math
       \sum_N h_N\mathbb E_s\|V^{-1/2}w_{N,s}\|^2
                           \le h'(C'_K\epsilon+o(1))
~~~

by (3). Notice that $`C'_K`$ is independent of the filter lengths and of $\epsilon$. Increasing the covariance continuously costs half this increase in log density comparison. At the end $V\succeq I$, while the initial Gaussian peak was $e^{Uh'}$ times the standard one. The [same atom comparison](the-critical-pressure-from-a-moving-gaussian-covariance.md#moving-the-covariance) now gives, for the largest atom $a_n$ of the sum of original steps,

~~~math
            -\ln a_n\ge Uh'(1-O_K(\epsilon)-o(1))-l\ln C .            \tag{7}
~~~

It holds for every prescribed signing, and thus also after averaging over independent fair signs.

## From spreading to pressure

Write $F_W(t)$ for the integral defining the pressure at width $W$. The [Fourier norm inequality (6)](the-critical-pressure-and-the-decay-of-a-character.md#a-stronger-obstruction-at-the-onset-of-pressure) applies to these steps for $1<q\le2$. Indeed at each step the mean at the label is at least $b'$ after the common shift. The cosine covariance inequality then gives expected final mean at least $(b')^l$. The shift preserves the largest atom since multiplication by the unit is invertible. Thus

~~~math
     -\ln a_n\le
            \frac{\ln F_W(qt)-q\ln F_W(t)+q l\ln(1/b')}{q-1}.
~~~

First divide by $nH$ and take the width limit at the unit, using $U/n,W/n\to1$. Then let $H\to0$. By (6) both costs proportional to $l$ disappear for fixed $\epsilon,b,q$. With (7) this gives

~~~math
      \limsup\frac hH-O_K(\epsilon)
             \le\frac{p(q\lambda)-q p(\lambda)}{q-1}.
~~~

Send $\epsilon\downarrow0$ and then $q\downarrow1$ to prove (1).
