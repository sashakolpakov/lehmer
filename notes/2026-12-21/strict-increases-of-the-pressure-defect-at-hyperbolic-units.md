# Strict increases of the pressure defect at hyperbolic units

## The cost of one more derivative

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, of degree $d$, and put $H=\ln M(P)$. Let $F,G$ be independent fair binary polynomials of length $n$ starting at the constant term. Use natural logarithms and put

~~~math
      \mathcal C_j=\{P^j\mid F-G\},\qquad
      B_j(n)=-\ln\Pr(\mathcal C_j),\qquad
      b_j=\lim_{n\to\infty} B_j(n)/n,\qquad
      \Delta_j=jH-b_j .
~~~

Here $j\ge0$, and $\Delta_0=b_0=0$. The limits exist by subadditivity from splitting the word into blocks. We call $\Delta_j$ the pressure defect. We study the cost of requiring the next derivative to agree when all preceding derivatives agree.

**Theorem.** The sequence $\Delta_j$ is nondecreasing. If $\alpha$ is hyperbolic, meaning that no conjugate has modulus one, then for every $j\ge0$,

~~~math
    \boxed{\displaystyle
        \Delta_{j+1}-\Delta_j=H-(b_{j+1}-b_j)
                         \ge \frac{\omega_j^2}{2s}>0 .}                \tag{1}
~~~

Here $s$ is the first positive integer such that some conjugate of $\alpha$ has modulus at least $2^{1/s}$. The constant $\omega_j$ below is obtained from the Laurent coefficients of a rational function with denominator $P^{j+1}$. For small $H$ we will also show

~~~math
       \Delta_{j+1}-\Delta_j
          \ge (1-o(1))\omega_j\min\{\omega_j,H^{5/4}/2\},                       \tag{2}
~~~

where the relative error is uniform in $j$ and the unit as $H\to0$. Neither assertion requires a lower bound on the distance of the roots from the unit circle.

For comparison with the [two lengths in the collision test](the-quadratic-collision-exponent-to-within-one-integer.md#a-signed-bound-for-all-short-lengths), put $D_j=\Delta_{j+1}-\Delta_j$. For fixed $P$, $k\ge2$ and $`\epsilon\in\{0,1\}`$,

~~~math
  \lim_{N\to\infty}
    \frac{B_k(kN)-(k^2-\epsilon)B_1(N)}{kN}
        =(k-1)\Delta_1+\frac{\epsilon b_1}{k}-\sum_{j=1}^{k-1}D_j .    \tag{3}
~~~

The remaining signs at $\epsilon=0,1$ thus depend on the sizes of the strict increases. We give necessary quantitative conditions for a positive sign at the end.

## The conditional quotient

On $\mathcal C_j$ write $V=(F-G)/P^j\in\mathbb Z[T]$ and $Z=V(\alpha)\in O=\mathbb Z[\alpha]$. The most likely value of $Z$ under this conditioning is zero. Indeed, condition further on the common residue of $F,G$ modulo $P^j$. They are then independent with the same law. Subtract a fixed polynomial representative of that residue from each and divide by $P^j$. Now $Z$ is the difference of two independent identically distributed readings. Its probability at any given value is at most its probability at zero by Cauchy–Schwarz. Averaging over the common residue preserves this inequality. In particular

~~~math
         B_{j+1}(n)-B_j(n)
          =-\ln\Pr(Z=0\mid\mathcal C_j)
          \le \mathsf H(Z\mid\mathcal C_j),                           \tag{4}
~~~

where the right side is Shannon entropy under the conditional law.

Even with unit circle roots, at each conjugate $\alpha'$ the reading is

~~~math
        V(\alpha')=\frac{[u^j]\,(F-G)(\alpha'+u)}{P'(\alpha')^j}.
~~~

Thus $|V(\alpha')|\le C_{P,j}n^{j+1}\max(1,|\alpha'|)^n$. Count points of the fixed full lattice $O$ in the real and complex embedding boxes with these radii, using both real coordinates at complex places. Enlarging by a bounded fundamental cell gives at most $\exp(nH+O_{P,j}(\ln(2n)))$ values. This proves $D_j\ge0$.

From here on $\alpha$ is hyperbolic. Then $V$ has coefficients bounded independently of $n$. On an annulus about the unit circle, the Laurent coefficients of $1/P^j$ decay exponentially in both directions. The sum $M_j$ of their absolute values bounds every coefficient of $V$ by convolution with the ternary difference. Moreover $\deg V\lt n$ for nonzero $V$.

## A character on the quotient and its lift

Use additive characters in turns and write $e(t)=e^{2\pi\mathrm i t}$. Choose an integer Laurent polynomial $A$ with $P\nmid A$. On the same kind of annulus expand

~~~math
       \frac{A(T)}{P(T)^{j+1}}=\sum_{i\in\mathbb Z} c_i T^{-i},
       \qquad
       \frac{A(T)}{P(T)}=\sum_{i\in\mathbb Z} u_i T^{-i}.
~~~

The coefficients are real and decay exponentially at both ends. Write $\rho_i\in[-1/2,1/2)$ for the centered value of $c_i$ modulo one. Require that no $\rho_i$ be a half-turn.

Such a choice always exists. First take $A=1$. The coefficients lie in a fixed number field, by partial fractions and expansion at the roots on the two sides of the circle. Some integer $D>0$ clears the algebraic denominators of any chosen $d(j+1)$ consecutive coefficients. The recurrence from multiplying by $P^{j+1}$ has integral forcing and unit end coefficients, so the same $D$ works in both directions at every index. Taking $A=D$ now gives algebraic integers as coefficients. None can be a rational half-integer that is not integral.

Let $S$ denote the shift $`(Su)_i=u_{i+1}`$. We have $P(S)^jc=u$ and $P(S)u$ integral. Thus

~~~math
                 \psi(\alpha^i)=u_i\bmod1
~~~

defines a character $\psi$ of $O$, also for negative indices since $\alpha$ is a unit. This character is homoclinic, meaning that the turns tend to zero at both ends. It is nontrivial since an integral sequence tending to zero at both ends has finite support, which would give $P\mid A$ by monic division. Its translates read the quotient exactly. For every integer $l$ on $\mathcal C_j$,

~~~math
          \psi(\alpha^l Z)
             =\sum_{i=0}^{n-1} (F_i-G_i)\rho_{l+i}\pmod1,             \tag{5}
~~~

by the identity $P(S)^j c=u$.

## A uniform Fourier bias after conditioning

Take any finite set $I\subset\mathbb Z$ with $2\sum_{h\notin I}\sin^2(\pi\rho_h)\lt1$. Such a set exists by the decay of the coefficients. For $h\in I$ set $\delta_h=(1/2-|\rho_h|)/2$. Define

~~~math
       \omega_j=
        \left(1-2\sum_{h\notin I}\sin^2(\pi\rho_h)\right)
                     \prod_{h\in I}\delta_h\sin^2(\pi\delta_h)>0 .
~~~

The choices of $A,I$ may be made separately for each $j$. We claim that for every integer $l$ and all $n$,

~~~math
               \mathbb E[e(\psi(\alpha^l Z))\mid\mathcal C_j]
                                    \ge \omega_j .                    \tag{6}
~~~

Let $X_j$ be the character group of the additive group $\mathbb Z[T]/(P^j)$ with Haar probability, taking the trivial group when $j=0$. Write $\theta_i$ for the value in turns of a character on $T^i$. Define

~~~math
          w(\theta)=\prod_{i=0}^{n-1}\cos^2(\pi\theta_i),
          \qquad
          w_\rho(\theta)=\prod_{i=0}^{n-1}
                                   \cos^2(\pi(\theta_i+\rho_{l+i})).
~~~

By (5), orthogonality on $X_j$ and independence before conditioning, the left side of (6) equals $\int w_\rho/\int w$, a nonnegative real number. The denominator is positive by identical words.

For $0\lt\delta\le1/4$ let $\tau_\delta(y)=(1-\lVert y\rVert_{\mathbb R/\mathbb Z}/\delta)_+$. Its Fourier coefficients are nonnegative and summable, since it is the convolution of an interval indicator of length $\delta$ with its reflection divided by $\delta$. Its mean is $\delta$. Multiply the density $w$ by

~~~math
              R(\theta)=\prod_{0\le i\lt n:\ l+i\in I}
                                       \tau_{\delta_{l+i}}(\theta_i).
~~~

Every factor in $wR$ has nonnegative Fourier coefficients on $X_j$. Taking just the constant term of each new factor gives $\int wR\ge(\prod_{h\in I}\delta_h)\int w$, since omitted factors have means at most one. Normalize $wR$ to a probability law $\nu$. For each site $i$,

~~~math
               \mathbb E_\nu\frac1{\cos^2(\pi\theta_i)}\le2 .
~~~

Indeed removing the cosine square from the product increases the integral by at most a factor of two by its constant coefficient. The law gives zero mass to the vanishing set, so only an upper bound is needed for the integral after removal.

The law is invariant by reflection. Pair the two signs of $\theta$ and use the geometric mean to get, wherever $w>0$,

~~~math
       \frac{w_\rho(\theta)+w_\rho(-\theta)}{2w(\theta)}
              \ge\prod_i
                  \left|1-\frac{\sin^2(\pi\rho_{l+i})}
                                      {\cos^2(\pi\theta_i)}\right|.
~~~

For $h=l+i\in I$, the two shifted phases on the support of $R$ are at distance at least $\delta_h$ from half-turns. Thus the corresponding factor on the right is at least $\sin^2(\pi\delta_h)$, using $\cos(a+b)\cos(a-b)=\cos^2 a-\sin^2 b$. For the remaining sites, the product is at least one minus the sum of the nonnegative ratios inside the absolute values, even when the latter lower bound is negative. Its expectation is therefore at least $1-2\sum_{h\notin I}\sin^2(\pi\rho_h)$. Finally

~~~math
     \frac{\int w_\rho}{\int w}
           \ge\frac{\int wR}{\int w}
                \mathbb E_\nu\frac{w_\rho(\theta)+w_\rho(-\theta)}
                                      {2w(\theta)}
           \ge\omega_j ,
~~~

since $0\le R\le1$. This proves (6). The deletion estimate inside the modified law allows arbitrarily long tails without a loss proportional to the word length.

## Entropy of the conditional quotient

We give the details adapting the [entropy argument for a homoclinic character](../2026-12-20/a-shannon-entropy-bound-for-bilateral-characters.md#separating-all-readings-on-one-window) to these dependent coefficients. Let $X$ be the character torus of $O$ and $\chi_z(v)=\psi(zv)$ for $z\in O$. For $z\ne0$ this is nontrivial, since otherwise $\psi$ would factor through the finite group $O/zO$. A finite-valued homoclinic character is zero on $d$ consecutive powers far along its tail and hence zero everywhere.

Take $\delta=1/(4\lVert P\rVert_1)$ with the coefficient norm. Fix $K$ so large that $2M_j\sum_{|i|>K}|u_i|\lt\delta$. The characters $\chi_z$ at the possible values of $Z$ are separated by at least $\delta$ in some turn on the window $[-n-K,K]$. Indeed, the differences of their turns on $\alpha^l$ are smaller than $\delta$ off this window, by the coefficient and tail bounds. If they were smaller throughout, their centered representatives would form a square-summable real sequence $y$ with $P(S)y=0$, since this sequence of outputs is integral and has modulus less than one. Fourier transformation on the circle forces $y=0$ since $P$ is nonzero there. This contradicts nontriviality for distinct values.

For fixed $0\lt r\lt\delta/3$, add to $\chi_Z$ an independent Haar character conditioned to have turns of magnitude less than $r$ throughout the window. The translates of this single box are disjoint by separation. Its Haar mass is at least $c_{P,r}e^{-(n+2K)H}$ by the [embedding box bound (6)](../2026-12-20/a-shannon-entropy-bound-for-bilateral-characters.md#separating-all-readings-on-one-window). In detail, shift the window to start at zero, using that multiplication by $\alpha$ acts invertibly. In embedding coordinates use the functionals $v\mapsto\sum_\sigma a_\sigma\sigma(v)$, with conjugate coefficients paired. Allow

~~~math
                  |a_\sigma|\le c\max(1,|\sigma\alpha|)^{-(n+2K)} .
~~~

For $c$ small enough these functionals project injectively to the torus and obey the turn conditions. Their real volume is a fixed multiple of $e^{-(n+2K)H}$.

Call the resulting probability law on $X$ under the conditioning $\mu$, and denote Haar probability by $dx$. The relative entropy of $\mu$ with respect to $dx$ is the negative log mass of the box minus the discrete entropy of $Z$. Hence

~~~math
    \mathrm{KL}(\mu\mid dx)\le nH-\mathsf H(Z\mid\mathcal C_j)+O_{P,j,A,r}(1).
                                                                         \tag{7}
~~~

At each $0\le i\lt n$ the expectation under $\mu$ of $Y_i(x)=\Re e(x(\alpha^{-i}))$ is at least $z_r=\omega_j\cos(2\pi r)$ by (6) and symmetry of the box.

For an elementary lower bound on (7) use the probability density

~~~math
                 g(x)=\prod_{0\le i\lt n:\ s\mid i}(1+z_r Y_i(x)).
~~~

Its integral is one because the powers selected are dissociated. Any signed relation among them, after multiplication by a suitable power to make the exponents nonnegative, would have its leading term dominate all the others at a conjugate with modulus to the power $s$ at least two. Thus only the constant term contributes to the integral. By nonnegativity of relative entropy with respect to $`g\,dx`$,

~~~math
       \mathrm{KL}(\mu\mid dx)\ge\int\ln g\,d\mu
                     \ge \left\lceil\frac ns\right\rceil I(z_r),
       \quad
       I(z)=\tfrac12(1+z)\ln(1+z)+\tfrac12(1-z)\ln(1-z).
~~~

The last inequality uses the chord from $-1$ to $1$ under $y\mapsto\ln(1+z_r y)$ and the bound on the mean. Since $I(z)\ge z^2/2$, equations (4) and (7), followed by $n\to\infty$ and then $r\downarrow0$, give (1).

For (2) put

~~~math
       \mathcal P(t)=\lim_{n\to\infty}\frac1n
                      \ln\int_X\exp\left(t\sum_{i=0}^{n-1}Y_i(x)\right)dx
                          \qquad(t\ge0).
~~~

This is the ordinary scalar pressure since a common shift sends the negative powers to the forward block. The integral is supermultiplicative in length by the nonnegative Fourier coefficients and shift invariance. Use the normalized exponential as the density in place of $g$ and take the same limits. This gives

~~~math
                 D_j\ge t\omega_j-\mathcal P(t).
~~~

The [small pressure estimate (8)](../2026-12-20/a-shannon-entropy-bound-for-bilateral-characters.md#the-small-positive-pressure-and-the-fair-bit) gives $\mathcal P(t)=t^2/4+o(t^2)$ uniformly for $0\lt t\le H^{5/4}$ as $H\to0$. Taking $z=\min(\omega_j,H^{5/4}/2)$ and $t=2z$ proves (2) since $2z\omega_j-z^2\ge z\omega_j$. Only the scalar pressure bound is used uniformly. The length limit above is taken for each fixed $P,j$ first.

### A bound using the actual bias

The pressure bound also holds with $\omega_j$ replaced by

~~~math
 \Omega_j=\sup_\psi\limsup_{n\to\infty}
        \frac1n\sum_{i=0}^{n-1}
               \mathbb E[\Re e(\psi(\alpha^{-i}Z))\mid\mathcal C_j],
~~~

where the supremum is over all nontrivial homoclinic characters of $O$. Every expectation is nonnegative by the conditional difference description in (4). For any such character the turns decay exponentially at both ends. Indeed its centered turns solve the recurrence of $P$ exactly far along both tails, since its outputs are integers tending to zero. On either tail the expansion in powers of distinct roots then contains only decaying modes by Vandermonde inversion. Thus the box construction in (7) still applies. For the exponential test take the length limit along a subsequence realizing the upper limit of the mean, then send the box radius to zero and take the supremum over characters. This gives $D_j\ge t\Omega_j-\mathcal P(t)$ for every $t\ge0$, so (2) holds with $\Omega_j$ as well. In particular $\Omega_j\ge\omega_j$ by (6).

## The size needed at the two exponents

Equation (3) follows by summing the $D_j$. The [truncated Gaussian bound (2)–(3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) gives $\Delta_1\ll\sqrt H e^{-\pi^2/(8H)}$ for small $H$. If the limit in (3) is positive for a hyperbolic unit, (2) therefore forces

~~~math
     (1-o(1))\sum_{j=1}^{k-1}\Omega_j\min(\Omega_j,H^{5/4}/2)
          \le C(k-1)\sqrt H e^{-\pi^2/(8H)}+\frac{\epsilon b_1}{k}.
                                                                         \tag{8}
~~~

At $\epsilon=0$ and growing $k$, a positive limit requires $b_1\lt(\ln2)/k$ by identical pairs. The monotone lower bound $b_1\ge\Phi_{\pi^2}(H)$ in the same reference gives $H\to0$ and $k=O(1/H)$. In particular the right side of (8) is then $o(H^4)$. The actual conditional biases must therefore obey

~~~math
                \sum_{j=1}^{k-1}\Omega_j^2
                        \ll k\sqrt H e^{-\pi^2/(8H)} .
~~~

At $\epsilon=1$ the extra term is $b_1/k$, with $b_1\le H$. Again $k=O(1/H)$ on sequences of positive signs with $k\to\infty$, since $b_1\lt k\ln2/(k^2-1)$. The right side of (8) is $O(H/k)$. Splitting the sum at $H^{5/4}/2$ and using Cauchy–Schwarz below that cutoff shows that a positive sign at one fewer collision requires

~~~math
           \frac1{k-1}\sum_{j=1}^{k-1}\Omega_j
              \ll \frac{\sqrt H}{k}+\frac{1}{k^2 H^{1/4}} .
~~~

In particular the first term suffices when $k\ge H^{-3/4}$.

The construction gives strict positivity but permits very small $\Omega_j$, and it gives no such positive constants for units with conjugates on the circle. It does not settle either sign in (3). These are limiting comparisons, and the finite widths in the [one fewer collision test](an-abel-test-one-collision-below-the-square.md#the-rate-at-a-real-exponent) require separate control.
