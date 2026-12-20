# A logarithmic periodic energy bound for all large Fourier orders

A single nonzero Fourier coefficient of sufficiently large order forces the full logarithmic lower bound for the energy of a periodic character. The period may be composite and the order may be a proper divisor. Two determinant estimates remove the previous restriction on the [number of nonzero Fourier coefficients](../2026-12-19/the-nuclear-norm-of-phase-translates-at-critical-pressure.md#composite-periods).

## The cutoff and the energy bound

Let $\alpha$ be a nontorsion algebraic unit with monic minimal polynomial $P$, degree $d$ and log Mahler measure $H$. Put

~~~math
      D=d+\big(d\ln d-\ln|\mathop{\mathrm{disc}} P|\big)_+,
                      \qquad d\le D\le d+d\ln d .
~~~

Let $t$ be a real word of period $q$ with entries in $[-1/2,1/2)$ for which $z=P(S)t$ is integral, where $S$ is forward cyclic shift. Write

~~~math
 \begin{aligned}
   \widehat t(r)&=\sum_{j=0}^{q-1}t_j e^{2\pi\mathrm i jr/q},
     &\qquad \Omega&=\{r\bmod q:\widehat t(r)\ne0\},
     &m&=|\Omega|,
   \\ \Delta&=\sum_{j=0}^{q-1}(1-\cos(2\pi t_j)),
     &E&=\sum_{j=0}^{q-1}t_j^2,
     &\Delta&\le 2\pi^2 E .
 \end{aligned}
~~~

The order at $r$ is $q/\gcd(r,q)$. We use the [exponential pressure](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement)

~~~math
   B_n(s)=\mathbb E_\chi \exp\left(s\sum_{j=0}^{n-1}\Re\chi(\alpha^j)\right),
             \qquad \mathcal P_\alpha(s)=\lim_{n\to\infty}\frac{\ln B_n(s)}n
~~~

under Haar probability on the characters of the additive group $\mathbb Z[\alpha]$. Define

~~~math
    \eta_q=H+\frac{D+d\ln(1+qH/d)}{qH},\qquad
               \epsilon_q=\eta_q+\frac{\mathcal P_\alpha(H)}H .
~~~

**Theorem.** There is an absolute $K$ with the following property. Suppose $H\to0$ and $D=o(qH)$. If $m\ge KD$ or some $r\in\Omega$ has order at least $KD$, then

~~~math
 \boxed{\displaystyle
      2\pi^2 H E\ \ge\ H\Delta
          \ \ge\ \ln(1/\epsilon_q)-\ln\ln(1/\epsilon_q)-O(1).}         \tag{1}
~~~

For a Salem number we also have

~~~math
 \boxed{\displaystyle
      H\Delta\ge\ln(1/\eta_q)-2\ln\ln(1/\eta_q)-O(1).}                 \tag{2}
~~~

The errors are uniform in the word. Both parameters tend to zero since $qH/d\to\infty$ and the pressure theorem gives $\mathcal P_\alpha(H)=o(H)$. The leading coefficient in each logarithmic lower bound is one.

In particular $d\ln(3d)=o(qH)$ suffices, and the order cutoff is always $O(d\ln(3d))$. Along such sequences every word with $HE=O(1)$ satisfies an exact real recurrence of degree less than $KD$ around the entire cycle. Indeed the polynomial with roots the active frequencies is integral, as shown below, and its degree is $m$. For prime periods all nonconstant words obey (1), since any nonconstant frequency has order $q$.

## A Vandermonde estimate on the active frequencies

We first prove the arithmetic assertion, independently of pressure. With the Fourier norm normalized by frequency averaging, let

~~~math
          L_t=\frac1q\sum_{r\bmod q}|\widehat t(r)|.
~~~

For $H$ sufficiently small we claim

~~~math
   L_t\le e^{-2}\quad\Longrightarrow\quad
   m\ll D,\qquad q/\gcd(r,q)\ll D\quad(r\in\Omega).                   \tag{3}
~~~

Take $m>0$ since the other case is immediate. Write $\zeta=e^{2\pi\mathrm i/q}$. We have $\widehat z(r)=P(\zeta^{-r})\widehat t(r)$, and $P$ has no root of unity. Thus $z$ has the same Fourier support. Its integrality implies that the support is invariant under the Galois action, including negation. Write

~~~math
      A(X)=\prod_{r\in\Omega}(X-\zeta^r),\qquad
      B(X)=(X^q-1)/A(X),\qquad
      \sum_{j=0}^{q-1} z_j X^j=B(X)C(X)
~~~

over the integers. This gives $A(S)t=0$ on the cycle. The [integer norm argument](../2026-12-19/the-nuclear-norm-of-phase-translates-at-critical-pressure.md#composite-periods) gives

~~~math
       \prod_{r\in\Omega}|\widehat z(r)|
            \ge\prod_{r\in\Omega}|B(\zeta^r)|
            =\frac{q^m}{|\mathop{\mathrm{disc}} A|}.
~~~

Indeed the product for $C$ is a nonzero integer in absolute value, and differentiating $AB=X^q-1$ gives the equality. By the arithmetic and geometric means, with $R=|\mathop{\mathrm{Res}}(P,A)|\ge1$ and $D_J=|\mathop{\mathrm{disc}} J|$ for a polynomial $J$,

~~~math
                  (m/L_t)^m\le D_A R .                               \tag{4}
~~~

Apply Hadamard to the Vandermonde matrix of **all** the roots of $PA$. Each row at a root $\beta$ has norm at most $\sqrt{m+d}\max(1,|\beta|)^{m+d-1}$. Thus

~~~math
         D_P D_A R^2=D_{PA}
              \le(m+d)^{m+d}e^{2(m+d)H},\qquad D_A\le m^m.
~~~

Combining with (4) gives

~~~math
 \begin{aligned}
    2m\ln(1/L_t)
       &\le 2(m+d)H+(d\ln d-\ln D_P)
             +m\ln(1+d/m)+d\ln(1+m/d)
    \\ &\le 2(m+d)H + D +m .
 \end{aligned}                                                       \tag{5}
~~~

Here $D$ includes the $d$ from $m\ln(1+d/m)\le d$. This proves the first bound of (3), and we retain the additional information

~~~math
                      D_{PA}\ge D_P(m/L_t)^m                         \tag{6}
~~~

by (4) and $R\ge1$.

## From the support size to each order

For a monic squarefree integral polynomial $J$ of degree $a$ and integer $v>a$, the log volume of the first $v-a$ coefficient shifts in $\mathbb R^v$ is at most

~~~math
          (v-1)\ln M(J)+\tfrac12(a\ln v-\ln D_J).                    \tag{7}
~~~

This is the [complementary minor estimate](../2026-12-19/a-common-cyclotomic-recurrence-for-small-character-carries.md#choosing-one-multiple-whose-errors-cost-a-constant). The row space annihilated by evaluation at all the roots has the shifts as a basis. Their minor on the final $v-a$ columns equals one. The complementary evaluation minor on the initial $a$ columns has modulus $\sqrt{D_J}$, so the row volume of the shifts is the evaluation row volume divided by $\sqrt{D_J}$. Hadamard gives (7).

Take an active order $h>d+m$. The first $h-d-m$ shifts of $PA$ give independent integer relations on the $h$ distinct powers of a primitive $`h`$th root. Use the [full-cycle determinant lower bound (1)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) and upper bound (7) with (6). Under $L_t\le e^{-2}$ this gives

~~~math
       \frac{\ln2}{3}(h-d-m)
         < hH+\frac12\left(D+d\ln(h/d)+m\ln(h/m)\right).             \tag{8}
~~~

As $m\ll D$ by (5), if $h/D$ were unbounded the right side divided by $h$ would be at most $H+o(1)$ along a subsequence. Taking $H$ sufficiently small gives a contradiction. For $h\le d+m$ the conclusion is immediate. This proves (3).

## A finite energy bound by sliding a short arc

There is also a direct finite energy inequality. Take $w=\lceil K_0D\rceil$ for a sufficiently large absolute $K_0$, take $H$ sufficiently small, and suppose some active frequency has order $h\ge w$. Then

~~~math
                           E\ge\frac{e^{-8}q}{m+w-1}.                \tag{9}
~~~

To see this, at width $w$ take the lattice of integral multiples of $P$ of degree below $w$, using coefficient vectors. Among its sublattices choose $M$ minimizing

~~~math
                4(w-\mathop{\mathrm{rank}} M)+\ln\det M ,
~~~

using covolume in the span and $\det 0=1$. A minimum exists since squared covolumes are integers. The full lattice and (7) bound the minimum above by

~~~math
           4d+wH+\tfrac12(D+d\ln(w/d)).
~~~

As $d\le D$, for sufficiently large $K_0$ and sufficiently small $H$ this is below $w/10$. Hence $M$ has rank at least $39w/40$ and log covolume per rank below $(\ln 2)/3$.

Every consecutive window of $t$ of width $w$ pairs integrally with $M$. If the window has squared norm below $e^{-8}$ it annihilates $M$ by the [kernel argument (5)](../2026-12-19/a-common-cyclotomic-recurrence-for-small-character-carries.md#choosing-one-multiple-whose-errors-cost-a-constant). Indeed, if the pairing is nonzero its kernel in $M$ has rank one less and covolume at least $e^{-4}\det M$ by minimality. A generator modulo this kernel projects perpendicular to it with length at most $e^4$, too short to pair to a nonzero integer.

If (9) fails, some consecutive $m+w-1$ terms of the periodically extended word have energy below $e^{-8}$ by averaging over their starting point. For every polynomial $a\in M$, sliding the window now gives $m$ consecutive zeros of $a(S)t$. This word has at most $m$ Fourier modes, so a Vandermonde matrix forces it to vanish everywhere. Thus every element of $M$ vanishes at the primitive root for the active order $h$. Padding to length $h$ contradicts the full-cycle determinant bound. This proves (9), even when the arc visits a position more than once.

## The finite cost in the pressure estimate

We give the finite estimate that allows the discriminant saving in $\eta_q$. Take $q\ge d$ and $0\le s\le2H$ with $H$ sufficiently small. Then

~~~math
       \ln B_q(s)\ge q(\ln(1+s)-H)
                  -O\big(D+d\ln(1+qH/d)\big).                       \tag{10}
~~~

Choose independent Bernoulli digits $X_j$ with common variance $\sigma^2=s/(2(1+s))$. The [biased collision identity](../2026-12-19/the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit) and $e^{s\cos y}\ge 1+s\cos y\ge0$ give

~~~math
      B_q(s)\ge(1+s)^q\Pr(Y=Y')\ge(1+s)^q e^{-\mathsf H(Y)},
                   \qquad Y=\sum_{j=0}^{q-1}X_j\alpha^j .
~~~

Here $Y'$ is an independent copy, $\mathsf H$ is Shannon entropy in nats, and the second inequality is Jensen's inequality for the probability of the realized value.

Identify $Y$ with its integer vector in the power basis of $\mathbb Z[\alpha]$. Write $C$ for the $d$ by $q$ matrix of the basis coordinates of the powers and $G=CC^{\mathsf T}$. Multiplying $C$ by the square Vandermonde matrix at the conjugates gives the full evaluation matrix through exponent $q-1$. Thus Hadamard gives

~~~math
                   \tfrac12\ln\det G\le qH+\tfrac12(d\ln q-\ln D_P).
~~~

Each block of $d$ consecutive columns is unimodular because multiplication by $\alpha$ is an integral automorphism. Among $\lfloor q/d\rfloor$ disjoint blocks there is one, say $J$, with

~~~math
            \mathop{\mathrm{tr}}(G^{-1}JJ^{\mathsf T})
                 \le d/\lfloor q/d\rfloor\le 2d^2/q ,
~~~

since the sum of the traces is at most $d$. In the [cube smoothing argument](../2026-12-19/a-fourth-power-correction-for-binary-entropy-across-a-doubling.md#repeating-a-list) use this particular block. For $U$ independent uniform on the centered unit cube, the differential entropy of $Y+JU$ is $\mathsf H(Y)$ since the translated cells have volume one and disjoint interiors. After multiplication by $G^{-1/2}$ the covariance has trace at most $d\sigma^2+d^2/(6q)$. Gaussian maximal entropy and the arithmetic and geometric means for the covariance eigenvalues give

~~~math
 \begin{aligned}
        \mathsf H(Y)&\le \tfrac12\ln\det G
                    +\tfrac d2\ln(2\pi e(\sigma^2+d/(6q)))
       \\ &\le qH+O\big(D+d\ln(1+qH/d)\big).
 \end{aligned}
~~~

This proves (10).

## Keeping the dependence on the Fourier norm

The [periodic translation inequality (4)](../2026-12-19/the-nuclear-norm-of-phase-translates-at-critical-pressure.md#the-logarithmic-cost-of-translating-a-phase-orbit) was stated for a Fourier norm bounded away from zero. We keep this norm in its proof to quantify the loss for small supports.

Assume $m>0$. The character orbit with phases $2\pi t_j$ exists since choosing the first $d$ values on the power basis and propagating by $P$ gives this orbit modulo one, in both directions by the unit constant term. Write $u_j=e^{2\pi\mathrm i t_j}-1$, $L=q^{-1}\sum_r|\widehat u(r)|$ and $L_0=\min(1,L)$. If $L<1$, the power series for $\ln(1+u)$ converges in the Fourier norm, since pointwise multiplication is frequency convolution with normalized measure. This logarithm is $2\pi\mathrm i t_j$ at each position by centering and $|u_j|<1$. Thus $2\pi L_t\le-\ln(1-L)$, giving $L_0\gg\min(1,L_t)$ in all cases.

For $s>0$ and $0<b<1$ we claim

~~~math
        1-\frac{(\ln B_q)'(s)}q\le b
             \quad\Longrightarrow\quad
             s\Delta\ge \ln(1/b)+2\ln L_0-O(1).                      \tag{11}
~~~

Use the tilted law of $\chi$ in $B_q(s)$, put $X_j=\chi(\alpha^j)-1$ and take an independent uniform index $i\bmod q$. Then $`\mathbb E\|X\|_2^2\le2qb`$. On the cycle take the matrices $A_{ij}=a_{j-i}$ and $`A'_{ij}=a_{j-i}u_{j-i}`$ with

~~~math
     a_k=\frac1q\sum_{r:\widehat u(r)\ne0}
               \zeta^{rk}\frac{\overline{\widehat u(r)}}{|\widehat u(r)|}.
~~~

Thus $\sum_k a_k u_k=L$. By diagonalization on the cycle $A$ has operator norm at most one, and $A'$ has norm at most $L$ since its symbol is a normalized convolution with $\widehat u$. Under the joint law the event $|(AX)_i|\ge L/2$ has probability at most $8b/L^2$.

Translate $\chi$ at index $i$ by the character with phases $2\pi t_{j-i}$ at $\alpha^j$. This changes the statistic to $(AX)_i+(A'X)_i+L$. Since $\mathbb E|(A'X)_i|^2\le2bL^2$, the event under the translated law has probability at least $1-C b/L_0^2$. The relative entropy of the translated joint law against the original one is at most $s\Delta$. Indeed subtracting log densities and averaging over $i$ gives $s\Delta$ times the average of $\mathbb E\Re\chi(\alpha^j)$, since inversion symmetry kills the sine terms.

If $v=b/L_0^2$ is small, restricting relative entropy to the event and its complement gives

~~~math
          s\Delta\ge(1-Cv)\ln(1/(8v))-\ln2
                      \ge \ln(1/v)-O(1).
~~~

For larger $v$ the last bound is immediate by nonnegativity. This proves (11).

## The logarithmic lower bound

Take $K$ larger than both constants in (3). Under either size hypothesis in the theorem we have $L_t>e^{-2}$, hence $L_0\gg1$.

Write $R_0=\ln(1/\epsilon_q)$, $\delta=1/R_0$ and $s=(1+\delta)H$. By (10) and the upper bound $\ln B_q(H)\le q\mathcal P_\alpha(H)$ from supermultiplicativity, convexity gives

~~~math
      \frac{(\ln B_q)'(s)}q
            \ge\frac{\ln B_q(s)-\ln B_q(H)}{q\delta H}
            \ge 1-O(\epsilon_q/\delta).
~~~

Apply (11) with $b=C\epsilon_q R_0$ for a sufficiently large absolute $C$. Dividing by $1+\delta$ gives $H\Delta\ge R_0-\ln R_0-O(1)$, proving (1).

For a Salem number now take $R_0=\ln(1/\eta_q)$, $\delta=1/R_0$, $s_1=(1+\delta)H$ and $s_2=(1+2\delta)H$. The [estimate at one real expanding conjugate (1)](../2026-12-19/the-critical-pressure-at-one-real-expanding-conjugate.md) gives

~~~math
           \ln B_q(s_1)/(qH)\le\delta+O(H/\delta).
~~~

Indeed the expanding conjugate has modulus $e^H$, and replacing the product of $1+s_1\cos y$ by exponentials costs $O(qH^2)$ in its log integral. By (10), $\ln B_q(s_2)/(qH)\ge 2\delta-O(\eta_q)$. The secant between $s_1$ and $s_2$ now gives the premise of (11) at $s_2$ with $b=C\eta_q R_0^2$. Dividing by $1+2\delta$ proves (2).

Finally, without either size hypothesis, (5) gives $2\ln L_0\ge-(D+2dH)/m-O(1)$. The same applications of (11) yield, for every nonzero word,

~~~math
       H\Delta\ge \ln(1/\epsilon_q)-\ln\ln(1/\epsilon_q)
                      -\frac{D+2dH}{m}-O(1),                         \tag{12}
~~~

and the same subtraction from the right side of (2) in the Salem case. In particular bounded $HE$ forces $m=O(D/\ln(1/\epsilon_q))$. These estimates leave open how to construct a word of small energy and large Fourier order for every hypothetical small-measure unit.
