# One field and the initial interval of rate loss in a prime cycle

## The length of the interval

Take a prime $p$ of $N$ bits and a multiplier $x$ of order at least $N$. Put $`J=\lfloor\log_2 N\rfloor`$. Use dyadic indices as in the [conditional entropy inequality](conditional-entropy-across-all-later-middle-cuts.md#the-finite-experiment),

~~~math
\begin{aligned}
  n_j&=2^j,\qquad A_j=\sum_{t=0}^{n_j-1}\{0,x^t\},\qquad S_j=\ln|A_j|,
  \\ s_j&=S_j/n_j,\qquad \ell_j=\ln(1/s_j),\qquad
  \delta_j=s_j-s_{j+1},\qquad Z_j=2n_j\delta_j=2S_j-S_{j+1}.
\end{aligned}
~~~

Use $0\le j\le J$ for the counts and $`0\le j<J`$ for the decreases. By concatenation and monotonicity, $`s_j/2\le s_{j+1}\le s_j`$. Take $`I<J`$ with $`s_I\le\tau`$ for a sufficiently small absolute $\tau$. No minimizing hypothesis is made. All the following comparisons are within the given prime cycle.

There is a **single** nontorsion algebraic unit $\alpha$ reducing to $x$ for the [simultaneous height estimates](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#one-field-for-every-small-dilate) at every $I\le j\le J$. Use its minimal polynomial $P$, degree $d$, log Mahler measure $H$ and absolute polynomial discriminant $\Delta$. In particular,

~~~math
 \boxed{\displaystyle
       H\le s_J,\qquad
       d\ll \min_{I\le j\lt J}\frac{s_j^{1/3}Z_j}{\ell_j}.}              \tag{1}
~~~

Put

~~~math
 a_j=\left\lceil\log_2\frac{n_j}{\sqrt{d\Delta^{1/d}}}+2\right\rceil,
 \qquad r_j=s_j-s_J.
~~~

These integers $`a_j`$ are positive, $`a_I\le I+2`$ and $`a_{I+t}=a_I+t`$. The following estimates localize the decrease in the rate itself and in its logarithm.

~~~math
 \boxed{\begin{aligned}
   r_{I+t}&\le \frac{d\ln 2}{n_I}(a_I+t)2^{-t}
                      &&(0\le t\le J-I),
   \\ \sum_{j=I}^{J-1}(j-I)\delta_j
      &\ll \frac{a_I d}{n_I}
       \ll \frac{a_I s_I^{1/3}}{\ell_I}\delta_I .
 \end{aligned}}                                                        \tag{2}
~~~

For the logarithmic estimate use

~~~math
  W=\left\lceil\log_2\left(1+\frac{a_I d}{n_I s_J}\right)\right\rceil .
~~~

Then

~~~math
 \boxed{\begin{aligned}
 W &\le 4\log_2(2+a_I)-3\log_2\ln(2+a_I)+O(1),
 \\ \ln\frac{s_I}{s_J}
  &=\sum_{j=I}^{\min(J,I+W+q)-1}
             -\ln\left(1-\frac{Z_j}{2S_j}\right)
                         +O((1+q)2^{-q})\qquad(q=0,1,2,\ldots).
 \end{aligned}}                                                        \tag{3}
~~~

In particular, take $I$ to be the **first** crossing of $\tau$. Then $`\tau/2<s_I\le\tau`$, and $`\ell_J=\ln(N/\ln|\sum_{t=0}^{N-1}\{0,x^t\}|)+O(1)`$ by comparison with the last dyadic width. Thus the sum over just the first $`4\log_2(2+I)+O(1)`$ indices beginning at this crossing accounts for the entire logarithmic loss up to $`O_\tau(1)`$. If the crossing is absent or occurs only at $J$, the logarithmic loss is already bounded. The length in (3) can be smaller than this bound, depending on the discriminant and the loss at the first index. Indeed (1) gives

~~~math
         2^W\ll 1+\frac{a_I s_I^{1/3}\delta_I}{\ell_I s_J}.
~~~

## A single marked factor

At each width $`n_j`$, $I\le j\le J$, let $`G_j`$ be the monic gcd of the greatest-rank ordinary optimizer at price $\ln\sqrt 2$ in the modular relation lattice. For $j=J$ use the actual two-block loss $`2S_J-\ln|A_J+x^{n_J}A_J|`$ when applying the scalar estimates, which only require $`p>2^{n_J-1}`$ and order at least $`n_J`$. By the [ordinary optimizer estimates](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) we have

~~~math
         G_j\mid G_I,\qquad \deg G_I\le k_I\ll S_I,
~~~

where $`k_I`$ is the ordinary codimension at $`n_I`$. Indeed padding any earlier optimizer embeds it in the later one by determinant submodularity, so the later gcd divides each earlier gcd. Each $`G_j`$ vanishes at $x$ modulo $p$.

Use the [marked-gcd construction (8)–(9)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#a-single-factor-chosen-before-testing-the-dilates) at **width $`n_I`$**. Its family consists of the monic divisors $B$ of $`G_I`$ vanishing at $x$ for which

~~~math
        h(V_B(n_I))+k_I\ln3<\tfrac12\ln p.
~~~

Here $`h(V_B(m))`$ is the log volume in power-basis coordinates of the zonotope of the first $m$ powers modulo $B$. The family has a common irreducible factor $P$ vanishing at $x$.

At every width $`n_j`$ the proof of the simultaneous estimates uses $`G_j`$, a scalar divisor $`F_w`$ from the consecutive equal codimensions, and the pair divisors $`D_y`$ from its (7) for the qualifying slopes. **All of these are in the family at $`n_I`$.** Indeed each is a divisor of $`G_j`$ vanishing at $x$. Its log volume at $`n_j`$ is $`O(S_j)`$ by the bounds there for these three types of divisors. Shortening to $`n_I`$ only deletes generators of the zonotope, which still includes a basis since $`\deg B\le k_I<n_I`$. As $`S_j\le \tau n_J`$ and $`k_I\ll \tau n_I`$, the displayed strict inequality holds on choosing $\tau$ small enough.

Thus the proof of the individual height and support comparisons at every width works with this $P$. The reduction of $\alpha=T\bmod P$ is chosen once, since all slope lifts are ratios with denominators nonvanishing at $x$. The [degree estimate (1) for each marked factor](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) gives (1), including the measure bound from $`G_J`$.

## Proof of the time bounds

The binary count at $x$ is at most the count at $\alpha$. The [remainder determinant bound (6)](two-explicit-polynomials-for-the-abel-sum-of-binary-counts.md#choosing-the-block-size), which is just a volume bound at a monic polynomial of degree $`d\le n_j`$, gives

~~~math
 \begin{aligned}
  0\le X_j=S_j-n_jH
     &\le \tfrac d2\ln n_j+\tfrac12\ln\binom{n_j}{d}
                       -\tfrac12\ln\Delta+d\ln2
     \\ &\le d\ln\frac{n_j}{\sqrt{d\Delta^{1/d}}}+d(\tfrac12+\ln2)
      \le d a_j\ln 2 .
 \end{aligned}                                                       \tag{4}
~~~

Nonnegativity follows from $`H\le s_J`$. Since $`\tfrac12+\ln2<2\ln2`$, this proves positivity of $`a_j`$. We have $`n_j r_j\le X_j`$, giving the first line of (2). The second follows by summing the first over $t\ge1$ through $J-I$, since $`\sum_{t=1}^{J-I}r_{I+t}=\sum_{j=I}^{J-1}(j-I)\delta_j`$.

To bound $W$, first suppose $`s_I<2s_J`$. Then $`d/n_I\ll s_I`$ by (1), so $`W\le\log_2(2+a_I)+O(1)`$. Otherwise, let $j=I+t$ be the last index with $`s_j\ge 2s_J`$. Thus $`2s_J\le s_j<4s_J`$. By (1) and (4),

~~~math
    n_j s_j/2\le d(a_I+t)\ln2,\qquad
    d\ll n_j s_j^{4/3}/\ell_j.
~~~

The first inequality and $`d\le n_I`$ give $`2^t\ll(a_I+t)/s_J`$, so $`t\ll\ln(2+a_I)+\ell_J`$. Combining both inequalities gives

~~~math
       \ell_J s_J^{-1/3}\ll a_I+t
                         \ll a_I+\ell_J .
~~~

Here $`\ell_j=\ell_J+O(1)`$. Since $`s_J\le\tau`$ is sufficiently small, the last term can be absorbed. Consequently

~~~math
                   s_J\gg \left(\frac{\ln(2+a_I)}{a_I}\right)^3
                                \qquad(s_I\ge 2s_J).                 \tag{5}
~~~

Indeed if $`s_J<a_I^{-1}`$ then $`\ell_J>\ln a_I`$, and otherwise the bound already holds. In both cases for $`s_I/s_J`$ this proves the bound for $W$ in (3).

If $`I+W+q<J`$, use (2) at $t=W+q$ to obtain

~~~math
        \ln(s_{I+t}/s_J)\le r_{I+t}/s_J
             \le (\ln2)(1+t/a_I)2^{-q}\ll(1+q)2^{-q}.
~~~

Otherwise the full sum in (3) telescopes exactly. This proves (3).

When $`s_I\ge2s_J`$, we also have $`n_I/d\le 2 a_I\ln(2)/s_I`$ by (2). Combining this with (5) in the definition of $`a_I`$ gives

~~~math
             a_I\ln2=\tfrac12\ln(d/\Delta^{1/d})+O(\ln(2+a_I)).
~~~

In particular, unbounded logarithmic loss after the first crossing forces $d/\Delta^{1/d}$ to be unbounded.

## Removing all later weights in the conditional entropy inequality

Use the [finite inequality (1)](conditional-entropy-across-all-later-middle-cuts.md#the-finite-experiment) with the integers $`a_j`$ above. For a law $U$ supported on $`A_I`$ write

~~~math
      F_k(U)=\mathsf H\big((U_t+2U_{t-1})_{t=1}^k\big)-k\mathsf H(U),
     \qquad w_I=\min(1,k/a_I),
~~~

where $`U_0,\ldots,U_k`$ are independent with law $U$. For every integer $k\ge1$,

~~~math
 \boxed{\displaystyle
      (1-O(1/\ell_I))\, n_I(s_I-s_J)
           \le F_k(U)/w_I+S_I-\mathsf H(U).}                         \tag{6}
~~~

In particular, choosing $U$ uniform on $`A_I`$ and $k=1$ bounds the **total** further decrease by the entropy gain from one independent addition at the initial width, multiplied by $`(1+O(1/\ell_I))a_I/n_I`$.

Indeed for each $`j<J`$ with $j\ge I$ use the [fiber proof (19)–(20)](a-finite-list-of-tests-for-the-middle-state-at-every-prime.md#a-single-addition-test-on-the-middle-states). The same field is available by (1) and its proof. Take $l$ maximal with $`1\le l\le a_j`$ and $`d l\ln2\le5S_j`$. It exists by (1). If $`l<a_j`$ then $`d l\ln2>5S_j-d\ln2>S_j`$. Otherwise (4) gives $`X_j\le d l\ln2`$. Thus the log maximum fiber in that proof for either sign is $`O(Z_j/\ell_j)`$. With $`w_j=\min(1,k/a_j)`$ the finite inequality gives

~~~math
      (1-O(1/\ell_I))\sum_{j=I}^{J-1} w_j\delta_j
            \le \frac{F_k(U)+w_I(S_I-\mathsf H(U))}{n_I}.
~~~

Since $`w_{I+t}\ge w_I a_I/(a_I+t)`$, (2) bounds the difference between $`w_I r_I`$ and the sum on the left before its prefactor by

~~~math
     \frac{w_I}{a_I}\sum_{j=I}^{J-1}(j-I)\delta_j
       \ll w_I \frac{s_I^{1/3}}{\ell_I}\delta_I
       \le w_I \frac{s_I^{1/3}}{\ell_I}r_I.
~~~

This proves (6). The argument bounds the loss outside the interval in (3). It leaves open the uniform bound for the loss inside that interval.
