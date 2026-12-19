# A second difference bound at the minimum match count

We give an unconditional lower bound with an explicit second term. It holds for every prime and multiplier, without checking the two regularity conditions in the [normal tail application](the-pi-over-eight-bound-with-the-normal-tail-factor.md). It uses one additional sum of second differences. For ordinary prime cycles we reduce the open question to raising the coefficient in this bound from $100/9$ to any number greater than $12$.

## Statement

Use the [integer matches](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question) at an odd prime $p$. Let $D=D(1)$ and define

~~~math
 \begin{gathered}
     e(v)=1-\frac1Z\sum_{s,x}\sqrt{F_s(x)F_s(x+v)},
     \\ S=\sum_{i\lt m} e(y^i),\qquad
     B=\sum_{i\lt m}(8 e(y^i)-2 e(2y^i)),
     \\ W_m=J(m)+\max\left(D,\frac2{\sqrt\pi}\sqrt{\frac Sm}\right)+B .
 \end{gathered}
~~~

Here $B$ is the sum of squared second differences of the normalized square roots of the cut laws, averaged with weights $Z_s/Z$. Write $L=\ln m$, $l=\ln(m/2)$, $G(z)=2\Phi(-\sqrt z)$ for the standard normal distribution function $\Phi$, and

~~~math
                 b(m)=2\sqrt{\frac{l}{\pi m}}+G(l).
~~~

**Lower bound.** Uniformly as $m\to\infty$,

~~~math
          \boxed{\displaystyle
                 W_m\ge b(m)+\left(\frac{100}{9}-o(1)\right)
                                         \frac{L^2}{m}.}              \tag{1}
~~~

This holds even if we remove $D$ from the maximum. More generally we can take any probability arrays, weights and translation directions in a finite abelian group, as in the [normal tail inequality](a-normal-tail-lower-bound-for-matched-subsets-in-an-abelian-group.md#two-quantities-from-individual-directions).

**Upper bound under failure of uniform growth.** If uniform exponential ordinary subset growth fails, then for every sufficiently large $m$ there are arbitrarily large primes and multipliers of order at least the bit length with

~~~math
          \boxed{\displaystyle
                 W_m\le b(m)+(12+o(1))\frac{L^2}{m}.}                 \tag{2}
~~~

Thus to prove growth it suffices to replace $100/9$ in (1) by any fixed number greater than $12$, even along just an unbounded set of $m$ and for sufficiently large primes depending on $m$, using only the eligible multipliers. Conversely if growth holds, the [one-bit comparison](a-power-saving-test-using-only-matches-between-binary-subsets.md#why-growth-gives-a-fixed-margin) gives a uniform positive lower bound on $D$. Since total variation is at most the Euclidean distance of square roots, $D^2\le 2e(1)$. Then the first term of $B$ alone is bounded below, by Cauchy–Schwarz applied to the second difference against the square root. So either version of the test suffices. Neither (1) nor (2) identifies the exact optimal coefficient for the prime cycle problem.

## A second difference inequality with a sharp constant

We first prove

~~~math
              B\ \ge\ \frac{25}{9m}(2S-B/6)^2.                      \tag{3}
~~~

Let $g$ be a positive periodic $C^1$ function, piecewise quadratic, and integrate over a period. Integration of the derivative of $(g')^3/g$ gives

~~~math
          \int g''(g')^2/g=\tfrac13\int(g')^4/g^2 .
~~~

Hence for every real $a$,

~~~math
    0\le\int\left(g''+ag-\frac23\frac{(g')^2}{g}\right)^2
        =\int (g'')^2+a^2\int g^2-\frac{10}{3}a\int (g')^2 .
~~~

The inequality on the right extends to nonnegative $g$ by adding a positive constant and sending it to zero.

For each phase, direction and translation cycle, let $f_j$ be the successive values of the square root of the probability on the cycle. Extend them periodically as a step function with value $f_j$ on $[j,j+1)$. Average twice over the preceding unit interval to obtain $g$. Then $g$ is nonnegative with the regularity just used, and $\int g^2\le\sum_j f_j^2$. Write $d_j=f_j-f_{j-1}$ and $`B_*=\sum_j(d_j-d_{j-1})^2`$. On each unit interval $g'$ interpolates linearly between $d_{j-1}$ and $d_j$, so

~~~math
         \int(g'')^2=B_*,\qquad
         \int(g')^2=\sum_j d_j^2-B_*/6 .
~~~

Sum the inequality for $g$ with a common $a$, using the phase weights. This gives $0\le B+ma^2-(10/3)a(2S-B/6)$. Minimization proves (3).

## The minimum

We may work along any sequence where $J(m)+2\sqrt{S/(\pi m)}+B\le b(m)+O(L^2/m)$, since every violation of (1) would give such a sequence. Then $S\le(1+o(1))L$, $B=O(\sqrt{L/m})$ and $(1+S)B=o(1)$. By the first [normal tail bound](a-normal-tail-lower-bound-for-matched-subsets-in-an-abelian-group.md#two-quantities-from-individual-directions),

~~~math
                 J(m)\ge(1-o(1))G(\max(1,S)).
~~~

Since $G(z)\gg e^{-z/2}/\sqrt z$ for $z\ge1$ and $J(m)=O(\sqrt{L/m})$, it follows that $S\sim L$. Now keep the error in that same bound in additive form,

~~~math
             J(m)+B\ge G(S)+(1-C(1+S)G(S))B
                           =G(S)+(1-o(1))B .
~~~

The function $2\sqrt{S/(\pi m)}+G(S)$ has minimum $b(m)$ at $S=l$, by differentiation. Substituting (3) gives (1).


## Why arbitrary arrays stop at this coefficient

The coefficient $100/9$ in (1) is attained asymptotically even for directions given by eligible powers in a prime field if the probability array is free. We include the construction to distinguish the role of the return counts from that of the directions.

On the real line take $g(x)=\cos^3(\pi x)$ for $|x|\le1/2$ and zero elsewhere. This is $C^2$ with Lipschitz second derivative. On its positive interval it satisfies $g''+3\pi^2 g-(2/3)(g')^2/g=0$. Direct integration gives

~~~math
   \int g^2=\frac5{16},\qquad
   A=\frac{\int(g')^2}{2\int g^2}=\frac{9\pi^2}{10},
   \qquad \frac{\int(g'')^2}{\int g^2}=\frac{100}{9} A^2 .
~~~

For an integer $r$ take the probability on the integers with square root $f_j$ proportional to $g(j/r)$. For a unit shift write $E=1-\sum_j f_j f_{j+1}$, and let $B_1$ be the squared norm of the centered second difference. By the first and second difference quotients and Riemann sums with mesh $1/r$,

~~~math
       E=A/r^2+O(r^{-3}),\qquad B_1=(100/9+o(1))E^2 .
~~~

The total variation from the unit shift is $f_0^2\sim16/(5r)$ by unimodality. Since $16/5<2\sqrt{A/\pi}$, the maximum in $W_m$ will select the square root term.

Take $m$ independent copies with the coordinate unit vectors for directions. Choose $r$ nearest to $\sqrt{Am/l}$. Then $S=mE=l+O(L^{3/2}/\sqrt m)$, $B=mB_1$ and

~~~math
                       J=G(S)+O(L/m).
~~~

For clarity, the [Fourier factor (7)](the-pi-over-eight-bound-with-the-normal-tail-factor.md#the-random-match-to-additive-accuracy) gives the integral of $P(v)^m$ against $dv/(\pi(1+v^2))$, with $Q\ll B_1\ll E^2$. For $|v|\le L$ replacing it by the Gaussian integrand costs $O(m(1+L^4)E^2 e^{-(m-1)E/2})=o(L/m)$. Up to $c/\sqrt E$ beyond $L$ use $P(v)\le1-v^2 E/4$ for small absolute $c$, and on the remaining tail use $P(v)^m\le e^{-mE/2}$ at integrated cost $`O(\sqrt E\,e^{-S/2})`$. The Gaussian tail past $L$ is negligible. This proves the claimed estimate. Both $G(S)$ and the square root term differ from their values at $l$ by $O(L/m)$, so

~~~math
                  W_m=b(m)+(100/9+o(1))L^2/m .
~~~

For each fixed $m$ this calculation is realized at every sufficiently large prime. Choose an integer $R$ with $r+5<R<p^{1/(2m)}$ whose order modulo $p$ is at least $n=\lceil\log_2 p\rceil$. At most $\sum_{j<n}j$ positive residues are excluded by the order condition, which leaves such a choice. Map the support by $(j_i)\mapsto\sum_{i<m} j_i R^i\bmod p$. This map is injective even on the box enlarged by two in each direction. Differences of coordinates have magnitude less than $R$ and the absolute value of the corresponding integer difference is less than $p$. Successive reduction modulo $R$ proves injectivity. Thus every shift in the computation gives the same match or inner product as before, with $y=R$. The probabilities in this example were prescribed independently of the ordinary return counts.
## Computing the coefficient for ordinary returns under failure of growth

Use the construction in [Theorem 2](the-pi-over-eight-bound-with-the-normal-tail-factor.md#two-checks-on-the-counts) with $|mH-l|\le m^{-2}$, $H=\ln M(\beta)$, and prime extension degree $k>m^5$. For both possible class lengths $a$ require the log cost per digit of a return in base $\beta$ to be at most $H+H^3$. This is allowed by the [box count](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length) since the prime is chosen last. Equations (3) and (6) of the cited theorem already give

~~~math
    J(m)+\max\left(D,2\sqrt{S/(\pi m)}\right)=b(m)+O(L/m).
~~~

It remains to compute $B$.

### One class including the clock

At either length $a$ concatenate independent returning words and include a uniform phase in the state. Denote the law just after a digit by $\mu(t,z)=\mu_t(z)/a$, and the law conditioned on that digit being zero by

~~~math
        \nu(t,z)=\frac{q_t}{a\bar q}\nu_t(z),\qquad
        q_t=\Pr(\xi=0\mid t),\qquad \bar q=\mathbb E_t q_t .
~~~

Here $\mathbb E_t$ uses the uniform phase and $\nu_t$ conditions at fixed phase. Write $f=\sqrt\mu$, $\phi=\sqrt\nu$, and let $T$ translate the argument $z$ by one, leaving $t$ fixed. We show

~~~math
           \|(T+T^{-1}-2I)f\|_2^2=(12+o(1))H^2.                     \tag{4}
~~~

We detail the transfer of the [stationary square root expansions](two-generator-energies-of-the-square-root-of-the-stationary-law.md#expanding-the-square-roots) since the clock and the conditioning matter here.

On a zero edge into $z$, write $u,r$ for the signed bias and nonzero probability at the forward departure, and $v,s$ for the reverse ones at the destination. They use the phase as well. The [stationary return construction](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words) has entropy cost equal to the log return cost per digit in each direction. The [transition theorem (2)](the-transition-law-on-a-finite-graph-of-carries.md#a-stationary-process-on-a-finite-set) applies with the clock included. Its innovation is centered conditional on the enlarged past and the two-sided shift is still unitary. Thus before conditioning at the corresponding endpoint,

~~~math
     \mathbb E u^6=O(H^3),\qquad
     \mathbb E u^2=H+O(H^2),\qquad
     2r-1=u^2-H+O_{L^2}(H^{3/2}),
~~~

and likewise for $v,s$. In particular $\bar q=1/2+O(H^{3/2})$ and the two endpoint densities after conditioning are bounded and tend to one in second norm.

Set $U=u/\sqrt H$, $V=v/\sqrt H$ and $A_0=U-V$ under $\nu$. Then

~~~math
                    A_0\ \Longrightarrow\ N(0,2) .
~~~

Indeed by the [unit displacement formula](the-individual-and-averaged-drops-on-the-same-ordinary-cuts.md#resolving-the-unit-displacement) the difference $u-v$ equals $`-d_0^*X(z)`$ up to $O(H)$ in second norm, where $X$ comprises the expanding and contracting coordinates. By the [innovation estimate (6)](a-square-root-test-for-matches-at-every-large-block-length.md#a-unit-step-at-one-phase) and the [characteristic function comparison](the-pi-over-eight-bound-with-the-normal-tail-factor.md#a-more-accurate-unit-displacement), this linear observable divided by $\sqrt H$ tends to that normal under $\mu$. The density change gives the same limit under $\nu$. The sixth moment bounds imply convergence of the second and fourth moments of $A_0$.

### The change of density and the second difference

At sites of positive $\nu$ mass the ratio identity is

~~~math
            \frac{T^{\pm1}\phi}{\phi}
                =\sqrt{\frac{r\pm u}{1-r}\frac{s\mp v}{1-s}} .
~~~

Indeed the zero-edge mass is proportional to the product of a prefix weight at the departure and a suffix weight at the destination. The forward odds compare suffix weights and the reverse odds compare prefix weights. The two factors of two from the zero digit cancel those from the signed probabilities. This argument includes the first and last phases.

For precision, outside sites with positive $\nu$ mass and $|u|,|v|,|r-1/2|,|s-1/2|\le1/10$ the mass under both $\nu$ and $\mu$ is $o(H^2)$. For $\nu$ use the sixth moments and the two squared errors of order $H^3$. For $\mu$ use the reverse zero probability, which is at least $2/5$ except on a set of $\mu$ mass $o(H^2)$. The translated $\nu$ masses of the bad set are also $o(H^2)$ since a good neighbor has both adjacent masses comparable to its own by the ratio identity. Thus as in the [square root expansions (4)–(5)](two-generator-energies-of-the-square-root-of-the-stationary-law.md#expanding-the-square-roots), in counting measure,

~~~math
 \begin{aligned}
   T^{\pm1}\phi
        &=\phi\left(1\pm\sqrt H A_0+H(A_0^2/2-2)\right)
                                              +o_{\ell^2}(H),
   \\ f&=\phi+\tfrac H2\phi(V^2-1)+o_{\ell^2}(H).
 \end{aligned}                                                       \tag{5}
~~~

In the first line the two logarithms inside the radical expand to $\pm2u-2H$ and $\mp2v-2H$ up to $o_{L^2(\nu)}(H)$ on good sites. In the second use $f/\phi=\sqrt{\bar q/(1-s)}$. The squared normalized remainders tend to zero in mean by the sixth moments and the uniform integrability of $(2s-1)^2/H^2$ and $(2r-1)^2/H^2$, which follows from the transition estimates above.

The correction $\phi(V^2-1)$ changes by $o(1)$ in Euclidean norm under either unit shift. To see this, truncate $V^2-1$ at a fixed level, using the sixth moment to remove the truncation at the end. Under $\nu$, $V$ differs by $o(1)$ in probability from the linear reverse predictor $`-b^*W(z)/\sqrt H`$ of the [embedding coordinates](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time). This follows from the reverse bias estimate used in the unit displacement formula. The predictor changes by $O(\sqrt H)$ under the shift since $W(1)=-b$ and $`\|b\|^2=1-e^{-2H}`$. The first line of (5) gives $`\|T\phi-\phi\|_2=o(1)`$, hence also convergence to zero in total variation for the shifted $\nu$. This transfers the predictor approximation to the neighboring site. The bounded truncated factor therefore changes by $o(1)$ in second norm under $\nu$, proving the assertion.

It follows that the second difference of $f$ equals $H\phi(A_0^2-4)+o_{\ell^2}(H)$. For $Y\sim N(0,2)$ we have $\mathbb E(Y^2-4)^2=12$. This proves (4).

### Averaging the classes with the actual weights

Write $b_t$ for the squared second difference of $\sqrt{\mu_t}$ divided by $H^2$. The variables $b_t$ under uniform phase are uniformly integrable. Indeed by (5) and the last comparison they differ in first norm by $o(1)$ from

~~~math
            \frac{q_t}{\bar q}\mathbb E_{\nu_t}(A_0^2-4)^2 ,
~~~

by Cauchy–Schwarz on the two vectors restricted to each phase and then summed over phases. The displayed variables have bounded moments of order $3/2$ by conditional Jensen and the sixth moments. Also $q_t$ tends to $1/2$ in first norm by the estimate on $s$. Hence (4) still gives $12+o(1)$ for the mean of $b_t$ weighted by $q_t$. For $\sqrt{\nu_t}$ the corresponding weighted mean is bounded by (5).

Now use the [product of cut laws (4)](a-square-root-test-for-matches-at-every-large-block-length.md#what-a-cut-sees). Each retained residue class supplies a complete list of its phases. The weights $Z_s$ within this list are proportional to $q_t$ since the omitted position conditions one digit to zero in a return. At each cut the $m-1$ full factors contribute the same squared second difference and the omitted factor contributes its own. The exceptional cuts have weight $O(m/k)$ and contribute $O(m^2/k)$ in total. Thus

~~~math
          B=(12+o(1))mH^2+O(m^2/k)
                         =(12+o(1))L^2/m .
~~~

This proves (2). The remaining task is to force a larger value for genuine return counts, or exclude the simultaneous asymptotics used here.
