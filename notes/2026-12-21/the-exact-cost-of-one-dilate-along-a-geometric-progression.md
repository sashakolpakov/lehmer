# The exact cost of one dilate along a geometric progression

Fix an integer $Q\ge2$. At a prime $p$ of bit length $2Qm$ take

~~~math
       \sqrt p<\mathop{\mathrm{ord}}_p(x)\le (p-1)/2,\qquad
       \{1,x^Q,\ldots,x^{(m-1)Q}\}\subseteq W\subseteq\mathbb F_p,
                    \qquad |W|\le 3^m .
~~~

There is no other condition on $W$. Write $`F_Q(m)`$ for the minimum of $`|W+xW|/|W|`$ over all these choices, using infinity for an empty minimum.

## The limiting minimum

For a nontorsion algebraic unit $\alpha$ let $`d_\alpha`$ be its degree and $`H_\alpha`$ the natural logarithm of its Mahler measure. Define

~~~math
  \mathcal U_Q=\{\alpha:0\lt H_\alpha<(\ln3)/Q\},\qquad
  d_Q=\min_{\alpha\in\mathcal U_Q} d_\alpha,\qquad
  C_Q=\min_{\alpha\in\mathcal U_Q}
                   \prod_\sigma(1+|\sigma\alpha|).
~~~

The set $`\mathcal U_Q`$ ranges over the indicated units. Each product counts every complex embedding of $\mathbb Q(\alpha)$, including both members of each nonreal pair. The empty minima are infinite.

**Theorem.** For each fixed $Q$,

~~~math
                 \boxed{\displaystyle\lim_{m\to\infty} F_Q(m)=C_Q .} \tag{1}
~~~

One may discard a vanishing proportion of the primes. When $`C_Q`$ is finite, a positive proportion of the primes at every sufficiently large $m$ admit inputs with ratio at most $`C_Q+o(1)`$. In this case the minimum defining $`C_Q`$ is attained in degree $`d_Q`$ and

~~~math
         \boxed{\displaystyle
              2^{d_Q}< C_Q\le
                    2^{d_Q}\exp\left(\frac{(\ln3)^2}{4Q^2}\right).}   \tag{2}
~~~

Thus $`d_Q=\lfloor\log_2 C_Q\rfloor`$ when finite.

Indeed, for $`t_\sigma=\ln|\sigma\alpha|`$ we have $`\sum t_\sigma=0`$ and the positive and negative parts each sum to $`H_\alpha`$. Hence

~~~math
   \prod_\sigma(1+|\sigma\alpha|)
         = 2^{d_\alpha}\prod_\sigma\cosh(t_\sigma/2),\qquad
   0<\sum_\sigma\ln\cosh(t_\sigma/2)
        \le\tfrac18\sum_\sigma t_\sigma^2\le H_\alpha^2/4.
~~~

The extra factor is less than two, and there are only finitely many eligible units in a fixed degree by bounding the coefficients using their roots. This proves (2) and the assertion about attainment.

## Lifting the entire set and bounding the measure

Consider any sequence with $m\to\infty$ and $`|W+xW|\le F|W|`$ for some fixed $F$. The $m$ displayed powers are eventually distinct, so $`|W|\to\infty`$. Also $`|W|=o(p)`$ and $`\mathop{\mathrm{ord}}_p(x)\to\infty`$.

First, for any fixed integer $t\ge1$ let

~~~math
               U_t=\{0\}\cup\bigcup_{j=0}^t x^jW .
~~~

It has bounded doubling in terms of $F,t$ by the [triangle inequality argument for several powers](abel-averages-of-four-dilates-in-prime-cycles.md#rectifying-several-powers-at-once). Consequently the [polynomial growth estimate (4)](../2026-12-20/a-bounded-number-of-decompositions-across-every-cut.md#from-bounded-doubling-to-a-finite-list) gives $`|l\cdot U_t|\ll_{F,t}l^{O_{F,t}(1)}|W|`$ for each positive integer $l$, where the dot denotes a sum of copies.

Set $n=Qm$ and let $A$ be the ordinary binary subset sums of $1,x,\ldots,x^{n-1}$. Every one of these powers belongs to $`U_Q`$. Thus at $K=2^{\lfloor\sqrt m\rfloor}$,

~~~math
        \ln |K\cdot A|
          \le\ln |(nK)\cdot U_Q|
          \le\ln|W|+O_{F,Q}(\sqrt m+\ln m)
          \le m\ln3+o(m).                                           \tag{3}
~~~

By [rigidity for the two sumsets (1)–(2)](rigidity-for-the-two-sumsets-at-one-prime.md#the-partition-when-the-digit-set-has-few-sums), all the equalities of words with digits at most $K$ lift exactly to a nontorsion algebraic unit $\alpha$ of degree $`d=O_Q(\sqrt m)`$, whose minimal polynomial vanishes at $x$. We have

~~~math
                (n-d)H_\alpha +d\ln K\le m\ln3+o(m).                 \tag{4}
~~~

This application works also for the smaller fixed $Q\ge2$. The size hypothesis in the proof through (2) of that result is used to put the rank cost below $\ln p$ and the log measure below $\ln2$. Here $`\ln3<2Q\ln2`$ and $`(\ln3)/Q<\ln2`$ give these inequalities directly. No lower bound for a digit sumset at stride $Q$ is being assumed.

Pass to a subsequence using the [simultaneous lifting theorem](abel-averages-of-four-dilates-in-prime-cycles.md#simultaneous-lifting-to-one-number-field). It gives a fixed primitive irreducible polynomial $P$ with $P(x)=0\bmod p$ and a set $V$ in the field of a root $\gamma$ satisfying

~~~math
                  |V|=|W|,\qquad |V+\gamma V|=|W+xW| .                \tag{5}
~~~

For large $m$ the fixed polynomial $P$ is a difference of two words of length $n$ with digits at most $K$. By exact lifting, $P(\alpha)=0$. Thus $\gamma$ and $\alpha$ are conjugates and we can fix the field and the unit throughout this subsequence. Equation (4) gives $`QH_\gamma\le\ln3`$. Equality is impossible since the Mahler measure of a unit is itself an algebraic unit. Indeed the product over the conjugates of modulus greater than one gives that measure up to sign. Its $`Q`$th power cannot equal three.

Apply [Conlon and Lim, *Sums of algebraic dilates*, Theorem 1.2](https://arxiv.org/pdf/2508.18586#page=3) to $V$ and $\gamma$. The denominator ideal is the whole ring of integers since $\gamma$ is integral. As $`|V|\to\infty`$ we obtain

~~~math
        \frac{|W+xW|}{|W|}
            \ge \prod_\sigma(1+|\sigma\gamma|)-o(1)
            \ge C_Q-o(1).                                           \tag{6}
~~~

Applying the argument to any bounded subsequence approaching the lower limit proves the lower bound in (1), including divergence if $`\mathcal U_Q`$ is empty.

## Attaining the cost while keeping every prescribed power

Suppose $`C_Q`$ is finite and choose a minimizing unit $\alpha$ of degree $d$. We have $`2H_\alpha<1`$ for $Q\ge3$. At $Q=2$ the golden ratio is eligible and has degree two, which is minimal. The eligible quadratic units have log measure $`\ln((1+\sqrt5)/2)<1/2`$. Indeed a nonreal quadratic unit has both conjugates on the circle. For a real quadratic with larger absolute value $`1<r<\sqrt3`$, the absolute trace must be either $r+1/r$ or $r-1/r$. Only the latter can be integral and it must equal one.

In the real embedding space of $\mathcal O=\mathbb Z[\alpha]$ take the product $`D_m`$ of centered real intervals and complex disks of radii

~~~math
                  R_\sigma=m\max(1,|\sigma\alpha|^{Qm}) .
~~~

Use one plane for each nonreal conjugate pair. The set $`V_m=D_m\cap\mathcal O`$ contains every $\alpha^{Qj}$ for $`0\le j<m`$. Counting translates of a fixed fundamental cell, all radii being at least $m$, gives

~~~math
              |V_m|=(1+O_\alpha(1/m))
                       \frac{\mathop{\mathrm{vol}}D_m}
                            {\mathop{\mathrm{covol}}\mathcal O}
                    \asymp_\alpha m^d e^{QmH_\alpha}<3^m
~~~

for sufficiently large $m$. The sum $`V_m+\alpha V_m`$ is contained in the analogous product with radii $`(1+|\sigma\alpha|)R_\sigma`$. Counting lattice points there gives

~~~math
                    |V_m+\alpha V_m|\le(C_Q+O_\alpha(1/m))|V_m| .
~~~

By the [degree-one prime count with a square root adjoined](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction), since $`2H_\alpha<1`$, for a positive fraction of the $2Qm$-bit primes there is a reduction of $\alpha$ to an eligible $x$. Reduction is injective on $`V_m`$, since the absolute norm of any nonzero difference is at most $`(2m)^d e^{QmH_\alpha}<p`$ for large $m$. Take $W$ to be its image. All the required powers are present and reduction can only decrease the sumset size. This proves the upper bound, the assertion on proportions and (1).

## How the bound grows with the stride

Put $U=(9Q/(4\ln3))^{1/3}$. As $Q\to\infty$ along strides with finite $`C_Q`$,

~~~math
    \boxed{\displaystyle
       \ln\ln C_Q\ge U\left(\ln U+\tfrac12\ln\ln U
                          +\tfrac12\ln(4/3)-\tfrac{25}{36}-o(1)\right).} \tag{7}
~~~

Indeed $`d_Q\to\infty`$ by finiteness in bounded degree and measure. Apply [the degree bound (3)](the-second-term-in-the-fourth-root-bound.md) to a minimizing unit, using $`v=\ln d_Q`$. It gives $v\ge U(\ln v-\tfrac12\ln\ln v+\tfrac12\ln(4/3)-25/36-o(1))$. First $v\ge U$, then $v\ge(1-o(1))U\ln U$. Substituting this last lower bound in the increasing function $\ln v-\tfrac12\ln\ln v$ gives (7) by (2).

This proves a lower bound growing with every large stride, whether or not the log measures have a uniform positive gap. A positive gap would be equivalent to $`C_Q=\infty`$ for some fixed $Q$, which remains open.
