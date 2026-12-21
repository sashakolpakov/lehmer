# Zeros of the generating polynomial for binary collisions

## A dichotomy in one prime cycle

Take an odd prime $p$, set $n=\lceil\log_2 p\rceil$, and take $x\in\mathbb F_p^\times$ of order at least $n$. For $1\le k\le m\le n$ take two independent, uniform binary polynomials $f,g$ on positions $0,\ldots,m-1$. Define

~~~math
     C_a=\Pr\big\{(T-x)^a\mid f-g\text{ in }\mathbb F_p[T]\big\},
       \qquad G_k(z)=\sum_{a=0}^k C_a z^a .
~~~

In particular $C_0=1$, $C_1$ is the ordinary subset sum collision probability, and multiplying $G_k$ by $4^m$ gives integer pair counts. Count identical pairs at every order. Write $\theta_k$ for the smallest absolute principal argument of a zero of $G_k$.

**Theorem.** Write uniform growth for the existence of $c>0$ such that the number of ordinary binary sums at length $n$ is at least $e^{cn}$ for every such input with $n$ sufficiently large.

Under uniform growth there is a constant $B$ such that for all sufficiently large $m$, uniformly in $p,x$ and $1\le k\le m$,

~~~math
          \frac{\pi}{k}\le\theta_k\le\frac{B}{k}.                  \tag{1}
~~~

Under failure, for every fixed $k$ there are inputs with $m\to\infty$ on which **all $k$ zeros are simple and negative real**. In fact they separate by ratios tending to infinity.

Thus it would suffice to prove that for **one fixed** $k$ every sufficiently long admissible word has a nonreal zero. This remains open. There is a coefficient version with no complex variables. Uniform growth is equivalent to

~~~math
    \boxed{\displaystyle
       \exists k\ge2\quad\forall\,m\text{ sufficiently large}
            \quad\forall\,p,x\text{ as above}:\qquad C_k\ge C_1^k .} \tag{2}
~~~

The right side is the probability of $k$ independent ordinary collisions. The left side requires the same pair to agree through order $k-1$. The comparison concerns a fixed number of derivatives independent of the prime.

## A bound from positive real evaluations

A general estimate will be useful. For any $G(z)=1+\sum_{j=1}^k C_jz^j$ with $1\ge C_1\ge\cdots\ge C_k>0$, put $b_j=-\ln C_j$ and let $\theta$ denote the least absolute root angle. Then

~~~math
       \boxed{\displaystyle
         \frac{\pi}{k}\le\theta\le
             \frac{2\pi}{k}\,
              \frac{b_k+k\ln 3}{b_1+\ln(2\ln 2)} .}                 \tag{3}
~~~

The lower bound holds since the nonconstant terms have imaginary parts of the same strict sign for $0<|\arg z|<\pi/k$. For the upper bound consider $F(s)=G(e^s)$ and $u(s)=\ln|F(s)|$, harmonic on $|\Im s|<\theta$. The proof uses angular monotonicity on a smaller strip. Related estimates for probability generating functions appear in [Michelen and Sahasrabudhe, Theorem 1.4](https://arxiv.org/pdf/1908.09020#page=4). We give the full argument.

For $0<a<\theta/2$, the harmonic difference

~~~math
          u(t+i(y-a))-u(t+i(y+a))
~~~

is nonnegative on $0\le y\le a$. It vanishes at zero by symmetry, is nonnegative at $a$ by the triangle inequality, and tends uniformly to zero at either end $t\to\pm\infty$ by the extreme terms of $G$. Apply the minimum principle on expanding rectangles. The inward derivative at zero gives $u_y(t+ia)\le0$. Consequently $w=F'/F$ has nonnegative imaginary part on the upper half of $|\Im s|<\theta/2$, strictly positive by the strong minimum principle since $w$ is nonconstant. On the real axis $w$ is positive. Reflection now makes the principal $\log w$ holomorphic from that strip into $|\Im z|<\pi$.

The Schwarz lemma on strips gives $|(\log w)'(t)|\le 2\pi/\theta$ at every real $t$. Indeed translate the point and its image to zero, then use $\tanh(\pi z/(4h))$ for the strip of half-width $h$. Put $A=2\pi/\theta$ and $L(t)=\ln G(e^t)$. Integrating $w(v)\ge w(t)e^{-A(t-v)}$ for $v\le t$ gives

~~~math
       L(t)=\int_{-\infty}^t w(v)\,dv\ge w(t)/A,\qquad
               (\ln L)'(t)\le A .
~~~

At $t=-\ln3$, $L(t)\le C_1/2$ by a geometric series. At $t=b_k/k$, $L(t)\ge\ln2$ from the constant and last terms. Integration between these points proves (3).

For the collision probabilities $b_k\le m\ln2$ from identical pairs. Under uniform growth, splitting the full word at multiples of $m$ shows that the log support through $m$ positions is at least $cm/2$. Since a collision has probability at most the largest single atom, the [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $b_1\ge cm/192$. This proves (1) and the forward direction of (2) by taking $k\ge192(\ln2)/c$.

Unconditionally, the [prime cycle peak bound (2)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#statements-for-a-prime-cycle) and the [degree bound](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) give $b_1\gg m(\ln\ln m/\ln m)^3$. Thus for large $m$,

~~~math
                  \theta_k\ll
               \frac{1}{k}\left(\frac{\ln m}{\ln\ln m}\right)^3 .     \tag{4}
~~~

In particular the smallest absolute root argument tends to zero for all inputs when $k$ grows faster than the displayed logarithmic factor. To use the fixed-degree criterion we need control as $m$ becomes arbitrarily large with $k$ held fixed.

## Collision counts across gaps

Assume uniform growth fails. Take the minimizing inputs, regular indices, scale $r$ and normalizer $Z\to\infty$ of [the gap theorem](the-cost-of-each-gap-in-colored-binary-sums-and-their-derivatives.md#the-finite-prediction), with its depth $l=k$ fixed. Use a union $A$ of blocks of lengths $t_i\ge k^2 r$ inside $[0,Kr)$ with fixed $K$, and gaps $g_i$. We may use all positions in those blocks, or retain one color in each block under the random coloring there. Keep $A$ for the union before any thinning. Draw independent fair bits at the retained sites and zero elsewhere, conditionally on the coloring. Use the same retained sites in both words. Let $P_a$ be the largest probability of any one reading modulo $(T-x)^a$, and use $C_a$ for the collision probability on those sites.

For $0\le a\le k$ we have

~~~math
   \begin{aligned}
        -\ln P_a&=Z Q_a+o(Z),\qquad -\ln C_a=Z Q_a+o(Z),
        \\ Q_a&=a|A|/r+a^2+
                   \sum_i\sum_{j=1}^a \min(g_i/r,2j-1).
   \end{aligned}                                                       \tag{5}
~~~

The conclusions are simultaneous over the intervals and colors with probability tending to one, and deterministic for full blocks.

Indeed $-\ln P_a\le-\ln C_a\le\ln Y_a$ with $Y_a$ the support size on the retained sites, by averaging and Cauchy–Schwarz. The gap theorem gives the claimed upper bound. For the reverse inequality first take a single block of length $t$. The [lattice lower bound (5) for the power](common-signed-derivatives-in-every-color-and-every-ideal.md#binary-sums-modulo-a-polynomial-power) and the [low threshold estimate (4)–(5)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) give the lower bound $Z(at/r+a^2)-o(Z)$ directly for the negative log peak, in expectation for a color. This uses the [lift to the same prime and the uniform extension in block length](the-cost-of-each-gap-in-colored-binary-sums-and-their-derivatives.md#all-the-derivative-equalities-lift-at-the-selected-prime). Adding a fair bit leaves the peak between half the old peak and the old peak. Thus the bounded differences proof there works unchanged.

For several blocks fix the total reading. When adjoining a block after a gap $g_i$, subtract one decomposition of the total into the previous partial sum and the new block. The other decompositions give distinct common signed readings on the preceding hull and the new block. By [the two-block bound (2)](the-cost-of-each-gap-in-colored-binary-sums-and-their-derivatives.md#the-finite-prediction) without colors their number, including the reference decomposition, is at most

~~~math
          \exp\left(Z\sum_{j=1}^a(2j-1-g_i/r)_++o(Z)\right).
~~~

Iterate this bound on the partial sums. Each tuple of block readings has probability at most the product of the single-block peaks by independence. Multiplying by the decomposition bounds and using $\sum_{j=1}^a(2j-1)=a^2$ proves (5).

## Locating all the zeros under failure

Put $R_a=C_{a-1}/C_a$. By (5),

~~~math
         \frac{\ln R_a}{Z}
             =|A|/r+2a-1+\sum_i\min(g_i/r,2a-1)+o(1).                 \tag{6}
~~~

In particular $R_{a+1}/R_a\ge\exp((2-o(1))Z)$ for every adjacent pair. At $z=-vR_a$, divide $G_k(z)$ by $C_{a-1}z^{a-1}$. The terms of indices $a-1,a$ give $1-v$. The others total $o(1)$ uniformly for $1/2\le v\le3/2$, by successive ratios on either side. For any fixed $0<\epsilon<1/2$ the two evaluations with $v=1\pm\epsilon$ have opposite signs. These $k$ intervals are disjoint, so each contains exactly one simple root. The roots are $-(1+o(1))R_a$.

For the original uncolored test take just $[0,m)$ with $m=k^2r$. This tends to infinity and is at most $n$ eventually. Equations (5) and (6) give

~~~math
     \ln|\rho_a|=(k^2+2a-1+o(1))Z,\qquad
         \frac{C_a}{C_1^a}=\exp\big((-a(a-1)+o(1))Z\big),             \tag{7}
~~~

where the roots $\rho_a$ are ordered by increasing modulus. In particular (2) fails for every fixed $k\ge2$. This finishes the dichotomy.

## An Abel test that only requires divergence

Fix $k\ge2$. At $n=2^j\ge k$ take any minimizing pair for the number of ordinary binary sums at length $n$. Compute $r$ by the [first prefix rule](the-cost-of-each-gap-in-colored-binary-sums-and-their-derivatives.md#the-finite-prediction) at that same pair, with $r=0$ allowed. Set $m=\max(k,\min(n,k^2r))$ and form $G_k$ on the first $m$ positions. Use a single rational evaluation to define

~~~math
    e_j(k)={\bf1}\{G_k(1/C_1)\ge3\},\qquad
    A_k(z)=\sum_{j\ge1} e_j(k)\frac{z^j}{j},\qquad 0\lt z<1.
~~~

Set the indicator to zero at omitted initial indices. Uniform growth is equivalent to

~~~math
                   \exists k\ge2:\quad
                         \lim_{z\uparrow1}A_k(z)=+\infty.             \tag{8}
~~~

Under growth choose $k$ as in the proof of (2). The constant and linear terms contribute two and the last contributes at least one. Thus eventually every indicator is one, even if $m$ stays bounded, since the lower bound on $b_1$ only needs $n$ large. Then $A_k(z)+\ln(1-z)$ is a polynomial.

Under failure, on the regular indices $m=k^2r$ eventually. Equation (7) gives

~~~math
                 G_k(1/C_1)=2+\exp((-2+o(1))Z).
~~~

Thus the indicator can be one only on a set of indices with finite reciprocal sum, including finitely many initial exceptions. For each fixed $k$, $A_k$ converges absolutely even on the closed unit disk. This proves (8) for every rule for breaking ties.

The Abelian step here is elementary. Nonnegativity identifies the radial limit with $\sum_j e_j(k)/j$ by monotone convergence. The reverse conclusion about its rate uses the two alternatives just proved. Even arbitrarily slow divergence would force the full logarithmic singularity and all but finitely many successes for some fixed order, possibly larger. No general Tauberian implication of that strength for arbitrary indicators is being assumed.
