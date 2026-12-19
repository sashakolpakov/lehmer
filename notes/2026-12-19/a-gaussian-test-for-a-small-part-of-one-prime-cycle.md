# A Gaussian test for a small part of one prime cycle

Consider the three moves $x\mapsto yx+c$ in an odd prime field with $y\ne0$ and weights $p_0=1/2$ and $p_1=p_{-1}=1/4$. Keep only the edges within a strongly connected proper subset $E$ containing zero. Let $K$ be this matrix and write $\lambda=e^{-h}$ for its Perron root. Then $h>0$. Indeed there is a loop at zero, and a nonempty set closed under all moves would be invariant under translation by one because multiplication by $y$ permutes it. A missing edge in an irreducible substochastic matrix implies $\lambda<1$ by pairing the row sums with a positive left eigenvector.

The [small-set spectral test](the-perron-root-on-the-states-of-returning-words.md#a-test-with-no-subset-sums-in-the-statement) asks for a uniform positive lower bound on $h$. We prove that it suffices to consider graphs with very specific local structure. All quantities in the test come from the finite matrix.

## Two probabilities at a zero digit

Let $l,g$ be positive left and right eigenvectors, extended by zero to the field. Normalize $\sum_x l(x)g(x)=1$. On $E$ use the stationary law $\pi(x)=l(x)g(x)$ and the forward and backward probabilities of the **same edge label**,

~~~math
      q_c(x)=\frac{p_c\,g(yx+c)}{\lambda g(x)},\qquad
      q_c^-(z)=\frac{p_c\,l(y^{-1}(z-c))}{\lambda l(z)} .
~~~

The first formula conditions on the starting vertex and the second on the destination. For either law write $u=q_1-q_{-1}$ and $r=q_1+q_{-1}$, using superscript minus for the second law. Condition on the chosen digit being zero. The law of its destination is

~~~math
      m(z)=\frac{g(z)l(y^{-1}z)}{\sum_a g(a)l(y^{-1}a)}
          =\frac{\pi(z)q^-_0(z)}{\sum_a \pi(a)q^-_0(a)} .             \tag{1}
~~~

The denominator is positive because the vertex zero is present. Extend the following variables by zero off the support of $m$. At $z$ with $m(z)>0$ put

~~~math
           U(z)=u(y^{-1}z)/\sqrt h,\qquad V(z)=u^-(z)/\sqrt h.
~~~

**Theorem.** If uniform exponential growth fails, there are primes of bit length $n=2^j$ with $j\to\infty$, multipliers of order at least $n$ and graphs as above satisfying

~~~math
      h\to0,\qquad \ln|E|\ll nh/j,\qquad
                  h\gg(\ln j/j)^3 .                                  \tag{2}
~~~

For $z$ sampled from $m$, $U(z),V(z)$ converge jointly to **independent** standard real normals. For every fixed $R>0$, with probability tending to one the entire interval $|i|\le R/\sqrt h$ of integer offsets satisfies $m(z+i)>0$. Uniformly in these offsets, in probability,

~~~math
 \boxed{\begin{aligned}
    U(z+i)&=U(z)-2i\sqrt h+o(1),
    \\ V(z+i)&=V(z)+2i\sqrt h+o(1),
    \\ \ln\frac{m(z+i)}{m(z)}
       &=2i\sqrt h\,(U(z)-V(z))-4i^2 h+o(1).
 \end{aligned}}                                                       \tag{3}
~~~

Individual eigenvector ratios obey (7) below. In particular the scale and shape in (3) are independent of the degree of an algebraic lift.


## The two moment estimates

Take $E=C_M$ from the [return graph result (4)](the-perron-root-on-the-states-of-returning-words.md#a-much-smaller-graph-at-the-selected-prime) and retain its notation. Every edge lifts to $X_{t+1}=\beta X_t+\xi_t$. Apply the [transition theorem (1)–(3)](the-transition-law-on-a-finite-graph-of-carries.md#a-stationary-process-on-a-finite-set) with $\epsilon=O(H^2/j)$. It applies also in reverse time with state $-\beta X_{-t}$, unit $\beta^{-1}$ of log measure $H$, and digit $\xi_{-t-1}$. Both costs equal $h$ by the Perron formulas. Thus $h=H+O(H^3+H^2/j)$, proving (2) by the selection estimates. For either direction under $\pi$,

~~~math
 \begin{gathered}
      u/\sqrt h\ \Longrightarrow\ \mathcal N(0,1),\qquad
      \mathbb E_\pi u^4=O(h^2),\qquad
      \mathbb E_\pi(2r-1-u^2+h)^2=o(h^2).
 \end{gathered}                                                       \tag{4}
~~~

Here and below the minus superscripts are understood for the reverse direction. Thus $q_0=1/2+O_{L^2}(h)$ in both directions. By (1) conditioning on a zero digit changes each endpoint law from $\pi$ by $O(h)$ in total variation and the new density is bounded by three eventually. Hence $U,V$ separately tend to standard normals under $m$ and (4) retains its moment bounds after conditioning.

## Curvature at a single site

Use the two positive factors $a(z)=g(z)$ and $b(z)=l(y^{-1}z)$ of $m(z)$ on its support. Write $d_+f(z)=f(z+1)-f(z)$ and $\Delta f(z)=f(z+1)+f(z-1)-2f(z)$. Call $z$ good if $m(z)>0$ and both conditional distributions at the indicated endpoints satisfy $|u|,|r-1/2|\le1/10$. Under $m$ the probability of a bad site is $O(h^2)$ by (4). At a good site, all neighbors in the following identities have positive weight. The forward equation gives

~~~math
  \frac{a(z\pm1)}{a(z)}=\frac{r\pm u}{1-r},\qquad
  \exp(\Delta\ln a(z))=\frac{r^2-u^2}{(1-r)^2}
                            =1+\frac{2r-1-u^2}{(1-r)^2}.
~~~

For $b$ use the reverse probabilities at $z$ and replace $u$ by $-u^-$. Consequently on good sites, in mean under $m$,

~~~math
 \begin{aligned}
   d_+\ln a(z)&=2\sqrt h\,U(z)+O_{L^1}(h),&
   d_+\ln b(z)&=-2\sqrt h\,V(z)+O_{L^1}(h),
   \\ \Delta\ln a(z)&=-4h+o_{L^1}(h),&
   \Delta\ln b(z)&=-4h+o_{L^1}(h).
 \end{aligned}                                                       \tag{5}
~~~

Indeed the first errors are bounded pointwise by a constant times $|r-1/2|+u^2$. In the curvature formula the numerator of the fraction added to one is $-h+o_{L^2}(h)$. The inverse denominator is $4+O_{L^2}(h)$ on good sites, with a uniform upper bound there. The logarithm costs an additional $O(h^2)$ in mean by Taylor expansion on this compact range.


## From one site to the whole interval

The measure here varies with the position. A small average error at one site needs a propagation argument.

Put $L=\lceil R/\sqrt h\rceil+2$. Let $e(z)$ equal the sum of the two absolute curvature errors in (5) on good sites, and one on all other sites. Thus $\sum_z m(z)e(z)=o(h)$. For $z$ sampled from $m$,

~~~math
   \mathbb E_m\sum_{|i|\le L}\frac{m(z+i)}{m(z)}e(z+i)
                  \le (2L+1)\sum_a m(a)e(a)=o(\sqrt h).              \tag{6}
~~~

Fix $B$ large. Except for probability that can be made arbitrarily small by increasing $B$ and then decreasing $h$, the following hold. The initial site is good. Both initial forward log slopes have magnitude at most $B\sqrt h$, and the initial slope errors in (5) are $o(\sqrt h)$. The weighted sum in (6) is $o(\sqrt h)$. Here the little-oh bounds can be taken along deterministic tolerances tending to zero by Markov's inequality.

On this event the ratios $m(z+i)/m(z)$ stay between two positive constants depending only on $B,R$ throughout the interval. To check this, put $K=10(B+R+5)(R+4)$. Continue from zero in either direction until a first bad site or a first ratio outside $[e^{-K},e^K]$. Up to the site just before that event the **unweighted** sum of the curvature errors is $o(\sqrt h)$ by (6), since the ratios are at least $e^{-K}$. Thus each one-step log slope needed to reach the next site has magnitude at most $B\sqrt h+4h(L+1)+o(\sqrt h)$ by summing second differences. This also works in the negative direction, starting with the second difference at zero. The next site has positive weight by goodness of the preceding one. Summing the two slope bounds for at most $L$ steps keeps its log ratio strictly within $(-K,K)$. It cannot be bad either, since that would contribute at least $e^{-K}$ in (6). This proves the claim.

Sum the second differences and then the slopes again, retaining the main terms. Uniformly for $|i|\le L-1$,

~~~math
 \begin{aligned}
       \ln\frac{a(z+i)}{a(z)} &= 2i\sqrt h\, U(z)-2i^2 h+o(1),
       \\ \ln\frac{b(z+i)}{b(z)} &=-2i\sqrt h\, V(z)-2i^2 h+o(1).
 \end{aligned}                                                       \tag{7}
~~~

The linear rounding term $2ih$ is $o(1)$. The single-step slopes at $z+i$ are $`2\sqrt h\, U(z)-4ih+o(\sqrt h)`$ and $`-2\sqrt h\,V(z)-4ih+o(\sqrt h)`$, respectively. Recover the bias from these slopes by the identity

~~~math
 u(y^{-1}z)=
    \frac{a(z+1)-a(z-1)}{a(z+1)+2a(z)+a(z-1)}
~~~

and its reverse with the opposite sign and $b$. Taylor expansion of the two neighboring ratios uses slope bounds $O_{B,R}(\sqrt h)$ and differences of slopes $o(\sqrt h)$. This proves (3) on the event. Letting $B$ grow gives the assertion in probability.


## Why the two limiting biases are independent

Take any subsequential joint limit of $U,V$, which exists along a further subsequence by tightness. Denote the limiting law of $(U+V,U-V)$ by $\nu$, in coordinates $(s,d)$. For each real $t$ use an integer $i$ nearest $t/\sqrt h$. The change of variables $z\mapsto z+i$ and (3) imply

~~~math
   \int f\,d\nu\ \ge
      \ \int e^{2td-4t^2} f(s,d-4t)\,d\nu(s,d)                          \tag{8}
~~~

for nonnegative bounded continuous $f$. Indeed the finite sum after the change of variables can omit destinations whose sources have zero weight. Truncate the weight ratio from above, use convergence in distribution, then remove the truncation by monotone convergence. Let $A_t$ be the positive operation on measures on the right. We have $\nu\ge A_t\nu$ as measures for every $t$. But $A_t A_{-t}$ is the identity, so applying $A_t$ to the inequality for $-t$ gives the reverse inequality. No integrability of an unbounded likelihood ratio had to be assumed.

Equality for functions of $s$ alone shows the conditional moment generating function of $d$ given $s$ is $e^{4t^2}$ at argument $2t$. One may first take all rational $t$ simultaneously, then use continuity between finite exponential moments. Hence $d$ is normal of variance two and independent of $s$. Since $(s+d)/2$ has the standard normal law by (4), division of characteristic functions gives the same centered normal law of variance two for $s$. This proves the claimed joint limit and uniqueness over subsequences.

## A Fourier consequence in the same field

In (3) set $i$ to the nearest integer to $t/\sqrt h$. Then for each fixed real $t$,

~~~math
         \boxed{\displaystyle
           \sum_z\sqrt{m(z)m(z+i)}
                            \longrightarrow e^{-t^2}.}                \tag{9}
~~~

Indeed the square root of the ratio has second moment at most one under $m$, hence is uniformly integrable. Its limiting expectation is that of $\exp(t(U-V)-2t^2)$ for two independent standard normals. We can replace $m$ by $\pi$ since their total variation distance is $O(h)$, and hence their square roots differ by $O(\sqrt h)$ in Euclidean norm.

Let $\widehat f(r)=p^{-1/2}\sum_z f(z)e^{-2\pi i rz/p}$, and draw $r$ with probability $|\widehat{\sqrt\pi}(r)|^2$. Use $\theta_r\in[-\pi,\pi)$ for the representative of $2\pi r/p$. Then

~~~math
        \theta_r/\sqrt h\ \Longrightarrow\ \mathcal N(0,2),\qquad
        \max_r\Pr(r)\le |E|/p.                                       \tag{10}
~~~

By Parseval the characteristic function with integer argument $i$ on $\theta_r$ equals the correlation in (9) for $\pi$. At $i=1$ the same proof gives limit one, so $\theta_r\to0$ in probability. Rounding $t/\sqrt h$ therefore changes the characteristic function by $o(1)$, proving (10). The atom estimate follows by Cauchy–Schwarz.

## A single number it suffices to separate

Take every graph as in the first paragraph with $p$ of bit length $n=2^j$, multiplier of order at least $n$ and $\ln|E|\le n/j$. Put $i$ equal to the nearest integer to $1/\sqrt h$. It would suffice to prove there are fixed $\epsilon,\delta>0$ such that for every sufficiently large $j$ and every such graph with $h\le\epsilon$,

~~~math
                \left|\sum_z\sqrt{\pi(z)\pi(z+i)}-e^{-1}\right|
                       \ge\delta .                                   \tag{11}
~~~

Indeed a sequence as in (2) would qualify and contradict (11) by (9). Conversely uniform growth excludes all such graphs for sufficiently small $\epsilon$ by the [finite comparison (1)](the-perron-root-on-the-states-of-returning-words.md#a-finite-comparison-at-every-prime). The number $e^{-1}$ in this test comes from the limiting Gaussian translation, independently of the Abel calculations. Establishing (11) remains open.
