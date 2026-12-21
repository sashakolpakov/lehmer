# An Abel test in one fixed annular sector

## One polynomial for each number of coincidences

For an odd prime $p$ let $n=\lceil\log_2p\rceil$, take $x$ of order at least $n$ modulo $p$, and write $`F=\{0,\ldots,n-1\}`$. For $A\subseteq F$ let $C_A$ be the proportion of ordered pairs of subsets of $A$ with equal sums of powers of $x$ modulo $p$. For each integer $1\le q\le n$, count the zeros with multiplicity of

~~~math
       Z_q(w)=\sum_{A\subseteq F} C_A^q(w-1)^{|A|}.
~~~

Use just the first quadrant of the annulus $2<|w|<4$, with both axes excluded. Put

~~~math
      d_q=\frac1n\#\{\text{zeros in this sector}\},
      \qquad a=-\frac1n\ln C_F,\qquad L=\ln 2 .
~~~

Extend $d_q$ by zero beyond $n$. We prove the following two assertions.

**At each input.** There are absolute $c,C>0$ such that

~~~math
  0\le d_q\le C\min\{qa,e^{-cqa}\}.                                  \tag{1}
~~~

Along every sequence with $a\to0$, for every fixed real $\lambda>-1$,

~~~math
   \boxed{\displaystyle
      a^\lambda\sum_{q=1}^n q^{\lambda-1}d_q
            \longrightarrow\frac14\int_L^{2L}u^{\lambda-1}\,du .}     \tag{2}
~~~

In particular $\sum_q d_q/q$ is absolutely bounded at **every** eligible input and tends to $(\ln2)/4$ at small $a$. The unweighted sum is then asymptotic to $(\ln2)/(4a)$.

**After maximization.** With $y>0$, put

~~~math
       B_n(y)=\max_{p,x}\ y\sum_{q=1}^n e^{-qy}d_q,
~~~

where the maximum uses $n$-bit primes and eligible multipliers. An empty maximum is zero. Uniform exponential growth means that the number of distinct sums on the full word is at least $\exp(c_0 n)$ with an absolute $c_0>0$ at every sufficiently large eligible input. We have

~~~math
 \boxed{\displaystyle
    \lim_{y\downarrow0}\liminf_{n\to\infty}B_n(y)
     =\lim_{y\downarrow0}\limsup_{n\to\infty}B_n(y)
     =\begin{cases}
          0 &\text{under uniform exponential growth},
          \\ 1/16 &\text{if uniform exponential growth fails}.
       \end{cases}}                                                  \tag{3}
~~~

The same alternative holds with $1/16$ replaced by $1/4$ for

~~~math
          D_n(Q)=\max_{p,x}\frac1Q\sum_{q=Q}^{2Q-1}d_q               \tag{4}
~~~

as the integer $Q\to\infty$ after the two inner limits. All indices in an average use **one** prime and multiplier. In both tests one may restrict to order greater than $p^{1/3}$ and exclude every nonzero signed relation supported on at most $R$ of the first $n$ positions for any prescribed finite $R$ depending on the outer parameter.

For example, to prove uniform growth it suffices to find arbitrarily large integers $Q$ such that $D_n(Q)\le1/5$ at arbitrarily large bit lengths $n$, with the maximum in (4) taken over the retained inputs. Any fixed saving below $1/4$ suffices. The savings below $1/4$ and $1/16$ in the respective tests remain open.

## Controlling both tails

The [two positive expansions and constant term bound (2)–(3)](the-zeros-of-a-generating-function-of-collision-counts.md#two-positive-expansions) give nonnegative ordinary coefficients with sum one, leading coefficient $e^{-nqa}$ and

~~~math
                       -\ln Z_q(0)\ll n2^{-q/2}.
~~~

By Jensen at radius one the sum of the positive log moduli of the zeros is at most $nqa$, giving $d_q\le qa/L$.

We also have the simultaneous bound

~~~math
                     C_A\le\exp(-c_1 a |A|)\quad(A\subseteq F)       \tag{5}
~~~

for an absolute $c_1>0$. In fact let $t$ be the first slope of the integer kernel as in the [comparison with the collision count (3)](the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count). At a fixed sufficiently small $v>0$ the cost of $A$ is at least $|A|\min(v,t)$, since every relation sublattice pads into the full kernel without changing covolume. The [scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with a sufficiently large fixed auxiliary integer $h$ and $v=h^{-1/2}$ bounds $-\ln C_A$ below by half this cost. Indeed the collision integral uses factors $\cos^2(u/2)\le\exp(-(1-\cos u)/2)$. Finally $\min(v,t)\gg a$ since $a\le L$ and $a\sim t$ whenever $t\to0$. This proves (5). Even the coefficient $1-o(1)$ works in (5) when $a\to0$, by taking $h=\lfloor 1/t\rfloor$.

The expansion about one gives $Z_q(8)\le(1+7e^{-c_1 qa})^n$. Jensen at radius eight gives

~~~math
       L\,\#\{w:Z_q(w)=0,\ |w|\le4\}\le\ln Z_q(8)-\ln Z_q(0).
~~~

This proves (1).

## Integrating the circle law

Since there are at least $n+1$ distinct ordinary readings from the empty set and the singletons, the [comparison (2)](the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count) gives $na\ge\ln(n+1)/96$. Thus as $a\to0$ the truncation at $q=n$ has $na\to\infty$. For each fixed $u>0$ other than $L,2L$ the [circle law](the-zeros-of-a-generating-function-of-collision-counts.md#the-limiting-circle-and-one-sector-test) gives

~~~math
          d_{\lceil u/a\rceil}\longrightarrow
                       \tfrac14\,\mathbf 1_{\{L\lt u<2L\}} .             \tag{6}
~~~

In fact this holds for any $q$ with $qa\to u$. No control is required at the two endpoints. The left side of (2) is the integral on $u>0$ of $(a\lceil u/a\rceil)^{\lambda-1}d_{\lceil u/a\rceil}$. Near zero (1) bounds the integrand by $O_\lambda(1+u^\lambda)$ and at infinity by a decaying exponential. Dominated convergence proves (2). The absolute bound for $\lambda=0$ follows directly by splitting (1) at $q=1/a$.

For $y\downarrow0$ and arbitrary inputs pass to a subsequence on which $y/a\to b\in[0,\infty]$. If $b=0$, the Abel average at the input tends to zero by summing the exponential estimate (1), giving $O(y/a)$. For $b=\infty$ sum the linear estimate against $ye^{-qy}$ to obtain $O(a/y)$. Otherwise use (6) with dominated convergence to get

~~~math
     y\sum_q e^{-qy}d_q\ \longrightarrow
         \ \frac b4\int_L^{2L}e^{-bu}\,du
          =\tfrac14(2^{-b}-4^{-b})\le\tfrac1{16}.                    \tag{7}
~~~

The maximum occurs at $b=1$. For (4), along a sequence with $Qa\to v\in(0,\infty)$, integration in $q/Q$ gives the limit at the input

~~~math
                \tfrac14\int_1^2\mathbf 1_{\{L\lt vs<2L\}}\,ds
                            \le\tfrac14 .                            \tag{8}
~~~

Equality holds for $v=L$. The cases $v=0,\infty$ give zero by (1). These subsequence bounds are uniform over the inputs. Uniform growth gives an absolute lower bound on $a$ by the collision comparison, so both tests then tend to zero.

## Reaching the maximizing scale at every large bit length

Assume uniform growth fails. For every sufficiently small prescribed $r>0$ and arbitrary fixed finite $R=R(r)$, at each sufficiently large bit length a positive proportion of primes admit a multiplier satisfying the extra restrictions in the statement and

~~~math
                         a=(1+o(1))r,\qquad r\downarrow0 .            \tag{9}
~~~

The proportion and the starting length may depend on $r$ and $R$. To see this, use the [construction excluding short relations](when-one-power-becomes-hard-to-detect-in-random-order.md#prescribing-the-scale-and-excluding-all-short-relations). Choose the log measure $H$ in $[r,r+r^2]$ instead of $[r,2r]$. At original log measure $h$ arbitrarily small, the interval provides $r^2/h+O(1)$ powers, exceeding the $O_R(h^{-1/2})$ excluded powers. The fixed unit so obtained has reductions of order greater than $p^{1/3}$ as asserted, with exactly the same binary equalities for all sufficiently large bit lengths since $H<L$.

At the unit the support upper bound gives $a\le H+d\ln(6n)/n$, with $d$ the fixed degree. For the reverse bound, the first slope there is at least $H$ by Jensen on the leading positions of the relations, since each relation is divisible by the minimal polynomial. Thus the [first-slope comparison (3)](the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count) gives $a\ge(1-o(1))H$ once $d\ln(6n)/n\le r^2$, proving (9).

Take $r=y$ in (7) and $r=L/Q$ in (8). For each outer parameter the choices are available at every sufficiently large bit length. Thus the lower bounds hold even for the inner lower limits, proving (3) and (4). There is no assumption that the original sequence of small collision exponents decreases at a regular rate.
