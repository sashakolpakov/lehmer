# The Abel average of integer matches and the one-third power

There is an Abelian form of the [square root test](a-square-root-test-for-matches-at-every-large-block-length.md). It uses only the translation by one and the generating function of surviving matches. The series can be summed exactly in a single prime field. Its coefficients are nonincreasing, so there is also a direct Tauberian bound.

## A statement in prime cycles

Use $J(m)$ from the [integer match counts](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question), with $J(0)=1$ and $D=D(1)$. For $0<t<1$ let

~~~math
 \begin{aligned}
       A_{p,y}(t)&=t\sum_{m\ge0}(1-t)^m J(m),
       \\ K(t)&=\liminf_{p\to\infty}\min_y\big(D+A_{p,y}(t)\big).
 \end{aligned}
~~~

Here $p$ runs over odd primes and the minimum uses all multipliers of order at least the bit length. We prove

~~~math
              \boxed{\displaystyle K(t)\gg t^{1/3}.}                 \tag{1}
~~~

If uniform exponential ordinary subset growth fails, then

~~~math
       \boxed{\displaystyle
          \limsup_{t\downarrow0}\frac{K(t)}{t^{1/3}}
                                  \le \frac3{\sqrt[3]\pi}.}          \tag{2}
~~~

Consequently it would suffice to prove $`K(t)\ge 2.05\,t^{1/3}`$ at arbitrarily small positive rational $t$. Conversely uniform growth implies this bound for every sufficiently small real $t$, since it bounds $D$ below by a positive constant by the [one-bit comparison](a-power-saving-test-using-only-matches-between-binary-subsets.md#why-growth-gives-a-fixed-margin). The constant in (1) has not been shown to suffice.

## Finite summation and the two directions of comparison

For each cut $s$ and positive integer $j$ put $`E_{s,j}=\{x:F_s(x)\ge j\}`$. Only nonempty sets are needed. On functions on the field let $P_i$ average over translating by $0,y^i,-y^i$ with weights $1/2,1/4,1/4$. Then

~~~math
           J(m)=\frac1Z\sum_{s,j}\left\langle
             \mathbf1_{E_{s,j}},P_0\cdots P_{m-1}\mathbf1_{E_{s,j}}
                                        \right\rangle
~~~

with counting measure. This counts the levels common to two bins. The $P_i$ commute with eigenvalues $\cos^2(\pi a y^i/p)$ on character $a$, so $J(m)$ is nonincreasing. For $`r=\mathop{\mathrm{ord}}_p(y)`$ put $Q=P_0\cdots P_{r-1}$ and $z=1-t$. The Abel average uses the same quadratic forms with the product replaced by

~~~math
          t(I-z^r Q)^{-1}\sum_{j=0}^{r-1} z^j P_0\cdots P_{j-1}.
~~~

This follows by splitting at multiples of $r$, with empty product the identity. The inverse exists by contraction. In particular rational $t$ gives a rational result. The [exact check](verify_abel_match_counts.py) compares this formula against 97 direct coefficients and their tail bound at every eligible multiplier for odd primes through 19, at $t=1/2,1/3,1/5$.

For any integer $m\ge1$ monotonicity gives

~~~math
          \frac{A_{p,y}(t)-1+z^m}{z^m}
                  \le J(m)\le \frac{A_{p,y}(t)}{1-z^{m+1}}.          \tag{3}
~~~

Use $J(j)\le1$ before $m$ and $J(j)\le J(m)$ afterwards for the first inequality. Use $J(j)\ge J(m)$ through $m$ for the second. To prove (1) we need more than monotonicity. By the [exponential lower bound (1)](a-sharp-order-lower-bound-for-matches-of-ordinary-binary-subsets.md) through $\lfloor(n+1)/8\rfloor$, with $n$ the bit length,

~~~math
        A_{p,y}(t)\ge
         \frac{c\,t(1-z^{\lfloor(n+1)/8\rfloor+1})}
                     {1-z e^{-C D^2}} .
~~~

For fixed $t$ the parenthesis tends to one uniformly in $y$. The denominator is at most $t+CD^2$. If $D<t^{1/3}$ this gives the desired order, and larger $D$ already suffices.

## One prime for the whole sum

Suppose growth fails. For any fixed $a>0$ choose units of log measure $H\sim a t^{2/3}$ as $t\downarrow0$, using the [power selection and independent copies](a-square-root-test-for-matches-at-every-large-block-length.md#choosing-a-prescribed-scale-and-many-copies). This time put $B=\lceil H^{-2}\rceil$, use a prime root of degree $k>B^5$ over the unit field and take sufficiently large admitting primes after these choices. In particular $n>B$. The choice works with arbitrarily large primes at every sufficiently small $t$.

Here are the consequences of the product construction that we need. The [single phase estimates (5)](a-square-root-test-for-matches-at-every-large-block-length.md#a-unit-step-at-one-phase) are in terms of $H$ and the cost bound $H+H^2$ alone. They give

~~~math
                  D=2\sqrt{H/\pi}+O(H^{2/3}).
~~~

With cut weights $Z_s/Z$ discard an exceptional fraction $O(B/k+H\ln^6(1/H)+H^{3/4})=o(\sqrt H)$ as in [the smaller mass calculation](a-square-root-test-for-matches-at-every-large-block-length.md#the-smaller-mass-on-many-copies). Explicitly, discard residues too close to the two ends of the length intervals, then require the full state law $\mu$ in one coordinate to satisfy

~~~math
  1-C(\mu)=H+O(H/\ln^3(1/H)),\qquad Q(\mu)\le H^{5/4},
~~~

where $C(\mu)$ and $Q(\mu)$ denote the unit affinity and fourth order sum of that calculation. Markov's inequality gives the stated fraction. The same cuts now work for every $1\le m\le B$. At each such cut the tested coordinates have law $\nu\otimes\mu^{\otimes(m-1)}$, with $\nu$ the omitted law. Leaving out that first coordinate costs a relative loss at most $d(\nu)/2$ on restoring it, whose weighted average is $O(\sqrt H)$.

For the last $m-1$ coordinates the match fraction is

~~~math
             \left(\frac{1+C(\mu)}2\right)^{m-1}
                 \mathbb E\exp\left(-\tfrac12
                       \left|\sum_{i=1}^{m-1}U_i\right|\right)
~~~

with the symmetric independent variables of [equations (10)–(11)](a-square-root-test-for-matches-at-every-large-block-length.md#the-smaller-mass-on-many-copies). Their variance is $(4+o(1))H$ and fourth moment $O(H^{5/4})$, uniformly on the retained cuts. If $mH\to u>0$, the characteristic function of their sum tends to $e^{-2u v^2}$ at frequency $v$ by Taylor expansion. Thus the sum tends in distribution to $`2\sqrt u\,G`$ for $G$ a standard normal. The fraction tends to

~~~math
              e^{-u/2}\mathbb E e^{-\sqrt u\,|G|}
                   =2\Pr(G>\sqrt u),
~~~

by completing the square. This also holds at $u=0$ by the variance bound. Uniformly for all lengths under consideration the fraction is at most $e^{-(m-1)H/3}$ by the first factor.

In the Abel sum the contribution from $m>B$ is at most $z^{B+1}=o(\sqrt H)$. The exceptional cuts also cost $o(\sqrt H)$. On the retained cuts use $u=mH$ and the exponential majorant. As $t/H\to0$, $z^{\lfloor u/H\rfloor}\to1$ for fixed $u$, so dominated convergence on the step functions gives

~~~math
            A_{p,y}(t)\sim\frac tH\int_0^\infty
                               2\Pr(G>\sqrt u)\,du=\frac tH .
~~~

The integral is $\mathbb E G^2=1$. Hence

~~~math
            D+A_{p,y}(t)
               =t^{1/3}\left(2\sqrt{a/\pi}+a^{-1}+o(1)\right).
~~~

Choose $a=\pi^{1/3}$ to obtain (2). This use of the Abel average preserves the rate of the obstruction with just one translation in the statement. The Tauberian bounds (3) alone give no strict improvement of the constant.
