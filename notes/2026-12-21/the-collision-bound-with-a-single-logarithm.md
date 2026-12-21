# The collision bound with a single logarithm

## Ordinary collision cost at the short length

Take independent fair binary polynomials $f,g$ of length $N$, starting at degree zero. Use either of the two readings of [the quadratic estimate](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives).

* At an odd prime $p$ of bit length at least $N$, take $x$ of order at least $N$ and put $C_i(N)=\Pr((T-x)^i\mid f-g\bmod p)$.
* For a monic integer polynomial $R$ with unit constant term and at least one nontorsion root, take $x=T\bmod R$ and $C_i(N)=\Pr(R^i\mid f-g)$ over the integers. Products and repeated factors are allowed.

Write $b_i(N)=-\ln C_i(N)$, $a=b_1(N)$, $t=a/N$ and $L=\ln(1/t)$. For any monic polynomial $A$ with unit constant term let $f_A(s)$ denote the log volume of its first $s$ coefficient shifts.

**Theorem.** For sufficiently small $t$, use the same polynomial $F$ as in the quadratic estimate. It vanishes at $x$. Write $D=\deg F$, $H=\ln M(F)$ and $X=f_F(N-D)-(N-D)H$. Then

~~~math
      0\lt H\ll t,\qquad DL\ll X\ll a,\qquad
      \boxed{\displaystyle
             a=NH+X+O\left(\frac XL+N e^{-c/\sqrt t}\right).}           \tag{1}
~~~

In particular for all positive integers $k$, using length $kN$ in the same reading,

~~~math
      \boxed{\displaystyle
             b_k(kN)\le k^2a+
                       O\left(k^2\left(\frac XL+N e^{-c/\sqrt t}\right)\right)
                     \le k^2 a(1+O(1/L)).}                              \tag{2}
~~~

The long reading at a prime only requires the indicated hypotheses at the short length. All constants including $c>0$ are absolute.

The relative error on $X$ in (1) replaces $(1+\ln\ln L)/L$ by $1/L$. The tradeoff is an exponential error in $1/\sqrt t$. The earlier bound with an exponential error in $1/H$ can still be used when the excess is extremely small. We also give a signed comparison below that keeps an explicit contribution from the remaining congruences.

## Keeping the projected relations

For $j\le N$ write $\Lambda_j$ for the integer relations of the first $j$ powers. At threshold $v$, minimize $\ln\det M+v(j-\mathop{\mathrm{rank}}M)$ over sublattices of $\Lambda_j$, taking greatest rank at ties. Use covolume in the span and determinant one at rank zero. Let $M$ be the minimizer at $N$ for $u=\ln\sqrt2$, let $h$ be its codimension, and take $F$ to be the monic gcd of its rows.

Put $\lambda=\sqrt t$. The [first interval of shifts and estimates (5)–(6)](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-lattice-and-its-first-interval-of-shifts) supply a monic polynomial $Q$ of degree $d$ with unit constant term and a width $m$ with

~~~math
     D\le h\le d\lt m,\qquad m\ll N\sqrt t,\qquad
     dL\ll X\ll a,\qquad 0\lt H\ll t,\qquad
                     f_F(N-D)\le\ln\det M+2uh .                        \tag{3}
~~~

In fact $m$ is at most three times the first width with nonzero minimizer at $\lambda$, whose preceding width costs $\lambda$ per site and thus has length at most $48a/\lambda$. The minimizers at $m,m+1$ for $\lambda$ consist of all fitting shifts of $Q$. Write $T_j$ for the lattice spanned by the fitting shifts of $Q$ in width $j$. We have $T_N\subseteq M$ by nesting and shifts.

Let $\Pi$ be orthogonal projection off the span of $T_N$. For a lattice $A$ use $\Theta_A=\sum_{v\in A}\exp(-\lVert v\rVert^2)$. Put

~~~math
                J=\Pi\Lambda_N,\qquad
                A_Q=f_Q(N-d)+\tfrac12 d\ln\pi-\ln\Theta_J .
~~~

For every fixed $\epsilon>0$, as soon as $t$ is sufficiently small in terms of $\epsilon$,

~~~math
          \boxed{\displaystyle
              A_Q-\epsilon d-N e^{-c_\epsilon/\sqrt t}
                     \le a\le A_Q+C d\sqrt t .}                       \tag{4}
~~~

Here $C$ is absolute. To prove this apply the [Gaussian comparison (2) and (5)](../2026-12-20/retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#an-upper-bound-from-an-early-recurrence) at the two consecutive widths above. Its dual hypothesis follows since each orthogonal quotient of $T_m$ of rank $\ell$ has determinant at most $e^{\lambda\ell}$ by testing its kernel in the minimization. Also $\ln(\det T_{m+1}/\det T_m)\le\lambda$ by padding. The Gaussian quantity there is exactly $\exp(-A_Q)$. For $q$ large with $qm/N\le1/4$, its estimates give

~~~math
       -O(d\lambda)\le A_Q-a
           \le O\left(d(\lambda+qm/N)+m e^{-c q}+N e^{-c/\lambda}\right).
~~~

Choose $q=\lfloor\gamma/\sqrt t\rfloor$, with $\gamma>0$ sufficiently small in terms of $\epsilon$. By (3), $qm/N\ll\gamma$. This proves (4) after decreasing $c_\epsilon>0$.

## Passing to the final polynomial

Write $\Gamma=\Pi M$ and let $J'$ be the orthogonal projection of $J$ off $\Gamma$. The integral kernel of $\Pi$ is $T_N$ by monic division, so $\Gamma$ is primitive in $J$, has rank $d-h$, and

~~~math
              \ln\det\Gamma=\ln\det M-f_Q(N-d).
~~~

In fact $M$ is primitive in $\Lambda_N$ by optimality and both contain $T_N$. By summing over cosets of $\Gamma$ and centering each translated Gaussian by Poisson summation,

~~~math
   \Theta_J\le\Theta_\Gamma\Theta_{J'}
      =\frac{\pi^{(d-h)/2}}{\det\Gamma}\,
             \Theta_{J'}\sum_{\xi\in\Gamma^\vee}e^{-\pi^2\|\xi\|^2},    \tag{5}
~~~

where the dual is taken in the span.

Every sublattice of $e^{-u}J'$ and of $e^u\Gamma^\vee$ has determinant at least one. Indeed $J'$ is the projection of $\Lambda_N$ off $M$. A sublattice in that projection lifts with $M$ to a trial at threshold $u$. In the other direction every orthogonal quotient of $\Gamma$ is one of $M$, so its determinant is bounded above by $e^u$ per rank. The inverse determinants of such quotients are the determinants of the primitive dual sublattices. These are the [two variational comparisons](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#choosing-a-sublattice-of-the-kernel).

By the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at fixed scales, the last two factors on the right of (5) have log at most $O(h)$ and $O(d-h)$ respectively. Consequently

~~~math
                A_Q\ge\ln\det M-O(d)\ge f_F(N-D)-O(d).
~~~

By (4) with $\epsilon=1$ this bounds $a$ from below up to $O(d+N e^{-c/\sqrt t})$. Conversely the [collision upper bound (1)](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group) applied to the fitting shifts of $F$ gives $a\le f_F(N-D)+D\ln2$. Now use (3) and $f_F(N-D)=NH+X-DH$ to obtain (1).

## The long word and a signed bound

For $A=F$ or $Q$, let $b=\deg A$. The shifts of $A^k$ give relations at order $k$. The same collision upper bound in width $kN$, followed by the [power comparison (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width), yields

~~~math
       b_k(kN)\le f_{A^k}(k(N-b))+kb\ln2
                 \le k^2(f_A(N-b)+b/2)+kb\ln2 .
~~~

Taking $A=F$ proves (2) by (1) and (3), since $e^{-c/\sqrt t}=O(t/L)$. Taking $A=Q$ and using (4) instead gives

~~~math
  \boxed{\displaystyle
    \frac{b_k(kN)}{k^2}-a
       \le \ln\Theta_J-
       \left(\frac{\ln\pi-1}{2}-\frac{\ln2}{k}-\epsilon\right)d
            +N e^{-c_\epsilon/\sqrt t}.}                              \tag{6}
~~~

For example, along any sequence with $k\to\infty$, $t\to0$, $\ln(N/d)=o(1/\sqrt t)$ and $\ln\Theta_J=o(d)$, the right side is at most $-((\ln\pi-1)/2-o(1))d$ by letting $\epsilon$ decrease after taking the limit. The theta condition holds when the ordinary kernel consists exactly of the fitting multiples of $Q$. In general the term in (5) from projection of the additional relations must be accounted for.

## The number of ordinary collisions

For the [series of ordinary and higher order collisions (1)](the-number-of-ordinary-collisions-needed-for-convergence.md#a-series-of-rational-coefficients), let $r_k$ be the least positive integer giving radius at least one. Then unconditionally

~~~math
              \boxed{\displaystyle r_k\le k^2(1+O(1/\ln k)).}         \tag{7}
~~~

In fact for sufficiently large $k$ and $r\ge k^2(1+C/\ln k)$ with $C$ sufficiently large and absolute, all derivatives converge absolutely at one.

Write $N$ for the short length and $n=kN$ for the bit length. Each summand before averaging over primes is $\exp(b_k(kN)-ra)$. For $t>2/k$ the contribution at a prime even from all $2^n$ possible multipliers is at most $\exp(-(2-2\ln 2)n)$ by identical pairs at length $n$. For $t\le2/k$, we have $L\ge\ln(k/2)$, so (2) bounds each summand by $\exp(-k^2 a/\ln k)$ after choosing $C$.

For completeness, sort the latter multipliers by $s/2\lt t\le s$ with $s$ starting at $2/k$ and halving. Only multipliers with $\sqrt p\lt\mathop{\mathrm{ord}}_p(x)\le(p-1)/2$ enter the series, hence the order exceeds $n$ at large $n$. By splitting the word into $k$ blocks the long ordinary collision probability is at least $e^{-ka}\ge e^{-ns}$. The largest atom is at least this large. The [count of slow multipliers (1)](../2026-12-18/counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md) bounds the total in this class at any sufficiently large prime by

~~~math
   \exp\left(C_0 n s^{9/4}(\ln(1/s))^{1/4}
                        -\frac{k n s}{2\ln k}\right)
       \le \exp\left(-\frac{k n s}{4\ln k}\right).
~~~

As in the [upper estimate for the sum](the-number-of-ordinary-collisions-needed-for-convergence.md#the-upper-estimate-for-the-sum), at fixed $k$ we have $t\gg(\ln\ln N/\ln N)^3$ for large $N$. Thus only $O(\ln\ln N)$ classes occur, and their sum decays faster than any inverse power of $N$ uniformly before averaging. This proves (7) with the stated convergence. The error still allows $r_k\ge k^2$ at every order.
