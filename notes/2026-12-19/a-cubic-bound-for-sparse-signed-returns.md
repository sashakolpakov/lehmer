# A cubic bound for sparse signed returns

The log of the signed return series at activity $\lambda H/2$ is $O(wH\lambda^3)$ uniformly in the unit, at every width. Here $H$ is the log Mahler measure. There is no hypothesis on the number, sizes or angular distribution of contracting conjugates. The proof uses a counting property of the orbit of a contraction. Visiting a small ball many times forces many further visits to a larger ball by adding the differences of visiting times.

## The bound

Take any nontorsion algebraic unit $\alpha$ of log Mahler measure $0<H\le1/2$. With both signs allowed independently, put

~~~math
 Z_w(x)=\sum_{\substack{v\in\{0,1,-1\}^{w}
                    \\ \sum_{j=0}^{w-1}v_j\alpha^j=0}}
                           x^{|\{j:v_j\ne0\}|}.
~~~

On the character torus of $\mathbb Z[\alpha]$ use Haar probability and let $y_\xi$ be the angle in radians at $\xi\in\mathbb Z[\alpha]$. Write

~~~math
 F_I(t)=\int\exp\left(t\sum_{j\in I}\cos y_{\alpha^j}\right),
 \qquad P(t)=\lim_{n\to\infty}\frac1n\ln F_{[0,n)}(t).
~~~

All intervals of indices are taken on the integers.

**Theorem.** For $0<\lambda\le1$ and every positive integer $w$,

~~~math
  \boxed{\displaystyle
     0\le\frac{\ln Z_w(\lambda H/2)}{wH}\ll \lambda^3,
     \qquad \frac{P(\lambda H)}H\ll \lambda^3+H\lambda^2 .}                                     \tag{1}
~~~

All implied constants are absolute. The earlier [unconditional low-activity estimate (8)](../2026-12-18/a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#a-logarithmic-improvement-at-low-activity-without-any-spreading-hypothesis) gave $O(\lambda^2/\ln(1/\lambda)+H\lambda^2)$ at small $\lambda$.

For a finite consequence take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth. At the original $n$-bit prime let $y$ be the selected multiplier and $\rho$ the log binary support at $y$ divided by $n$. Define $Z_w$ by the same signed returns evaluated at $y$ in the prime field. Then for $0<\lambda\le1$,

~~~math
          \sup_{1\le w\le n}\frac{\ln Z_w(\lambda\rho/2)}{w\rho}
                      \ll \lambda^3 .                   \tag{2}
~~~

Indeed the lifted unit has $H\sim\rho$, degree $d$ with $d\ln n=o(n)$, and all those returns lift by the bound $d\ln n+nH<\ln p$ on the log norm of a nonzero signed difference. For $\lambda\le1/2$ use (1) with parameter $\lambda\rho/H$. For larger $\lambda$ the sum over all signed words suffices.

### Counting by weight and sampling sites

Let $R_{w,k}$ be the number of signed returns with exactly $k$ occupied sites. For every $1\le k\le w$,

~~~math
        R_{w,k}\le\left(C\left(\frac{w}{kH^2}\right)^{1/3}\right)^k
~~~

with $C$ absolute. Indeed for $k\le wH$ apply (1) at $\lambda=(k/(wH))^{1/3}$ and keep one coefficient. For $k>wH$ use $R_{w,k}\le(2ew/k)^k$. This also holds with $H$ replaced by $\rho$ at the primes in (2). In particular the log count for $k\le wH^4$ is at most $(k/2)\ln(w/k)+O(k)$, with a growing saving inside that range.

Choose $m$ sites uniformly without replacement. The probability of any two different binary sums on them coinciding is at most

~~~math
         Z_w(m/w)-1\le
                \exp\left(\frac{C m^3}{(wH)^2}\right)-1
                         \qquad(1\le m\le wH/2).
~~~

Indeed a given support of size $k$ is included with probability at most $(m/w)^k$. Thus if $wH\to\infty$, a random mask of size $o((wH)^{2/3})$ has **all** its binary sums distinct with probability tending to one. This holds also at the selected prime with $\rho$ in place of $H$.

## A contraction and two counting estimates

Let $\Pi$ be orthogonal projection onto the real span in $\ell^2(\mathbb N_0)$ of the real and imaginary parts of $(z^i)_{i\ge0}$ for conjugates $z$ inside the unit disk. Denote this span by $V$. Set

~~~math
       a=1-e^{-2H},\qquad u_i=\Pi e_i/\sqrt a,\quad
       x_i=\|u_i\|^2,\qquad v_i=\langle u_0,u_i\rangle .
~~~

We use the [projection identities (3)](../2026-12-18/the-sparse-pressure-at-maximal-projection-fourth-moment.md#the-distribution-forced-by-near-equality),

~~~math
  x_0=1,\qquad x_i\downarrow0,\qquad
  x_{i-1}-x_i=(e^{2H}-1)v_i^2\quad(i\ge1),\qquad
                        a\sum_{i\ge0}u_i u_i^*=I_V.                   \tag{3}
~~~

The first three identities follow from the Blaschke product of the contracting roots. The last is Parseval on $V$. The adjoint $A$ of the left shift restricted to $V$ is a contraction with $u_i=A^i u_0$. For a unit vector $e\in V$ define the probability weights

~~~math
                      \mu_e(i)=a|\langle e,u_i\rangle|^2 .
~~~

Two bounds will be used.

1. For any interval $J\subseteq[0,1]$,

~~~math
                  \sum_{i\ge1:x_i\in J}\mu_{u_0}(i)\le |J|+O(H).      \tag{4}
~~~

Indeed these weights are $e^{-2H}(x_{i-1}-x_i)$ by (3), with mesh $O(H)$.

2. For any $Y\in V$ with $`R=\|Y\|>0`$, $0<s\le R/8$, and any unit $e$,

~~~math
 \begin{aligned}
   \#\{i\ge0:\|u_i-Y\|\le s\}&\le 1+O\big(s/(HR^3)\big),
   \\ \sum_{i:\|u_i-Y\|\le s}\mu_e(i)&\ll H+s/R .
 \end{aligned}                                                       \tag{5}
~~~

Let $I$ be the set in the first line, finite by (3). If nonempty let $j=\max I$ and $`D=\{j-i:i\in I\}`$. For $q=j-i$ in $D$,

~~~math
              \|u_{j+q}-u_j\|=\|A^q(u_j-u_i)\|\le 2s .
~~~

By telescoping and contraction, every sum $q$ of $m=\lfloor R/(8s)\rfloor$ members of $D$ has $`\|u_{j+q}-u_j\|\le2ms`$. In particular $\langle u_{j+q},Y/R\rangle\ge R/2$. By (3) there are at most $4/(aR^2)$ such indices. The sumset of $m$ copies of $D$ in the integers has cardinality at least $m(|D|-1)+1$, giving the first bound. Each weight on $I$ is at most $a(R+s)^2$, and $R\le8/7$ if $I$ is nonempty. This proves the second bound.

## A second derivative of the tilted integral

For a finite $I\subseteq\mathbb N_0$ let $\mathbb E_t$ be expectation under the integrand of $F_I(t)$ normalized to a probability. Use

~~~math
       Q(\xi)=\mathbb E_t\cos y_\xi,\qquad
       m=\sup_{i\in I}Q(\alpha^i)
~~~

with $m=0$ for $I$ empty. The $Q(\xi)$ lie in $[0,1]$ by the expansion in characters with nonnegative coefficients. For every $\xi\in\mathbb Z[\alpha]$ there is a vector $U(\xi)\in V$ defined additively by $U(\alpha^i)=u_i$. This is well-defined since every integer relation on the powers vanishes also at each contracting conjugate. For a unit $e$ the map $\ell(\xi)=\langle e,U(\xi)\rangle$ generates a real one-parameter family of translations of the torus, adding $s\ell(\xi)$ to $y_\xi$.

With $t=\lambda H$ we have

~~~math
 \boxed{\displaystyle
    |\ell(\xi)|^2 Q(\xi)
       \le \frac{t}{a}\left(m+\frac12\sum_{i\in I}\mu_e(i)
                  \big(Q(\xi+\alpha^i)+Q(\xi-\alpha^i)\big)\right).}    \tag{6}
~~~

Indeed transfer two derivatives from the cosine to the density by integration by parts. Writing $s_i=\ell(\alpha^i)$ gives

~~~math
 |\ell(\xi)|^2Q(\xi)=
 t\sum_{i\in I}s_i^2\mathbb E_t(\cos y_\xi\cos y_{\alpha^i})
 -t^2\mathbb E_t\left(\cos y_\xi
                    \left(\sum_{i\in I}s_i\sin y_{\alpha^i}\right)^2\right).
~~~

At $\xi=0$ the two terms cancel. Therefore the second term at any $\xi$ is bounded above by $t\sum_i s_i^2 Q(\alpha^i)$. Apply the cosine product formula to obtain (6).

We use the [monotonicity and boundary estimates (3)](../2026-12-18/a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#monotonicity-of-the-local-expectations). With $A_n(t)=Q(1)$ for $`I=\{1,\ldots,n\}`$ they give

~~~math
  0\le \ln Z_w(t/2)\le \ln F_{[0,w)}(t)\le wP(t),\qquad
  P(t)/t\le\lim_n A_n(t)+t/2,\qquad
  m\le P'_+(t)\le P(2t)/t .                                          \tag{7}
~~~

The first inequality for the series uses $t\le1$. The last bound on $m$ holds for every finite $I$ at once. The derivative estimate follows by translating each chosen site far inside a long interval, increasing the couplings to $t$ on the rest, and using monotonicity and convexity.

## Two estimates for the other character in (6)

We can restrict to $\lambda\le1/4$, since (1) at larger $\lambda$ follows from $P(t)\le t$. First, choosing $e$ parallel to $U(\xi)$ in (6) and bounding all means by one gives, for $`R=\|U(\xi)\|>0`$,

~~~math
                         Q(\xi)\ll\min(1,\lambda/R^2).                \tag{8}
~~~

In particular $A_n(t)\ll\lambda$. Applying this at $2t$ in (7) gives $m\ll\lambda$.

For $0<R\le3$, apply (6) with the same $e$ and use (8) on the right. For either sign, the $\mu_e$ mass where $`\|U(\xi)\pm u_i\|\le s`$ is $O(H+s/R)$ for every $s>0$, by (5) and the trivial bound for $s>R/8$. For $0<z<1$ the condition $Q(\xi\pm\alpha^i)>z$ implies distance at most $C\sqrt{\lambda/z}$. Integrating these masses over $z$ yields

~~~math
                Q(\xi)\ll\min\left(1,\frac{\lambda^{3/2}}{R^3}
                              +\frac{\lambda(\lambda+H)}{R^2}\right). \tag{9}
~~~

We now apply (6) with $e=u_0$. Write $r=|\langle u_0,U(\xi)\rangle|$ and suppose $I\subseteq\mathbb N_{\ge1}$, $R\le2$, so the norms on the right of (6) are at most three. For $0<z<1$ put

~~~math
             b(z)=C\left(\sqrt\lambda\,z^{-1/3}
                           +\sqrt{\lambda(\lambda+H)}\,z^{-1/2}\right)
~~~

with a sufficiently large constant. By (9), $Q(\xi\pm\alpha^i)>z$ implies $|\sqrt{x_i}-R|\le b(z)$. The possible $x_i$ occupy an interval of length $O(Rb(z)+b(z)^2)$, so (4) gives

~~~math
       \sum_{i\in I}\mu_{u_0}(i) Q(\xi\pm\alpha^i)
                            \ll H+\lambda+R\sqrt\lambda .            \tag{10}
~~~

Indeed integrate the interval bound over $\lambda\le z\le1$ and use probability at most one for the omitted part. The integral of $b(z)^2$ there is $O(\lambda+\lambda(\lambda+H)\ln(1/\lambda))=O(\lambda+H)$ and that of $b(z)$ is $O(\sqrt\lambda)$.

Consequently $r^2Q(\xi)\ll\lambda(H+\lambda+R\sqrt\lambda)$. For $r>0$ combine this with $R^2Q(\xi)\ll\lambda$ from (8). Bounding the minimum of $C\lambda^{3/2}R/r^2$ and $C\lambda/R^2$ by their geometric interpolation with weights $2/3,1/3$ gives

~~~math
                Q(\xi)\ll\min\left(1,\left(\frac{\lambda}{r}\right)^{4/3}
                                   +\frac{\lambda(\lambda+H)}{r^2}\right).
                                                                         \tag{11}
~~~

Finally take $`I=\{1,\ldots,n\}`$ and apply (6) to $\xi=1$ with $e=u_0$. For the two other characters $\xi'=1\pm\alpha^i$ we have $`\|U(\xi')\|\le2`$ and

~~~math
             |\langle u_0,U(\xi')\rangle|\ge1-|v_i|
                      \ge (1-x_i)/2 .
~~~

Put $s_i=1-x_i$. By (3), $1\ge x_{i-1}=x_i+(e^{2H}-1)v_i^2\ge e^{2H}v_i^2$. Thus $1-|v_i|\gg\max(s_i,H)$. The weights $\mu_{u_0}(i)$ are at most $s_i-s_{i-1}$. Apply (11) and bound the decreasing right-endpoint sum by the integral

~~~math
 \sum_{i\ge1}\mu_{u_0}(i)Q(1\pm\alpha^i)
        \ll\int_0^1\left[\min\left(1,(\lambda/s)^{4/3}\right)
          +\min\left(1,\frac{\lambda(\lambda+H)}{\max(s,H)^2}\right)\right]ds
          \ll\lambda .
~~~

For the second summand use $\min(1,2\lambda^2/s^2)$ if $\lambda\ge H$, and $2\lambda H/\max(s,H)^2$ otherwise. Since $m\ll\lambda$, formula (6) gives $A_n(t)\ll\lambda^2$ uniformly in $n$. By (7), $P(t)/H\ll\lambda^3+H\lambda^2$.

## Removing the one-site constant term

For the signed returns the constant Fourier coefficient at each site can be taken out exactly. Suppose $\lambda\le1/8$, set $t=\lambda H$ and $u=2t$. Write

~~~math
                 e^{u\cos y}=\sum_{k\in\mathbb Z}D_k(u)e^{iky} .
~~~

The coefficients are nonnegative and symmetric, $1\le D_0(u)\le e^u\le2$, $D_1(u)\ge u/2$ and $\sum_{k\ge2}D_k(u)=O(u^2)$ by expansion. Every Fourier coefficient of $1+t\cos y$ is bounded by the corresponding one of $e^{u\cos y}/D_0(u)$. Multiplying and taking the constant character therefore gives

~~~math
          Z_w(t/2)\le F_{[0,w)}(u)/D_0(u)^w.
~~~

When inserting site zero before $`I=\{1,\ldots,n\}`$ at coupling $u$, the normalized ratio is

~~~math
 \frac{F_{[0,n+1)}(u)}{D_0(u)F_I(u)}
       =1+2\sum_{k\ge1}\frac{D_k(u)}{D_0(u)}\,Q(k)
       \le 1+O(u\lambda^2+u^2\lambda).
~~~

Here $Q$ is computed on $I$ at $u$. We used the bound just proved for $Q(1)$ and (8) for $Q(k)$ with $k\ge2$, since $U(k)=k u_0$. The ratio is one for the initial empty interval. Translation preserves the integrals, so multiplying these bounds gives $\ln Z_w(t/2)\ll wH\lambda^3$. At larger $\lambda$ the sum over all words suffices. This proves (1).

This controls sparse returns even if the contracting log mass is concentrated on a few roots. It still allows positive limiting pressure at each fixed $\lambda>0$ and does not imply a uniform positive lower bound on binary growth.
