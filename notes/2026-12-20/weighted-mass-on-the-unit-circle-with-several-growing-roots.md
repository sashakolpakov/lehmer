# Weighted mass on the unit circle with several growing roots

For a reciprocal unit polynomial, the integer coefficients of a rational function link its growing powers to its unit-circle roots. We give a lower bound for the total absolute weight on those roots. It allows many growing terms of different sizes and arbitrarily close arguments. We first pass to an arithmetic progression, then locate an interval on which their **sum** has controlled second derivative.

## The estimate

Let $P$ be a monic irreducible reciprocal integer polynomial of degree $d$ with $0\lt H=\ln M(P)\lt 1$. Write $r$ for the number of roots off the unit circle and $b$ for the number of nonreal conjugate pairs strictly inside it. For any nonzero $Q\in\mathbb Z[z]$ of degree less than $d$, put

~~~math
       L=d-\deg Q,\qquad
       K_Q=\sum_{\substack{P(\alpha)=0\\|\alpha|=1}}
                          \frac{|Q(\alpha)|}{|P'(\alpha)|}.
~~~

**Theorem.** Uniformly in these data,

~~~math
       \boxed{\displaystyle
       \min(L,1/H)^{1/(b+1)}\le 10^{14} r^4 \exp(4\pi K_Q).}          \tag{1}
~~~

In particular when $L\ge 1/H$,

~~~math
            K_Q\ge\frac{\ln(1/H)}{4\pi(b+1)}
                            -\frac{\ln r}{\pi}-O(1).                 \tag{2}
~~~

Along any sequence with $H\to0$ the choice $Q=1$ meets this length condition eventually. Indeed $d\to\infty$ by finiteness in bounded degree and measure, and [Voutier's degree bound](https://arxiv.org/abs/1211.3110) gives $H>\tfrac14(\ln\ln d/\ln d)^3$, hence $dH\to\infty$. Thus if $r$ stays bounded, even the sum of reciprocal derivative magnitudes on the unit circle must diverge. For a Salem number $b=0$ and $r=2$. The last section gives a bound for this case even when $L$ is just three.

The [single growing power estimate](fourier-approximation-on-one-logarithmic-interval-of-growing-powers.md#statement) controls approximation modulo one with errors on a specified interval. Here we use the exact integer sequence on the entire line. The [construction of integral traces on a finite interval](an-optimal-interval-of-integral-traces-on-the-actual-salem-conjugates.md) allows denominators that can obstruct integrality beyond that interval.

## The integer sequence

Set $e(t)=\exp(2\pi \mathrm i t)$ and

~~~math
   c_\alpha=-\frac{Q(\alpha)}{\alpha P'(\alpha)},\qquad
   a_j=\sum_{P(\alpha)=0}c_\alpha\alpha^{-j}=U_j+V_j
                                        \qquad(j\in\mathbb Z),
~~~

where $U_j$ sums over the roots off the unit circle and $V_j$ over the remaining roots. Both are real. All $c_\alpha$ are nonzero by irreducibility and the degree restriction. The partial fraction expansion

~~~math
             \frac{Q(z)}{P(z)}
                    =\sum_\alpha\frac{c_\alpha}{1-z/\alpha}
~~~

has Taylor coefficients $a_j$ at zero for $j\ge0$, integers since $P(0)=1$. The expansion at infinity has coefficient $-a_{-k}$ at $z^{-k}$ for $k\ge1$, also integral since $P$ is monic. It starts in degree $-L$. Consequently

~~~math
       a_j\in\mathbb Z\quad(j\in\mathbb Z),\qquad
       a_j=0\quad(-L\lt j<0),\qquad
       |U_j|\le K_Q\quad(-L\lt j<0).                                   \tag{3}
~~~

On every progression $a+qj$, $V_{a+qj}$ has the form $`\int e(jt)\,d\nu(t)`$ for a complex measure on $\mathbb R/\mathbb Z$ of variation at most $K_Q$. Use one atom for each unit-circle root, with mass $c_\alpha\alpha^{-a}$ at the argument in turns of $\alpha^{-q}$. It follows that

~~~math
      e(U_{a+qj})=e(-V_{a+qj})=\int e(jt)\,d\mu(t),\qquad
      \|\mu\|_{\rm TV}\le \exp(2\pi K_Q).                            \tag{4}
~~~

Here $`\mu=\sum_{k\ge0}(-2\pi\mathrm i)^k\nu^{*k}/k!`$ with the point mass at zero for $k=0$. This series converges absolutely in total variation.

## A derivative estimate uniform in the exponents

Let $u$ be a sum of at most $r$ complex exponentials $A_i\exp(\lambda_i t)$ with $|\lambda_i|\le\delta$. On any real interval $J$ of length $1/\delta$, with supremum norms on $J$, we claim

~~~math
       \|u'\|_\infty\le 10^4 r^2\delta\|u\|_\infty,\qquad
       \|u''\|_\infty\le 10^8 r^4\delta^2\|u\|_\infty .              \tag{5}
~~~

It suffices to prove the first estimate and reapply it. Rescale to $[-1,1]$, writing $f(t)=\sum_i B_i\exp(\gamma_i t)$ with distinct $|\gamma_i|\le1$. Put $M=\sup_{[-1,1]}|f|$. We first show

~~~math
                  \sup_{|z|\le2}|f(z)|\le 2^{24r} M .
~~~

For fixed $|z|\le2$ interpolate $(1+w)^{10rz}$, using the logarithm at $1$, on the distinct nodes $w_i=\exp(\gamma_i/(10r))-1$. They have modulus below $1/8$. On $|w|=1/2$ the function has modulus at most $2^{20r}$ by the logarithm series. Its divided difference on the first $j+1$ nodes has modulus at most $2^{20r}3^{j+1}$, by integrating the function divided by $\prod_{i=1}^{j+1}(w-w_i)$ around this circle with factor $1/(2\pi\mathrm i)$. The residue formula gives exactly the divided difference. Each factor $w-w_i$ has coefficient sum in absolute value at most three in powers of $1+w$. Thus the Newton interpolant in these powers has absolute coefficient sum at most

~~~math
                    2^{20r}\sum_{j=0}^{r-1}3^{2j+1}\le 2^{24r}.
~~~

Evaluating at each node, multiplying by $B_i$ and summing expresses $f(z)$ as the same linear combination of $f(j/(10r))$ for $0\le j\lt r$. This proves the bound on the disk.

Apply the three-circles theorem to $f((w+w^{-1})/2)$ on $1\le |w|\le2$. The two bounds are $M$ and $2^{24r}M$, so at $|w|=\exp(s)$ with $s=1/(24r)$ the bound is $\exp(1)M$. The image ellipse has sum of distances to the foci $\pm1$ equal to $2\cosh s$. Every disk of radius $s^2/2$ centered on $[-1,1]$ lies in the filled ellipse by the triangle inequality. The maximum principle and Cauchy's estimate give $|f'|\le 2\exp(1)M/s^2$ throughout the real interval. Scaling the derivative by $2\delta$ proves (5).

## Selecting a progression and an interval

Write $R=\min(L,1/H)^{1/(b+1)}$, $W=\lfloor R\rfloor$ and $\delta=10/W$. We have $R\le20/\delta$. If $r^4\delta\ge10^{-12}$ then (1) already follows. Assume henceforth $r^4\delta<10^{-12}$.

There is an even $q$ with $2\le q\le2W^b$ such that every off-circle root raised to $q$ has argument of absolute value at most $2\pi/W$. Take the $b$ arguments in turns of the squares of one representative per interior nonreal pair. Among their simultaneous multiples from zero to $W^b$ modulo one, two lie in the same box of side $1/W$. Double the difference of their indices. Conjugation and reciprocity cover the other nonreal roots, and the real roots have positive even powers. For $b=0$ just take $q=2$.

For each $0\le a\lt q$, extend $U_{a+qj}$ to the real function

~~~math
       u(t)=\sum_{|\alpha|\ne1} c_\alpha\alpha^{-a}
                                     \exp(t\log(\alpha^{-q})),
~~~

using the principal logarithms. The imaginary parts of the exponents are bounded by $2\pi/W$, and the real parts in magnitude by $qH\le2/W$. This uses reciprocity and the definition of $H$. The exponents thus have modulus at most $\delta$. The functions are real by conjugation.

Choose a residue $a$ for which some term with positive real part of the exponent remains after collecting equal exponents. Otherwise the sum over $|\alpha|<1$ in $U_j$ would vanish at every nonnegative integer $j$, impossible by the Vandermonde determinant and the nonzero coefficients. For this choice $|u''|$ is unbounded as $t\to+\infty$. Indeed, divide $u''$ by the largest exponential growth factor. The leading trigonometric sum has strictly positive limiting mean square by distinctness of its frequencies, and the other terms tend to zero.

At integer $j$ in $J=[-2/\delta,-1/\delta]$ we have $-L\lt a+qj\lt 0$, since $2q/\delta\le(2/5)W^{b+1}\lt L$. By (3) the sampled values there are bounded by $K_Q$. Each point of $J$ lies at distance at most one from an integer in $J$. The first bound of (5) then gives $\sup_J|u|\le K_Q+10^4r^2\delta\sup_J|u|$, hence $\sup_J|u|\le2K_Q$. Thus

~~~math
                   \sup_J|u''|\le 2\cdot10^8 r^4\delta^2 K_Q .
~~~

If the right side is at least $\delta/2$, then $R\le 20/\delta\le8\cdot10^9 r^4 K_Q$, which proves (1). Otherwise take the first point $t_\star$ after $J$ with $|u''(t_\star)|=\delta$. On $[t_\star-1/\delta,t_\star]$ we have $|u''|\le\delta$, so (5) applied to $u''$ gives $|u'''|\le10^4r^2\delta^2$. Consequently

~~~math
       \delta/2\le |u''(t)|\le\delta\quad
       \text{on }I=[t_\star-\ell,t_\star],\qquad
                         \ell=\frac{1}{2\cdot10^4 r^2\delta}.        \tag{6}
~~~

## The Fourier bound

For every real $\theta$, (6) gives

~~~math
            \left|\sum_{j\in I\cap\mathbb Z}
                         e(u(j)-j\theta)\right|\le 10/\sqrt\delta .  \tag{7}
~~~

Here are details of the [second derivative argument](fourier-approximation-on-one-logarithmic-interval-of-growing-powers.md#a-derivative-estimate-at-a-variable-scale). After changing sign if necessary let $f(t)=\pm(u(t)-t\theta)$ have positive second derivative. The increments $D_j=f(j+1)-f(j)$ for consecutive integers in $I$ increase with spacings between $\delta/2$ and $\delta$, by two integrations. Their range has length at most $\ell\delta<1/2$. Those within $\sqrt\delta$ of an integer meet at most one such band and number at most $1+4/\sqrt\delta$. On each of the at most two remaining runs, $1/(e(D_j)-1)$ has supremum at most $1/(4\sqrt\delta)$ and total variation at most $1/(2\sqrt\delta)$ by the cotangent formula. Sum

~~~math
               e(f(j))=\frac{e(f(j+1))-e(f(j))}{e(D_j)-1}
~~~

by parts on the runs. Each costs at most $1/\sqrt\delta$. Adding the removed terms and the last integer point gives (7).

There are at least $\ell/2$ integers in $I$. Pair (7) with (4) by summing $e(u(j))\overline{e(U_{a+qj})}=1$. It follows that

~~~math
           \frac1{4\cdot10^4 r^2\delta}
              \le \#(I\cap\mathbb Z)
              \le \frac{10}{\sqrt\delta}\exp(2\pi K_Q).
~~~

Squaring and using $R\le20/\delta$ proves (1).

## Salem numbers and two consecutive zero coefficients

For a Salem number the assumption $L\ge3$ already gives

~~~math
          \boxed{\displaystyle
           \ln(1/H)\le 4\pi K_Q+\ln(1+K_Q)+O(1).}                   \tag{8}
~~~

Indeed the two off-circle terms extend to $u(t)=A\exp(Ht)+B\exp(-Ht)$, with $A\ne0$. By (3), $|u(-2)|,|u(-1)|\le K_Q$. The identity

~~~math
           u'(-1)=H\,\frac{u(-1)\cosh H-u(-2)}{\sinh H}
~~~

gives $|u'(-1)|\le 3 K_Q$. Since $u''=H^2 u$, on $[-1,-1+1/H]$ we have $|u''|\le 6H K_Q$ by the hyperbolic addition formula. Put $\eta=16H(1+K_Q)$. If $\eta$ is bounded below by an absolute positive constant, (8) follows directly. Otherwise use the first subsequent crossing of $|u''|=\eta$. On the preceding interval of length $1/\eta$ we have $|u''|\le\eta$, since $1/\eta\le1/H$. The argument from (6) through (7) applies with $\delta=\eta$, $r=2$, and the original progression $a=0,q=1$, provided $2^4\eta<10^{-12}$. It gives $1/\eta\ll\exp(4\pi K_Q)$, proving (8).

These bounds constrain the possible unit-circle weights of a small-measure polynomial. They allow those weights to grow, and (1) also loses strength when many nonreal pairs occur off the circle. A uniform positive lower bound for the log measure remains open.
