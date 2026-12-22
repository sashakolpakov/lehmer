# One central coefficient for the real parts of the roots

At an odd prime $p$ put $`n=\lceil\log_2 p\rceil`$ and take $x$ of order at least $n$. Count ordered pairs of disjoint $j$-sets of positions in $[0,n)$ such that the two sums of powers of $x$ agree modulo $p$. Denote their number by $`N_j`$, including $`N_0=1`$.

## A single integer

Form the polynomial and integer

~~~math
 \begin{aligned}
     D(X)&=\sum_{0\le 2j\le n} 2^{n-2j} N_j
                    (1+X)^{n-2j}(1-X)^{n+2j},
     \\ E&=(-1)^n[X^{2n}]D(X)^2.
 \end{aligned}
~~~

The integer $E$ is positive. Indeed $X^{2n}D(1/X)=(-1)^n D(X)$, so $E$ is the sum of the squares of all coefficients of $D$. The polynomial is nonzero by the $j=0$ term after dividing by $(1-X)^n$ and setting $X=1$.

**Theorem.** Let $b$ be the largest number of positions on which all binary subset sums are distinct. Then

~~~math
                  \boxed{\displaystyle E\le 64^n 2^{-b}.}           \tag{1}
~~~

The following assertions are equivalent.

1. There exists $c>0$ such that the first $n$ powers have at least $e^{cn}$ binary subset sums on every sufficiently large eligible input.
2. There exists $\epsilon>0$ such that $E\le(64-\epsilon)^n$ on every sufficiently large eligible input.
3. For $`Q(z)=\sum_j N_j z^{n-2j}`$ with roots $`\xi_1,\ldots,\xi_n`$ counted with multiplicity, there exists $\eta>0$ such that
   ~~~math
             \frac1n\sum_i|\Re\xi_i|\le2-\eta
   ~~~
   on every sufficiently large eligible input.

One may test the second or third assertion only at orders above $p^{1/3}$. In particular under failure of growth the upper exponential rate $64$ in (1) is sharp, even though $b$ tends to infinity. An absolute saving in the base remains open.

## A pointwise bound on the imaginary axis

Let $k$ be uniform modulo $p$ and let $y$ be an independent uniform angle. Write $`\theta_i=y+2\pi k x^i/p`$. As in the [product representation](the-cauchy-law-for-roots-of-balanced-subset-collisions.md#the-complex-upper-bound-and-its-real-deficit),

~~~math
              Q(z)=\mathbb E\prod_{i=0}^{n-1}(z+2\cos\theta_i).
~~~

For real $u$ set

~~~math
    F(u)=\frac{|Q(iu)|}{(u^2+4)^{n/2}},\qquad
    h(u)=-\frac1n\ln F(u)\ge0 .
~~~

Choose a set $I$ of $b$ positions with distinct subset sums. Bound each factor outside $I$ by $\sqrt{u^2+4}$ and use Cauchy–Schwarz for the others. This gives

~~~math
 \begin{aligned}
       F(u)^2
       &\le\mathbb E\prod_{i\in I}\frac{u^2+2+2\cos(2\theta_i)}{u^2+4}
          =\left(\frac{u^2+2}{u^2+4}\right)^b.
 \end{aligned} \tag{2}
~~~

In the Fourier expansion a nonconstant term surviving the $k$ average would give a nonzero signed binary relation on $I$ after cancelling the common factor two modulo the odd prime.

At $X=(iu-2)/(iu+2)$ on the unit circle the definition gives

~~~math
      D(X)=(1-X)^{2n}Q\left(2\frac{1+X}{1-X}\right),
         \qquad
      \frac{|D(X)|^2}{64^n}
             =\left(\frac4{u^2+4}\right)^n F(u)^2 .                 \tag{3}
~~~

For $v=4/(u^2+4)$ the upper bound on the right is $v^n(1-v/2)^b\le2^{-b}$ because $0\le v\le1$, $b\le n$ and $v(1-v/2)\le1/2$. The missing point $X=1$ gives zero. Parseval proves (1).

## An exact integral of the deficit

Writing $`A_{\rm re}=n^{-1}\sum_i|\Re\xi_i|`$, we have

~~~math
   \boxed{\displaystyle
     2-A_{\rm re}=\frac1\pi\int_{\mathbb R}h(u)\,du
                        \ \ge\ (2-\sqrt2)\frac bn.}                 \tag{4}
~~~

Indeed for any fixed complex $\xi$,

~~~math
      \lim_{T\to\infty}\int_{-T}^T
          \left(\tfrac12\ln(u^2+4)-\ln|iu-\xi|\right)\,du
               =\pi(2-|\Re\xi|).
~~~

Translating the second integral by $\Im\xi$ costs $o(1)$ since the two endpoint contributions cancel up to $`O_\xi(1/T)`$. For $a\ge0$ the integral of $\tfrac12\ln((u^2+4)/(u^2+a^2))$ on the line equals $\pi(2-a)$, by integrating $t/(u^2+t^2)$ first in $u$ and then from $a$ to $2$. This also covers $a=0$ by a limit. Summing over the roots proves the identity. Integrating (2) gives the inequality.

## Why the rate is attained under failure

Under uniform growth $b/n$ stays bounded below by the [all-prime dissociation estimate (2)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle). Its local cutoff stays bounded below because [units of vanishing log measure give reductions of vanishing growth rate](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs). Thus (1) and (4) give both savings.

Suppose instead growth fails. Take the long prime reductions of log measure $H\to0$ and order above $p^{1/3}$ from [the two-circle limit (2)](two-tangent-circles-at-the-end-of-the-cauchy-tail.md#the-limiting-measure). For $w\ne0$ put $`f(w)=|\Re w|/|w|^2`$. On either limiting circle this is exactly $1/2$ off the common point zero, since $`|w|^2=2|\Re w|`$. We have

~~~math
       A_{\rm re}=\int f(w)\,d\nu(w),\qquad
             \nu=\frac Hn\sum_i|\xi_i|^2\,\delta_{H\xi_i},
~~~

with $f(0)=0$. Apply the limit first with a continuous cutoff excluding a disk about zero, then let that disk shrink. Positivity and total limiting mass four give $`\liminf A_{\rm re}\ge2`$. Equation (4) gives the reverse bound, so

~~~math
           A_{\rm re}\to 2,\qquad
           \int_{\mathbb R}h(u)\,du\longrightarrow0 .              \tag{5}
~~~

This proves necessity of failure of the third assertion along those inputs. In particular, for any fixed $a>0$ there is a point $`|u|\le a`$ with $h(u)=o(1)$ along the sequence. At the corresponding $X$ use (3) and $`|D(X)|^2\le (2n+1)E`$ to get

~~~math
                 \liminf E^{1/n}\ge 64\,\frac4{4+a^2}.
~~~

Sending $a$ to zero gives $E^{1/n}\to64$ by (1). This proves the equivalence. The choice of $u$ and the use of the limiting circles occur only in the proof. The proposed inequality itself uses a single central coefficient determined entirely by the finite subset counts.
