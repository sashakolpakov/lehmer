# An exponential bound for the whole weighted prime-cycle spectrum

The [weighted Laplacian](a-periodic-character-minimum-and-a-weighted-prime-cycle-laplacian.md#the-two-finite-tests) built from a unit of small positive log measure has exponentially large nonconstant eigenvalues. This applies at **every prime** above a cutoff smaller than the degree. The proof passes from an integral on the circle to a finite sum by a one-sided Fourier approximation. It controls simultaneously all integer errors of bounded Euclidean norm, wherever their sites fall.

## Bounds at every prime

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit, $d=\deg P$, $H=\ln M(P)$, $U=H^{-1/3}$. Assume $H$ sufficiently small. At a prime $q$ put $\zeta=\exp(2\pi i/q)$ and

~~~math
    (\mathcal L f)(s)=\frac2q\sum_{j=1}^{q-1}
                \frac{f(s)-f(s+j)}{|P(\zeta^j)|^2}
            \qquad(s\in\mathbb Z/q\mathbb Z).
~~~

With absolute positive constants $C,c$, for **every** $1\le a<q$ we have

~~~math
 \boxed{\begin{aligned}
   \lambda_a
    &=\frac1q\sum_{j=1}^{q-1}\frac{|1-\zeta^{aj}|^2}{|P(\zeta^j)|^2},
   \\ q\ge C(1+d/U)&\quad\Longrightarrow\quad \ln\lambda_a\ge c U,
   \\ q\ge C(\sqrt U+d/(\sqrt U\ln U))
         &\quad\Longrightarrow\quad \ln\lambda_a\ge c U\ln U .
 \end{aligned}}                                                       \tag{1}
~~~

The eigenvectors are the characters $s\mapsto\zeta^{as}$, by symmetry of the weights. The logarithmic gain in the last line holds in particular for every prime $q\ge d$ when $H$ is sufficiently small, by the [degree estimate](../2026-12-18/the-abel-sum-of-spacings-at-dyadic-ranks.md#what-a-small-log-measure-forces). No nondivisibility condition on a resultant and no deletion of exceptional primes are needed.

## One probability measure for all the errors

Choose

~~~math
       A\le T\le U^4,\qquad q\ge C T\left(1+\frac{d}{U\ln T}\right).
~~~

Here $A$ is a sufficiently large absolute constant. There is a probability $\pi$ on $1,\ldots,q-1$ with $\pi_j\le4T/q$ such that

~~~math
                -\sum_j\pi_j\ln|P(\zeta^j)|\ge cU\ln T.               \tag{2}
~~~

Indeed take numerator one and degree bound $d$ in the [common test (1)](../2026-12-18/negative-moments-with-an-arbitrary-integral-numerator.md#a-common-test-for-the-ratios). Put $V(x)=-\ln|P(e^{2\pi ix})|$. The test is a nonnegative trigonometric polynomial $w$ of integral one, with

~~~math
             w\le2T,\quad \deg w\ll 1+Td/(U\ln T),\quad
                          \int wV\gg U\ln T .
~~~

Let $K=\lfloor q/2\rfloor$. Apply the [finite Fourier minorant (3)](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#a-finite-fourier-minorant-with-nonnegative-coefficients) to each root. More explicitly, on $|z|=1$ write $|z-\alpha|=\max(1,|\alpha|)|1-\gamma z|$, where $\gamma=\bar\alpha$ for an inside root and $1/\alpha$ for an outside root. The minorant of $-\ln|1-\gamma z|$ has constant coefficient $-(\ln2)/K$ and degree less than $K$, whereas the function has mean zero. Thus there is a trigonometric polynomial $V_0\le V$ of degree less than $K$ with

~~~math
                  \int (V-V_0)=d(\ln2)/K .
~~~

The grid integrates $w V_0$ exactly since its degree is less than $q$. Therefore

~~~math
       \frac1q\sum_{j=0}^{q-1}w(j/q)V(j/q)
                \ge\int wV-2Td(\ln2)/K\gg U\ln T
~~~

for $C$ sufficiently large. At $j=0$ the term is nonpositive since $P(1)$ is a nonzero integer. The mass of the remaining weights $w(j/q)/q$ belongs to $[1/2,1]$ by exact integration of $w$ and the cap. Normalize them to obtain (2).

## All nonconstant integer vectors

For $R(X)=\sum_{i=0}^{q-1}r_i X^i$ with integer coefficients, put

~~~math
          \overline r=q^{-1}\sum_i r_i,\qquad
               B_R=\sum_{i=0}^{q-1}(r_i-\overline r)^2.
~~~

If the vector is nonconstant, none of the $R(\zeta^j)$ with $1\le j<q$ vanish. Their product is the nonzero integer resultant with $\Phi_q$. With $\ln^\pm x=\max(0,\pm\ln x)$, Parseval and concavity give

~~~math
 \begin{aligned}
   \sum_{j=1}^{q-1}\ln^-|R(\zeta^j)|
   &\le\sum_{j=1}^{q-1}\ln^+|R(\zeta^j)|
   \\ &\le\frac12\sum_{j=1}^{q-1}\ln(1+|R(\zeta^j)|^2)
       \le\frac q2\ln(1+B_R).
 \end{aligned}
~~~

Use the cap on $\pi$ and (2). Jensen for the exponential gives, for every $s>0$,

~~~math
 \boxed{\displaystyle
      \frac1q\sum_{j=1}^{q-1}
          \left|\frac{R(\zeta^j)}{P(\zeta^j)}\right|^s
       \ge \frac1{4T}
            \exp\big(s(cU\ln T-2T\ln(1+B_R))\big).}                    \tag{3}
~~~

In particular take $R=1-X^a$, for which $B_R=2$, with $s=2$ and $T=A$ or $\sqrt U$ to obtain (1). Even at the vanishing exponent $s=L/U$ with $L$ a sufficiently large absolute constant, taking $T=\sqrt U$ makes the left side grow as a positive power of $U$ whenever $\ln(1+B_R)\le c_0\sqrt U\ln U$ with $c_0$ sufficiently small.

For a nonconstant real periodic word $y$ with integer error $r=P(S)y$, where $`(Sy)_i=y_{i+1}`$, the error is nonconstant by invertibility. With $s=2$ the left side is $\sum_i(y_i-\overline y)^2$ by Parseval, since using the opposite Fourier sign on real coefficients preserves moduli. Thus at every prime $q\ge C(1+d/U)$,

~~~math
            \max\{\|y-\overline y\|_2,\|r-\overline r\|_2\}
                                  \ge\exp(c_1 U).                     \tag{4}
~~~

The norm is unnormalized, and subtraction of a scalar means subtraction in every coordinate. In particular taking an integer lift with very large errors can change the conclusion for the word alone. The [unused interval estimate](sampling-all-integral-numerators-on-a-cycle-with-a-short-unused-interval.md#integer-errors-on-a-shorter-interval) removes the need to bound the error size when its support has a long enough gap.

## A bound at one finite multiplier

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x$ of order at least $n$ modulo $p$. Write

~~~math
  a=\frac1n\ln\#\left\{\sum_{i=0}^{n-1}\epsilon_i x^i:
                                      \epsilon_i\in\{0,1\}\right\}.
~~~

Suppose $a$ is sufficiently small. One can choose **one** $P$ with $P(x)=0\bmod p$ and degree $d<n$ such that for every prime $q\ge d$, with $L_q$ its smallest nonconstant Laplacian eigenvalue,

~~~math
   \ln L_q\ge c\, a^{-1/3}\ln(1/a),\qquad
   a\gg\left(\frac{\ln(2+B)}{1+B}\right)^3,\quad B=\ln(2+L_q).        \tag{5}
~~~

Indeed use $\sigma=768a$ in the [lifting theorem (4)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#an-additive-gain-at-every-eligible-prime). The first branch would force log support at least $2na$ on the central layer. The other branch supplies a nontorsion unit reducing to $x$ with $H\le a$ and $d\le2\sigma n$. Apply (1). To invert the estimate, $z\ln z\le C B$ with $z=a^{-1/3}$ implies $z\ll (1+B)/\ln(2+B)$ by considering $z\le\sqrt B$ and $z>\sqrt B$.

In particular the same prime $p$ may serve as $q$. A constant upper bound for even one of these eigenvalues would imply a positive absolute binary rate for that multiplier. We have no such upper bound for the general lift.
