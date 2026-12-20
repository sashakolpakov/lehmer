# Individual return probabilities before the transition

Here we pass from a generating function to a single coefficient. The comparison keeps the Gaussian constant even when the length grows. It also measures the fraction of a conditioned return left after deleting all cancelling pairs.

## The estimate

Use an odd prime $p$, $n=\lceil\log_2p\rceil$, and a multiplier $x$ of order at least $n$. Assume **some** nonempty subset of the first $n$ positions has log binary support per position at most $(\ln 2)/68$. This includes all sufficiently late terms of any sequence violating uniform exponential growth. Write $\gamma$ for the [local scale](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle), capped at $1/100$.

Use **any** set $I$ of $m$ of the first $n$ positions. At each step independently choose a uniform position $i\in I$ and a fair sign and add $\pm x^i$ in the prime field. Let $a_j$ be the return probability at step $j$, with $a_0=1$. Given a return at step $2l$, let $S$ be the number of steps left after removing as many pairs of opposite signs at the same position as possible. Define

~~~math
      G_l=\frac{(2l)!}{4^l l!\,m^l},\qquad
      E_l=\frac{l^{3/2}}{\sqrt m\,\gamma},\qquad
      L=\ln(\mathrm e/\gamma).
~~~

There are absolute $c,C>0$ such that for $1\le l\le c m\gamma^2/L^{2/3}$,

~~~math
 \boxed{\begin{aligned}
    e^{-C l^2/m}\le \frac{a_{2l}}{G_l}&\le e^{C E_l},
       &\quad \ln\mathbb E[2^S\mid\text{return}]&\le C E_l ,

     \\ \frac{a_{2l}}{a_{2l-2}}&=\frac{2l-1}{2m}
                             \left(1+O\left(\sqrt{\frac{l}{m\gamma^2}}\right)\right).
 \end{aligned}}                                                       \tag{1}
~~~

In particular if $l=o((m\gamma^2)^{1/3})$ in this range, then $a_{2l}\sim G_l$ and with conditional probability tending to one the word consists of $l$ isolated opposite pairs on distinct sites. At larger lengths with $l=o(m\gamma^2)$ still in range, the adjacent ratio remains asymptotic to the Gaussian ratio even when the estimate for $a_{2l}/G_l$ has a growing error in its logarithm.

Let $b_{2l}$ denote the probability of return using a uniform subset of $2l$ **distinct** positions with independent signs. Reducing $c$ if necessary, we also have

~~~math
                 \boxed{\displaystyle b_{2l}\le 2^{-l}a_{2l}.}          \tag{2}
~~~

For $I=[0,n)$ this gives the [relative comparison for uniform growth](when-all-the-positions-of-a-return-are-distinct.md#one-length-in-the-prime-cycle) up to an explicit length depending on $\gamma$. The criterion needs one fixed positive fraction of $n$ independent of $\gamma$. The loss in the length remains.

## Recovering a coefficient without a square-root loss

Write $d_i$ for the number of positive steps minus the number of negative steps at site $i$, so $S=|d|_1$. Let $\Lambda$ denote the integer vectors with $\sum d_i x^i=0$ in the prime field. For $j\ge0$ set

~~~math
          B_j(t)=\sum_{q\ge0}\frac{(t/2)^{2q+j}}{q!(q+j)!}.
~~~

These are the Fourier coefficients of $e^{t\cos y}$. For a uniform frequency $\xi$ let $X=\sum_{i\in I}\cos(2\pi\xi x^i/p)$, $F(t)=\mathbb E e^{tX}$. Orthogonality gives

~~~math
            F(t)=\sum_{d\in\Lambda}\prod_i B_{|d_i|}(t).
~~~

Each term contributes $`(2l)!\,m^{-2l}`$ times its coefficient of $t^{2l}$ to $a_{2l}$ by the signed multinomial expansion. For any $y\ge1$ we get the finite inequality

~~~math
 \frac{a_{2l}}{G_l}\,\mathbb E[y^S\mid\text{return}]
    \le \sum_{d\in\Lambda}
          \frac{(y\sqrt{l/m})^{|d|_1}}{\prod_i|d_i|!}
    \le \frac{F(t)}{B_0(t)^m}
       \qquad\left(\frac{t}{2B_0(t)}\ge y\sqrt{l/m},\ t>0\right).      \tag{3}
~~~

For the first step use the coefficientwise inequality

~~~math
                  B_j(t)\ \preceq\ \frac{(t/2)^j}{j!}\,e^{t^2/4}.
~~~

This follows from $(q+j)!\ge q!j!$. For a vector with $|d|_1=2s\le 2l$, the resulting bound for the relative contribution before weighting is

~~~math
          \frac{l!}{(l-s)!\,m^s}\frac1{\prod_i |d_i|!}
             \le \frac{(l/m)^s}{\prod_i |d_i|!}.
~~~

Odd and longer vectors contribute zero. For the second step use the leading term of $B_j(t)$ for each $j\ge1$ and $B_0(t)\ge1$. For $j=0$ the normalized factor is exactly one. This cancels the individual diagonal contributions before any estimate of the exponential moment is used.

Take $y=2$ and $t=8\sqrt{l/m}$, so $B_0(t)\le e^{t^2/4}\le2$ in our range. The [quadratic term in the exponential moment](gaussian-deviations-on-arbitrary-masks-of-powers.md#the-coefficient-of-the-quadratic-term) and $\ln B_0(t)=t^2/4+O(t^4)$ bound the log of the right side of (3) by $O(mt^3/\gamma)=O(E_l)$. For the lower bound count only words having $l$ isolated opposite pairs at different sites. Their probability is exactly

~~~math
             G_l\prod_{j=0}^{l-1}(1-j/m)\ge G_l e^{-C l^2/m}.
~~~

Since $l^2/m\le E_l$, this proves the first line of (1) and the isolated-pair assertion.

## Passing to the adjacent ratio

Condition throughout on the return of length $2l$. By Jensen's inequality $\mathbb E S\ll E_l$. Let $C_0$ count all unordered pairs of opposite signs at the same site, and $T_0$ those with no other visit to that site. We have

~~~math
       l-S/2\le C_0,\qquad
       (1-(2l-2)/m)\mathbb E C_0\le\mathbb E T_0\le l .
~~~

Indeed we can mark a pair of slots, choose an opposite pair there and choose an independent return in the other slots. Its uniform site misses the other visits with probability at least $1-(2l-2)/m$. The same count gives

~~~math
             \mathbb E C_0=\binom{2l}{2}\frac{a_{2l-2}}{2m a_{2l}}.
~~~

Thus $\mathbb E C_0/l=1+O(E_l/l)$, which proves the second line of (1) since $E_l/l$ can be kept absolutely small.

Finally distinct positions force $S=2l$. Their unconditional probability is $\rho=\prod_{j=0}^{2l-1}(1-j/m)\ge e^{-C l^2/m}$. Their conditional probability is $\rho b_{2l}/a_{2l}$. Applying the first line of (1) gives

~~~math
       \frac{b_{2l}}{a_{2l}}\le 2^{-2l}\exp(C E_l+C l^2/m).
~~~

Decreasing $c$ proves (2).
