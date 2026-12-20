# The first size at which disjoint equal sums beat four to the minus size

## A test using two consecutive integers

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ modulo $p$. For $1\le h\le n/2$ let $N_h$ count ordered disjoint pairs of $h$-element subsets of $[0,n)$ with

~~~math
                      \sum_{i\in A}x^i=\sum_{i\in B}x^i\bmod p .
~~~

Write

~~~math
       M_h=\binom n{2h}\binom{2h}h,\qquad D_h=N_h/M_h,\qquad
       l=\min\{h:4^h N_h\ge M_h\},
~~~

with $l=\infty$ if no such $h$ exists.

Uniform exponential growth of the ordinary subset sums is equivalent to the following assertion. For some $\delta\in(0,1/4)$ and all sufficiently large eligible inputs,

~~~math
       \boxed{\displaystyle
           l\le\delta n\quad\Longrightarrow\quad
            2(l+1)^2 N_{l+1}\le(n-2l)(n-2l-1)N_l .}                  \tag{1}
~~~

In other words the fraction of matching pairs should drop by a factor of at least two at the next size if the first crossing is early. Any fixed factor strictly greater than one would do in place of two.

Here is what can be proved unconditionally. There is an absolute $c>0$ such that, for all sufficiently large eligible inputs,

~~~math
            l\ge c n\left(\frac{\ln\ln n}{\ln n}\right)^3 .           \tag{2}
~~~

More precisely, at **any** $h=o(n)$ with $4^h N_h\ge M_h$ there is a nontorsion algebraic unit reducing to $x$ with log measure $H$ and degree $d$ satisfying

~~~math
     H\le(\ln4+o(1))\,h/n,\qquad
      d\ll h\left(\frac{h}{n}\ln\frac nh\right)^{1/3}.                \tag{3}
~~~

If uniform growth fails, there must be a sequence where $S$, the log number of ordinary subset sums, tends to infinity with $S=o(n)$ and

~~~math
          \boxed{\displaystyle
          l\sim\frac{S}{\ln4},\qquad
          \frac{D_{l+j}}{D_l}\to1\quad(j\text{ any fixed integer}).}   \tag{4}
~~~

Thus even the first qualifying count has $1\le 4^l D_l\le4+o(1)$ by taking $j=-1$. The open part of (1) concerns crossing sizes above the range excluded by (2).

## What an early crossing implies at its own prime

Let $k=2h$, $t=k/n$ and $b_k=2^{-k}\binom k{k/2}$. Suppose $h=o(n)$ and $D_h\ge4^{-h}=2^{-k}$. Necessarily $h\to\infty$ since $D_h\le1/(n-2h+1)$ by revealing all but the last position and using distinctness of the powers. Write

~~~math
          P_n(v)=\ln\mathbb E_a
                       \exp\left(v\sum_{i\lt n}\cos(2\pi a x^i/p)\right)
~~~

with uniform $a$ modulo $p$. For every $0<v<1$, expanding the product of $1+v\cos$ and keeping balanced returns of weight $k$ gives

~~~math
                    \binom nk v^k b_k D_h\le e^{P_n(v)}.             \tag{5}
~~~

There are only nonnegative terms after averaging. At $v=t$, $\ln\binom nk+k\ln t=k+o(k)$ and $\ln b_k=o(k)$. Consequently

~~~math
                          P_n(t)\ge (1-\ln2)k-o(k).                   \tag{6}
~~~

If $r$ is the largest size of a set of positions with distinct subset sums, the [translated dissociated set bound](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-upper-estimate-under-uniform-growth) gives $P_n(t)\ll n^2t^2/r$. Hence $r\ll k$. In particular no such sequence exists under uniform exponential growth, which would give $r\gg n$ by shattering. This proves necessity of (1), since otherwise there are violations with $l/n\to0$.

Apply the [selection argument](the-sharp-lower-side-for-all-masked-differences-at-full-prime-width.md#selecting-one-unit) starting at $r/n\ll t$. It gives $S\ll nt\ln(1/t)$, one nontorsion unit $\alpha$ reducing to $x$, the degree bound of (3), $H\ll t\ln(1/t)=o(1)$ and a parameter $T\gg1/t$. The [pressure comparison (6)](the-sharp-lower-side-for-all-masked-differences-at-full-prime-width.md#the-pressure-comparison-at-the-selected-unit) applies with word length $n$ since the same minimizer theorem there applies at every length through $3n$. Thus

~~~math
              P_n(t)\le P_n^\alpha(t)+O(n e^{-T})
                       \le n(t-H)_+ +o(k).                           \tag{7}
~~~

For the last step the [limiting pressure theorem (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) gives $P_n^\alpha(H)=o(nH)$. For $t\le H$ use convexity between $0$ and $H$ to get $o(nt)$ even when $H/t$ grows. For $t>H$ use the derivative bound $n$.

Combining (6) and (7) first gives $H<t$, then $nH\le k\ln2+o(k)$. This completes (3). As $d\le n$ eventually, the [angular energy bound (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives $H^{-1/3}\ln(1/H)\ll\ln n$, proving (2) by contradiction.

## Locating the first crossing

For any input with $S=o(n)$ and $S\to\infty$ one has

~~~math
                       l\le (S+O(\ln S))/\ln4 .                       \tag{8}
~~~

Indeed take $h=\lceil(S+3\ln S)/\ln4\rceil$. By the [fixed distance lower bound (1)](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md),

~~~math
        b_{2h}D_h\ge e^{-S}/(2h+1)-(Ch/n)^h\ge 4^{-h}
~~~

eventually, since $n/h\to\infty$.

Suppose now that uniform growth fails. Take the inputs of the [Tauberian ratio theorem](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#the-statement-in-the-prime-cycle). Their particular units have $nH\sim S$ and $P_n(H)=o(nH)$ at the prime itself. Use (6) at $k=2l$ by (8). The convexity and derivative argument from (7) applies directly with this $H$, without changing units. It gives $S\sim nH\le l\ln4+o(l)$, which proves the asymptotic for $l$ in (4). Now

~~~math
                           \frac{2(l+j)}S\to\frac1{\ln2}>1 .
~~~

The consecutive ratios from the Tauberian theorem tend to one throughout each fixed neighborhood of $l$. This proves (4). In particular (1) fails since it says $D_{l+1}/D_l\le1/2$. This proves sufficiency.

The choice of four places the crossing strictly inside the range with limiting ratio one. Even though the test uses a single first crossing at each prime and multiplier, bounding that crossing by a fixed fraction from below would still require an estimate uniform in the bit length.

## An unconditional constraint on the next size

There is a lower bound on the very ratio in (1) for **every** early crossing. In fact let $h=o(n)$ satisfy $4^hD_h\ge1$ and take the unit in (3). On any subsequence on which $nH/(2h)\to a$, we have $0\le a\le\ln2$. Let $v_a$ be the unique solution in $[1/2,1]$ of $\ln(2v_a)=a v_a$. Then

~~~math
       \boxed{\displaystyle
         \frac14\le v_a^2\le\liminf\frac{D_{h+1}}{D_h}
                    \le\limsup\frac{D_{h+1}}{D_h}\le1 .}              \tag{9}
~~~

In particular if the inverse bound in (3) is asymptotically tight, the next-size ratio must tend to one. Conversely $2D_{h+1}\le D_h$ forces $nH\le(\ln4/\sqrt2+o(1))h$ by evaluating $\ln(2v)/v$ at $v=1/\sqrt2$. Thus (1) would give a strict improvement of the leading constant for early first crossings.

To prove (9), use the random sign mean $U$ and normalized polynomial coefficients $K_j$ of the [Krawtchouk calculation (4)–(6)](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#removing-the-averaging-at-two-consecutive-sizes), with the full $n$ sites. The exact identities and the elementary recurrence estimates there hold for every input. Here $k=2h$ and

~~~math
     \mathbb E K_k=q_k=b_kD_h\ge\exp(-k\ln2-o(k)).
~~~

The first inequality of (7) holds also at $H$ with the same error since the comparison is uniform for parameters up to $1/2$. Hence $P_n(H)=o(k)$ by $nH=O(k)$ and the limiting pressure theorem. As in the random sign calculation this yields

~~~math
               \mathbb E e^{nH U}\le 2(\cosh H)^n e^{P_n(H)}
                                      \le\exp(o(k)).
~~~

For $\gamma=1/10$ the contribution of $U\le\gamma$ to the absolute expectations of $K_k,K_{k+2}$ is $o(q_k)$. On $U\ge\gamma$, $K_k$ is positive, $K_k=U^k\exp(o(k))$ and $K_{k+2}/K_k=U^2+o(1)$ uniformly. For any fixed $b\in[\gamma,v_a)$,

~~~math
       \mathbb E\big[K_k{\bf1}_{\gamma\le U\le b}\big]
          \le\exp(k(\ln b-a b)+o(k))=o(q_k).
~~~

Indeed $\ln v-a v$ is strictly increasing up to one and equals $-\ln2$ at $v_a$. All significant mass therefore lies above $b$. The ratio of the expectations is between $b^2-o(1)$ and $1+o(1)$. Let $b$ increase to $v_a$ and use $b_{k+2}/b_k\to1$ to obtain (9).
