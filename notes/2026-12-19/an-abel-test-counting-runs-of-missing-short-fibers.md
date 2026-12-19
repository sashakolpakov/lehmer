# An Abel test counting runs of missing short fibers

Here is one power series with **integer coefficients** between $1$ and $j^2$. The coefficient doubles after a failed test and resets to one after a success, with a cap to keep the radius of convergence equal to one. A successful test uses only the counts at **one** selected multiplier. A proportion tending to zero of successes can suffice.

## The coefficient

Fix a positive integer $K$. For $j\ge 16$ put $n=2^j$ and

~~~math
        U=\left\lfloor\frac{n}{j^3}\right\rfloor,\qquad
        v=\max\left(1,\left\lfloor
                  \frac{n\lfloor\log_2 j\rfloor}{j^5}
                    \right\rfloor\right).
~~~

Use primes of bit length $4n^2$ and multipliers of order at least $4n^2$. Count the ordinary binary words on the first $w$ powers at each sum,

~~~math
        k_w(y)=\#\{e\in\{0,1\}^w:\ \textstyle\sum_i e_i x^i=y\bmod p\}.
~~~

Choose a pair maximizing $\prod_{k_{2n}(y)>0} k_{2n}(y)^{k_{2n}(y)}$. This minimizes Shannon entropy. Ties can be resolved by taking the least prime and then the least positive representative of the multiplier. At this pair compute

~~~math
       e_w=w-\left\lfloor\log_2\max_y k_w(y)\right\rfloor .
~~~

Declare a success if **either** of the following integer comparisons holds.

~~~math
 \boxed{\displaystyle
               (2n)e_U^2\le K U^2 e_{2n}
                      \qquad\text{or}\qquad
               \max_y k_v(y)\ge 2 .}                                  \tag{1}
~~~

The first compares the cost per bit of the largest short fiber to the square root of the full cost per bit. The second asks for a single collision on a much shorter prefix. For the first we have used the full count as reference, so even the second optimization in the [short fiber theorem](a-single-short-fiber-at-a-changing-minimizer.md) disappears.

Starting with $b_{15}=1$, set

~~~math
       b_j=\begin{cases}
             1 &\text{on success},
             \\ \min(j^2,2b_{j-1})&\text{on failure}.
           \end{cases}
       \qquad
       F_K(z)=\sum_{j\ge16} b_j z^j .
~~~

## The gap in possible Abel growth

**Theorem.** The following are equivalent.

1. For some $\delta>0$, every sufficiently large prime of bit length $m$ and every multiplier of order at least $m$ give at least $e^{\delta m}$ distinct ordinary binary sums on the first $m$ powers.
2. For some $K$ the coefficients are eventually one.
3. For some $K$ we have, through real $z\uparrow1$,

~~~math
 \boxed{\displaystyle
        (1-z)F_K(z)
            =o\!\left(\ln^2\frac1{1-z}\right).}                         \tag{2}
~~~

If uniform growth fails then for **every** fixed $K$ either the limsup of the ratio in (2) is infinite or the ratio is bounded above and bounded away from zero near one. In the latter case the minimizing Shannon entropy per bit at length $2^j$ is of order $(\ln j/j)^3$ at every sufficiently large $j$.

In particular bounded Abel means for just one $K$ suffice, and even a bound growing like $\ln(1/(1-z))$ suffices. The upper bound (2) remains open. Merely having radius one proves nothing here, since the cap enforces that radius in both cases.

## What one success controls

Write $a_j$ for the minimum Shannon entropy in nats divided by the length at $2^j$, using primes of bit length $2^{2j}$. Thus the selected full word has rate $a_{j+1}$. By the [minimum theorem](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence), $a_j$ is eventually nonincreasing, tends to zero exactly when uniform growth fails and satisfies

~~~math
                        a_j\gg (\ln j/j)^3 .                           \tag{3}
~~~

Let $c_w$ denote the negative logarithm of the largest fiber probability divided by $w$ at this pair, in nats. We have

~~~math
       c_w\le (\ln2)e_w/w\le c_w+(\ln2)/w,\qquad
                        c_{2n}\le a_{j+1}\le96 c_{2n}
~~~

by the [binary atom comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Under uniform growth $e_{2n}/(2n)$ is therefore bounded below by a positive constant. Since $e_U/U\le1$, one fixed $K$ gives eventual success. This proves the first implication. Eventual ones imply (2) by the geometric series.

Suppose uniform growth fails. Write $a=a_{j+1}$ and $\lambda=1+\ln(1/a)$. The minimizing partition lifts to an algebraic unit of degree $d$ with the same labeled partition on all prefixes. The [half sum bound (7)](a-single-short-fiber-at-a-changing-minimizer.md#which-prefixes-have-no-collisions-at-all) gives

~~~math
                 0\le a_j-a_{j+1}\ll dj/n.
~~~

On a success of the first kind, $c_U\ll_K \sqrt a$ by (1) and (3). Hence by the [fourth root bound (11)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates),

~~~math
                  d\ll_K U a^{2/3}/\lambda .
~~~

On a success of the second kind $d<v$ by injectivity through degree $d$. This gives the same bound since $a^{2/3}/\lambda\gg(\ln j)/j^2$ by (3).

The useful quantity to telescope is

~~~math
     \Phi(x)=\int_0^x\frac{1+\ln(1/t)}{t^{2/3}}\,dt
               =3x^{1/3}(4+\ln(1/x)),\qquad 0\lt x\le1 .
~~~

Its derivative is positive and decreasing. Consequently on **every success** at sufficiently large $j$,

~~~math
 \boxed{\displaystyle
       \Phi(a_j)-\Phi(a_{j+1})
             \le \Phi'(a_{j+1})(a_j-a_{j+1})\ll_K j^{-2}.}              \tag{4}
~~~

The primitive matters here. By (3) the size of $\Phi(a_J)$ is at least a constant times $(\ln J)^2/J$. The sum of the upper bounds in (4) from $J$ on is only of order $1/J$. This leaves room for the failed tests.

## Crossing runs of failures

By [concavity at the selected unit, equation (4)](a-tauberian-test-after-revealing-the-low-digits-of-the-first-half.md#why-the-logarithmic-loss-still-permits-an-exact-test),

~~~math
                  a_i-a_{i+1}\le2(a_{i+1}-a_{i+2}).
~~~

For $i$ with next success at $k\ge i$ (including $k=i$) we get

~~~math
       \Phi(a_i)-\Phi(a_{i+1})
            \le 2^{k-i}\Phi'(a_{k+1})(a_k-a_{k+1})
            \ll_K 2^{k-i}/k^2 .                                       \tag{5}
~~~

This uses the monotonicity of $\Phi'$ and the **middle** expression in (4). In particular one does not have to assume the same optimizer works at two different lengths.

Put $B(N)=\sum_{16\le j\le N}b_j$. If the limsup in the theorem is finite, take $z=e^{-1/N}$. Positivity gives

~~~math
             B(N)\le e F_K(e^{-1/N})\ll N(\ln N)^2 .                  \tag{6}
~~~

In particular $b_j<j^2$ eventually, so the cap is inactive and there are infinitely many successes. For large $i$, a run beginning at $i$ must end by $2i$ since otherwise $b_{2i}\ge 2^i$.

For fixed next success $k$, sum (5) over $J\le i<2J$ with that next success. The weights $2^{k-i}$ sum to at most $2 b_{k-1}$, since $b_{k-1}\ge 2^{k-i}$ at the first such $i$, also when $i=k$. Different successes charge different indices and $J\le k\le4J$. We conclude

~~~math
       \Phi(a_J)-\Phi(a_{2J})\ll_K B(4J)/J^2.
~~~

Sum over successive doublings of $J$ and use $a_j\to0$ to get

~~~math
       \frac{(\ln J)^2}{J}\ll\Phi(a_J)
           \ll_K \sum_{s\ge0}\frac{B(4\cdot 2^s J)}{(2^s J)^2}
           \ll \frac{(\ln J)^2}{J}.                                  \tag{7}
~~~

In the last bound the constant also depends on (6). If (2) held, (6) would be a little-oh bound, hence so would the last estimate of (7). This contradicts the lower bound and proves the equivalence.

More precisely (7) forces $a_J\asymp(\ln J/J)^3$. Indeed first $a_J^{1/3}\ll(\ln J)^2/J$, whence $\ln(1/a_J)\gg\ln J$, and substitution gives the upper bound of the claimed order. By (7) choose a fixed integer $s_0$ large enough that $\Phi(a_{2^{s_0}J})\le\Phi(a_J)/2$ eventually. Telescoping only those $s_0$ blocks gives

~~~math
            B(4\cdot 2^{s_0}J)\gg J(\ln J)^2 .
~~~

By monotonicity $B(N)\gg N(\ln N)^2$ for all large $N$. For $N=\lfloor1/(1-z)\rfloor$ we have $F_K(z)\ge z^N B(N)$ and $z^N\to e^{-1}$. This proves the claimed positive lower bound for the ratio whenever its limsup is finite.

## A sparse sufficient test

For example, it suffices to prove (1) at just one prescribed increasing sequence $j_s$ with successive gaps

~~~math
              j_{s+1}-j_s=\lfloor 2\log_2\ln j_s\rfloor
~~~

from a sufficiently large start. Indeed each complete block of length $g$ starting at a success costs at most $2^g-1$ in $B$. Its cost per index is $O((\ln j_s)^2/\ln\ln j_s)$. The last incomplete block through $N$ costs $O((\ln N)^2)$. Hence $B(N)=o(N(\ln N)^2)$, which gives (2) by the same elementary Abel estimate below.

For completeness, $F_K(z)=(1-z)\sum_{N\ge16}B(N)z^N$. With $L=1/(1-z)$, the terms with $N\le L$ contribute $o(L(\ln L)^2)$ to $F_K$. Group the remaining terms in $2^s L<N\le 2^{s+1}L$. After division by $L(\ln L)^2$ the bounds are a common $o(1)$ times $O(4^s(1+s)^2 e^{-2^s})$, a summable sequence. Conversely the substitution in (6) shows that (2) implies $B(N)=o(N(\ln N)^2)$.

The sparse test concerns a proportion tending to zero of the dyadic indices. No finite list of successful indices is enough for this argument.
