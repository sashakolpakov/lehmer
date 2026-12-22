# From positive weights to parity of zero-sum-free sets

Take an odd $n$-bit prime $p$ and a multiplier $x$ of order at least $n$. On $`F=\{0,\ldots,n-1\}`$ let $`Y_A`$ be the number of distinct ordinary binary sums of the powers $x^i$ for $i\in A$. Set

~~~math
              B=\log_2 Y_F,\qquad m=\lceil B\rceil,\qquad k=2m .
~~~

For a set $S$ of positions, give each position a sign $`\epsilon_i`$. A subset $A$ of $S$ is **zero-sum-free** if no nonempty $D\subseteq A$ has $`\sum_{i\in D}\epsilon_i x^i=0\bmod p`$. Keep the signs fixed as $A$ varies. Define

~~~math
    P_S(z)=\sum_{\substack{A\subseteq S\\ A\ \text{zero-sum-free}}}
                z^{|A|},
     \qquad
    a_s=2^{-s}\mathbb E_{S,\epsilon}P_S(-1).
~~~

Here $S$ is a uniform $s$-set and signs are independent and fair. Thus $`a_s`$ is a signed probability difference between even and odd zero-sum-free subsets of a signed sample, with the subset itself chosen uniformly.

## What would suffice

If uniform exponential growth of ordinary sums fails, there are inputs at **every sufficiently large bit length**, of order above $p^{1/3}$, with $B\to\infty$, $B/n\to0$, and integers $s\le k$ with

~~~math
              \boxed{\displaystyle
                  k-s=o(k),\qquad |a_s|=\exp(-o(k)).}                \tag{1}
~~~

The absolute value is outside both averages. There is also a conclusion for individual samples. With probability tending to one a random signed $k$-set $T$ contains $S$ with

~~~math
    |T\setminus S|=o(k),\qquad
          2^{-|S|}|P_S(-1)|=\exp(-o(k)),                            \tag{2}
~~~

using the inherited signs. The rates in (2) can be chosen deterministic.

Thus a sufficient estimate is to find constants $c,\eta>0$ such that at infinitely many bit lengths, for **every** eligible input of order above $p^{1/3}$ with $k\le n$, one has

~~~math
                 |a_s|\le e^{-ck}
                   \qquad ((1-\eta)k\le s\le k).                    \tag{3}
~~~

One may restrict further to $B\le\eta n$. Alternatively, choose fixed $c,\eta,\gamma>0$. It suffices to show that with probability at least $\gamma$ there is no $S$ with $`|T\setminus S|\le\eta k`$ and normalized absolute value at least $e^{-ck}$. We have no proof of either upper bound.

The passage from positive weights to (1) is a finite inequality. It also works for families that need not be closed under taking subsets. We give the finite argument first.

## Transferring a logarithmic bound to the opposite ray

Let $P$ be a nonzero polynomial with nonnegative real coefficients. Suppose for some $M>0$, $D\ge0$ and integer $m$ that

~~~math
                    M e^{-D}\le t^{-m}P(t)\le M
                        \qquad(1\le t\le 2).
~~~

Write $L=\ln 2$, $a=\pi/L$. Then

~~~math
 \boxed{\displaystyle
     \int_0^L\sin(au)\ln\frac{M e^{mu}}{|P(-e^u)|}\,du
                 \le \frac{2}{a}\cosh(a\pi)\,D .}                  \tag{4}
~~~

To prove this put $f(w)=e^{-mw}P(e^w)/M$. On $0\le\Re w\le L$ the triangle inequality gives $`|f|\le1`$. For $\tau>0$ set

~~~math
       v(u,y)=\frac12\ln\frac{1+\tau}{|f(u+iy)|^2+\tau},
             \qquad I(y)=\int_0^L\sin(au)v(u,y)\,du .
~~~

The function $v$ is nonnegative and superharmonic, since $`\Delta v=-2\tau|f'|^2/(|f|^2+\tau)^2`$. It is even in $y$. Integration by parts twice gives

~~~math
          I''(y)\le a^2 I(y)-a(v(0,y)+v(L,y))\le a^2 I(y).
~~~

Now $I'(0)=0$ and $I(0)\le2D/a$. Thus $I(y)\le I(0)\cosh(ay)$ for $y\ge0$, by integrating $I''-a^2 I$ against $\sinh(a(y-r))/a$ for $0\le r\le y$. At $y=\pi$ let $\tau$ decrease to zero by monotone convergence. This proves (4), including when the opposite segment contains zeros.

In particular if $D=o(k)$, on every fixed closed subinterval of $(1,2)$ the mean of $`k^{-1}\ln(P(t)/|P(-t)|)`$ tends to zero. A pointwise assertion at $t=1$ would be stronger. The next argument handles this endpoint by allowing a few deletions.

## A finite coefficient bound

Let $k=2m$ and $`P(z)=\sum_{A\subseteq T}w(A) z^{|A|}`$ on a $k$-set, with $0\le w(A)\le1$. For $S\subseteq T$ write $`P_S`$ for the restriction to subsets of $S$. Put

~~~math
       c_j=\binom kj^{-1}\sum_{|R|=j} 2^{j-k}P_{T\setminus R}(-1).
~~~

We may average the polynomials and the $`c_j`$ together over any external randomness. Assume

~~~math
            2^k M_0 e^{-D}\le t^{-m}P(t)\le 2^k M_0
                \quad(1\le t\le2),\qquad M_0\ge1.
~~~

If $`0<\delta\le1/16`$, $k\delta\ge1$ and $k\delta^3\ge K D$ with $K=\pi\cosh(a\pi)/a^2$, then

~~~math
              \boxed{\displaystyle
               \max_{0\le j\le8\delta k}|c_j|\ge e^{-4\delta k}.}    \tag{5}
~~~

Indeed, apply (4) with $`M=2^k M_0`$. On $[\delta,2\delta]$ the sine is at least $2a\delta/\pi$. At some $u$ in that interval the logarithmic loss is at most $K D/\delta^2\le k\delta$. Hence

~~~math
        2^{-k} e^{-ku}|P(-e^u)|\ge e^{-2\delta k}.
~~~

The deletion identity is exact,

~~~math
     2^{-k} e^{-ku}P(-e^u)
           =\sum_{j=0}^k\binom kj
                     \left(\frac{e^{-u}-1}{2}\right)^j c_j .        \tag{6}
~~~

Indeed a fixed term indexed by $A$ can lose any subset of $T\setminus A$, giving the factor $`(e^{-u})^{k-|A|}`$ multiplying $`(-1)^{|A|}`$. The base in (6) has modulus at most $\delta$. Using $`|c_j|\le1`$, the tail with $j>8\delta k$ has modulus at most $e^{-8\delta k}(1+\mathrm e\delta)^k\le e^{-5\delta k}$. The remaining binomial weights have total absolute value at most $e^{\delta k}$. This proves (5).

Thus $D=o(k)$ forces a coefficient of size at least $\exp(-o(k))$ at $j=o(k)$. For example take $\delta=\max(1/k,(K D/k)^{1/3})$ once this is at most $1/16$.

## Making a signed list zero-sum-free

For fixed signs on an $m$-set $A$, write $Z(A)$ for the number of returning subsets $D$ of $A$, including the empty subset. Let $r$ be the minimum number of deletions making $A$ zero-sum-free. There is a deterministic bound

~~~math
                           r\le 1+2\sqrt{m\ln Z(A)}.                \tag{7}
~~~

Indeed, delete $h=\lfloor r/2\rfloor$ positions uniformly. A maximal disjoint collection of nonempty returning subsets in the remainder has union of size at least $r-h$, since deleting the union leaves no return. This union itself returns. A fixed return of size at least $r-h$ survives the deletion with probability at most $\exp(-h(r-h)/m)$. The union bound gives $\ln Z(A)\ge h(r-h)/m$, proving (7).

With independent fair signs, take the binary word with bits $`(1-\epsilon_i)/2`$. Flipping its bits on $D$ preserves its ordinary sum precisely when $D$ returns. Thus $Z(A)$ is the size of the fiber of a uniform word. Writing $f(A)$ for the Shannon entropy in bits of its ordinary sum, we have

~~~math
      \mathbb E_\epsilon\log_2 Z(A)=|A|-f(A),\qquad
      \Pr_\epsilon(Z(A)=1)\le 2^{-|A|}Y_A.                          \tag{8}
~~~

The first identity uses the uniform conditional law in a fiber. The second counts singleton fibers. Both hold at every mask size.

## Applying the coefficient bound

Only one entropy estimate is needed. For $A$ uniform of size $m$ assume

~~~math
                    \mathbb E f(A)=m-o(m),\qquad m\to\infty,
                    \qquad 2m\le n.                                \tag{9}
~~~

Under failure take the [long lifts at every bit length](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#proof-of-the-equivalence). They have $B\to\infty$, $B/n\to0$ and preserve the entire binary equality partition at units of degree $d$ and log measure $H\to0$ with $d\ln(6n)=o(nH)$. The [random subset law (1)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement) gives $B\ln2\sim nH$ and $f(A)/m\to1$ in probability. Since $0\le f(A)\le m$, this proves (9).

Draw a uniform signed $k$-set $T$ and inside it a uniform $m$-set $A$. By (7), (8), (9) and Jensen's inequality the expected minimum number of deletions from $A$ is $o(m)$. Choose deterministic $h=o(m)$ large enough that the probability of needing more than $h$ tends to zero. With probability tending to one over signed $T$, at least half its $m$-sets contain a zero-sum-free $(m-h)$-set. Each such smaller set lies in $\binom{k-m+h}{h}$ of the $m$-sets. Thus

~~~math
       [z^{m-h}]P_T(z)\ge
          \frac{\binom km}{2\binom{k-m+h}{h}}=2^k\exp(-o(k)).
~~~

In the other direction (8) and $`Y_A\le2^B`$ give

~~~math
     [z^j]\mathbb E P_T(z)\le\binom kj\min(1,2^{m-j}).
~~~

With probability tending to one this upper bound holds for all the individual coefficients with an extra factor $e^{\sqrt{k}}$, by Markov and a union bound. For $1\le t\le2$ the factor $\min(1,2^{m-j})t^{j-m}$ is at most one. The single lower coefficient loses at most $2^{-h}$ after the same normalization. We have proved, with deterministic error bounds, that with probability tending to one

~~~math
         2^k e^{-o(k)}\le t^{-m}P_T(t)\le 2^k e^{\sqrt{k}}
                            \qquad (1\le t\le2).
~~~

The same bounds hold for $`\mathbb E P_T(t)`$ directly by the two coefficient estimates. In both cases (5) applies with $D=o(k)$. For an individual sample at least one deletion realizes the absolute value of the average or more, giving (2). For the averaged polynomial, deleting $j$ uniformly random sites leaves a uniform signed set of size $k-j$, so $`c_j=a_{k-j}`$. This proves (1).

## Freedom in how to count a collision

The same conclusions hold whenever the weight $w(A,\epsilon)$ is one for $Z(A)=1$, lies in $[0,1]$, and satisfies

~~~math
               \mathbb E_\epsilon w(A,\epsilon)
                     \le e^{o(k)}2^{m-|A|}
                       \qquad (|A|\le k)
~~~

uniformly. Use the same weight for a given signed $A$ in all its supersets. The lower bound on the coefficient uses only singleton fibers, and the extra factor in the upper bound changes $D$ by $o(k)$.

For instance one can count all words in fibers of size at most $e^{o(k)}$, or choose one word in each fiber by any prescribed rule and test if the sign word is chosen. One can also take $w=1/Z(A)$, whose mean over signs is exactly $`Y_A/2^{|A|}`$. This gives (1) with the explicit ordinary counts

~~~math
            a_s=2^{-s}\mathbb E_S\sum_{A\subseteq S}
                                   (-1/2)^{|A|} Y_A.
~~~

For a different sample size and a topological interpretation of the unweighted alternating sum of the $`Y_A`$, see [the deletion complexes](the-deletion-complexes-of-ordinary-subset-sums.md#a-test-on-one-sample-size).
