# The Abel test from the first collision in one ordinary binary row

## Two measurements on the same row

For a prime $p$ and an element $x$ of its multiplicative group write

~~~math
              A_j(p,x)=\sum_{i=0}^{j-1}\{0,x^i\}\subseteq\mathbb F_p .
~~~

At index $k\ge 2$ take $n=k^8$. Use $n$-bit primes and multipliers of order at least $n$. Read the **last injective length**

~~~math
          q=\max\{j\le k:|A_j(p,x)|=2^j\}
~~~

and the **number of distinct sums** $`|A_n(p,x)|`$. For each $`1\le q<k`$ let $`D_k(q)`$ be the least integer $D$ such that at least

~~~math
                          Q=2^{n-k^2}
~~~

distinct primes admit such a multiplier with that $q$ and $`|A_n(p,x)|\le D`$. Omit a $q$ if there are too few primes. Choose any $`q_k`$ maximizing

~~~math
              V_k=\max_q\frac{(1-q/k)n}{\ln D_k(q)} .
~~~

Take $`q_k=0`$ for an empty list. The list is nonempty for large $k$. The choice uses only integer comparisons, by raising counts to powers $k-q$. There are no weights on the binary positions. The number $`q_k`$ measures a first collision on the very same row used for the count.

**A version using a single maximum.** Instead take the same $n$-bit primes and use only the first $m=k^7$ positions for the longer count. Set $Q=1$ and replace $n$ in the numerator by $m$. Thus **one simply maximizes $`(k-q)/\ln|A_m(p,x)|`$**. The order requirement stays at $n$. Either version can be used at each index, including arbitrary switches and ties.

## The convergence criterion

Put $`c_k=q_k/(k-q_k)`$. Uniformly in $D\ge A$ for large $A$,

~~~math
 \boxed{\displaystyle
        \sum_{k=A}^D\frac{c_k}{k}
        =\ln\frac{V_{D+1}}{V_A}
                    +O\left(\frac{(\ln A)^3}{A V_A}\right).}          \tag{1}
~~~

A uniform positive exponential rate for the ordinary sums at all sufficiently large bit lengths and all multipliers of order at least the bit length is equivalent to each of the following.

* The nonnegative series $`\sum c_k/k`$ converges.
* Its Abel sums $`\sum (c_k/k)z^k`$ stay bounded as $z\uparrow 1$.
* At powers of two alone,

~~~math
                  \boxed{\displaystyle\sum_t q_{2^t}/2^t<\infty.}    \tag{2}
~~~

For example it would suffice that at the selected inputs the first collision always occurs by length $O(2^t/(t(\ln t)^{1+\epsilon}))$ at index $2^t$, with some fixed $\epsilon>0$. The unconditional estimate below allows divergence.

This differs from the [test on a rectangle](the-first-collision-and-the-last-missing-residue-in-one-prime-cycle.md#one-alphabet-and-two-lengths). Here even the first collision uses just one copy of each power. The proof changes the cost assigned to a possible algebraic lift. The length of its shortest signed relation can exceed its degree.

## A rate with a uniform finite error

For a nontorsion algebraic unit $\alpha$ of degree $d$, define $`S_l(\alpha)`$ to be the natural log of the number of distinct binary sums of its first $l$ powers. Write

~~~math
       h(\alpha)=\lim_{l\to\infty} S_l(\alpha)/l,\qquad
       q(\alpha)=\min\{\deg f:f(\alpha)=0,\quad
                         0\ne f\in\{-1,0,1\}[X]\},
~~~

where the coefficient notation means all coefficients lie in the indicated set, and the empty minimum is infinity. The limit exists by subadditivity. We have, with absolute constants,

~~~math
       0\le S_l(\alpha)-l h(\alpha)\le C d\ln(2l),
       \qquad h(\alpha)\le H=\ln M(\alpha).                           \tag{3}
~~~

Indeed in a fiber of $(a,b)\mapsto a+\alpha^l b$ on two length-$`l`$ readings, fix one pair $`(a_0,b_0)`$. The algebraic integer

~~~math
                    b-b_0=\alpha^{-l}(a_0-a)
~~~

has modulus at most $l$ at every embedding, using the left side for moduli at most one and the right side otherwise. Partition the real intervals and complex disks into cells of diameter less than one. Each product cell holds at most one such integer by the norm, and $b$ determines $a$. Thus $`2S_l-S_{2l}\le d\ln(C' l)`$. Sum over successive doublings after dividing by twice the current length to get the first assertion. The same packing on the original sums, with radii $`l\max(1,|\sigma\alpha|)^l`$, proves the second.

The [contracting volume estimate and its converse](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) give $h=H$ for $H\le1/50$ and $h\ge(\ln 2)/150$ otherwise. In particular $h>0$. Whenever $`H<\ln2`$, (3) forces a collision at some finite length.

Use the envelope

~~~math
        W(y)=\max_{q(\alpha)\lt y}
                    \frac{1-q(\alpha)/y}{h(\alpha)}
                         \qquad (y\ge4).
~~~

The maximum runs over a finite set since every candidate is a root of a signed polynomial of bounded degree. It is positive by the golden ratio. By $d\le q(\alpha)$ and the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution),

~~~math
                   1\ll W(y)\ll(\ln y)^3 .
~~~

The limit of this increasing envelope is infinite precisely when the positive log measures of units have infimum zero. By the [fixed-unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit) this is equivalent to failure of uniform exponential growth.

## Short collisions lift exactly

Fix a finite input with $`q<k`$. A first collision gives a signed polynomial $f$ of degree $q$ vanishing at $x$ with both endpoints units. Pick a monic irreducible factor vanishing there and a root $\alpha$. It has $d\le q$, is a unit and satisfies $H\le \frac12\ln k$ by the coefficient two-norm of $f$. A cyclotomic factor of order $r$ would require $n\le r\le 2\varphi(r)^2\le2k^2$, impossible for large $k$. Here the elementary bound follows prime power by prime power, with only the prime two requiring the factor two.

For a signed difference $g$ on $l$ sites with $g(\alpha)\ne0$ we have

~~~math
       \ln|\mathrm{Norm}(g(\alpha))|\le lH+d\ln l .                   \tag{4}
~~~

A collision at $x$ requires divisibility by $p$. For $l\le k^7$ the right side is below $\ln p$. The reverse implication always holds by polynomial divisibility. Thus $q=q(\alpha)$ and the entire length-$`k^7`$ partition lifts exactly.

Conversely every candidate in $W(k)$ occurs at more than $Q$ primes from our range. Apply the [prime realization argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) with $n=k^8$. Its discriminant estimate for the field of a square root uses

~~~math
      \ln(|\Delta_E|[E:\mathbb Q]^{[E:\mathbb Q]})
                    \ll d\ln(2d)+dH\ll k\ln k .
~~~

This is sufficient there even for the present bound $H\le\frac12\ln k$. The number of distinct primes with a degree-one reduction is at least $2^n e^{-O(k\ln k)}$. Excluding order below $n$ costs only polynomially many primes by the norms of $\alpha^j-1$ for $`j<n`$. In fact all our assertions allow the additional order restriction

~~~math
                    2^{\lfloor n/2\rfloor-k^2}<\mathrm{ord}_p(x)
                                          \le(p-1)/2 ,
~~~

since the reductions are squares and the log of the product of the norms through $R=2^{\lfloor n/2\rfloor-k^2}$ is at most $Rd\ln2+HR(R+1)/2$.

## Counting the exceptional collisions for the full row

For each possible $q$, let $`h_q`$ be the smallest $h(\alpha)$ over $q(\alpha)=q$. By the preceding argument the available $q$ are precisely those with such a candidate. For the single maximum with $m=k^7$, the exact partition and (3) already give

~~~math
        h_q\le\frac{\ln D_k(q)}{m}
                          \le h_q+O(k\ln m/m).                        \tag{5}
~~~

For the full width, $m=n$, the upper bound is identical since reduction only decreases counts. For the lower bound take one witnessing input at each of $Q$ distinct primes. They lift on the short prefix to at most $`k\,3^{k+1}`$ different algebraic numbers. Thus some $\alpha$ occurs at

~~~math
                   J\ge 2^{n-k^2}/(k\,3^{k+1})
~~~

distinct primes. Choose one word for each of the $`R_\alpha=\exp S_n(\alpha)`$ distinct sums at $\alpha$. At every one of those $J$ primes at least $`R_\alpha^2/D_k(q)`$ ordered pairs of chosen words agree, by Cauchy–Schwarz. A pair of different chosen words can agree at only $O(\ln k)$ of the primes by (4) with $l=n$, since each prime has $n$ bits. Thus

~~~math
           \frac{1}{D_k(q)}\le \frac1{R_\alpha}+O((\ln k)/J).
~~~

Using $`R_\alpha\le2^n`$ gives

~~~math
          h_q-O(k^2/n)\le\frac{\ln D_k(q)}{n}
                           \le h_q+O(k\ln n/n).                      \tag{6}
~~~

The two bounds allow all the selected primes to be exceptional for some word differences.

## Passing to the Abel sum

In either version, (5)–(6) and $`h_q\gg(\ln k)^{-3}`$ give uniformly

~~~math
      V_k=W(k)+O(k^{-5}),\qquad
      0\le W(k)-f_k(k)\ll k^{-5},\qquad
      f_k(y)=\frac{1-q_k/y}{h_{q_k}}.                                \tag{7}
~~~

The functions $`f_k`$ are trials at every other $y$, including when they become nonpositive. We include the summation to track the error. Set $`\Delta_k=\ln(W(k+1)/W(k))`$. Then $`1+c_k\ll(\ln k)^3/W(k)`$ and

~~~math
             \frac{f_k(k\pm1)}{f_k(k)}
                    =1\pm\frac{c_k}{k\pm1}.
~~~

By testing in both directions and expanding the logs,

~~~math
       \Delta_{k-1}-O(E_k)\le c_k/k\le\Delta_k+O(E_k),\qquad
       E_k=k^{-5}+(c_k+c_k^2)/k^2 .
~~~

The forward test also gives $`c_k/k\ll\Delta_k+k^{-5}`$ directly. By the backward test $`\Delta_{k-1}\ll c_k/k+k^{-5}=o(1)`$. Hence

~~~math
   \sum_{k\ge A}E_k
     \ll A^{-4}+\frac{(\ln A)^3}{A}
                        \sum_{k\ge A}\frac{\Delta_k+k^{-5}}{W(k)}
     \ll\frac{(\ln A)^3}{A W(A)}
~~~

by telescoping reciprocals. The endpoint increments are of this order or smaller. This proves (1).

For (2) test the same trials at $2k$ and $k/2$. The first ratio to $`f_k(k)`$ is $`1+c_k/2`$ and the second is $`1-c_k`$. Thus

~~~math
       q_k/k\ll\ln(W(2k)/W(k))+k^{-5}.
~~~

Conversely if the dyadic series converges then eventually $`c_k\le 1/2`$ there and $`\ln(W(k)/W(k/2))\ll q_k/k+k^{-5}`$. Summation gives both directions.

Finally, averaging (1) over $D\ge A$ with probabilities $(1-z)z^{D-A}$ yields

~~~math
    \sum_{k\ge A}\frac{c_k}{k}z^{k-A}
       =(1-z)\sum_{D\ge A}z^{D-A}\ln\frac{V_{D+1}}{V_A}
                   +O\left(\frac{(\ln A)^3}{A V_A}\right).           \tag{8}
~~~

The error is uniform for $`0<z<1`$. Nonnegativity identifies bounded Abel sums with convergence. By $W(y)\ll(\ln y)^3$ and Jensen,

~~~math
         \sum_{k\ge2}\frac{c_k}{k}z^k
                 \le 3\ln\ln\frac1{1-z}+O(1)
                                    \qquad (z\uparrow1).
~~~

Proving an upper bound independent of $z$ is the unresolved step.
