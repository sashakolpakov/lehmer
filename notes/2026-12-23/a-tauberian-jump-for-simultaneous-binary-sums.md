# A Tauberian jump for simultaneous binary sums

A sufficiently late success at any number of columns persists at every larger index. This gives a fixed positive lower bound for a change in the Abel mean if there are infinitely many new successes. We use the counts at the stated indices throughout, without taking running maxima.

## A test on one binary word

For an integer $n\ge1$ put $B=2^n$. For each $31\le t\le n$ write $`K=\mathop{\mathrm{lcm}}(1,\ldots,t)`$. Take a prime and a nonzero residue satisfying

~~~math
        2^{B^3}\lt p\le 2^{B^{10}},\qquad
        \mathop{\mathrm{ord}}_p(x)\ge K\lceil\log_2 p\rceil .
~~~

Count the distinct tuples in $(\mathbb Z/p)^t$

~~~math
       Y_{B,t}(p,x)=\#\left\{
        \left(\sum_{j=0}^{B-1} b_j x^{jK/i}\right)_{i=1}^t
                       : b_j\in\{0,1\}\right\}.
~~~

The bits are shared by all columns. Say that $t$ passes at $n$ if some such input satisfies

~~~math
                 Y_{B,t}(p,x)^{nt^2}\le 2^{(6n-1)B}.                 \tag{1}
~~~

Write $`T_n`$ for the number of passing $t$. These form an initial interval starting at 31 if nonempty. To retain $`t'<t`$ columns use $x^{K/K'}$ with the smaller least common multiple $K'$. The order condition survives. Define

~~~math
     A(s)=(1-e^{-s})\sum_{n\ge1}T_n e^{-sn}\quad(s>0),
       \qquad W_N=\frac1N\sum_{n=N}^{2N-1}(T_{2n}-T_n).
~~~

**Theorem.** If ordinary binary sums have uniform exponential growth, $`T_n`$ is eventually constant. Otherwise $`T_n\to\infty`$ and

~~~math
 \boxed{\displaystyle
      \limsup_{s\downarrow0}(-s A'(s))\ge\frac1e,\qquad
      \limsup_{s\downarrow0}(A(s)-A(2s))\ge\frac14,\qquad
      \limsup_{N\to\infty} W_N\ge1 .}                               \tag{2}
~~~

In the first case all three expressions tend to zero. In both cases $`T_{2n}\ge T_n`$ for all sufficiently large $n$. Thus it suffices, for example, to prove $`W_N\le1-\epsilon`$ at all sufficiently large $N$ for some $\epsilon>0$. That finite-window inequality remains open. The unconditional upper bound is

~~~math
        T_n\le\left((8\ln 2/3)^{1/3}+o(1)\right)
                         \frac{\ln B}{\ln\ln B}.                      \tag{3}
~~~

Here uniform exponential growth means a lower bound $e^{cm}$ with an absolute $c>0$ for the number of distinct subset sums of the first $`m=\lceil\log_2 p\rceil`$ powers of every multiplier of order at least $m$ at all sufficiently large primes. We use its [equivalence with a positive infimum of log measures](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums).

## A comparison with moving degree cutoffs

Let $`h_d`$ be the least positive log Mahler measure of an algebraic unit of degree at most $d$. For $d\ge2$ this exists by the coefficient bounds at fixed degree and measure. Set $`R_n=(6-1/n)\ln2`$ and $`d_n=\lfloor B/n^7\rfloor`$. For all sufficiently large $n$ and $31\le t\le n$ we have

~~~math
 \boxed{\displaystyle
      t^3h_{d_n}\le R_n-2/n^2\quad\Longrightarrow\quad
            t\text{ passes at }n\quad\Longrightarrow\quad
      t^3h_B\lt R_n .}                                                   \tag{4}
~~~

The factor $t$ beyond the $t^2$ in (1) comes from distinct irreducible factors in a common collision. The converse pays for all of them simultaneously.

### From a passing word to distinct factors

Suppose (1) holds. Since $`6/31^2<1/150`$, the log count is less than $B(\ln2)/150$. Take a nonzero difference of two words with equal readings, remove the initial power of the variable and normalize the sign. This gives a monic ternary polynomial $F$ of degree below $B$ with constant term $\pm1$ vanishing modulo $p$ at $`x_i=x^{K/i}`$ for every $i$. Choose a monic irreducible factor $`F_i`$ over the integers vanishing at $`x_i`$ modulo $p$ and a root $`\beta_i`$ of $`F_i`$. Write $`H_i=\ln M(F_i)`$. These are nontorsion units since $`\mathop{\mathrm{ord}}_p(x_i)\ge\lceil\log_2 p\rceil>B^3`$ and a cyclotomic factor of degree below $B$ has order below $2B^2$ by $\varphi(r)^2\ge r/2$.

By Jensen and Parseval $`H_i\le\ln M(F)\le\tfrac12\ln B`$. Every ternary word $f$ of length $B$ vanishing at $`x_i`$ modulo $p$ vanishes at $`\beta_i`$, since a nonzero norm of $`f(\beta_i)`$ has log at most $`B\ln B+B H_i<\ln p`$ and would be divisible by $p$. Conversely $`F_i\mid f`$ gives a modular zero. In particular the joint count equals the count at the algebraic tuple.

If $`F_i=F_j`$ with $i\ne j$, the minimal polynomials of $`\beta_i^i`$ and $`\beta_i^j`$ are distinct by absolute logarithmic height. Both vanish modulo $p$ at $x^K$, since their substitutions by the respective powers are divisible by the common factor. Their product $P$ has degree $D\le2B$ and $`\ln M(P)\le(i+j)H_i`$. Its nonzero discriminant is divisible by $p$. The row norm bound on the Vandermonde determinant gives

~~~math
        \ln p\le D\ln D+2(D-1)\ln M(P)
                    \ll B n\ln B=o(B^2).
~~~

This is impossible, proving distinctness.

Put $`h=\sum_i H_i`$. Use all the contracting roots of $`\prod_i F_i`$, with conjugate symmetry. Multiplication by the roots has a cyclic vector given by all ones by Vandermonde interpolation. Its log determinant loss is $h$ by the unit product formula. The [contracting volume bound (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives

~~~math
              \ln Y_{B,t}\ge B h+\ln2-h\qquad(h\le1/50).
~~~

Indeed projecting the algebraic readings to these roots gives the binary prefixes of the contracting operator. To verify the hypothesis split the roots into real singletons and conjugate pairs. If one block has loss at least $1/100$, one root has modulus at most $e^{-1/200}$. Taking every 140th position starting from zero gives distinct sums by geometric domination, against the count. Otherwise if $h\ge1/50$ take whole blocks until the loss reaches $1/100$. Their combined loss is less than $1/50$, so the same volume bound gives log count at least $B/100$, again impossible. Consequently $`h<1/50`$ and $`\ln Y_{B,t}>B t h_B`$, proving the right side of (4). The [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md) gives $`h_B\ge(9/4-o(1))(\ln\ln B/\ln B)^3`$, proving (3). To use the bound with no torsion quotients one chooses the least degree among ties for $`h_B`$. A power losing degree would give a smaller-degree nontorsion unit of no greater measure by the relative norm, as in the [record argument](../2026-12-22/a-binary-trace-at-prime-order.md#an-interval-of-steps-at-every-prime-divisor).

### From a low measure to one common input

Choose a unit $\alpha$ of degree $`d\le d_n`$ attaining $`h_{d_n}=H`$, and let $P$ be its monic minimal polynomial. We have $`H<\ln2`$ by the golden ratio. Put $Q(X)=P(X^K)$ of degree $D=dK$. Here $K\le 2^{4t}\le B^4$. Indeed for a power of two $2m$, the least common multiple through $2m$ divides that through $m$ times $\binom{2m}m$, as seen at every prime power in $(m,2m]$. Applying this recursion at the next power of two gives $K\le 2^{4t}$.

There exists an input in the specified prime and order ranges with $Q(x)=0\bmod p$. To see this put $Y=2^{B^3}$ and $Z=Y^6$. Apply the [prime divisor count](../2026-12-22/two-readings-of-one-integer-word.md#finding-a-prime-in-the-stated-finite-range) to the values $Q(j)$ for $`Z<j\le2Z`$. That count only uses monicity, degree, and the bound two on the root moduli, which holds here. For clarity, the product has log at least $D Z\ln(Z-2)$. At a prime $p\le Y$ each local root contributes at most $Z/(p-1)+D\ln(3Z)/\ln p$ to the sum of valuations, by counting integers within each valuation radius. The total log contribution of such primes is at most

~~~math
              DZ(2\ln Y+2)+D^2Y\ln(3Z)
~~~

using the elementary prime sum in that count. Each larger prime contributes at most $D^2(Z/Y+1)\ln(3Z)$ by the residue root bound. Thus at least $Y/(7D)$ distinct primes above $Y$ occur, all at most $(3Z)^D\le 2^{B^{10}}$ for large $B$ since $D\le B^5$.

A prime with a root of order at most $B^{14}$ divides the nonzero product of the resultants of $Q$ with $X^j-1$ for $1\le j\le B^{14}$. Its base-two log is at most $`\sum_{j\le B^{14}}(D+j)`$ since $`M(Q)=M(P)<2`$. This is less than $Y/(7D)$ for large $B$. A remaining prime supplies the desired $x$ since $`K\lceil\log_2 p\rceil\le B^{14}`$.

For each $i$ we have $`P(x_i^i)=0\bmod p`$. Split a word by exponents modulo $i$. Its reading at $`x_i`$ is determined by $i$ ordinary binary sums at $\alpha$, each reduced by $\alpha\mapsto x^K$ and weighted by a power of $`x_i`$. A length-$`l`$ sum at $\alpha$ has at most $(8B)^d e^{lH}$ possible values for $1\le l\le B$. Indeed at conjugate $\lambda$ its modulus is at most $`B\max(1,|\lambda|)^l`$. Partitioning the real and complex coordinates into intervals of side $1/2$ separates the values by the integer norm. Multiplying over all the lists, whose lengths sum to $B$ in each column, now gives

~~~math
          \frac{t^2}B\ln Y_{B,t}
           \le t^3 H+\frac{d\,t^3(t+1)}{2B}\ln(8B)
           \le t^3 H+2/n^2 .
~~~

This proves (4).

## Persistence by a common lift

Suppose $t$ passes at a sufficiently large index $m$, with $B=2^m$. By (3), $t=O(m/\ln m)$ and $K\le 2^{4t}=B^{o(1)}$. Take the polynomials $`F_i`$ of the proof of (4). Choose an irreducible factor $R$ of $`F_1(X^K)`$ vanishing at $x$ modulo $p$. It is monic of degree at most $BK$, its roots are nontorsion units and $`\ln M(R)\le H_1<1/50`$. We claim that

~~~math
               R(X)\mid F_i(X^{K/i})\qquad(1\le i\le t).
~~~

Otherwise the nonzero resultant would be divisible by $p$. Its log magnitude is at most $`(BK)^2\ln2+BK(\ln M(R)+H_i)`$ by expanding into root differences. This is $o(B^3)$, impossible.

Now take $n\ge m$, $B'=2^n$ and $l=B'/B$. Apply the value argument above to $R$ at width $B'$ to get a prime in the required range and a root $x'$ of order above $(B')^{14}$. Its degree and measure hypotheses hold since $\deg R\le BK\le (B')^5$ and $`M(R)<2`$. Every old collision difference $f$ has $`F_i\mid f`$ for all $i$, so $R(X)\mid f(X^{K/i})$ and the difference vanishes at each new reading. This holds also for concatenations of $l$ such differences, since their polynomials are sums of shifts. The new count is at most the old count to the power $l$. As $`R_n\ge R_m`$, (1) holds at $n$.

Put $`h_*=\inf_d h_d`$. For each fixed $t\ge31$, the pass indicator eventually equals $`\mathbf 1_{\{t^3 h_*<6\ln2\}}`$ by (4), including the strict exclusion at equality. If $`h_*>0`$ only finitely many column counts are possible at large indices by the same upper bound. Thus $`T_n`$ is eventually constant in this case. If $`h_*=0`$ all fixed counts eventually pass. This proves the claimed alternatives for $`T_n`$.

Under failure there are infinitely many first appearances at large indices $m$. Take $N=\lfloor m/2\rfloor$. Every $`N\le n<2N`$ precedes that first appearance, while $2n\ge m$ except possibly for one index. By persistence the new count contributes at least $1-1/N$ to $`W_N`$, with no negative terms from other counts for sufficiently large $m$. This proves the last inequality in (2).

## The Abel estimate at a first appearance

Put $`T_0=0`$ and $`J_m=T_m-T_{m-1}`$. Then $`A(s)=\sum_{m\ge1}J_m e^{-sm}`$, with $`J_m\ge0`$ after a fixed initial interval. The series may be differentiated termwise by $`T_m\le m`$. The initial interval contributes $O(s)$ to each of the two differences below. At every late jump $m$ and $s=u/m$ with $u>0$ fixed, retaining the term of index $m$ gives

~~~math
       -sA'(s)\ge u e^{-u}-O(s),\qquad
        A(s)-A(2s)\ge e^{-u}(1-e^{-u})-O(s).
~~~

Take $u=1$ and $u=\ln2$ respectively. This proves (2), since under uniform growth there are only finitely many jumps. A [one-multiplier version](one-multiplier-and-a-fixed-cutoff-for-every-stride.md) gives nonnegative jumps at all indices and works at a fixed cutoff.
