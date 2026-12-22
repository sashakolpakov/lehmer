# The cofactor at the first reversal failure

## The integer left after dividing by the prime

Use the [reversal test (8)–(10)](the-first-drop-of-binary-rank-in-one-prime-cycle.md#one-pair-of-binary-words-separated-by-reversal). At an $n$-bit prime $p$, let $x$ have order at least $n$ and let $`Y_m(x)`$ denote the ordinary subset sums of the first $m$ powers starting at one. Suppose

~~~math
      \ln |Y_v(x)|\le v/1000,\qquad
      v\to\infty,\qquad v\le n/(4\lceil\log_2 n\rceil).
~~~

Let $J$ be the first length admitting a signed word $F$ (coefficients in $`\{-1,0,1\}`$, degree less than the length) with $F(x)=0$ and $F(x^{-1})\ne0$. Take the nontorsion unit $\beta$ of the reversal test, with degree $d\le v$, log measure $H\le 1/1000$ and field $K=\mathbb Q(\beta)$. The test proves that $J$ is also the first length at which a signed word with $F(x)=0$ has $F(\beta)\ne0$. We have $J>n$ and $J\ll n(\ln n)^3$.

Write $`z_i=\sigma_i\beta`$ over all embeddings and put

~~~math
 u_i=|\ln |z_i||,\qquad b_i(m)=\min(m,1/u_i),\qquad
 R_m=\sum_i\ln(1+b_i(m)/d)
~~~

with $1/0=+\infty$. Throughout this note $`R_m`$ denotes the radial sum. Write

~~~math
 E_d=\tfrac12 d\ln d+C d\ln\ln(3d)
~~~

with a sufficiently large absolute $C$. Uniformly for all sufficiently large $n$ we have

~~~math
 \boxed{\displaystyle
    -E_d\le JH+R_J-\ln p\le O(d\ln\ln(3d)).}                         \tag{1}
~~~

For every first witness $F$,

~~~math
 \boxed{\displaystyle
      |N_{K/\mathbb Q}F(\beta)|=p k_F,\qquad
                        1\le k_F\le e^{E_d}.}                       \tag{2}
~~~

In particular the bound on the cofactor is independent of $n$ at fixed degree. At most $`e^{E_d}`$ distinct values $F(\beta)$ occur at this input. For any two such nonzero values the absolute logarithmic height satisfies

~~~math
                    d\,h(F(\beta)/G(\beta))\le E_d.                  \tag{3}
~~~

For a fixed $\beta$, **over all primes and reductions** covered by the test, the ratios in (3) together take at most $\exp(d\ln d+O(d\ln\ln(3d)))$ values.

For example, $`R_J\le d\ln(1+J/d)=o(n)`$ uniformly in the range above, by monotonicity in $d$ and $`d\le n/(4\lceil\log_2 n\rceil)`$. Thus $`J\le C_1 n`$ with $`C_1`$ fixed implies

~~~math
       \ln|Y_n(x)|\ge nH
           \ge \frac{n}{C_1}
                \left(\ln2-\frac{d\ln d}{2n}-o(1)\right).
~~~

Using only $d\le v$ gives the coefficient $(7/8)\ln2-o(1)$ in parentheses. In fact $`d\ln2\le\ln|Y_v(x)|`$, since the binary partition lifts there and the first $d$ powers at the unit are independent. The hypothesis therefore gives the stronger coefficient $\ln2-1/8000-o(1)$. This does not bound $J/n$ by itself.

## A simultaneous bound on the conjugates of a signed word

For every $m\ge d$ there are positive scales $`a_i`$, depending on the unit and $m$ alone, such that **every** signed word $F$ of length $m$ satisfies

~~~math
 \begin{aligned}
             \sum_i\frac{|F(z_i)|}{a_i}&\le d,
             \\ \sum_i\ln a_i
               &\le mH+R_m+\tfrac12 d\ln d+O(d\ln\ln(3d)).
 \end{aligned}                                                       \tag{4}
~~~

Fold each expanding root to $`1/\bar z_i`$, leaving the rest unchanged, and write $`\xi_i`$ for the resulting nodes. Use the [paired discriminant and Abel estimates (2), (4)](the-permanent-of-the-contracting-power-rows.md#a-bound-from-the-discriminant),

~~~math
    \sum_{u_i>0}\ln(1/u_i)\ll d\ln(2d),\qquad
    K_{ij}=\frac1{d|1-e^{-1/d}\xi_i\bar\xi_j|},\qquad
                  \sum_{i,j}K_{ij}\ll d\ln(2d).                     \tag{5}
~~~

Separate contracting, expanding and neutral indices. Split each list further by $`B\le b_i(m)<2B`$ with $B$ a power of two. For each nonempty group $I$ write $`q_I=|I|`$ and $`K_I=\sum_{i,j\in I}K_{ij}`$. On the expanding list use $`F_0(T)=T^{m-1}F(1/T)`$ and on the others use $`F_0=F`$. Thus $`|F(z_i)|=\max(1,|z_i|)^{m-1}|F_0(\xi_i)|`$.

Choose phases so that the terms $`F_0(\xi_i)`$ align. By Cauchy–Schwarz on the coefficients, using $r=e^{-1/(2B)}$ for $2B\le m$ and $r=1$ otherwise,

~~~math
 \begin{aligned}
    \left(\sum_{i\in I}|F_0(\xi_i)|\right)^2
    &\le \left(\sum_{t\lt m}r^t\right)
        \sum_{i,j\in I}\left|\sum_{t\lt m}(\xi_i\bar\xi_j/r)^t\right|
     \ll B^2(1+d/B)K_I .
 \end{aligned}
~~~

Indeed the first factor is $O(B)$. If $2B\le m$ then $`u_i+u_j\ge1/B`$, so $`|w/r|\le e^{-1/(2B)}`$ for $`w=\xi_i\bar\xi_j`$. The geometric sum is $O(B)$ and $`O(1/|1-w|)`$, the latter since $`|1-w|\le |1-w/r|+O(1/B)\ll|1-w/r|`$. For $2B>m$ the same estimates follow by truncation and the ordinary geometric formula. In both cases

~~~math
 \min(B,1/|1-w|)\ll
       \frac{1+B/d}{|1-e^{-1/d}w|}=B(1+d/B)K_{ij}.
~~~

Take, with a sufficiently large absolute $`C_2`$,

~~~math
       a_i=C_2\max(1,|z_i|)^{m-1}
                    B\frac{\sqrt{(1+d/B)K_I}}{q_I}\qquad(i\in I).
~~~

The first assertion of (4) follows by summation. For the second, $`\sum_i\ln b_i(m)\le R_m+d\ln d`$ and the cost of the factors $1+d/B$ is $O(d)$ since $`\sum_i1/b_i(m)\le 2H+d/m`$. By (5) and concavity,

~~~math
       \sum_I q_I\ln(K_I/q_I)\le d\ln\left(\frac{\sum_I K_I}{d}\right)
                                      \ll d\ln\ln(3d).
~~~

Also $`\sum_I q_I\ln(d/q_I)\ll d\ln\ln(3d)`$. To see this, compare the distribution $`q_I/d`$ to weights proportional to $1$ for the single neutral group and $`(1+\log_2 B)^{-2}`$ for each nonneutral group. The normalizing sum is bounded above absolutely. Nonnegativity of relative entropy bounds the entropy by the mean negative log of the normalized weights. This is $O(\ln\ln(3d))$ by concavity of the logarithm and the first bound in (5), since the nonneutral indices contribute $O(\ln(2d))$ to the mean of $`\log_2 B`$ over all indices. Consequently

~~~math
    \sum_I q_I\ln(\sqrt{K_I}/q_I)
          \le -\tfrac12 d\ln d+O(d\ln\ln(3d)).
~~~

These estimates prove (4).

## The first failure and the set of all its readings

For the native log support $`S_m`$ we have the [radial lower bound (3)](the-radial-contribution-and-the-largest-folded-minor.md#statements)

~~~math
                 S_m\ge mH+R_m-O(d\ln\ln(3d))\qquad(m\ge d).
~~~

Indeed the absolute discriminant of the polynomial is at least one. Apply this at $J-1$ where the partition still transfers and $`S_{J-1}\le\ln p`$. Since $`R_J-R_{J-1}\le d/(J-1)`$, this proves the upper bound of (1). Put $`A=\prod_i a_i`$ for (4) at width $J$. Each nonzero $F(\beta)$ with $F(x)=0$ has norm divisible by $p$ and bounded above by $A$ by the arithmetic-geometric mean inequality. This gives the other half of (1) and (2), as $A/p\le\exp(\tfrac12 d\ln d+O(d\ln\ln(3d)))$.

The same norm lower bound $p$ applies to any nonzero difference of two such readings. On the real embedding space of dimension $d$ use the norm $`\sum_i|z'_i|/a_i`$, with both conjugate coordinates counted. The readings lie in the ball of radius $d$ and have pairwise distances at least $d(p/A)^{1/d}$ by the arithmetic-geometric mean inequality. Comparing volumes of disjoint balls of half this separation with their enclosing ball bounds the count by

~~~math
                 (1+2(A/p)^{1/d})^d\le 3^d A/p .
~~~

For two nonzero readings $f=F(\beta)$ and $g=G(\beta)$, the integral ideal $(f,g)$ has norm at least $p$. Indeed both values belong to a common prime above the reduction $\beta\mapsto x$, by lying over. In the height formula

~~~math
        d\,h(f/g)=\sum_i\ln\max(|\sigma_i f|,|\sigma_i g|)
                                   -\ln N((f,g)),
~~~

the sum is at most $\ln A+d\ln2$ by (4) on both words and the arithmetic-geometric mean inequality. This proves (3) with a single enlarged constant in $`E_d`$.

## Varying the prime

For completeness, at fixed $K$ we count all nonzero $y\in K$ with $`d\,h(y)\le E_d`$. The denominator ideal $\mathfrak a$ in the full ring of integers has $`N\mathfrak a\le e^{E_d}`$ and

~~~math
             \sum_i\ln^+|\sigma_i y|\le E_d-\ln N\mathfrak a.
~~~

There are at most $`\exp(E_d+O(d\ln\ln(3d)))`$ candidate ideals. Indeed for $\sigma=1+1/\ln(3d)$ the Euler factors give $`\sum_{\mathfrak a}(N\mathfrak a)^{-\sigma}\le\zeta(\sigma)^d`$, with $\zeta(\sigma)\le 1+1/(\sigma-1)$ by integration. For each ideal round the nonnegative log sizes up to integers $`l_i`$. There are at most $`\binom{\lfloor E_d\rfloor+2d}{d}=\exp(O(d\ln\ln(3d)))`$ lists, by counting weak compositions with sum at most $`\lfloor E_d\rfloor+d`$.

For a fixed list the coordinates are bounded by $`e^{l_i}`$, with $`\sum_i l_i\le E_d+d-\ln N\mathfrak a`$. Any nonzero difference of two candidates has norm of absolute value at least $1/N\mathfrak a$ since multiplication by $\mathfrak a$ clears its denominator. Applying the same ball packing with these coordinate bounds gives at most $`\exp(E_d+O(d))`$ candidates per list. Multiplication proves the asserted bound over all primes.

One may even vary the unit. For example take $v=\lceil\ln n/\ln\ln n\rceil$. The quotients across **all** qualifying inputs at bit length $n$, viewed in $\mathbb C$ with any choice of conjugate for each lift, together take at most

~~~math
                        n^{1/(1000\ln 2)+o(1)}
~~~

values. Indeed each lift is a root of a nonzero signed relation of width $v$, so there are fewer than $v3^v=n^{o(1)}$ possibilities for the unit. Use $d\le v/(1000\ln 2)$ in the bound just proved. This controls the possible quotients of first witnesses while leaving open a uniform linear upper bound on their first length.
