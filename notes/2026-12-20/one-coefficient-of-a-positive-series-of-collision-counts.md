# One coefficient of a positive series of collision counts

Suppose $p$ is an odd $n$-bit prime, $x$ has order at least $n$, and $S$ is the set of distinct sums of subsets of $1,x,\ldots,x^{n-1}$. Put $s=|S|$. Use one of two experiments, indexed by $k=2,3$. In each, fix a nonzero $y$ for the whole experiment, and draw each indicated element independently and uniformly from $S$.

* At $k=2$ draw $b,c,d$. Succeed if $c\ne d$ and $b+y(c-d)\in S$.
* At $k=3$ keep only slopes with $|S+yS|=s^2$. Draw $b_0,b_1,b_2,a_2$. Succeed if $a_2\ne b_2$ and $b_0+yb_1+y^2(b_2-a_2)\in S+yS$.

The probabilities $q_y$ are precisely [the two-slot energy](the-critical-moment-of-ratios-of-binary-differences.md) and [the three-slot energy with independent first two slots](the-critical-cubic-moment-when-two-slots-are-independent.md), respectively. In the second experiment the missing pair is unique, and $a_2=b_2$ would force a diagonal solution.

Let $M_{k,j}$ count choices of an allowed slope and the draws in $k+1+j$ trials at that slope, with the first $k+1$ trials successful and the last $j$ unsuccessful. Thus

~~~math
           a_{k,j}=\frac{M_{k,j}}{s^{(k+1)(k+1+j)}}
                     =\sum_y q_y^{k+1}(1-q_y)^j .
~~~

The slope is summed over, with no normalization by the number of slopes.

## A sufficient estimate at one integer

Fix one integer $D\ge100$. Use only inputs satisfying

~~~math
                        p^{1/(D+1)}\lt s\lt p^{1/D}.                         \tag{1}
~~~

Suppose at unbounded bit lengths, apart from a proportion tending to zero of the primes, every input in (1) admits **some** choice of $`k\in\{2,3\}`$ and integer $g(n)\le j\le s$ with

~~~math
                 \boxed{\displaystyle
                   j M_{k,j}=o\left(s^{(k+1)(k+1+j)}\right).}          \tag{2}
~~~

Here $g(n)$ is any function tending to infinity, and the estimate is uniform over those inputs. Both choices may depend on $p,x$. For instance one could use just $k=2$ and $j=\lceil\ln\ln n\rceil$.

Then the infimum $h$ of positive log Mahler measures of algebraic units satisfies $h\ge (\ln2)/(D(D+1))$, and at **every** eligible input

~~~math
                             s>p^{1/(D(D+1))} .                        \tag{3}
~~~

The second assertion follows from the [one in sixty-eight bound](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime). For example, (2) at $D=100$ alone would give exponent $1/10100$. Proving (2) in a band is still open.

## The Abelian estimate

For arbitrary input let

~~~math
 F_k(z)=\sum_{j\ge0} a_{k,j}z^j
       =\sum_{q_y>0}\frac{q_y^{k+1}}{1-(1-q_y)z}.
~~~

The series converges at $z=1$ at each fixed input and $F_k(1)=\sum_y q_y^k$. The singular behavior below concerns a family of inputs as $s$ grows.

If $h<(\ln2)/(D(D+1))$, [choosing a power of a fixed unit](the-critical-moment-of-ratios-of-binary-differences.md#what-a-small-unit-forces) gives a positive proportion of primes at every sufficiently large bit length, each admitting an input in (1) where **both** of the following estimates hold for $k=2,3$,

~~~math
 \begin{aligned}
   N_k(L)&=\#\{y:q_y\ge1/L\}\asymp L^k &&(C\le L\le s),
   \\ N_k(L)&\ll\min(L,s)^k &&(L\ge1).
 \end{aligned}                                                        \tag{4}
~~~

Indeed the two-slot estimate holds at all the reductions, and the three-slot estimate simultaneously at [at least half of the degree-one primes](the-critical-cubic-moment-when-two-slots-are-independent.md#a-second-critical-exponent). All constants in this argument may depend on the one fixed unit.

For these inputs, uniformly for $2\le m\le s$ one has

~~~math
       F_k(1-1/m)\asymp 1+\ln m,\qquad
       F_k(1)-F_k(1-1/m)\asymp 1+\ln(s/m).                            \tag{5}
~~~

To see this, use $L=1/q_y$ for positive $q_y$. In the first sum the summand is comparable to $L^{-k}\min(1,m/L)$, and in the difference it is
$L^{-k}(L-1)/(m+L-1)$. The upper bounds follow by summing dyadic shells up to $s$ with (4), and using the total count $O(s^k)$ beyond. For lower bounds choose a fixed $B>1$ so large that $N_k(L)-N_k(L/B)\gg L^k$ for $C\le L\le s$, using the uniform upper bound for the smaller argument and interpreting $N_k(v)=0$ for $v<1$. On shells $(L/B,L]$ with $L\ge 2B$ the two sums receive contributions at least constant multiples of $\min(1,m/L)$ and $\min(1,L/m)$ respectively. Sum over a geometric progression of ratio $B$ ending at $s$ and starting at a bounded scale above $\max(C,2B)$. This gives (5), including the constant lower bounds at the ends.

## A Tauberian converse including the endpoint

To recover a coefficient we use a local estimate stronger than (5). Write

~~~math
          G_k(m)=F_k(1-1/(2m))-F_k(1-1/m).
~~~

For the same inputs,

~~~math
               G_k(m)\asymp 1\qquad (2\le m\le s).                    \tag{6}
~~~

Indeed the summand at $L=1/q_y$ is

~~~math
           L^{-k}\frac{(L-1)/(2m)}
                        {(1+(L-1)/m)(1+(L-1)/(2m))}.
~~~

For $L\ge2$ the fraction is comparable to $\min(L/m,m/L)$. This gives a summable geometric upper bound on both sides of $m$ by (4). For $1\le L<2$ the contribution is bounded. The shell ending at $m$ gives the lower bound for $m\ge\max(C,2B)$, and one fixed shell above this threshold works for all smaller $m$.

We give a converse for **any** series $F(z)=\sum_{i\ge0}a_i z^i$ with nonnegative, nonincreasing, log-convex coefficients. Suppose for an integer $s$ sufficiently large we have

~~~math
   0\lt c\le F(1-1/(2m))-F(1-1/m)\le C'
                     \qquad(2\le m\le s,\ m\text{ integral}).          \tag{7}
~~~

Then, with constants depending only on $c,C'$,

~~~math
                     \boxed{a_j\asymp 1/j\qquad(1\le j\le s).}        \tag{8}
~~~

Indeed the weights $w_i(m)=(1-1/(2m))^i-(1-1/m)^i$ are nonnegative. For $\lceil m/2\rceil\le i\le m$ they are at least $1/16$ by the mean value theorem and $(1-1/m)^m\ge1/4$. Thus $a_m\le32C'/m$. Also $w_1(2)=1/4$, so $a_1\le4C'$.

For a positive integer $A$ sufficiently large depending only on $c,C'$, let $m=Aj\le s$. Using $w_i(m)\le i/(2m)$, the terms $1\le i<j$ contribute at most $16C'/A\le c/2$. The remaining sum is at most $a_j\sum_{i\ge0} w_i(m)=m a_j$. This proves $a_j\ge c/(2Aj)$ through $j=\lfloor s/A\rfloor$.

To reach $s$, put $l=\lfloor s/(2A)\rfloor$. The quotient $a_{2l}/a_l$ is bounded below by a fixed positive constant, using the lower and upper estimates already proved. Log-convexity gives

~~~math
              a_j\ge a_{2l}(a_{2l}/a_l)^{(j-2l)/l}
                        \qquad(2l\le j\le s).
~~~

Indeed the consecutive quotients are nondecreasing wherever defined, and positivity propagates to the right from the two positive terms at $2l-1,2l$. Since $s/l$ is bounded in terms of $A$, this proves (8).

Our coefficients satisfy these hypotheses by Cauchy–Schwarz applied to the nonnegative mixture of powers $(1-q_y)^i$. Hence (6) forces (8) at both orders on the **same inputs**, contradicting (2). This proves the stated implication. It even allows $g(n)=1$ in (2).

There are two distinct estimates in the argument. The logarithmic growth in (5) comes from averaging the counts. The lower bound in (6) needs information at the scale of $m$, provided here by counting the linear and quadratic relations. Once (6) holds, the Tauberian step (7)–(8) uses only positivity, monotonicity and log-convexity.
## A prediction for the next trial with leading constant one

Take a uniform history counted by $M_{k,j}$ and run one more trial at its slope. The probability of success is the rational number

~~~math
            r_{k,j}=1-\frac{M_{k,j+1}}{s^{k+1}M_{k,j}}
                   =1-\frac{a_{k,j+1}}{a_{k,j}} .
~~~

On the inputs forced by $h<(\ln2)/(D(D+1))$, at **each** order $k=2,3$ and every integer $m$ sufficiently large with $m^3\le s$, there exists $m\le j<m^3$ with

~~~math
                      |j r_{k,j}-1|\ll 1/\ln m .                      \tag{9}
~~~

This removes the implicit constants from the leading term of (8). The two indices may differ.

Suppress $k$. Log-convexity makes $r_j$ nonincreasing. The comparison $a_{\lfloor j/2\rfloor}/a_j\ll1$ from (8) bounds $r_j\ll1/j$, by writing that ratio as a product of at least $j/2$ factors each at least $1/(1-r_j)$. Hence for $m\le u<v\le m^3$ we have

~~~math
            \sum_{j=u}^{v-1}r_j=\ln(a_u/a_v)+O(1/u)
                              =\ln(v/u)+O(1).
~~~

Use weights $1/j$ on $j r_j$. On each of $[m,m^2)$ and $[m^2,m^3)$ the weighted mean is $1+O(1/\ln m)$. There is an index in the first interval at or below $1+C/\ln m$ and one in the second at or above $1-C/\ln m$. Upward steps satisfy $(j+1)r_{j+1}-j r_j\le r_j\ll 1/m$. The first upward crossing of the lower endpoint, if needed, proves (9).

For instance take $m=\lceil\ln n\rceil$. The band (1) gives $m^3\le s$ eventually. Excluding a positive $M_{k,j}$ with $|j r_{k,j}-1|\le 1/\sqrt{\ln m}$ throughout this short range, at even one of the two orders per input under the same prime quantifiers, implies (3). The window absorbs the fixed-unit constant for large $n$. The argument establishes the prediction under the small-unit hypothesis. It does not exclude it.
