# The common residues of two consecutive halves

## Two counts in the same cyclic group

Here is a convergence question using only integer matrices and addition in prime cycles. One of the two series below converges unconditionally. Convergence of the other would give an absolute positive exponential rate for ordinary binary subset sums.

At $n=2^j$ use primes $p$ of bit length $(2n)^2$ and multipliers $x$ of order at least $(2n)^2$. Write $[a]=\sum_i a_ix^i\bmod p$ starting with position zero.

1. List the rows $a\in[-8,8]^{2n}\cap\mathbb Z^{2n}$ with $[a]=0$. For each subset take an integer basis matrix $A$ of its integer span, of rank $r$. Minimize $2^{2n-r}\det(AA^{\mathsf T})$ over all subsets and inputs, using one for the empty determinant. Break ties by greatest rank. Use any remaining minimizer.
2. Write $V$ for the rational row span of $A$. In dimension $n$ take the orthogonal projection $P$ off the subspace of $a$ with both $(a,0)$ and $(0,a)$ in $V$. Put $`s=\mathop{\mathrm{rank}}P`$.
3. In the selected prime cycle form

~~~math
 \begin{aligned}
 T &=\{[a]: a\in[-63,63]^n\cap\mathbb Z^n,
                       \ \|Pa\|_2^2\le 40000^2 s\},
 \\ U &=T+x^n T,\qquad I=|T\cap x^n T| .
 \end{aligned}
~~~

All projection tests are rational. The number $I$ is exactly the number of ways to write zero as a sum of one element from each of the two sets, because $T=-T$. Multiple words for one residue count only once. Use subscripts $j$ when varying $n=2^j$. Ignore any fixed number of initial terms.

**Theorem.** For every choice at ties,

~~~math
           \boxed{\displaystyle
        \sum_j\frac{\ln(|U_j+U_j|/|U_j|)}{\ln |U_j|}<\infty .}         \tag{1}
~~~

The following assertion is equivalent to the ordinary binary growth problem,

~~~math
           \boxed{\displaystyle
                        \sum_j\frac{\ln I_j}{\ln |U_j|}<\infty .}     \tag{2}
~~~

Explicitly, (2) holds if and only if there exists $c>0$ such that for all sufficiently large primes $p$, writing $m=\lceil\log_2p\rceil$, every $x$ of order at least $m$ gives at least $e^{cm}$ distinct sums of subsets of $1,x,\ldots,x^{m-1}$. Using the larger prime bit length for the test does not change this conclusion.

The distinction in (1) and (2) is between adding two copies of the full set and counting common values of the two consecutive halves. For instance it would suffice to bound $\ln I_j$ by a constant times $1+\ln(|U_j+U_j|/|U_j|)$ at all large $j$. We do not have this bound.

## Cost and dimension at the chosen input

Use the [fitting minimum](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#a-bound-with-the-actual-error-in-the-minimum) $t_m$ at width $m$, and denote a minimizing degree at $2n$ by $D=D_{2n}$. Put $u=\ln\sqrt2$. The [eight-word comparison (5)–(6)](the-full-fitting-lattice-at-twice-the-minimum.md#an-integer-experiment-with-a-summable-relative-error) says that at our choice the row lattice $M$ is a greatest-rank minimizing sublattice of the modular kernel for the cost

~~~math
                    C=\ln\det M+uk,\qquad k=2n-r,
~~~

and that

~~~math
       2nt_{2n}+(u-t_{2n})k\le C\le2nt_{2n}+(u-t_{2n})D .
~~~

Consequently $k\le D$ and $\ln\det M=2nt_{2n}+O(D)$. The lattice $M$ is saturated in $\mathbb Z^{2n}$. Indeed it is saturated in the kernel by minimality, and its determinant is at most $\exp(2nu)<p$, so its index in its ambient saturation cannot be $p$.

Let $N$ consist of the integral $a$ with $(a,0),(0,a)\in M$. It is saturated, and $P$ projects off its span, of codimension $s\le2k$. We will need the estimate

~~~math
                \ln\det N\le 4nt_{2n}-3nt_{3n}+O(D).                \tag{3}
~~~

Place two copies of $M$ in $3n$ positions, one shifted by $n$. Their intersection is exactly $N$ on the middle block. Their sum $B$ consists of modular relations and has codimension $2k-s$. The determinant inequality
$\det N\det B\le(\det M)^2$
follows by projecting away the intersection and bounding the volume of a joined basis by the product of its two volumes. Now use the lower bound at the **same prime** at width $3n$, where $p>2^{3n-1}$ and the order is at least $3n$. By [the universal cost bound (5)](the-full-fitting-lattice-at-twice-the-minimum.md#an-integer-experiment-with-a-summable-relative-error), $\ln\det B+u(2k-s)\ge3nt_{3n}$. This proves (3).

## What is lost on joining the two halves

For any saturated sublattice of codimension $b$ and determinant $d$ in an integer kernel, words projecting off its span into a ball of radius $C_0\sqrt b$ give at most $d\exp(O_{C_0}(b))$ distinct readings. Indeed the projected integer lattice has determinant $1/d$ by basis completion. Equal projections imply equal readings by saturation. Take $b$ independent projected coordinates. A centered fundamental parallelepiped of their sublattice has radius at most $\sqrt b/2$ by orthogonal contraction. Translate it by the projected points in each coset separately. Comparing volume with the enlarged ball and summing over the index gives the claimed bound, since the volume of the ball of radius $(C_0+1)\sqrt b$ is at most $\exp(O_{C_0}(b))$. The rank-zero case is immediate.

Apply this first to $N$ and then to $M$. As $N\oplus N\subseteq M$, the squared projection off $M$ is bounded by the sum of the two squared projections off $N$. Thus

~~~math
             \ln |T+T|\le\ln\det N+O(D),\qquad
             \ln |U+U|\le 2nt_{2n}+O(D).                            \tag{4}
~~~

For lower bounds we use the [simultaneous matrix estimate (1)–(2)](a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#a-finite-statistic-and-its-change-on-doubling-the-length) at this input. Among at least $e^{2nt_{2n}}$ distinct readings on $2n$ positions there are representatives with digits in $[-32,31]$ and average sum of the two squared projection norms at most $2\cdot3000^2 s$, by taking the trace against $P\oplus P$. At least half therefore have both projections in the required range. This also holds when $s=0$ by direct inspection. Consequently

~~~math
                  2nt_{2n}-\ln2\le\ln|U|\le 2nt_{2n}+O(D).           \tag{5}
~~~

At width $n$ the same argument gives a set $T_0$ of at least $\tfrac12 e^{nt_n}$ readings with digits in $[-32,31]$ and projection norm at most $20000\sqrt s$. Thus $T_0\subseteq T$ and $T_0-T_0\subseteq T$.

Some value of $a+x^n b$ on $T_0\times T_0$ has at least $|T_0|^2/|U|$ representations. Subtract one fixed representation from all the others and itself. The first differences are distinct members of $T\cap x^n T$. In the other direction, fix one representation $a+x^n b$ for each value in $U$. Adding a common residue $v$ to $a$ and subtracting it from $x^n b$ gives an injection

~~~math
           U\times(T\cap x^n T)\ \longrightarrow
                      \ (T+T)\times x^n(T+T).
~~~

Indeed summing the two entries recovers the chosen value, hence its fixed representation and then $v$. These two arguments give

~~~math
                 |T_0|^2\le I |U|\le |T+T|^2 .
~~~

By (3)–(5) this proves the local comparison

~~~math
 \boxed{\displaystyle
    2n(t_n-t_{2n})-O(D)\le\ln I
                       \le 6n(t_{2n}-t_{3n})+O(D).}                 \tag{6}
~~~

The use of the middle block of three copies in (3) is what estimates the upper bound by the next decrease of $t$.

## The two series

Write $d(n)=\ln(t_n/t_{2n})\ge0$. The [dyadic estimates (9)–(11)](a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#transfer-of-the-series-on-dyadic-scales) give $d(n)=O(1)$ and

~~~math
             \sum_{j}\frac{D_{2n}}{nt_{2n}}<\infty,\qquad n=2^j.
~~~

Indeed $D_m/(mt_m)\ll d(m)$ if $t_m$ has positive limit and $D_m/(mt_m)\ll t_m^{1/3}d(m)/\ln(1/t_m)$ otherwise. In the latter case sum the differences $t_m^{1/3}-t_{2m}^{1/3}$. Also $mt_m\gg m^{1/4}$ for large $m$, as in the [matrix extraction](a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#distinct-representatives-with-a-simultaneous-matrix-bound). Thus (4)–(5) prove (1) and $\sum_j1/\ln|U_j|<\infty$.

Since $t_m$ is nonincreasing, (5)–(6) imply

~~~math
     c_1 d(n)-O\left(\frac{D}{nt_{2n}}\right)
           \le \frac{\ln I}{\ln|U|}
           \le c_2 d(2n)+O\left(\frac{D}{nt_{2n}}\right)
~~~

for absolute $c_1,c_2>0$. This proves (2) equivalent to convergence of $\sum_j d(2^j)$, hence by telescoping to $\inf_m t_m>0$. The [binary equivalence](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#passing-to-ordinary-subset-counts) finishes the proof. All coefficients of (2) are nonnegative, so boundedness of the corresponding power series as its argument tends to one from below gives the same test.

## A lower bound on each interval of rates if the gap fails

The following local alternative strengthens the convergence test. It uses the measured rate and the common residues alone. Put

~~~math
         v_j=\frac{\ln |U_j|}{2^{j+1}},\qquad
         a_j=\frac{\ln I_j}{\ln |U_j|},\qquad
         F_b(y)=\sum_{y\lt v_j\le by} a_j\quad(b>2).
~~~

If there is a positive gap, $F_b(y)$ vanishes for all sufficiently small $y$. If there is no gap, for each fixed $b>2$,

~~~math
 \boxed{\displaystyle
       \ln(b/2)\le\liminf_{y\downarrow0} F_b(y)
              \le\limsup_{y\downarrow0} F_b(y)\le 3\ln(2b).}          \tag{7}
~~~

Thus even $\liminf_{y\downarrow0} F_4(y)<\ln2$ would suffice for the positive conclusion. In particular the task is to obtain a strict deficit on a sequence of intervals. Each interval then uses all indices whose measured rate lies in it, with no known finite cutoff on the indices to check.

To prove this write $q_j=t_{2^{j+1}}$ and $\epsilon_j=D_{2n}/(nt_{2n})$ with $n=2^j$. Then $v_j/q_j=1+O(\epsilon_j)$ by (5), and $\sum\epsilon_j<\infty$. By (6), bounding $t_{3n}$ below by $t_{4n}$ and using the bounded ratios proved above, we have

~~~math
        q_{j-1}/q_j-1-O(\epsilon_j)\le a_j
                    \le3(1-q_{j+1}/q_j)+O(\epsilon_j).               \tag{8}
~~~

If $q_j$ has positive limit, the assertion is immediate. Suppose $q_j\to0$. Put $z_j=\ln(1/q_j)$, a nondecreasing sequence tending to infinity. Then

~~~math
                    z_j-z_{j-1}\le\ln2+o(1).
~~~

Indeed the minimizer of degree $D$ at $2n$ also fits at $n$ eventually since $D/n=o(1)$. Its log volume is nondecreasing in the number of shifts, so $t_n/t_{2n}\le (2n-D)/(n-D)$. Also $\ln(1/v_j)=z_j+o(1)$, although the observed rates need not be monotone.

Put $R=\ln(1/(by))$ and $l=\ln b$. For any sufficiently small fixed $\delta>0$ all indices with $z_j\in[R+\delta,R+l-\delta]$ are included for large $R$. These form a nonempty consecutive block because $l-2\delta>\ln2$. The sum of $z_j-z_{j-1}$ on it is at least $l-2\delta-\ln2-o(1)$, since the preceding point lies below its lower endpoint and the last point is within $\ln2+o(1)$ of its upper endpoint. Conversely all contributing indices belong to the block with $z_j\in[R-\delta,R+l+\delta]$. The sum of $z_{j+1}-z_j$ on this larger block is at most $l+2\delta+\ln2+o(1)$. Apply (8) with $e^u-1\ge u\ge1-e^{-u}$ for $u\ge0$. The error on either block tends to zero by summability. Letting $\delta$ decrease to zero proves (7).

## The Abel average in the logarithm of the rate

For $0<s\le1$ consider

~~~math
                         B(s)=s\sum_j a_j v_j^s .
~~~

This series converges for every such $s$. It tends to zero when there is a gap, by (2). If the gap fails, it satisfies

~~~math
 \boxed{\displaystyle
                  1\le\liminf_{s\downarrow0}B(s)
                     \le\limsup_{s\downarrow0}B(s)\le3 .}            \tag{9}
~~~

Indeed $a_j=O(1)$ and replacing $v_j$ by $q_j$ costs $O(s^2\sum_j\epsilon_j)$ after omitting fixed initial indices. Multiply (8) by $s q_j^s$ and use concavity of $x^s$ to get

~~~math
       q_{j-1}^s-q_j^s-O(s\epsilon_j)
          \le s a_j q_j^s
          \le 3(q_j^s-q_{j+1}^s)+O(s\epsilon_j).
~~~

Both differences telescope. In the vanishing case each telescoping sum from a fixed starting point tends to one as $s\downarrow0$. This proves (9). The averaging kernel here is $s e^{-s\ln(1/v_j)}$. The interval bound (7) also controls concentration in the variable being averaged, even arbitrarily far along its tail. Proving a value below the lower threshold in (7) or (9) remains open.
