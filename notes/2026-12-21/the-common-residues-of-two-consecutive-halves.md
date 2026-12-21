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
