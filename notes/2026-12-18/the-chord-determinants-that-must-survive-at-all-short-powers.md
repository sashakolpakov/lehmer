# The chord determinants that must survive at all short powers

There are two ways a hypothetical unit of very small positive log measure can meet the determinant lower bound. Either the original determinant is larger than the basic estimate, or large clusters of root directions must persist **at every power up to a growing cutoff**. The conclusion includes the powers at which different conjugates coincide.

## Statement on one cycle size

Let $Q$ be the minimal polynomial of a nontorsion algebraic unit, of degree $d$, and put $H=\ln M(Q)$. Suppose $H$ is sufficiently small. Use
~~~math
        U=H^{-1/3},\qquad L=\ln(1/H),\qquad
        Q_{[q]}(T)=\prod_{Q(\alpha)=0}(T-\alpha^q).
~~~
Always keep all $d$ roots with multiplicity. Write $Z_q$ for [the chord determinant (3b)](one-chord-product-on-a-cycle-from-integer-counts-of-root-directions.md#summing-all-subsets-in-a-single-determinant) of $Q_{[q]}$ on the cycle of size $2d$, and put
~~~math
                 B_q=1+\frac{\ln Z_q}{d}.
~~~
For the root directions of $Q_{[q]}$ take the [binary arc tree](a-stopping-rule-for-binary-arc-counts-of-the-root-directions.md#the-finite-calculation) with cap $b=Ad$ for the absolute integer $A$ there. Stop at the first arc $I$ with count $m_I>b|I|/2$ and omit empty arcs. Put
~~~math
         C_q=\frac1d\min_{\tau}\sum_{\rm leaves\ I}m_I^2 .
~~~
This statistic is computed by bisections and integer counts alone. For $qH\le1$ one has $1\le C_q\ll B_q$ by (2)–(3) of that note.

**Theorem.** For every integer $q\ge1$,
~~~math
           \boxed{\displaystyle
           U\ll \frac{\ln(2q)}{L} B_1+C_q .}                           \tag{1}
~~~
More precisely there is an integer $J=\frac23\log_2(1/H)+O(\ln L)$ for which
~~~math
              UL\ll B_1+\sum_{j=0}^J\ \min_{1\le q\le2^j} C_q .        \tag{2}
~~~
All powers in (2) have $qH=o(1)$. The minimum can choose a different exponent at each scale. Its range includes composite integers and there is no exceptional set.

In particular, if $B_1\le M U$ for a fixed $M\ge1$, there is an absolute $c>0$ such that throughout
~~~math
           1\le q\le H^{-c/M}
       \quad\Longrightarrow\quad
           B_q\gg C_q\gg H^{-1/3}.                                   \tag{3}
~~~
The constants in the conclusion are absolute for $H$ sufficiently small in terms of $M$. For instance $C_q$ is the mean size of the leaf containing a uniformly chosen root at the minimizing cut. Under this hypothesis that mean stays large even though the individual height bound for a degree-preserving power would give just $(qH)^{-1/3}$ for $B_q$. In the opposite direction, **any** power with $C_q\le c_0 U$ for a sufficiently small absolute $c_0$ forces
~~~math
                      B_1\gg U\frac{L}{\ln(2q)} .                     \tag{4}
~~~
For bounded $q$ this gains a full factor $L$ over the general bound. We do not know that such a power must occur.

## Transferring clusters between two circles

We first prove a counting inequality for arbitrary $d$ labeled points on the circle. It applies to repetitions. Use a base cap $b=Ad$ and a finer cap $b'\ge b$ at the same cut. Denote the two sums of squared count differences at split nodes by $T_b,T_{b'}$ and the sum of squares of the base leaf sizes by $S_b$.

After applying multiplication by $q$ modulo one to the points, use a new tree of cap $b$ with any cut. Suppose there are disjoint groups of point labels, each group of size $m$ mapping into some arc of length at most $m/(8b)$. The sum of $m^2$ over these groups is at most four times the sum of squares of the new leaf sizes. In fact choose a dyadic length $h$ with $m/(8b)<h\le m/(4b)$. At most two intervals of this length meet a given group on its containing arc. At least $m/2$ of its points lie in one such interval. This is more than $bh/2$, so these points lie in one leaf, possibly a stopped ancestor. Assign the group to that leaf. For all groups assigned to one leaf their sizes sum to at most twice the leaf count by disjointness of labels. Squaring proves the assertion. It applies in particular to a cut attaining $C_q$.

For each base leaf $I$, consider all its dyadic descendants $J'$ at relative depth $r\ge0$, whether the finer tree splits them or not. Write
~~~math
              M_r=\sum_I\sum_{J'\subseteq I,\ |J'|=2^{-r}|I|}
                              m_{J'}^2 .
~~~
The image of $J'$ is covered by projecting an interval of length
~~~math
                 q2^{-r}|I| < 2q2^{-r}m_I/b .
~~~
When $m_{J'}\ge16q2^{-r}m_I$ and $m_{J'}>0$ the group meets the previous criterion. For the other groups inside $I$ use $\sum_{J'}m_{J'}=m_I$. We have proved the simultaneous bound
~~~math
              M_r\le4d C_q+16q2^{-r}S_b\qquad(q\ge1).                 \tag{5}
~~~
For powers of ordinary points, use the same definition of $C_q$ as for the root directions.

## Summing the deeper levels

Put $R=\lceil\log_2(b'/b)\rceil$. At depth $r$ the extra squared differences cost at most $M_r$. They also cost at most $(b'/b)2^{-r}S_b$, since a split descendant has $m_{J'}\le b'|J'|/2\le (b'/b)2^{-r}m_I$. Thus the part with $r>R$ costs at most $S_b$. For $r\le R$ take the best $q\le2^{\lfloor r/2\rfloor}$ in (5). The second term sums to $O(S_b)$. This proves
~~~math
        T_{b'}\ll T_b+S_b+
              d\sum_{j=0}^{\lfloor R/2\rfloor}
                                 \min_{1\le q\le 2^j} C_q.            \tag{6}
~~~
Alternatively for a fixed positive integer $q$, take $M_r\le S_b$ below $\lceil\log_2 q\rceil$ and (5) from there on. Then
~~~math
             T_{b'}\ll T_b+\ln(2q)S_b+d(1+R) C_q .                    \tag{7}
~~~
These inequalities are independent of the polynomial. They even allow any maps of the point labels induced by circle maps of Lipschitz constant at most $q$ in place of integer powers, since only the image lengths entered (5).

Return to the unit and take
~~~math
         n=\lfloor c_1 d H^{-4/3}L\rfloor,\qquad b'=n+d .
~~~
For sufficiently small fixed $c_1>0$, the [fourth-root determinant theorem (2)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives $E_Q(n)\gg dUL$. Indeed $d+D_Q(n)\gg c_1^{1/4}dUL$ while $nH\le c_1dUL$. By [the per-cut bound (2)](a-stopping-rule-for-binary-arc-counts-of-the-root-directions.md#the-finite-calculation) we have $T_{b'}\gg dUL$ at every cut. Choose the original cut minimizing $T_b$. Then $T_b+S_b\ll dB_1$ by the same theorem. Use (6) with $J=\lfloor R/2\rfloor$ and (7) with $1+R\ll L$ to prove (2) and (1). Choosing $c$ small enough in (3) absorbs the first term of (1), and choosing $c_0$ small enough gives (4).

### What an upper estimate would have to control

If $H$ tends to zero, the bound $B_1=O(U)$ may fail. Without that assumption, (2) still rules out the simultaneous estimates
~~~math
 B_1=o(UL),\qquad
          \sum_{j=0}^J\min_{1\le q\le2^j} C_q=o(UL).
~~~
For example, to obtain a contradiction when $B_1=o(UL)$, it suffices to find one $q$ with $C_q=o(U)$ and $\ln(2q)=o(UL/B_1)$ by (1). Controlling the original determinant or finding these small cluster counts for actual algebraic conjugates is the outstanding step.
