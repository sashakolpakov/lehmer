# The cost increment at any prefix of the original orbit

## Adding gains at separated lengths

Take the orbit $`y_i=T^{i-1}y`$ of a nonzero element under an automorphism of an abelian group. This includes $1,x,x^2,\ldots$ for any nonzero field element $x$. Fix $n$ and let $R$ be the largest number of positions in $`[n]=\{1,\ldots,n\}`$ on which all binary sums are distinct. Put $v=\ln\sqrt2$. For $J\subseteq[n]$ set

~~~math
 \Lambda_J=\{a\in\mathbb Z^J:\sum_{i\in J}a_i y_i=0\},\qquad
 B(J)=\min_{M\subseteq\Lambda_J}
       \big(\ln\det M+v(|J|-\mathop{\mathrm{rank}}M)\big).
~~~

The minimum is over sublattices with Euclidean covolume in their span and $\det0=1$. Write $M(J)$ for the minimizer of greatest rank. On the first $w$ sites denote the cost by $B(w)$ and the codimension of $M([w])$ by $k(w)$. For $w\lt n$ let $`D_w=B(\min(2w,n))-B(w)`$.

**Theorem.** With absolute constants,

~~~math
 \boxed{\displaystyle
 \sum_{\substack{2^{14}R\le w\lt n,\ w\text{ a power of two}
                  \\ D_w\ge 2048\sqrt{R\,k(w/8)}}}D_w\ll R.}            \tag{1}
~~~

For one interval of lengths the [dual sampling bound (9)](../2026-12-19/a-linear-error-on-the-initial-block-by-dual-sampling.md#comparing-every-longer-initial-block) already gives $`D_w\ll R`$. The estimate (1) charges many intervals to the same budget. In particular,

~~~math
 B(n)\ll R+\sqrt R\sum_{\substack{2^{14}R\le w\lt n\\w\text{ a power of two}}}
                                          \sqrt{k(w/8)} .             \tag{2}
~~~

Indeed the cost up to the first such width, or the entire word if shorter, is $O(R)$ by the empty lattice trial. Thus if $k(m)\le C R/(1+\ln(m/R))^{2+\epsilon}$ for $R\le m\le n$, then $`R\gg_{C,\epsilon}B(n)`$. The same conclusion follows if the bound holds at the tested scales except on a bounded number of them, by the one-interval estimate. As usual $B(n)$ is comparable both to the log number of distinct sums and to the negative log probability of agreement of two independent fair sums, by the [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md).

## Endpoint projections

We use the [lattice comparisons](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#lattice-comparisons). Padding into a larger set takes the minimizing lattice into the new one, also after any common shift. The cost is increasing and submodular, so the successive increments in $B(w)$ are nonnegative and nonincreasing. If $`P_J`$ projects off the span of $M(J)$, deleting $i\in J$ decreases cost by at least $`v(P_J)_{ii}`$. Also, the [binary shattering inequality (4)](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#a-weighted-bound) gives

~~~math
          B(J)\le48 R\big(1+\ln(1+|J|/R)\big).                     \tag{3}
~~~

In particular $k(w)\le2048R$. Take $k(w)$ standard basis vectors whose projections form a basis of the image of $`P_{[w]}`$. On their positions the minimizing lattice is zero by padding, so the cost is $vk(w)$. Apply (3) and use $48(1+\ln2049)\lt 2048v$ and the decrease of $(1+\ln(1+s))/s$.

Write $`P_l=P_{[l]}`$ and $`p_l=(P_l)_{ll}`$. The numbers $`p_l`$ are nonincreasing. Indeed the maximum ratio of the squared last coordinate to squared norm in the perpendicular space cannot increase when the word is extended on the left, by restriction to the shorter interval. Use zero for a zero space. If $k(l)=k(l-1)$, then

~~~math
           B(l)-B(l-1)=-\tfrac12\ln(1-p_l).                           \tag{4}
~~~

In fact the rank increases by one, the last coordinate is used, and its kernel in the new lattice is the old lattice by padding and primitivity. The coordinate quotient has length $`g/\sqrt{1-p_l}`$ for an integer $g\ge1$. By minimality this length is at most $e^v\lt 2$, giving $g=1$ and (4).

Fix a power of two $w\ge2^{14}R$ below $n$. Throughout $[3w/4,w]$ the minimizing lattices are nonzero by the bound on $k$. Together the two paddings at opposite ends span at least one more dimension than the original lattice, by the highest nonzero position. Hence $k$ is nonincreasing here and some $3w/4\lt l\le w$ has $k(l)=k(l-1)$. Its increment is at least $`D_w/w`$ by concavity. Using (4) and $1-e^{-2x}\ge x$ for $0\le x\le v$ gives

~~~math
                         p_{3w/4}\ge D_w/w .                         \tag{5}
~~~

## The contribution of earlier sites

Suppose $`D_w>0`$, set $s=w/4$ and let $w/4\lt i\le w/2$. Use $l=i+s$ and define the vector on $[i]$

~~~math
                z_i(j)=\frac{(P_l)_{l,j+s}}{\sqrt{p_l}} .
~~~

It has squared norm at most one and $`z_i(i)^2=p_l\ge D_w/w`$. By padding with $s$ initial zeros, its restriction to any $J\subseteq[i]$ is perpendicular to $M(J)$.

For every $1\le j\le w/8$ we have the bound

~~~math
           \boxed{\displaystyle
            \sum_{w/4\lt i\le w/2} z_i(j)^2\le\frac{8 k(w/8)}{D_w}.}   \tag{6}
~~~

Indeed write $a=j+s$. By padding the previous lattice, the perpendicular space at length $l$ lies in the direct sum of that at length $l-1$ and the last coordinate line. Thus $`\mathop{\mathrm{diag}}(P_{l-1},1)-P_l`$ is positive semidefinite. Its minor on $a,l$ gives

~~~math
             (P_l)_{la}^2\le(1-p_l)((P_{l-1})_{aa}-(P_l)_{aa})
                  \le (P_{l-1})_{aa}-(P_l)_{aa}.
~~~

Summing telescopes to at most $`(P_{w/2})_{aa}`$. The position $a$ can occur at every offset in a subinterval of length $w/8$ inside $[w/2]$. Each restriction bounds this diagonal entry by the diagonal entry at that offset in $`P_{w/8}`$. Averaging gives at most $8 k(w/8)/w$, by the trace. Divide by the lower bound (5) to get (6). The initial shift $s$ in these tests puts every earlier site in the interior where this averaging is possible.

## One sample for all selected lengths

Let $K=2^{16}$. If the sum in (1) exceeds $8KR$, one parity of $`\log_2 w`$ contributes more than $4KR$. Keep just those widths of this parity counted in (1) with positive $`D_w`$. The intervals $(w/4,w/2]$ are disjoint. All earlier intervals end by $w/8$.

Sample sites independently with probability $`q_w\le D_w/w`$ throughout each retained interval and zero elsewhere. Choose the probabilities to have total mean $S=KR$, possible since the sum of the available means is greater than $KR$. Write $q(j)$ for the probability at site $j$, and $`J_i`$ for the sampled sites through $i$.

Conditional on sampling $i$ in the interval for $w$, the cost increment from this site is at least

~~~math
       v\,\frac{D_w/w}{D_w/w+\sum_{j\in J_{i-1}}z_i(j)^2} .
~~~

This follows from the deletion bound by testing the projection with the restriction of $`z_i`$. For the denominator sum, sites in the current interval cost at most $`q_w\le D_w/w`$ in expectation. By (6) the contribution of all earlier intervals, averaged over $i$ in the current one, is bounded by

~~~math
       \frac4w\sum_{j\le w/8}q(j)\frac{8k(w/8)}{D_w}
           \le \frac{32 S k(w/8)}{wD_w}\le\frac{D_w}w .
~~~

The last inequality uses the cutoff in (1). Jensen over the earlier samples and the uniform index in the interval gives a conditional mean increment at least $v/3$. Summing with the inclusion probabilities yields $`\mathbb E B(J_n)\ge v S/3`$. This contradicts (3) by Jensen, since $vK/3>48(1+\ln(1+K))$. This proves (1).

## How many global minima can have few independent positions

Let $U(m)$ be the minimum of $B(m)$ over nontorsion algebraic units, and write $`U_j=U(2^j)`$, $`b_j=2^{-j}U_j`$. At $n=2^j$ take any attaining unit, or use any attaining multiplier in the [single prime experiment](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima), which uses bit length $10n^2$, order at least $10n^2$ and the same cost at width $n$. In both cases the cost at $2n$ of the same orbit is at least $U(2n)$. Let $`R_j`$ be the smallest $R$ over the allowed choices at $j$.

There is an absolute $`C_0`$ such that for all sufficiently large $j$ and integers $a\ge0$,

~~~math
     1\le\frac{U_{j+a}}{U_j}
            \le1+C_0(2^a-1)\frac{R_j}{U_j}.                          \tag{7}
~~~

For an individual orbit $B(n)-B(\lceil n/2\rceil)\ll R$ by the dual sampling bound (9) linked above when $\lceil n/2\rceil\ge8192R$. Indeed take threshold $v+\frac12\ln(n/\lceil n/2\rceil)$ and use the minimizer at $v$ as a trial, costing at most $\frac12 k(\lceil n/2\rceil)\ln2$ extra. For smaller half lengths the empty lattice suffices. By concavity on the orbit this bounds $B(2n)-B(n)$ by $O(R)$ as well, using $R$ at length $n$. Consequently $`U(2n)-U(n)\le C_0R_j`$. The minimum of increasing concave profiles is increasing and concave, using linear interpolation of each profile before taking the infimum. This proves (7) without extending the prime comparison beyond $2n$.

For an explicit count fix a sufficiently large $`j_0`$. Choose $Q>0$, an integer $a\ge1$ and $`J\ge j_0`$, with $`\eta=C_0 2^{a-1}/Q\lt 1`$. Form the union

~~~math
       E=\bigcup_{\substack{j_0\le j\le J\\ R_j\le U_j/Q}}
                             \{j,j+1,\ldots,j+a-1\}.
~~~

Then

~~~math
       \boxed{\displaystyle
           |E|\le\frac{3\ln(J+a)-3\ln\ln(J+a)+O(1)}
                              {\ln 2-\ln(1+\eta)} .}                 \tag{8}
~~~

Indeed the same concavity gives $`U_{j+h+1}-U_{j+h}\le2^h C_0R_j`$. Thus $`b_{i+1}/b_i\le(1+\eta)/2`$ at **every** $i\in E$. These ratios are at most one elsewhere. A positive-rank lattice at a native minimum at width $m$ requires a unit of degree below $m$ and pays at least its log Mahler measure per rank by Jensen on an echelon basis. The zero lattice pays $vm$. Consequently the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) gives $`b_i\gg(\ln i/i)^3`$ for large $i$. Sum $`\ln(b_i/b_{i+1})`$ from $`j_0`$ through $J+a-1$ to obtain (8).

In particular for sufficiently large fixed $Q$ the bound $`R\gg U_j`$ holds at every choice of minimizer outside $O(\ln J)$ indices through $J$. For growing $Q$ one may count the entire union of the next $`\lfloor\tfrac12\log_2 Q\rfloor`$ indices, starting at each exception, with leading coefficient $3/\ln 2+o(1)$ in front of $\ln(J+a)$. Along any sequence with $`R_j=o(U_j)`$, (7) gives $`b_{j+a}/b_j\sim 2^{-a}`$ even for varying $a$ with $`2^a R_j=o(U_j)`$.

### All integer lengths

For the algebraic minimum the same argument controls exceptions at all integer lengths, with a harmonic weight. Let $r(m)$ be the least dissociated size among minimizers at length $m$, and take $`Q>C_1`$ for an absolute constant $`C_1`$. Then

~~~math
     \sum_{\substack{m\le N\\r(m)\le U(m)/Q}}\frac1m
      \le\frac{3\ln\ln N-3\ln\ln\ln N+O(1)}{1-C_1/Q}.                 \tag{9}
~~~

Indeed the same comparison with the half length and concavity on a minimizing orbit give $`U(m+1)-U(m)\le C_1r(m)/m`$, enlarging $`C_1`$ for small $m$. At each exception the drop in $\ln(U(m)/m)$ from $m$ to $m+1$ is at least

~~~math
      \ln(1+1/m)-\ln(1+C_1/(mQ))
                 \ge (1-C_1/Q)/m-1/(2m^2).
~~~

All drops are nonnegative. Summing and using the same degree estimate at $N+1$ gives (9).

These bounds leave open whether $R\gg B(n)$ for every eligible prime orbit. The estimate at the global minima also allows the rates $`b_j`$ themselves to tend to zero.
