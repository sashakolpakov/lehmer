# Two terms per column and cycles after reducing the positions

## A rank over the rationals without a stride condition

Assume failure of uniform exponential growth. Use [the signed list and its center](the-rank-of-projections-with-several-moving-powers-in-each-entry.md#two-finite-rank-bounds) at any retained minimizing pair $(p,x)$, with bit length $n$, full binary log count $S=ns$, and fixed return parameter $0\lt t\lt 1$. Thus $J$ concatenates the two equal-sum lists, $A$ is their center of size $(t+o(1))n$, and

~~~math
           U(I)=\sum_{l\in J:\ l\in I}\{-x^l,0,x^l\},
              \qquad U=U([0,n)).
~~~

Repetitions count. All intervals of positions use integer sites.

Let $P(T)$ be an $r$ by $m$ Laurent polynomial matrix over the rationals with columns $`P_j(T)`$. Each column has at most **two monomials in total**, counting contributions in different rows separately. Fix the matrix sizes, a finite set of allowed rational coefficients and a bound $Cn$ on the absolute exponents. For arbitrary intervals $`I_j\subseteq[0,n)`$, with probability tending to one,

~~~math
 \boxed{\displaystyle
   \ln\left|P(x)\left(\prod_{j=1}^m U(I_j)\right)\right|
       = s\dim_{\mathbb Q}\mathop{\mathrm{span}}
           \{T^lP_j(T): l\in A\cap I_j,\ 1\le j\le m\}+o(S).}        \tag{1}
~~~

This holds simultaneously, even when the exponents and intervals are chosen after seeing the lists. In particular it applies to arbitrary weighted graph incidence matrices with one shift at each end of each edge. The [growing stride hypothesis of (12)](the-rank-of-projections-with-several-moving-powers-in-each-entry.md#a-rational-rank-using-just-the-positions) is unnecessary for these columns.

There is also a [finite quotient version](#reduction-at-almost-every-period). For $t=1/2$ and the choice of lengths in [the observable path test (13)](the-rank-of-projections-with-several-moving-powers-in-each-entry.md#a-test-with-only-counts-in-the-prime-cycle), all ranks here can use the observable mask $`B_z`$ instead of $A$. Indeed their symmetric difference is $o(n)$ in probability there, and this changes a rank by at most $m$ times that difference.

## Adding intervals to the mask calculation

We use the [size calculus (2)–(5)](the-rank-of-projections-with-several-moving-powers-in-each-entry.md#size-calculus-for-the-proof). Work on sequences satisfying its simultaneous estimates as well as the [interval estimate (4)](the-shift-and-height-of-a-projection-retaining-the-full-deficit.md#two-size-estimates-for-the-lists)

~~~math
                  \ln |U(I)|=s|A\cap I|+o(S).
~~~

We can pass to subsequences in proving the claims by contradiction, and take limits there as in the size calculus. Write $\partial X$ for limiting log size divided by $S$ and $\mu(B)$ for limiting position count divided by $n$. For masks formed by unions and intersections of boundedly many translates of $A$ by shifts $O(n)$, write $W(B)$ for the associated class. It satisfies $\partial W(B)=\mu(B)$, carries union to sum and intersection to meet, and carries translation by $h$ to multiplication by $x^h$.

For any interval $I$ with endpoints $O(n)$ take

~~~math
               V(I)=\sum_{i\in I}[-n^2,n^2]_{\mathbb Z}x^i.
~~~

It has $\partial V(I)=\mu(I)$, also after any fixed number of repeated sums. Indeed use the fitted unit $\alpha$ of degree $d$ and log measure $H\sim s$ with $d\ln n=o(S)$. Equalities of words of polynomially bounded coefficients on intervals of length $O(n)$ agree at $x$ and at $\alpha$. After shifting the exponents to start at zero, any nonzero difference has absolute norm at most $\exp(O(nH+d\ln n))\lt p$. The upper bound is the [embedding box count](comparing-shift-laws-for-a-unit-and-its-powers.md#all-powers-of-bounded-log-measure), and the lower bound follows from the [binary collision estimate](nearly-minimal-binary-sums-force-many-overlapping-translates.md#a-boundary-estimate-at-each-length) on $I$. For two overlapping intervals the sum of the classes is the class of their union by containment between one and two copies of the larger word on the union. By the dimension identity for a meet their meet is therefore the class on the intersection. The same holds for adjacent intervals with empty intersection.

We claim that all the mask identities above extend when intervals are also allowed as leaves, with $W(I)=V(I)$ in the class order. Pass to a weak limit of $`n^{-1}\sum_{i\in A}\delta_{i/n}`$. It has density at most one and positive mass. Let $a,b$ be the two ends of its support. For any fixed $\delta>0$ remove the positions of $A$ outside $[(a-\delta)n,(b+\delta)n]$. The removed count is $o(n)$ and the corresponding two tails of $U$ cost $o(S)$ by the interval estimate. Thus we can clip $U$ there without changing its class.

For $I=[l,r)$ of positive limiting relative length, use two unions of translates of $A$. In the first choose shifts $v$ with $(a-\delta)n+v\ge l$, in the second choose shifts $w$ with $`(b+\delta)n+w<r`$. Use independent uniform choices among such integers in $[-C'n,C'n]$ with $C'$ sufficiently large depending on the bounds on $l,r$. Each site $i$ at distance at least $3\delta n$ from both ends inside $I$ is covered with probability bounded below by a positive constant for each draw in each union. In the first union all shifts $i-j$ with $j\in A$ in the first $\delta n$ sites from $an$ to the right are allowed, and in the second use the last $\delta n$ sites up to $bn$. Each of these sets has positive limiting relative size by the support endpoints and the absence of atoms.

Take sufficiently many draws, fixed at this $\delta$, so that the intersection $B$ of the two unions misses at most $O(\delta n)$ sites of $I$ for a suitable choice. It has only $o(n)$ sites outside $I$ by the clipping. Also $W(B)\preceq V(I)$. In fact after clipping, the two sumsets representing the unions lie respectively in $V([l,R))$ and $V([-R,r))$ for a sufficiently large $R=O(n)$. The coefficients fit since the number of shifts is fixed and the lists have length $O(n)$. Take the meet of these two interval classes.

Consequently this approximation costs $O(\delta)$ in both normalized symmetric difference and dimension difference under the covering order. Intervals of zero limiting relative length already have dimension zero. Replacing a smaller class by a larger one in a join or meet changes the dimension by at most the dimension increase, since both changes are nonnegative and sum to it by the meet identity. Thus every fixed expression in masks including intervals has the claimed dimension by approximation and then $\delta\downarrow0$. The union identity identifies classes for equal masks, and translation still acts as stated. Finally

~~~math
                    U(I)\ \text{represents}\ W(A\cap I)             \tag{2}
~~~

since it lies in both $U$ and $V(I)$ and has the required dimension. Indeed $qU(I)\subseteq qU\cap qV(I)$ for each fixed positive integer $q$, so the meet bound controls the dimension of every such sumset as well.

## Applying the finite rank bounds

For clarity, in the [two bounds (1)](the-rank-of-projections-with-several-moving-powers-in-each-entry.md#two-finite-rank-bounds) keep the group $G$ defined by negligible shifts of $A$ and use $`A_j=A\cap I_j`$. Any negligible shift $h=O(n)$ of $A$ has $`|h|=o(n)`$, since otherwise a fixed multiple would move $A$ completely off itself along a subsequence. Thus it preserves all these masks to $o(n)$ sites.

In the block matrix there keep the individual input column $(g,j)$ at site $i$ exactly when $`i+h_g\in A_j`$. The same bounds hold with these ranks. Here are the details of the changes in the proof.

* Every matrix entry after removal of the block shifts consists of a bounded sum of rational multiples of powers of negligible shifts. These entries and all nonzero pivots and their inverses preserve every new mask class when nonzero. Indeed negligible shifts preserve them, and the stabilizers of each nonzero class form a field with zero adjoined by the [covering argument](linear-independence-over-the-multipliers-retaining-a-full-deficit.md#the-field-and-the-cancellation-rule). A class of dimension zero is automatically preserved. This suffices for the overlapping-column formula (5) there.
* In the [localization (6)–(7)](the-rank-of-projections-with-several-moving-powers-in-each-entry.md#localizing-the-inputs-and-outputs) use $`Y=P(x)(\prod_j U(I_j))`$ and $`f(E)=\partial P(x)(\prod_j W(A_j\cap E))`$. The inputs preserve joins and meets coordinatewise. The loss from the full input is at most $`\sum_j\mu(A_j\setminus E)\le m\mu(A\setminus E)`$, so the same fractional covering bound applies. In the local test the unshifted inputs now use $`W(B\cap(A_j-h_g))`$. The output blocks still lie in $W(B)^r$ before shifting. The thinning by translates of $A$ is unchanged, as the original union of $`A-h_g`$ covers every site where a column is retained.

Apply these bounds also over $\mathbb Q(T)$ acting on rational coordinate spans, as in the proof of (12) there. The two block matrices have identical ranks on every selection of columns for each fixed finite block set, eventually. To prove this, restore the powers of the row representatives and remove those of the column representatives in both calculations. This leaves precisely the terms of the original matrix in their respective displacement blocks. Each column still has at most two monomials.

In any square minor, expand along rows or columns with at most one term, counting terms within the same entry separately. Zero terms on a row or column give determinant zero. In a remaining nonempty square each row and column has exactly two terms by counting. The bipartite multigraph of terms is a disjoint union of even cycles, allowing a pair of parallel edges. Each component has exactly two perfect matchings. Its determinant is a sum of two rational monomials with the permutation signs included. Hence the minor factors, up to a sign, into monomials and such binomials.

A nonzero binomial stays nonzero at $\alpha$. With distinct exponents a zero would make a nonzero power of $\alpha$ a rational unit, hence $\pm1$, impossible. Equal exponents combine into one term. After clearing bounded denominators the norm argument above applies to every factor, since the block set is fixed. The ranks therefore agree at $x$ and at the indeterminate. The two finite bounds now have identical rank sums, and taking finite sets with arbitrarily small relative boundary proves (1).

## Reduction at almost every period

Fix $0\lt \delta\lt C'$ and take integers $\delta n\le q\le C'n$. Put

~~~math
          R_q=\mathbb Z[\alpha]/(\alpha^q-1),\qquad
          \bar U_q=\sum_{l\in J}\{-\bar\alpha^l,0,\bar\alpha^l\}
                        \subset R_q,
          \qquad B=A\bmod q .
~~~

Use integer coefficients in $P$ with the bounds of (1). For all but $o(n)$ periods in this interval, simultaneously,

~~~math
 \boxed{\displaystyle
        \ln |P(\bar\alpha)(\bar U_q^m)|
           =s\dim_{\mathbb Q}\mathop{\mathrm{span}}
                \{T^lP_j(T)\bmod(T^q-1):l\in B,\ 1\le j\le m\}
                   +o(S).}                                          \tag{3}
~~~

The exceptional periods can be selected using $\alpha$ alone. In particular $`\ln|\bar U_q|=s|B|+o(S)`$.

Indeed, with $N=\lceil C'n\rceil$, the [total norm estimate (4)](mean-frobenius-order-over-all-integer-orders.md#the-total-log-mass-before-removing-ramified-primes) gives

~~~math
     \ln|N_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^q-1)|=qH+o(S)
~~~

uniformly outside $o(n)$ periods. Each log norm is at most $qH+d\ln2$ and the sum of the deficits from these upper bounds is $O(Nd(H+\ln N))=o(nS)$.

Split the input positions of each column into intervals on which every term exponent $l+e$ has constant quotient on division by $q$. There are boundedly many intervals because $q\ge\delta n$. In each copy replace the term shift $e$ by $e-q\lfloor(l+e)/q\rfloor$. This uses only shifts of size $O(n)$ and puts all output exponents in $[0,q)$. The choices on different pieces are independent. Apply (1) before reduction, using equality of the lifted and prime counts. Its rational rank is precisely the one in (3) by taking representatives in degrees $0,\ldots,q-1$ and dropping duplicate columns.

In each output coordinate the lifted sums have embedding bounds $`R_\sigma=C''n\max(1,|\sigma\alpha|)^q`$ with $`\sum_\sigma\ln R_\sigma=qH+o(S)`$, counting complex embeddings separately. Two distinct values in one residue class have difference of absolute norm at least $\exp(qH-o(S))$ by divisibility. On dividing each coordinate by its radius, the points therefore have maximum norm separation at least $\exp(-o(S)/d)$, taking a nonnegative error. Packing real and complex coordinates in dimension $d$ gives at most $\exp(O(d)+o(S))=\exp(o(S))$ values per residue. The output dimension is fixed, so reduction loses only $o(S)$ in log size. This proves (3).

## The cycle correction

For example in $\mathbb Z/q$ mark $B$ and draw edges from $i$ to $i+v-u$ at each $i\in B+u$. Let $N$ count the positive-length paths between consecutive marks, counting also the return to a sole mark around a cycle. Let $D$ count complete cycles of **even** length with no mark. Then at all the good periods above and uniformly in $`|u|,|v|\le Cn`$,

~~~math
   \ln|\bar U_q+(\bar\alpha^u+\bar\alpha^v)\bar U_q|
                =s(2|B|-N-D)+o(S).                                 \tag{4}
~~~

Indeed in (3) a mark contributes a coordinate vector and an edge contributes the sum of its endpoint vectors. Each path with $b$ marks has nullity $`(b-1)_+`$. A complete cycle of length $k$ has edge rank $k$ for odd $k$ and $k-1$ for even $k$, since an annihilator must alternate signs. A single mark forces any such annihilator to vanish. Thus its nullity is $b$ if marked and the indicator of even length otherwise. This includes loops and opposite edges on two vertices.

Formula (4) gives a second observable path test after passing to a finite quotient. It does not force a positive discrepancy in the original prime cycle.
