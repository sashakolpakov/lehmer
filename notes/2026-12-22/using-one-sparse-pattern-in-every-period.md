# Using one sparse pattern in every period

A mask chosen once and repeated indefinitely has only one period of randomness. We give a deterministic condition on this period which forces almost the full log count of binary sums, including after further deletions. We then use it in the [finite Abel test](a-finite-abel-test-at-the-last-whole-block.md).

## A condition on a subset of a cycle

Take an integer $q$ tending to infinity and an integer $1\le t\le\ln q$. Call a set $A\subseteq\mathbb Z/q\mathbb Z$ admissible here if for every pair of sets $U,V$ with $`|U|+|V|\le 24t`$,

~~~math
      \#\{h:U+h\subseteq A,\ V-h\subseteq A\}\ge q^{2/3}.            \tag{1}
~~~

One or both sets can be empty. At

~~~math
                   \rho=q^{-1/(100t)}
~~~

a set chosen with independent inclusion probability $\rho$ satisfies (1) and has size at most $2q\rho$ with probability tending to one, uniformly in $t$.

Indeed for fixed $U,V$ put $`E_h=(U+h)\cup(V-h)`$. Each point belongs to at most $24t$ of these sets, so greedily choose at least $q/(24t)^2$ pairwise disjoint ones when at least one of $U,V$ is nonempty. The associated successes are independent, each of probability at least $\rho^{24t}=q^{-0.24}$. Their expected number exceeds $2q^{2/3}$ for all sufficiently large $q$. The lower tail has probability $\exp(-\Omega(q^{2/3}))$ by the independent Bernoulli bound. This absorbs all $\exp(O(t\ln q))$ choices. The size estimate follows by the same concentration bound.

## The cost on every number of periods

Let $\alpha$ be a nontorsion algebraic unit with $H=\ln M(\alpha)$. Assume $\beta=\alpha^q$ has the same degree, so $\ln M(\beta)=qH$. Suppose

~~~math
                        R=qH\le t\ln q .
~~~

Take any admissible $A$, delete at most $q^{3/5}$ of its rows arbitrarily and write $A'$ for the remainder. Put $v=q^{-1/2}$. For any $N\ge1$ use the positions

~~~math
 I_N=\{a+qj:a\in A',\ 0\le j\lt N\},\qquad 0\le a\lt q.
~~~

Let $`\Lambda_N`$ consist of the integer relations on the powers $\alpha^i$ at these positions. With Euclidean covolumes in the spans, and $\det 0=1$, we claim for all sufficiently large $q$ that

~~~math
 \boxed{\displaystyle
   C_v(N)=\min_{L\subseteq\Lambda_N}
       \big(\ln\det L+v(|I_N|-\mathop{\mathrm{rank}} L)\big)\ge NR .}   \tag{2}
~~~

Here the minimum is over sublattices. Consequently for independent fair bits,

~~~math
   -\ln\max_y\Pr\left(\sum_{i\in I_N}B_i\alpha^i=y\right)
                   \ge (1-O(\ln\ln q/\ln q))NR .                    \tag{3}
~~~

Apply the [scalar Fourier estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $q$, using $`|\cos(u/2)|\le\exp(-(1-\cos u)/4)`$ at phase $u$. The same estimate holds if a further $b$ sites are deleted, with $NR$ replaced by $NR-vb$. Indeed a trial lattice on the smaller set extends by zeros, paying $v$ for each omitted coordinate.

For example $t=\lceil\sqrt{\ln q}\rceil$ allows $qH$ of order $(\ln q)^{3/2}$ while the density tends to zero. The [general bound for arbitrary rows](../2026-12-21/a-logarithmic-threshold-for-arbitrary-residue-classes.md#keeping-the-entropy-of-the-whole-word) alone reaches order $\ln q$. Condition (1) gives the extra room. The threshold $v$ in (2) is deliberately larger than the average price $`R/|A'|`$. This forces a potential counterexample to use almost all the prescribed rows.

### The rows a counterexample would have to use

Suppose $`w=C_v(N)/N<R`$. For each multiple $m$ of $N$, disjoint copies give $`C_v(m)\le wm`$. Take a greatest-rank minimizer $`M_m`$ at each width. Represent each row by its polynomial in the time variable $T$. By the [fixed-cost shift argument](../2026-12-21/a-logarithmic-threshold-for-arbitrary-residue-classes.md#shifting-at-fixed-cost), the spans over $\mathbb Q(T)$ stabilize to a space $W$, since every fitting time shift of a minimizer lies in the larger minimizer. Write $B\subseteq A'$ for its used rows, $`b=|B|`$, and $\dim W=b-k$. Then

~~~math
  \mathop{\mathrm{rank}}M_m=(b-k)m-O(1),\quad
  \ln\det M_m\le wm,\quad
  |A'\setminus B|\le w/v .
~~~

Indeed the time shifts of a fixed basis give the lower rank bound and independent coordinate projection gives the upper. For the last inequality each unused row costs $mv$ and integral covolumes are at least one. All errors in the limit $m\to\infty$ may depend on the fixed violation. Since (1) on a singleton gives $`|A|\ge q^{2/3}`$ and $`w/v<q^{1/2}\ln^2 q`$, we have $b>0$.

All but $O(1)$ positions on the used rows are active by translating the fixed basis. The [active coordinate bounds (2)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side) give squared distance at most $2v$ from each active coordinate vector to the span and, on dividing by $m$ and taking the limit,

~~~math
                 k\ln(1/(2v))\le 2w,\qquad k\le5t .
~~~

Also $k\ge1$. Otherwise projecting away from one used row leaves a kernel of rank $m-O(1)$ consisting of relations at $\beta$. Its log determinant is at least $Rm-O(1)$ by scalar Jensen applied successively at distinct leading positions. Projection to the other rows has integral image and contracts the orthogonal quotient, giving $`\ln\det M_m\ge Rm-O(1)`$, impossible since $`w<R`$.

### Combining many translates of a sparse set

Represent $W$ on $B$ by $k$ independent annihilating functionals over $\mathbb Q(T)$. For a nonzero functional $u$ use the coordinate minimizing $`\mathop{\mathrm{ord}}_0 u_a-a/q`$, with order $+\infty$ at zero. The minimum is unique by fractional parts. Choose a basis with distinct such coordinates $`P_0`$ by recursing on the subspace vanishing at the last chosen coordinate. Translation by $`0\le h<q`$ takes $a$ to $a'=a+h-eq$ in the allowed representatives, and $`u_a`$ to $`T^{-e}u_a`$. The weight decreases by $h/q$, preserving its ordering.

Put $l=\lceil6t/k\rceil$. Then $l\ge2$ and $6t\le lk\le11t$. We can choose shifts $`h_1,\ldots,h_l`$ so that

~~~math
    P_*=\bigcup_{i=1}^l(P_0+h_i)
                 \subseteq\bigcap_{i=1}^l(B+h_i),\qquad |P_*|=lk .
~~~

In fact, given the earlier shifts $`h_i`$, use (1) with
$`U=\bigcup_i(P_0-h_i)`$ and $`V=\bigcup_i(P_0+h_i)`$.
These have total size at most $22t$. Replacing $A$ by $B$ spoils at most $22t(q^{3/5}+w/v)$ candidates. Disjointness excludes at most $lk^2$ further choices. Their sum is $o(q^{2/3})$. This proves the claim by induction since $`P_0\subseteq B`$.

The $lk$ translated functionals are independent on $`P_*`$. Each keeps its distinct minimum. Scaling by a nonzero rational function shifts a minimum by an integer, so in any nonzero combination the overall minimum is attained just once.

Apply the [difference construction](../2026-12-21/the-cost-of-missing-residue-classes-at-a-large-stride.md#keeping-all-but-one-of-the-scalar-equations) to $l$ copies of $`M_m`$ on their used rows translated by these shifts. More explicitly, on each row of $`P_*`$ at each time from $1$ through $m-1$, replace the $l$ entries by the first $l-1$ minus the last. Leave all other coordinates separate. This is injective on the product of the spans, since the common polynomial list in a kernel vector would be killed by all the translated functionals on $`P_*`$. The rational conclusion implies the real one by rationality.

For the image lattice $`L_m`$ we get

~~~math
        (l-1)Rm-O(1)\le\ln\det L_m
           \le lwm+\tfrac12 lk m\ln(2lv)+O(1).                     \tag{4}
~~~

For the upper bound each eliminated diagonal unit vector has squared distance at most $2v$ from the product span except at $O(1)$ boundary sites. Projecting off all these orthogonal diagonals costs at most the product of those distances in volume, by the complementary determinant identity and Hadamard. The difference map then expands by at most $\sqrt l$ in volume per group. For the lower bound the output has codimension $O(1)$ and satisfies $l-1$ scalar difference equations. Restrict to the differences on a single row of $`P_*`$. This leaves rank $(l-1)m-O(1)$ and separate relations at $\beta$ in each component. Use scalar Jensen on the successive projections and kernels as above.

Finally $\ln(1/(2lv))\ge0.4\ln q$ for sufficiently large $q$, so $(lk/2)\ln(1/(2lv))\ge1.2t\ln q>R$. Dividing (4) by $m$ and taking the limit contradicts $`w<R`$. This proves (2).

## A finite cyclic group question

Take $p>2$ prime, $`n=\lceil\log_2p\rceil`$, and $x$ of order at least $n$ modulo $p$. Write $`Y_m`$ for all binary sums on $1,x,\ldots,x^{m-1}$ and put

~~~math
    P=\ln p,\qquad S=\ln|Y_n|,\qquad J=\lfloor P/S\rfloor .
~~~

For $J$ sufficiently large fix

~~~math
 q=\lfloor J(\ln J)^{3/2}\rfloor,\qquad
 t=\lceil\sqrt{\ln q}\rceil,\qquad \rho=q^{-1/(100t)} .
~~~

Use all sets $A$ satisfying (1) and $`|A|\le2q\rho`$, and all their remainders $A'$ after at most $q^{3/5}$ row deletions. Write $`Y_m(A')`$ for the binary sums at positions $`0\le i<m`$ with $i\bmod q\in A'$.

Uniform exponential growth of $`|Y_n|`$ is equivalent to the following assertion.

> There are absolute $`J_0,\epsilon>0`$ such that whenever $`J\ge J_0`$, **some** allowed pattern and deletion satisfy
>
> ~~~math
>                     |Y_{Jn}(A')|\le p^{1-\epsilon}.                \tag{5}
> ~~~

Indeed a uniform growth bound bounds $J$. In the other direction, failure of growth gives a sequence with $J\to\infty$ on which, simultaneously for **every** allowed pattern and deletion and every $n\le m\le Jn$,

~~~math
      -\ln\max_y\Pr(Z_m(A')=y)\sim\ln|Y_m(A')|
                              \sim mS/n .                            \tag{6}
~~~

Here $`Z_m(A')`$ uses independent fair bits. Thus the retained fraction can tend to zero even in the test on the last block. The exponent $mS/n$ is asymptotic to $P$ there. In (5) one can choose the pattern after seeing the multiplier.

### Producing the same inputs for every pattern

Under failure there are nontorsion units of arbitrarily small positive log measure by the [degree bound for the original count (2)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime). Choose $\alpha$ of least degree $d$ below a threshold tending to zero. Every positive power preserves its degree by the [norm argument](../2026-12-21/one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#an-excess-at-one-common-width). Indeed if the degree drops with relative degree $f>1$, the relative norm of $\alpha$ is a root of unity times $\alpha^f$. It has absolute logarithmic height $fH/d$ and degree at most $d/f$, contradicting minimality.

For each fixed unit take a reduction $x$ at an arbitrarily large degree-one prime. Such rational primes exist by the elementary prime divisor argument for its monic minimal polynomial $F$. Given a putative finite list with product $b$, $F(bk)$ is congruent to the unit $F(0)$ modulo $b$ and has absolute value greater than one for large $k$. Take $n$ as large as needed after fixing the unit. For a nonzero difference of readings at $\alpha$ in width $m$, its nonzero integral norm has absolute value at most $m^d e^{mH}$. Thus binary equalities lift whenever $`d\ln m+mH<P`$. This holds at $n$, proving also that the order is at least $n$.

We have $S\sim nH$. For the lower bound all relation sublattices at $\alpha$ have log determinant at least $H$ times rank by scalar Jensen, so the lattice cost at $H$ is $nH$. Use the scalar Fourier estimate as for (3) with auxiliary integer $\lfloor1/H\rfloor$. For the upper bound at any width $m$, the log count at $\alpha$ is at most $`mH+O_\alpha(\ln(2m))`$ by packing the fixed lattice of integer remainders in the conjugate coordinates, each bounded by $`m\max(1,|\alpha_i|)^m`$. This upper bound also holds after reduction. Choose $n$ so large that the error divided by $mH$ tends to zero uniformly for $m\ge n/2$, and that $d\ln(2n/H)=o(P)$ and $(\ln(1/H))^2=o(nH)$.

Now $JH\to\ln2$, $q=o(n)$ and $qH\le t\ln q$ eventually. For each $m$ in (6) take the largest multiple $m'$ of $q$ at most

~~~math
                \min\{m,\ (P-2d\ln(2n/H))/H\} .
~~~

Since $JnH\sim P$, we have $m'\sim m$ uniformly, and all binary equalities through $m'$ lift. Apply (3) to $m'/q$ periods. Adding the remaining independent terms cannot increase the largest atom, and the packing upper bound on the whole word finishes (6).

This proves the equivalence. Proving (5) for a single allowed pattern at each input with large $J$ remains open.
