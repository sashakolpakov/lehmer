# How often can a block decide the first bit?

Take a list $`y_i=T^iy_0`$ in a finite abelian group for an automorphism $T$ and $`y_0\ne0`$. In the prime field take $`y_i=x^i`$. Choose $`1\le j<n`$ and put $a=n-j$. Use half-open integer intervals. Logarithms for all counts and entropies here are to base two.

## A count with maximum at most one

For $S\subseteq[1,n)$ let $H(S)$ be the mean uncertainty of the first bit when all the bits on $`\{0\}\cup S`$ are fair and independent and their sum with weights $`y_i`$ is observed. For a formula just in counts let $`N_S(v)`$ count subsets of $S$ with sum $v$. Then

~~~math
 H(S)=2^{-1-|S|}\sum_{v}\sum_{c=0}^1
     N_S(v-cy_0)\log_2
       \frac{N_S(v)+N_S(v-y_0)}{N_S(v-cy_0)}.                         \tag{1}
~~~

Omit terms of weight zero. This is in $[0,1]$ and can only increase when $S$ grows, by independent addition.

Take a single random mask $A$ on $[1,n)$ with independent retention probability $`0<q<1`$. For $1\le l\le j$ put $`S_l=A\cap[1,a+l)`$. Use one uniform $v\in(0,1)$ independent of $A$. For $1\le t\le a$ count

~~~math
 C_t=\#\{1\le l\le j:
           H(S_l)\ge v>H(S_l\setminus[l,l+t))\}.
~~~

Every deletion has length $t$. The right endpoint of the list moves one place each time the deletion moves one place. We have the universal bound

~~~math
                 \boxed{\displaystyle 0\le\mathbb E C_t/t\le1.}     \tag{2}
~~~

The following strict version is equivalent to uniform exponential growth of ordinary binary sums. Fix $j=\lfloor n/2\rfloor$. There should be constants $`\eta>0,r_0,n_0`$ such that for all $`n\ge n_0`$, every $n$-bit prime $p$, every $x$ of order greater than $p^{1/3}$, and every integer $`r_0\le r\le a`$, we have

~~~math
         \boxed{\displaystyle
           \min_{1\le t\le r}\frac{\mathbb E C_t}{t}
                         \le 1-\eta,\qquad q=\frac1r .}               \tag{3}
~~~

Thus it suffices to find **one** length with a saving, allowed to depend on the entire input except the sampled mask and level. Conversely the same equivalence holds with only the length $t=r$ in (3). No continuous sampling parameter is necessary. The strict margin is open.

## Telescoping along consecutive lists

On a separate mask on $[0,N)$ with all rates $q$, let $`R_N(l,t)`$ be the conditional entropy of the retained bits in $[l,l+t)$ given the mask and the total sum, where $0\le l\le N-t$. Masked-out bits can be set to zero. Write $G(I)$ for the mean entropy of the sum on $I$ given the mask. By the chain rule,

~~~math
       R_N(l,t)=qt-G([0,N))+G([0,N)\setminus[l,l+t)).
~~~

For $N=a+l$ subtract the analogous expression on $[1,N)$, shifting that shorter list back by one. The entropy gain of adding site zero to a list with positive sites $I$ is $q(1-\mathbb E H(A\cap I))$. Consequently

~~~math
  R_{a+l}(l,t)-R_{a+l-1}(l-1,t)
           =q\,\mathbb E[H(S_l)-H(S_l\setminus[l,l+t))].
~~~

The right side equals $q$ times the probability that $l$ is counted. Summing gives

~~~math
      \boxed{\displaystyle
          \frac{\mathbb E C_t}{t}
              =\frac{R_n(j,t)-R_a(0,t)}{qt}.}                         \tag{4}
~~~

Each entropy is between zero and $qt$ by conditioning on the mask. This proves (2). In particular approaching the upper bound requires both a nearly recoverable initial block and an interior block retaining nearly all its uncertainty.

## Simultaneous bounds from one translation

Let $e=\mathbb E H(A)$. Write $`d_j`$ for the expected total variation between the law of a fair subset sum on $A$ and its translate by $`y_j`$, computed before averaging over $A$. Then

~~~math
  \boxed{\displaystyle
      \frac{\mathbb E C_t}{t}\ \ge
           \ 1-e-\frac{d_j}{t}\sum_{s=0}^{t-1}(1-q)^{-2s-1}.}          \tag{5}
~~~

First $`R_a(0,t)\le qt e`$. Read those bits from left to right in the chain rule, giving the earlier values when estimating each subsequent bit. At an included site the earlier bits can be subtracted. The remaining noise after shifting to the origin is a prefix of the noise for $e$.

For $`R_n(j,t)`$ use the same reading order. Conditional on inclusion at site $j+s$, the remaining noise sites are $[0,n)$ excluding $[j,j+s+1)$. Compare with the experiment for $`d_j`$ on $[1,n)$. Require omission of site $j$, the $s$ immediately preceding sites that belong to the experiment, and the last $s$ sites. These requirements cost probability at least $(1-q)^{2s+1}$. Shift up by $s$ and add independent noise at any missing eligible sites. All shifted sites fit, and the forbidden interval is empty. Thus the expected variation for this conditional bit is at most $`d_j/(1-q)^{2s+1}`$. The entropy of the fair bit given the observation is at least one minus that variation by the binary entropy chord. Summing proves (5).

In particular along any sequence with $`q+e+d_j\to0`$ we have, for every fixed $K>0$,

~~~math
       \inf_{1\le t\le\min(a,K/q)} \frac{\mathbb E C_t}{t}
                         \longrightarrow 1.                         \tag{6}
~~~

Yet $`\Pr(\exists t:C_t>0)\le\Pr(v\le H(A))=e\to0`$. The same rare levels must carry the full expectation at every one of these scales. This last statement concerns their common containing event, and does not assert equality of the sets counted at different lengths.

## Why one reciprocal rate per integer suffices

Under uniform growth the [early matching estimate](decoding-the-first-error-at-a-fixed-position.md#why-the-uniform-version-would-suffice) bounds the expected overlap of the sum and any prescribed nonzero translate by $O(q)$ on all $n$ sites. The same holds after omitting a deterministic site or interval, by monotonicity. In the chain rule for $`R_n(j,t)`$ every included bit therefore has conditional entropy at most $`h_2(O(q))`$ for small $q$, by concavity of binary entropy applied to the posterior error. Hence $`R_n(j,t)/(qt)=o(1)`$ uniformly as $q\to0$. This gives a saving for every $t$ by (4).

If uniform growth fails, use the [units and prime reductions in the two-radius argument](a-two-radius-test-at-an-arbitrarily-slowly-growing-position.md#moving-the-test-towards-the-start). For fixed $u>1$ they give $`d_j\to0`$ at $q=uH/\ln2$ with log measure $H\to0$, where $\ln$ is natural. The [endpoint secant estimate](decoding-the-first-error-at-a-fixed-position.md#why-the-uniform-version-would-suffice) gives $\limsup e\le1-1/u$ at that rate. Also $nH\to\infty$. Choose $r$ the nearest integer to $\ln2/(uH)$. The rate $1/r$ is between $`u_-H/\ln2`$ and $`u_+H/\ln2`$ eventually for any fixed $`1<u_-<u<u_+`$. The estimate on $`d_j`$ at the lower rate and on $e$ at the higher rate suffice by monotonicity. Send $`u_+,u,u_-`$ down to one by a diagonal choice. Then $r\to\infty$, $r=o(n)$ and $`q+e+d_j\to0`$ at $q=1/r$. Apply (6) with $K=1$. This proves the equivalence, including the assertion for the single length $r$.

## A restriction on the first sufficient subset

When $v\le H(A)$ let $k$ be the least index such that $H(A\cap[1,k])\ge v$. Call any $W\subseteq A\cap[1,k]$ with $H(W)\ge v$ a sufficient subset. Every interval counted by $`C_t`$ must intersect **every** such $W$. Indeed $k\le a+l-1$ for a counted $l$, and otherwise $W$ would remain after deleting the interval. Let $`P_t(W)`$ be the maximum size of a subset of $W$ in which distinct indices differ by at least $t$. A greedy cover by intervals of $t$ consecutive integers uses at most $`P_t(W)`$ intervals. Each of them intersects at most $2t-1$ candidate deletion intervals. It follows that

~~~math
       C_t\le (2t-1)\min_W P_t(W).
~~~

Consequently in (6), uniformly over the same lengths,

~~~math
      \mathbb E\left[\min_W P_t(W)\mid v\le H(A)\right]
                  \ge \frac{(1-o(1))t}{(2t-1)e}.                    \tag{7}
~~~

This is a requirement on subsets of the first prefix that reaches the level. It gives no upper bound on their separated sizes. Such an upper bound with a fixed saving over (7), even at a single admissible scale on each input, would obstruct the simultaneous saturation required by (6).

## Any pattern of deletions

In fact (3) stays equivalent to growth when the minimum ranges over **all nonempty subsets of the first $r$ offsets**. For $1\le w\le a$ and nonempty $D\subseteq[0,w)$, count $C(D)$ just as before, deleting $l+D$ at step $l$. Write $`R_N(l,D)`$ for the entropy of the sampled bits on $l+D$ given the whole mask and sum. The proof of (4) gives

~~~math
          \frac{\mathbb E C(D)}{|D|}
             =\frac{R_n(j,D)-R_a(0,D)}{q|D|}\ \in[0,1].
~~~

The estimate below is simultaneous in the choice of $D$, including singletons and sets with gaps. For any $`0<u\le1`$,

~~~math
 \boxed{\displaystyle
   1-\frac{\mathbb E C(D)}{|D|}
       \le (1-q)^{1-2w}d_j+e+
            \frac{e}{u(1-q)}+2\sqrt{\exp(wqu^2)-1}.}                 \tag{8}
~~~

For the interior entropy, read the sites of $j+D$ in increasing order. At the site $j+s$ one can also reveal the earlier sites of the whole block $[j,j+s)$, which only decreases entropy. The proof of (5) now gives the first term on the right for the loss from full uncertainty.

For the initial entropy, bound each term of the chain rule from above by withholding all earlier bits. The resulting entropy given inclusion at $s$ is the entropy for a forced bit with $s$ sites on the left and $a-1-s$ on the right. By the [two-bit polynomial estimate (5)](endpoint-entropy-and-the-largest-count-fluctuation.md#two-ways-to-tilt-the-mask) it is at most the sum of the last three terms in (8), since the endpoint entropy on length $a$ is at most $e$. At $s=0$ use $e$ directly. This proves (8).

If $`q+e+d_j\to0`$ and $wq$ stays bounded, first take the limit at fixed $u$, then send $u$ to zero. Thus the normalized count tends to one uniformly over all $2^w-1$ choices. In particular this holds with $w=r$ on the reciprocal rates constructed above. The converse follows already from the interval case.

The same proof works for growing $wq$ if $wqe^2\to0$ and $`(1-q)^{1-2w}d_j\to0`$, by taking $u$ with $e\ll u$, $e/u\to0$ and $wqu^2\to0$. For instance when $e>0$ take $u=\sqrt e/(1+wq)^{1/4}$. The estimate is uniform for deterministic choices of $D$. It gives no exchange of the minimum with the expectation over $A,v$.
