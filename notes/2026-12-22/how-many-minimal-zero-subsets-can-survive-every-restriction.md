# How many minimal zero subsets can survive every restriction

Take an odd prime $p$ of bit length $n$, $x$ of order at least $n$, and the $n$ powers from exponent zero. Write $B$ for the base-two logarithm of their number of binary subset sums. Give the positions of a set $S$ fixed signs and put $`v_i=\epsilon_i x^i`$. Let $\mathcal D$ consist of the inclusion-minimal nonempty subsets of $S$ whose signed sum vanishes. For $W\subseteq S$ count distinct nonempty intersections,

~~~math
    m(W)=\#\{D\cap W:D\in\mathcal D,\ D\cap W\ne\varnothing\}.
~~~

## A consequence of failure

Suppose uniform exponential growth of ordinary sums fails. On the [selected inputs of the parity result (2)](from-positive-weights-to-parity-of-zero-sum-free-sets.md#what-would-suffice), let $T$ be a uniform sample of $k=2\lceil B\rceil$ sites with independent fair signs. With probability tending to one, **for every fixed** $\delta>0$ there is a superlinear number of different intersections on each positive fraction of the sample,

~~~math
       \min_{W\subseteq T,\ |W|\ge\delta k}
                    \frac{m(W)}{|W|}\longrightarrow\infty .             \tag{1}
~~~

Here take $S=T$ in the definition and $`0<\delta\le1`$. The convergence is in probability. Thus one sufficient upper bound would be to find, with probability bounded away from zero, a fixed positive fraction on which the number of intersections is at most a fixed constant times $k$. As in the parity result, it would suffice to do this at infinitely many bit lengths for every eligible multiplier of order above $p^{1/3}$ with $k\le n$ and $B/n$ sufficiently small. This upper bound is open.

There is more information after fixing some flags of the sample. With high probability one may exclude some sites and force some sites into the subset, fixing $o(k)$ sites in all. The forced set $J$ is zero-sum-free. For the remaining positions consider the inclusion-minimal nonempty sets $D$ with

~~~math
       -\sum_{i\in D}v_i\in
           \left\{\sum_{j\in Q}v_j: Q\subseteq J\right\}.
~~~

These sets still satisfy (1) on the remaining positions, **and their minimum size tends to infinity**. Different realizations by $Q$ count only once.

## A finite bound for any forbidden sets

On $h$ independent fair flags let $f$ indicate that no forbidden set is fully present. There are $m$ forbidden sets. Define

~~~math
         \rho(f)=\left|2^{-h}\sum_{A\subseteq[h]}(-1)^{|A|} f(A)\right|.
~~~

For integers $h\ge16$ and $1\le L\le h$ we have

~~~math
   m<\frac h{32}e^{L/16}\quad\Longrightarrow\quad
     \boxed{\displaystyle \rho(f)
              \le 2e^{-h/32}+\exp(-2^{-L}h/16).}                    \tag{2}
~~~

In particular $\rho(f)=\exp(-o(h))$ forces $m/h\to\infty$ by using arbitrarily large fixed $L$.

Use a decision tree reading only previously unqueried flags. At any leaf with a free flag the alternating sum cancels. Thus $\rho(f)$ is at most the probability of reading all $h$ flags and accepting. On a zero answer discard every forbidden set using that flag. On a one answer remove that flag from all sets. Keep repetitions if they arise. An empty forbidden set rejects and an empty list accepts.

Use these rules until reaching a leaf.

1. If at most $h/32$ sets remain, test sets one at a time until decided. A test queries the flags in one set until the first zero or until all are one.
2. Otherwise if some set has size at most $L$, test it in the same way. Finish this test before applying the rules again.
3. Otherwise query a flag occurring in the largest number of remaining sets.

Call a query of type 3 a degree query. While doing one, if $b$ sets remain, some flag occurs in at least $Lb/h$ sets. Each zero at such a query decreases their number by a factor at most $1-L/h$. If there are $z\ge h/8$ such zeros, just before the last of them we have

~~~math
        h/32 < b\le m\exp(-L(z-1)/h)\le m\exp(-L/16),
~~~

contrary to the hypothesis of (2).

For the degree queries and the other queries use two separate streams of fair independent flags. Adaptivity leaves the next answer fair. In either stream the first $\lceil h/2\rceil$ answers have at least $h/8$ zeros except with probability at most $\exp(-h/32)$ by the binomial tail bound. Extend unused streams independently to define this event. On any path reading all flags one stream must have used at least this many answers. Outside the two exceptions this must be the stream for types 1 and 2. Type 1 contributes at most $h/32$ zeros since each destroys a set. Thus there are at least $h/16$ completed tests of type 2 on any such accepting path. Each test conditionally rejects with probability at least $2^{-L}$. The probability of reaching and surviving $\lceil h/16\rceil$ such tests is at most $(1-2^{-L})^{\lceil h/16\rceil}$. This proves (2).

## Restrictions and the random signed sample

For each prescribed set $W$ of unqueried flags, the absolute full parity average is at most the mean absolute parity average on $W$ after fixing all other flags. This follows by splitting the alternating sum over the fixed flags and using the triangle inequality. Thus there is an assignment outside $W$ that retains at least the original parity magnitude. The remaining forbidden sets are intersections with $W$ of those original sets avoiding all zeros just fixed. Delete duplicates and nonminimal sets. An empty forbidden set would give parity zero.

Consequently on any sequence with $\rho(f)=\exp(-o(h))$, **every** $W$ of size at least $\delta h$ admits an assignment outside it on which the number of distinct minimal remaining forbidden sets divided by $`|W|`$ tends to infinity, uniformly for fixed $\delta>0$. Otherwise a violating sequence of $W$ contradicts (2) with one sufficiently large fixed $L$. In particular the number of distinct nonempty intersections itself has this lower bound.

For the signed sample use the [parity result (2)](from-positive-weights-to-parity-of-zero-sum-free-sets.md#what-would-suffice). With probability tending to one we can delete $o(k)$ positions from $T$ and use a set $S$ with $\rho(f)=\exp(-o(k))$ for the zero-sum-free indicator. The minimal forbidden sets on $S$ are exactly the minimal zero subsets of $T$ contained in $S$. Each $W\subseteq T$ with $`|W|\ge\delta k`$ has $`|W\cap S|\ge\delta k/2`$ eventually. The intersections of these contained sets with $W\cap S$ are also their intersections with $W$. This proves (1).

## Removing all short residual obstructions

On that same $S$ write $r=-\ln\rho(f)=o(k)$. Choose an integer $L\to\infty$ sufficiently slowly that $L 2^L(r+1)=o(k)$. Repeatedly test any remaining forbidden set of size at most $L$, stopping if none remain, if rejected, or after

~~~math
                   a=\left\lceil 2^L(r+\ln 2)\right\rceil
~~~

tests. The probability of completing and surviving $a$ tests is at most $\exp(-2^{-L}a)\le \rho(f)/2$. For a decision tree stopped early the expectation of the absolute residual parity is at least $\rho(f)$ by the same triangle inequality, since on each leaf the unqueried flags remain independent and fair. Rejected leaves contribute zero and the leaves surviving all $a$ tests contribute at most $\rho(f)/2$. Thus there is a leaf with no short forbidden set left and residual parity at least $\rho(f)/2$. It fixes at most $La=o(k)$ flags.

The ones on this leaf form the set $J$ in the claim. It has no zero subset since otherwise the residual function would vanish. A set of additional sites is forbidden precisely when some nonempty subset of those sites has signed sum equal to minus a subset sum on $J$. This identifies the minimal remaining forbidden sets with the stated family. Each has size greater than $L$, and the restriction argument applies again to the residual parity.
