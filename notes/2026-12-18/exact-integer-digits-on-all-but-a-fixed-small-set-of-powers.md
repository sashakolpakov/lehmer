# Exact integer digits on all but a fixed small set of powers

The [integer box estimate](approximating-a-growing-integer-box-by-common-binary-changes.md) allows a small number of edits depending on a random target. Here we put **all** the edits on **one fixed set** and allow **every target**, even one chosen after seeing the starting words.

## The result in a prime cycle

Suppose there is no $\delta>0$ giving at least $\exp(\delta m)$ distinct ordinary binary sums of the first $m=\lceil\log_2 p\rceil$ powers of every multiplier of order at least $m$, for all sufficiently large primes $p$. Use the [sequence with injective middle digits](approximating-a-growing-integer-box-by-common-binary-changes.md#a-growing-box-with-distinct-readings), with

~~~math
      m=k^2,\qquad N=k\lceil\log_2 k\rceil^2,\qquad
      b=h_N/N\to0,\qquad C(z)=\sum_{i=0}^{k-1} z_i x^i\pmod p .
~~~

Here $h_N$ is the entropy of an ordinary fair binary sum on $N$ consecutive powers, in nats. Use the left and right intervals $[-N-k,-k)$ and $[2k,2k+N)$. Choose independent fair binary starting words on those intervals.

**Theorem.** Take any positive integer radii $R,q$ satisfying

~~~math
                           R/q\to0,\qquad qb\to0 .
~~~

With probability tending to one there is a set $J\subseteq[0,k)$ of size $o(k)$ with the following property.

For **every** integer prescription $y\in[-R,R]^{[0,k)\setminus J}$ there is an integer vector $z\in[-q,q]^k$ agreeing with $y$ outside $J$. Both starting words can be changed to new binary words so that both their readings increase by $C(z)$.

The starting words and $J$ are fixed before any prescriptions. The coefficients on $J$ can vary with the prescription. Distinct prescriptions give distinct displacements by injectivity of $C$ on $[-q,q]^k$. The proof even splits the outside positions into colors such that in each color the two increases are equal and on each side the floor of the base-two logarithm of the local representation count is unchanged.

In particular **any** $R$ with $Rb\to0$ works by taking $q=\lceil\sqrt{R/b}\rceil$. We correct rounding errors on one block of coordinates using successively smaller scales. Then we correct new blocks without disturbing any of the previous blocks.

## From paired colors to differences

Allocate at most $q$ pairs of colors. Color each outside position independently. Give each of the two colors in pair $j$ probability $p_j$ at every site, with $2\sum_jp_j\le1$. Leave unused sites unchanged. Choose for that pair a uniform auxiliary middle row $V_j$ and its bitwise complement, independently between pairs and independently of all outside data.

Let $F_j$ be the set of binary rows $w$ such that both replacements $V_j\mapsto w$ and $\mathbf 1-V_j\mapsto\mathbf 1-w$ are feasible. Feasibility for a color means keeping both totals of the outside reading plus its middle reading, and both outside count labels. These are the [observations in (4)](approximating-a-growing-integer-box-by-common-binary-changes.md#each-color-can-use-the-entire-middle). Put $D_j=k\ln2-\ln|F_j|$. Let $S$ be the set of allowed coefficient vectors in $[-q,q]^k$ with these color restrictions. Then

~~~math
       \mathbb E D_j\le 8kb/p_j+4\ln(N+1),\qquad
            \sum_j(F_j-F_j)\ \subseteq\ S .                          \tag{1}
~~~

Sums of sets here use integer addition. Indeed the conditional entropy of $V_j$ given the two observations and the coloring is at most $\mathbb E\ln|F_j|$. Given the row and coloring, the observations are independent, so their joint information about $V_j$ is at most the sum of their individual informations. For either one use the cited calculation with thinning probability $p_j$. On each side the gain is at most $(k+k)b/p_j$, by thinning the middle and the gap at that probability. The labels cost at most $2\ln(N+1)$ per color.

For the inclusion, pick any $w,w'\in F_j$. Use $w$ in the first color and the complement of $w'$ in the other. The two changes add to $C(w'-w)$. Distinct pairs use disjoint outside sites. No actual extra middle bits enter the outside words.

## Keeping only four letters

Suppose some coordinates have already been assigned, with $n>0$ left. Take a batch $B$ of $s=4\ell-1$ pairs. In each $F_j$ for $j\in B$, fix all earlier coordinates at values giving a largest fiber. Its restriction $G_j$ to the remaining sites has

~~~math
                     n\ln2-\ln|G_j|\le D_j
~~~

by averaging over the fixed bits. Thus differences of words from these fibers vanish on the earlier sites.

Put $T=\sum_{j\in B}G_j$ and divide each digit of each word of $T$ by $\ell$, rounding down. Denote the resulting family in $`\{0,1,2,3\}^n`$ by $U$. We claim

~~~math
        \ln\frac{4^n}{|U|}\le
           3\sqrt{\frac{2n}{s}\sum_{j\in B}D_j}.                     \tag{2}
~~~

The loss has no logarithm of the alphabet size before rounding.

Use the [column coupling (2)](approximating-a-growing-integer-box-by-common-binary-changes.md#a-coupling-for-many-subsets-of-the-cube) with rows uniform on the $G_j$. In each column, given the previous columns and the active set of rows, the sum is uniform on an interval of length $a+1$, where $a$ is the active count. Its rounded digit has maximum probability at most $\ell/(a+1)$. For $u=(s-a)/s\le1/2$ its entropy deficit from $\ln4$ is therefore at most

~~~math
                  \ln\frac{s+1}{a+1}\le-\ln(1-u)\le2u.
~~~

For $u>1/2$ it is at most $\ln4\le3u$. Apply the entropy chain rule to the rounded digits, conditioning further on the past full columns and current active set. The expected inactive fraction averaged over the columns is at most $\sqrt{2\sum_{j\in B}D_j/(ns)}$ by that coupling. Entropy is at most log support, proving (2).

## Common coordinates across several scales

Say that $U$ realizes a set of coordinates if its projection there contains every four-letter word. If $I$ is formed by retaining each coordinate independently with probability $1/4$, then

~~~math
                    \Pr(U\text{ realizes }I)\ge |U|/4^n.             \tag{3}
~~~

Split $U$ into four last-letter sections. Let $P$ be their union and $Q$ their intersection on the first $n-1$ coordinates. We have $|U|\le3|P|+|Q|$ by counting extensions. If the last site is absent it suffices to realize the other sites in $P$. If present it suffices to realize them in $Q$. Induction proves (3), starting at $n=0$.

The realization events for different families are decreasing in the same set $I$, so their intersection has probability at least the product of their probabilities. Indeed two decreasing functions of a single bit have nonnegative covariance. Condition on the last bit, use induction for the remaining bits and apply the single-bit fact to the conditional means. Iteration gives the product bound.

If a list of nonempty families has total log density deficit $D=\sum_U\ln(4^n/|U|)$, then **one** coordinate set realized in all of them has size at least

~~~math
                          n/4-\sqrt{n(D+1)/2}.                      \tag{4}
~~~

The lower tail below that threshold has probability at most $e^{-D-1}$ by the bounded differences inequality, whereas the intersection has probability at least $e^{-D}$.

## One stage of exact correction

Take a power of two $L$ and a separate batch of $4\ell-1$ pairs for each $\ell=L,L/2,\ldots,1$. Construct the fibers and rounded families above, and choose the common set of new coordinates given by (4). These batches can add **any vector with entries between $-3L$ and $3L$** on this set while contributing zero on all earlier coordinates. On the other sites each entry of the contribution is smaller than $8L$ in absolute value.

Process the batches in decreasing order of $\ell$. At the start of a step, each outstanding integer on the new set has magnitude at most $3\ell$. Round it to the nearest multiple $a\ell$, $-3\le a\le3$. Write each $a$ as a difference of two digits from $0,1,2,3$. The two entire digit patterns are available on the new set. Choose a lift of each in the sum of the fixed fibers and take their difference. It vanishes on all earlier sites. On the new sites it differs from the rounded request by at most $\ell-1$ per entry. For $\ell>1$ the error after the step is at most

~~~math
                 \ell/2+(\ell-1)< 3(\ell/2),
~~~

as required for the next step. At $\ell=1$ both the rounding and lifting errors are zero. On all other sites use $\sum_{\ell}(4\ell-1)<8L$. Every difference so used belongs to $\sum_{j\in B}(F_j-F_j)$, as required by (1).

## Allocating the outside positions

Round $R$ up to a power of two $R_0<2R$ and take $t=\lfloor\log_4(q/(16R_0))\rfloor$. Then $t\to\infty$. Use stages $h=0,\ldots,t-1$ with $L_h=4^hR_0$. Allocate all batches in advance. The number of pairs needed is smaller than $8\sum_{h<t}4^hR_0<q$.

For every pair $j$ in a batch of scale $\ell$ use

~~~math
                           p_j=\frac{c}{\sqrt{q\ell}}
~~~

for a sufficiently small absolute $c>0$. This allocates more sites to each color at the finer scales. For every fixed $\gamma>0$, summing two geometric series gives

~~~math
       \sum_{h\lt t}\ \sum_{\ell=1,2,4,\ldots,L_h}
                   (\ell/q)^\gamma=O_\gamma(1).                     \tag{5}
~~~

In particular $2\sum_jp_j\le8c\sum_{h,\ell}\sqrt{\ell/q}\le1$ for a suitable $c$.

Bound the sum of the log deficits in (2) over **all** batches by

~~~math
                  D_*=\sum_B 3\sqrt{\frac{2k}{|B|}\sum_{j\in B}D_j}.
~~~

This bound applies simultaneously to any choices of earlier coordinates. By (1), Jensen and (5),

~~~math
 \begin{aligned}
   \frac{\mathbb E D_*}{k}
      &\ll \sum_{h,\ell}\left[
          \sqrt{bq}\,(\ell/q)^{1/4}+\sqrt{\ln(N+1)/k}\right]
      \\ &\ll\sqrt{bq}+(1+\ln q)^2\sqrt{\ln(N+1)/k}=o(1).
 \end{aligned}                                                       \tag{6}
~~~

Indeed $b\ge k\ln2/N$ by middle injectivity, so $q=O(\ln^2 k)$. In particular $`D_*=o(k)`$ with probability tending to one, by Markov.

## Fixing the exceptional set before the request

On this event choose the coordinate sets in stage order by the fiber construction. If $n_h$ is the number of unassigned coordinates before stage $h$, (4) gives

~~~math
     n_0=k,\qquad
     n_{h+1}\le \tfrac34 n_h+\sqrt{k(D_*+1)/2}.
~~~

Stop if no coordinates remain. Thus $`n_t\le (3/4)^t k+4\sqrt{k(D_*+1)/2}=o(k)`$. Let $J$ be these last $n_t$ coordinates. All choices so far precede the request.

Now prescribe any entries of magnitude at most $R$ outside $J$ and implement the corrections in the same stage order. At stage $h$ the magnitude of each entry still needed on its new sites is bounded by

~~~math
           R_0+8\sum_{i\lt h}4^i R_0
                =R_0+\tfrac83(4^h-1)R_0\le3L_h .
~~~

Each stage therefore succeeds and leaves the earlier entries unchanged. All coordinates, including those on $J$, have magnitude at most $q$ at the end, since we have used at most $q$ differences of binary rows. The remaining pairs may contribute zero. This proves the theorem for the experiment including the auxiliary rows and coloring. The asserted property of the starting words alone follows by forgetting these choices.

## A small list of possible corrections

There is a choice for which the entire list of corrections has subexponential size in $k$. Put $u=\ln(1/b)$ and take

~~~math
                 q=\lfloor 1/(bu^8)\rfloor,\qquad
                 R=\lfloor q/u^8\rfloor .
~~~

Both $\ln R$ and $\ln q$ are asymptotic to $u$. By (6) we have $`\mathbb E D_*/k=O(u^{-4})`$, since $u=O(\ln\ln k)$. With probability tending to one $`D_*/k\le u^{-3}`$. Also

~~~math
          (3/4)^t=O(u^{-8\log_4(4/3)})=o(1/u).
~~~

Thus $|J|\ln(2q+1)=o(k)$. There are at most $e^{o(k)}$ possible corrections on $J$ for **all** the prescriptions together. In particular, some one correction works for at least $(2R+1)^{k-|J|}e^{-o(k)}$ prescriptions. The theorem itself still covers every prescription if the correction can be chosen from this list.

## A necessary inequality at every pair of frequencies

Write $A_0,B_0$ for the two outside sets of positions, $I=[0,k)$ and $`\|a\|_p`$ for the absolute value of the centered representative of $a\bmod p$ divided by $p$. Set

~~~math
                   W_E(\xi)=\sum_{i\in E}\|\xi x^i\|_p .
~~~

The **same** $J$ must satisfy, for every $\xi,\eta\in\mathbb F_p$,

~~~math
 \boxed{\displaystyle
   \min\left\{\tfrac13, R\,W_{I\setminus J}(\xi+\eta)\right\}
      \le W_{A_0}(\xi)+W_{B_0}(\eta)+q W_J(\xi+\eta).}                \tag{7}
~~~

Indeed multiply the two reading changes by $\xi$ and $\eta$ respectively and add. The triangle inequality bounds the phase norm of every prescribed sum, before adding its correction, by the right side of (7). To get the left side choose signs making all the centered increments nonnegative, with up to $R$ copies of each. If any single increment has norm at least $1/3$, use it alone. Otherwise stop when their running sum first reaches $1/3$, in which case it stays below $2/3$. If the threshold is never reached, use every copy.

This is an obstruction formulated using only the positions and the multiplier. It allows choosing the frequencies **after** seeing $J$. It complements the [sum of squares test](simultaneous-fourier-concentration-after-reserving-middle-sites.md#a-deterministic-inequality-at-every-pair-of-frequencies), which takes a maximum over individual sites on the left.

## The remaining obstruction

To prove uniform exponential growth it would suffice to rule out this projection property on the stated sequence. The exceptional coordinates carry the remaining freedom. Their number is small compared with $k$, but their locations and values can still determine which exact displacements are possible. The proof gives no way yet to set all those values to zero.

There is a limitation to any argument using only the sizes of the $F_j$. For even $k$, take all $F_j$ to consist of all words of weight $k/2$. Each deficit is at most $\ln(k+1)$ since the central binomial coefficient is at least $2^k/(k+1)$. Yet every vector in the sum of the differences has coordinate sum zero. Prescribing $R$ on every site outside $J$ requires $q|J|\ge R(k-|J|)$, even if we use all $q$ pairs. A proof that eliminates such corrections will have to use additional information about the actual powers or their changes.
