# A directed cycle in the ordinary difference set

At an $n$-bit prime $p$ take $x$ of order at least $n$. Put

~~~math
 Y=\sum_{i=0}^{n-1}\{0,x^i\},\quad D=Y-Y,\quad
 D^\times=D\setminus\{0\},\qquad
 S=\ln |Y|,\quad s=S/n,\quad \lambda=\ln p .
~~~

The [first binary shift test](from-two-disjoint-binary-shifts-to-the-first-repeated-sum.md) chooses a power of two large enough to separate two copies of $Y$. Here we need only a **single doubling** of a difference from the original word.

## A finite graph with one parameter

For an integer $k\ge2$ draw an edge from $f$ to $g$ in $D^\times$ whenever

~~~math
         g=(2f)c_1+(2f)^2c_2+\cdots+(2f)^{k-1}c_{k-1},
                 \qquad c_i\in D .                                   \tag{1}
~~~

Allow loops. All operations are in the prime field.

**Uniform exponential growth is equivalent to the existence of an absolute $k$ for which this graph always has a directed cycle** at all sufficiently large bit lengths. It suffices to force a cycle at arbitrarily large bit lengths, at all but a vanishing fraction of the primes and only at primitive roots.

In fact under uniform growth every vertex has an outgoing edge for large enough fixed $k$. Indeed $`|Y|^k>p`$ forces two different tuples in $Y^k$ to have equal readings at $2f$. Subtract and divide out the first power where they differ. The first nonzero difference gives $g$ up to sign. Every finite nonempty directed graph with no sink has a directed cycle.

Under failure, put $n=2^j$ and take **any** pair minimizing $`|Y|`$. Outside a set of $j$ with finite reciprocal sum, define $`k_*`$ as the first $k$ producing a directed cycle. Then

~~~math
             \boxed{\displaystyle k_*=(1+o(1))\lambda/S.}           \tag{2}
~~~

In particular the lower bound in (2) rules out cycles of *any* length. We prove an additional restriction on all paths.

## The arithmetic of one edge

We will use the same edges with $2$ replaced by $2^t$ for a positive integer $t$, giving the edge weight $t$. Use a nontorsion algebraic unit $\beta$ of degree $d$ and log measure $H$ reducing to $x$, with $nH\le S$. In the following estimates assume $d\ln n=o(S)$ and $`S<\lambda/3`$. The degree and size hypotheses will be checked for each application.

Take the native ternary sums at $\beta$ as lifts of $D$. Every such sum has conjugate moduli bounded by

~~~math
             B_\sigma=n\max(1,|\sigma\beta|^{n-1}),
             \qquad \sum_\sigma\ln B_\sigma\le S+d\ln n .
~~~

The lifts are unique since the norm of a nonzero difference between two lifts has log absolute value at most $`S+d\ln(2n)<\lambda`$ eventually. Write $\widetilde f$ for the lift of $f$. If

~~~math
            k(S+d\ln n)+(k-1)td\ln2+d\ln k<\lambda ,                 \tag{3}
~~~

the weighted edge identity holds for the lifts. Indeed at one embedding the absolute error is bounded by $`k 2^{(k-1)t} B_\sigma^k`$, so a nonzero error would have absolute norm strictly below $p$ despite reducing to zero.

Write $O=\mathbb Z[\beta]$. For $f\in D^\times$ set

~~~math
         v(f)=\max\{j\ge0:\widetilde f\in2^j O\}.
~~~

Each weighted edge satisfying (3) implies $\widetilde g\in2^t\widetilde f O$, so

~~~math
       v(g)\ge v(f)+t,\qquad
       v(g)\le (S+d\ln n)/(d\ln2).                                   \tag{4}
~~~

The latter follows by taking norms. Thus (3) rules out every cycle and bounds the total weight of any path. Even a terminal vertex is easy to identify in the lift. Take a difference of maximal absolute norm. No edge can leave it, since norms increase by a factor of at least $2^{td}$.

## Applying the edge bound

Under failure use the [degree estimates on the minimizing pairs](products-of-consecutive-binary-sums-up-to-the-prime-size.md#degree-estimates-on-the-original-minimizing-pairs). Outside the stated exceptional set they provide the required lift with $s\to0$, $nH\le S$, $d\ln n=o(S)$ and $\lambda/S\ll(\ln n)^3$. Thus (3) holds with $t=1$ throughout $2\le k\le(1-\epsilon)\lambda/S$ for every fixed $`0<\epsilon<1`$. This and the pigeonhole upper bound prove (2).

For the version about primitive roots, suppose growth fails and fix $k$. Apply the [fixed-unit construction](fractional-shifts-of-ordinary-windows-at-one-primitive-root.md#choosing-the-primitive-root) with $H$ so small that $`(k+4)H<\ln2`$ and the [native lower bound](../2026-12-20/primitive-root-readings-from-independent-units.md#exact-binary-partitions-through-width-kn) applies. At a fixed positive fraction of the primes of each sufficiently large bit length, some primitive root reduces one of a fixed finite list of units of this measure. The whole binary partition survives by the norm bound on differences and $nH\le S\le nH+O(\ln n)$ by native growth and box packing. Thus (3) holds with $t=1$ since $d$ is bounded. This proves the converse for the weaker hypothesis as well.

## Counting endpoints by the entire path

Keep the minimizing hypotheses of (2). Let $a$ be the first positive shift with $`|Y+2^aY|=|Y|^2`$. By [the shift bounds (3)](from-two-disjoint-binary-shifts-to-the-first-repeated-sum.md#where-the-first-successful-shift-lies),

~~~math
                     ad\ln2=S+O(d\ln n),\qquad a/\ln n\to\infty .
~~~

Give the graph all weights $1\le t\le a$. Fix $`0<\epsilon<1`$ and at weight $t$ allow all edges (1) with $2$ replaced by $2^t$ and

~~~math
              k\le \frac{(1-\epsilon)\lambda}{S(1+t/a)} .
~~~

Thus (3) holds uniformly, and even the smallest allowed upper cutoff tends to infinity. For each integer $0\le T\le a$ let $N(T)$ count the vertices at the end of some path of total weight at least $T$. Allow paths of length zero. For every fixed $`0<\eta<1`$ we claim

~~~math
   \boxed{\displaystyle
      \ln N(T)=(1-T/a)S+o(S)
                         \quad(0\le T\le(1-\eta)a).}                \tag{5}
~~~

In fact one can require a particular list of positive integer weights $`t_1,\ldots,t_l`$ of sum $T$ with $l\ln n=o(a)$. The same lower estimate holds even for paths taking just the consecutive vertices

~~~math
             f,\ 2^{t_1}f,\ 2^{t_1+t_2}f,\ \ldots,\ 2^T f
                      \quad\text{in }D^\times .                     \tag{6}
~~~

Thus for every $l=o(a/\ln n)$, in the original graph with just weight one there are $\exp(S-o(S))$ starts of a chain of $l$ ordinary doublings staying entirely inside $D^\times$. Here the upper estimate on the number of starts is just $`|D|\le\exp(S+o(S))`$.

For the upper bound in (5), every endpoint lifts to $2^T O$ by (4). Distinct lifts differ by an element of absolute norm at least $2^{Td}$. By [box packing](the-height-and-distribution-of-all-projection-slopes.md#two-volume-bounds) with the radii $`B_\sigma`$, their number is at most

~~~math
           C^d\max(1,\exp(S+d\ln n-Td\ln2)).
~~~

This bound uses the entire path, independently of its length or the polynomials on its edges.

For the converse map $`(y_0,\ldots,y_l)\in Y^{l+1}`$ to the list

~~~math
                   (y_i-2^{t_i}y_{i-1})_{1\le i\le l}.
~~~

The log number of options for the $`i`$th difference is at most $`S+t_i d\ln2+O(d\ln n)`$ by packing the native box with radii $`(1+2^{t_i})B_\sigma`$. Thus a single fiber contains at least

~~~math
                 \exp(S-Td\ln2-O(ld\ln n))
                    =\exp((1-T/a)S-o(S))
~~~

tuples. Subtract one fixed tuple from each other tuple in that fiber. The nonzero differences have exactly the form (6) since the first coordinate and the image determine the whole tuple. Both starts and endpoints are distinct across these choices. The coefficient $`c_1=1`$ belongs to $D$, so each step is a valid edge. For (5) itself one step of weight $T$ suffices if $T>0$.

The lower bound also shows that the longest weighted path has total weight $(1+o(1))a$, by (4). The graph therefore has many paths even though a directed cycle would contradict the lift.

## A lower bound without the failure hypothesis

For every fixed $`0<\epsilon<1`$ there is a constant $`C_\epsilon`$ such that outside at most $2^{(1-\epsilon/2+o(1))n}$ of the $n$-bit primes, **every** eligible multiplier satisfies

~~~math
              \boxed{\displaystyle
                S\ge\frac{(1-\epsilon)\lambda}{k_*+C_\epsilon}.}     \tag{7}
~~~

Here $`k_*`$ refers to the original weight-one graph. This gives $`k_*=(1+o(1))\lambda/S`$ along every sequence with $s\to0$ outside a single density-zero set of primes, by taking the union of the exceptional sets for $\epsilon=1/m$, $m\ge2$, each starting sufficiently late to have relative size at most $2^{-m}$, and using the pigeonhole upper bound. The argument works whether or not there is such a sequence. It counts possible failures of an individual edge identity and therefore incurs no factor for the length of a cycle.

Put $\tau=\epsilon/10$. At any input with $s\le\rho$ for a sufficiently small fixed $\rho=\rho(\epsilon)$ there is a nontorsion unit $\beta$ of degree at most $n$ and log measure at most one reducing to $x$, with native binary count at most $\exp((1+\tau)S)$. Indeed use the [all-prime lift through its first fiber estimate](a-totient-obstruction-at-minimizing-multipliers.md#the-degrees-of-all-the-possible-factors). Its native log count is $S+O(ne^{-c/s})$ and the measure claim follows there from (5). Also $`|D|\le\exp((1+\tau)S)`$ by the [fixed digit estimate (1)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-threshold-for-counting-the-whole-support), since $D$ is a translate of $Y+Y$.

For an integer $2\le k\le n$ put $`V=(1-\epsilon)n\ln2/(k+C_\epsilon)`$. Take $`C_\epsilon`$ sufficiently large that $V\le\rho n$ and $`4V<n`$. We only test pairs with $`S<V`$. A possible lift has a nonzero signed relation of width $\lfloor4V\rfloor$ because that many sites have more than $\exp((1+\tau)V)$ binary words. Here $S\ge\ln n$ by the order, so we ignore $V\le\ln n$. Consequently there are at most $n 3^{4V}$ candidate units from these polynomials. Retain only those of degree at most $n$, log measure at most one and native binary count at most $\exp((1+\tau)V)$.

For each candidate let $`D_0`$ be its native signed sums. First remove primes identifying distinct members of $`D_0`$ on reduction. There are at most $\exp(4(1+\tau)V)$ ordered pairs to check per candidate, by the bound on its binary count. On all remaining inputs $`|D_0|=|D|\le\exp((1+\tau)V)`$ for the relevant lift. We may thus restrict the next step to candidates satisfying this sharper bound.

For each remaining candidate exclude primes at which a nonzero algebraic integer of the form

~~~math
                     g-\sum_{i=1}^{k-1}(2f)^ic_i,
                           \qquad f,g,c_i\in D_0 ,
~~~

reduces to zero. There are at most $\exp((k+1)(1+\tau)V)$ choices per candidate. Each nonzero value tested in either step has log absolute norm $O(n^2\ln n)$ by the embedding bounds with $d,k\le n$ and $H\le1$. Thus each removes only polynomially many rational primes, allowing all choices of reduction. The log total removed over both steps and all $k$ is bounded by the maximum over $k$ of

~~~math
       (4\ln3+(k+2)(1+\tau))V+O(\ln n)
                      \le (1-\epsilon/2)n\ln2+O(\ln n)
~~~

for large enough $`C_\epsilon`$. Every edge at the tested inputs now lifts exactly, and (4) rules out a cycle. If (7) failed, $`k=k_*`$ would have $`S<V`$ and $k\le n$ by $S\ge\ln n$, a contradiction.

For completeness an all-prime estimate follows without the sieve. With absolute constants,

~~~math
             \boxed{\displaystyle
              k_*\,s\left(1+\frac{s^{1/3}\ln n}{\ln(1/s)}\right)
                         \gg 1 .}                                     \tag{8}
~~~

It suffices to work as $s\to0$. The same all-prime lift and (6) of the cited degree estimate give $H\ll s$ and $d\ll ns^{4/3}/\ln(1/s)$. Suppose the left side of (8) tended to zero. The pigeonhole bound gives $`k_*\le n`$ for large $n$. Then $`k_*(nH+d\ln n)=o(n)`$, so the norm arguments proving uniqueness of signed lifts and exact lifting in (3) apply directly with $nH$ in place of $S$ and $t=1$. A directed cycle at $`k_*`$ is impossible by strict increase of the divisibility in (4). This proves (8).

We have not forced a cycle for a bounded number of coefficients.
