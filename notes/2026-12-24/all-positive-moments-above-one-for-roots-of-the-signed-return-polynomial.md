# All moments above one for the reciprocal roots of signed returns

## A bound at every prime

Let $p>2^{n-1}$ be an odd prime, $x$ of order at least $n$ modulo $p$, and $n\ge1$. Take the first $n$ powers starting at one. Write $d$ for the largest cardinality of a sublist with distinct binary sums and $\delta=d/n$.

For instance, let $Z(t)$ sum $`t^{|\mathop{\mathrm{supp}}v|}`$ over all signed returns $`\sum_{i<n}v_i x^i=0\bmod p`$, $`v_i\in\{-1,0,1\}`$. We impose **no condition on the number of plus and minus signs**. Write

~~~math
              Z(t)=\prod_{i=1}^n(1-t\xi_i).
~~~

This pads the reciprocal root list with zeros. We prove that for each fixed real $s>1$,

~~~math
       \boxed{\displaystyle
          \frac1n\sum_{i=1}^n|\xi_i|^s\ll_s\delta^{1-s}.}               \tag{1}
~~~

The reverse bound holds for $\delta$ sufficiently small. In particular, when $`n=\lceil\log_2 p\rceil`$, a uniform bound on **any one** of these moments is equivalent to uniform exponential growth of ordinary binary sums. Indeed the log count $S$ satisfies $d\ln2\le S\le d\ln(\mathrm e n/d)$ by [binary Sauer](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum). We have not proved that uniform bound.

More generally fix integers $r,K\ge1$ and a finite alphabet $\mathcal D$ of nonzero integer vectors in $[-K,K]^r$, with fixed nonnegative weights $`a_b`$ for $b\in\mathcal D$. The empty column $0$ has weight one. Define

~~~math
     Z(t)=\sum_{\substack{v\in(\{0\}\cup\mathcal D)^n
                       \\ \sum_i x^i v_i=0\ \mathrm{in}\ \mathbb F_p^r}}
           t^{|\mathop{\mathrm{supp}}v|}
                 \prod_{i\in\mathop{\mathrm{supp}}v}a_{v_i}.
~~~

For example, with all sign vectors in $`\{-1,1\}^r`$ and weights $2^{-r}$, a support has coefficient equal to the $r$-th power of the fraction of its signings returning to zero.

**Theorem.** For every fixed integer $A\ge4$ and every $R>0$,

~~~math
   \boxed{\displaystyle
      N(R)=\#\{i:|\xi_i|\ge R\}
           \ll_A \min\left(n,\frac nR,\frac{d}{(\delta R)^A}\right).}  \tag{2}
~~~

The constants throughout may depend on the fixed alphabet, weights, $K$ and $r$. Thus (1) holds in this generality, and $`\max_i|\xi_i|\ll_A d^{1/A}/\delta`$. If the alphabet contains a pair $b,-b$ both of positive weight, there are $\asymp d$ reciprocal roots in $[c/\delta,C/\delta]$ in modulus for all sufficiently small $\delta$, with suitable constants $`0<c<C`$. This gives the reverse bound in (1).

The main point is to remove the effect of short returns *before* using the circle average of $`\ln|Z|`$. Short returns can contribute substantially to $\ln Z(t)$ on the positive ray, even though a factor accounting for them has no nearby zeros.

## A factor with no zeros near the origin

It suffices initially to take $p>K$. On the $n$ positions form the graph $G$ joining any two positions occurring together in some primitive scalar return of size below $A$ with digits of magnitude at most $K$. Primitive means that no nonempty proper subset of its nonzero digits gives a return. By [the short equation theorem](short-equations-with-arbitrary-coefficients-at-every-prime.md#a-uniform-bound-up-to-translation), $G$ has bounded maximum degree $\Delta=\Delta(A,K)$. Indeed for fixed size and ordered digits and a specified position in the tuple, only boundedly many placements are possible.

Look at the connected components of the graph induced on the support of any word. Call a component neutral if the vector sum of its columns times the corresponding powers is zero. Let $`L_U(t)`$ count all words supported in a set $U$ with every component neutral, with the same weights as $Z$. Let $`N_G[B]`$ denote a set $B$ together with all its neighbors. For $i\in U$, splitting off the component at $i$ gives

~~~math
 L_U=L_{U\setminus\{i\}}+
         \sum_{C\ni i} a(C)t^{|C|} L_{U\setminus N_G[C]}.
~~~

Here $C$ ranges over connected neutral words in $U$ containing $i$, $`|C|`$ counts occupied positions, $a(C)$ is their product of weights, and neighborhoods use the support.

For some $\rho>0$ depending only on the fixed parameters and $A$, all $`L_U`$ are zero-free on $`|t|\le\rho`$ and

~~~math
            |L_{U\setminus B}(t)/L_U(t)|\le 2^{|B|}.                 \tag{3}
~~~

Indeed the sum of weights of connected words of size $l$ containing a given vertex is at most $`C_0^l`$. A walk of length $2(l-1)$ along a spanning tree suffices to describe the set, after which columns have bounded total weight per position. Starting from $`L_\varnothing=1`$, divide the recursion by $`L_{U\setminus\{i\}}`$. By induction on smaller sets and $`|N_G[C]|\le(\Delta+1)|C|`$, the sum on the right after division has modulus at most

~~~math
                 \sum_{l\ge1}(C_0|t|2^{\Delta+1})^l\le1/2
~~~

for $\rho$ small enough. This proves nonvanishing and the one-vertex estimate. Deleting vertices in sequence gives (3).

## Bounding the quotient by words with no short scalar returns

Let $V$ be all the sites. In each vector return remove every neutral component. What remains is a vector return $v$ whose components are all nonneutral, possibly the empty word. Conversely the removed part can be any word counted by $`L_{V\setminus N_G[\mathop{\mathrm{supp}}v]}`$. Thus by (3) for $`|t|\le\rho`$,

~~~math
   \left|\frac{Z(t)}{L_V(t)}\right|
          \le\sum_v (C_1|t|)^{|\mathop{\mathrm{supp}}v|},               \tag{4}
~~~

where the sum is over just these remaining words.

For each of the $r$ scalar coordinates of $v$, repeatedly remove primitive scalar returns of size below $A$ until none remain, in any fixed deterministic order. The residual scalar words $`u_1,\ldots,u_r`$ are returns containing no short nonempty returning subword. Put $`U=\bigcup_j\mathop{\mathrm{supp}}u_j`$. Every component of $v$ meets $U$. Otherwise it is entirely removed in each coordinate by zero subsums internal to the component, because each removed set induces a clique of $G$. That would make the component neutral.

For a given nonempty $U$ there are at most $`C_2^l`$ words of support size $`l\ge |U|`$ containing $U$ with every component meeting $U$. Choose one root in $U$ per component, using at most $`2^{|U|}`$ choices for the set of roots. In increasing root order specify a composition of $l$ into component sizes, using at most $2^l$ choices. For each root and size the spanning tree walk and the column assignments have at most exponentially many choices in that size. When $U$ is empty only the empty word occurs. Summing a geometric series in (4) and enlarging constants therefore gives

~~~math
       \left|Z(t)/L_V(t)\right|
             \le\sum_{u_1,\ldots,u_r}
                (C_3 |t|)^{|\bigcup_j\mathop{\mathrm{supp}}u_j|}         \tag{5}
~~~

for $`|t|`$ sufficiently small. We may now allow all tuples of scalar returns without short zero subsums.

Let $`B_j(\tau)`$ denote the sum on the right with $j$ words and activity $\tau$ in place of $`C_3|t|`$. Condition on the first $j-1$ words and call their union of supports $W$. On $W$ there are at most $`(2K+1)^{|W|}`$ choices of digits for the last word. Each choice prescribes a target on $V\setminus W$. The exclusion of short zero subsums passes to that restriction. By the [uniform estimate for every target](short-equations-with-arbitrary-coefficients-at-every-prime.md#removing-short-returns-at-every-input-and-every-target), for $`0<\tau\le\delta`$,

~~~math
   B_j(\tau)\le
      \exp(C_4 d(\tau/\delta)^A)\,B_{j-1}((2K+1)\tau).
~~~

This charges new positions only once even when many coordinates overlap. Iterate to $`B_0=1`$. With $`c_A>0`$ sufficiently small, (5) gives

~~~math
    \boxed{\displaystyle
       |Z(t)/L_V(t)|\le \exp(C_A d(|t|/\delta)^A)
                         \qquad (|t|\le c_A\delta).}                 \tag{6}
~~~

Also $Z$ and $`L_V`$ agree through degree $A-1$. Indeed a nonempty remaining word has a nonempty residual scalar return, hence has size at least $A$.

## Counting roots and proving sharpness

Apply Jensen's formula to the analytic quotient in (6), with value one at zero, on the circle of radius $`2/R\le c_A\delta`$. Each zero of $Z$ of modulus at most $1/R$ contributes at least $\ln2$. This gives $`N(R)\ll_A d(\delta R)^{-A}`$ there. For all $R>0$ apply Jensen directly to $Z$ using

~~~math
       |Z(t)|\le (1+|t|\textstyle\sum_b a_b)^n.
~~~

This gives $N(R)\ll n/R$, which also implies the previous bound when $`\delta R\le 2/c_A`$ after changing the constant. Include $N(R)\le n$ to obtain (2). For $p\le K$, $n$ is bounded and only finitely many polynomials occur, so enlarging constants suffices. Integrating $sR^{s-1}N(R)$ on the intervals cut at $1,1/\delta$ with $A>s$ proves (1).

Suppose now both $b$ and $-b$ have weight at least $a>0$. At positive $t$ we have $`Z(t)\ge F_1(2at)`$, where $`F_1`$ counts each support with the fraction of signings having both zero signed sum and zero sum of signs. This follows by using only the columns $b,-b$. By the [positive ray estimate (6)](the-rank-from-the-roots-of-the-signable-set-polynomial.md#two-estimates-on-the-positive-ray), for $`0<2at\le1`$,

~~~math
         \ln Z(t)\ge n\ln(1+2at)-C d\ln(2+2at/\delta).
~~~

Take $2at=L\delta$ for a sufficiently large fixed $L$ and then $\delta$ sufficiently small. This gives $\ln Z(t)\gg d$. Since $p>K$ in this range there is no singleton return and $`\sum_i\xi_i=0`$. The inequality $`\ln|1-z|\le-\Re z+|z|^2/2`$ yields

~~~math
          \sum_i|\xi_i|^2\ge 2t^{-2}\ln Z(t)\gg n/\delta.
~~~

By (2) the part below $c/\delta$ is $O(cn/\delta)$, and the part above $C'/\delta$ is $O((C')^{-2} n/\delta)$ by taking $A=4$. Choose $c$ small and $C'$ large. The remaining part requires $\gg d$ roots, while $N(c/\delta)\ll d$. This proves the annular assertion and the matching lower bounds.

## A uniform extension and the limit of the estimate

The upper bounds (1) and (2) also hold on any sublist of a fixed number of lists $`(c_j x^i)_{i<n}`$ with arbitrary nonzero multipliers. Keep $n,d,\delta$ from the single list and allow constants to depend on the number of lists. Pad the root list to the number of sites. The graph bound uses the list indices as well as the digits in the short equations. The iteration of (5) uses the [several-list estimate](short-equations-with-arbitrary-coefficients-at-every-prime.md#several-lists). All other steps of the upper bound are unchanged.

Neither the constants as $A$ increases nor (6) give a zero-free disk of radius proportional to $\delta$. Also, imposing a global constraint on the numbers of plus and minus signs would couple the components in (4). The argument does not give the same all-orders conclusion for that polynomial.
