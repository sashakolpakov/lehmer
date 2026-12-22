# The threshold for hitting a prescribed power coset

## The first width and the first exponent

Put $X=2^n$ and take an $n$-bit prime $p$. For $`x\in\mathbb F_p^\times`$ of order at least $n$ write

~~~math
 Y_m=\sum_{i=0}^{m-1}\{0,x^i\},\qquad S_m=\ln|Y_m|,
 \qquad B_q=(\mathbb F_p^\times)^q .
~~~

Fix $`0<a<1/1000`$. Use any prime divisor $q$ of $p-1$ with $X^a\le q\le X^{1/1000}$. We give both sides of the [one-hit bound](one-hit-in-a-multiplicative-coset-forces-ordinary-growth.md#an-estimate-uniform-in-the-multiplier) for ordinary sums, including a converse at a prescribed exponent.

**Theorem.** Outside $`O_a(X\exp(-(\ln n)^2))`$ primes the following conclusions hold simultaneously for these $q$ and all $x$ satisfying

~~~math
                    S_n\le n(\ln 2)/68 .
~~~

We have $`x\notin B_q`$. Put

~~~math
 L=\frac{S_n}{\ln(2+S_n)}+(\ln n)^2,\quad
 J_0=\lceil n(\ln n)^4\rceil,\quad m_0=\lfloor J_0/2\rfloor.
~~~

One can throughout use the smaller error parameter, up to an absolute factor,

~~~math
                        L_d=\frac{d}{\ln(2+d)}+(\ln n)^2,              \tag{1}
~~~

where $d$ is the degree of the [one-in-sixty-eight lift](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime). In particular $`L=o(S_n)`$, and also $L=o(\ln q)$ uniformly.

* The first width $\tau$ with $`Y_\tau\cap x^{n^2}B_q\ne\varnothing`$ satisfies

~~~math
             \boxed{\tau\ll n\ln^3 n,\qquad S_\tau=\ln q+O(L).}       \tag{2}
~~~

* At width $n$, let $`j_*`$ be the first positive integer $`j\ge J_0`$ with $`Y_n\cap x^j B_q\ne\varnothing`$. Then

~~~math
                  \boxed{\ln j_*=(\ln q-S_n)_++O(L).}               \tag{3}
~~~

  In particular $`j_*\le q/n^{10}`$. If $`S_n\ge\ln q+C L`$ then $`j_*=J_0`$ for a sufficiently large absolute $C$.
* Simultaneously for all $`1\le m\le m_0`$ with $`S_m\le n(\ln2)/4`$, the count at the fixed target satisfies

~~~math
 \boxed{\begin{aligned}
 S_m\le\ln q-C L&\ \Longrightarrow
                  \ |Y_m\cap x^{n^2}B_q|=0,
 \\ S_m\ge\ln q+C L&\ \Longrightarrow
                  \ |Y_m\cap x^{n^2}B_q|=
                         \frac{|Y_m|-1}{q}(1+O(e^{-L})).
 \end{aligned}}                                                       \tag{4}
~~~

  The same holds with any one prescribed $j=j(n,m,q)$ between $`J_0`$ and $q/n^{10}$, or a polynomial number of them, allowing the exceptional set to depend on the prescriptions.

Thus the single prescribed target is attained near the counting threshold even when the width is allowed to grow with the input. This gives no fixed upper bound for $\tau/n$. At a fixed $q$ the loss to be overcome is precisely the possibility that $`S_m`$ remains below $\ln q$ by more than the error at every fixed multiple of $n$ along a sequence.

## A common lift through the necessary widths

The one-in-sixty-eight theorem gives a nontorsion unit $\alpha$ reducing to $x$ with

~~~math
  d\le n/40,\qquad H=\ln M(\alpha),\qquad
                        nH+0.38d\le S_n.
~~~

The [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives $H\gg(\ln\ln n/\ln n)^3$, allowing for bounded degrees. Thus $`S_n\gg n/\ln^3 n`$ and $`L_d\ll L`$. By the [count of bounded-measure polynomials (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md), the number of candidates of each degree $d$ is $\exp(O(d/\ln(2+d)))$, including the choice of root.

We use prime ideals of $F=\mathbb Q(\alpha)$ with residue field $`\mathbb F_p`$. To ensure this for the given reduction, remove primes dividing the discriminant of any candidate minimal polynomial. Its log absolute value is at most $d\ln d+2(d-1)H$ by Hadamard. This deletion costs $X^{o(1)}$ primes and ensures $\mathbb Z[\alpha]$ is maximal locally at $p$.

Write $`Y_m(\alpha)`$ for the native set in $F$. In each such set through width $`m_0`$ take up to $\lfloor X^{1/4}\rfloor+1$ distinct elements, taking them all if possible. Remove prime divisors of the nonzero absolute norms of their pairwise differences. The log norms are at most $mH+d\ln(2m)$, so all candidates and widths together cost at most $X^{1/2+o(1)}$ primes. At the retained primes, whenever $`|Y_m|\le X^{1/4}`$, reduction from the full native set is bijective. Indeed if the native size exceeded the cutoff, the selected elements alone would already contradict this size for $`Y_m`$. The same bijection holds if the native size is at most the cutoff.

We record why $`S_m`$ must cross $\ln q+C L$ by width $O(n\ln^3 n)$. Every nontorsion algebraic unit satisfies

~~~math
                        \ln|Y_m(\alpha)|\gg m/\ln^3(2m).
~~~

For each fixed unit and width reduce at a sufficiently large prime splitting completely in its splitting field. Such primes exist, for example by the [prime ideal count](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md) applied to this fixed field at arbitrarily large bit lengths. The order is at least $m$ after excluding the prime divisors of the norms of the first $m$ powers minus one. The one-in-sixty-eight theorem at width $m$ and the degree bound above give the asserted lower bound for the reduction, hence also for the native set, with an absolute constant. Now take $m$ a sufficiently large constant times $n\ln^3 n$, still below $`m_0`$. Either $`|Y_m|>X^{1/4}`$ or the bijection applies. Both alternatives give the required crossing.

## A second moment for prescribed labels

Fix one of the candidates and a width $`m\le m_0`$ with $`|Y_m(\alpha)|\le X^{1/4}`$. Here $L$ is computed using the native count at $n$, also assumed to be within the original cutoff and to satisfy the lift inequality. In the next assertions let $B$ denote either $L$ or $`L_d`$. In both cases $B\ge(\ln n)^2$, $B=o(n)$ and the candidate count at the given degree is $\exp(O(B))$.

We allow a prescribed additive shift $b\in F$, a quotient of algebraic integers whose log positive parts at every embedding are at most $n^4$, with $b=0$ permitted. Put

~~~math
       U=(b+Y_m(\alpha))\setminus\{0\},\qquad N=|U|.
~~~

For each candidate, $m$ and $q$ one may prescribe up to $e^{B}$ such shifts in advance of the prime and place. Write $\bar U$ for the reduced set. For $J\subset\mathbb Z/q\mathbb Z$ of size $R>0$ put

~~~math
                T(J)=\#\{(u,j)\in\bar U\times J:u\in x^j B_q\},
                  \qquad \lambda=NR/q.
~~~

For any lists of at most $e^B$ prescribed $J$ per shift, simultaneously outside the exceptional set of the theorem,

~~~math
 \boxed{\begin{aligned}
        \lambda\ge e^{C B}&\ \Longrightarrow
                     \ T(J)=\lambda(1+O(e^{-B})),
        \\ \lambda\le e^{-C B}&\ \Longrightarrow
       \ \text{every hit lifts to a member of }U
                       \text{ multiplicatively dependent with }\alpha .
 \end{aligned}}                                                       \tag{5}
~~~

The lists can depend on the candidate, $n,m,q$. We use the union of the exceptions for the two choices of $B$. Any fixed constant multiple of $B$ in the log list sizes is allowed on increasing $C$.

First exclude primes where the chosen denominators or nonzero numerators of elements in these sets vanish on reduction. Clearing the shift denominator gives integral presentations with log positive parts $O(n^4)$, so each removed norm has polynomially many prime divisors. Even allowing $X^{1/1000}$ choices of $q$, the total cost is at most $X^{1/4+1/1000+o(1)}$. Together with the previous deletions this costs at most $X^{1/2+o(1)}$ primes. The surviving reductions of $U$ are injective.

Here are two elementary estimates on the ranks used in the moment. Write $h$ for absolute logarithmic height. Every nontorsion element of $F^\times$ has $h\gg1/(d\ln^3(2d))$ by the degree bound for units and the bound $h\ge(\ln 2)/d$ for nonunits. The latter follows from the finite valuations and the product formula.

* In a rational span of rank at most two in $F^\times$ modulo torsion, there are polynomially many elements of height $O(n^5)$. To see this for any finite sample, put their vectors of log absolute values at all places in one real space using the union of their finite supports. Weight the coordinates by the local degrees divided by $2d$. The $\ell^1$ norm is $h$ by the product formula. The real span has dimension at most two, and distinct vectors have polynomial inverse separation by the height lower bound. Packing in that span suffices, since the kernel consists of roots of unity and has size at most $2d^2$ by $\varphi(k)^2\ge k/2$.
* Every independent list of $t\le3$ such elements stays independent in $F^\times/(F^\times)^q$. Otherwise distribute the $q$ multiples of a nonzero dependence vector modulo $q$ among $\lfloor(q/2)^{1/t}\rfloor^t$ equal boxes in $[0,q)^t$. Subtract two in one box. The resulting nonzero integral vector of size $O(q^{1-1/t})$ gives a product which is a $`q`$th power. A root in $F$ would be nontorsion of height $O(n^5 q^{-1/t})$, impossible. Conversely a dependence modulo torsion gives a dependence modulo $`q`$th powers, by dividing the exponents by their gcd modulo torsion and using $q>2d^2$.

Sample a uniform degree-one place of $`F(\mu_q)`$ of rational prime norm in $(X/2,X]$, omitting the primes discarded so far. For any one or two tests that $u\alpha^{-j}$ is a $`q`$th power on reduction, with $u\in U$ and $`0\le j<q`$, the probability of simultaneous success is

~~~math
                         q^{-r}(1+O(X^{-1/50})),                     \tag{6}
~~~

where $r$ is the rank of these elements modulo $`q`$th powers in $F$. The same estimate holds for the test on $\alpha$ alone. To verify this, the norm from $`F(\mu_q)`$ preserves the classes injectively as its degree over $F$ divides $q-1$. Adjoining $`q`$th roots of the test elements has relative degree $q^r$ by the [radical degree argument (4)](quotients-of-the-collision-exponents-at-one-prime.md#the-law-for-several-multiplicative-labels). The tests impose complete splitting despite $F$ itself possibly being nonnormal. Indeed the extension over $`F(\mu_q)`$ is a splitting field and at the sampled places the radicands are units and $p\ne q$. Lifting simple roots gives the claim about splitting.

The degree upstairs is at most $d q^3$. For the log discriminant, write each radicand as $c/e$ with integral $c,e$ of log positive sizes at most $O(n^4+q)$, using that $\alpha$ is a unit. Use the polynomials $T^q-1$ and $T^q-ce^{q-1}$ in the tower formula. As in the [single-target estimate](one-hit-in-a-multiplicative-coset-forces-ordinary-growth.md#a-prime-ideal-count-for-a-single-target), the log discriminant divided by the field degree is bounded by $O(n\ln n+q^2(n^4+q))$, using the polynomial discriminant bound at each step. Hence the degree and log discriminant are at most $`X^{6/1000+o(1)}<X^{1/150}`$. The [uniform prime ideal count (1)](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md) in the two fields gives (6), since all the previous deletions together affect at most $X^{1/2+3/1000+o(1)}$ places in either field.

Discard from $U$ the polynomially many elements dependent with $\alpha$ and call the remaining set $U'$. For $u\in U'$ and $j\in J$ the class of $u\alpha^{-j}$ is nonzero modulo $`q`$th powers by independence of $\alpha,u$. For every $u$ there are at most $n^{O(1)}$ choices of $v\in U'$ in the rational span of $\alpha,u$ modulo torsion. Outside this span every pair of shifted tests is independent, by applying the rank estimate to $\alpha,u,v$. Inside the span, write the classes additively modulo $`q`$th powers,

~~~math
                           [v]=A[u]+D[\alpha],\qquad A\ne0 .
~~~

For each $j$ the two tests on $u\alpha^{-j}$ and $v\alpha^{-j'}$ can be dependent only for $j'=Aj+D$ modulo $q$. Thus the total number of dependent pairs of tests is at most $n^{O(1)}NR$, even for an arbitrary set of exponents.

Let $T'$ count the tests passed on $U'\times J$. Center each indicator at $1/q$. By (6) an independent pair contributes $O(X^{-1/50}/q^2)$ in expectation to the square, and a dependent pair contributes $O(1/q)$. Consequently

~~~math
 \boxed{\displaystyle
 \mathbb E(T'-|U'|R/q)^2\ll n^{O(1)}\lambda+X^{-1/50}\lambda^2,
                \qquad \mathbb E T'\le2\lambda .}                    \tag{7}
~~~

To pass from probabilities to exceptional rational primes, a reduction of $\alpha$ at a degree-one place above $p$ with $q\mid p-1$ gives $`[F(\mu_q):F]\ge(q-1)/d`$ places in the sample, since that place splits completely in the cyclotomic extension. All tests have the same outcome at these places. Thus a failure probability $P$ costs at most $O(XdP/(nq))$ primes. We use only $`\sum_{q\le X^{1/1000}}1/q\ll n`$. In particular (6) for $\alpha$ alone, summed over all candidates and $q$, excludes at most $X^{1-a+o(1)}$ primes to ensure $`x\notin B_q`$. This deletion is made after the probability calculations.

At all remaining primes each deleted element of $U$ contributes at most once, since the cosets $`x^jB_q`$ are distinct. In the upper regime of (5) these elements change both count and main term by at most $n^{O(1)}$. By (7) the failure probability for the centered estimate with threshold $e^{-B}\lambda$ on $U'$ is

~~~math
                  \ll e^{2B}\big(n^{O(1)}/\lambda+X^{-1/50}\big).
~~~

In the lower regime the probability of a hit on $U'$ is at most $2\lambda$. Choose $C$ large enough that the factors $\exp(O(B))$ for candidates at each degree and for the lists, as well as the polynomial factors, leave a bound $O(\exp(-2(\ln n)^2))$ after summing these costs with weight $d/(nq)$. Explicitly the degree-dependent costs are absorbed using $d/\ln(2+d)\ll B$, the polynomial costs using $B\ge(\ln n)^2$, and the second error using $B=o(n)$ uniformly. This proves (5).

## All intervals and the first hit

One can also choose $J$ **after** seeing the reduction. For every cyclic interval of length $R$ the estimate

~~~math
 \boxed{\displaystyle
      N(R/q)^2\ge e^{C B}
           \quad\Longrightarrow\quad
                    T(J)=\frac{NR}{q}(1+O(e^{-B}))}                  \tag{8}
~~~

holds simultaneously, on increasing $C$. In particular at $N\ge q^2 e^{C B}$ it gives all individual classes.

Indeed, for a dyadic scale $`R_0\le R<2R_0`$ take a cyclic grid of spacing $`\max(1,\lfloor R_0e^{-2B}\rfloor)`$ allowing a shorter final spacing. If the spacing is one, use the exact interval. Otherwise round both endpoints inward or outward, allowing the full circle as an outer interval. The sizes are $R(1+O(e^{-2B}))$ and the number of grid intervals needed for this scale is $`O((q/R_0)e^{4B})`$ by counting starts and endpoints within $`3R_0`$ steps. Use (7) on these intervals, all of size comparable to $`R_0`$. The first error after this union is at most

~~~math
                 n^{O(1)}e^{6B}q^2/(NR_0^2),
~~~

and the second is $O(e^{6B}qX^{-1/50})$. The latter is still a fixed power saving. Sum as before over scales, candidates, shifts and quotient primes, retaining only scales on which the premise of (8) is possible. The two rounded counts bound the original count by inclusion, proving (8).

Now take $b=0$ and $`m\le m_0`$. For a deleted nonzero reading $u$ dependent with $\alpha$, write $`\alpha=\zeta_1\gamma^l`$, $`u=\zeta_2\gamma^k`$ for a generator $\gamma\in F$ of the group generated by the two elements modulo torsion, with roots of unity $`\zeta_i\in F`$ and $l>0$. Here $\gamma$ is a nontorsion unit since a positive power is a unit. With $`H_F=d h`$ we have

~~~math
     l H_F(\gamma)=H,\qquad
     |k|H_F(\gamma)=H_F(u)\le m H+d\ln m.
~~~

The degree bound gives $l\ll\ln^3 n$ and

~~~math
                |k|/l\le m+d\ln m/H\le J_0/2+o(J_0).
~~~

An actual hit forces $lj\equiv k\bmod q$, since $`x\notin B_q`$ and every root of unity here has trivial image in the quotient of order $q$. For $`J_0\le j\le q/n^{10}`$ we have $`0<lj-k<q`$, a contradiction. Thus the lower regime of (5) in this interval excludes **all** hits. This proves (4), allowing a change in $C$ since $`\ln(|Y_m|-1)=S_m+O(1)`$.

For (2), use that $`S_m`$ increases by at most $\ln 2$ per step and the crossing already proved. At the first width with $`S_m\ge\ln q+C B`$ we still have $`S_m\le n(\ln2)/4`$, since $B=o(n)$. Hence (4) forces the hit by that width. The other half of (4) rules it out while $`S_m\le\ln q-C B`$.

For (3), at width $n$ let $`N=|Y_n|-1`$. Test the two intervals starting at $`J_0`$ of lengths

~~~math
      \left\lfloor q e^{-C B}/N\right\rfloor,\qquad
      \left\lceil q e^{C B}/N\right\rceil .
~~~

Omit the first if empty. These are prescribed by the native count and both end below $q/n^{10}$ for large $n$, because $`B=o(S_n)`$ and $`S_n\gg n/\ln^3 n`$. The first contains no hit and the second contains one by (5). This proves (3), including the conclusion at $`J_0`$ itself when the second length equals one.

The width statement also gives a test without assuming any upper bound on the full binary rate in advance. For multipliers failing the initial cutoff the desired growth is automatic. For those passing it, a bound $\tau\le C' n$ would give $`S_n\gg_a n/\lceil C'\rceil`$ by (2) and block concatenation. The converse construction with a fixed small unit in the [one-target test](one-hit-in-a-multiplicative-coset-forces-ordinary-growth.md#one-binary-sum-and-one-fixed-target) explains why obtaining that width uniformly remains the essential step.
