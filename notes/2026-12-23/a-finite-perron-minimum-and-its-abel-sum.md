# A finite Perron minimum and its Abel sum

In a prime cycle one can optimize over directed graphs instead of counting all binary words. A graph pays for the number of vertices and for the exponential cost of staying inside. We prove that the **fraction spent on vertices**, summed over dyadic lengths, tests uniform exponential growth. The unnormalized charges, divided by the word lengths, are always summable.

## The finite test

For a positive integer $m$ use $B=2^{m+10}$. Take all primes and multipliers

~~~math
      2^{B^3}\lt p\le 2^{B^6},\qquad
      \mathop{\mathrm{ord}}_p(x)\ge\lceil\log_2 p\rceil.
~~~

Take any set $`C\subseteq\mathbb F_p`$ containing zero, with at most $2^m$ elements. Use the matrix

~~~math
   T(y,z)=
    \begin{cases}
      1/2 & y-xz=0,
      \\ 1/4 & y-xz=1\text{ or }-1,
      \\ 0   & \text{otherwise}
    \end{cases}\qquad(y,z\in C).
~~~

Require that its directed graph be strongly connected. Write $\rho$ for its Perron root. Set

~~~math
      W(m)=\min\{\ln |C|-m\ln\rho\}.
~~~

Equivalently maximize $`\rho^m/|C|`$, a comparison of real algebraic numbers. The singleton gives $W(m)\le m\ln2$. Take a smallest optimizing set and denote its size by $k(m)$. At $m=2^j$ define

~~~math
      w_j=\frac{W(2^j)}{2^j},\qquad
      a_j=\frac{\ln k(2^j)}{W(2^j)} .
~~~

The desired growth bound is for the ordinary binary sums at **all** sufficiently large primes, with length $`n=\lceil\log_2 p\rceil`$ and multiplier order at least $n$. The much larger prime window here makes the graph comparisons exact.

**Theorem.** The $k(2^j)$ are nondecreasing, the $`w_j`$ are positive and nonincreasing, and $`0\le a_j\le1`$. For every $J\ge1$,

~~~math
 \boxed{\displaystyle
      \tfrac12\sum_{j=0}^{J-1}a_j
       \ \le\ \ln\frac{w_0}{w_J}
       \ \le\ \sum_{j=1}^{J}a_j .}                                    \tag{1}
~~~

In particular

~~~math
 \boxed{\begin{aligned}
   &\sum_{j\ge0}\frac{\ln k(2^j)}{2^j}<\infty,
   \\ &\text{uniform exponential growth}
       \quad\Longleftrightarrow\quad
         \sup_{0\lt z<1}\sum_{j\ge0}a_j z^j<\infty .
 \end{aligned}}                                                        \tag{2}
~~~

We also show that under failure the optimized cost is asymptotic to the smallest ordinary collision entropy at the same length. The comparison remains sharp if the graph must work for **all periodic masks**.

## The same graphs at every larger cutoff

For a nontorsion algebraic unit $\alpha$ use finite subsets $C$ of $\mathbb Z[\alpha]$ containing zero with the same graph law, replacing $x$ by $\alpha$. We claim that $W(m)$ is exactly the minimum over this common collection **with no size cutoff**. More precisely the lists of rooted graphs with at most $2^m$ vertices in the two models coincide, with edges labelled by $0,1,-1$.

Write $`k=|C|`$. The singleton is immediate. Otherwise choose, from each vertex $v$, a path to zero of length at most $k-1$, using the empty path at zero. Its labels give a polynomial $`N_v(X)`$ with coefficients in $`\{-1,0,1\}`$ in ascending order. Thus $`v=N_v(x)`$, or $`v=N_v(\alpha)`$ in the second model. The complete graph information is given by the vanishing or nonvanishing of

~~~math
                    N_v(X)-a-X N_w(X),\qquad a=0,1,-1,                \tag{A}
~~~

and distinctness by the differences $`N_v-N_w`$. There is a nonzero ternary polynomial vanishing at the multiplier. Indeed follow a simple return from zero via a different vertex, of length at most $k$. Its first label is nonzero.

Starting with a prime graph, remove powers of $X$ from that polynomial and choose an irreducible monic factor $P$ vanishing at $x$. With $d=\deg P$ and $H=\ln M(P)$ we have $d\le k$, $P(0)=\pm1$ and $H\le(\ln k)/2$ by Parseval and Jensen. A root $\alpha$ is nontorsion since a cyclotomic polynomial of degree $d$ has order at most $2d^2$, smaller than the required order. For each test polynomial $g$ in (A) or a distinctness test,

~~~math
          \ln|\mathop{\mathrm{Norm}}(g(\alpha))|
                   \le d\ln(3k)+kH<\ln p
~~~

when the norm is nonzero. Thus every test has the same outcome at $x$ and at $\alpha$, since a nonzero norm divisible by $p$ is impossible. This gives the graph in characteristic zero.

In the other direction the same return gives the same bounds for the minimal polynomial $P$ of $\alpha$. A prime in the required window with a root of $P$ of order above $B^{14}$ exists by the [prime construction following (5)](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input). To see the size conditions directly, the roots of the ternary return polynomial after removing initial zeros have modulus at most two. With $Y=2^{B^3}$ and $Z=Y^6$ the value argument there uses $`(Z-2)^d\le |P(a)|\le(3Z)^d`$ for $`Z<a\le2Z`$. It leaves at least $Y/(7d)$ primes above $Y$. For each $r\le B^{14}$ the nonzero norm of $\alpha^r-1$ has log at most $d\ln2+rH$. The sum of those bounds divided by $\ln2$ is smaller than $Y/(7d)$ since $d\le B$ and $H\le(\ln B)/2$. This excludes all short orders, and $(3Z)^d\le2^{B^6}$. The same norm test preserves all edges, missing edges, and distinct vertices.

Finally every graph has $\rho\le1$, so $k>2^m$ cannot improve on the singleton. This proves the claim, including equality of optimizing sizes. It also gives a smaller finite description without a prime window. Use the irreducible nontorsion factors of the ternary return polynomials through length $2^m$ and subsets of values of the finite lists of $`N_v`$ at those factors, retaining only strongly connected graphs. The singleton is always included.

## From graph size to a Tauberian estimate

The common collection makes $W$ the lower envelope of lines $b+u\delta$ with $`b=\ln |C|`$ and $\delta=-\ln\rho$. Each line has nonnegative slope and intercept. Also $W(m)>0$ because the singleton has $\rho=1/2$ and all other graphs cost at least $\ln2$. Comparing optimizers at two increasing arguments shows their slopes are nonincreasing and intercepts nondecreasing. Dividing each line by the argument shows $`w_j`$ is nonincreasing.

Use an optimizer at $m=2^j$ at length $2m$, and then the optimizer at $2m$ at length $m$. This gives

~~~math
       \frac{a_j}{2} w_j
          \ \le\ w_j-w_{j+1}
          \ \le\ a_{j+1} w_{j+1}.
~~~

The first inequality summed as written gives the unconditional bound $`\sum_j 2^{-j}\ln k(2^j)\le 2w_0`$. Divide the lower bound by $`w_j`$ and the upper bound by $`w_{j+1}`$ to bound $`\ln(w_j/w_{j+1})`$ between $`a_j/2`$ and $`a_{j+1}`$. This proves (1). Consequently the Abel sums in (2) are bounded exactly when $`\inf_j w_j>0`$, by monotone convergence. The comparison over different lengths used both directions of graph transfer.

## The connection with ordinary collision probabilities

For a nontorsion algebraic unit $\alpha$ denote by $`R_m(\alpha)`$ minus the log probability that two independent fair binary words of length $m$ have the same reading. Let $r(m)$ be its minimum over such units. This minimum is attained because there are finitely many word partitions. It also equals the minimum over the prime window of the test. Any binary collision gives a ternary polynomial of degree below $m$ and the same norm and reduction arguments preserve the whole partition. In the absence of collisions the cost is the largest possible, $m\ln2$.

For $`W_*(m)`$ use the same optimization but replace $-\ln\rho$ by the worst decay rate over all periodic masks, as in [the state cost theorem](the-state-cost-of-surviving-every-binary-mask.md#one-set-for-all-lengths-and-patterns). This is a comparison quantity. No optimization over periods is needed for the coefficients in (1). Since graph transfer preserves the edge labels, it works for this quantity too. We have

~~~math
       r(m)\le W(m)\le W_*(m),\qquad
       W_*(m)=(1+o(1))r(m)\quad\text{if }r(m)/m\to0.                 \tag{3}
~~~

The first inequality is [the endpoint bound (6)](the-state-cost-of-surviving-every-binary-mask.md#sharpness-at-a-low-rate). For the last take a minimizing unit. Its ordinary log support is at most $96r(m)$ by the [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Apply [the simultaneous upper estimate (8)](the-state-cost-of-surviving-every-binary-mask.md#sharpness-at-a-low-rate). The resulting graph costs $o(m)$ and hence fits the cardinality cutoff.

If uniform growth holds with rate $c>0$, a block argument gives log support at least $cm$ at length $m$ for every nontorsion unit. If all its words of length $m$ give distinct readings this is immediate since $c\le\ln2$. Otherwise the unit is a root of a ternary polynomial. Take arbitrarily large reducing primes with a root of order at least their bit length $n$ by the prime construction. The log support there at length $n$ is at most $\lceil n/m\rceil$ times the native log support at length $m$. Let $n$ tend to infinity. Thus $r(m)\ge cm/96$.

Conversely, [failure of uniform growth](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums) supplies fixed nontorsion units of arbitrarily small log measure $H$. At any such unit of degree $d$ the [embedding count](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) gives $r(m)\le mH+d\ln(8m)$. First let $m$ tend to infinity, then let $H$ decrease to zero. This gives $r(m)/m\to0$, hence $`w_j\to0`$ by (3). This completes (2).

## The size of the possible divergence

Unconditionally, as $J$ tends to infinity,

~~~math
                \sum_{j=1}^J a_j\le
                       6\ln J-6\ln\ln J+O(1).                         \tag{4}
~~~

It suffices to check the unbounded case. At $m=2^j$ take a minimizing unit for $r(m)$. Its log support $S$ satisfies $S\le96 r(m)=o(m)$. The unit has degree below $m$ by a ternary collision. Its log measure $H$ is at most $S/m$ by [the fitted bound (5)](the-state-cost-of-surviving-every-binary-mask.md#sharpness-at-a-low-rate) since the minimal polynomial divides the fitted one. Take stride $t=\lfloor m(\ln2)/(300S)\rfloor$. The [fixed cutoff upper estimate (4)](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) gives a pass at width $B=m^4$. Indeed $tH\le(\ln2)/300$ and $mt(t+1)\ln(8B)/B=o(1)$ since $S\ge\ln2$ and $t\le m$. Thus $`t\le T_{4j}\ll(j/\ln j)^3`$. Hence $`w_j\ge r(m)/m\gg(\ln j/j)^3`$. Now apply (1) through $J+1$.

The unconditional summability in (2) uses the larger denominator $2^j$. Replacing it by $W(2^j)$ is exactly the step that would establish uniform growth.

## Only jumps approaching a square

Write $`b_j=\ln k(2^j)`$ and set $`c_0=9/(4(\ln2)^3)`$. Here are two restrictions on the possible divergence.

**Fixed power.** Fix $`1<\kappa<2`$. In the Abel sum in (2) one may retain only indices with $k(2^j)>k(2^{j-1})^\kappa$. One may further require $`a_j\ge1/(j(\ln j)^2)`$ for $j\ge3$.

Indeed the last deletion has summable cost. Suppose the retained series converges at one, so in particular $`a_j\to0`$ along the jumps above power $\kappa$. At every other index the comparison preceding (2) gives

~~~math
              a_j\le(\kappa/2)(1+a_j)a_{j-1}.
~~~

Choose $\eta>0$ so that $`\lambda=(\kappa/2)/(1-\kappa\eta/2)<1`$. If $`a_{j-1}\le\eta`$, this gives $`a_j\le\lambda a_{j-1}`$. By (4) one can start with $`a_i\le\eta`$ arbitrarily late, after all subsequent jump values are also below $\eta$. Summing the resulting geometric bounds between jumps proves convergence of the full series. The reverse implication follows by positivity.

**A power tending to two.** Fix $`0<\epsilon<3`$. Under failure, there are arbitrarily large $j$ such that simultaneously

~~~math
 \boxed{\begin{aligned}
   b_j&\ge(3c_0-o(1))\,2^j\frac{(\ln j)^3}{j^4},
   \\ b_i&<2^{i-j}\left(\frac ji\right)^4
           \left(\frac{\ln i}{\ln j}\right)^{3-\epsilon} b_j
                        \qquad (3\le i\lt j).
 \end{aligned}}                                                       \tag{5}
~~~

In particular at these indices

~~~math
 k(2^j)> k(2^{j-1})^{\,2(1-1/j)^4(\ln j/\ln(j-1))^{3-\epsilon}} .
~~~

A single upper bound by this power for all sufficiently large $j$ satisfying the first size threshold with any fixed constant below $`3c_0`$ would prove uniform growth.

To see this, under failure the unit minimizing $r(m)$ has log support $o(m)$. Apply (5) of [the state estimate](the-state-cost-of-surviving-every-binary-mask.md#sharpness-at-a-low-rate) to get $r(m)\ge(1-o(1))mH$ with $H$ at least the log measure of this unit. The latter tends to zero, so its degree goes to infinity and is below $m$. The [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) with $`I_\beta\le2/3`$ gives

~~~math
                w_j\ge(c_0-o(1))(\ln j)^3/j^3 .
~~~

Since $`w_j\to0`$, telescoping the upper bound on $`w_j-w_{j+1}`$ gives $`w_j\le\sum_{i>j}2^{-i} b_i`$. Now $`\sum_{i>j}(\ln i)^3/i^4\sim(\ln j)^3/(3j^3)`$ by integration. Thus

~~~math
            \limsup_{j\to\infty}\frac{j^4 b_j}{2^j(\ln j)^3}
                                  \ge 3c_0 .
~~~

Take strict records of $`j^4 b_j/(2^j(\ln j)^{3-\epsilon})`$ starting at three. This quantity is unbounded, and replacing any index by the first maximizing index through it can only increase the quotient in the last display. This proves (5).

## The degree must change at these jumps

For any graph optimizing at $m=2^j$ and of size $k(m)$, let $`d_j`$ be the degree of **any** of its realizations by a nontorsion unit $\alpha$ in characteristic zero. Write $\delta=-\ln\rho$. Then

~~~math
       d_j(\ln2-\delta)\le b_j
                   \le d_j\left(\tfrac12\ln m+O(1)\right).           \tag{6}
~~~

For the lower bound use the endpoint estimate on the first $`d_j`$ positions, where all binary sums are distinct. For the upper bound let $`h_2`$ be the exact collision rate at $\alpha$. The endpoint estimate at arbitrary lengths implies $`\delta\ge h_2`$. Use the [confinement estimate (5)–(6)](a-quadratic-error-bound-for-truncating-neutral-carry-states.md#collision-exponents-on-finite-sets) with all embeddings and $K=\sqrt m$. The transition convention there gives the transpose of the present matrix by symmetry of the digits. The component of zero gives a competitor with cost at most

~~~math
           d_j\ln(1+4\sqrt m)+mh_2+O(d_j).
~~~

Compare with $`b_j+m\delta`$ to obtain (6).

Thus at the records (5) the degree is at least

~~~math
               (6c_0/\ln2-o(1))\,2^j(\ln j)^3/j^5 .
~~~

Moreover for any fixed $\gamma>0$, at $`i=j-\lceil(1+\gamma)\log_2 j\rceil`$ the earlier degree satisfies $`d_i/d_j=O(j^{-\gamma})`$. Indeed $`\delta_i\le w_i\to0`$ gives $`d_i\ll b_i`$, while (5) gives $`b_i\ll j^{-1-\gamma} b_j`$ and (6) gives $`b_j\ll j d_j`$. Consequently a fixed algebraic source cannot supply both optimizers. Ruling out (5) with changing sources remains open.

## A finite obstruction on the return words of an optimizer

There is an exact restriction on the graphs in (5) that does not use an asymptotic error. Let a graph attaining $W(m)$ have $k>1$ vertices. Write $D(X)$ for the polynomial of a walk from zero to zero, with the successive labels in ascending order. Use just the walks of length at most $2k-1$. For any integer $q\ge2$ form all the sections

~~~math
        D_a(T)=\sum_{i\ge0} [X^{a+qi}]D(X)\,T^i,\qquad 0\le a\lt q .
~~~

**Claim.** The sections of these walks, taken together, have no common nonzero root of infinite multiplicative order. Only $`2\le q<k`$ need checking, since a simple nontrivial return of length at most $k$ gives a nonzero constant section for $q\ge k$. In particular **no** algebraic realization of an optimizer with $k>1$ has minimal polynomial of the form $P(X^q)$ for $q\ge2$.

Indeed suppose the common root is $\beta$. A nonzero ternary section, after removing any initial zero coefficients, shows that $\beta$ is an algebraic unit. The hypothesis says each short return vanishes modulo $X^q-\beta$. Choose the paths $`N_v`$ to zero used in (A), and choose paths from zero to $v$ also of length at most $k-1$. For any edge $v\to w$ with label $a$, append to this latter path either $`N_v`$ or the edge followed by $`N_w`$. Both walks have length at most $2k-1$. Subtract and cancel the common power of $X$, which is invertible modulo $X^q-\beta$. This gives

~~~math
                     N_v=a+X N_w\pmod{X^q-\beta}.
~~~

Write the coefficient vector of each remainder as $`(u_0(v),\ldots,u_{q-1}(v))`$. These coefficients belong to $\mathbb Z[\beta]$. Then on each edge

~~~math
       u_0(v)=a+\beta u_{q-1}(w),\qquad
       u_i(v)=u_{i-1}(w)\quad(1\le i\lt q).
~~~

The set $C'$ of values of $`u_0`$ has fewer than $k$ elements. The zero vertex and any different vertex reached in one step from zero both have first coordinate zero by the second equality. Use the graph at $\beta$ on $C'$ with the same digit probabilities, restricting to the component of zero.

Along a return of length $qn$ the projected values obey $`u_0(v_i)=a_i+\beta u_0(v_{i+q})`$ after padding by zero loops at the end. The first $q$ projected values are zero, since iterating the second equality gives $`u_0(v_i)=u_i(v_0)`$ for $`i<q`$. Thus each of the $q$ residue lists gives a length-$`n`$ return from zero to zero inside the smaller graph. In particular its vertices are in the retained component. The lists of random digits are independent and a digit sequence from zero determines at most one path. Writing $T'$ for the smaller matrix gives

~~~math
                    T^{qn}(0,0)\le \big((T')^n(0,0)\big)^q .
~~~

The components are irreducible and have a positive loop at zero. Taking $qn$-th roots and passing to the limit gives $\rho(T)\le\rho(T')$. The smaller graph strictly improves the objective, a contradiction. If the original minimal polynomial were $P(X^q)$, every return would be divisible by $P(X^q)$ and all its sections would vanish at the $q$-th power of the original unit. This proves the final assertion.

Consequently the remaining jumps in (5) would have to occur among graphs passing this finite exclusion at **every** stride.
