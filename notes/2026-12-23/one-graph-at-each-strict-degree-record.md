# One graph at each strict degree record

The [finite Perron minimum](a-finite-perron-minimum-and-its-abel-sum.md#the-finite-test) can be restricted to at most $m$ graphs at length $m$ while preserving the equivalence with uniform exponential growth. Each nonsingleton has **exactly one simple nontorsion factor** in the gcd of its short returns. No two distinct roots of that factor have root-of-unity quotient. The near-square jumps required under failure persist in this smaller problem.

For the original optimization we also give a bound on the number of scales at which an extra nontorsion factor can occur. Cyclotomic factors are allowed throughout.

## A finite list

For a nontorsion algebraic unit $\alpha$ use the same transition law, with $T(y,z)=\Pr(y-\alpha z=B-B')$ for independent fair bits. Write $b=\ln k$ and $\delta=-\ln\rho(T)$ on a strongly connected set of $k$ vertices containing zero. For $k>1$ let $G$ be the monic gcd of the nonzero polynomials of walks from zero to zero of length at most $2k-1$, with labels as coefficients in ascending order.

For $d\ge2$ let $`h_d`$ be the least positive log Mahler measure of a unit of degree at most $d$, and put $`h_1=+\infty`$. Use the following list.

* Keep the singleton at zero.
* At each $2\le d\lt m$ with $`h_d\lt h_{d-1}`$, take the lexicographically first monic minimal polynomial $P$ attaining $`h_d`$, comparing coefficients in increasing order. Use any root $\alpha$ of $P$.
* Set $`K_d=\lceil\sqrt d\rceil\lceil\log_2(2d)\rceil^2`$. In $\mathbb Z[\alpha]$ take the strongly connected component of zero in the graph on all $y$ with $`|\sigma y|\le 2K_d`$ at every embedding $\sigma$.
* Discard a singleton duplicate. Keep a nonsingleton precisely when the product of the nontorsion irreducible factors of $G$, with multiplicities, equals $P$.

These are finite operations. The golden ratio gives $`h_d\lt\ln 2`$, so it suffices to search polynomials with coefficients bounded by $2^{d+1}$. The measure comparison uses algebraic numbers before taking logs. The embedding box is bounded in power coordinates by inverting the embedding matrix. The finite graph can also be transferred with its labels to the prime window of the original test whenever $k\le2^m$. The list size counts candidates, and does not bound the work of finding a degree record or building a graph.

No distinct conjugates of $\alpha$ have torsion quotient. Otherwise for some $q\ge2$ the field $E=\mathbb Q(\alpha^q)$ has index $e>1$ in $\mathbb Q(\alpha)$. The relative norm $\beta$ of $\alpha$ down to $E$ satisfies $\beta^q=\alpha^{eq}$. It is a nontorsion unit of degree at most $d/e$ and log measure at most $`h_d`$, by summing the positive log moduli over the embeddings of $E$. This contradicts strictness.

Write $V(m)$ for the minimum of $b+m\delta$ over the list, taking the smallest size at ties. Write $`b_j^\circ`$ for the chosen $b$ at $m=2^j$ and set $`v_j=V(2^j)/2^j`$, $`a_j^\circ=b_j^\circ/V(2^j)`$.

**Theorem.** The following are equivalent.

1. The first $`n=\lceil\log_2 p\rceil`$ powers of every multiplier of order at least $n$ in every sufficiently large prime field have at least $e^{cn}$ distinct binary sums for some absolute $c>0$.
2. $`\inf_j v_j>0`$.
3. $`\sup_{0\lt z\lt1}\sum_{j\ge0}a_j^\circ z^j\lt\infty`$.

Under failure, for every fixed $0\lt\epsilon\lt3$, there are arbitrarily large $j$ with

~~~math
 \boxed{\begin{aligned}
  b_j^\circ&\ge(3c_0-o(1))\,2^j(\ln j)^3/j^4,
  \\ b_i^\circ&\lt 2^{i-j}(j/i)^4
      (\ln i/\ln j)^{3-\epsilon} b_j^\circ\qquad(3\le i\lt j),
       \qquad c_0=9/(4(\ln2)^3).
 \end{aligned}}                                                       \tag{1}
~~~

In particular $`b_j^\circ\ge(2-o(1))b_{j-1}^\circ`$ at these jumps. The corresponding degree is at least $`(6c_0/\ln2-o(1))2^j(\ln j)^3/j^5`$.

## What the gcd costs in the original graph

These estimates apply to every nonsingleton graph in the original test. Write $g=\deg G$, $`H_G=\ln M(G)`$. A simple nontrivial return of length at most $k$ gives $G(0)=\pm1$ and the chosen algebraic realization gives a nontorsion factor of $G$. We claim

~~~math
       g(\ln2-\delta)\le b,\qquad
       \delta\ge(1-o(1))H_G\quad\text{as }\delta\to0.                 \tag{2}
~~~

For each vertex choose a path to zero with polynomial $`N_v`$ and a path from zero, both of length at most $k-1$. As in the [short return argument](a-finite-perron-minimum-and-its-abel-sum.md#a-finite-obstruction-on-the-return-words-of-an-optimizer), appending two different continuations to the path from zero shows $`N_v=a+XN_w\bmod G`$ on every edge $v\to w$ labelled $a$. Thus any two endpoints prescribe the sum of the digits modulo $G$. Write $`R_t(G)`$ for the collision entropy of $t$ ordinary fair bits in $\mathbb Z[X]/(G)$. The maximum probability for a difference of two such totals occurs at zero by Cauchy–Schwarz. Bounding row sums of $T^t$ gives

~~~math
                      R_t(G)\le b+t\delta .
~~~

For $t=g$ all binary readings are distinct, which proves the first inequality of (2).

First $`H_G\to0`$. Indeed the [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives

~~~math
      t\min(H_G,\ln\sqrt2)\le
         \min_M\big((t-\mathop{\mathrm{rank}}M)\ln\sqrt2+\ln\det M\big)
                                  \le48 R_t(G).
~~~

Here $M$ runs over lattices of width-$`t`$ multiples of $G$. For the lower bound put a basis in echelon form with distinct increasing degrees. Projection off earlier rows keeps the nonzero integral leading coefficient and divisibility by $G$ over the reals. Each resulting norm is at least $`e^{H_G}`$ by Parseval and Jensen. Let $t$ tend to infinity. Now the [weighted atom estimate (1)](weighted-binary-atoms-after-revealing-the-mask.md#a-bound-uniform-in-the-weights) with no erasures and unit weights gives $`R_t(G)\ge (1-Ce^{-c/H_G})tH_G`$, since collision entropy dominates negative log peak. This proves (2), including the cost of repeated factors.

The degree $d$ of a realization satisfies $d\le g$. Consequently $d\ge m$ implies $b+m\delta\ge m\ln2$ by (2) and the loop at zero. Such graphs cannot displace the singleton. The restriction $d\lt m$ can therefore be removed without changing the minimum or the smallest optimizing size. The same holds for the cutoff $k\le2^m$. In particular $V$ is the lower envelope of one fixed collection of lines.

## Enough strict records survive

The original minimum $W(m)$ is at most $V(m)$, so uniform exponential growth implies condition 2. Suppose it fails. Then $`h_d\to0`$ by the [ordinary growth equivalence](a-finite-perron-minimum-and-its-abel-sum.md#the-connection-with-ordinary-collision-probabilities). There are arbitrarily large $B=2^{2^n}$ with

~~~math
                            h_{B^2}\ge h_B/16.                          \tag{3}
~~~

Indeed otherwise the values along this sequence would be $O(16^{-n})$. The [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $`h_B\gg n^3/8^n`$, by applying it at a minimizing degree, which tends to infinity and is at most $B$.

For each such $B$ choose the first degree $d\le B$ attaining $`h_B`$. This is a strict record, $d\to\infty$, and its chosen polynomial has log measure $`H=h_B`$. Before the gcd check, the [confinement estimate (5)–(6)](a-quadratic-error-bound-for-truncating-neutral-carry-states.md#collision-exponents-on-finite-sets) gives

~~~math
      b\le d\ln(1+4K_d),\qquad
      \delta\le H+O(d/K_d^2)=(1+o(1))H .                              \tag{4}
~~~

Indeed the two matrix conventions are transposes by symmetry of the digits. The unrestricted collision rate is at most $H$ by the [embedding count](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input), and $`d/K_d^2=O((\ln d)^{-4})=o(H)`$ by the degree bound. These graphs are eventually nonsingletons.

By (2) and (4), $g=O(d\ln d)\le B^2$ eventually. If $G$ contained even one extra nontorsion factor, including a second copy of $P$, we would have

~~~math
        (1+o(1))H\ge\delta\ge(1-o(1))(H+h_{B^2})
                                     \ge (1-o(1))\tfrac{17}{16}H ,
~~~

a contradiction. Thus arbitrarily small slopes survive the gcd check. Each fixed surviving line gives $`\limsup v_j\le\delta`$, proving $`v_j\to0`$.

The [envelope inequalities (1)](a-finite-perron-minimum-and-its-abel-sum.md#from-graph-size-to-a-tauberian-estimate) apply verbatim to $V$, proving the equivalence with condition 3. The proof of the [record estimate (5)](a-finite-perron-minimum-and-its-abel-sum.md#only-jumps-approaching-a-square) uses just these inequalities, convergence to zero and the lower bound $`v_j\ge(c_0-o(1))(\ln j)^3/j^3`$, inherited from $W$. This gives (1). The degree assertion follows from $`b\le d\ln(1+4K_d)\le d(\tfrac12 j\ln2+O(\ln j))`$ at an optimizer.

## Exceptional scales for the unrestricted minimum

There is also a constraint on the original, unrestricted graphs. Assume failure, and write $`b_j`$ and $`\delta_j`$ for the intercept and slope at the smallest optimizing size for $W(2^j)$. Call $j$ exceptional if a graph at this size has at least two nontorsion factors in $G$ counted with multiplicity, or a realization $\alpha$ with

~~~math
      e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]\nmid q
                              \quad\text{for some }q\ge2 .
~~~

For nonexceptional $j$ every such graph has a single simple nontorsion factor and no prime-order quotient of distinct conjugates. Indeed a loss of degree at a prime $q$ would force $`e_q=q`$, giving a polynomial in $X^q$ excluded by the [section argument](a-finite-perron-minimum-and-its-abel-sum.md#a-finite-obstruction-on-the-return-words-of-an-optimizer).

There are $O((\ln J)^2)$ exceptional indices through $J$. If there are infinitely many, there are also infinitely many **nonexceptional** $i$ with

~~~math
  b_i-b_{i-1}\ge
       (c_0\ln2/16-o(1))\,2^i(\ln i)^2/i^3 .                         \tag{5}
~~~

To prove this, $`\delta_j\to0`$ and $`g\ll b_j\le 2^j\ln 2`$ by (2). Again (2) and the degree lower bound give $`\delta_j\ge(c_0-o(1))(\ln j)^3/j^3`$. At an exceptional index there exists a nontorsion unit $\beta$ of degree $O(2^j)$ with log measure at most $`(1/2+o(1))\delta_j`$. For two factors take the smaller. In the field case let $`e=e_q`$, $r=\gcd(e,q)$, and $\gamma$ be the relative norm of $\alpha$ to $\mathbb Q(\alpha^q)$. Choose $a,b$ with $ae+bq=r$. Then $\beta=\gamma^a(\alpha^q)^b$ belongs to that smaller field and $\beta^q=\alpha^{qr}$. Its log measure is at most $r/e$ times that of $\alpha$, and $r/e\le1/2$.

Put $`l_j=\lceil4\log_2 j\rceil`$. At $`m'=2^{j+l_j}`$ use the box of all embeddings of $\beta$ at parameter $\sqrt{m'}$. The same argument as (4) gives

~~~math
   \delta_{j+l_j}\le W(m')/m'
        \le (1/2+o(1))\delta_j+O(j^{-3})
        =(1/2+o(1))\delta_j .
~~~

Here the vertex contribution is $O(2^j\ln(m')/m')$. The slopes are nonincreasing. Greedily take the first sufficiently late exceptional index and thereafter the first one beyond each chosen interval $`[j,j+l_j]`$. Through $J$ there are $O(\ln J)$ chosen intervals because each completed one decreases the slope by a fixed factor and $`\delta_J\gg J^{-3}`$. Each covers $O(\ln J)$ indices, proving the count.

If the exceptional set is infinite there are arbitrarily late exceptional $j$ with no further one in $`(j,j+l_j]`$. Otherwise the gaps would eventually be $O(\ln j)$, contradicting the count. For some $i$ in this interval we have $`\delta_{i-1}-\delta_i\ge(1/2-o(1))\delta_j/l_j`$ by telescoping. Optimality at $2^{i-1}$ gives $`b_i-b_{i-1}\ge 2^{i-1}(\delta_{i-1}-\delta_i)`$, proving (5).

These results leave open whether the restricted list can have the jumps in (1). For the unrestricted graphs, a torsion quotient of composite order with every $`e_q`$ dividing $q$ is also left open.
