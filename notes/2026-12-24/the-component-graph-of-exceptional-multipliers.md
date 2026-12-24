# The component graph of exceptional multipliers

## A graph at one prime

Let $p$ be an $n$-bit prime, $R=\lceil e^{\sqrt n}\rceil$, $0\le\tau\le0.17$. Take the vertices of order at least $n$ in $`\mathbb F_p^\times`$ for which

~~~math
         E(x)=\sum_{i=1}^n\{0,\ldots,R\}(x^i-x^{-i})
                   \quad\text{satisfies}\quad \ln|E(x)|\le\tau n .
~~~

Join different vertices $x,y$ exactly when $`\mathop{\rm ord}_p(y/x)\le\sqrt n`$. One can also use the induced graph on vertices satisfying the stronger [spacing condition](a-uniform-error-for-the-number-of-exceptions-in-one-coset.md#the-finite-bound) $D(x)\le\tau n$.

**Theorem.** For all sufficiently large $n$, at every prime, both graphs have components of size $O(\sqrt n)$. There is an absolute $`\tau_0>0`$ such that for $`\tau\le\tau_0`$ **every component is a clique**. In other words, an arbitrary chain of edges between exceptional multipliers forces the ratio between the endpoints to have order at most $\sqrt n$. This also holds, outside $o(2^n/n)$ primes, if one admits edges up to order $\sqrt p\exp(-\sqrt n)$ in forming the chain. The bound on the order of the ratio of the endpoints stays $\sqrt n$.

Write $`B_n(\tau)`$ for the largest component size over $n$-bit primes. The limit of $`B_n(\tau)/\sqrt n`$ exists and is convex as a function of $\tau$. It has the [formula below](#a-convex-limit-for-component-sizes). Uniform exponential binary growth is equivalent to $`B_n(\tau)=o(\sqrt n)`$ at some fixed positive threshold. The unconditional $O(\sqrt n)$ estimate leaves this distinction open.

## Lifting an entire path

Choose at each vertex an [irreducible polynomial from the sine determinant](a-determinant-of-sines-for-the-shortest-signed-sum.md#an-inverse-estimate-above-the-degree-ten-example). Work above one prime over $p$ in a common splitting field, and choose for every vertex a corresponding unit $`\beta_x`$ reducing to it. The degree $`d_x`$ and log measure $`H_x`$ satisfy

~~~math
        d_x\le0.35\sqrt n,\quad H_x\le0.171,\qquad
        H_x+(1-O((\ln n)/\sqrt n))d_x/(2\sqrt n)\le\tau .             \tag{1}
~~~

On an edge of order $h$ the [simultaneous lift](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#all-the-exceptions-in-one-coset-lift-together) gives $`\beta_x^h=\beta_y^h`$. The quotient has order exactly $h$ because its reduction does. Thus throughout an entire component the units differ by roots of unity. No error accumulates along the path because the lifts were chosen once.

Let $m$ be the least common multiple of the edge orders in a component, using one for an isolated point. Then $m\mid p-1$ and the $m$-th powers of all lifts agree. Apply [common radical removal](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#removing-a-common-radical) repeatedly, until all the resulting units are in $`K(\mu_{m/t})`$, where $`K=\mathbb Q(\beta_x^m)`$ and $t\mid m$ is the product of the radical degrees removed. Write

~~~math
          F=\{\beta_x^t:x\text{ in the component}\},\qquad
          J=|F|,\quad D=\max_{z\in F}\deg z,\quad H=\max_{z\in F}H_z .
~~~

Thus the original component has at most $tJ$ vertices and $tD\le0.35\sqrt n$. All log measures were preserved. The [orbit count (4)](a-uniform-error-for-the-number-of-exceptions-in-one-coset.md#counting-all-the-small-orbits) gives $J\ll(1+\ln D)^6$, since its proof needs only the degree and measure bounds and membership in the stated field. This proves the size bound.

For two members of $F$, let $q$ be the order of their ratio. Write $k=[K:\mathbb Q]$ and $`s=[K(\mu_{m/t}):\mathbb Q(\mu_{m/t})]`$. The orbit of that ratio over $K$ has size at most $(D/k)^2$. The acting group has index $k/s$ in the full group of automorphisms of the roots of unity of order dividing $m/t$. Hence

~~~math
       \varphi(q)\le (k/s)(D/k)^2
             \le (D/s)^2\ll (1+\ln D)^6 ,
       \qquad q\ll(1+\ln D)^{12},                                    \tag{2}
~~~

by [the abelian degree estimate (3)](a-uniform-error-for-the-number-of-exceptions-in-one-coset.md#counting-all-the-small-orbits) and $\varphi(q)\ge\sqrt{q/2}$. For large enough $D$, all such $q$ are below $D$. Choose $`\tau_0`$ small enough that the degrees through this fixed cutoff have no nontorsion units of log measure below $`\tau_0`$, by finiteness at bounded degree and measure. Since $`H<\tau`$ by (1), every nonempty component with $`\tau\le\tau_0`$ now satisfies $`q<D`$. Therefore every original ratio has order at most $tq\le tD\le0.35\sqrt n$. This proves the clique assertion.

## Extending the graph at almost every prime

Let $X=2^n$, $Y=\sqrt X\exp(-\sqrt n)$. The [bounded measure polynomial count (1)](../2026-12-20/a-linear-height-bound-for-the-logarithm-of-the-polynomial-count.md) gives $\exp(O(\sqrt n/\ln n))$ possible minimal polynomials in (1). For each $h\le Y$ take the minimal polynomials of the $h$-th powers. Their degrees are at most $0.35\sqrt n$ and their log measures at most $0.171h$. Omit primes dividing their nonzero discriminants or the resultants of distinct polynomials at the same $h$. The Vandermonde and root-difference bounds give log magnitudes $O(n+h\sqrt n)$ for each of these integers. Summing over all pairs and $h$ omits at most

~~~math
             \exp(O(\sqrt n/\ln n))\, n^{O(1)}(Y+Y^2)=o(X/n)
~~~

primes. At the remaining primes, equality of $h$-th powers modulo $p$ forces equality of the lifted powers by separability, for all the indicated $h$. The preceding component proof applies unchanged. In particular at small thresholds there are no ratios of exceptional vertices with orders in $(\sqrt n,\sqrt p\exp(-\sqrt n)]$.

## A convex limit for component sizes

Over every finite nonempty family $F$ of reciprocal nontorsion algebraic units with all pairwise quotients roots of unity, use $J,D,H$ as above. For either graph,

~~~math
       \boxed{\displaystyle
       \lim_{n\to\infty} B_n(\tau)/\sqrt n
           = B(\tau):=\sup_F \frac{2J}{D}(\tau-H)_+ .}                 \tag{3}
~~~

Passing from the [one-coset formula](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#a-limit-in-prime-cycles) to paths removes the cap on the order of a common coset. In a lifted component the largest degree $tD$ and largest log measure $H$ occur together by equality of absolute heights. Thus (1) gives $`(1-O((\ln n)/\sqrt n))B_n(\tau)/\sqrt n\le B(\tau)`$. Also, radical removal can only improve the score in (3), by the degree and size changes already used. After removal $J\ll (1+\ln D)^6$, so the scores have uniformly bounded slopes, and bounded degrees suffice at any given positive accuracy. Hence $B$ is finite, convex, continuous and locally a maximum of finitely many affine functions wherever positive.

Conversely, take a fixed family of positive score, let $m$ kill all its ratios and choose a prime $r\sim c\sqrt n$ with $`0<c<2(\tau-H)/D`$. In particular $`c<1`$, and eventually $r\nmid m$. The [simultaneous prime construction](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#producing-many-exceptions-at-the-same-prime) yields all $rJ$ reductions of the $r$-th roots of the family as distinct vertices satisfying even the spacing test. That construction uses the inequality $`c<1/m`$ only to keep the order $mr$ within the original coset cap. For the prime supply $r\le\sqrt n$ suffices, and for the norm exclusions we have $`H+cD/2<\tau`$.

Each block of $r$ roots is connected by edges of order $r$. Between any two blocks a matching is obtained by multiplying by the unique $r$-th root in $`\mu_m`$ of the ratio of their original members. These edges have order at most $m$, hence at most $\sqrt n$ for large $n$. The vertices lie in a single component. Letting $c$ increase to its upper bound proves (3), with convergence uniform by monotonicity in $\tau$ and continuity. The same proof using singletons as the family shows that vanishing at some positive threshold is equivalent to the [uniform exponential growth question](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#a-positive-value-and-the-remaining-zero-test).

## Exact cosets after removing small prime factors

For the full threshold range $0\le\tau\le0.17$ keep only edges whose ratio order has no prime factor at most $(\ln n)^3$. In the support graph every resulting component is a **full multiplicative coset**. In the spacing graph the components are cliques obtained by retaining the spacing vertices in these cosets.

Indeed each vertex has a unique monic irreducible lift polynomial $`P_x`$ subject to the bounds in (1). The log resultant bound for two different such polynomials is less than $\ln p$. The field of each lift contains no primitive root of prime order $l>(\ln n)^3$ for large $n$. Otherwise its abelian subfield has degree at least $l-1$, contradicting the [abelian degree bound](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) since $`d_x\le0.35\sqrt n`$ and $`H_x\le0.171`$.

For a retained edge of order $h$ write $`\gamma=\beta_x^h=\beta_y^h`$, $K=\mathbb Q(\gamma)$. For every prime $l\mid h$, the two $l$-th roots $`\beta_x^{h/l},\beta_y^{h/l}`$ of $\gamma$ are distinct. If $\gamma$ were an $l$-th power in $K$, at least one of their fields over $K$ would contain a primitive $l$-th root of unity. This is impossible by the preceding paragraph.

Consequently $Z^h-\gamma$ is irreducible over $K$. For a prime $l$ use the [norm argument](two-exceptions-in-a-coset-of-prime-order.md#forcing-an-irreducible-substitution). Inductively, if $Z^j-\gamma$ is irreducible for $j\mid h$ and $jl\mid h$, a root has norm $\gamma$ to $K$ since $j$ is odd. It cannot be an $l$-th power in the field it generates, by taking norms. The prime-degree argument and the tower formula prove the induction step. It follows that

~~~math
                         P_x=P_y=Q(Z^h)
~~~

where $Q$ is the minimal polynomial of $\gamma$.

For $`P=P_x`$ let $t(P)$ be the largest divisor of $p-1$ supported on primes above $(\ln n)^3$ that divides **all** positive exponents occurring in $P$. All neighbors lie in $`x\mu_{t(P)}`$ in the prime field. Conversely every residue there is a root of $P$. Its order must exceed $n$, since for $j\le n$ a resultant with $Z^j-1$ would have log modulus at most $`jH_x+d_x\ln2<\ln p`$. It has the same partition of all the digit words defining $E$ as $x$. Indeed each nonzero difference of algebraic readings at $`\beta_x`$ has log absolute norm at most $`2nH_x+d_x\ln(2nR)<\ln p`$ by (1), so cannot vanish at any reduction. Thus all these residues are support vertices. Since $`t(P)\le d_x\le0.35\sqrt n`$, they are pairwise adjacent. This proves the description.

The maximum component size in either restricted graph divided by $\sqrt n$ converges to the [prime-order function](what-prime-order-cosets-detect-in-the-inverse-moments.md#the-prime-order-limit) $P(\tau)$. For the upper bound $`P_x`$ is a polynomial in $Z^{t(P)}$ with the underlying irreducible polynomial having degree $`d_x/t(P)`$ and the same log measure $`H_x`$. Apply (1). For the lower bound the prime construction for a singleton has $r\sim c\sqrt n$ with $c>0$ and therefore uses retained edges. A fixed positive vanishing threshold for this function remains open.

## Edges involving both small and large prime factors

Return to the full support graph, throughout $0\le\tau\le0.17$. Write an edge order as $h=js$, where every prime dividing $j$ is above $(\ln n)^3$ and all primes dividing $s$ are at most that threshold. Then

~~~math
                          j\mid t(P_x)=t(P_y).                        \tag{4}
~~~

Consequently each connected component is a union of full cosets of a common order $t$. For two distinct such blocks in one component let $s$ be the order of the part of their ratio supported on small primes. Each vertex of one block has exactly

~~~math
                       \sum_{\substack{a\mid t\\as\le\sqrt n}}
                                  \varphi(a)                         \tag{5}
~~~

neighbors in the other block.

To prove (4), again set $`\gamma=\beta_x^h=\beta_y^h`$, $K=\mathbb Q(\gamma)$. The two-root argument excludes $\gamma$ being an $l$-th power in $K$ for every prime $l\mid j$. Put $`K'=\mathbb Q(\beta_x^j)`$. Its degree over $K$ divides $s\varphi(s)$, by first adjoining $`\mu_s`$ and then an $s$-th root of $\gamma$. This degree is coprime to $j$. Thus $`\beta_x^j`$ cannot be an $l$-th power in $K'$ for $l\mid j$. Otherwise $\gamma$ would be one, and taking the norm down to $K$ and using Bézout would contradict the exclusion. The odd-degree induction above proves $`j\mid t(P_x)`$ and likewise for $y$.

The quotient $`\beta_y/\beta_x`$ has order $js$. Absorb its factor of order $j$ into $`\beta_x`$ by replacing it by a conjugate $\beta'$ with the same $`t(P_x)`$-th power. Then $`\beta_y=\beta'\xi`$ for $\xi$ of order $s$. Write $`t=t(P_x)`$. The extension generated by $\beta'$ over $\mathbb Q((\beta')^t)$ has degree $t$ by the polynomial substitution. Adjoining $\xi$ to the base has degree dividing $\varphi(s)$, coprime to $t$, so this degree $t$ is unchanged. Multiplying by $\xi$ preserves the degree over the enlarged base. Since that base contains $`\beta_y^t`$, we obtain $`[\mathbb Q(\beta_y):\mathbb Q(\beta_y^t)]=t`$. This forces $`P_y`$ to be a polynomial in $Z^t$ by the tower formula. Thus $`t\mid t(P_y)`$ and symmetry gives equality.

Along a path the parts of the ratios supported on large primes all lie in $`\mu_t`$, and therefore so does their product. Changing the endpoint through its full block runs through $`\mu_t`$ once while keeping the small-prime part fixed. Counting the choices with total order at most $\sqrt n$ gives (5). In particular at the small thresholds of the clique theorem the count in (5) is $t$ for every pair of blocks in a component.
