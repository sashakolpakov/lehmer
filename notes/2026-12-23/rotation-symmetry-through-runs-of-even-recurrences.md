# Rotation symmetry through runs of even recurrences

## A common root through changes of parity

Let $p$ be an $n$-bit prime, $`x\in\mathbb F_p^\times`$, $1\le N\le n$, $`y_i=x^{2^i}`$ for $0\le i\le k$, and suppose

~~~math
       S_N(y_i)=\ln\left|\sum_{j=0}^{N-1}\{0,y_i^j\}\right|
                      \le\delta N,\qquad \eta=\frac{\delta N}{n}.
~~~

Take the monic integral $`G_i`$ from the [consecutive-width construction (7)](ordinary-growth-at-a-subpolynomial-stride.md#at-one-small-count-with-no-order-hypothesis). For $`\mathfrak m_z=(p,T-\widetilde z)`$ using any integer representative of a residue $z$, put

~~~math
      \nu_z(F)=\max\{h:F\in\mathfrak m_z^h\}\quad(F\ne0),\qquad
      m_i=\nu_{y_i}(G_i)\ge1 .
~~~

Give edge $i$ from $i$ to $i+1$ the type of $`G_i`$, either even as a polynomial or non-even. A change occurs at an interior vertex $i$ if $`G_{i-1}`$ and $`G_i`$ have different types.

**Theorem.** Fix $`0<\gamma<1`$ and $`\gamma/2<\kappa<1/2`$. There is a constant $c>0$ depending only on these two parameters such that, if $`0<\delta\le c`$ and

~~~math
 \boxed{\begin{aligned}
    (k+1)\eta&\le c(\ln(1/\eta))^2 ,
    \\ \#\{i:\text{a change occurs at }i,\ m_i>\eta^{-\kappa}\}
                                      &\le\eta^{-\gamma},
 \end{aligned}}                                                     \tag{1}
~~~

there is an algebraic unit $\alpha$ whose minimal polynomial vanishes at $x$ modulo $p$, with

~~~math
                      G_i(\alpha^{2^i})=0\qquad(0\le i\le k).
~~~

If $x$ has order at least $N$, the unit is nontorsion by the single count estimate. There is no limit on changes at the other vertices. In particular any runs of even polynomials are allowed if the total number of changes is at most $\eta^{-\gamma}$. The result extends the [two-logarithm bound (5)](coherent-recurrences-and-local-multiplicities-along-a-chain.md#two-logarithms-when-powering-keeps-the-marked-roots-distinct) for chains of non-even polynomials. The restriction on changes at high multiplicities remains.

## Every rotation through an even run

Use the price $\lambda=\ln\sqrt2$ of the consecutive-width construction. At residue $z$ in width $w$, the optimizer is the greatest-rank minimizer of

~~~math
             \ln\det M+\lambda(w-\mathrm{rank}\,M)
~~~

over sublattices of the integer coefficient lattice vanishing at $z$ modulo $p$. We use [uniqueness and nesting under adjoining sites](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). At a selected width $`w_i`$ in $[N/2,N]$ the optimizer for $`y_i`$ consists of all fitting integral multiples of $`G_i`$, and $`w_i>\deg G_i`$.

Suppose the optimizer at $z$ in width $w$ consists of all fitting multiples of a monic polynomial $F$ with unit constant term and $`\deg F<w`$. If $F(-z)=0$ modulo $p$, changing the signs in odd positions preserves feasibility, rank and determinant. Uniqueness makes the optimizer invariant. Therefore $F(T)$ divides $F(-T)$, and the equal constant terms give equality.

If $F(T)=R(T^2)$, the even and odd sites give an orthogonal direct sum of the fitting multiples of $R$ in widths $\lceil w/2\rceil$ and $\lfloor w/2\rfloor$. The first summand is the optimizer at $z^2$ in width $\lceil w/2\rceil$. Otherwise replacing it by a better lattice there would improve the full objective or increase the rank at equal cost. This replacement is feasible because even-site relations at $z$ are ordinary relations at $z^2$. Also $\lceil w/2\rceil>\deg R$.

Now let every edge of $[a,b]$ be even. We claim

~~~math
                G_i(T)=R_i(T^{2^{b-i}})\qquad(a\le i\le b) .         \tag{2}
~~~

Start at $`i<b`$ with its selected optimizer. After the first halving the shorter optimizer has width $`\lceil w_i/2\rceil\le w_{i+1}`$. By nesting its polynomial is divisible by $`G_{i+1}`$, since the polynomial itself fits in the shorter width. If $`i+1<b`$ it thus vanishes at $`-y_{i+1}`$, so it too is even by the sign argument. Continue halving. At every subsequent step the width is still at most the corresponding selected width and exceeds the degree of the current polynomial. This proves (2) for each starting vertex.

## Controlling the loss on an interval

Use a common list of labels $P$, the monic irreducible factors over $\mathbb Q$ of all $`G_i(T^{2^i})`$ vanishing at $x$ modulo $p$. Define

~~~math
 \begin{aligned}
       v_i(P)&=\nu_x(P)\,\mathrm{mult}_P(G_i(T^{2^i}))/m_i,
       \\ g(I)&=1-\sum_P\min_{i\in I}v_i(P)
 \end{aligned}
~~~

for nonempty vertex intervals $I$. The $`v_i`$ are probability vectors with entries in $`m_i^{-1}\mathbb Z`$ by additivity of the depth and $`\nu_z(F(T^r))=\nu_{z^r}(F)`$ for $p\nmid r$ and $z\ne0$. These facts are proved in the [interval argument (6)](coherent-recurrences-and-local-multiplicities-along-a-chain.md#a-probability-vector-at-each-vertex). We may take $p$ odd since $\ln2\le\delta N$.

On every interval $I=[a,b]$ whose edges have one type,

~~~math
                     g(I)^2\ll\eta\sum_{i\in I}m_i^{-2}.            \tag{3}
~~~

For non-even edges this is exactly (6) in the linked argument. Indeed $`G_i(-y_i)\ne0`$ by the sign argument. The common list is unchanged when starting at $a$, because the interval gcd pulls back by $T\mapsto T^{2^a}$.

For even edges, take a common multiple $M$ of the $`m_i`$ on $I$ and put $`B_i=G_i^{M/m_i}`$. Let

~~~math
                  H=\gcd_{a\le i\le b} B_i(T^{2^{i-a}}).
~~~

Starting with $`C_a=B_a`$, put $`C_i=\gcd(B_i,C_{i-1}^{(2)})`$ where the superscript takes squares of roots with maximum multiplicity among roots that coincide after squaring. We have

~~~math
                        H=C_b(T^{2^{b-a}}).
~~~

Indeed the multiplicity at a terminal root of $`C_b`$ is the maximum over paths to that root of the minimum of the vertex multiplicities. The minimum along a path is exactly its initial multiplicity in $H$, since all roots are nonzero. By (2) all the polynomials in the gcd are invariant under every rotation of order dividing $2^{b-a}$. Thus the initial multiplicity in $H$ is the same for every preimage of a fixed terminal root. This gives the displayed identity, including at paths of multiplicity zero.

By Bézout over $\mathbb Q$, $H(T^{2^a})$ is the gcd after the further substitution. Hence

~~~math
            \nu_{y_b}(C_b)=\nu_x(H(T^{2^a}))=M(1-g(I)).
~~~

The [weighted terminal estimate (1)](coherent-recurrences-and-local-multiplicities-along-a-chain.md#a-common-terminal-factor) gives (3).

For general intervals use

~~~math
        g([a,b])\le g([a,h])+g([h,b])\qquad(a\le h\le b).           \tag{4}
~~~

For each label, the two separate minima sum to at most the full minimum plus $`v_h(P)`$. Sum over the labels to obtain (4). This is the only comparison required where the type changes.

## A metric on fractions with a bound on the cost of large gaps

Choose constants $\kappa',\theta$ such that

~~~math
         \kappa<\kappa'<1/2,\qquad 0<\theta<1,\qquad
                        \kappa\theta>\gamma/2.
~~~

Use powers of two $\eta^{-\kappa}\le R\le\eta^{-\kappa'}$. In the list of reduced fractions in $[0,1]$ with denominator at most $R$, assign to each consecutive gap of length $\Delta$ the cost

~~~math
                  \Delta\min(\Delta,R^{-1-\theta}).
~~~

Let $`D_R(s,t)`$ be the sum of costs between two entries. This path metric satisfies

~~~math
 \begin{aligned}
           D_R(s,t)&\le\min(|s-t|^2,R^{-1-\theta}|s-t|),
           \\ D_R(0,z)&\gg_\theta z(\ln R)/R^2 .
 \end{aligned}                                                       \tag{5}
~~~

The first line follows by summing gaps. For the second we give the modification of [the squared gap estimate (7)](coherent-recurrences-and-local-multiplicities-along-a-chain.md#gaps-between-fractions). For $`0<z\le R^{-\theta}/\ln R`$ the first gap alone costs $R^{-2-\theta}$, as required. For larger $z$ put $`B_0=R^{(1+\theta)/2}`$. For $`B_0\le B\le R`$ the number of positive reduced fractions up to $z$ with denominator at most $B$ is $\asymp zB^2$. Indeed the number before imposing coprimality is $zB^2/2+O(B)$. Discarding multiples of common divisors $h\ge2$ loses at most

~~~math
               (zB^2/2)\sum_{h\ge2}h^{-2}+O(B\ln(2B)).
~~~

The sum is strictly below one, and $zB\gg R^{(1-\theta)/2}/\ln R$ makes the error negligible. Thus each range $`B/A<b\le B`$ with $`B/A\ge B_0`$ and $A$ a fixed sufficiently large absolute constant contributes $\gg zB^2$ entries. The gap preceding $a/b$ is at least $1/(bR)$, and $1/(bR)\le R^{-1-\theta}$. Its cost is therefore at least $1/(bR)^2$. Summing over $`\gg_\theta\ln R`$ disjoint such ranges proves (5).

## The cost at changes of type

Suppose there is no label positive at every vertex. For each $R$ in the indicated range we prove

~~~math
              \eta\sum_{i:m_i>R}m_i^{-2}
                              \gg_\theta \frac{\ln R}{R^2}.         \tag{6}
~~~

Call vertices with $`m_i\le R`$ light. If there are none then $`\eta\sum_i m_i^{-2}\le c(\ln(1/\eta))^2/R^2=o(1)`$. The unconditional weighted terminal estimate alone in this case gives a marked terminal factor. To prove the stronger initial conclusion, split the full interval into pieces at all type changes. By (1) there are at most $1+\eta^{-\gamma}$ pieces. Using (3), (4) and Cauchy–Schwarz gives

~~~math
        1=g([0,k])\ll
             \sqrt{(1+\eta^{-\gamma})(k+1)\eta}/R=o(1)
~~~

since $\kappa>\gamma/2$. Hence a light vertex exists under the supposition.

Form intervals between successive light vertices including both endpoints, with tails from the ends of the chain to the extreme light vertices. Start at any light vertex $j$. For each label positive at $j$, go in a direction where it reaches zero and stop the first time this happens. For a fully traversed interval charge the distance in (5) between the two endpoint values of the label. In the stopping interval charge the distance from the entering value to zero instead. Only light vertices and zero supply arguments of $`D_R`$, so these are entries on the list. By the triangle inequality, the total charge is at least

~~~math
                 \sum_P D_R(0,v_j(P))\gg_\theta(\ln R)/R^2 .         \tag{7}
~~~

On any one interval $I$, the sum of the absolute differences being charged is at most $4g(I)$. Indeed the sum of all absolute endpoint differences is at most $2g(I)$ by subtracting the coordinatewise minima. For either entering endpoint the coordinates vanishing in $I$ have total entering value at most $g(I)$. Thus the charge on $I$ is

~~~math
              \ll \min(g(I)^2,R^{-1-\theta}g(I)).                    \tag{8}
~~~

If the charge is positive and the light endpoints are $a,b$, then $`g(I)\ge1/(m_a m_b)`$ by the spacing of distinct fractions with these denominators, or by a positive value falling to zero. On a charged tail with one light endpoint $a$ we have $`g(I)\ge1/m_a`$.

Split each charged $I$ into pieces $J$ at its internal changes of type. By (3) and (4),

~~~math
             g(I)\ll\sqrt\eta\sum_J
                          \left(\sum_{i\in J}m_i^{-2}\right)^{1/2}.
~~~

We may omit all light vertices on the right at the cost of an absolute factor. In fact they are only the light endpoints and their contribution is $`O(\sqrt\eta\,R\,g(I))`$ by the spacing bounds, which is absorbed since $`\kappa'<1/2`$.

The charged intervals with an internal change have in total at most $2\eta^{-\gamma}$ pieces. Indeed every internal change occurs at $`m_i>R\ge\eta^{-\kappa}`$ and is counted once. Each vertex with $`m_i>R`$ belongs to at most two pieces. Thus Cauchy–Schwarz, (8) and (1) bound the total charge on these intervals by

~~~math
  \ll R^{-1-\theta}\sqrt{\eta^{-\gamma}\eta(k+1)}/R
       \ll \frac{\ln(1/\eta)}{R^2}\eta^{\kappa\theta-\gamma/2}
       =o((\ln R)/R^2).
~~~

By (7) the remaining intervals must supply $`\gg_\theta(\ln R)/R^2`$. They have one piece each, so use the quadratic bound in (8) and omit the light endpoints as above. Summing gives (6).

Finally multiply (6) by $R^2$ and sum over the indicated powers of two. Each vertex contributes $O(\eta)$ because the sum of $`(R/m_i)^2`$ over $`R<m_i`$ is bounded. The other side sums to $`\gg_{\kappa,\kappa',\theta}(\ln(1/\eta))^2`$. This contradicts (1) for sufficiently small $c$. Hence some label is positive everywhere, and any of its roots gives the required $\alpha$.
