# Counting the shapes of primitive signed returns

Let $\beta$ be any algebraic unit with $0<H=\ln M(\beta)\le1$.

A primitive signed return of weight $k\ge2$ is a sum of $k$ distinct integer powers of $\beta$ with coefficients $\pm1$, equal to zero with no nonempty proper zero subsum. Identify returns up to translating the exponents and reversing all signs. Thus a shape has first site zero and first sign plus. Write $A_k$ for the number of shapes, with **no bound on the last site**.

With an absolute constant $C$ we have

~~~math
       \boxed{\displaystyle
       A_k\le \left(\frac{C k\ln(2k)}{H}\right)^{k-1}.}               \tag{1}
~~~

We give a refinement by the rank of the solutions in each residue pattern. It charges the factorial cost of ordering terms only on a basis. For [units chosen at a strict degree record](joint-binary-sums-and-an-exponential-interval-of-powers-at-one-prime.md#the-trial-unit) one may test rank $R$ at stride $\lfloor (R+1)\ln(R+1)/(2H)\rfloor+1$. The shapes at rank at most $R$ have bound $(C'/H)^{k-1}$ whenever $R\ln(2R)=O(k)$.

The same rank argument works for a fixed equation with arbitrary complex coefficients and gives a growing-weight alternative to the [uniform unit-equation bound used in the sparse variety test](../2026-12-18/exponential-binary-growth-from-powers-on-a-moving-sparse-variety.md#from-vanishing-sums-to-subtori).

## Residues and rank

Fix $1\le R<k$ and a positive integer $q$ with

~~~math
               \ln M(\beta^q)>\tfrac12 (R+1)\ln(R+1) .              \tag{2}
~~~

The proof for this $q$ only needs (2). Fix labeled residues $a_i\in[0,q)$, $1\le i\le k$, repetitions allowed. Fix $c_i\in\mathbb C^\times$. Consider all primitive solutions of

~~~math
              \sum_{i=1}^k c_i\beta^{a_i}\sigma_i\beta^{q n_i}=0,
              \qquad \sigma_i=\pm1,\qquad n_i\in\mathbb Z .           \tag{3}
~~~

Here primitive still means no proper nonempty zero subsum. For this labeled problem we can allow repeated exponents. Associate the row

~~~math
                    x=(\sigma_i T^{n_i})_{i=1}^k
~~~

over $\mathbb Q(T)$ to each solution. Let $W$ be the row span of the family. Write $r$ for the rank of the **evaluated** rows $x(\beta^q)$ over $\mathbb C$. One can also use any nonempty subfamily and its own span.

**Rank bound.** If the family is nonempty then $1\le r<k$ by (3). If $r\le R$, the number of its solutions up to a common shift of the $n_i$ and a global sign is at most

~~~math
                       C_0^{r-1} r!                                  \tag{4}
~~~

for an absolute constant $C_0$.

First, $\dim W=r$. On the unit circle the determinant of any $h$ by $h$ submatrix has absolute value at most $h^{h/2}$ by Hadamard's inequality. After clearing negative powers, a nonzero determinant is an integer polynomial of log Mahler measure at most $(h/2)\ln h$. For $h\le R+1$ it cannot vanish at $\beta^q$ by (2) and multiplicativity of Mahler measure. Some minor of size $r$ survives evaluation, and all minors of size $r+1$ vanish there, hence identically.

Also, if a restriction of a solution row to some coordinates, extended by zero elsewhere, belongs to $W$, its specialization belongs to the specialized span. Indeed all augmented minors of order $r+1$ vanish and the rank is preserved. Consequently **no nonempty proper restriction** of any solution row belongs to $W$.

## Counting with only the pivot coordinates

Fix $r$ pivot coordinates giving an isomorphism from $W$ onto $\mathbb Q(T)^r$. Write the other coordinates as

~~~math
                         x_j=\sum_{i=1}^r b_{ji} x_i                 \tag{5}
~~~

after numbering the pivots first. The $b_{ji}$ are fixed rational functions. Choose the pivot signs up to simultaneous reversal in $2^{r-1}$ ways. It suffices to determine the pivot exponents up to common translation, since (5) then determines every coordinate.

Initially keep each pivot in a separate block. Inside a block $B$ the relative exponents are known. With the least index as reference, write $n_i=t_B+d_i$ for $i\in B$, with $d_i$ known. The contribution of the block to (5) is

~~~math
                T^{t_B} f_{jB},\qquad
                f_{jB}=\sum_{i\in B} b_{ji}\sigma_i T^{d_i}.
~~~

A block is active for $j$ if $f_{jB}\ne0$. When there is more than one block, some nonpivot $j$ has at least two active blocks. Otherwise each nonpivot is supplied by just one block, since its value is nonzero. Keeping the pivots of any one block and the nonpivots it supplies would give a nonempty proper restriction in $W$ by (5).

Choose the first such $j$ in a fixed order. Keep it fixed until it has just one active block. At each step with at least two active blocks, **some pair of them can be merged using at most three possible relative shifts for that pair**. To see this, expand the nonzero $f_{jB}$ in Laurent series at infinity. Use the following alternatives for the actual solution.

* If the largest degree of the shifted contributions occurs twice or more, tie two of their leading terms in degree.
* If that degree occurs once, its entire leading term must be $x_j$ because the total is a single signed monomial. Subtract this term. The remaining contributions now sum to zero, with at least one other block nonzero. Their highest degree must tie. In the original series this ties two first terms, or the second nonzero term of one block to the first of another.

For each unordered pair these three types of degree equalities determine at most three integer differences $t_B-t_{B'}$. Each such difference determines the internal exponents of the merged block relative to its new reference. Keep a merged block even when its contribution to this $j$ becomes zero. It can still contribute at other coordinates.

Suppose there are $b$ blocks at the start of this stage and $s$ of them are active for $j$. After $m$ mergers at this coordinate, exactly one active block remains. Each merge removes one or two active blocks, so $1\le m$ and $s\le 2m+1$. The mergers can be encoded by a forest of full binary trees with $s$ named leaves and $s-m$ roots, with one of the three degree equalities marked at each internal node. There is no need to order independent mergers. The children determine the relative exponents used at their parent, regardless of operations in other trees.

An upper bound for the number of such forests is

~~~math
              2^{s+m}3^m\frac{s!}{(s-m)!}
                        \le C_1^m\frac{b!}{(b-m)!}.                  \tag{6}
~~~

Indeed, ordering the roots and children gives plane forests whose shapes are encoded by the leaf and internal-node bits in preorder. Assign the leaf labels, then divide by $(s-m)!$ since all orderings of the roots are distinct. Orient the three marks according to the chosen child order. The inequality uses $s\le 2m+1$.

Return to the first nonpivot with multiple active blocks until only one pivot block remains. This choice is determined by the previous stages. The positive merger counts form a composition of $r-1$, with at most $2^{r-1}$ possibilities including the empty case. For each composition the factorial ratios in (6) telescope to $r!$. Multiplying by the initial sign count proves (4).

## Counting residue patterns

Take $c_i=1$ and use only rows with distinct exponents. Assign to a shape the evaluated rank of **all** primitive solutions with distinct exponents at its labeled residue pattern. Permuting labels preserves rank. Translating by an integer $t$ changes $a_i$ to the residue of $a_i+t$ and multiplies evaluated column $i$ by $(\beta^q)^{\lfloor(a_i+t)/q\rfloor}$. Translation gives a bijection of families, so the rank is independent of the representative.

For the shape starting at zero, sort the residues and let $m_j$ count occurrences of residue $j$. The shape contributes $\prod_j m_j!$ different labeled classes to this sorted pattern, since its exponents are distinct and normalization prevents a common shift or sign from identifying two assignments. Summing (4) divided by these factorials over patterns with $m_0\ge1$ gives the factor $(q^k-(q-1)^k)/k!$ by the multinomial theorem.

One can do better. Take all $q$ translates with first sites $0,\ldots,q-1$ and all $k!$ labelings per translate. Across all $q^k$ labeled patterns, each shape now contributes $q k!$ distinct classes. Indeed within each pattern equivalence only shifts all sites by a multiple of $q$ and possibly reverses all signs. Both the first site in this range and its positive sign are fixed by the choice of representatives. Thus under (2),

~~~math
 \boxed{\displaystyle
    A_k(\text{rank at stride }q\text{ at most }R)
           \le \frac{q^{k-1}}{k!} C_0^{R-1}R! .}                     \tag{7}
~~~

If every positive power preserves the degree, then $\ln M(\beta^q)=qH$. Take

~~~math
          q_R=\left\lfloor\frac{(R+1)\ln(R+1)}{2H}\right\rfloor+1 .
~~~

With $R=k-1$ this proves (1) since every family has evaluated rank at most $k-1$. If $R\ln(2R)\le Lk$, we have $q_R\ll_L k/H$ and $C_0^{R-1}R!\le \exp(O_L(k))$. Using $k!\ge(k/\mathrm e)^k$, the right side of (7) is then at most $(C_L/H)^{k-1}$ at $q_R$.

More precisely, for fixed $\lambda>0$ and $R=\lfloor\lambda k/\ln k\rfloor$ as $k\to\infty$, uniformly in $0<H\le1$,

~~~math
     H\, A_k(\text{rank at stride }q_R\text{ at most }R)^{1/(k-1)}
                   \le \tfrac12\lambda \mathrm e^{1+\lambda}+o(1).
~~~

Indeed $Hq_R=(\lambda/2+o(1))k$, $\ln(R!)=\lambda k+o(k)$ and $R\ln C_0=o(k)$. In particular at $\lambda=1/2$ the base after multiplication by $H$ is at most $\mathrm e^{3/2}/4+o(1)<2$.

For fixed arbitrary $c_i$ keep all labels and normalize the first exponent $a_1+q n_1$ to zero. There are $q^{k-1}$ choices of the other residues. For $q$ satisfying (2) with $R=k-1$, this bounds the total number of labeled primitive solutions up to translation and global sign by $q^{k-1} C_0^{k-2}(k-1)!$.

## Passing to powers of two for an arbitrary unit

Return to ordinary signed sums with distinct exponents. While $-\beta$ is conjugate to $\beta$, replace $\beta$ by $\beta^2$. This halves the degree and preserves $H$, by grouping the conjugates in opposite pairs. Every return vanishes also at $-\beta$, so its even and odd parts vanish separately. A primitive shape starting at zero therefore uses only even sites. Dividing all sites by two gives a bijection with primitive shapes at $\beta^2$, since vanishing of each subsum is preserved in both directions.

The process ends at a unit $\alpha$ with the same $H$ and the same shape counts, with $-\alpha$ no longer conjugate to $\alpha$. For every $q=2^m$ we claim

~~~math
                   [\mathbb Q(\alpha):\mathbb Q(\alpha^q)]\le2 .
~~~

For $m\le1$ this is immediate. Otherwise take a primitive $q$-th root of unity $\zeta$ and work in the splitting field of $X^q-\alpha^q$ over $\mathbb Q(\alpha^q)$. Its Galois group acts on the labels of $\alpha\zeta^i$ by $i\mapsto u i+t$, where $\zeta\mapsto\zeta^u$. The subgroup with $u\equiv1\bmod4$ has index at most two. Every element of this subgroup fixes label zero. Indeed, if $t\ne0\bmod q$, put $j=m-1-\nu_2(t)$. Iterating $2^j$ times sends zero to

~~~math
               t\prod_{a=0}^{j-1}(1+u^{2^a})\equiv q/2\pmod q
~~~

since every factor has valuation one. This would send $\alpha$ to $-\alpha$. The orbit bound proves the claim.

Consequently $\ln M(\alpha^q)\ge qH/2$ at these strides, by summing over embeddings. Take the first dyadic $q>(R+1)\ln(R+1)/H$ and apply (7) at $\alpha$. This proves (1) in general and gives the same low-rank estimate at the indicated dyadic stride on the descended shapes.

## Transfer to ordinary returns

Suppose $\beta$ of degree $d$ reduces to $y$ modulo a prime $p$. For returns of weight $k$ at $y$ with span less than $n$, the same shape bounds hold, with rank always measured on the native families, whenever

~~~math
                          d\ln k+nH<\ln p.                            \tag{8}
~~~

Translate the first site to zero. The log absolute norm of a nonzero native reading is at most the left side by bounding all conjugates. A modular zero therefore lifts, and every native zero subsum reduces as well. In particular (8) holds for all $k\le n$ on the [joint binary trials](joint-binary-sums-and-an-exponential-interval-of-powers-at-one-prime.md#the-trial-unit) at small rate.

For $z\ge0$ let $Z_{n,\le K}(z)$ count signed returns in $[0,n)$, with weight $z$ per occupied site, that can be partitioned into primitive returns of size at most $K$. Include the empty return. In the native setting, or under (8) for all such weights,

~~~math
                   \ln Z_{n,\le K}(z)
                        \le 2n\sum_{k=2}^K A_k z^k.                  \tag{9}
~~~

There are at most $2n$ oriented placements per shape. Expanding the product of $1+z^k$ over all placements counts every admissible return at least once, allowing overlaps for an upper bound. This proves (9).

At the [critical weight test](../2026-12-18/a-single-weight-at-the-critical-value-or-more-primitive-returns.md) the required base is of order $1/H$ for growing $k$. The $k\ln(2k)$ in (1) prevents this estimate from deciding the test.
