# When many translated primitive sums make up a filtered return

Let $\alpha$ be algebraic of infinite multiplicative order. Fix $K$, a finite set of possible nonzero multiplier coefficients, and $A>0$. One can retain a positive fraction of any nonnegative weighting of a finite set of positions, excluding the following class of signed returns. The fraction depends only on the fixed parameters.

Let $F$ have $t$ signed terms on distinct positions, evaluating to zero at $\alpha$ with no vanishing proper nonempty subsum under the inherited signs. Suppose a multiplier $D$ with at most $K$ terms from the specified coefficient alphabet has $D(\alpha)\ne0$. Its exponents are arbitrary. Collect coefficients at equal exponents in $DF$ and discard zeros. Partition all surviving terms into primitive vanishing subsums with their inherited coefficients. Define a **type** to be the ordered exponent and coefficient list of one part after translating its least exponent to zero.

Let $s_j$ be the size of the $`j`$th distinct type and let $m_j$ be its multiplicity. Put $m=\sum_jm_j$ and $p_j=m_j/m$. The selection excludes $F$ if **any** such partition has

```math
          \sum_{\text{distinct }j}s_j^5\ln(2s_j)
                  +m\sum_j p_j\ln(1/p_j)\le At .                     \tag{1}
```

In particular it excludes products made of arbitrarily many disjoint translates of a fixed number of types of size at most a fixed multiple of $(t/\ln(2t))^{1/5}$. Their translated spans can interlace arbitrarily. The product may have a number of nonzero coefficients proportional to $t$.

## Recording each distinct type once

For $k\le K$ given multiplier terms, record their coefficients, the signs of the ordered $F$ terms, and the sorted interleaving of the $k$ shifted copies of the $F$ terms in the product. Mark every tie. There are at most $k^{kt}2^{kt}$ interleavings with tie marks, since the order within each copy is known. Together these records have at most $\exp(O(t))$ possibilities, with constants depending on the fixed parameters. The coefficients and the exponents as sums of labeled input positions are now specified at each of the $b\le Kt$ surviving sorted positions. Their numerical exponents are still unknown. [Product records for a sparse multiplier](how-few-terms-a-sparse-multiplier-can-leave-in-a-primitive-return.md#recording-cancellations-in-a-product)

The surviving coefficients come from a fixed finite alphabet of sums of signed multiplier coefficients. For each $s\ge2$ the number of possible normalized primitive types at $\alpha$ is at most $\exp(C s^5\ln(2s))$ uniformly in $\alpha$. Record the coefficients in their order, divide by the first term and apply the nondegenerate unit-equation theorem in a group of rank $s-1$ to the remaining powers. At $s=2$ the relative exponent is uniquely determined by the ratio of the coefficients since $\alpha$ has infinite order. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

Let $w_j=s_j^5\ln(2s_j)$. For a sufficiently large constant $C'$ the sum of $\exp(-C'w_j)$ over all available types is at most one, by the preceding bound and summation over $s$. Thus for any fixed length of an ordered list of types the number of lists with total weight at most $At$ is at most $\exp(C'At)$. Apply this only to the distinct types. Their multiplicities cost at most $\exp(O_K(t))$ further choices by counting compositions of each possible $m\le Kt$. Counting $m$ and the length of the list also fits this bound.

## Counting the ways the translates can interlace

With these types and multiplicities fixed, temporarily give labels to the $m$ copies and allow their starting points to vary in $\mathbb R^m$. For every pair of positions belonging to different copies, comparison of their exponents is determined by one affine hyperplane in the starting-point coordinates. There are at most $b^2$ such hyperplanes. Only strict orderings of the resulting $b$ positions are needed, since the partition uses distinct positions of the collected product. The number of strict orderings is at most

```math
              \sum_{i=0}^{m}\binom{b^2}{i}
                       \le (e b^2/m)^m.
```

The usual region bound follows inductively by adding a hyperplane and counting the regions cut on that hyperplane in dimension one less. The sum estimate follows by weighting the binomial expansion with $m/b^2\le1$. Each ordering of the partially unlabeled copies occurs with $\prod_jm_j!$ distinct labelings, since interchanging two occurrences of the same type changes which labeled copy appears first. These label permutations preserve realizability. The logarithm of the number of orderings needed is therefore at most

```math
           2m+2m\ln(b/m)+m\sum_jp_j\ln(1/p_j) .
```

Here $m_j!\ge(m_j/e)^{m_j}$ and $m\ln(b/m)\le b/e$. Under (1) this last record costs $O(t)$. Once the ordering is recorded, each product position is assigned to a type, its place within that type, and its particular translated copy up to relabeling identical copies. The ordered positions of each copy have prescribed exponent differences.

## Rigidity of the original positions

For two realizations of one complete record, let $\delta e_i$ and $\delta d_j$ be the changes in the exponents of $F$ and $D$, respectively. Define

```math
   F_z=\sum_i \epsilon_i\alpha^{e_i}z^{\delta e_i},
   \qquad D_z=\sum_j c_j\alpha^{d_j}z^{\delta d_j},
```

where $c_j$ are the recorded multiplier coefficients. The product ties are the same in both realizations, so terms canceled before also cancel in $D_zF_z$. The remaining positions of one translated copy acquire a single common exponent of $z$, by their recorded differences. Their coefficients sum to zero at $\alpha$. Adding the copies gives $D_zF_z=0$ as a Laurent polynomial. Since $D_1=D(\alpha)\ne0$, it follows that $F_z=0$. Grouping by the exponents of $z$ and using primitivity of $F$ forces all $\delta e_i$ to be the same. The record therefore determines one shape of $F$ up to translation.

For some constant $B$ the number of such shapes is at most $B^{t-1}$. Sample positions with probability $1/(3B)$ and remove a minimum-weight position from each wholly selected occurrence. The minimum weights of the occurrences of one translated shape sum to at most the original weight since different occurrences have different least positions. The geometric series gives expected surviving weight at least $1/(6B)$ of the total. On the admissible short prime lists this applies at the common nontorsion lift, preserving all the original binary equalities. [Exact short-prefix transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

For example, let $\lambda>1$ satisfy $\lambda^3=\lambda+1$. The primitive return

```math
    F_n=(1+X-X^3)\sum_{j=0}^{n-1}X^{3j}
            =1+\sum_{j=0}^{n-1}X^{3j+1}-X^{3n}
```

has one negative term balancing all its positive terms. For $D=1-X+X^2$ the product is $(1+X^4-X^5)\sum_{j=0}^{n-1}X^{3j}$. The three exponents in the first factor are distinct modulo three, so the $3n$ terms split into $n$ disjoint translates of one primitive three-term type. This qualifies under (1) at bounded cost independent of $n$, even though this particular product has $3n$ terms.

If the largest dissociated size on an input $I$ is $o(|I|)$, every maximal disjoint family of inclusion-minimal supports outside this class covers all but $o(|I|)$ positions. Apply the selection to the uncovered complement to see this. For each support in that family, all its signings and all the specified nonvanishing multipliers have cost greater than $At$ in every primitive partition. Establishing that a large binary fiber always supplies a partition of bounded cost remains open.

## What a large collision probability forces

Here is a bound directly on collisions between two independent uniform binary words on $n$ prescribed sites. Let $Y$ be the number of distinct subset sums. Give every normalized signed primitive type $T$ a length $\ell(T)$ in nats such that $\sum_T e^{-\ell(T)}\le1$. The unit-equation count above allows $\ell(T)=C |T|^5\ln(2|T|)$ with a universal constant for signs $\pm1$. Write $g\ge3$ for a lower bound on the size of every primitive support in the mask. For a partition $\pi$ of a returning difference into primitive subsums use the cost

```math
            c(\pi)=\sum_{\text{distinct }T}\ell(T)
                 +m\sum_T(m_T/m)\ln(m/m_T),
```

where $m=\sum_T m_T$ is the number of parts. The empty difference has one partition of cost zero. For every $B\ge0$,

```math
 \Pr\big(\text{some partition has }c(\pi)\le Bn
                   \mid\text{the two sums coincide}\big)
      \le Y\exp\!\left[-n\left(
            \ln\frac{2}{1+2^{1-g}}-B\right)\right].                    \tag{2}
```

Indeed, a fixed signed difference on $t$ sites has probability $2^{-n-t}$. For $m\ge1$ with $q$ distinct types, list each type once in a fixed order. There are $\binom{m-1}{q-1}$ ways to prescribe their positive multiplicities. Choose $m$ starting sites from the $n$ positions, since each disjoint part has a different least site. Their assignments to types in start order have at most $\exp(m\sum_Tp_T\ln(1/p_T))$ possibilities by the multinomial bound. Start and type determine a translated part completely. The cost condition bounds this last count by $\exp(Bn-\sum_T\ell(T))$. Summing the weights of dictionaries of any fixed length $q$ gives at most one. Summing in $q$ costs $2^{m-1}$. Since $t\ge gm$, the unconditional probability of these collisions, including the empty difference, is at most $2^{-n}\exp(Bn)(1+2^{1-g})^n$ by the binomial theorem. Cauchy–Schwarz gives collision probability at least $1/Y$, proving (2).

In particular with the universal $g=3$, if $\ln Y=o(n)$, the proportion of collisions admitting a partition of cost below $(\ln(8/5)-\epsilon)n$ decays exponentially for every fixed $\epsilon>0$. Conversely, if a proportion $\exp(-o(n))$ of collisions admits a partition with $B<\ln(8/5)$, then $\ln Y/n\ge\ln(8/5)-B-o(1)$. The bound $Y\le\sum_{j\le D(I)}\binom nj$ from lexicographically first representatives gives a fixed positive dissociated fraction. [Subset sums and the Sauer–Shelah bound](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

For $\ln Y=o(n)$ the cost per site forced at most collisions has the sharper lower threshold

```math
       \tfrac32\ln2-H_2(1/(2g))-\tfrac{\ln2}{2g},
       \qquad H_2(x)=-x\ln x-(1-x)\ln(1-x).
```

To see this, the size $t$ of a fair difference is binomial with parameters $n,1/2$. For fixed $\eta>0$, conditioning on a collision increases the probability of $|t/n-1/2|>\eta$ by at most $Y$. It therefore remains exponentially small. In the same counting argument on the remaining range use $2^{-n-t}\le2^{-(3/2-\eta)n}$ and $m\le(1/2+\eta)n/g$. The sum of $2^m\binom nm$ in this range has logarithm at most $n[H_2((1/2+\eta)/g)+(1/2+\eta)\ln(2)/g]+o(n)$ for small fixed $\eta$. Taking $\eta$ sufficiently small proves exponential decay below any fixed constant strictly smaller than the displayed threshold. One may first remove all short primitive supports at any fixed arity cutoff on a positive fraction of the mask. Subexponential endpoint growth persists there, and increasing the fixed cutoff makes this threshold approach $\tfrac32\ln2$.
