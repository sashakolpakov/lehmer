# Deleting positions until the binary labels fill modulo three

The original group can be any abelian group. The test below uses the **span modulo three of exact signed zero sums**. It asks for a word which cannot be corrected using that span. It does not ask for any count of ordinary sums as input.

## The deletion distance

Fix weights $`v_1,\ldots,v_n`$ and an odd prime $p$. For a mask $J\subseteq[n]$ define

~~~math
 \begin{aligned}
   A_J&=\sum_{j\in J}\{0,v_j\},\qquad S_J=\ln |A_J|,
   \\ L_p(J)&=\mathop{\rm span}_{\mathbb F_p}
         \left\{a\in\{-1,0,1\}^J:\ \sum_{j\in J} a_j v_j=0\right\}.
 \end{aligned}
~~~

An exact relation is taken in the original group before reducing its coefficients. Each relation is a difference of binary words. We say $J$ passes if

~~~math
                  \{0,1\}^J+L_p(J)=\mathbb F_p^J.                   \tag{1}
~~~

The empty set passes. For $p=3$ failure means there is one assignment of forbidden symbols $`f_i\in\mathbb F_3`$ such that **every** vector in $`L_3(J)`$ agrees with the assignment in at least one place. Indeed the symbols $`u_i,u_i-1`$ are the allowed values of a correction of $u$ to a binary word. One symbol remains forbidden, and every forbidden assignment arises this way.

Write $`\Delta_p(I)`$ for the least number of positions to delete from $I$ to leave a passing set. Always recompute the relation space on the surviving positions. Put

~~~math
     D_p=\max_I\Delta_p(I),\qquad
     B_p=\max\{|I|:\text{every nonempty subset of }I\text{ fails (1)}\}.
~~~

Both are defined without a threshold or a choice of rank.

## The comparison

For $`S=S_{[n]}`$ one has

~~~math
    \boxed{\displaystyle
     \frac{\ln p}{2(p-1)}D_p\le S
          \le\ln\sum_{i=0}^{B_p}\binom ni,\qquad B_p\le D_p .}        \tag{2}
~~~

In fact for each $I$ some passing $J\subseteq I$ satisfies

~~~math
             S_I\ge S_J+\frac{\ln p}{2(p-1)}|I\setminus J| .         \tag{3}
~~~

A version using only ranks of matrices modulo $p$ is given below.

For the upper bound let $r$ be the maximum size of a dissociated mask, meaning that all its binary readings are distinct. Every nonempty subset of such a mask fails (1), since the relation space is zero and $p>2$. Thus $`r\le B_p\le D_p`$. Keep the lexicographically least word per distinct sum. A set shattered by these representatives must be dissociated. Otherwise one of two colliding bit patterns on that set could always be replaced by the smaller one while keeping all outside positions fixed, so the larger pattern could not occur. The binary Sauer bound gives $`|A_{[n]}|\le\sum_{i=0}^r\binom ni`$. To see the bound by induction, separate a family by the last bit and project away that bit. Count the union of the two projections once and their intersection once. The union has shattering dimension at most $r$ and the intersection at most $r-1$, giving the binomial recursion.

## A lower bound for a union of independent sets

We use [Keevash's annihilator theorem and Corollary 1.4](https://arxiv.org/pdf/2612.28575#page=2). Let $E$ be any labelled vectors $`g_i`$ over $`\mathbb F_p`$ that can be split into $2(p-1)$ linearly independent sets, allowing empty sets. Then

~~~math
                 \ln\left|\sum_{i\in E}\{0,g_i\}\right|
                         \ge\frac{|E|\ln p}{2(p-1)} .                \tag{4}
~~~

Here is the deduction, to include unequal sizes of the independent sets. In the squarefree algebra $`\mathbb F_p[X_i:i\in E]/(X_i^2:i\in E)`$ take the coordinate linear forms $`u_j=\sum_i g_{i,j}X_i`$ in a basis of the vector space. By the cited corollary there is a nonzero product $u^\alpha$ of total degree at least $`|E|/2`$. Take a product of maximal degree and at that degree the lexicographically least exponent vector with nonzero product. Each $`\alpha_j\le p-1`$ since $`u_j^p=0`$.

All products $u^\beta$ for $0\le\beta\le\alpha$ coordinatewise are linearly independent. Indeed take a homogeneous dependence and the lexicographically largest exponent $\beta$ occurring in it. Multiplication by $u^{\alpha-\beta}$ leaves only its nonzero term, as every other term has exponent lexicographically smaller than $\alpha$ at the same total degree.

The corresponding products of linear forms as functions on the binary cube are independent as well. In the unique multilinear representative of a homogeneous product on this cube, its top degree part is exactly the product in the squarefree algebra, since replacing any repeated variable power by the variable lowers the degree. Taking highest degree rules out a dependence. These functions factor through the vector reading, so the number of readings is at least $`\prod_j(1+\alpha_j)`$. Apply $\ln(1+a)\ge a\ln p/(p-1)$ on $[0,p-1]$ to prove (4).

## Deleting a set whose entire cost can be charged

For the current $I$ use $`V=\mathbb F_p^I/L_p(I)`$ and let $`g_i`$ be the images of the coordinate vectors. Their subset sums are labels determined by the original readings. Call a mask sufficient in rank if these columns contain $k=2(p-1)$ disjoint bases of $V$, taking the condition as satisfied when $V=0$. By [Keevash's Theorem 1.1](https://arxiv.org/pdf/2612.28575#page=1) it passes (1). One can also apply (4) just to the union of these bases.

If the current mask is insufficient in rank, choose a subspace $W\le V$ maximizing

~~~math
             k\mathop{\rm codim}W-|\{i\in I:g_i\notin W\}|.
~~~

By [Edmonds' packing theorem](https://kostochk.web.illinois.edu/math583/matroids3.pdf#page=8) the maximum is positive. Put $`D=\{i:g_i\notin W\}`$. This set is nonempty since the columns span. For every subspace $U\ge W$, comparison with $U$ gives

~~~math
                |\{i\in D:g_i\in U\}|\le k(\dim U-\dim W).
~~~

Thus in $V/W$ each subspace contains at most $k$ times its dimension in projected columns of $D$. By the matroid partition theorem in the same reference, these columns can be split into $k$ independent sets.

Now take one word on $D$ for each distinct projected reading. For each chosen word add **every** original reading on $I\setminus D$. The resulting translates are disjoint because their $V/W$ labels are distinct. Hence (4) gives

~~~math
             S_I\ge S_{I\setminus D}+\frac{|D|\ln p}{2(p-1)} .
~~~

Delete $D$ and start again on the smaller mask. The groups and their dimensions may change arbitrarily. The log counts telescope regardless of these changes. This proves (3), with the surviving $J$ even sufficient in rank. Maximizing over $I$ proves the lower bound in (2).

In particular (2)–(3) still hold if passing is everywhere replaced by sufficiency in rank. For the upper bound, each nonempty subset of a dissociated set remains insufficient. This formulation uses only the exact signed relations, linear spans, and disjoint independent sets.

## A unique largest passing subset

Passing sets are closed under unions, even though the relation space is recomputed. For two such sets $`I_1,I_2`$, label the columns by the coordinate images in $`V=\mathbb F_p^{I_1\cup I_2}/L_p(I_1\cup I_2)`$. Relations on either set extend by zeros to relations on the union. Hence the columns of $`I_1`$ alone fill their span $W$ by binary sums, and those of $`I_2`$ alone fill their span. In $V/W$ the latter columns therefore fill the quotient, and positions shared with $`I_1`$ can be omitted because their images vanish. Choose bits on $`I_2\setminus I_1`$ for the quotient target, then bits on $`I_1`$ for the remaining difference in $W$. This proves (1) on the union.

The same proof works for sufficiency in rank. An image of a basis contains a basis of the image. Use the disjoint bases from $`I_1`$ to obtain $k$ disjoint bases in $W$. From $`I_2`$ obtain $k$ disjoint bases in $V/W$, all outside $`I_1`$. Combining corresponding bases gives $k$ disjoint bases in $V$.

In both versions there is a unique largest passing subset of each $I$. Its complement has no nonempty passing subset, and its size is exactly the deletion distance. Consequently

~~~math
                            D_p=B_p .                                \tag{5}
~~~

Moreover if $r$ is the maximum dissociated size then

~~~math
            r\le D_p\le D_p^{\rm rank}\le 2(p-1)r.                   \tag{6}
~~~

Here the superscript means we require sufficiency in rank. To see the last bound start with a mask all of whose nonempty subsets are insufficient in rank. The deletion procedure exhausts it. At each step colour the deleted $D$ in $k$ colours so that each colour is independent in $V/W$. Each colour over **all** steps is dissociated. In any alleged collision use the first step where words in that colour differ. Cancel their identical earlier bits. The combined difference is then a relation on the current mask. In $V/W$ all the later coordinates vanish, contradicting independence of the colour on the deleted positions. This proves (6). The rank version of this argument needs only the matroid theorems.

## A single failed test on consecutive powers

Let the weights be $1,x,\ldots,x^{n-1}$ for $x\ne0$ in any field. If the full interval fails (1), every nonempty mask of the first $\lceil n/2\rceil$ positions fails. Indeed translating a mask leaves all its relations unchanged. If a passing mask has span $w\le\lceil n/2\rceil$ counting both endpoints, its translates inside the word cover the full interval, just by using the two endpoints. Union closure would give a pass. Thus (2) gives

~~~math
                \boxed{\displaystyle
                   S\ge \frac{\ln p}{2(p-1)}\lceil n/2\rceil .}      \tag{7}
~~~

This holds even if the failure is only insufficiency in rank. In particular at three, a single failing input has at least $3^{n/8}$ ordinary sums. The rank conclusion also gives the sharper rate $\ln p/(4(p-1))$ for failure of the small controlling set in [the full-word theorem (3)](forcing-all-additive-labels-on-the-full-word.md#an-obstruction-at-any-prime-of-the-labels), since sufficiency in rank produces such a set.

At a fixed threshold $h$, if $`S<nh`$ and $\ln p\ge 4(p-1)h$, the full set is therefore sufficient in rank. This does not impose the smallness condition on the half-word rate in the full-word theorem. That theorem also allows prescribed erasures.

## The finite criterion for uniform growth

Take $`v_i=x^{i-1}`$ in $`\mathbb F_P`$ at an $n$-bit prime $P$ and a multiplier of order at least $n$. Uniform exponential growth is equivalent to the following assertion.

**There is a fixed $\eta>0$ such that at every sufficiently large input some mask $I$ requires at least $\eta n$ deletions before (1) holds at $p=3$.**

One can require instead a mask of size at least $\eta n$ on which every nonempty submask fails (1). In either test one can use the rank formulation, or any fixed odd prime in place of three. Indeed the lower bound in (2) yields growth with exponent $\eta(\ln3)/4$ for the deletion test at three. Conversely if $S\ge cn$ then $`B_3\ge\eta n`$ for any sufficiently small $\eta>0$ with $`-\eta\ln\eta-(1-\eta)\ln(1-\eta)<c`$, by the binomial upper bound.

For the hereditary version it is enough on every nonempty submask to find **one** assignment meeting every vector in the span, as described after (1). It would suffice to construct such a mask of linear size. We have not proved that existence statement. The original finite group supplies only the zero sums, and all the linear combinations in this test are taken in characteristic three.
