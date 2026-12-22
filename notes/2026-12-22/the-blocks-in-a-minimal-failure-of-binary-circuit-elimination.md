# The blocks in a minimal failure of binary circuit elimination

Take a finite list of weights in an abelian group with no elements of order two or three. A mask is dissociated if its binary sums are distinct. Call a minimal nondissociated mask a circuit. The two signs of a circuit equation are unique up to simultaneous reversal, since the difference of two equations divided by two would give a signed relation on a proper subset. Call a pair of distinct circuits bad if their symmetric difference is dissociated.

Choose an **inclusion-minimal union** $U$ of a bad pair. This minimality is among all bad pairs of the restricted list, with no prescribed maximum. Each proper subset of $U$ has a binary matroid of dissociated masks by [the local circuit criterion](two-minimal-relations-whose-symmetric-difference-is-dissociated.md#from-the-local-condition-to-a-totally-unimodular-matrix). In particular on any proper subset the symmetric difference of any two circuits is a disjoint union of circuits. Indeed in a binary representation the columns of each circuit sum to zero, and one can repeatedly remove a circuit from any nonempty zero sum.

## All the circuits of one piece

There are disjoint nonempty blocks $`B_1,\ldots,B_t`$ and a remaining set $R$, possibly empty, partitioning $U$. The list of **all** its circuits is

~~~math
                C_j=U\setminus B_j\qquad(1\le j\le t).
                                                                    \tag{1}
~~~

Every pair of them is bad. There are just two possibilities.

* If $R$ is nonempty, removing any one site of $R$ leaves a dissociated mask of size $`|U|-1`$.
* If $R$ is empty, then $t\ge4$. Removing one site from each of any two distinct blocks leaves a dissociated mask of size $`|U|-2`$, the maximum size in $U$.

To prove this, start with a bad pair $C,D$ of union $U$. Write $A=C\setminus D$, $B=D\setminus C$ and $J=C\cap D$. Both $A,B$ are nonempty by minimality of the circuits. The sets $A\cup B$ and $J$ are each dissociated.

Let $T$ be a third circuit. It meets $J$ because $A\cup B$ is dissociated. If $T$ misses a site of $A$ and a site of $B$, then $D\cup T$ and $C\cup T$ are both proper subsets. Hence $D\mathbin{\triangle}T$ and $C\mathbin{\triangle}T$ each split into disjoint circuits. All these circuits avoid any chosen $z\in J\cap T$. In the binary representation on $`U\setminus\{z\}`$, both symmetric differences therefore sum to zero. Their sum makes $C\mathbin{\triangle}D$ a nonempty zero sum, impossible.

If $T$ misses a site of $A$ but contains $B$, then $D\mathbin{\triangle}T$ contains a circuit by properness of $D\cup T$. It lies inside $C$, so equals $C$. This would make $T=C\mathbin{\triangle}D$, also impossible. Interchanging $A,B$ rules out the other case. Thus every third circuit contains $A\cup B$. If two such circuits omitted a common site, their nonempty symmetric difference would contain a circuit and lie inside $J$. This proves that all circuit complements are disjoint.

With $R=\varnothing$, two blocks would make the original circuits disjoint, while three would make the original symmetric difference a circuit. Thus $t\ge4$ in that case. In both cases $`B_i\cup B_j`$ contains no circuit for $i\ne j$. The deletion assertions follow from (1).

## Independent relations after deleting one or two sites

For a dissociated mask $D$ let $h(D)$ be the dimension over $`\mathbb F_2`$ of the span of reductions of integer relations on $D$ of height at most two. The relation must hold at the actual weights before taking parity. Each nonzero such relation certifies a collision of distinct words with digits $0,1,2$.

**Theorem.** One can choose a largest dissociated mask $D$ in $U$ such that

~~~math
 \boxed{\displaystyle
 h(D)\ \ge
 \ \begin{cases}
    t-1,&R\ne\varnothing,
    \\ \max(1,t-4),&R=\varnothing .
 \end{cases}}                                                       \tag{2}
~~~

All the witnesses can be taken as differences of oriented circuit equations in $U$. For any dissociated mask $M$ on the ambient list with $`|U\setminus M|\le2`$, one always has $h(M)\ge t-4$, improved to $t-1$ if only one site is missing.

Indeed, restrict the signed circuit equations to $U\setminus M$. No restriction is zero by dissociation. Up to reversing signs there are at most four possible restrictions on two sites,

~~~math
                      (1,0),\ (0,1),\ (1,1),\ (1,-1).
~~~

On one site there is just one. Orient each class consistently and subtract a reference equation in that class from every other one. The differences vanish outside $M$ and have height at most two. Their reductions are indicators of pairs of blocks, one reference block and one other block in the class. They are independent because each other block occurs in exactly its own row. This proves the general assertions and (2) except when $R$ is empty and $t=4$.

In this last case choose two circuits. They meet on two whole blocks. If at some site of each of the two blocks the relative signs of the equations are the same, delete those two sites and subtract the equations after orienting them to agree there. This gives the required nonzero row. Suppose instead that this fails for every pair. The relative signs of any two equations must then be constant on each of their two shared blocks and opposite between the blocks.

Choose reference signs on each block from any equation containing it, and let $`z_j`$ be the corresponding signed sum of block $`B_j`$. The four circuit equations take the form $Sz=0$ where $S$ has zero diagonal and off-diagonal entries $\pm1$. Every two rows are orthogonal by the opposite relative signs. Thus $SS^{\mathsf T}=S^{\mathsf T}S=3I$ as integer matrices. It follows that $`3z_j=0`$ for all $j$, impossible since each block is dissociated and the group has no elements of order three. This finishes (2).

## Packing the original positions

For any list of $n$ positions write $r$ for its largest dissociated size and $b$ for the largest size of a restriction whose dissociated masks form a binary matroid. Take any maximal collection of pairwise disjoint inclusion-minimal bad unions $`U_1,\ldots,U_l`$. Then

~~~math
 \boxed{\displaystyle
      n-b\le\sum_{i=1}^l|U_i|\le l(r+2).}                           \tag{3}
~~~

In fact the uncovered positions have no bad pair, hence give a binary matroid by the same local criterion. Each piece has at most $r+2$ positions by the deletion assertions. In particular $b=o(n)$ forces coverage of all but $o(n)$ sites. This remains true if one begins with any prescribed sublist after replacing $n$ on the left by its size and keeping the same global $b,r$.

On each piece make the deletions in (2). The union of these locally dissociated masks carries at least

~~~math
      \sum_{i:R_i\ne\varnothing}(t_i-1)
            +\sum_{i:R_i=\varnothing}\max(1,t_i-4)                  \tag{4}
~~~

independent parity reductions of height-two relations, by disjointness. In particular one can take $l$ with pairwise disjoint supports. The union of the retained masks need not itself be dissociated.

## A common minor of determinant one

There is a larger family if the supports may overlap. For each pair of distinct oriented circuit equations take their difference only when its **entire support**, including the sites with coefficient of magnitude two, is dissociated. A restriction is binary exactly when it has no such difference. In one direction the odd sites of such a difference are the symmetric difference of the two circuits, a nonempty dissociated mask. In the other direction apply (2) to a minimal bad union in the restriction.

Consequently there are at least $n-b$ such differences with a common square minor of determinant one. More generally for every sublist $I$ of size greater than $b$ one can find

~~~math
 \boxed{\displaystyle
 m=|I|-b,\qquad
 R_1,\ldots,R_m\text{ supported in }I,\qquad
 (R_k(i_j))_{1\le k,j\le m}
       \text{ upper triangular with diagonal }1.}                 \tag{5}
~~~

Indeed take an allowed difference on the current list, choose a position with odd coefficient and orient the difference to have coefficient one there. Record the row and delete just that position. Circuits of a restriction are circuits of the whole list. As long as more than $b$ positions remain there is another allowed difference. The deleted positions in order give the columns of (5).

Thus if $b=o(n)$ there are $n-o(n)$ witnesses independent simultaneously over every field. The rows even span a direct summand of the integer coordinate lattice, by the unimodular projection onto the selected columns. Each row is supported on at most $r$ sites. Solving the rows in reverse order expresses all original weights integrally on the last $b$ positions. The coefficients in these final expressions need not have height two. It is the successive substitutions that have bounded height and use dissociated supports.

There are two ways to impose further restrictions on these rows.

* Prescribe any partition into $q$ parts. Applying (5) separately within parts gives at least $n-qb$ rows, each wholly inside one part, and the same triangular conclusion. For example take the residue classes modulo $q$.
* Before each row forbid up to $e$ unordered pairs of surviving sites, chosen after seeing all preceding rows. We may require the new row to contain no forbidden pair. On $N$ remaining sites the forbidden graph has an independent set of size at least $N^2/(N+2e)$. Indeed in a random ordering keep each vertex preceding all its neighbors and apply Cauchy–Schwarz to the sum of reciprocal closed degrees. While $N>b+\sqrt{2be}$ this size exceeds $b$. Find the next difference on that independent set and proceed as in (5).

In particular $b=o(n)$ and $e=o(n^2/b)$ still give $n-o(n)$ rows under adaptive exclusions. This permits, for instance, forbidding every pair of positions at distance at most $h$ for any $h=o(n/b)$.

## When can the witnesses lie on a common maximum?

There is an elementary distinction for the whole list. If a maximum together with one extra position contains two circuits, their symmetric difference is in the maximum and thus dissociated. Inside their union choose an inclusion-minimal bad union. It has only one site outside that same maximum, so all $t-1$ independent witnesses already lie on the maximum.

Otherwise the dissociated masks form a matroid. To see this, take a maximum $M$. For every outside site $x$ there is exactly one circuit on $`M\cup\{x\}`$ by maximality and the hypothesis. Replacing any site of that circuit other than $x$ by $x$ gives another maximum. For a given dissociated $I$ maximize $`|I\cap M|`$ over maxima. Any $x\in I\setminus M$ would allow an exchange removing a site outside $I$, so $I\subseteq M$.

In fact for maxima $M,N$ and $x\in M\setminus N$, choose a maximum $T$ inside $`(M\cup N)\setminus\{x\}`$ meeting $M$ in as many sites as possible. Such a choice exists because $N$ qualifies. If $T$ misses any further site of $M$, adding it gives a unique circuit using some site outside $M$. Removing that site improves the intersection. Thus $M$ can exchange any such $x$ for a site of $N\setminus M$.

Now suppose $I$ is a maximal dissociated subset of a restriction $W$. If some maximum $N$ meets $W$ in more than $`|I|`$ sites, choose a maximum $M$ containing $I$ and maximizing its intersection with $N$. Since $M\cap W=I$, there is a site of $M\setminus N$ outside $W$. Exchanging that site for one in $N\setminus M$ improves the intersection while preserving $I$. Hence all maximal dissociated subsets in every restriction have the same size, which proves the matroid assertion.

In this matroid case every minimal bad union has $R=\varnothing$. Otherwise deleting a site of $R$ gives a dissociated mask extending to an ambient maximum, contradicting uniqueness after the site is restored. Hence (2) places its witnesses on some ambient maximum. For a disjoint family as in (3), put

~~~math
      \Delta=\sum_i (|U_i|-2)
               - \mathop{\mathrm{rank}}\left(\bigcup_i U_i\right).
~~~

There is an ambient maximum carrying at least $l-\Delta$ independent height-two witnesses with disjoint supports from the family. Indeed choose the local bases in (2). Their union spans the union of the pieces. Deleting $\Delta$ sites of the chosen bases leaves a basis of that union, which extends to a maximum. At most $\Delta$ pieces lose a site, so each intact piece contributes all its witnesses. In particular if $\Delta=0$ the entire count (4) is simultaneous. A high rank loss between the pieces remains a possible obstruction.
