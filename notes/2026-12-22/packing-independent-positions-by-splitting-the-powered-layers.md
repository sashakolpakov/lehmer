# Packing independent positions by splitting the powered layers

## The Mahler term at every mask

Let $I$ be a finite set of nonnegative integers. Label its sites by arbitrary elements $`y_i`$ of an abelian group. Write $r(J)$ for the largest size of a subset of $J$ on which the binary sums of these labels are all distinct. Put $u=\ln\sqrt2$ and use the lattice cost

~~~math
 B_v(J)=\min_{M\subseteq\Lambda_J}
       \big(\ln\det M+v(|J|-\mathop{\mathrm{rank}}M)\big),
 \qquad
 \Lambda_J=\{a\in\mathbb Z^J:\sum_{i\in J} a_i y_i=0\}.
~~~

Here $M$ runs over sublattices, the determinant is covolume in the real span, and the zero lattice has determinant one. Write $`M_v(J)`$ for the largest-rank minimizer.

Let $G$ be a monic integral polynomial with nonzero constant term. Assume that for every $`a\in M_v(I)`$ the polynomial $`\sum_{i\in I}a_i T^i`$ is divisible by $G$, where $v\ge u$. Write $`H_G=\ln M(G)`$ for its log Mahler measure. Keep all multiplicities. Put

~~~math
 \rho(G)=
 \begin{cases}
    1,& H_G\ge u,
    \\ H_G/(2u),& H_G\lt u.
 \end{cases}
~~~

**Theorem.** For every $J\subseteq I$ and all nonnegative weights $`a_i`$ there is a subset $K\subseteq J$ with

~~~math
       \sum_{i\in K}a_i\ge\rho(G)\sum_{i\in J}a_i,
         \qquad B_u(K')=u|K'|\quad(K'\subseteq K).                  \tag{1}
~~~

In particular,

~~~math
         \boxed{\displaystyle
           r(J)\ \ge\ \frac{\rho(G)}{2048}|J|.}                     \tag{2}
~~~

There is also a dissociated subset carrying at least $c\rho(G)$ times the total weight, where $c>0$ is absolute. Here dissociated means that all its binary sums are distinct. The proof of this weighted version uses a selection lemma of Bourgain. For ordinary powers on an interval one can take $c=1/4096$ by translation alone.

For example one can use the minimal polynomial of a nonzero algebraic integer at its native reading. At a prime the assumption need only hold on the single minimizing lattice at the original width. The statement requires neither a degree bound nor a lower bound for the measures of other units in the field.

The same conclusions hold for an arbitrary nonzero $G\in\mathbb Z[T]$ if divisibility is in $\mathbb Z[T]$. Remove any monomial power and change the sign if needed, preserving the measure and weakening the constraint. If the resulting leading coefficient has absolute value at least two, every nonzero multiple has leading coefficient of absolute value at least two. In a basis with distinct highest indices, orthogonalization in increasing order preserves these coefficients. Thus every rank-$`k`$ lattice of such multiples has determinant at least $2^k$, which gives full cost on every mask by the inclusion below. This handles the nonmonic case directly.

## Assigning the powered layers to the residues

Write $`C_F(J)`$ for the same cost at threshold $u$ with the relation lattice replaced by the coefficient vectors on $J$ divisible by $F$. By the [inclusion of minimizers under padding and increasing the threshold](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), every $`M_u(J)`$ pads into $`M_v(I)`$. Consequently

~~~math
                u|J|\ge B_u(J)\ge C_G(J).
~~~

The first bound uses the zero lattice. Whenever $`C_F(K)=u|K|`$, we have $`C_F(K')=u|K'|`$ on all subsets, by padding a trial from $K'$ into $K$.

For an integer $q\ge2$ form the [powered layers](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) $`F_1,\ldots,F_q`$. At each $z\ne0$ the multiplicity in $`F_j`$ is the $`j`$th largest among the multiplicities in $F$ of the $q$ preimages under $T\mapsto T^q$, including zeros. We always take the polynomials monic. They are integral by Galois invariance and integrality of the roots. They have nonzero constant term, and

~~~math
    \sum_{j=1}^q \deg F_j=\deg F,\qquad
    H_{F_1}\ge\cdots\ge H_{F_q}\ge0,\qquad
    \sum_{j=1}^q H_{F_j}=qH_F.                                      \tag{3}
~~~

The last identity sums $`\ln^+|z|`$ with multiplicity. The constant polynomial one is allowed.

Choose any cyclic ordering of residues starting at $b$, so $`r_j`$ is the representative of $b+j-1$ in $[0,q)$. For sets $`J_j`$ of nonnegative indices,

~~~math
     J=\bigcup_{j=1}^q(r_j+qJ_j)
       \quad\Longrightarrow\quad
                   C_F(J)\ge\sum_{j=1}^q C_{F_j}(J_j).              \tag{4}
~~~

To prove this, filter a trial lattice $M$ by intersection with the first $j$ residue classes in this order, starting at the zero lattice. Project the $`j`$th intersection onto the $`j`$th class, renumbered by $`J_j`$, and call the image $`L_j`$. Its rank is the increase in rank at that step. Its determinant is at most the determinant of the orthogonal quotient by the preceding intersection, since the coordinate projection is a contraction and has exactly that kernel. Thus $`\det M\ge\prod_j\det L_j`$.

The elements producing this image have the form

~~~math
             A(T)=\sum_{i=1}^j T^{r_i} A_i(T^q),
                    \qquad F\mid A .
~~~

If $z$ has multiplicity $h>0$ in $`F_j`$, take $j$ distinct $`q`$th roots $w$ of $z$ with multiplicity at least $h$ in $F$. At all of them $A$ vanishes through order $h-1$. The matrix $`(w^{r_i})_{w,i}`$ is invertible. Indeed the columns differ from those with exponents $b,\ldots,b+j-1$ only by nonzero factors that are powers of $z$, giving a row-scaled Vandermonde matrix. Evaluation therefore gives $`A_i(z)=0`$ for all $i$. Inductively, if derivatives of the $`A_i`$ of orders below $e$ vanish at $z$, the order-$`e`$ derivative equations at the $w$ reduce to the same matrix with row factors $(q w^{q-1})^e$. Thus all $`A_i`$ vanish to order at least $h$. In particular $`F_j\mid A_j`$, proving (4) after adding the codimension costs.

## Repeated splitting with weights

Start with $(F,J)=(G,J)$. If $`H_F\ge u`$, keep every site. In fact a rank-$`k`$ lattice of multiples of $F$ has log determinant at least $`kH_F`$. Take a basis with distinct highest indices, in increasing order, by successive elimination over the integers. Each orthogonalized polynomial still has leading coefficient of absolute value at least one and is divisible by $F$ over the reals. Jensen and Parseval bound its coefficient norm below by $`e^{H_F}`$. This proves $`C_F(J)=u|J|`$.

If $F=1$ take no sites. If $F$ is nonconstant and $`|J|\le1`$, take all sites since a single monomial cannot be divisible by $F$. These rules handle all terminal cases.

Otherwise use (4) with $q=2$, assigning the heavier parity class to $`F_1`$. Let $`A_1\ge A_2`$ be the sums of site weights in the two classes. Transfer each weight unchanged to its renumbered site. Since $`H_F\lt u`$, both children have measure below $2u$ by (3). Hence

~~~math
 \begin{aligned}
      A_1\rho(F_1)+A_2\rho(F_2)
         &\ge \frac{A_1 H_{F_1}+A_2 H_{F_2}}{2u}
         \\ &\ge (A_1+A_2)\frac{H_F}{2u}.
 \end{aligned}                                                       \tag{5}
~~~

Recurse on each child. The largest index is at most half its former value after renumbering, so this terminates even for masks with large gaps. Lift the retained positions back into their parity classes and take their union. By (4) full cost on both retained sets implies full cost on their union. Inequality (5) proves the weight assertion by induction. This establishes (1).

To get (2) take unit weights. For the retained set $K$, put $`s=|K|`$ and $r=r(K)$. If $s>0$, the [binary atom comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and [binary Sauer estimate (4)](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#a-weighted-bound) give

~~~math
                   us=B_u(K)\le48r(1+\ln(1+s/r)).
~~~

Here $r>0$, since $r=0$ would give just one reading and zero cost by the same comparison. The function $x\mapsto x(1+\ln(1+1/x))$ increases for $x>0$, and $`48(1+\ln2049)/2048<u`$. Thus $r>s/2048$. This proves (2).

## Retaining rank at small widths

There is a stronger bound for any prescribed sequence of splits, including different choices of the stride and the cyclic order at different nodes. For each leaf $(F,J)$ let $`d_F(J)`$ be the rational dimension spanned by the remainders $T^i\bmod F$ for $i\in J$. For $F=1$ take dimension zero. Then

~~~math
 r(I)\ \ge\ \frac1{2048}
       \sum_{\text{leaves }(F,J)}
                    \max\{d_F(J),\rho(F)|J|\}.                        \tag{6}
~~~

Indeed choose positions giving a basis of that span, which have no nonzero relation modulo $F$ and thus full cost. Alternatively use (1) in the kernel of divisibility by $F$, or directly the repeated splitting construction. Keep whichever set is larger at each leaf. Lift by (4) and apply the same Sauer argument once, at the original sites. The constant is independent of the depth. For an interval of $m$ sites at a leaf the rank is exactly $\min(m,\deg F)$ since $T$ is invertible modulo $F$ over the rationals.

In particular if a node has $2m$ consecutive positions, the sum of the two child ranks is $`\min(m,\deg F_1)+\min(m,\deg F_2)`$. When $\deg F\le m$ this retains the entire degree by (3). In (6) one may take the rank on some leaves and the measure term on others. This counts the contributions on disjoint positions without requiring a common stopping depth.

## Weighted distinct sums

Take the set $K$ of (1). Every subset of it has a dissociated subset of at least $1/2048$ of its size, by the proof of (2) applied to that subset. In particular no label is zero, and at most $2048$ positions have the same label. Keep a position of largest weight for each different label, retaining at least $1/2048$ of the weight.

We use [Bourgain, *Sidon sets and Riesz products*, Lemma 2, pp. 140–141](https://aif.centre-mersenne.org/item/10.5802/aif.1003.pdf#page=4). For disjoint dissociated sets of labels with successive sizes increasing by a factor greater than an absolute $R$, one may keep at least a tenth of each set with their union dissociated. The labels can be taken in the discrete subgroup they generate, viewed as the character group of its compact dual. Bourgain's quasi-independence is exactly dissociation here.

Order the remaining positions by nonincreasing weight. Partition into successive blocks of sizes $1,A,A^2,\ldots$ for an integer $A>2048R$, with a possible final incomplete block. In each full block take a dissociated subset of at least $1/2048$ of that size. The sizes increase by factors greater than $R$. Bourgain's lemma gives a dissociated union retaining at least $1/20480$ of every full block by cardinality.

Its weight on a full block is at least $1/(20480 A)$ times the entire weight on the next block, even when the latter is incomplete. Also the initial singleton is kept if present. Adding gives the claimed estimate, for example with $c=1/(2048(1+20480A))$.

## The actual powers and the remaining cost

Suppose $I=[0,n)$ and $`y_i=x^i`$ in a field with $x\ne0$. For any nonnegative weights on $I$ there is a dissociated subset of weight at least $\rho(G)/4096$ times the total weight. Indeed take a dissociated set of size $r(I)$, translate by a uniform integer between $1-n$ and $n-1$ inclusive, and intersect with $I$. Multiplication by a nonzero scalar preserves dissociation. Each position is covered with probability $r(I)/(2n-1)$, giving the claim by (2).

For an application to the [short-prefix question](a-short-prefix-at-large-thresholds-and-the-size-of-a-dissociated-set.md), let $S$ be log support on the full interval. If $S/n\to0$ and $r(I)=o(S)$, then **every** eligible common divisor $G$ of the minimizing rows satisfies

~~~math
                            nH_G=o(S).                               \tag{7}
~~~

This follows immediately from (2), uniformly over $G$. In this case the cost cannot come mainly from the log measure. To make the remaining term precise, take a width $m\asymp n$ with $m\le n$ where the threshold-$`u`$ minimizing lattice consists of all fitting shifts of a monic $F$ with nonzero constant term. Such a width exists for the prime inputs below. Apply (2) at width $m$, where the dissociated size is at most $r(I)$. Also $\deg F\le2048 r(I)$ by (6) without splitting, since the lattice is nonzero by $`B_u([0,m))\le48S=o(m)`$. Thus with $`E_F(a)`$ denoting log covolume of the first $a$ shifts minus $`aH_F`$,

~~~math
       B_u([0,m))=(m-\deg F)H_F+E_F(m-\deg F)+u\deg F
                   = E_F(m-\deg F)+o(S).
~~~

The cost at this width is comparable to $S$ by subadditivity, translation invariance and the binary comparison. This leaves the excess $`E_F`$ uncontrolled by (2). A bound for that excess by a constant times the dissociated size in this regime would remove the remaining loss in the short-prefix estimate.

For an $n$-bit prime and $x\ne0$, existence follows from the [consecutive-width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). At every width between $n/2$ and $n$ the codimensions are at most $48S/u=o(n)$, and they decrease weakly since the minimizing spans are nonzero. Some adjacent pair has equal codimensions. At the earlier width $m$ the lattice is saturated in the ambient integer lattice since the determinant is at most $`\exp(48S)<p`$. The cited argument gives all fitting shifts of a primitive integral $F$ with both endpoints nonzero. Its degree is the codimension, and Jensen on the shifts gives $`(m-\deg F)H_F\le48S`$. Thus $`H_F=o(1)`$ and both integer endpoints have absolute value one. Adjust the sign to make $F$ monic.
