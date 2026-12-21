# A short mask in a modified metric

Let $I$ be a finite list of sites with values $z_i$ in an abelian group. Let $m\ge1$ be the maximum size of a sublist with all binary sums distinct. For $D\subseteq I$ write

~~~math
       \Lambda_D=\left\{v\in\mathbb Z^D:\sum_{i\in D}v_i z_i=0\right\}.
~~~

Identify coordinate subspaces by zero padding. Put $b=10^6m$ and $\epsilon=10^{-3}$. Let $Q$ be any real symmetric matrix on $\mathbb R^I$ with $Q\succeq\mathrm{Id}$ and $Q_{ii}\le1+\epsilon$. Write $`\|v\|_Q^2=v^{\mathsf T}Qv`$.

**Lemma.** There are $B\subseteq I$ of size at most $b$, a lattice $L\subseteq\Lambda_B$ primitive in $\Lambda_B$, and $b_i\in\mathbb Z^B$ for every $i\in I$ with the following properties.

* Every rank-$`j`$ orthogonal quotient of $L$ has covolume at most $(\sqrt2)^j$ in the $Q$ metric. Here the quotient is by a primitive sublattice and is realized by orthogonal projection off its real span.
* We have $b_i=e_i$ for $i\in B$ and, at all sites,

~~~math
       e_i-b_i\in\Lambda_I,\qquad
               \mathop{\mathrm{dist}}_Q(e_i-b_i,\mathop{\mathrm{span}}L)\le2 .
~~~

One finite family of these data suffices for all such $Q$, with closed sets of admissible metrics for each choice.

## Greedy construction

Let $u=\ln\sqrt2$. For each $D$ take the greatest-rank minimizer $L_D$ in

~~~math
     C_Q(D)=\min_{N\subseteq\Lambda_D}
      \big(\ln\det_Q N+(|D|-\mathop{\mathrm{rank}}N)u\big),
              \qquad d_D=|D|-\mathop{\mathrm{rank}}L_D .
~~~

Covolumes are in the spans, including $\det_Q 0=1$. Minima exist by discreteness in exterior powers. By the [lattice comparisons](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#lattice-comparisons), $L_D$ is primitive in $\Lambda_D$, satisfies the asserted quotient bound, and embeds into $L_{D'}$ for $D\subseteq D'$. Indeed the restrictions of the same metric make all the padding maps isometries. The cost is nondecreasing on adjoining one site. If the new minimizer uses the site, intersect it with the old coordinate space. The discarded rank-one quotient has length at least one since the new coordinate is integral and $Q\succeq\mathrm{Id}$. If it does not use the site, the cost rises by $u$ and the minimizer is the padded old one.

The [binary comparison and Sauer bound (4)](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#a-weighted-bound) in the ordinary Euclidean metric give

~~~math
             C_Q(D)\le 48m(1+\ln(1+|D|/m))+\epsilon|D|/2.
~~~

In fact, for a Euclidean orthonormal matrix $U$ of columns spanning the ordinary minimizer, the change in log covolume is

~~~math
       \tfrac12\ln\det(U^{\mathsf T}QU)
            \le\tfrac12\mathop{\mathrm{tr}}(U^{\mathsf T}(Q-\mathrm{Id})U)
            \le\epsilon|D|/2 .
~~~

Start with the empty set and adjoin any site whose addition increases the cost by at least $1/100$ or decreases the codimension. By inclusion, the codimension can rise by at most one, and only if the new site is unused. Such a rise costs $u$. Since the codimension starts at zero and remains nonnegative, there are at most as many decreases as costly steps. Thus the stopping set $B$ satisfies

~~~math
    |B|\le200 C_Q(B)\le9600m(1+\ln(1+|B|/m))+0.1|B| .
~~~

This gives $|B|\le10^6m$ because $(1+\ln(1+t))/t$ decreases for $t>0$ and the inequality fails at $t=10^6$.

Put $L=L_B$. At termination, adjoining any remaining $i$ leaves the codimension unchanged and increases the cost by less than $1/100$. The enlarged minimizer uses coordinate $i$, and its coordinate kernel is $L$ by inclusion, equal rank and primitivity. A generator of the rank-one quotient has a representative with positive integer coordinate $a$ at $i$. Its quotient length is less than $e^{1/100}$ by the cost increase, and at least $a$ by the metric lower bound. Hence $a=1$, and the representative $e_i-b_i$ has the required properties.

## Finiteness

There are finitely many choices of $B$. The ordinary covolume of $L$ is bounded by $(\sqrt2)^{|B|}$ by the full quotient bound and $Q\succeq\mathrm{Id}$. The integral exterior product of a basis therefore has bounded coordinates and determines the span. Primitivity in $\Lambda_B$ then determines $L$.

For fixed $B,L$, the projection of $\mathbb Z^B$ off the rational span of $L$ in the ordinary metric is discrete. Only finitely many projections of $b_i$ occur since these have length at most two. Two choices with the same projection and the required reading differ by an element of $`\Lambda_B\cap\mathop{\mathrm{span}}L=L`$. Choose one representative for each possibility, keeping $b_i=e_i$ on $B$. This does not change the distance condition. Finally each quotient covolume is a ratio of covolumes of fixed lattices, continuous in $Q$, and distances to fixed subspaces are continuous as well. The weak inequalities in the lemma therefore give closed admissibility for each choice.

## Applying the mask to another list

For the data above let $U$ be the space of functions $i\mapsto\langle c,b_i\rangle$ with $c\in\mathbb R^B$ annihilating $L$. Pairings here are ordinary coordinate pairings, independent of the metric. Restriction to $B$ recovers $c$, so $\dim U\le b$.

Let $A$ have columns $v_i$ of length at most one in a Euclidean lattice of rank at most $b$. Suppose that all relations $\Lambda_I$ map into a fixed kernel in this lattice. Assume that for the source metric $Q$ all but at most $e$ singular values of $A$ are at most a fixed $K\ge1$, where $0\le e\le b$. Then one can choose $j$ independent vectors in that kernel, for some $j\le b$, of log volume at most

~~~math
                  O_K\big(j+e\ln(2b/e)\big),                          \tag{1}
~~~

so that after orthogonal projection off the chosen vectors, every row function of the projected list belongs to $U$. The second term is zero at $e=0$. A row function means the result of applying a single linear functional to all columns.

Take a lattice basis of $A L$ and extend it to a maximal independent family with vectors $A(e_i-b_i)$. For a functional annihilating these vectors, its values on $B$ annihilate $L$ and give all its values by the rule defining $U$. This proves the row assertion.

For the volume, let $`h=\mathop{\mathrm{rank}}(A L)`$ and $k=j-h$. The image is discrete, so the kernel on $L$ spans the real kernel on its span. The first $h$ vectors cost at most $2^{h/2}$ times the largest $h$-dimensional volume multiplier of $A$ on the coordinate space of $B$, by the quotient property. For the remaining $k$ vectors project off $A L$. In their inputs we can subtract arbitrary real vectors of $`\mathop{\mathrm{span}}L`$ so that each has $Q$-length at most two. These inputs are supported on $B$ and at most $k$ extra sites. The volume factor is at most $2^k$ times the largest $k$-dimensional volume multiplier on this enlarged coordinate space.

On either coordinate space the sum of squared singular values for the restricted metric is at most $2b$, by the column bound and $Q\succeq\mathrm{Id}$. At most $e$ singular values exceed $K$ by restriction. Thus the top $l$ singular values have product at most

~~~math
               K^{l-y}(2b/y)^{y/2},\qquad y=\min(e,l),
~~~

using the arithmetic-geometric mean and omitting the last factor at zero. For $0\le y\le e\le b$, $y\ln(2b/y)\ll e\ln(2b/e)$. Multiplying the estimates at $l=h,k$ proves (1).

## Projecting successive families

Suppose a lattice $\Lambda$ has a homomorphism to the additive group of $\mathbb F_p$, called its reading. Suppose every independent family in $\Lambda$ has volume at least $\exp(-D)$. At any step let $N$ be generated by the independent kernel vectors collected so far and $\Pi$ the orthogonal projection off their span.

If the saturation $`\Lambda\cap\mathop{\mathrm{span}} N`$ has a nonzero reading, $N$ has index at least $p$ in this saturation, so

~~~math
                          \ln p\le D+\ln\det N .                       \tag{2}
~~~

Otherwise the projected lattice $\Pi\Lambda$ inherits the reading. One can lift any independent family in the projected kernel to $\Lambda$ and append it to the list. The increase in $\ln\det N$ equals the log volume of the projected family. Later projections are compositions of these projections.

For a matrix $A$ of columns in $\Lambda$, a useful preliminary change of metric is to send all vectors and the lattice through the invertible contraction

~~~math
                        S=(\mathrm{Id}+A W A^{\mathsf T})^{-1/2},       \tag{3}
~~~

for nonnegative diagonal $W$. If the columns have length at most one, $D$ need increase by at most $`\mathop{\mathrm{tr}}(W)/2`$. Indeed the largest possible log volume loss is $`-\ln\det S\le\mathop{\mathrm{tr}}(A W A^{\mathsf T})/2`$. Moreover $`\|SAW^{1/2}\|_{\rm op}\le1`$ by the singular value formula. Transporting the reading along this invertible map preserves all the group statements.
