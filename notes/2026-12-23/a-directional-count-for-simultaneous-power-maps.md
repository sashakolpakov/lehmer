# A directional count for simultaneous power maps

## Counting overlaps of conjugates

Let $F$ be monic integral of degree $D$ and unit constant term, with no root of unity. Repetitions are permitted. Write $`H_F=\ln M(F)`$ and suppose every nontorsion algebraic unit of degree at most $D$ has log measure at least $h>0$. Let $\mathcal Q$ be a finite set of primes with

~~~math
                q\nmid r-1\qquad (q,r\in\mathcal Q).
~~~

For a set $I\subseteq\mathcal Q$, first delete from $F$ all irreducible factors of the form $`R_0(T^q)`$ for at least one $q\in I$. Now let $s(I)$ be the largest number of **distinct** remaining roots having the same $`k`$th power, where $`k=\prod_{q\in I}q`$. Use $s(I)=0$ for an empty list of roots, and write $s(q),s(q,r)$ for singletons and pairs.

**Lemma.** Put $`M=H_F/h`$. There are nonnegative integers $`a_q,c_{qr}`$ with

~~~math
 \boxed{\begin{aligned}
       s(q)&\le 1+a_q, &
       s(q,r)&\le 1+a_q+a_r+c_{qr}\quad(q\lt r),
       \\ \sum_q a_q&\le M, &
       \sum_{q\lt r}c_{qr}&\le M^2/2 .
 \end{aligned}}                                                       \tag{1}
~~~

If no irreducible factor of $F$ has the deleted form at any $q\in\mathcal Q$, there is a subset $\mathcal Q'$ obtained by discarding at most $M$ primes such that raising to the power $`\prod_{q\in\mathcal Q'}q`$ is injective on the distinct roots of $F$. There is no dependence on the sizes of the primes or the number of conjugates.

## Passing to sets of bounded size

Write $`N=\prod_{q\in\mathcal Q}q`$. Group the distinct irreducible factors by the conjugacy class of the $`N`$th power of a root. For one such group choose a representative $y$ and put $K=\mathbb Q(y)$. Fix one $`N`$th root of $y$. Using it and primitive $`q`$th roots of unity, label the $`N`$th roots of $y$ by the points of

~~~math
                       \prod_{q\in\mathcal Q}\mathbb F_q .
~~~

A label $`(u_q)`$ represents the fixed root times the product of the chosen primitive roots raised to exponents $`u_q`$. Galois over $K$ acts by affine transformations on each coordinate separately. Indeed the fixed root is multiplied by an $`N`$th root of unity and the action on each group of $`q`$th roots of unity is powering by an invertible residue. Denote the image of this action by $B$.

The subgroup $A$ of pure translations in $B$ is the product of the additive groups of a set $U$ of coordinates. This follows by the coprimality of their orders. On the remaining coordinates $B$ acts through $B/A$, which embeds via the linear parts into $`\prod_q\mathbb F_q^\times`$. Thus $`|B/A|`$ is coprime to every prime of $\mathcal Q$. On each remaining coordinate its action has a fixed point, obtained by averaging the orbit of any point in that field.

Choose a root $\gamma$ using these fixed points, with arbitrary coordinates in $U$. Its orbit over $K$ has size precisely $`|A|`$. Every other orbit above $y$ is a union of full $A$-cosets. An irreducible factor $R$ in this group gives just one orbit above $y$, since a conjugation between two of its roots above $y$ fixes $y$. Its orbit size is $\deg R/[K:\mathbb Q]$. In particular $`\deg\gamma=[K:\mathbb Q]|A|\le\deg R`$.

All $`N`$th roots of $y$ are nontorsion units of equal absolute logarithmic height. Equivalently, for each of them the log measure divided by the degree equals that of $y$ divided by $N[K:\mathbb Q]$, where the log measure of a number refers to its minimal polynomial. Thus the number of $A$-cosets from $R$ equals $`H_R/H_\gamma`$, where $`H_\gamma\ge h`$. Project the roots above $y$ to the coordinates outside $U$ and call the resulting set $`\Gamma_y`$. Summing over these representatives gives

~~~math
                     \sum_y|\Gamma_y|\le H_F/h=M.                     \tag{2}
~~~

Every factor in the group is a full substitution at every $q\in U$. Indeed it contains every $`q`$th-root rotation of each root above $y$, hence of every conjugate. Since the constant coefficient is nonzero, invariance of the root set under these rotations forces all exponents to be divisible by $q$.

## Directions and pairs of directions

For each projected set let $`a_q(y)`$ be the maximum size of a fiber on deleting the coordinate $q$, less one. Use zero on missing coordinates. Then

~~~math
                 \sum_q a_q(y)\le |\Gamma_y|-1 .                     \tag{3}
~~~

To see this, embed each coordinate alphabet as distinct standard basis vectors in a separate real vector space, and take the direct sum of the embeddings. Within a maximizing fiber, differences from a chosen point are linearly independent and supported in that coordinate alone. The spaces for different coordinates are independent, and all their vectors lie in the span of differences of the embedded set.

Write $`c_{qr}(y)`$ for the number of unordered pairs in $`\Gamma_y`$ differing in exactly the two coordinates $q,r$. These pairs are disjoint as lists of pairs for different choices of directions. Set $`a_q=\sum_y a_q(y)`$ and $`c_{qr}=\sum_y c_{qr}(y)`$. Their sum bounds follow from (2) and (3).

Roots in a common $`k`$th-power fiber have common $`N`$th power. By conjugation we may place them above the chosen representative $y$. Their labels agree outside $I$. If $I$ meets $U$, every factor in the group was deleted. Otherwise projection to $`\Gamma_y`$ preserves distinctness of the roots within this fiber. For $`I=\{q\}`$ this proves the first bound in (1). For $`I=\{q,r\}`$ choose one point of the fiber. At most $`a_q(y)`$ others differ only at $q$, at most $`a_r(y)`$ only at $r$, and at most $`c_{qr}(y)`$ at both. This proves (1).

Finally, when no factor is a full substitution on the list, all $U$ are empty. Within each $`\Gamma_y`$ mark enough coordinates to separate its points. Until they are separated, a new coordinate can be chosen to increase the number of classes distinguished by their marked coordinates. This takes at most $`|\Gamma_y|-1`$ choices. Discard the marked primes over all groups. The remaining product power is injective, since equality of these powers forces equality of $`N`$th powers and of all marked coordinates. The number discarded is at most $M$ by (2).

In particular, when every $q\in\mathcal Q$ exceeds $p$, the sum of $1/q$ is bounded and $`H_F/h=O(p)`$, we have

~~~math
        \sum_{q\in\mathcal Q}\frac{s(q)}q+
        \sum_{\substack{q,r\in\mathcal Q\\q\lt r}}\frac{s(q,r)}{qr}
                            =O(1) .                                  \tag{4}
~~~

This follows by applying the separate sum bounds in (1) to the terms with one and two exceptional coordinates.
