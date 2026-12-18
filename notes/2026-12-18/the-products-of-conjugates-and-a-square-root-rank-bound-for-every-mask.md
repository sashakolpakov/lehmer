# The products of conjugates and a square root rank bound for every mask

Take a prime $p$, a multiplier $x\in\mathbb F_p^\times$ of order $r\ge n=\lceil\log_2 p\rceil$ and
$1\le j\le n$. Let $A$ be any integer matrix of size $h$ by $j$ with independent rows such that
~~~math
                   A(1,x,\ldots,x^{j-1})^{\mathsf T}=0\bmod p .
~~~
Then as $h\to\infty$, uniformly in all the data,
~~~math
       \boxed{\displaystyle
          \ln\det(AA^{\mathsf T})
                   \ge \left(\frac1{\sqrt2}-o(1)\right)\sqrt h\ln h.}    \tag{1}
~~~
Any columns can be unused. The same bound holds for ordinary equality at any nontorsion algebraic unit $x$, at arbitrary width $j$. In particular this strengthens both the unrestricted and first-minimum results in [the earlier power bounds](power-bounds-for-the-rank-at-the-first-change-of-slope.md). The [uniform gap question](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md#a-version-without-any-minimization) asks for a lower bound linear in $h$.

The key arithmetic fact is the following. For a nontorsion algebraic unit $\alpha$ with set of conjugates $\mathcal A$, let $d$ be the number of classes of $\mathcal A$ modulo roots of unity. Write $\mathfrak h$ for absolute logarithmic height and $H$ for log Mahler measure. There are absolute constants $c,C>0$ such that
~~~math
   S(\alpha)=\sum_{z\in\mathcal A\mathcal A}\mathfrak h(z)
       \ge c H(\alpha)\exp(c\sqrt{\ln d})
       \ge C\exp(C\sqrt{\ln d}).                                       \tag{2}
~~~
Here $\mathcal A\mathcal A$ is a set, with each distinct product counted once, including squares. Equivalently $S(\alpha)$ is the sum of the log Mahler measures of the distinct irreducible factors from these products, since each Galois orbit contributes one such log measure.

## Additive energy of a transitive integral orbit

Let $B$ be a set of $d$ nonzero vectors in a finite-rank free abelian group, permuted transitively by a finite group $G$ of linear automorphisms. Write
~~~math
          \mathcal E(B)=|\{(a,b,c,e)\in B^4:a+b=c+e\}|,
                \qquad K=d^3/\mathcal E(B)\ge1 .
~~~
Then
~~~math
                            \ln d\ll \ln^2(2K).                        \tag{3}
~~~
We include the dimension argument because the ambient rank may be arbitrarily large.

By [Reiher and Schoen, Theorem 1.2](https://arxiv.org/pdf/2308.10245#page=2) with $\varepsilon=1/4$, there is a subset $B_1$ of size at least $(3/4)d/\sqrt K$ with
$|B_1-B_1|\ll K^4|B_1|$. The difference and sum definitions of energy agree by rearranging the equality. It follows that $|B_1+B_1|\ll K^8|B_1|$. For completeness let $X\subseteq B_1$ be nonempty and minimize $D=|X-B_1|/|X|$. For every finite $C$,
~~~math
                       |X+C-B_1|\le D|X+C|.
~~~
Indeed insert the translates $X+c$ successively. If $X'+c$ is the part already covered, at most $|X-B_1|-|X'-B_1|\le D(|X|-|X'|)$ new points can be added after subtraction of $B_1$. Take $C=-B_1$ and note that $X-B_1-B_1$ contains a translate of $-B_1-B_1$.

Apply [Gowers, Green, Manners and Tao, Theorem 1.3](https://arxiv.org/pdf/2311.05762#page=2) after identifying the ambient group with an integer lattice. We obtain a subset of $B_1$ of size at least $d(2K)^{-O(1)}$ in an affine space of dimension $O(\ln(2K))$. Its rational linear span has dimension at most one more. Starting there, pass to a proper rational subspace whenever one contains at least half of the current points of $B$. After at most $O(\ln(2K))$ steps we have a linear subspace $W$ with
~~~math
          l=\dim W\ll\ln(2K),\qquad m=|W\cap B|\ge d(2K)^{-O(1)}
~~~
and every proper subspace contains fewer than $m/2$ points of $B\cap W$. In particular $l\ge1$.

Every translate $gW$ contains at least $(m/2)^l$ ordered independent $l$-tuples from $B$, by choosing one vector at a time outside the span so far. The lists of such tuples for distinct translates are disjoint, since each tuple determines its span. Hence the orbit of $W$ has size at most $(2d/m)^l$.

The stabilizer of $W$ acts on its full integer lattice through a finite subgroup of $\mathrm{GL}_l(\mathbb Z)$ of size at most $3^{l^2}$. Indeed reduction modulo three is injective on a finite subgroup. Otherwise the kernel contains a matrix of prime order $q$, say $I+3^a T$ with $a\ge1$ and some entry of $T$ prime to three. For $q\ne3$ its $q$-th power differs from $I$ modulo $3^{a+1}$, and for $q=3$ it differs modulo $3^{a+2}$ by the binomial expansion. The orbit of any member of $B\cap W$ under the whole group therefore has size at most $(2d/m)^l3^{l^2}$. By transitivity this bounds $d$, proving (3).

## Product heights

Let $B$ now be the classes of the conjugates of $\alpha$ in their multiplicative group modulo torsion, written additively. This finitely generated torsion-free group is free abelian. The Galois group of a splitting field acts transitively on $B$, whose members are nonzero. Every class has the same number $f$ of conjugates, so $\deg\alpha=fd$. Absolute logarithmic height is well defined on these classes, since roots of unity have modulus one at every place. For a unit it is the average of $\ln^+$ of the absolute values over the embeddings of a number field containing the unit. Thus height is subadditive under addition of classes and homogeneous under multiplication by positive integers. Every member of $B$ has height
~~~math
                           w=\frac{H(\alpha)}{fd}.
~~~
Also $\sum_{b\in B}b=0$, since the norm of $\alpha$ is a unit in $\mathbb Z$ and the group is torsion-free. For every $a\in B$,
~~~math
             \sum_{b\in B}\mathfrak h(a+b)\ge d w,\qquad
                            \mathfrak h(a+b)\le 2w .
~~~
Hence at least $d/3$ of these pairs have $\mathfrak h(a+b)\ge w/2$. If $P$ is the set of distinct sums at this height or higher, Cauchy–Schwarz gives
~~~math
                 |P|\ge\frac{(d^2/3)^2}{\mathcal E(B)}=\frac{dK}{9}.
~~~
Each such class supplies at least $f$ distinct products of conjugates, by fixing one representative of the first factor and varying the second. Consequently
~~~math
                 S(\alpha)\ge \frac{fw}{2}|P|\ge \frac{K H(\alpha)}{18}.
~~~
Equation (3) proves the first bound in (2).

For the second bound take the product of all $f$ conjugates in any one class. Its conjugate products are the corresponding products in every class, all distinct because their classes are $f b$ for $b\in B$. Thus this is a nontorsion algebraic unit of degree $d$. All members of any given class have the same modulus, so the product unit has log Mahler measure exactly $H(\alpha)$. By [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401) and bounded-degree finiteness,
~~~math
                         H(\alpha)\gg 1/\ln^3(2d).                     \tag{4}
~~~
For the bounded degrees one can restrict to measure at most two, when the elementary symmetric formulas bound the integer coefficients. Absorb the logarithmic loss by decreasing the exponential constant in (2). In particular if $H(\alpha)\le t$ and $t$ is sufficiently small,
~~~math
                       S(\alpha)\ge \exp(c_1 t^{-1/6})                 \tag{5}
~~~
for some absolute $c_1>0$.

## The diagonal of a tensor product

Let $M$ be an integer lattice of rank $h$ on a set $E$ of $m$ nonnegative exponent positions. Use covolume in the real span, with $\det 0=1$. Suppose that all rows of $M$ vanish at $\alpha$, so
~~~math
                \sum_{i\in E} a_i \alpha^i=0\qquad(a\in M).
~~~
Put $k=m-h$ and $t=(\ln\det M)/h$ for $h>0$. Then
~~~math
     \boxed{\displaystyle
             \left(m-\frac{k(k+1)}2\right) S(\alpha)\le 2kht.}           \tag{6}
~~~
In fact the left multiplier can be replaced by the dimension of the space of rational relations on $E$ which annihilate all the entrywise products of vectors in the rational orthogonal complement of $M$.

Let $N=\mathbb Z^E\cap M^\perp$. Then $N$ has rank $k$ and $\det N\le\det M$. Indeed the orthogonal projection of $\mathbb Z^E$ off the span of $M$ is a lattice dual to $N$, and by completing a basis of the saturation of $M$ its covolume is the reciprocal of that saturation's covolume. The tensor lattice $N\otimes N$ in $\mathbb Z^{E\times E}$ has rank $k^2$ and covolume $(\det N)^{2k}$ by the tensor product of its Gram matrices. Project onto the $m$ diagonal coordinates, obtaining an integer lattice $J$ of rank at most $k(k+1)/2$, since interchanging any two basis factors has the same image. Its determinant is at most $(\det N)^{2k}$. The kernel on the tensor lattice is integral and has determinant at least one. On the orthogonal quotient the projection contracts volume. Here the real kernel is spanned by its integer points because the map and the lattice are rational.

The lattice $L=\mathbb Z^E\cap J^\perp$ has rank $`m-\mathop{\mathrm{rank}}J`$ and $\det L\le\det J$ by the same duality. The complex span of $N$ contains $(z^i)_{i\in E}$ for every conjugate $z$ of $\alpha$, since $M$ is integral. Thus the complex span of $J$ contains $((zy)^i)_{i\in E}$ for all pairs of conjugates $z,y$. Every row of $L$, viewed as a polynomial with exponents in $E$, is divisible by the product of the distinct monic minimal polynomials of all these products. This common polynomial has log Mahler measure $S(\alpha)$.

An integer basis of $L$ can be put in echelon form by increasing highest exponent. Orthogonalizing in that order preserves both divisibility over the reals and the nonzero integer leading coefficient. Each orthogonalized polynomial has coefficient two-norm at least its Mahler measure by Parseval and Jensen. The latter is at least $\exp(S(\alpha))$ by multiplicativity, since the quotient has leading coefficient of magnitude at least one. Therefore
~~~math
               (m-\mathop{\mathrm{rank}}J) S(\alpha)
                      \le\ln\det L\le 2k\ln\det M .
~~~
This proves (6), including the asserted stronger version.

## Returning to arbitrary matrices

Start with the lattice of the rows of $A$ and pass to a nonzero sublattice $M$ of least slope $t=\ln\det M/h$, now writing $h$ for its rank. Such a minimum exists because squared covolumes are positive integers at each rank. Write $E$ for the positions used by $M$, $m=|E|$ and $k=m-h$. We only need to treat $t\to0$. By [the unit and position estimates (4)–(5)](power-bounds-for-the-rank-at-the-first-change-of-slope.md#the-unit-and-the-used-positions), there is a nontorsion algebraic unit $\alpha$ at which every row of $M$ vanishes and
~~~math
                   H(\alpha)\le t,\qquad
          k\ln\frac1{1-e^{-2t}}\le 2ht .                               \tag{7}
~~~
For the modular statement at arbitrary eligible orders, use [the projection and transfer argument following (2)](compressing-the-parameters-of-a-system-of-sparse-relations.md#a-determinant-bound-with-no-loss-in-the-number-of-sites) to obtain a unit at which the sublattice vanishes. This removes the totient restriction in the earlier argument. For the native statement one takes $\alpha=x$. The position bound uses that every sublattice of $M$ has slope at least $t$.

In particular, for any fixed $C_0$ and all sufficiently small $t$ with $h\le t^{-C_0}$ we have the exact bound
~~~math
                     m\le\frac{k(k+1)}2 .                              \tag{8}
~~~
Indeed $k\le h$ eventually by (7). The right side of (6) is polynomially bounded in $1/t$, whereas (5) grows faster than every such polynomial. This forces $`\mathop{\mathrm{rank}}J=m`$, since the difference is a nonnegative integer. Equivalently the products of pairs from the orthogonal complement span the entire space on the occupied positions.

As $h\to\infty$ we claim
~~~math
                 t\ge\left(\frac1{2\sqrt2}-o(1)\right)
                              \frac{\ln h}{\sqrt h}.                   \tag{9}
~~~
It is enough to consider $t\le(\ln h)/\sqrt h$. Then $h\le t^{-3}$ for large $h$ and (8) implies $k(k-1)\ge 2h$. Also
~~~math
         \ln\frac1{1-e^{-2t}}\ge\ln\frac1{2t}
               \ge\frac12\ln h-\ln\ln h-\ln 2.
~~~
Combining this with (7) gives (9).

Finally the original lattice has rank at least $h$ and slope at least $t$. The function $(\ln h)/\sqrt h$ decreases for $h>e^2$, so the bound passes to the original rank if the selected ranks tend to infinity. Bounded selected ranks give a positive lower bound on slope, since determinant one would force a coordinate vector by Cauchy–Binet. This covers every sequence by passage to subsequences. Twice the log covolume of the original lattice equals $\ln\det(AA^{\mathsf T})$, proving (1).
