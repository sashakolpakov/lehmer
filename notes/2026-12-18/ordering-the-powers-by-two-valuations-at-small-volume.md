# Ordering the powers by two valuations at small volume

Take a finite nonempty set of integer positions $I$. Let $z$ be a nontorsion algebraic unit, or take $z$ modulo a prime $p$ of order at least $n=\lceil\log_2p\rceil$ and $I\subseteq[0,n)$. Write
~~~math
        g(I)=\max\left(1,\max_{s\ne0}|I\cap(I+s)|\right).
~~~
These are ordinary integer differences of the positions. Consider any integer matrix $A$ of row rank $h$ having $h$ rows, with
~~~math
                          A(z^i)_{i\in I}=0 .
~~~

**Theorem.** For $g=g(I)$, uniformly as $h\to\infty$,
~~~math
       \boxed{\displaystyle
            \ln\det(AA^{\mathsf T})
                  \ge(1/3-o(1))(h^2/g)^{1/3}\ln(hg) .}                \tag{1}
~~~
In particular this has order $h^{2/3}\ln h$ on any Sidon set of positions. It improves the [unrestricted square root bound](the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md) by a power of $h$ whenever $g\le h^{1/2-\delta}$ for fixed $\delta>0$. The theorem applies to individual lattices without a minimum-slope hypothesis. For [lattices attaining the minimum slope on a whole interval](a-cubic-rank-bound-from-propagating-intersections.md), the exponent $2/3$ is available without the loss in $g$.

**Binary consequence.** Let $N=|I|$, and let $Y$ be the sum of the powers $z^i$ with independent fair binary coefficients. For large $N$,
~~~math
      \ln|\mathop{\mathrm{supp}}Y|\ \ge\ -\ln\max_y\Pr(Y=y)
                  \ \gg\ (N^2/g)^{1/3}\ln(Ng) .                       \tag{2}
~~~

The proof uses a restriction on the position set for **every subset** of the active coordinates of a lattice of small volume. It concerns a rational subspace and all its images under coordinate projections. Two sets of integer valuations describe the occupied positions as distinct differences. This also restricts which bases of the subspace can occur in the given order.

## A linear system with a variable diagonal

Let $E$ be a set of $m$ distinct integer exponents and let $M$ be an integer lattice supported there. Suppose its rows annihilate $(\alpha^i)_{i\in E}$ at a nontorsion algebraic unit $\alpha$. Let $W\subseteq\mathbb Q^E$ be the orthogonal complement of the lattice and put $D=(\det M)^2$, with determinant denoting covolume. Write $\mathcal C$ for the set of conjugates of $\alpha$. Let
~~~math
               S=\sum_{u\in\mathcal C/\mathcal C}\mathfrak h(u)
~~~
where the sum runs over the distinct quotients of two conjugates and $\mathfrak h$ denotes absolute logarithmic height.

Suppose
~~~math
                              S>m\ln(mD).                               \tag{3}
~~~
Then, for an indeterminate $T$, there are full-support vectors $f,g$ in the scalar extension $W_{\mathbb Q(T)}$ with
~~~math
                           f_i(T)=T^i g_i(T) \quad(i\in E).            \tag{4}
~~~

Indeed let $Q$ be orthogonal projection onto the span of $M$. The matrix $D Q$ is integral with entries of magnitude at most $D$. To see this write $Q=B^{\mathsf T}(BB^{\mathsf T})^{-1}B$ for a row basis $B$ of $M$, with $Q=0$ for $M=0$. Consider the stack
~~~math
                   C(T)=\begin{pmatrix}
                           D Q
                           \\ D Q\,\mathop{\mathrm{diag}}(T^i)_{i\in E}
                         \end{pmatrix}.
~~~
Its minors are integral Laurent polynomials of coefficient one-norm at most $m!D^m$. Take a nonzero minor of the maximum size over $\mathbb Q(T)$, allowing the empty minor. It cannot vanish at every $u\in\mathcal C/\mathcal C$. Otherwise it would contain a copy of the minimal polynomial of every distinct Galois orbit of quotients, up to multiplying by a monomial. Those factors have combined log Mahler measure $S$. This exceeds the logarithm of the coefficient one-norm by (3), contradicting Jensen's inequality.

Choose a quotient $u=a/b$ where this minor stays nonzero. The rank is unchanged at $u$ and the kernel there contains the full-support vector $(b^i)_{i\in E}$ since both $(a^i)$ and $(b^i)$ belong to the complex extension of $W$. If any coordinate were identically zero on the generic kernel, its coordinate row would belong to the rational function row span. All enlarged minors witnessing a rank increase after adjoining this row would then vanish identically, and the same coordinate would be zero on the kernel at $u$. Thus the generic kernel lies in no coordinate hyperplane. Since the base field is infinite, it contains a single vector $g$ with every entry nonzero, giving (4).

## Consequences on every subset

For $J\subseteq E$ let $W_J$ be the image of $W$ on $J$ and $k_J=\dim W_J$. Put
~~~math
              a_i=\mathop{\mathrm{ord}}_{0}f_i,\qquad
              b_i=\mathop{\mathrm{ord}}_{0}g_i .
~~~
These integers are the zero orders at $T=0$, with a negative sign for poles. By (4),
~~~math
             i=a_i-b_i,\qquad
             |\{a_i:i\in J\}|\le k_J,\qquad
             |\{b_i:i\in J\}|\le k_J .                                \tag{5}
~~~
Indeed, expanding the restricted vector in a rational basis of $W_J$ puts its coordinate functions in a rational vector space of dimension at most $k_J$. Nonzero functions with distinct orders at zero are rationally independent. The two orderings in (5) work simultaneously for all subsets.

There is also a restriction on the earliest basis in each $J\ne\varnothing$. Take the lexicographically first set $B\subseteq J$ of $k_J$ coordinates on which projection is an isomorphism on $W_J$. Then **some nonzero vector in $W_J$ is supported inside $B$**. Indeed for $i\in J\setminus B$ the $`i`$th coordinate is a rational linear combination of the coordinates of $B$ strictly preceding $i$, by greedy selection in exponent order. Thus
~~~math
                      f_i=\sum_{b\in B,\ b\lt i} c_{i,b} T^{i-b} f_b
~~~
with rational $c_{i,b}$. Dividing the restricted vector $f$ by the lowest power occurring among the $f_b$, then setting $T=0$, gives the claimed vector. The reverse ordering works as well by using $T^{-1}$. In particular there cannot be two coordinate bases separated by a cut of $J$, since a basis lying entirely before that cut would force the greedy basis to lie there too, leaving a second basis on which the vector vanishes.

To count the differences, let $r=|J|>0$ and $k=k_J$. Form the bipartite graph with edges $(a_i,b_i)$ for $i\in J$. These edges are distinct by (5). Each pair $a\ne a'$ on the left has at most $g(J)$ common neighbors, since each such neighbor $b$ gives one representation of $a-a'$ by $(a-b)-(a'-b)$ on $J$. Counting ordered paths through the right vertices and using Cauchy–Schwarz gives
~~~math
              r^2/k-r\le\sum_b\deg(b)(\deg(b)-1)\le g(J) k(k-1).
                                                                         \tag{6}
~~~
This is a hereditary rank constraint. Even when $g(E)$ is large, any subset of small difference multiplicity must respect (6) in its own rank.

There is a sharper version of (6) when only a few differences are very frequent. List the nonzero difference multiplicities of $J$ in decreasing order as $m_1,m_2,\ldots$, padding by zeros. Then $r^2/k-r\le\sum_{l=1}^{k(k-1)}m_l$. Indeed each ordered path through a right vertex gives a distinct ordered pair of edge labels, since labels identify edges. Its difference is the difference of two left vertices, so all paths together use at most $k(k-1)$ distinct differences.

## Applying the constraint to a low-volume lattice

Pass from the row lattice of $A$ to a nonzero sublattice $M$ minimizing the slope
~~~math
                        t=(\ln\det M)/b,\qquad b=\mathop{\mathrm{rank}}M.
~~~
The choice is possible by integrality of squared covolumes and bounded rank. Denote the active positions of $M$ by $E$, with $m=|E|$ and $k=m-b$. We may take $t$ arbitrarily small. Otherwise (1) follows immediately since $\ln(hg)/(hg)^{1/3}=o(1)$. Covolume one would force a coordinate vector in $M$ by Cauchy–Binet and Cramer's rule, so $b$ must grow when $t\to0$.

By the [transfer and position estimate (7)](the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md) there is a nontorsion unit $\alpha$ at which $M$ consists of relations, and
~~~math
              H(\alpha)=\ln M(\alpha)\le t,\qquad
                    k\ln\frac1{1-e^{-2t}}\le2bt .                    \tag{7}
~~~
In the native case simply take $\alpha=z$. The second inequality follows by deleting each active coordinate in turn from the original lattice. The orthogonal quotient for that deletion has length at most $e^t$ by minimality. Thus every active coordinate has squared distance to the row span at most $1-e^{-2t}$. Project $k$ independent complementary coordinates and multiply their volume by $\det M$ to get a nonzero integral determinant, yielding (7).

For the nontrivial range assume $t\le(\ln b)/b^{1/3}$. In fact, when $t$ is larger, the lower bound on $t$ in (8) below holds since $g\ge1$ and $\ln v/v^{1/3}$ decreases for large $v$. By (7) we have $m=(1+o(1))b$ and $\ln D=2bt$. For small $t$, [Smyth's theorem as recalled by Voutier](https://arxiv.org/pdf/1211.3110#page=2) gives $\mathcal C^{-1}=\mathcal C$, so $\mathcal C/\mathcal C=\mathcal C\mathcal C$. By the [height sum (5)](the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md#product-heights), $S\ge\exp(c t^{-1/6})$ with absolute $c>0$. This dominates $m\ln(mD)$ for large $b$ and proves (3).

Apply (6) to $J=E$ and use $g(E)\le g$. Since $k=o(m)$, we have $k\ge(1-o(1))(b^2/g)^{1/3}$. Then (7) implies
~~~math
                  t\ge (1/6-o(1))\frac{\ln(bg)}{(bg)^{1/3}} .         \tag{8}
~~~
Indeed if $t\ge\ln(bg)/(bg)^{1/3}$ this is automatic. Otherwise the logarithm in (7) is at least $\ln(1/(2t))\ge(\ln(bg))/3-\ln(2\ln(bg))$. Since the original slope is at least $t$ and $\ln v/v^{1/3}$ decreases eventually, (8) proves (1), recalling that the logarithm of the Gram determinant is twice the log covolume.

Finally for $u=\ln\sqrt2$ minimize
~~~math
                     (N-h(A))u+\ln\det A
~~~
over relation lattices on $I$, including zero, with determinant meaning covolume. At rank below $N/2$ the first term alone gives a linear bound. At rank at least $N/2$ use (1) on a lattice basis. By the [comparison for arbitrary abelian groups (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), the negative log largest atom is at least $1/48$ of the minimum. This proves (2).

The valuation argument forces a small-volume mask to occupy a graph with many common neighbors. For intervals, where a single difference may occur at nearly every position, the argument still permits sublinear growth of the log determinant.
