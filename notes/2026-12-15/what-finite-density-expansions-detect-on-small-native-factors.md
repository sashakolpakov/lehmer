# What finite density expansions detect on small algebraic factors

Fix $r\ge2$. At a nontorsion algebraic unit $\alpha$, let $\rho_\alpha(t)$ be the limiting number of occupied sites per original position that can be covered by $r$ disjoint equal-size, equal-sum parts on a random density-$`t`$ mask of powers. The limit is the same when the size constraint is removed. For every $q$ the expansion at zero through order $q$ can be computed by finite enumeration at that particular unit. [Definition, equality of the limits and the finite expansion](when-random-masks-retain-a-common-algebraic-factor.md)

**Each fixed expansion coefficient is an integer in a finite set independent of the unit and its degree.** There is nonetheless a precise obstruction to a degree cutoff from these coefficients. If nontorsion units have logarithmic Mahler measures arbitrarily close to zero, then there are units $\alpha_n$ for which

~~~math
    [t^j]\rho_{\alpha_n}(t)=0\quad(0\le j\le n),\qquad
    \sup_{0\lt t<1}|\rho_{\alpha_n}(t)-t|\longrightarrow0.                 \tag{1}
~~~

Here $[t^j]$ denotes the coefficient of the asymptotic expansion at zero; its definition needs no convergence of the full series. In the other direction, if the measures have a uniform positive logarithmic gap, then $\sup_\alpha\rho_\alpha(t)=O_r(t^2)$ as $t\downarrow0$.

## The integer counted on a bounded number of sites

Let $A(S)$ be the maximum covered size on a finite set $S$ of exponents using equal-sum parts without restricting their sizes. Translation of all exponents preserves $A$. For $q\ge1$ define $A^{(q)}(S)$ by allowing disjoint unions of such colorings, each individually covering at most $q$ sites. Thus $A^{(q)}(S)=A(S)$ whenever $|S|\le q$.

Form a graph on the integer exponents. Connect every pair occurring together in a signed zero sum of length at most $q$ having no vanishing proper nonempty subsum with the given signs. Its maximum degree is bounded by a constant $D_q$ independent of $\alpha$. In fact, after fixing one term at a specified exponent and dividing by it, the other terms solve a nondegenerate unit equation in at most $q-1$ variables in the group generated coordinatewise by $\alpha$. The rank is at most $q-1$. The uniform bound for unit equations permits only boundedly many solutions and sign choices, and each power determines its exponent. We may take $D_q\ge1$. [Uniform fixed-site bound](../../research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md) · [Amoroso and Viada, Theorem 6.2](https://doi.org/10.1215/00127094-2009-056)

The function $A^{(q)}(S)$ is additive across connected components of the graph induced on $S$. Indeed in any coloring using at most $q$ sites, subtract the last part from each of the first $r-1$. Partition each resulting signed zero sum into minimal vanishing subsums. Each subsum lies inside one component. All $r$ sums therefore still agree when restricted to any one component, and conversely colorings on the components can be joined. This proof uses the freedom to vary the local part sizes.

Set

~~~math
      w_q(S)=\sum_{U\subseteq S}(-1)^{|S|-|U|} A^{(q)}(U).
~~~

If $S$ is disconnected this integer vanishes, by the additivity just proved and cancellation over the other component. On $j\ge1$ sites, $|w_q(S)|\le j2^j$. There are at most $D_q^{2j-2}$ connected $j$-sets containing the exponent zero, by traversing a spanning tree in $2j-2$ steps. These bounds apply to all translates in the infinite graph.

For a Bernoulli mask on $[0,m)$, Boolean Möbius inversion expresses $\mathbb E_t A^{(q)}$ as $\sum_{S\subseteq[0,m)} w_q(S)t^{|S|}$. Each translation class normalized by $\min S=0$ occurs $(m-\max S)_+$ times. Divide by $m$ and let $m$ increase. The coefficient of degree $j$ converges to

~~~math
       c_{j,q}(\alpha)=\sum_{|S|=j,\ \min S=0} w_q(S),
       \qquad |c_{j,q}(\alpha)|\le j2^j D_q^{2j-2}.                       \tag{2}
~~~

Only finitely many summands are nonzero. The same bound before passing to the limit gives uniform absolute convergence for $|t|<1/(2D_q^2)$. Thus the limiting coverage using finite pieces of size at most $q$ has an ordinary analytic generating function on this degree-independent disk.

For each fixed $\alpha$ this finite-piece limit agrees with $\rho_\alpha(t)$ through order $q$. To see this, use the adaptive empty gaps in the companion proof. At every such gap each native equality splits, and restricting the size of individual pieces preserves that splitting. Both coverage rates consequently have the same renewal denominator. On stopped words of length at most the truncation $L$ used for a degree-$`q`$ expansion, the two maxima can differ only if at least $q+1$ sites are occupied, which has probability $O_L(t^{q+1})$. The discarded longer words already have expected size $O_{\alpha,L}(t^{q+1})$. Therefore (2) with $q=j$ gives the actual coefficient $[t^j]\rho_\alpha(t)$ and proves the asserted finiteness of its possibilities. [Adaptive gaps and finite truncation](when-random-masks-retain-a-common-algebraic-factor.md#a-computable-renewal-bound-allowing-conjugates-on-the-unit-circle)

For example, at the real root $\beta>1$ of $X^3-X-1$ and $r=3$, the exact leading term is $5t^5$. A positive common sum requires three nonempty parts. With at most five occupied sites, two singleton parts cannot occur, so the only possible size pattern is $1,2,2$. A two-site representation of $\beta^i$ corresponds to $\beta^{-a}+\beta^{-b}=1$ with $1\le a<b$. Since $\beta^3>2$, we must have $a\le2$. For each $a$ the second exponent is unique. The two solutions are $(1,5)$ and $(2,3)$, by $\beta^5=\beta^4+1$ and $\beta^3=\beta+1$. Their sites are disjoint. Thus exactly one normalized five-site support works, it has weight five in (2), and all lower weights vanish.

## Two possible behaviors at density zero

Write $H(\alpha)=\log M(\alpha)$. The deterministic omission inequality at a fixed unit gives, for every $0<t<1$,

~~~math
       0\le t-\rho_\alpha(t)\le\frac{r-1}{\log(r/(r-1))}\,H(\alpha).
~~~

For any $n$ the fixed-power relation-removal theorem takes a unit of log measure $H$ to one of log measure $K(n)H$ with no nonzero signed relation on at most $n$ distinct powers. The integer $K(n)$ works for every starting unit. Under the small-measure hypothesis choose $H<1/(nK(n))$. At the resulting $\alpha_n$, even an unequal-size nonempty coloring on at most $n$ occupied sites would imply a forbidden signed relation by subtracting two parts, so all $A(S)$ vanish there. Formula (2) gives (1). [Omission inequality](when-random-masks-retain-a-common-algebraic-factor.md#what-finite-quotients-and-small-measures-can-force) · [Fixed-power relation removal](../2026-12-11/one-fixed-power-removes-every-bounded-arity-test-on-a-small-measure-line.md)

If $H$ is bounded below, there is a degree-independent $c>0$ such that the dissociated rank $b_m$ of the first $m$ powers satisfies $b_m\ge cm$ for each nontorsion unit. On a uniform $N=\lfloor tm\rfloor$ mask the weighted-relation bound then confines every relation with coefficients in $`W=\{1,-1,-2\}`$ to fewer than $s$ sites with probability at least $`1-4\,2^{-s/2}`$, for $s\ge36\mathrm e^3N^2/(cm)$. Its proof over prime fields works on the character torus of the native lattice because multiplication by each nonzero integer in $W$ preserves Haar measure there. The sign-pair and sign-triple construction makes the complete support of any equal-sum coloring a $W$-relation. Letting $m$ tend to infinity gives $\rho_\alpha(t)\le36\mathrm e^3 t^2/c$ uniformly in the unit. [Uniform native rank estimate](../../research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md) · [Weighted-relation tail](near-complete-equal-partitions-of-sampled-power-positions.md#a-random-mask-and-all-its-weighted-relations)

Consequently any proof that $\sup_\alpha\rho_\alpha(t)<t$ at one positive density suffices for a gap. The finite-degree expansions determine every individual coefficient, while (1) locates the additional estimate required to exchange the limit across units with expansion at density zero.
