# One alphabet for all finite lists of simultaneous readings

## The cost of the union of the roots

Take a finite or countable family of monic integer polynomials $`P_i`$ with unit constant coefficient. For each nonempty finite index set $I$ put

~~~math
    L_I=\mathop{\mathrm{lcm}}_{i\in I}P_i,\qquad
    H_I=\ln M(L_I),\qquad
    H=\sup_I H_I .
~~~

Use monic least common multiples, so every root receives its largest multiplicity in the list. Here $M$ denotes Mahler measure. Write $`d_I^-`$ for the number of roots of $`L_I`$ strictly inside the unit disk with multiplicity. Prescribe any weights $`w_I>0`$ with $`\sum_I w_I\le1`$.

**Theorem.** If $H\lt\infty$, there is a single law on infinite digit sequences $u$ with digits in $`\{0,\ldots,K\}`$ and

~~~math
                        K+1\le401 e^H
~~~

such that at every $m\ge1$, every finite $I$ and every tuple $a$,

~~~math
   \boxed{\displaystyle
     \Pr\left(\left(\sum_{j\lt m} u_j T^j\bmod P_i\right)_{i\in I}=a\right)
        \le (32/w_I)^{d_I^-}\,e^{-m H_I}.}                             \tag{1}
~~~

For $H\le\tfrac12\ln(49/48)$ one can use ordinary bits. Conversely any fixed finite alphabet satisfying (1), even with an arbitrary finite prefactor depending on $I$, has cardinality at least $e^H$. Thus if $H=\infty$ no such alphabet exists. This obstruction concerns **all finite joint readings**. Counting on the individual marginals alone gives only the maximum of their separate lower bounds.

Indeed the lower bound on alphabet size follows by counting possible length $m$ words and letting $m$ tend to infinity at fixed $I$. Disjoint nontorsion root sets give $`H=\sum_i\ln M(P_i)`$. Repeated copies alone need not increase $H$.

A sharper support conclusion at every finite list is

~~~math
       \#\left\{\left(\sum_{j\lt m}u_j T^j\bmod P_i\right)_{i\in I}:
                              u\in\{0,\ldots,K\}^m\right\}\ge e^{mH_I}.
                                                                      \tag{2}
~~~

This uses the same $K$ and has no prefactor.

## Weighted steps of the rounding argument

Let $A$ be a real lower triangular matrix of order $N$ with diagonal one and squared norm at most $B^2=e^{2H}-1$ strictly below the diagonal in each column. We claim there is a list of positive integer weights $w$ with sum $K$ as above such that every $v\in[-K/32,K/32]^N$ can be rounded to $`s\in\{-K,-K+2,\ldots,K\}^N`$ with

~~~math
                       \|A^{-1}(s-v)\|_\infty\le50 .                 \tag{3}
~~~

For $B^2\le1/48$ use one weight one and the [binary matrix theorem (2)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem). Otherwise choose the least integer $r\ge0$ such that $200\cdot4^r\ge48B^2$. Use 200 copies of each weight $1,2,4,\ldots,2^r$, in this order. Their squared sum $S$ is at least $48B^2$. Also $K=200(2^{r+1}-1)$. If $r=0$ then $K=200$. If $r\ge1$ then $`2^r\lt 2\sqrt{48/200}\,B\lt B`$, so $K+1\le401e^H$ in either case.

Use [the single rounding step (3)–(5)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#one-rounding-step) with vector $`w e_i`$. We recall its rule. Given a symmetric open convex body $U$ admitting a positive matrix $P$ in the energy sense there, if $`w^2 e_i^{\mathsf T}P^{-1}e_i\le1/80`$, the step gives a symmetric open convex body $U'$ admitting $`P+(15/8)w^2 e_i e_i^{\mathsf T}`$ and satisfying

~~~math
          U'+[-w/32,w/32]e_i\subseteq (U+w e_i)\cup(U-w e_i).
~~~

Start with $A(-50,50)^N$ admitting $(15/8)400AA^{\mathsf T}$ as in [backward rounding](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#backward-rounding). Process coordinates $N,\ldots,1$, performing the full list of weights at each. At the start of coordinate $i$ the matrix is

~~~math
        P=\tfrac{15}8\left(400AA^{\mathsf T}
                              +S\sum_{j>i} e_je_j^{\mathsf T}\right).
~~~

The representation $`e_i=A e_i-\sum_{j>i}A_{ji} e_j`$ in the columns $`20A e_a,\sqrt S e_j`$ of the Gram factor gives

~~~math
      e_i^{\mathsf T}P^{-1}e_i\le
               \tfrac8{15}(1/400+B^2/S)\le1/80 .
~~~

This uses the minimum squared coefficient norm formula for a full row rank matrix. All unit steps are allowed since the inverse decreases in quadratic form order. Before any step of weight $w>1$ the matrix dominates $`(15/8)200(w/2)^2 e_i e_i^{\mathsf T}`$ from the preceding level. Conjugate by the inverse square root to get $`w^2 e_i^{\mathsf T}P^{-1}e_i\le 4\cdot8/(15\cdot200)\lt1/80`$ for the current matrix. Thus every step is allowed. Start at zero in the final symmetric body and use the inclusions in reverse order. The reserved intervals sum to $[-K/32,K/32]$ in each coordinate, and each rounded coordinate is an integer of the required parity. This proves (3).

## Simultaneous interpolation

For a finite set $I$ with $`d_I^->0`$ let $`D_I`$ be the real monic polynomial of the roots of $`L_I`$ inside the disk, with the same multiplicities. In $`\mathbb R[T]/D_I`$ let $`T_I`$ be multiplication by $T$, and $`b_I`$ the constant class one. This real operator has spectral radius below one, and $`|\det T_I|=e^{-H_I}`$ by the unit constant coefficient of $`L_I`$. Define

~~~math
     Z_I=\left\{\sum_{j\ge0}v_j T_I^j b_I: |v_j|\le1\right\}.
~~~

This is a compact convex set with interior since the first $`d_I^-`$ generators form a basis. Use zero-dimensional spaces and volume one if $`d_I^-=0`$.

Every sequence $`|v_j|\le K/32`$ admits one sequence $`s_j\in\{-K,-K+2,\ldots,K\}`$ with

~~~math
           \sum_{j\ge0}(s_j-v_j)T_I^j b_I=0
                      \qquad\text{for every finite } I.              \tag{4}
~~~

First fix one finite list $I$. In the [passage to an infinite expansion](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#from-a-finite-matrix-to-an-infinite-expansion) take the triangular convolution matrix with symbol

~~~math
             a(z)=\prod_{D_I(\lambda)=0}
                       \frac{1-z/\lambda}{1-\bar\lambda z}.
~~~

It has constant coefficient one, real coefficients and squared coefficient tail $`e^{2H_I}-1\le B^2`$ by Parseval. Equation (3) and compactness give $`s-v=a*u'`$ with $`\|u'\|_\infty\le50`$. The matrix series is absolutely convergent and $`a(T_I)=0`$, including repeated roots, so (4) holds for this list. For any finite collection of lists, use their union since the corresponding smaller quotients are images of this one. The closed conditions (4) on the compact sequence space therefore hold simultaneously.

For (2), the set of all infinite $s$ readings in this space contains $`(K/32)Z_I`$ by (4). It is compact, of positive finite volume, and is covered by translates of its image under $`T_I^m`$ indexed by the distinct sign prefixes. Counting volumes gives at least $`e^{mH_I}`$ such projected prefixes. The affine change $`u_j=(s_j+K)/2`$ preserves distinctness, and the projected prefixes are determined by the integral remainder tuple by division by $`L_I`$. This proves (2).

## One law at every prefix

Draw independent $`X_I`$ uniform in $`Z_I`$. Choose a measurable lift $v^I$ of each point to $[-1,1]^{\mathbb N}$ and use (4) at $`v=(K/32)\sum_I w_I v^I`$. For the lifts one can bisect the first coordinates successively, refining the first $l$ at stage $l$, and choose the first closed subbox having the given point in its compact image. The nested boxes determine a single lift and each finite choice is measurable. The same construction on digit cylinders chooses $s$ in (4), since the relation between $v$ and feasible $s$ is closed in a compact product. Output $u=(s+K)/2$.

Condition on every $`X_J`$ except $`X_I`$. The infinite $s$ reading at $I$ is then uniform on a translate of $`(K w_I/32)Z_I`$. Prescribing the prefix tuple in (1) fixes the corresponding $s$ prefix reading, so confines the full value to a translate of $`KT_I^m Z_I`$. The ratio of the volumes bounds the conditional probability by $`(32/w_I)^{d_I^-}e^{-mH_I}`$. Averaging proves (1).
