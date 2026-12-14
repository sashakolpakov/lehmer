# Finite tree obstructions for a Salem trace of bounded spectral rank

Write $\lambda_1(T)\ge\lambda_2(T)\ge\cdots$ for the adjacency eigenvalues of a finite tree, counted with multiplicity. For each fixed $k\ge1$ there exists $h_k>0$ such that every tree with $\lambda_k(T)>2$ satisfies

```math
                           \lambda_k(T)>2\cosh h_k.                    \tag{1}
```

There is also an absolute counting bound. If $r$ eigenvalues of $T$ exceed two, at least $\lceil r/2\rceil$ are at least $\mu_L=2.0065936\ldots$, the spectral radius of the ten-vertex tree $E_{10}$ with arms of lengths $1,2,6$. These results apply to every tree realizing a given Salem square-root trace.

## A uniform estimate for every subdivision of one tree

Fix a tree $F$ with $\delta_F=\lambda_k(F)-2>0$ and maximum degree $\Delta_F$. Subdivide each edge into a path of an arbitrary positive length $L$, allowing a different $L$ on every edge. Let $A$ be the adjacency matrix of the resulting tree. At $t=2\cosh h>2$ eliminate all the new interior vertices from $tI-A$. The blocks on those vertices are positive definite since every finite path has spectral radius less than two. Their Schur complement $S(t)$ on the original vertices has the same number of negative eigenvalues as $tI-A$.

For a path of length $L$ the contribution at its two endpoints has diagonal $-a$ and off-diagonal $-b$, where

```math
                a=\frac{\sinh((L-1)h)}{\sinh(Lh)},\qquad
                b=\frac{\sinh h}{\sinh(Lh)} .
```

Indeed the solution to the eliminated equations $t x_j=x_{j-1}+x_{j+1}$ with endpoints $u,v$ is $x_j=(u\sinh((L-j)h)+v\sinh(jh))/\sinh(Lh)$. The direct edge has $a=0,b=1$. The largest eigenvalue of the difference from that direct-edge contribution is $1-a-b$. Since

```math
     a+b=\frac{\cosh((L-2)h/2)}{\cosh(Lh/2)}\ge e^{-h},
```

summing the edge inequalities gives the following bound in the order of symmetric quadratic forms. Write $D_F$ for the degree matrix.

```math
 S(t)\preceq 2I-A_F+(t-2)I+(1-e^{-h})D_F .
```

Choose $h(F)=\min(1,\delta_F/(2(\Delta_F+2)))$. For $0<h\le1$, one has $2\cosh h-2\le2h$ and $1-e^{-h}\le h$. At $h=h(F)$ the last two terms together are at most $(\delta_F/2)I$. The span of the top $k$ eigenvectors of $A_F$ is therefore negative definite for $S(t)$. Every subdivision of $F$ has at least $k$ eigenvalues strictly greater than $2\cosh h(F)$.

By Kruskal's theorem the finite trees are well-quasi-ordered under containment of a subdivision as a subtree. Accordingly the family with $\lambda_k>2$ has finitely many minimal members up to isomorphism, and every member contains a subdivision of at least one of them. The family is nonempty, for one can join $k$ disjoint copies of a five-leaf star by paths leaving the copies pairwise nonadjacent. A subtree of a tree is induced, so interlacing transfers the subdivision estimate to the containing tree. Taking $h_k$ to be the minimum of $h(F)$ over these finitely many members proves (1). This proof gives a formula for the gap once the cores are supplied. [Kruskal's tree theorem](https://doi.org/10.1090/S0002-9947-1960-0111704-1) · [Topological-minor formulation, Diestel, Theorem 12.2.1](https://www.math.uni-hamburg.de/home/diestel/books/graph.theory/preview/Ch12.pdf#page=3)

## How many eigenvalues reach the absolute threshold

Let $\mathcal S$ be the family of connected subtrees of $T$ with spectral radius greater than two. Its maximum number of pairwise vertex-disjoint members equals the minimum size of a vertex set meeting them all. To see this, root $T$ and take a remaining member whose vertex nearest the root has greatest possible depth. Any remaining member intersecting the chosen one contains this nearest vertex, since the two nearest vertices are both ancestors of an intersection point. Choose that vertex for the transversal, remove all intersecting members and repeat. This constructs a packing and a transversal of the same size. [Subtree packing and transversal equality](https://sites.math.washington.edu/~thomas/teaching/m514_web/SchrijverWBookmarks.pdf#page=130)

Deleting a minimum transversal leaves only components with spectral radius at most two. By interlacing its size is at least $r$. Take $r$ disjoint members of $\mathcal S$ and join two of them in an auxiliary graph if an edge of $T$ runs between them. This graph is a forest, as one sees by contracting the selected subtrees and deleting the other vertices. Its larger color class has at least $\lceil r/2\rceil$ members with no edges between them. Each has spectral radius at least $\mu_L$ by the sharp spectral-radius bound for bipartite graphs. Their induced disjoint union and interlacing prove the counting assertion. [Leininger, Theorem 4.4, reporting the classification of Cvetković, Doob, Gutman, Brouwer and Neumaier](https://msp.org/gt/2004/8-3/gt-v8-n3-p10-s.pdf#page=18)

## Salem square-root traces and distinct binary sums

For a Salem number $\tau$, put $x=\sqrt\tau+1/\sqrt\tau$. This is a totally real algebraic integer. Every conjugate of $\sqrt\tau$ is either real above the real reciprocal pair or has modulus one, and $\sqrt\tau$ is a unit. Salez's theorem therefore supplies a finite tree with adjacency eigenvalue $x$. Define its position in a particular realizing tree to be $`1+\#\{i:\lambda_i(T)>x\}`$, counting multiplicity. [Salez, *Every totally real algebraic integer is a tree eigenvalue*](https://arxiv.org/abs/1302.4423)

If some realizing tree puts $x$ among its first $K$ eigenvalues, set $h_{\min}=\min_{1\le j\le K}h_j$. Formula (1) gives $\ln\tau>2h_{\min}$ since $x=2\cosh((\ln\tau)/2)$. Thus $b=\lceil(\ln2)/(2h_{\min})\rceil$ suffices for every such $\tau$. At each width $a\ge1$, the powers at positions $0,b,2b,\ldots<a$ have distinct binary sums because their ratio is at least two. The leading power of a signed difference exceeds the sum of all smaller powers. This retains $\lceil a/b\rceil$ positions and transfers to a prime input whenever its signed equalities on that prefix coincide with the marked Salem equalities. [Transfer of the signed partition](../2026-12-13/decoding-a-binary-power-cube-from-its-real-relation-space.md)

Conversely, along any hypothetical sequence $\tau\to1$, the least position of $x$ among all realizing trees tends to infinity. The counting result forces a diverging number of eigenvalues at least $\mu_L$ in every such realization. This also measures the contribution outside the marked factor. For $N=|V(T)|$, bipartite symmetry defines a monic integer polynomial $R_T$ by

```math
               R_T(z^2)=z^N\det((z+z^{-1})I-A_T).
```

Each pair of adjacency eigenvalues $\pm2\cosh u$, $u>0$, contributes $e^{2u}$ to the Mahler measure of the right side, and every eigenvalue in $[-2,2]$ contributes one. Substitution $z\mapsto z^2$ preserves Mahler measure. Put $`\tau_L=\exp(2\mathop{\mathrm{arcosh}}(\mu_L/2))=1.1762808\ldots`$. The minimal polynomial $P_\tau$ divides $R_T$ and has measure $\tau$, so

```math
                   M(R_T/P_\tau)\ \ge
                      \frac{\tau_L^{\lceil r/2\rceil}}{\tau}.         \tag{2}
```

The missing uniform assertion is that every Salem square-root trace has a realization of bounded position, or another argument controlling the marked factor when that position grows. Existence of a tree realization alone gives no such bound.
