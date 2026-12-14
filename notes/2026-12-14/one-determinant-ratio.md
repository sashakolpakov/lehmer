# A uniform gap between two consecutive Toeplitz determinants

**Theorem to prove.** There are constants $\epsilon>0$ and $d_0$ such that the following holds for every even integer $d\ge d_0$.

Let $P(T)=\sum_{j=0}^d c_j T^j$ be irreducible over $\mathbb Q$, with integer coefficients satisfying

```math
 c_0=c_d=1,\qquad c_j=c_{d-j},\qquad |c_j|\le 2^{d+1}.
```

Assume that for any two distinct complex roots $\alpha,\beta$ of $P$, the quotient $\alpha/\beta$ is not a root of unity. This is a finite condition. For each integer $2\le q\le2d^4$, form the polynomial whose roots are the $`q`$th powers of the roots of $P$, with multiplicities. Each of these polynomials must be squarefree.

Extend the coefficient sequence by zero outside $0,\ldots,d$. For $k\ge1$ let

```math
 A_k=\left(\sum_{t\in\mathbb Z}c_t c_{t+i-j}\right)_{0\le i,j\lt k},
 \qquad \Delta_k=\det A_k .
```

The required inequality is

```math
                    \Delta_{d^2}\ \ge\ (1+\epsilon)\,\Delta_{d^2-1}.
```

Both determinants are positive integers. The same $\epsilon$ must work at every sufficiently large degree. Each polynomial is tested at just the index $k=d^2$.

**Scope of finiteness.** For a prescribed degree cutoff the coefficient lists, admissibility tests and determinant comparisons are finite. The degree in the theorem is unbounded. A separate uniform estimate or a proved stopping rule is needed to deduce the theorem from finite computations. [Quantifier check and an exact generating function](what-is-finite-in-the-determinant-gap.md)

Equivalently, put the coefficients of $P,TP,\ldots,T^{d^2-1}P$ in columns, padding with zeros to length $d^2+d$. The required ratio is the squared Euclidean distance of the last column from the real span of its predecessors.
