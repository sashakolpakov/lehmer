# When the first pole changes in the degree limit

For a monic reciprocal polynomial $P$, let $\Delta_k(P)$ be the Gram determinant of the coefficient columns of $P,TP,\ldots,T^{k-1}P$, with $\Delta_0=1$. Write $R_k=\Delta_k/\Delta_{k-1}$ and $G_P(z)=\sum_{k\ge0}\Delta_kz^k$. For fixed squarefree $P$, this series is rational and its first positive pole is $1/M(P)^2$, where $M$ denotes Mahler measure. The following admissible example has a coefficientwise limit whose first pole is half the limiting first pole of the individual series. [Determinant identities and pole theorem](what-is-finite-in-the-determinant-gap.md#an-exact-generating-function-at-fixed-degree)

## An exact prefix through degree minus two

For every $d=2^m\ge8$, take

~~~math
P_d(T)=T^d-2T^{d-1}-2T+1.
~~~

The translate $P_d(T+1)$ is Eisenstein at two. Its reduction modulo two is $T^d$ and its constant term is $-2$. The reciprocal polynomial $P_d$ has one exterior root $\lambda_d\in(2,3)$. Indeed, on the unit circle $|T-2|=|1-2T|$, so for $0<c<1$ the polynomial $T^{d-1}(T-2)+c(1-2T)$ has exactly one exterior root by Rouché's theorem. Continuity gives at most one strictly exterior root at $c=1$. The signs at two and three give one. A root-of-unity quotient of distinct conjugates would, by conjugating its numerator to $\lambda_d$, produce another conjugate of the same exterior modulus. Thus these polynomials meet the irreducibility, coefficient, reciprocity and quotient requirements of the determinant test. Furthermore,

~~~math
0<\lambda_d-2=(2\lambda_d-1)/\lambda_d^{d-1}<5/2^{d-1}.
~~~

For $1\le k\le d-2$, the Gram matrix is tridiagonal with diagonal 10 and adjacent entries $-4$. Indeed, the two coefficient blocks occupy positions $`\{0,1\}`$ and $`\{d-1,d\}`$, so the first correlation between the blocks has lag $d-2$. The continuant satisfies $\Delta_k=10\Delta_{k-1}-16\Delta_{k-2}$ with $\Delta_0=1$ and $\Delta_1=10$. Consequently

~~~math
\Delta_k(P_d)=\frac{8^{k+1}-2^{k+1}}6,\qquad
G_{P_d}(z)\equiv\frac1{(1-8z)(1-2z)}\pmod{z^{d-1}}.
~~~

The coefficientwise limit has first pole $1/8$, whereas the first poles $1/\lambda_d^2$ converge to $1/4$. The same phenomenon appears in the ratios.

~~~math
\lim_{d\to\infty}R_{d-2}(P_d)=8,\qquad
\lim_{d\to\infty}R_{d^2}(P_d)
=\lim_{d\to\infty}\lim_{k\to\infty}R_k(P_d)=4 .
~~~

The square-index limit follows from the uniform same-polynomial estimate $0\le\tfrac12\log R_{d^2}-\log M(P_d)=O(\log d/d)$ for bounded measure. Thus increasing the shift index to the degree squared does recover the individual measure with a uniform error. A degree cutoff would additionally have to bound the measures of all future inputs. [Uniform error and degree quantifier](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

## Poles in the angular window of the square index

For any Salem polynomial of degree $d=2l\ge4$, let $\gamma_1=\lambda>1$ be its exterior root and choose one $\gamma_i$ from each remaining inverse pair. The circle of convergence of $G_P$ contains at least

~~~math
\left\lceil\frac{2^{l-1}}{\lceil 2\pi d^2\rceil}\right\rceil
~~~

distinct poles of argument at most $1/d^2$ in absolute value. There is always a second pole whose angular distance to the positive pole is at most $2\pi/2^{l-1}$. This makes even an inverse-square angular neighborhood contain exponentially many poles for large $d$.

For each choice of the exponents below, $1/\beta$ is a pole of the indicated exact order.

~~~math
\beta=\prod_{i=1}^{l}\gamma_i^{2e_i},\qquad
 e_i\in\{-1,0,1\},\qquad
 \mathop{\mathrm{ord}}_{1/\beta}(\text{pole of }G_P)
 = d-2\#\{i:e_i\ne0\}+1 .
~~~

Use the rectangular Schur formula $\Delta_k=s_{(k^d)}$ on two copies of each root of $P$. In its confluent alternant the two columns at each root $\alpha$ give value and derivative evaluations. The high rows have exponents $k+d,\ldots,k+2d-1$ and the low rows have exponents $0,\ldots,d-1$. The denominator is a fixed nonzero confluent Vandermonde. Expand the numerator by its high rows. Group its terms by the number $`n_\alpha\in\{0,1,2\}`$ of columns at each root assigned to these rows, with $\sum n_\alpha=d$. The contribution is $(\prod\alpha^{n_\alpha})^k$ times a polynomial in $k$ of degree exactly $`\#\{\alpha:n_\alpha=1\}`$. Indeed, when both columns at a root go to the high rows, subtracting $k/\alpha$ times the value column from the derivative removes its dependence on $k$ after factoring out the exponentials. For a single column the top power of $k$ requires assigning the derivative to the high rows at every such root. This unique allocation has nonzero leading coefficient, since the two remaining minors are confluent Vandermondes multiplied by nonzero root powers. [Schur identity and the doubled alphabet](what-is-finite-in-the-determinant-gap.md#an-exact-generating-function-at-fixed-degree) · [Alexandersson on the Toeplitz–Schur formula](https://arxiv.org/abs/1208.5607)

The chosen representatives are multiplicatively independent. In an integer relation, conjugate any chosen representative to $\lambda$. The images of the other representatives belong to unit-circle pairs. Taking moduli forces that exponent to vanish. Therefore a term has base $\beta$ exactly when the occupancies across inverse pair $i$ differ by $2e_i$. A nonzero difference forces $(2,0)$ or $(0,2)$. At every zero difference, $(1,1)$ uniquely maximizes the number of single columns. These choices together have $d$ high columns, and all other choices for the same base have lower degree in $k$. The leading coefficient survives, giving the stated pole order.

With $e_1=1$, all these poles have modulus $1/\lambda^2$. On the unit circle, the $2^{l-1}$ products $\prod_{i=2}^l\gamma_i^{2b_i}$ with $`b_i\in\{0,1\}`$ are distinct. Divide all points in the most populated of $\lceil2\pi d^2\rceil$ equal arcs by any one point in that arc. The resulting distinct quotients have arguments within $1/d^2$ of zero and exponents of the allowed form. Multiplying by $\lambda^2$ and inverting proves the count. The shortest circular gap between the original points is at most $2\pi/2^{l-1}$, proving the second assertion.

These pole locations quantify what a uniform one-pole contour would encounter. The exterior roots in the explicit family above all exceed two. Whether all admissible inputs admit a uniform positive determinant margin remains open.
