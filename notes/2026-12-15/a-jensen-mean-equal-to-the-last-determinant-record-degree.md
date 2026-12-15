# A Jensen mean equal to the last determinant record degree

At each even degree $d\ge8$ take the monic irreducible reciprocal noncyclotomic integer polynomials $P$ with coefficients of magnitude at most $2^{d+1}$ and no root-of-unity quotient between distinct roots. Let $\Delta_k(P)$ be the Gram determinant of the coefficient vectors of $P,XP,\ldots,X^{k-1}P$, and put $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$. Define $C_d$ as the largest $\lceil 1/(R(P)-1)\rceil$ on this finite list. Use zero for empty lists and at other degrees. These are exact finite calculations since $R(P)>1$. [Determinant bound and reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

Set $B_0=0$ and $B_d=\max(B_{d-1},C_d)$. Let $d_1<d_2<\cdots$ be **all** degrees with $B_d>B_{d-1}$, starting at the first such degree, and set $d_0=1$. Write $D$ for the last record degree, with $D=1$ for the empty list and $D=\infty$ for infinitely many records. Form the generating function

~~~math
      G(z)=\prod_{j\ge1}\left(1-\frac{d_j}{d_{j-1}}z^{d_j}\right).
~~~

Each Taylor coefficient through index $N$ requires only the degree lists through $N$. For $0<r<1$ its geometric mean on the circle satisfies the exact identity

~~~math
    J(r):=\exp\!\left(\frac1{2\pi}\int_0^{2\pi}
                        \ln|G(re^{it})|\,dt\right)
       =\prod_{j\ge1}\max\!\left(1,\frac{d_j}{d_{j-1}}r^{d_j}\right)
       \ \nearrow\ D\qquad(r\uparrow1).
~~~

**Proof.** The product converges on compact subsets of the open unit disk because $d_j/d_{j-1}\le d_j$ and $\sum_{d\ge1}d r^d<\infty$. For a fixed $r$, all sufficiently late factors have $(d_j/d_{j-1})r^{d_j}<1/2$. The logarithms of those factors admit a uniformly convergent sum on the closed disk of radius $r$. Its real part has circle mean zero by the mean value property and its value at the origin. For the remaining finite product Jensen's formula for a binomial gives the displayed factors, including when a zero lies on the circle. The logarithms on the right are nonnegative and increase with $r$. Monotone convergence now yields the product of the ratios $d_j/d_{j-1}$. The product through $j=s$ is exactly $d_s$. [Jensen's formula for polynomial Mahler measure](https://www.uni-goettingen.de/de/document/download/cc18a205a1480f601ca43586085ef080.pdf/Pengo-Goettingen2024.pdf#page=2)

A proved upper bound $L$ on $\liminf_i J(r_i)$ along any sequence $r_i\uparrow1$ would give the literal last-degree cutoff $\lfloor L\rfloor$, without a rate of convergence. Computing through that degree would give the uniform margin $1/\max(1,B_{\lfloor L\rfloor})$. At any single fixed radius the product for $J(r)$ already truncates once $d r^d\le1$ and $d\ge-1/\ln r$, since $d r^d$ then decreases. Those finite evaluations bound the limiting mean from below. An upper bound uniform along radii approaching one remains unproved for the full determinant list.
