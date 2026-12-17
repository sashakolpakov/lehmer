# Approximating the raw score series by holomorphic modular forms

Let $`G_m`$ be the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units. Here $`P^{[m]}`$ raises each root to its $`m`$th power with multiplicity, and the norm sums the absolute coefficients. Let $`T_m`$ be the same score for the degree-ten Lehmer polynomial alone. Write $`h=\inf_P\log M(P)`$ and $`h_0=\log M(P_0)`$. A first drop means that some unit has measure strictly below $`M(P_0)`$.

**Theorem.** For each sufficiently large integer $`X`$ there is a holomorphic weight-two modular form $`F_X`$ with nonnegative rational coefficients, zero constant term, and

~~~math
 [q^n]F_X=G_n\quad(1\le n\le X),\qquad
 0\le[q^n]F_X\le G_n\quad(n\ge1).
~~~

One may take the group $`\Gamma_1(N^2)`$ with $`N=O(X(\log X/\log\log X)^3)`$. Only the first $`X`$ input scores enter the form. On each closed disk of radius $`0<\rho<e^{-h}`$, its approximation to the raw series $`S(q)=\sum_{n\ge1}G_nq^n`$ satisfies

~~~math
 \lim_{X\to\infty}\left(\sup_{|q|\le\rho}|S(q)-F_X(q)|\right)^{1/X}
       =\rho e^h .
~~~

This rate is for the explicit forms below. The construction works whether or not a smaller unit exists. A separate comparison on the square torus distinguishes the outcomes using positive algebraic numbers.

## Selecting a coefficient by two congruences

Fix $`N>2X+2`$ and $`1\le r\le X`$. Use the series with positive coefficients

~~~math
 B_{r,N}(z)=
  \sum_{\substack{m,k\ge1\\m\equiv\pm r\bmod N\\k\equiv\pm1\bmod N}}
          m q^{mk},\qquad q=e^{2\pi i z}.
~~~

Its first term is $`r q^r`$. Every later term has index at least $`N-X`$.

To prove modularity put $`\zeta=e^{2\pi i/N}`$. Take the negative logarithmic derivative $`-q(d/dq)\log g_{(r/N,b/N)}(Nz)`$ of a Siegel function. Its Euler factors are $`1-\zeta^bq^m`$ for positive $`m\equiv r\bmod N`$ and $`1-\zeta^{-b}q^m`$ for positive $`m\equiv-r\bmod N`$. Its leading power of $`q`$ depends only on $`r,N`$. Average these derivatives over $`b\bmod N`$ with weights $`(\zeta^b+\zeta^{-b})/N`$. Their sum of weights is zero. Fourier orthogonality retains exactly the two specified classes of $`k`$ in each geometric series.

The power $`g_{(r/N,b/N)}^{12N}`$ is a modular unit on $`\Gamma(N)`$. For a matrix with entries $`a,b',c,d`$ in $`\Gamma_1(N^2)`$, the induced matrix on $`Nz`$ has entries $`a,Nb',c/N,d`$ and belongs to $`\Gamma(N)`$. Thus the dilated power is also a modular unit on the stated group, meromorphic at its cusps. A logarithmic derivative of a modular unit has weight two, is holomorphic in the upper half-plane, and has a holomorphic expansion at every cusp because the local unit is a power of the cusp parameter times an invertible series. This proves the claim for the average. [Siegel functions, their expansions and modular powers](https://www.numdam.org/item/CM_1983__49_1_121_0/)

## Uniform control beyond the matched coefficients

For a polynomial of degree $`d`$ and log measure $`H`$ the score lies between $`2^d e^{mH}`$ and $`4^d e^{mH}`$. In particular $`G_m^{1/m}\to e^h`$ and $`T_m^{1/m}\to e^{h_0}`$. The effective height bound and bounded-degree finiteness give, for sufficiently large $`n`$ and an absolute $`c>0`$,

~~~math
 \log G_n\ge c n(\log\log n/\log n)^3 .
~~~

Indeed, $`d\ge n`$ already suffices by the degree penalty. When $`d<n`$, use $`H\gg(\log\log d/\log d)^3`$ in large degree, eventual monotonicity of this function, and a fixed positive measure bound in bounded degree. [Effective degree-height estimate](https://arxiv.org/pdf/1211.3110#page=2)

Take $`N=\lceil C X(\log X/\log\log X)^3\rceil`$ with an absolute sufficiently large $`C`$ and set

~~~math
 F_X(z)=\sum_{r=1}^X (G_r/r)B_{r,N}(z).
~~~

The coefficients between $`X+1`$ and $`N-X-1`$ vanish. At each remaining index $`n`$ a divisor $`m\mid n`$ belongs to at most one pair of residue classes. Hence the coefficient is at most $`4^{10}e^{Xh_0}\sum_{m\mid n}m\le4^{10}e^{Xh_0}n(1+\log n)`$. For every $`n\ge N-X`$ the height bound exceeds the logarithm of this quantity, after enlarging $`C`$. Indeed $`t(\log\log t/\log t)^3`$ is eventually increasing, dominates $`\log t`$, and at $`t=N-X`$ is asymptotic to $`CX`$. This proves global coefficient domination. The missing coefficient at $`X+1`$ gives a lower error bound $`G_{X+1}\rho^{X+1}`$ at the positive real argument $`\rho`$. The upper bound is $`\sum_{n>X}G_n\rho^n`$. The root limit for $`G_n`$ gives the asserted rate.

## Comparing the two series at one complex multiplication point

For this test the smaller level parameter $`N=6X+3`$ suffices. Define

~~~math
 D_{X,A}(z)=\sum_{X\lt r\le2X}(A_r/r)B_{r,N}(z),\qquad
 C_X=\frac{D_{X,G}(i)}{D_{X,T}(i)}.
~~~

Then $`0<C_X\le1`$, $`C_X`$ is algebraic for each $`X`$, and

~~~math
                 \lim_{X\to\infty} C_X^{1/X}=e^{h-h_0}.
~~~

In particular, ruling out exponential decay of these numbers along one unbounded sequence would exclude a first drop. For a positive gap it suffices to prove $`C_X\ge\exp(-(h_0-\delta)X)`$ along one unbounded sequence for some $`\delta>0`$.

Both forms have rational Fourier expansions and the same weight and group. Their quotient is a modular function and the denominator is positive at $`i`$. For completeness, a polynomial relation with $`j`$ exists by the finite map to the level-one modular curve. It descends to rational coefficients by expanding the finitely many monomials at infinity and taking the kernel of the resulting rational linear system. Divide the coefficients in $`\mathbb Q[j]`$ by their common factor. Specialization at $`j(i)=1728`$ then gives a nonzero polynomial satisfied by $`C_X`$. This also proves algebraicity if the function is constant. [Modular functions and complex multiplication, Milne](https://www.jmilne.org/math/CourseNotes/MF.pdf)

Put $`\rho=e^{-2\pi}`$. For $`X\lt r\le2X`$ the factor $`B_{r,N}(i)/r`$ lies between $`\rho^r`$ and $`(1+o(1))\rho^r`$, uniformly in $`r`$. All terms beyond $`r`$ start at $`N-2X`$, and the coefficient at any index $`n`$ is at most $`n(1+\log n)`$. The resulting geometric tail is $`O(X^2\rho^{N-2X})`$, negligible compared with $`\rho^{2X}`$. If $`A_n^{1/n}\to e^a`$ and $`\rho e^a<1`$, the first summand and a geometric upper bound give

~~~math
 \lim_{X\to\infty}\left(\sum_{X\lt r\le2X}A_r\rho^r\right)^{1/X}=\rho e^a.
~~~

Apply this to $`G`$ and $`T`$ to prove the formula. The weights in $`C_X`$ are positive and its inputs include the actual minima. Algebraicity holds on both branches. The lower estimate excluding exponential loss for these specific values remains open. [Fixed-level obstruction for raw coefficients](the-relative-coefficient-error-of-a-fricke-model-for-the-raw-integer-scores.md) · [Exact modular unit for the parity of the benchmark](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

The benchmark comparison gives a stronger conclusion on one branch. If the benchmark is optimal, every width from 4096 onward has $`G_r=T_r`$, so $`C_X=1`$ for every $`X\ge4096`$. For degrees at least 20 this follows from $`2^d M(P)^r\ge4^{10}M(P_0)^r\ge T_r`$. The remaining degrees are covered by the published low-degree census and the score comparison. Thus on this branch there is exact equality, while after a drop the square-torus values tend to zero exponentially. [Low-degree comparison at all ordinary widths](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

There is also a criterion stated in terms of integer polynomials. Let $`f_X`$ be the primitive integral minimal polynomial of $`C_X`$, with positive leading coefficient. A first drop forces

~~~math
 \liminf_{X\to\infty}\frac{\log M(f_X)}{X}\ge h_0-h>0 .
~~~

Indeed the nonzero integer constant term has absolute value at least one. Its product formula, isolating the root $`0<C_X\le1`$, gives $`1\le |f_X(0)|\le C_X M(f_X)`$. At the benchmark $`f_X(T)=T-1`$ for every $`X\ge4096`$. Hence a sublinear bound on $`\log M(f_X)`$ along one unbounded sequence is sufficient and necessary for the benchmark to be optimal. The growing modular level permits algebraic numbers of increasing degree and height. Controlling this quantity from the modular forms remains open.
