# Which of two parity series is an integral-weight modular form?

From the same sequence of Graeffe minima one can form two series over the field of two elements. Exactly one is the reduction of a holomorphic congruence modular form of positive integral weight. Which series is modular determines whether a first drop occurs. There is also a test allowing errors in the coefficients.

For a monic irreducible integer unit polynomial $`P`$ with nontorsion roots, let $`P^{[n]}`$ raise its roots to their $`n`$th powers with multiplicity. Let $`G_n`$ minimize $`2^{\deg P}L(P^{[n]})`$ over these polynomials, where $`L`$ sums absolute coefficients. A first drop means that at some dyadic width at least $`64`$, the minimum falls strictly below the score of the degree-ten Lehmer polynomial. Use the integer parities $`c_m=(G_{64m^6}/1024)\bmod 2`$. The input from the score comparison is that $`c_1=1`$, and that without a drop $`c_m=\mathbf1_{31\nmid m}`$ for every $`m`$, while with a drop only finitely many $`c_m`$ are one. [Graeffe score comparison and seeded parities](a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization)

Set $`f_n=0`$ at even $`n`$ and $`f_n=\sum_{d\mid n}c_d\bmod 2`$ at odd $`n`$. These are the coefficients of a divided logarithmic derivative of the parity Euler product after its even terms have been removed. Define

~~~math
 F(q)=\sum_{n\ge1} f_nq^n,\qquad B(q)=\sum_{n\ge1}f_n q^{n^2}.
~~~

In the no-drop case, $`F`$ is modular. In the drop case, $`B`$ is modular. In either case the indicated series has a weight-twelve cusp form as a lift. Here a modular lift may have any finite level on $`\Gamma_1(N)`$, algebraic integer Fourier coefficients, and a choice of prime above two for reduction. [The divided logarithmic derivative](a-weight-twelve-cusp-form-test-at-primes-and-their-squares.md#the-divided-logarithmic-derivative)

## The two lifts and why they exclude one another

Write $`\bar\Delta(q)=\sum_{u\ge1,\ u\ {\rm odd}}q^{u^2}`$ for the reduction of the weight-twelve discriminant. Without a drop, an odd $`n=31^ab`$ with $`31\nmid b`$ has $`f_n=1`$ exactly when $`b`$ is a square, by pairing the divisors of $`b`$. Thus $`F(q)=\bar\Delta(q)+\bar\Delta(q^{31})`$. For every choice of the bits the divisor formula gives

~~~math
 B(q)=\sum_{d\ge1,\ d\ {\rm odd}}c_d\bar\Delta(q^{d^2}).
~~~

Indeed the term indexed by $`d`$ contributes at $`q^{n^2}`$ exactly when $`n`$ is odd and $`d\mid n`$. With a drop this is a finite sum and its lift has level dividing $`\mathop{\rm lcm}\{d:\ d\text{ odd},\ c_d=1\}^2`$. [The discriminant modulo two](https://arxiv.org/abs/1204.1036)

To prove exclusivity, more generally let $`H(q)=\sum_{n\ge1}a_nq^n`$ have $`a_1=1`$ in characteristic two. For every integer $`k\ge2`$, the series $`H`$ and $`\sum_{n\ge1}a_n q^{n^k}`$ cannot both have modular lifts. If both had lifts, choose an odd prime $`\ell`$ congruent to one modulo both levels by Dirichlet's theorem. For either lift $`g`$ of weight $`w`$, let $`A_g(t)=\sum_{j\ge0}a_{\ell^j}(g)t^j`$ denote the series of its reduced coefficients. On a finite-dimensional reduced Hecke space containing $`g`$, let $`T`$ denote the good-prime operator $`T_\ell`$ and let $`\lambda`$ take the coefficient of $`q`$. The diamond operator at $`\ell`$ is the identity and $`\ell^{w-1}`$ reduces to one. The prime-power Hecke recurrence therefore gives an identity of rational functions,

~~~math
 A_g(t)=\lambda\big((I-tT+t^2I)^{-1}g\big),\qquad
 A_g(1/t)=t^2 A_g(t).
~~~

The second identity follows by factoring $`t^{-2}`$ out of the matrix after substitution. For the two proposed lifts the local series are $`A(t)`$ and $`A(t^k)`$. Applying inversion to the first at $`t^k`$ gives $`A(t^{-k})=t^{2k}A(t^k)`$, and applying it to the second gives $`A(t^{-k})=t^2 A(t^k)`$. This contradicts $`A(0)=a_1=1`$. Taking $`H=F`$ and $`k=2`$ proves the assertion. [Good-prime Hecke operators, Diamond and Im](https://wstein.org/msri06/stein/Diamond-Im-Modular_forms_and_modular_curves.pdf#page=14)

## A coefficient test allowing errors

For $`X`$ large let $`R_X`$ consist of the integers $`1\le n\le X`$ having no prime divisor at most $`\log\log X`$. For **every fixed** holomorphic modular form $`g`$ as above, the coefficient agreement has a limit,

~~~math
 \lim_{X\to\infty}
 \frac{\#\{n\in R_X : f_n=a_n(g)\bmod\mathfrak p\}}{|R_X|}
 =
 \begin{cases}
 1 & \text{without a drop},
 \\ 0 & \text{with a drop}.
 \end{cases}
~~~

Here the two values of $`f_n`$ are viewed in the residue field at $`\mathfrak p`$ above two. To count the sampled indices, put $`y=\lfloor\log\log X\rfloor`$ and $`Q=\prod_{\ell\le y,\ \ell\ {\rm prime}}\ell`$. Then $`Q\le y^y=X^{o(1)}`$ and $`\varphi(Q)/Q\ge\prod_{j=2}^y(1-1/j)=1/y`$. Counting complete residue blocks gives $`|R_X|\ge (X-Q)/y`$. Serre's theorem bounds the number of nonzero reduced coefficients of $`g`$ up to $`X`$ by $`O_g(X/(\log X)^{\alpha_g})`$ for some $`\alpha_g>0`$. Hence $`a_n(g)`$ vanishes for a fraction tending to one on $`R_X`$. [Serre, Théorème 4.7(i)](https://www.numdam.org/item/SDPP_1974-1975__16_1_A15_0.pdf#page=14)

Without a drop, the two discriminant series show that $`f_n=1`$ on at most $`O(\sqrt X)`$ of the sampled indices. With a drop, eventually $`y`$ exceeds every odd $`d`$ with $`c_d=1`$. At every sampled index only $`d=1`$ then contributes to the divisor sum and $`f_n=1`$. This proves both limits. In particular, positive agreement on a fixed fraction of the sampled indices along an unbounded sequence of $`X`$, with even one fixed modular form, would rule out every drop. Establishing such agreement for the Graeffe minima remains open.
