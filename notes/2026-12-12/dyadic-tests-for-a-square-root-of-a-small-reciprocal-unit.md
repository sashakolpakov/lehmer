# Dyadic tests for a square root of a small reciprocal unit

Let $`u`$ be a nontorsion reciprocal algebraic unit, $`K=\mathbb Q(u)`$, $`t=u+u^{-1}`$ and $`F=\mathbb Q(t)`$. Write $`P`$ for the minimal polynomial of $`u`$ and $`T`$ for that of $`t`$. Then $`[K:F]=2`$, and the nonidentity automorphism $`\tau`$ interchanges $`u`$ and $`u^{-1}`$. For the square equation in an ordinary grid, the relevant condition is a square root in $`K`$. [Single-power criterion and transfer from the finite grid](one-prescribed-power-of-a-slope-of-the-ordinary-subset-sum-grid.md)

## The two trace branches and their norms

The unit $`u`$ is a square in $`K`$ exactly when at least one of $`t+2,t-2`$ is a square in $`F`$. If $`v^2=u`$ in $`K`$, write $`\tau(v)=\epsilon/v`$ with $`\epsilon\in\{1,-1\}`$. Then $`(v+\tau(v))^2=t+2\epsilon`$. Conversely, if $`c^2=t+2\epsilon`$ in $`F`$, then $`((u+\epsilon)/c)^2=u`$. Here $`c\ne0`$ since $`u`$ is nontorsion.

If $`\log M(u)<0.204`$, a root must use the plus branch. Indeed $`\mathbb Q(v)=K`$, so $`M(v)=\sqrt{M(u)}<1.108`$. Smyth's nonreciprocal lower bound makes $`v`$ reciprocal. The embedding taking $`v`$ to $`1/v`$ takes $`u`$ to $`1/u`$, so equals $`\tau`$. The broader square-rootability condition for Salem numbers in arithmetic hyperbolic geometry also permits odd coefficients in a quadratic extension of the base. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Emery, Ratcliffe and Tschantz, section 8](https://arxiv.org/abs/1506.03727)

An immediate necessary condition is that $`P(-1)=N_{F/\mathbb Q}(t+2)`$ be an integer square. In fact all integer norms $`N_{K/\mathbb Q}(1+u^n)`$, $`n\ge1`$, yield just this square class. For even $`n=2b`$ one has $`1+u^n=u^b(u^b+u^{-b})`$. For odd $`n=2b+1`$, the quotient $`(1+u^n)/((1+u)u^b)`$ is fixed by $`\tau`$. The norm of $`u`$ is one, and the norm to $`\mathbb Q`$ of each trace-field factor, taken in $`K`$, is a square. Thus the even norms are squares and the odd ones differ from $`P(-1)`$ by rational squares.

## An explicit test modulo four

Put $`B(X)=T(X-2)`$ and $`r=\deg B`$. If $`t+2=c^2`$ in $`F`$, then $`\mathbb Q(c)=F`$ and $`c`$ is integral. Let $`Q`$ be its monic minimal polynomial and split it as $`Q(Z)=Q_e(Z^2)+ZQ_o(Z^2)`$. Taking the product at $`Z`$ and $`-Z`$ gives

```math
 B(X)=\mathcal G(Q)(X)=(-1)^r\big(Q_e(X)^2-XQ_o(X)^2\big).
```

Coefficientwise modulo two this gives $`Q\equiv B`$. Moreover $`\mathcal G(Q+2V)\equiv\mathcal G(Q)\pmod4`$. Take $`B_0`$ to be the polynomial of least nonnegative coefficient representatives of $`B`$ modulo two. A square witness forces $`B\equiv\mathcal G(B_0)\pmod4`$. Thus for each monic degree-$`r`$ polynomial modulo two there is exactly one permitted lift modulo four among its $`2^r`$ monic lifts, before global arithmetic conditions.

For the Lehmer unit, $`P(X)=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1`$ has $`P(-1)=1`$. Directly $`T(X)=X^5+X^4-5X^3-5X^2+4X+3`$ and

```math
 B=X^5-9X^4+27X^3-31X^2+12X-1,\qquad
 B-\mathcal G(B_0)\equiv2X^4+2X\pmod4 .
```

Thus all the norm tests just described pass, yet the Lehmer unit is nonsquare in its own field.

## Modulo eight suffices at unramified unit residues

Fix a monic squarefree $`\bar B\in\mathbb F_2[X]`$ of degree $`r`$ with $`\bar B(0)=1`$ and $`s`$ distinct irreducible factors, of degrees $`f_i`$. Among the $`4^r`$ monic lifts of these coefficients modulo eight, exactly $`2^{r-s}`$ admit a square root of the marked element $`X`$ in the corresponding unramified trace algebra. Every $`2`$-adic lift of a passing residue has such a root.

Indeed fix a residue root for each factor in $`\mathbb F_{2^{f_i}}`$, and let $`O_i`$ be the unramified ring of integers of degree $`f_i`$ over $`\mathbb Z_2`$. A polynomial lift determines a unique lift $`a_i`$ of each chosen root in $`O_i`$ by Hensel's lemma. These tuples parametrize all polynomial lifts, also modulo $`2^n`$. The inverse takes the product of the monic linear factors belonging to all the Frobenius conjugates of each $`a_i`$. Squarefreeness ensures every root is simple and that this inverse gives the original polynomial. The resulting algebra is $`\prod_i O_i`$.

Let $`\omega_i`$ be the Teichmüller lift of the residue of $`a_i`$. Its odd order makes it a square. For $`a_i`$ to be square, $`a_i/\omega_i`$ must equal $`1+4z_i`$. Subject to that congruence, it is square exactly when the residue of $`z_i`$ has absolute trace zero to $`\mathbb F_2`$. Indeed $`(1+2b)^2=1+4(b+b^2)`$, and the image of $`b\mapsto b+b^2`$ in the residue field is the trace-zero hyperplane. A residue solution lifts to every precision since the derivative $`1+2b`$ is a unit. Thus among the $`2^{2f_i}`$ lifts of one nonzero fixed residue modulo eight, exactly $`2^{f_i-1}`$ pass. Multiplying over factors proves the count. This describes local squarehood throughout the unramified unit case. A passing tuple still requires a global square root in $`F`$ to yield a slope. [Unramified dyadic square roots](https://flintlib.org/doc/algorithms/p-adic/unramified-extensions.html)

The finite check enumerates the Graeffe images modulo eight in trace degrees one through six and checks the Lehmer example coefficientwise. [Exact checks](verify_dyadic_square_witnesses.py)
