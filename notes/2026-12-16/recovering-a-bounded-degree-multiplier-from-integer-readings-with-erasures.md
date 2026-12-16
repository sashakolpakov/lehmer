# Recovering a bounded-degree multiplier from integer readings with erasures

Fix $`0<\delta<1`$, put $`n=\lceil\log_2p\rceil`$ for a prime $`p`$, and write $`|z|_p`$ for the absolute value of the least signed integer representative of $`z\in\mathbb F_p`$. There exist $`\epsilon_\delta,c_\delta>0`$ and integers $`R_\delta,p_\delta`$ with the following property. At every $`p\ge p_\delta`$, if $`x,t\in\mathbb F_p^\times`$ satisfy

~~~math
      \#\{0\le i< n: |t x^i|_p\le p^{1-\delta}\}
                          \ge (1-\epsilon_\delta)n,                   \tag{1}
~~~

then $`x`$ is a reduction of an algebraic number from a **fixed finite set depending only on $`\delta`$**. If the order of $`x`$ exceeds $`R_\delta`$, its first $`n`$ powers have at least $`\exp(c_\delta n)`$ distinct ordinary binary subset sums. The positions omitted in (1) can be anywhere. The conclusion uses the actual full logarithmic width and holds at every sufficiently large prime.

The [dense-visit theorem](../2026-12-13/dense-visits-to-bounded-rank-progressions-force-exponential-binary-growth.md) allows every fixed positive visit density, arbitrary translated progressions of bounded rank, and a power-saving exceptional set of primes. The [least-doubling theorem](../2026-12-14/the-least-doubling-needed-to-cover-a-positive-fraction-of-the-powers.md) works at double-logarithmic width with a fixed power-stable unit. In (1), both the scalar and the multiplier can change with $`p`$. The [complete-reading recurrence](projective-intervals-of-every-fixed-sublinear-power-at-the-original-binary-width.md#the-affine-case-gives-a-bounded-degree-linear-recurrence) used all sites. Here the recovery produces a rational linear recurrence from a partially observed list.

## A rational space approximating all the columns

Choose $`a\ge1`$ with $`(a+1)\delta>1`$, put $`B=4(a+3)`$ and take $`\tau_j=B^{-j}`$ for $`1\le j\le a+1`$. For definiteness use

~~~math
                    \epsilon_\delta=\frac{\tau_{a+1}}{16(a+1)} .
~~~

Let $`N=\lfloor n/3\rfloor`$, $`M=p^{1-\delta}`$. Keep the signed integer reading $`y_i`$ at every site passing (1) and set $`y_i=0`$ at the others. The total number of erased sites is at most $`\epsilon_\delta n`$. For $`0\le j\le N+a`$ let $`f_j`$ be the rational vector with entries $`f_j(u)=y_{u+j}`$, $`0\le u<N`$. All these indices are below $`n`$ for large $`p`$. Write $`d(v,w)`$ for the number of unequal coordinates and $`d(v,U)=\min_{z\in U}d(v,z)`$ for a rational vector space $`U`$.

For any $`a+1`$ columns there are at most $`(a+1)\epsilon_\delta n`$ rows with an erased entry. On all remaining rows the modular matrix has entries $`t x^u x^j`$, hence rank one. Each square minor of order $`a+1`$ there is divisible by $`p^a`$ by integer Smith normal form, while its absolute value is at most $`(a+1)!M^{a+1}<p^a`$ at large $`p`$. These columns are therefore rationally dependent when restricted to the remaining rows.

Start with the zero space. At step $`j`$ select as a new basis column any $`f_h`$, $`0\le h\le N+j-1`$, whose distance from the preceding span is greater than $`\tau_jN`$. Stop when there is no such choice. The first step always selects a column since $`f_0`$ is nonzero on at least $`N-\epsilon_\delta n>\tau_1 N`$ sites. Suppose $`a+1`$ columns were selected. In a nontrivial relation on their common nonerased rows, take the last selected column with nonzero coefficient. It is within $`(a+1)\epsilon_\delta n<\tau_{a+1} N`$ of the preceding span, contrary to its selection. Thus selection stops with $`1\le r\le a`$ basis columns $`b_1,\ldots,b_r`$ of indices $`h_1,\ldots,h_r`$. Put $`U=\mathop{\mathrm{span}}_{\mathbb Q}\{b_i\}`$. Taking the last nonzero coefficient in any basis expansion proves

~~~math
      z\in U\setminus\{0\}\quad\Longrightarrow\quad
                         d(z,0)>\tau_r N .                              \tag{2}
~~~

Write $`\tau=\tau_{r+1}`$. Every $`f_j`$ for $`0\le j\le N+r`$ is within $`\tau N`$ of one $`v_j\in U`$. This vector is unique by (2) since $`2\tau<\tau_r`$. In particular $`v_{h_i}=b_i`$ and $`v_0\ne0`$.

## Exact evolution after correcting the columns

Let $`S`$ shift a column forward one coordinate, filling its last coordinate by zero. Then $`d(S f_j,f_{j+1})\le1`$. Every $`h_i+1\le N+r`$, so define a linear endomorphism $`A`$ of $`U`$ by $`A b_i=v_{h_i+1}`$. For each $`z\in U`$, the basis expansion shows

~~~math
                   d(Sz,Az)\le r(1+\tau N).
~~~

Indeed the discrepancy at a coordinate can occur only if at least one basis column has a discrepancy there. Since a shift cannot increase the distance, for $`0\le j<N+r`$ we have

~~~math
       d(A v_j,v_{j+1})\le (r+2)\tau N+r+1 < \tau_r N
~~~

once $`p`$ is large enough in terms of $`a`$. Both vectors belong to $`U`$, so (2) yields the exact identity $`v_j=A^j v_0`$ for $`0\le j\le N+r`$.

The basis coordinates of each $`v_j`$ have a common positive denominator and signed numerators all bounded by $`a! M^a`$. In fact, on the rows where $`v_j=f_j`$ the restricted basis remains independent by (2). Choose $`r`$ independent rows there. Every entry of the resulting system, including its right side, is an integer of absolute value at most $`M`$, so Cramer's rule supplies these bounds.

Let $`G`$ be the primitive integer polynomial proportional to the monic least annihilator of $`v_0`$ under $`A`$. It has degree between one and $`r`$. There is a row $`u`$ on which every $`v_j`$, $`0\le j\le r`$, equals the true un-erased $`y_{u+j}`$. Indeed at most $`(r+1)(\tau N+\epsilon_\delta n)<N`$ rows are disqualified for large $`p`$. Evaluating $`G(A)v_0=0`$ at this row gives $`t x^u G(x)=0\pmod p`$, hence $`G(x)=0\pmod p`$. Pick a primitive irreducible factor $`P`$ of $`G`$ with $`P(x)=0\pmod p`$. Its reduction is nonzero by primitiveness. The residue root lifts to a root $`\alpha`$ in $`\overline{\mathbb Q}_p`$ integral at that place. Even when a leading coefficient drops, factor primitively over the $`p`$-adic field using $`T-\beta`$ at each integral root and $`1-T/\beta`$ at each nonintegral root. Multiplicativity of the Gauss norm leaves a scalar unit, so every root of the nonzero reduction comes from an integral root.

## Bounded height and growth on the original powers

Set $`k=\lfloor N/a\rfloor`$. The $`r+1`$ vectors $`v_0,v_k,\ldots,v_{rk}`$ lie in $`U`$ and $`rk\le N`$. Write their coordinates in the selected basis. Each column has denominator and numerators at most $`D=a!M^a`$. Multiplying each column by its own denominator makes an integer matrix with entries at most $`D`$ in magnitude. It has a nonzero integral relation with coefficients at most $`r!D^r`$, by choosing independent columns and solving for an extra column using maximal-rank minors. Restoring the column denominators gives a nonzero $`Q\in\mathbb Z[T]`$ of degree at most $`r`$ with coefficients at most $`r!D^{r+1}`$ and $`Q(A^k)v_0=0`$. The least-annihilator property gives $`G(T)\mid Q(T^k)`$ over $`\mathbb Q`$. Hence $`Q(\alpha^k)=0`$.

For the absolute logarithmic height this gives $`k h(\alpha)=h(\alpha^k)\le\ln\|Q\|_1\ll_a 1+\ln M`$. Indeed the Mahler measure of the primitive minimal polynomial of $`\alpha^k`$ is at most that of $`Q`$, itself bounded by $`\|Q\|_1`$. Since $`k\gg_a\ln p`$, both $`h(\alpha)`$ and $`\deg\alpha\le a`$ are bounded solely in terms of $`\delta`$. Northcott finiteness now gives the asserted fixed finite set.

We include the transfer to the original prime and multiplier. Let $`R_\delta`$ be the largest order of any root of unity of degree at most $`a`$ and suppose $`\mathop{\mathrm{ord}}_p(x)>R_\delta`$. The marked $`\alpha`$ is nonzero and nontorsion. By the product formula and Kronecker's theorem, it has a place with $`|\alpha|>1`$. For every nontorsion member of the finite list, choose one such place. A single positive integer $`q=q_\delta`$ ensures $`|\alpha|^q\ge2`$ at each chosen archimedean place; at a nonarchimedean place $`|\alpha|^q>1`$ suffices. Last-term dominance separates all binary words on positions $`0,q,2q,\ldots`$ over these sources.

For a signed polynomial $`B_0`$ of width $`w`$ not vanishing at $`\alpha`$, the nonzero integer resultant satisfies $`|\mathop{\mathrm{Res}}(P,B_0)|\le w^a M(P)^{w-1}`$, where $`M(P)`$ includes the absolute leading coefficient of $`P`$. The finitely many values of $`M(P)`$ permit $`w=\lfloor\gamma_\delta n\rfloor`$ with a fixed $`\gamma_\delta\in(0,1)`$ making this bound less than $`p`$ for all large $`p`$. If $`B_0(x)=0\pmod p`$, the common modular root would make the resultant divisible by $`p`$. Thus the $`2^{\lceil w/q\rceil}`$ stride words through this width remain distinct at $`x`$, proving the exponential bound in (1). Extending the all-prime conclusion to every fixed positive visit density remains open here.
