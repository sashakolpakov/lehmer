# A large binary fiber detects a sparse gcd at every prime

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit, of degree $d$. At any prime $\ell$ choose a monic divisor $f\mid\bar P$ of degree at least $\eta d$, where $0<\eta\le1$. The divisor may have repeated factors. Choose $w\ge1$ distinct nonnegative exponents $e_j$ in an interval of span at most $Cd$, with $C\ge1$. In $R=\mathbb F_\ell[X]/f$ let $r$ be the dimension of the span of the powers $X^{e_j}$, and put $b=w-r$. Suppose $b\ge\delta r$ for a fixed $\delta>0$.

Count the endpoints in $\widetilde R=R$ at an odd prime. At two, choose any monic lift $\tilde f$ of $f$ of the same degree over $\mathbb Z/4\mathbb Z$ and count in $\widetilde R=(\mathbb Z/4\mathbb Z)[X]/\tilde f$. Only the divisibility $f\mid\bar P$ in characteristic two is required. In either ring write $v_j=X^{e_j}$ and let $N(z)$ count the binary words with $\sum_j\epsilon_jv_j=z$ in the full ring $\widetilde R$. Every fiber has at most $2^b$ words, since fixing the bits outside a column basis modulo $\ell$ determines the basis bits modulo $\ell$, and hence as binary digits. **If one fiber has at least $\kappa 2^b$ words**, where $0<\kappa\le1$, then some nonzero multiple of $f$ over $\mathbb F_\ell$ uses at most $k$ of the chosen exponents, with

```math
 T=\left\lfloor\frac{2\ln(1/\kappa)}{\ln(4/3)}\right\rfloor,
 \qquad k=\left\lceil(3T+1)(1+1/\delta)\right\rceil .
```

Consequently a positive fraction of the original positions can be retained, uniformly in $d$, $\ell$, $f$ and the chosen exponents, for fixed $C,\eta,\delta,\kappa$. For instance, when $b=r$ and one fiber attains half the rank bound, at most $26$ positions support a multiple of $f$.

## A test using the full quotient

One may set $f=\bar P$, so that $\eta=1$ and the test uses only polynomial remainders and binary endpoint counts. For example, on $0,\ldots,2d-1$ we have $r=b=d$, because the first $d$ powers form a basis. Compute $v_j$ by successive multiplication by $X$ using $P\bmod\ell$ at odd primes and $P\bmod4$ at two. Start with $N_0(0)=1$ and zero counts elsewhere. For each site update $N_{j+1}(z)=N_j(z)+N_j(z-v_j)$. The test is exactly $\max_z N_{2d}(z)\ge\kappa 2^d$. It needs no factorization of $\bar P$ or choice of a candidate sparse polynomial. At general $w$, at most $2^r/\kappa$ distinct endpoints also suffice, by averaging. The same follows from Shannon entropy at most $r\ln2+\ln(1/\kappa)$, since the largest endpoint probability is at least the exponential of minus the entropy. At two the extra digit is essential to this test. Binary counts taken solely modulo two are always $2^b$ on every point of the span.

## Two disjoint invertible minors

Write $m=\ell$ at odd primes and $m=4$ at two. Express the columns $v_j$ in the power basis of $\widetilde R$ over $\mathbb Z/m\mathbb Z$. Modulo $\ell$, choose $r$ basis columns and $r$ coordinate rows on which their square submatrix is nonsingular. Project all the columns onto those rows and multiply by the inverse of the selected square matrix over $\mathbb Z/m\mathbb Z$. The inverse exists because its determinant is a unit, including when $m=4$. This gives the columns $[I_r\mid\widetilde A]$ after reordering. Projection can only enlarge the full endpoint fiber. Modulo $\ell$ the projection is injective on the original column span, since it takes its basis to a basis. Consequently a column dependence for $[I_r\mid A]$, where $A=\widetilde A\bmod\ell$, holds for the original powers in $R$. This argument applies even if $r<\deg f$ and the lifted columns generate a nonfree submodule.

Let $t$ be maximal such that on the same $t$ rows of $A$ there are two disjoint sets of $t$ columns each giving an invertible minor over $\mathbb F_\ell$. Their lifts in $\widetilde A$ are both invertible modulo $m$. The empty minor permits $t=0$. The next two estimates use the disjoint-minors argument for square matrices. We give the rectangular details since $b$ and $r$ can differ. [Rank distance and concentration of two binary cubes](../../research/lehmer-mahler-measure/rank-distance-and-the-largest-fiber-of-two-binary-cubes.md#two-disjoint-sets-of-pivot-columns)

Let $Y$ be the vector of the $b$ free fair bits, and let $p(u)$ be the law of $\widetilde A Y$ on the selected rows over $\mathbb Z/m\mathbb Z$. Its collision probability satisfies

```math
                    \sum_u p(u)^2\le(3/8)^t .
```

Indeed, in the normalized Fourier sum for the collision probability, drop the factors from all columns outside the two minors, whose absolute values are at most one. Apply Cauchy–Schwarz to the squared absolute Fourier factors of the two remaining blocks. Each invertible transpose permutes the characters of $(\mathbb Z/m\mathbb Z)^t$, so each fourth-moment average factors across $t$ independent coordinates. In one coordinate this average is the probability that two independent sums of two fair bits agree modulo $m$. Those sums take the three distinct residues $0,1,2$ with probabilities $1/4,1/2,1/4$, giving $3/8$ for every modulus used here.

For a fixed endpoint $z$, a successful $Y$ has at most $2^t$ possible outputs on these rows, since the remaining basis bit on each selected coordinate has two choices. Thus $N(z)/2^b\le 2^{t/2}(\sum_u p(u)^2)^{1/2}\le(3/4)^{t/2}$. The fiber hypothesis implies $t\le T$.

## Extracting one short dependence

Write $J$ for the selected rows and $I_1,I_2$ for the two disjoint column sets. There is an $r\times b$ matrix $E$ with at most one nonzero entry per row such that $`\mathop{\mathrm{rank}}(A-E)\le3t`$. To construct it, take a row outside $J$. For $i=1,2$ subtract the unique combination of the rows in $J$ which makes that row zero on $I_i$, obtaining two residual rows. If the first residual is nonzero at a column $u$ and the second at a different column $v$, both outside $I_1\cup I_2$, the new row extends the first minor using $u$ and the second using $v$. This contradicts maximality of $t$. Therefore at least one of the two residual rows has at most one nonzero entry outside $I_1\cup I_2$. Use that residual there as the row of $E$, and put zero on the union. Take zero rows of $E$ on $J$. Then $A-E$ is the sum of a matrix whose rows lie in the span of the $t$ selected rows and a matrix supported on the $2t$ selected columns. This proves the rank bound, including $t=0$.

Set $h=3t+1$. If $b\ge h$, choose the $h$ columns of $E$ with the fewest nonzeros. Together they contain at most $hr/b$ nonzero entries, by averaging the at most $r$ nonzero entries in $E$. The corresponding $h$ columns of $A-E$ are dependent. A nonzero relation between them therefore expresses a combination of at most $h$ free columns of $A$ using at most $hr/b$ basis columns. If $b<h$, the original $w$ columns are dependent and $w=b(1+r/b)<h(1+r/b)$. In both cases there is a dependence on at most $k$ original sites. Its coefficients give a nonzero polynomial $S$ because the exponents are distinct. Its value is zero in $R$, so $f\mid S$ and $\deg\gcd(\bar P,S)\ge\eta d$.

Equivalently, if $g$ is the minimum number of chosen sites in any nonzero dependence modulo $f$, then $g\le(3t+1)(1+r/b)$ and hence

```math
       \frac{\max_z N(z)}{2^b}
          \le (3/4)^{(g/(1+r/b)-1)/6}.
```

In particular, at width $2d$ in the full quotient the excess of the binary min-entropy above $d\ln2$ is at least $(g/2-1)\ln(4/3)/6$ in nats.

## The fraction on the original prime list

Here is one explicit choice of the constant. Choose an integer $s$ sufficiently large that $u=\lfloor s\eta/2\rfloor\ge1$ and $(s\eta-u)\ln2\ge1+\ln B$, where

```math
 L=\left\lceil 2(k-1)s^2/u\right\rceil,\qquad
 B=\binom{L+k-1}{k-1}.
```

Such $s$ exists since $\ln B=O_{k,\eta}(\ln s)$. The sparse modular polynomial bound applied to $S$ gives $\ln M(P)\ge1/(256LCB)$. Its all-width binary extraction gives a proportion at least $2/(5\lceil256LCB\ln3\rceil)$ of sites whose binary sums are all distinct. [Sparse modular polynomial bound and extraction, equation (2)](a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md#finite-constants)

At an input prime $q$ put $N=\lceil\log_2 q\rceil$ and $a=\lfloor\log_2 N\rfloor\ge6$, and take a multiplier of order at least $N$. If its first $a$ powers already have distinct subset sums, keep them all. Otherwise use the marked irreducible factor of a signed collision which vanishes at that multiplier modulo $q$. The finite transfer identifies its native signed equalities with precisely the signed equalities on the original $a$ positions. Thus for this $P$ the displayed fraction applies to those positions at $q$ whenever the quotient test passes. Whether every slow marked factor admits such a fiber, or some other certificate of a uniform positive fraction, remains open. [Finite transfer at the double-logarithmic width](decoding-a-binary-power-cube-from-its-real-relation-space.md)
