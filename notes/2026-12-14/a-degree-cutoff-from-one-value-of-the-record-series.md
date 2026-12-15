# A degree cutoff from values of the record series inside the disk

One integer polynomial identity at the single argument $z=1/2$ would bound the last degree needed for the determinant test. Its leading coefficient gives the cutoff directly. More generally, one polynomial relation between values at $1/2$ and $1/3$, or at any finite list of reciprocals of multiplicatively independent integer bases, gives an effective cutoff. The result concerns the series in **polynomial degree**.

For each even $d\ge8$ let $C_d$ be the maximum of $\lceil1/(R(P)-1)\rceil$ over the admissible degree-$`d`$ list, where $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ is its last coefficient-shift Gram ratio. Put $C_d=0$ at other degrees and on an empty list. Set $B_0=1$, $B_n=\max(1,C_1,\ldots,C_n)$ and mark $n$ with $s_n=1$ if $\lfloor\log_2 B_n\rfloor>\lfloor\log_2 B_{n-1}\rfloor$; all other $s_n$ are zero. Each marked degree counts once. Define
```math
   S(z)=\sum_{n\ge1}s_n z^n,\qquad \xi_b=S(1/b)\quad(b=2,3,\ldots).
```
The degree estimate gives $B_N\le1+16(1+\log_2 N)^3$ for $N\ge1$. At least $j$ marks imply $B_N\ge2^j$, so at most $O(\ln\ln(3N))$ digits through $N$ are nonzero. If $D$ bounds every mark and $h=\lfloor\log_2 B_D\rfloor$, then all degrees satisfy $R(P)\ge1+1/(2^{h+1}-1)$. These exact, computable degree budgets and the census $B_{55}=3$ are established in the degree-series reduction. [Admissible list, degree estimate and known prefix](a-degree-cutoff-from-a-generating-function-modulo-two.md)

## One value

If there are infinitely many marks $n_1<n_2<\cdots$, the ratios $n_{j+1}/n_j$ are unbounded: bounded ratios would give $j\gg\ln n_j$, whereas $j=O(\ln\ln n_j)$. Truncating $\xi_b$ at a mark $n$ gives a reduced rational with denominator $b^n$, since its numerator is $1$ modulo $b$. If $m$ is the next mark, the error lies between $b^{-m}$ and $b^{-m}/(1-1/b)$. Thus for every fixed $K$ there are arbitrarily late truncations with positive error below $(b^n)^{-K}$. The value is irrational: if it had denominator $q$, any unequal truncation would have error at least $1/(qb^n)$. Consequently $\xi_b$ is a Liouville number when the marks are infinite, and a rational with denominator exactly $b^D$ when the last mark is $D$.

In particular suppose a nonzero $Q\in\mathbb Z[X]$ satisfies $Q(\xi_b)=0$. An algebraic number cannot be Liouville: for algebraic degree $t$, evaluating its integral minimal polynomial at an unequal reduced $p/q$ gives a nonzero rational of magnitude at least $q^{-t}$, while the derivative on a fixed bounded interval bounds this magnitude by a constant times $|p/q-\xi_b|$. Hence the marks stop. The rational-root theorem gives the explicit certificate
```math
           b^D\mid\mathop{\mathrm{lc}}(Q).                              \tag{1}
```
With no marks take $D=0$. If $b=2$ and $`v_2(\mathop{\mathrm{lc}}(Q))\le55`$, the existing census then gives $R(P)\ge4/3$ in every degree. The identity must hold for the full value $S(1/2)$. A later mark can change that number by arbitrarily little.

## An effective certificate from several values

Take multiplicatively independent integers $b_1,\ldots,b_t\ge2$, meaning that $\prod b_i^{v_i}=1$ with integral $v_i$ forces every $v_i=0$. Let $Q\in\mathbb Z[X_1,\ldots,X_t]$ be nonzero and nonconstant. Write $d_i=\deg_{X_i}Q$, $d=\sum d_i$, $L=\prod b_i^{d_i}$, $T=\prod(d_i+1)$, and $H=\sum|[X^u]Q|$. The $T$ positive integers $B_u=\prod b_i^{u_i}$ for $0\le u_i\le d_i$ are distinct. Compute the smallest ratio $\rho>1$ of two of these integers with the larger one in the numerator. Choose an integer $C\ge2$ by the rational comparison
```math
                        \rho^C>LTH4^d .                              \tag{2}
```
If $Q(\xi_{b_1},\ldots,\xi_{b_t})=0$, the next mark $m$ after any mark $n$ obeys $m\le C(n+1)$, including the first mark by taking $n=0$.

To prove the claim, write $x_i$ for the truncation at $n$ and $v_i=\xi_{b_i}-x_i$. For a next mark $m$ we have $b_i^{-m}\le v_i\le2b_i^{-m}$, including when $m$ is the last one. Expand $Q(x+v)=\sum_u q_u(x)v^u$. The common denominator of all $q_u(x)$ divides $L^n$. Every nonzero one has magnitude at least $L^{-n}$, and every one has magnitude at most $2^d H$ by the binomial expansion and $|x_i|\le1$. Translation preserves nonzero polynomials, so among the nonzero Taylor coefficients there is a unique $`u_*`$ giving the least $`B_{u_*}`$. Its term has magnitude at least $`L^{-n}B_{u_*}^{-m}`$. The sum of the magnitudes of all other terms is at most $`TH4^d(\rho B_{u_*})^{-m}`$. For $m>C(n+1)$ the putative leading term strictly dominates, contradicting the assumed identity. In particular, **infinitely many marks would make these values algebraically independent**.

The gap inequality gives $n_j\le(2C)^j$ at each mark. Take the integer $v=\lceil\log_2(2C)\rceil$ and find the first integer $J\ge4$ with
```math
                     2^J>1+16(1+Jv)^3 .
```
For $j\ge4$ the right side grows by a factor at most $((j+1)/j)^3<2$, so this search terminates and the strict inequality persists. Yet at an actual mark one has $2^j\le B_{n_j}\le1+16(1+jv)^3$. It follows that **checking degrees through $(2C)^{J-1}$ suffices**. All constants in this stopping rule are computed from the bases and the identity.

For a linear relation $\sum_i a_i\xi_{b_i}=c$ with integer coefficients and pairwise coprime bases, the simpler exact cutoff is
```math
           D\le\min_{i:a_i\ne0}\max\{e\ge0:b_i^e\mid a_i\}.
```
In fact the preceding argument proves termination. With last mark $D$, write each value in lowest terms with denominator $b_i^D$. Clearing the pairwise coprime denominators and reducing modulo $b_i^D$ gives $b_i^D\mid a_i$.

For the known Pisot-shift family of order at least three, $S(z)=z^8$ on this admissible degree list, so $Q(X)=256X-1$ at $1/2$ gives cutoff eight for the doubling marks. For unrestricted degrees neither an algebraic relation at the indicated values nor a finite irrationality bound at a single one has been established. Indeed, after any finite prefix one can place infinitely many marks at successively iterated powers $n_{j+1}=2^{n_j}$ while preserving the stated sparsity and delaying their contribution to any fixed interior evaluation arbitrarily far. [Verified family and scope of its cutoff](a-degree-cutoff-from-a-generating-function-modulo-two.md#the-known-prefix-and-an-infinite-class-where-the-identity-holds)
