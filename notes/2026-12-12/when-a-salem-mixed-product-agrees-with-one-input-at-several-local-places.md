# When a Salem mixed product agrees with one input at several local places

Fix a finite set of rational primes $`S`$ and integers $`k_\ell\ge1`$ for $`\ell\in S`$. There are Salem sources of unbounded degree with conjugates $`x,y`$ from different reciprocal pairs and a choice of place over each specified prime such that

```math
                       xy^a\equiv x\pmod {\ell^{k_\ell}}
                       \qquad(a\in\mathbb Z,\ \ell\in S).
```

All these congruences hold in the valuation rings of the chosen completions of a single splitting field for each source. For all sufficiently large source degrees every mixed parameter $`xy^a`$, $`a\ne0`$, separates all native binary words. The two inputs $`x,y`$ have exactly the same native binary collision partition at every width. At the chosen places, reducing the raw value of any word at the product gives exactly its value at $`x`$, even when the word and the power $`a`$ are selected adaptively. [Binary separation for monomials supported on different reciprocal pairs](every-mixed-product-of-two-lehmer-conjugates-separates-binary-words.md#which-products-of-arbitrarily-many-conjugates-have-a-collision)

## A Salem source with an assigned local quadratic factor

Use $`f(T)=T^3-T-1`$, $`f^*(T)=1-T^2-T^3`$ and $`B_n(T)=T^nf(T)-f^*(T)`$. The real root $`\theta>1`$ of $`f`$ is the plastic number. Its other two roots are nonreal of modulus $`\theta^{-1/2}<1`$. At the index seven,

```math
 B_7(T)=(T-1)^3(T+1)\Phi_3(T)\Phi_5(T).
```

Choose $`n=7+M`$ with $`v_\ell(M)=s_\ell=2k_\ell+3+r_\ell`$ and $`r_\ell=v_\ell(30)`$ for each $`\ell\in S`$. These choices allow arbitrarily large $`n`$. The constant, linear and quadratic coefficients of $`B_n(1+U)/U`$ are

```math
 -M,\qquad -(n+2)M/2,\qquad -(n^3-9n^2-10n-12)/6.
```

The quadratic coefficient equals $`30`$ at $`n=7`$ and differs from it by a multiple of $`\ell^{s_\ell-v_\ell(6)}`$. The first Newton polygon edge runs from $`(0,s_\ell)`$ to $`(2,r_\ell)`$. The linear coefficient has valuation at least $`s_\ell-1`$, strictly above this edge, and the line through the edge has negative height at every subsequent integer. Thus precisely two roots $`y`$ of $`B_n`$ have

```math
                    v_\ell(y-1)=(s_\ell-r_\ell)/2=k_\ell+3/2,
```

with $`v_\ell(\ell)=1`$. The two roots are reciprocal by anti-reciprocity. They are distinct and nontorsion since the valuation of $`\zeta-1`$ at a nontrivial root of unity is at most one. The half-integral valuation and Galois invariance of the pair show that they constitute an irreducible quadratic factor over $`\mathbb Q_\ell`$.

## The unique noncyclotomic factor

On $`|T|=1`$, the function $`T^nf(T)/f^*(T)`$ has absolute value one. Its continuous argument at $`T=e^{it}`$ has derivative $`n+O_f(1)`$, since both fixed polynomials are nonvanishing on the unit circle. The winding number is $`n+2-1=n+1`$ by the argument principle. Thus for large $`n`$, there are exactly $`n+1`$ distinct unit roots of $`B_n`$. The remaining two roots of this degree-$`n+3`$ polynomial are a real reciprocal pair $`\lambda_n,\lambda_n^{-1}`$ with $`\lambda_n\to\theta`$. Indeed $`B_n(T)/T^n\to f(T)`$ on compact subintervals of $`(1,\infty)`$, and the simple root $`\theta`$ gives the sign change.

Both off-circle roots belong to the same irreducible factor. A factor containing $`\lambda_n^{-1}`$ alone among the off-circle roots would have constant term of absolute value below one, contradicting integrality. Every remaining irreducible factor is cyclotomic by Kronecker's theorem. The numbers $`\lambda_n`$ are distinct because a common real root greater than one for two distinct indices would be a common root of the coprime polynomials $`f,f^*`$. All conjugates are bounded and their degrees tend to infinity by finiteness of the coefficient possibilities at bounded degree. For large $`n`$, $`\lambda_n`$ is therefore a Salem number of unbounded degree and uniformly bounded Mahler measure.

Each of the distinguished local roots belongs to this one Salem factor by nontorsion. Fix an abstract conjugate $`y`$ and choose a place of the splitting field over each $`\ell`$ sending $`y`$ to one of those roots. This is possible independently by transitivity on the roots. Every conjugate $`x`$ outside the reciprocal pair of $`y`$ is a unit at all these places. The congruences follow, and the bounded-measure, growing-degree mixed-product theorem applies. For a single fixed prime, taking $`M=\ell^{2k+3+r_\ell}`$ achieves precision $`k\ge\tfrac12\log_\ell d-O(1)`$ with $`d\le n+3`$ the true Salem degree.

## The proportion of conjugates hidden at one place

For any nontorsion algebraic unit with monic irreducible polynomial $`P`$, degree $`d`$ and $`H=\log M(P)`$, count the roots of $`P`$ in a single completion with $`v_\ell(y-1)\ge k`$. Call this number $`s`$. The roots are integral, so factoring $`P(1)`$ and its nonzero discriminant gives

```math
 s k\log\ell\le\log|P(1)|,\qquad
 s(s-1)k\log\ell\le\log|\mathop{\mathrm{disc}} P|
 \le d\log d+(2d-2)H.
```

The final inequality is the Vandermonde determinant bound obtained by dividing each row by $`\max(1,|y|)^{d-1}`$ and applying Hadamard's inequality. At bounded $`H`$, the proportion of hidden conjugates is $`O(1/d+\sqrt{\log d/(dk\log\ell)})`$. The construction concerns selected places. Averaging over all embeddings can distinguish the two parameters already at the single digit polynomial $`T`$. The sources approach the plastic number, so the construction tests the proposed local criterion at a positive native growth rate.
