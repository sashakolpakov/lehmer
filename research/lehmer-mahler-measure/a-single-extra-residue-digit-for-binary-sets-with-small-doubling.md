# One extra residue digit detects integral lifts for sets of small doubling

Let $`A`$ be a nonempty subset of $`\mathbb F_p`$ with doubling constant $`K=|A+A|/|A|`$. A **marked lift** to $`\mathbb Z/p^a`$ is a map $`h:A\to\mathbb Z/p^a`$ reducing to the identity modulo $`p`$ and preserving every equality $`a_1+a_2=a_3+a_4`$ in $`A`$. An integral marked lift takes values in $`\mathbb Z`$ and satisfies the same conditions.

There is an absolute constant $`C`$ such that, for every $`a\ge2`$,

```math
             CK^4\log^2(2K)\lt(a-1)\log p
             \quad\Longrightarrow\quad
             \bigl(A\text{ lifts modulo }p^a\bigr)
             \quad\Longleftrightarrow\quad
             \bigl(A\text{ lifts integrally}\bigr).                    \qquad (1)
```

In particular, for any family with bounded doubling one extra digit suffices at all sufficiently large primes. An example with a lift modulo $`p^2`$ and no integral lift would require $`K\gg(\log p/(\log\log p)^2)^{1/4}`$ as $`p\to\infty`$.

## Coordinates for the lift

Only the forward implication needs proof. Put $`B=h(A)`$. Reduction maps $`B`$ and $`B+B`$ bijectively onto $`A`$ and $`A+A`$. Indeed, equal residues of pair sums give equal sums upstairs by the lifting assumption. Thus $`B`$ also has doubling $`K`$.

The abelian Freiman theorem of Green and Ruzsa places $`B`$ in a translate of a proper coset progression with subgroup $`J`$, rank $`r\le C_0K^4\log(2K)`$, and size at most $`f(K)|B|`$, where $`\log f(K)\le C_0K^4\log^2(2K)`$. Write the progression coordinates as $`0\le u_i<L_i`$. Properness gives size $`|J|\prod_i L_i`$ and a unique coordinate vector in the quotient by $`J`$. [Green and Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2).

Take $`C`$ large enough that $`f(K)|B|<p^a`$ in (1), using $`|B|\le p`$. The subgroup is proper, of order $`p^b`$ for $`0\le b<a`$. Every proper subgroup of $`\mathbb Z/p^a`$ reduces to zero modulo $`p`$. Quotienting by $`J`$ therefore retains the marking. The quotient is $`\mathbb Z/p^{a-b}`$ with its usual reduction modulo $`p`$. In this quotient the point over $`z\in A`$ has coordinates $`u(z)`$ and value $`g_0+\sum_i u_i(z)g_i`$ for some steps $`g_i`$.

For each four-point equality in $`A`$ form the integral row $`u(z_1)+u(z_2)-u(z_3)-u(z_4)`$. Write $`D`$ for the resulting matrix. Its step vector $`g`$ satisfies $`Dg=0\bmod p^{a-b}`$. Every entry in column $`i`$ has magnitude at most $`2L_i`$. For rank $`t>0`$, Hadamard's inequality on any nonzero $`t`$-minor, applied columnwise, bounds its magnitude by

```math
     (2\sqrt r)^r\prod_i L_i
         \le (2\sqrt r)^r f(K)|B|/p^b
         \lt p^{a-b}.                                                 \qquad (2)
```

Here $`\log((2\sqrt r)^r f(K))\le CK^4\log^2(2K)`$ after enlarging the absolute constant. The product of the nonzero Smith factors divides this minor, so each Smith factor has $`p`$-valuation less than $`a-b`$. In Smith coordinates the modular equation forces each constrained step to reduce to zero modulo $`p`$. Set these coordinates to zero over the integers and lift the remaining coordinates arbitrarily with their prescribed residues. Transforming back gives an integral $`g'`$ with $`Dg'=0`$ and $`g'\equiv g\bmod p`$. At rank zero every step can be lifted directly. Lift the constant $`g_0`$ as well. The resulting coordinate formula is an integral marked lift on $`A`$.

## All lengths for a fixed small Salem number

Take a Salem number $`1<\beta<2^{1/3}`$ of degree $`d`$ and any root $`x`$ of its minimal polynomial in $`\mathbb F_p`$. Let $`A_n(x)`$ be the binary sums on $`1,x,\ldots,x^{n-1}`$. The native counting estimate gives $`|A_n(x)|\asymp_\beta \min(p,\beta^n n^{d-2})`$. The same embedding box used for the native upper bound contains the sums with digits $`0,1,2`$ after its side lengths are doubled. Hence $`|2A_n(x)|\ll_\beta \min(p,\beta^n n^{d-2})`$, and the doubling constant is bounded uniformly in $`p,x,n`$. [Binary support counts, equations (1) and (6)](how-many-binary-subset-sums-does-a-small-salem-number-have.md).

For all sufficiently large $`p`$ depending on $`\beta`$, (1) therefore gives equality of the two lift tests at **every length**. A marked lift on $`A_n(x)`$, normalized to take zero to zero, is equivalent to a solution of the quinary return equations with the marked power residues. Thus the first failures modulo $`p^2`$ and over $`\mathbb Z`$ occur at exactly the same integer. This integer is $`(\log p-(d-2)\log\log p)/\log\beta+O_\beta(1)`$. The bounds depend on the fixed Salem number. [Quinary equations and the integral cutoff](the-half-eigenspace-of-the-binary-subset-sum-link.md).
