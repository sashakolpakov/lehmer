# The half-eigenspace of the binary subset-sum link

Let $`p`$ be an odd prime, $`x\in\mathbb F_p^\times`$, and put $`A=A_n(p,x)=\{\sum_{j<n}b_jx^j:b_j\in\{0,1\}\}`$. The weighted triangle link on the directions $`(A-A)\setminus\{0\}`$ has normalized Laplacian gap at least $`1/2`$ whenever $`|A|\ge3`$. Its exact eigenspace at $`1/2`$ is computable from an integer matrix. For each vector $`u\in\{-2,-1,0,1,2\}^n`$ with $`\sum_j u_jx^j=0\bmod p`$ include the row $`u`$ in $`R`$. Then

```math
       \dim\ker(\Delta_{\rm link}-I/2)=n-\mathrm{rank}_{\mathbb Q}R .
```

A particular modular labelling of this eigenspace gives an equivalence to Lehmer's conjecture. Choose any integer representatives $`v_j`$ of $`x^j\bmod p`$. Call a vector $`w`$ a lift if

```math
            w\in\mathbb Z^n,\qquad Rw=0,\qquad w\equiv v\pmod p .        \tag{1}
```

**Lehmer's conjecture holds if and only if there is a fixed $`C>0`$ such that (1) has no solution** for $`n=\lceil C\log p\rceil`$, every sufficiently large prime, and every multiplier of order at least $`(\log_2 p)^2`$. Natural logarithms are used except where indicated. The equivalence persists if a density-zero set of primes may be discarded. No estimate for how far an eigenvalue lies above $`1/2`$ occurs in this test. Ruling out (1) at one fixed logarithmic length remains open.

The original steps in the subset-sum graph are translations by $`x^j`$. Adding just the triangles on those steps gives an empty link for most multipliers. The link here fills the triangles of the actual subset-sum support with their multiplicities. Its vertices are translations of affine word length $`O(n)`$ since a binary sum can be written by Horner's rule using one dilation per site, at most one translation per site, and the inverse of the accumulated dilation. [Żuk's criterion](https://doi.org/10.1007/s00039-003-0425-8). [The link on the original power steps](zuks-link-for-geometric-generators-in-a-prime-field.md). [Affine displacement at logarithmic length](the-relative-kazhdan-constant-of-translation-and-one-dilation.md).

## The link and its threshold eigenspace

The construction works for any finite $`A`$ in an odd prime field with $`m=|A|\ge3`$. Choose an ordered triple of distinct elements $`(a,b,c)`$ uniformly and a uniform sign $`\varepsilon=\pm1`$. Give the directed edge from $`\varepsilon(a-b)`$ to $`\varepsilon(c-b)`$ its resulting probability. Its marginals supply the stationary vertex measure. This is a symmetric, triangle-compatible weighting. The sign reflects every triangle as well as translating it. For the binary support the reflection is automatic because $`A=\sum_{j<n}x^j-A`$.

Before identifying equal directions, take as vertices the $`m(m-1)`$ ordered pairs $`(b,a)`$ with $`a\ne b`$. From a pair, keep either endpoint with equal probability and replace the other uniformly by a point outside that pair. The map $`(b,a)\mapsto a-b`$ preserves the indicated vertex and edge laws. Thus the normalized adjacency on directions is the compression of this walk to the functions of the difference alone. The pair graph is connected for $`m\ge3`$.

For a pair function $`F`$ write its row and column sums at label $`i`$ as $`r_i,c_i`$. The pair walk gives $`(r_b+c_a-2F(b,a))/(2(m-2))`$ at $`(b,a)`$. Its eigenvalues on constants, functions $`g(a)-g(b)`$, functions $`g(a)+g(b)`$, and functions with all row and column sums zero are respectively

```math
                 1,\qquad \tfrac12,\qquad
                  \frac{m-4}{2(m-2)},\qquad -\frac1{m-2}.
```

Use centered $`g`$ in the middle two spaces. They are orthogonal, and together with the constants span all sums of functions of the endpoints, whose orthogonal complement is exactly the last space. Thus every centered pair function has adjacency Rayleigh quotient at most $`1/2`$. It attains equality precisely when it is a difference $`g(a)-g(b)`$. After compression this requires the difference to depend only on $`a-b`$. This is exactly the Freiman condition on $`g:A\to\mathbb R`$, namely that $`g(a)+g(b)=g(c)+g(d)`$ whenever $`a+b=c+d`$. Constants give zero gradient. In particular the completed link has gap strictly above $`1/2`$ exactly when every real Freiman homomorphism on $`A`$ is constant.

For the binary cube normalize $`g(0)=0`$ and set $`w_j=g(x^j)`$. The increment from adding a previously unused bit at site $`j`$ is $`w_j`$ by the Freiman condition. Therefore $`g(\sum b_jx^j)=\sum b_jw_j`$. Conversely every row of $`R`$ is a coordinatewise difference of two sums of two binary words, since each digit is between $`-2`$ and $`2`$. Thus $`Rw=0`$ gives both well-definedness and the Freiman condition. This proves the dimension formula. An integer solution of (1) corresponds exactly to an integer-valued $`g`$ with $`g(a)\equiv a\bmod p`$ on $`A`$, and the resulting link function on differences reduces to the identity label on directions. This last congruence adds information to the real eigenspace dimension.

## Extracting a noncyclotomic root from an integral lift

Assume (1) holds. Write $`r_0=\lceil\log_2 p\rceil`$ and take $`n>2r_0+2`$. Pigeonholing the binary words on $`r_0+1`$ sites supplies a nonzero ternary polynomial $`Q`$ of degree at most $`r_0`$ vanishing at $`x\bmod p`$. Trim its initial power of $`X`$ and normalize the leading sign. Both endpoint coefficients are units. Every translate fitting inside the $`n`$ positions gives a row of $`R`$. Consequently the $`w_j`$ satisfy the $`Q`$ recurrence over the integers and extend by it to a bilateral integer sequence. Its monic minimal rational recurrence polynomial $`D`$ divides $`Q`$, has integer coefficients, nonzero constant term, and degree $`1\le r\le r_0`$. Indeed the sequence is nonzero since $`w_0\equiv1\bmod p`$. The first $`D`$ recurrence now gives the crucial congruence $`D(x)=0\bmod p`$.

Take an irreducible factor $`P`$ of $`D`$ vanishing at $`x`$ and a complex root $`\alpha`$ of $`P`$. It is an algebraic unit. If $`P=\Phi_k`$ were cyclotomic then $`q=\mathrm{ord}_p(x)`$ would divide $`k`$ and $`\varphi(q)\le\varphi(k)\le r_0`$. The lower bound $`\varphi(q)\gg q/\log\log(3q)`$ rules this out for sufficiently large $`p`$ when $`q\ge(\log_2p)^2`$.

Set $`m=n-r+1`$. Every ternary polynomial $`F`$ of degree less than $`m`$ vanishing at $`x\bmod p`$ has at least $`r`$ consecutive translates fitting inside the original window. The sequence formed by applying $`F`$ to the bilateral $`w`$ sequence obeys $`D`$ and has $`r`$ consecutive zeros, hence it vanishes everywhere. Therefore $`D\mid F`$. Every modular binary collision on these $`m`$ sites holds at $`\alpha`$, and so $`|A_m(\alpha)|\le |A_m(p,x)|\le p`$.

Breuillard and Varjú's uniform lower bound for the growth rate of binary subset sums implies, with an absolute $`b>0`$,

```math
              b\,m\min(\log 2,\log M(P))\le\log p.                    \tag{2}
```

The bound applies to each finite length because the logarithm of the support size is subadditive. Passing between sign digits and binary digits is an affine bijection of the supports. In particular a uniform lower bound on $`\log M(P)`$ for nontorsion units contradicts (2) when $`C`$ is sufficiently large. [Breuillard and Varjú, Theorem 1](https://arxiv.org/pdf/1810.13363#page=1). [A proof via dissociated powers](periodic-dissociated-powers-and-the-mahler-gap.md).

## Producing the threshold eigenfunction from small measure

If Lehmer fails, for every fixed $`C`$ choose a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ with $`CH<1`$, where $`H=\log M(\alpha)`$. Let $`x`$ be a root of its minimal polynomial modulo $`p`$. Each quinary row polynomial $`F`$ satisfies $`F(\alpha)=0`$ at length $`n=\lceil C\log p\rceil`$ for all sufficiently large such primes. Otherwise the nonzero integer norm of $`F(\alpha)`$ would be divisible by $`p`$ while having magnitude at most $`(2n)^d e^{(n-1)H}<p`$. Choose an integer linear functional on the power basis of $`\mathbb Z[\alpha]`$ by sending $`\alpha^i`$ to any integer representative of $`x^i`$ for $`0\le i<d`$. On all powers its reduction is evaluation at $`x`$. Applying the functional to the first $`n`$ powers gives (1). Splitting primes have positive density and discarding reductions of order less than $`(\log_2p)^2`$ removes density zero, by the power-resultant bound. This gives the other implication with the stated prime quantifiers. [Order estimate](the-relative-kazhdan-constant-of-translation-and-one-dilation.md#uniform-control-when-the-multiplier-varies).

## A cutoff for the degree-ten Lehmer example

For any **fixed** Salem number $`1<\beta<2^{1/3}`$ of degree $`d`$, the first $`n`$ at which the marked direction labelling has no integral lift is

```math
             \frac{\log p-(d-2)\log\log p}{\log\beta}+O_\beta(1) .      \tag{3}
```

This holds at every sufficiently large prime admitting a root $`x`$ of the minimal polynomial $`P`$, uniformly over those roots. Formula (3) is also the first length at which the link gap is **strictly greater than $`1/2`$**, counting lengths with $`|A|\ge3`$. In particular the correction term for Lehmer's degree-ten polynomial is $`-8\log\log p`$ in the numerator.

Indeed the norm of any nonzero quinary word at $`\beta`$ is bounded by $`C_\beta\beta^n n^{d-2}`$. Use a geometric sum at each of the expanding and contracting places and a bound of $`2n`$ at every unit-circle conjugate. While this quantity is less than $`p`$, all modular return rows vanish at $`\beta`$ and the power-basis construction gives a marked half-mode. In the other direction choose once and for all a ternary nonzero multiple $`Q`$ of $`P`$ with nonzero endpoints, of degree $`k`$. Such a multiple exists by the native upper count for binary words since $`\beta<2`$. For sufficiently large primes none of the other distinct irreducible factors of $`Q`$ can vanish at a root of $`P`$ modulo $`p`$, by their nonzero resultants with $`P`$. Any integral lift for $`n>2k`$ therefore yields a minimal recurrence divisible by $`P`$. The preceding shift argument bounds the native binary support on $`n-k`$ sites by $`p`$. The matching lower bound $`|A_{n-k}(\beta)|\gg_\beta \beta^{n-k}(n-k)^{d-2}`$ gives (3). Liftability is monotone under restriction to fewer bits.

For the assertion about the ordinary link, the native binary supports have bounded doubling. The same embedding box bounds the doubled support by $`O_\beta(\beta^n n^{d-2})`$, and the binary support has a matching lower bound. Consequently a finite family of native quinary word polynomials has gcd exactly $`P`$. Take $`n`$ larger than all their widths plus $`k`$. If the link has a real half-mode, the integer row matrix has a nonzero rational kernel vector. Extend it by the fixed ternary recurrence $`Q`$. Its minimal rational recurrence divides every polynomial in the finite family, since the shifted relations hold at $`k`$ consecutive positions and thus everywhere. Irreducibility now makes the minimal recurrence $`P`$, so the same bound on native binary support applies. Strictness persists on adding more sites because the two overlapping windows of the original length force all slope coordinates to vanish. [Gcd of quinary relations from bounded doubling](bounded-binary-doubling-recovers-every-native-quinary-relation.md). [Native Salem support estimate](how-many-binary-subset-sums-does-a-small-salem-number-have.md).

## A gcd test and the unconditional length bound

Let $`G_m`$ be the primitive rational gcd of all the quinary return polynomials of degree less than $`m`$, taking $`G_m=0`$ for the empty nonzero family. Then

```math
 \text{a marked lift at length }2m
 \quad\Longrightarrow\quad G_m(x)=0\bmod p
 \quad\Longrightarrow\quad \text{a marked lift at length }m.           \tag{4}
```

For the first implication, the rational span of all monomial shifts of the return polynomials that fit in $`2m`$ positions contains $`G_m`$. To see this, divide out $`G_m`$ and take two coprime rational linear combinations of the cofactors with the largest cofactor degree $`h`$. Such a pair exists by avoiding the finitely many roots of the first combination when choosing the second. For $`h>0`$ Bézout's identity produces one as their combination using polynomial multipliers of degree at most $`h-1`$. The case $`h=0`$ is immediate. Multiplication by $`G_m`$ stays within the $`2m`$ positions. All the shifted boxed rows annihilate an integral lift, so $`G_m`$ annihilates its initial coordinates over the integers. Reduction gives the first implication. If $`G_m=0`$ it holds automatically.

For the other implication, in the absence of a nonzero row take $`w=v`$. Otherwise some irreducible factor $`P`$ of $`G_m`$ vanishes at $`x`$. Evaluating the finite list of formal powers at a root $`\alpha`$ of $`P`$ places it in the finitely generated free abelian group $`\sum_{i<m}\mathbb Z\alpha^i`$. Evaluation at $`x`$ is well defined on that group by Gauss's lemma. Lift this homomorphism into $`\mathbb F_p`$ to one into $`\mathbb Z`$ by choosing representatives on a basis. Every boxed return polynomial vanishes at $`\alpha`$, giving (1). In the automaton below, taking the gcd over its generating rows as polynomials gives exactly $`G_m`$.

At every sufficiently large prime and **all** multipliers of the specified high order the marked half-mode is already absent unconditionally once

```math
               n\ge K\log p\left(\frac{\log\log p}{\log\log\log p}\right)^3
```

for a sufficiently large absolute $`K`$. In (2) the degree is at most $`\lceil\log_2p\rceil`$, so this follows directly from Dobrowolski's lower bound for the Mahler measure. The remaining question is whether the factor multiplying $`\log p`$ can be replaced by an absolute constant. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401).

There is also an all-prime count at a genuinely logarithmic length. For every $`\epsilon>0`$ there is a fixed $`C_\epsilon`$ such that at $`n=\lceil C_\epsilon\log p\rceil`$ at most $`p^\epsilon`$ high-order multipliers admit a marked lift, at every sufficiently large prime. Indeed (2) yields a factor of degree at most $`r_0`$ and logarithmic measure at most $`1/[b(C_\epsilon-2)]`$ for large $`C_\epsilon`$. Dubickas and Konyagin bound the number of possibilities up to degree $`r_0`$ by $`\exp((1+o(1))r_0/[b(C_\epsilon-2)]+o(\log p))`$, with fixed small degrees harmless. Each polynomial provides at most $`r_0`$ multipliers. Taking $`C_\epsilon`$ sufficiently large gives the count. Eliminating the last possible multiplier requires additional input. [Dubickas and Konyagin, inequality (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4).

## Testing the marked mode by integer arithmetic

For the chosen integer column $`v`$ the vector $`z=Rv/p`$ is integral. Its class in $`\mathbb Z^{\#\mathrm{rows}(R)}/R\mathbb Z^n`$ is independent of the representatives and killed by $`p`$. It vanishes exactly when $`v-pb`$ solves (1) for some integer $`b`$. Equivalently the class of $`v\bmod p`$ belongs to the reduction of the **integral kernel** of $`R`$. Merely testing $`Rv=0\bmod p`$ always succeeds. Using the Smith form, it suffices to lift the equations modulo $`p^{e+1}`$ with the prescribed reduction modulo $`p`$, where $`e`$ is the largest $`p`$-adic valuation of a nonzero Smith invariant (use zero when the matrix vanishes). In Smith coordinates this forces the prescribed residue on every constrained coordinate to be zero, which is exactly integral liftability.

For rank $`s>0`$ the product of the nonzero Smith invariants divides every nonzero $`s`$-row minor. One such determinant has magnitude at most $`(2\sqrt s)^s`$ by Hadamard. In particular $`e=O_C(\log\log p)`$ at logarithmic length. Whenever $`(2\sqrt n)^n<p`$ the cokernel has no $`p`$-torsion and a marked lift exists for **every** multiplier. This includes $`n\le(2-\epsilon)\log p/\log\log p`$ for any fixed $`\epsilon>0`$ and all large primes. These bounds use the original quinary rows.

A smaller generating family gives the same integer row lattice. Use layers $`0,\ldots,n`$ with residues $`s\in\mathbb F_p`$, and from $`(j,s)`$ put edges to $`(j+1,s+a x^j)`$ for the five possible digits $`a`$. Retain vertices and edges on a path from $`(0,0)`$ to $`(n,0)`$. Choose an integer prefix digit vector $`P_v`$ to each retained vertex, completed with zeros to length $`n`$. Include the final prefix and every edge difference $`P_u+a e_j-P_v`$. There are at most $`5np+1`$ such rows. Appending the same legal suffix writes each difference as the difference of two full return rows. Conversely, summing these differences along any return path and adding the final prefix gives that return vector. This proves equality of the row lattices and computes (1) without forming a triangle matrix of size proportional to the number of triples.

For example $`(p,x,n)=(83,8,4)`$ has $`16`$ distinct binary sums, $`62`$ nonzero difference directions and full quinary rank. Its link crosses $`1/2`$ on a proper subset of the translations. At $`(23,5,3)`$ the integer vector $`(1,5,2)`$ produces a marked half-eigenfunction. Both multipliers are primitive roots. For Lehmer's polynomial at the root $`x=3`$ modulo $`163`$, the first failed integral lift and the first strict gap both occur at six sites. The slope dimensions for one through six sites are $`1,2,3,4,1,0`$. The finite examples and the dimension and integral-lift checks are reproduced by the [exact verifier](verify_binary_subset_sum_link_half_eigenspace.py).
