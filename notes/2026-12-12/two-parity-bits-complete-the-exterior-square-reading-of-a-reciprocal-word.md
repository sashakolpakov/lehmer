# Two parity bits complete the exterior-square reading of a reciprocal word

Let $`P\in\mathbb Z[T]`$ be monic, reciprocal and separable, of degree $`d`$, with unit constant term and roots in distinct reciprocal pairs. Write $`A`$ for its integral companion matrix, $`B=\bigwedge^2 A`$, and $`F(T)=\sum_{j<m}a_jT^j`$ for an ordinary binary word. At every width and in every degree, the matrix

```math
                           (B-I)F(B)\pmod2
```

determines at least $`d-2`$ of the $`d`$ parity coordinates of $`F\bmod P`$, in the sense of independent linear functions on $`\mathbb F_2[T]/(\bar P)`$. The bound is sharp for a degree-four Salem source. For $`m\ge d`$ and independent fair bits the native residue has $`d`$ uniform bits, and its conditional entropy given this matrix is at most two bits.

In characteristic zero the companion is diagonalizable. On the exterior square its eigenvalues are the unordered products of two differently indexed roots. The factor $`B-I`$ kills precisely the products of inverse pairs. The proposed reading therefore depends only on the binary evaluations at the mixed products in characteristic zero. Its reduction uses the integral matrix and can retain nilpotent data even when distinct evaluations coalesce in a residue field. [An individual mixed product with exactly ten persistent dyadic bits](how-many-residue-bits-a-lehmer-endpoint-determines-in-its-mixed-product.md)

## The forced divisor of the native reading

Reduce all matrices modulo two. Let $`C(T)`$ be the monic generator of the ideal of polynomials $`D(T)\in\mathbb F_2[T]`$ such that $`(B-I)D(B)=0`$. Equality of matrix readings is precisely congruence modulo $`C`$, and so the matrix reading determines the word modulo $`\gcd(C,\bar P)`$. The following explicit polynomial divides this gcd. In the second line $`\Phi_3=T^2+T+1`$.

```math
 G(T)=\begin{cases}
  \bar P/\gcd(\bar P,(T-1)^2), &\bar P(1)=0,
  \\ \bar P/\gcd(\bar P,\Phi_3), &\bar P(1)\ne0.
 \end{cases}
```

Work over an algebraic closure of $`\mathbb F_2`$. At every root $`z`$ of $`\bar P`$ of multiplicity $`t_z`$, the companion module has a single Jordan block $`V_z`$ of length $`t_z`$. Frobenius and reciprocity give $`t_z=t_{z^2}=t_{z^{-1}}`$. For distinct roots $`u,v`$, the exterior square contains $`V_u\otimes V_v`$, by wedging vectors from the two different primary summands. Restricting to an eigenline of $`V_u`$ tensored with $`V_v`$ gives a single Jordan block of length $`t_v`$ at $`uv`$.

If $`\bar P(1)=0`$, take $`u=1`$ and any $`v=z\ne1`$. The resulting block has length $`t_z`$ and $`B-I`$ is invertible there. At $`z=1`$, let $`w`$ be a nonzero eigenvector in $`V_1`$. The map $`v\mapsto w\wedge v`$ intertwines the companion action and its exterior square, and its kernel on $`V_1`$ is the eigenline. Thus its image contributes a block of length $`t_1-1`$ when $`t_1\ge2`$. Multiplication by $`B-I`$ costs at most one more power of $`T-1`$ in the annihilator. This gives the first line.

If $`\bar P(1)\ne0`$ and $`z^3\ne1`$, use $`u=z^{-1}`$ and $`v=z^2`$. They are distinct and their product is $`z`$, giving the full $`t_z`$ as before. At a primitive cubic root $`z`$ use instead the block $`V_u`$ at $`u=z^2`$. Wedging one of its eigenvectors with $`V_u`$ gives a scalar multiple of the quotient block by that eigenline. This has length $`t_z-1`$ at $`u^2=z`$ when $`t_z\ge2`$. Here $`B-I`$ is invertible. This gives the second line. The claimed divisibility descends to $`\mathbb F_2`$. Since $`\deg G\ge d-2`$, completing the residue modulo $`\bar P`$ requires at most two further parity coordinates.

The extra bits can be chosen as explicit parity checks on the original sites. If $`t_1>0`$, append the Hasse derivatives $`F^{[j]}(1)`$ for $`\max(0,t_1-2)\le j<t_1`$. Each is the parity of the sites $`i`$ whose binary expansion contains all the set bits of $`j`$, since its coefficient is $`\binom{i}{j}\bmod2`$. If one is absent and $`\Phi_3`$ occurs to multiplicity $`r\ge1`$, take $`F^{[r-1]}(\omega)`$, for a primitive cubic root $`\omega\in\mathbb F_4`$. This single field element gives two binary parities, and evaluation at the other cubic root is its Frobenius conjugate. The precise missing coefficients in the Taylor expansions have now been supplied. The Chinese remainder theorem reconstructs $`F\bmod\bar P`$.

## A Salem source losing exactly two parities

Take $`P=T^4-T^3-2T^2-T+1=T^2(s^2-s-4)`$ with $`s=T+T^{-1}`$. The trace polynomial has one root above two and one in $`(-2,2)`$. It is irreducible over $`\mathbb Q`$, and $`s^2-4`$ is negative at the second real embedding of its trace field, so the reciprocal lift has degree four and is a Salem polynomial.

Modulo two, $`\bar P=(T-1)^2\Phi_3`$. The companion has one size-two block at one and an eigenline at each primitive cubic root. At eigenvalue one the exterior square has just two eigenlines, from the exterior square of the size-two block and from wedging the cubic eigenlines with one another. Both are killed by $`B-I`$. At the two cubic roots there is a size-two block from wedging each eigenline with the original size-two block. Hence $`C=\Phi_3^2`$ and $`\gcd(\bar P,C)=\Phi_3`$, of degree two. Every class modulo $`\mathop{\mathrm{lcm}}(\bar P,C)`$ occurs uniformly under fair bits at width at least six. At those widths the conditional entropy of the native parity reading is exactly two bits.

The same loss persists at unbounded degree among Salem sources all of whose mixed products separate finite binary words. Use $`B_n(T)=T^n f(T)-f^*(T)`$ from the near-one construction, with $`v_2(n-7)=6`$. Its unique Salem factor has two distinct nontorsion dyadic roots reducing to one. For odd $`n`$, the derivative of $`\bar B_n`$ is $`T^{n-1}+T^2`$. At a repeated root one must have $`T^{n-3}=1`$ and therefore $`T^3\bar f+\bar f^*=(T+1)^6=0`$. The root one has multiplicity exactly four since $`\bar B_n\equiv\bar B_7\bmod (T-1)^8`$ and $`\bar B_7=(T-1)^4\bar\Phi_3\bar\Phi_5`$. The rational factors $`T-1,T+1`$ use two of these four copies. The remaining two are both in the Salem factor by the two nontorsion local roots. All its other roots modulo two are simple. Consequently the exterior square at one is a direct sum of eigenlines, from the exterior square of the single size-two block and from pairing the other reciprocal eigenlines. The filter $`B-I`$ kills all of them, while it preserves the full required primary block at each $`z\ne1`$. The recovered gcd is exactly $`\bar P/(T-1)^2`$ throughout this family of growing degrees. [Construction of the Salem factor and local pair](when-a-salem-mixed-product-agrees-with-one-input-at-several-local-places.md)

This result compares parity information in the native and mixed readings. A lower bound for the exponential growth rate of the native binary support uniform in $`P`$ remains open.

## Recovery at higher dyadic precision with a variable exponent

Suppose $`\bar P`$ has a root $`w`$ with $`w^3\ne1`$. For any $`k\ge1`$ take $`a`$ equal to the order of $`A`$ in $`\mathrm{GL}_d(\mathbb Z/2^k)`$. Define commuting integral matrices

```math
 X=A\otimes I,\qquad Y=I\otimes A,\qquad E=(X-Y)(XY-I).
```

The single matrix $`E F(XY^a)\bmod 2^k`$ determines the **entire** native reading $`F(A)\bmod 2^k`$. In characteristic zero $`E`$ retains only pairs of roots from distinct reciprocal pairs, so the reading depends only on the mixed values $`F(u v^a)`$. At the given modulus $`Y^a=I`$, and the reading becomes $`E(F(A)\otimes I)`$.

The integral map from $`\mathbb Z[T]/P`$ sending $`F`$ to $`E(F(A)\otimes I)`$ is injective after reduction modulo two. Indeed $`w,w^2`$ lie in distinct reciprocal classes. For each eigenvalue $`z`$ of $`A`$ select $`v\in\{w,w^2\}`$ outside $`\{z,z^{-1}\}`$. On $`V_z`$ tensored with an eigenline at $`v`$, the two factors of $`E`$ are invertible. Vanishing of the matrix therefore forces $`F`$ to annihilate the entire Jordan block $`V_z`$ at every $`z`$. A maximal minor of the map is odd, so it is also injective at every higher dyadic precision.

For nontorsion irreducible $`P`$ this residual-root hypothesis is automatic if $`H=\log M(P)<(\log2)/12`$. Otherwise $`\bar P`$ divides $`(T^3-1)^{2^j}`$ for $`j=\lceil\log_2 d\rceil`$. With $`N=3\cdot2^j\le6d`$, this gives $`A^N\equiv I\bmod2`$ and hence $`A^{2N}\equiv I\bmod4`$. The nonzero integer $`\det(A^{2N}-I)`$ is divisible by $`4^d`$, while the archimedean product over the conjugates gives absolute value at most $`2^d\exp(2NH)`$. This would force $`H\ge(\log2)/12`$.
