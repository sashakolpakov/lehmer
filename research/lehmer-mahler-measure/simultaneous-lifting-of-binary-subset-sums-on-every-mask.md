# Simultaneous lifting of binary subset sums on every mask

Fix $`C>0`$ and $`N=\lceil C\log p\rceil`$. Take a sufficiently small fixed $`\delta>0`$ in terms of $`C`$. At every sufficiently large prime, assign a monic irreducible reciprocal polynomial $`Q_x`$ to each $`x\in\mathbb F_p^\times`$ of order at least $`(\log_2 p)^2`$ for which the largest atom of the binary word sum is at least $`p^{-\delta}`$. Choose the marked polynomials from the scalar lifting theorem. They satisfy $`Q_x(x)=0`$ modulo $`p`$. Their roots are nontorsion algebraic units, and their small Mahler measures give reciprocity by Smyth's theorem. Make this choice once per multiplier. [Scalar lifting theorem](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

Choose any nonempty subset $`U`$ of these multipliers and any subset $`J\subseteq\{0,\ldots,N-1\}`$ of positions. Write $`m=|J|`$, $`D=\mathop{\mathrm{lcm}}_{x\in U}Q_x`$, and consider all words $`F=\sum_{j\in J}b_jT^j`$ with binary digits. Set $`w=(\log 2)/(8\delta)`$ and $`E(w)=K(1+w)e^{-2w}`$ with the absolute constant from the scalar theorem.

**For each prescribed tuple $`(F(x))_{x\in U}`$, there are at most $`\exp(mE(w))`$ possible remainders of $`F`$ modulo $`D`$ over the integers.** Each such remainder in turn determines the entire tuple. The bound applies simultaneously to all choices of positions and multipliers. Its exponent uses only the number of selected positions. Moreover every signed return on at most $`e^{2w}`$ positions vanishes on all of $`U`$ exactly when it is divisible by $`D`$.

## One projection for the whole tuple

Use the Euclidean lattice $`L_{J,U}=\{(a_j)\in\mathbb Z^J:\sum_{j\in J}a_jx^j=0\text{ for all }x\in U\}`$. It has full rank since it contains $`p\mathbb Z^J`$. Take its rational low subspace $`V`$ at the slope cutoff $`w`$ of the scalar proof. For each $`x\in U`$, insert zeros at positions outside $`J`$ to map this lattice isometrically into the scalar congruence lattice of length $`N`$, then pad with zeros up to the plateau width chosen for $`x`$. Both maps preserve the low subspace by the contraction and covolume argument. At that plateau every low polynomial is divisible by $`Q_x`$ over the rationals. Intersecting these divisibility conditions gives $`V\subseteq(D)`$ in coefficient space. Monicity makes the same divisibility integral on integer polynomials. [Functoriality and the plateau polynomial](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#following-the-congruence-lattice-as-the-word-grows)

Project $`L_{J,U}`$ orthogonally off $`V`$. After scaling by $`e^{-w}`$, every nonzero sublattice of the projected lattice has determinant greater than one. In a specified tuple fiber the projected words occupy one lattice translate in a ball of radius $`\sqrt m/2`$ about the projected cube center. The same Gaussian calculation as for one multiplier bounds their number by $`e^{mE(w)}`$, since the projected rank is at most $`m`$. Equal projections give equal remainders modulo $`D`$. A signed return of weight at most $`e^{2w}`$ must project to zero since every nonzero projected lattice vector has length greater than $`e^w`$. The reverse implications follow from $`Q_x(x)=0`$. [Gaussian bound for projected words](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#how-many-algebraic-values-can-share-a-modular-sum) · [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

## When several multipliers distinguish a word

For the mask of all $`N`$ positions, put $`d=\deg D`$ and $`H=\log M(D)`$. If $`m_N(U)`$ is the largest joint atom under independent fair bits, then
```math
 -\frac{\log m_N(U)}{N}
 \ge \max\!\left\{\frac{\min(d,N)}{N}\log 2,\ I(H)\right\}-E(w),
 \qquad
 I(H)=v\,\mathop{\mathrm{arctanh}}(v)-H,\quad v=\sqrt{1-e^{-2H}}.
```
Indeed the first $`\min(d,N)`$ powers are rationally independent in the quotient by $`D`$. Fixing all later digits bounds each atom of the remainder by $`2^{-\min(d,N)}`$. The native largest-atom bound for an arbitrary monic unit polynomial gives the other term. Multiply the smaller of these two atom bounds by the list size proved above. Here $`H`$ is the sum of the logarithmic Mahler measures of the distinct assigned factors. When their degrees sum to at least $`N`$, the tuple takes at least $`2^N e^{-NE(w)}`$ distinct values. [Native largest-atom bound](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For any mask, reciprocity implies that $`D`$ vanishes modulo $`p`$ at all the inverse multipliers too. Thus a prescribed tuple determines the inverse-evaluation tuple up to at most $`e^{mE(w)}`$ possibilities. This also holds in the reverse direction. Reflect $`J`$ in $`N-1`$ and send $`F`$ to $`T^{N-1}F(T^{-1})`$, which exchanges the two tuples up to fixed invertible scalings.

At a single multiplier the same polynomial controls every shorter word length and every selection of its positions. For a concrete consequence, fix $`R\ge1`$ and put $`d_x=\deg Q_x`$. Within any interval of the original window having exponent width at most $`R d_x`$, two distinct binary words of the same modular value differ in at least $`c_{C,R}/\delta`$ positions for small fixed $`\delta`$. Indeed a difference of weight at most $`e^{2w}`$ is an integral relation at the assigned root. The native arity bound gives it weight at least $`c_R/\log M(Q_x)`$, and the scalar theorem gives $`\log M(Q_x)=O_C(\delta)`$. A heavier difference also satisfies the claim since $`e^{2w}\gg 1/\delta`$. [Arity bound for relations within a multiple of the degree](how-many-signs-a-relation-of-bounded-relative-width-must-use.md)

A single nontorsion factor of very small positive measure is still compatible with these bounds. The required uniform positive rate for one multiplier remains open.
