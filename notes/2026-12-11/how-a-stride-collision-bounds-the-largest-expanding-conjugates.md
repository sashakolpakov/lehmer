# How a stride collision bounds the largest expanding conjugates

For a nonzero algebraic number $`z`$, let $`K_n(z)`$ count the values of $`\sum_{j=0}^{n-1}b_j z^j`$ with $`b_j\in\{0,1\}`$. Concatenation gives $`K_{m+n}\le K_mK_n`$, so $`g(z)=\lim_n n^{-1}\ln K_n(z)=\inf_n n^{-1}\ln K_n(z)`$. Let $`L_D(z)`$ be the sum of the largest $`D`$ numbers $`\ln|\sigma(z)|`$ among conjugates outside the unit circle. If fewer than $`D`$ expand, sum over all of them. For every pair of positive integers $`t,\ell`$ put $`e_t=[\mathbb Q(z):\mathbb Q(z^t)]`$ and $`b=\log_2(\ell+1)`$. Then

```math
 g(z)\ \ge\ \min\!\left\{\frac{e_t}{t}\ln2,\frac{L_{t\ell}(z)}{b}\right\}.
                                                                         \tag{1}
```

The same bound holds with $`L_{t\ell}(z^{-1})`$ on the right. These are simultaneous bounds for every $`t,\ell`$. In particular if one width satisfies $`K_m(z)\lt2^{m/r}`$, then for every $`t/e_t\le r`$ and $`b\ge1`$,

```math
 \max\{L_{t(2^b-1)}(z),L_{t(2^b-1)}(z^{-1})\}
                     \le b\,g(z)\lt (b/r)\ln2.                         \tag{2}
```

## Divide the positions by their residues

The first $`e_t`$ powers of $`z`$ are linearly independent over $`\mathbb Q(z^t)`$, and $`e_t\le t`$. Among the positions below $`tn`$, choose arbitrary binary words in each of the first $`e_t`$ residue classes modulo $`t`$ and put zeros elsewhere. Independence distinguishes all $`K_n(z^t)^{e_t}`$ resulting sums. Consequently $`g(z^t)\le (t/e_t)g(z)`$. If $`g(z)\lt(e_t/t)\ln2`$, two distinct binary words of a common finite width agree at $`z^t`$. In the rest of the proof only this finite collision is needed.

## Use the collision to connect the two first-digit pieces

For all expanding conjugates take the real vector space with one real coordinate per real conjugate and one complex coordinate per conjugate pair. Write $`A`$ for componentwise multiplication by these conjugates and $`v`$ for the vector with every component equal to one. If there are no expanding conjugates the outward estimate is empty. In the product metric $`A^{-t}`$ contracts strictly. The compact set

```math
 F=\left\{\sum_{j\ge0}c_j A^{-tj}v:c_j\in\{0,1\}\right\}
   = A^{-t}F\ \cup\ (v+A^{-t}F)
```

contains both $`0`$ and $`v`$. Reverse the finite collision at its largest differing position by dividing the signed difference by that power of $`z^t`$. In every expanding embedding this gives two expressions in $`F`$ with different initial digits. Thus the two pieces intersect. Start from a closed ball $`B_0`$ centered at zero so large that the union of its two images lies inside it, and iterate the union of the two maps to form $`B_j`$. Each $`B_j`$ contains $`F`$. Its two images always meet at the intersection just obtained. Induction shows each $`B_j`$ is connected. Their nested intersection is $`F`$, since the diameters of images at depth $`j`$ shrink uniformly. Therefore $`F`$ is connected. For each $`\eta>0`$ an $`\eta`$-chain in $`F`$ joins $`0`$ to $`v`$, since otherwise the chain components would separate $`F`$. Linear interpolation gives a path between the same points in the $`\eta`$-neighborhood of $`F`$.

## Project the sum onto independent directions

Let $`E`$ be the compact attractor with every binary position allowed, so $`E=\sum_{i=0}^{t-1} A^{-i}F`$. Write $`\ell E`$ for the Minkowski sum of $`\ell`$ copies. In copy $`j`$, for $`0\le j\lt\ell`$, use $`A^{-tj}F\subset F`$ in each residue. Hence $`\ell E`$ contains the sum of the $`t\ell`$ sets $`A^{-i}F`$, $`0\le i\lt t\ell`$.

Select $`D\le t\ell`$ expanding conjugates of largest modulus, taking whole complex pairs except possibly at the cutoff. Project onto their real coordinates and both real coordinates of each whole complex pair. At an unmatched complex conjugate, project to one real component with a suitable phase. Denote the entire real projection by $`\Pi`$. The $`D`$ vectors $`\Pi A^{-i}v`$, $`0\le i\lt D`$, form a basis with this choice. Indeed the evaluation rows at the $`D`$ selected distinct inverse conjugates have nonzero Vandermonde determinant. Replacing each full pair of rows by its real and imaginary parts preserves independence. If the last row is complex, at least one of its real and imaginary parts completes the other real rows to a basis.

The compact set $`\Pi(\ell E)`$ covers the torus modulo the lattice on that basis. To see this, replace $`F`$ by the interpolated path in its $`\eta`$-neighborhood in the first $`D`$ summands. Project each path and extend it to the whole real line by translating by its endpoint vector on each unit time shift. In basis coordinates the sum map of the extended paths has form $`x\mapsto x+\psi(x)`$ with $`\psi`$ continuous, bounded and periodic. It is onto: for a target $`y`$ the map $`x\mapsto y-\psi(x)`$ maps the closed ball of radius $`\sup\|\psi\|`$ about $`y`$ into itself and has a Brouwer fixed point. Hence the sum over the unit parameter cube covers the torus. It lies within $`O_{z,t,\ell}(\eta)`$ of the image of $`\Pi(\ell E)`$. Letting $`\eta\downarrow0`$ proves the covering for the compact image itself. Thus $`\Pi(\ell E)`$ has positive $`D`$-dimensional Lebesgue measure, at least the fundamental volume of the basis lattice.

Decompose $`\ell E`$ into its $`n`$-digit prefixes plus translates of $`A^{-n}(\ell E)`$. Each prefix uses digits $`0,\ldots,\ell`$ and its number of possible vector values is at most $`K_n(z)^b`$. This follows from the [weighted-face inequality at one cap](how-a-compressed-prefix-controls-two-simultaneous-fourier-windows.md#increase-the-caps-on-the-observed-masks), applied after reversing the word if the powers run downwards. The projection of each tail fits a box of volume $`O_{z,t,\ell}(\exp[-nL_D(z)])`$, since multiplication by an inverse conjugate shrinks that coordinate by its modulus even if a complex component rotates. A full complex coordinate contributes two side lengths. The positive volume just proved gives $`b\,g(z)\ge L_D(z)`$ upon taking logarithms, dividing by $`n`$ and letting $`n\to\infty`$. Take $`D`$ to be the smaller of $`t\ell`$ and the number of expanding conjugates. This proves (1). Reversing the digits gives $`K_n(z^{-1})=K_n(z)`$ and $`e_t(z^{-1})=e_t(z)`$, so it also proves the inward bound.

## How many directions a contributor requires

For a nontorsion algebraic unit let $`H=\ln M(z)`$. Both the outward and inward logarithms sum to $`H`$. Suppose $`g(z)\lt u`$ and choose $`t`$ with $`tu\le e_t\ln2`$. For each positive integer $`b`$ with $`bu\le H`$, each side has strictly more than

```math
                         t(2^b-1)\,H/(bu)                              \tag{3}
```

conjugates on it. In fact the top $`t(2^b-1)`$ logarithms have sum strictly less than $`bu`$, so more conjugates must occur. Their mean over that initial segment is at least the mean over the whole side, proving (3).

For the [signed square test](quadratic-residues-among-slow-binary-multipliers.md), $`u=(\ln2)/4`$ and each contributing unit $`z`$ is a square in its own field. Take $`t=4`$. If $`M(z)\ge2^{1/4}`$, (3) forces at least five expanding and five contracting conjugates. A contributor with at most four on either side must therefore have $`M(z)\lt 2^{1/4}`$. Its square root in the same field then has measure below $`2^{1/8}`$, since both generate the same field. Any larger $`t`$ with $`t/e_t\le4`$ gives the corresponding stronger count by (3). Conjugates on the unit circle do not enter these counts. The estimate allows contributors with log measure spread over more directions.

More generally, if at most $`t`$ conjugates lie on either the expanding side or the contracting side and $`tH\le e_t\ln2`$, (1) at $`\ell=1`$ gives $`g(z)=H`$. The reverse inequality follows by counting binary sums in the conjugate lattice box with side lengths $`O_z(n\max(1,|\sigma(z)|^n))`$. In particular among nontorsion units square in their own field with at most four conjugates on one side, the criterion for a strict deficit at some width of the signed test is exactly $`M(z)\lt2^{1/4}`$.
