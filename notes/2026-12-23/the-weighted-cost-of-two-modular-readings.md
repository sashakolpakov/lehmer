# The weighted cost of two modular readings

## An arbitrary multiplier and an arbitrary dilate

Let $p$ be an $n$-bit prime, let $x$ have order at least $n$ modulo $p$ and take any $y\ne0$ modulo $p$. Put

~~~math
       A_v=\sum_{j\lt v}\{0,x^j\},\qquad A=A_n,\qquad
       S=\ln|A|,\quad s=S/n,\quad \ell=\ln(1/s),\quad
       Z=2S-\ln|A_{2n}|.
~~~

All lists start at zero. Use the integer kernels on polynomials in $v$ coefficient positions,

~~~math
  \Lambda_v=\{f:f(x)=0\bmod p\},\qquad
  \Lambda_{v,y}=\{(f,g):f(x)+yg(x)=0\bmod p\}.
~~~

Let $M$ be the greatest-rank minimizer of $\ln\det M+uk$ in $`\Lambda_n`$, with $`k=n-\mathrm{rank}\,M`$ and $u=\ln\sqrt2$. Let $G$ be the primitive polynomial gcd of its rows with positive leading coefficient and put $X=S-n\ln M(G)$, where $M(G)$ denotes Mahler measure. Assume $s$ sufficiently small. The [modular lift (1), (5)–(7)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) gives

~~~math
         1\le k,\qquad k\ell\ll X,\qquad 0\lt X\ll Z .
~~~

The polynomial $G$ is monic with unit constant term and $G(x)=0\bmod p$. No cyclotomic factor of $G$ vanishes at $x$ modulo $p$.

For either kernel take the greatest-rank minimizer of the [weighted cost](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant)

~~~math
         \mathcal H_a(R)+u(a-\mathrm{rank}\,R),\qquad a=v\text{ or }2v,
~~~

writing $`R_v,R_{v,y}`$ for the optimizers and $C(v),C(v,y)$ for the costs. Then

~~~math
 \boxed{\begin{aligned}
        C(n)&= S+O(X/\ell),
        \\ C(n,y)&=\ln|A+yA|+O(X/\ell).
 \end{aligned}}                                                        \tag{1}
~~~

No minimizing property of $x$ is assumed. The same $y$ is used at all widths. At every $n\le v\le n+2k+2$ both optimizers are saturated in their full ambient integer groups. Their codimensions are at most $k,2k$ respectively, and the primitive gcd $`F_v`$ of the scalar optimizer, normalized to be monic, satisfies

~~~math
            F_v\mid G,\qquad F_v(x)=0\bmod p.                          \tag{2}
~~~

Thus every factor of $`F_v`$ vanishing at $x$ is noncyclotomic. There exists $m\in[n,n+2k]$ with equal pair codimensions at $m,m+1$, and

~~~math
                     C(m,y)\le C(n,y)+O(k).                            \tag{3}
~~~

## Applying the formula for all images

For a polynomial $Q$ write $`T_Q(v)`$ for the fitting integer multiples of $Q$. We have $`M\subseteq T_G(n)\subseteq\Lambda_n`$. Thus $M$ is also the greatest-rank ordinary optimizer in $`T_G(n)`$. Its gcd is still $G$. The binary log count $`S_G`$ of remainders modulo $G$ at width $n$ satisfies

~~~math
                  S\le S_G\le n\ln M(G)+O(X)
~~~

by the [zonotope bound at the lift (7)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree). In particular $`S_G/n\ll s`$ and the excess for this integral recurrence is $O(X)$.

At width $2n$ use $G(T^2)$ and interleave the two lists. Its kernel is exactly the direct sum of two $`T_G(n)`$, and its ordinary optimizer is $M\oplus M$. Indeed intersect any trial with the first block and project to the second. The ranks add and the product of the two covolumes is at most the original covolume by orthogonal projection. The direct sum realizes the lower bound and has greatest possible optimal rank. Its gcd is $G(T^2)$, with the same log measure as $G$ by angular averaging. The log support and excess double, and the codimension is $2k$.

The scalar and pair modular kernels contain the respective ordinary optimizers. Their weighted optimizers contain these as well. In fact adjoining the ordinary optimizer to any trial cannot increase the ordinary cost by determinant submodularity and optimality on the intersection. The correction $`\mathcal H_a(R)-\ln\det R`$ is nonnegative and nonincreasing under inclusion by [formula (3)](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant). Use greatest rank in ties. The [common metric formula (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) therefore applies on the restricted families between the ordinary optimizers and their modular kernels. On these families the weighted cost differs from the log absolute minor sum by $O(k)$ by [comparison (4)](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant). The total error is $O(k+s^{1/48}X)=O(X/\ell)$, proving (1).

## Saturation and the marked factor

The [weighted submodularity proof (5)](a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion) works for either modular kernel. Each optimizer is saturated **in that kernel** since any finite-index enlargement in the same span strictly lowers the cost. The greatest-rank choice is unique and contains every translate of a shorter optimizer in its coordinate window. Indeed intersect with that window and use the sum as trial for the longer kernel. A padded zero coordinate has fixed cost $u+1/2$, and multiplying both lists by the same power of $x$ preserves the kernel condition.

By (1) and padding, both costs are $`O(S+k+1)<\ln p`$ throughout the range in (2). Any failure of saturation in the ambient integer lattice would therefore be impossible. The saturation in the full group, intersected with the modular kernel, equals the optimizer. Hence its index over the optimizer is either one or $p$. Index $p$ would imply log covolume at least $\ln p$, because every integral lattice has covolume at least one and the weighted cost dominates the log covolume.

The ordinary $M$ is active at the last site, since otherwise shifting it forward gives another greatest-rank optimizer by translation, contradicting uniqueness. Indeed a nonzero finite-dimensional row space cannot equal its shift without truncation. Thus both codimensions are nonincreasing from $n$ on. Padding embeds the preceding optimizer, and shifted copies of $M$ supply one independent last coordinate per channel. The pair codimension starts at most $2k$, so a consecutive equality occurs as claimed. Padding costs at most $1+2u$ per added pair, proving (3).

Finally $`F_v\mid G`$ by inclusion of $M$. To prove vanishing, form the lattice $`L_h`$ generated by the translates $`T^j R_v`$ for $0\le j\le h$, in width $v+h$. The argument for [all shifts of the gcd (8)](a-submodular-formula-for-all-alphabets.md#all-shifts-of-the-gcd-at-the-original-width) gives some $`0\le h\le v-\mathrm{rank}\,R_v-\deg F_v\le k`$ for which its rational span is the span of $`T_{F_v}(v+h)`$. Indeed after division by $`F_v`$ the row space has gcd one and an active top coefficient. Each step increases its dimension by at least two until the entire divided polynomial space is reached, since growth by one already forces consecutive shifts of a single polynomial, which must then be constant.

Each such extension raises the weighted cost by at most $C(v)-C(v-1)\le u+1/2$. To see this, in submodularity for $`L_{j-1}`$ and $`T^j R_v`$ the intersection lies in a translated $(v-1)$-site kernel. Its cost is at least $C(v-1)$ plus the cost of $j+1$ padded zeros, canceling the padding of both inputs. The upper bound on the cost difference follows by padding alone. Thus $`\ln\det L_h\le C(v)+O(k)<\ln p`$. If $`F_v(x)\ne0\bmod p`$, evaluation on $`T_{F_v}(v+h)`$ maps onto the whole prime group, whereas $`L_h`$ maps to zero. Its index in this lattice of the same rank would be at least $p$, contradicting the determinant bound. This proves (2).
