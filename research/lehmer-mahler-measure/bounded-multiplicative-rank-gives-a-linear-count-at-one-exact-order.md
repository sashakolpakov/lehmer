# Bounded multiplicative rank gives a linear count at one exact order

Fix $`t\ge1`$ and $`H_0>0`$. Let $`\Gamma`$ be any subgroup of $`\overline{\mathbb Q}^{\,\times}`$ of rank at most $`t`$ modulo roots of unity. It may contain every root of unity and all rational powers of its elements. Fix one reduction place above a rational prime $`p`$ and any finite cyclic subgroup of the residue field. Among its elements of a prescribed exact order $`r`$, at most
```math
                                 O_{t,H_0}(B)                            \tag{1}
```
are reductions of nontorsion algebraic units $`\beta\in\Gamma`$ of degree at most $`B`$ and logarithmic Mahler measure at most $`H_0`$. The group, order, place and prime may vary. All lifts in this statement are compared at the same place. Conjugates may be included when the collection of actual lifts used still satisfies the rank bound.

Let $`d_\beta=\min_{j\ge1}[\mathbb Q(\beta^j):\mathbb Q]`$. Keeping only lifts with $`d_\beta\ge D`$ improves the count to
```math
          \ll_{t,H_0}\frac{B}{D}(\log(2D))^{t^2(t+1)^2+12}
                           \qquad(1\le D\le B).                         \tag{2}
```
Thus at fixed rank an unbounded minimum power degree contributes $`o(B)`$. In the logarithmic finite-field window one applies (1) with $`B=O(\log p)`$ whenever the lifts of the exceptional generators have bounded multiplicative rank. This extends the earlier bound for lifts admitting a bounded-degree power. [Earlier exact-order estimate](counting-exceptional-multipliers-of-one-prescribed-order.md).

## Passing to a power-stable field

For each $`\beta`$ choose $`m`$ divisible by every order of a torsion quotient of two conjugates. Then $`K_\beta=\mathbb Q(\beta^m)`$ has degree $`d_\beta`$, since exactly the conjugates with torsion quotient coalesce and they remain coalesced at every multiple of $`m`$. Put $`e=[\mathbb Q(\beta):K_\beta]`$ and $`\eta=N_{\mathbb Q(\beta)/K_\beta}(\beta)`$. We have
```math
 \beta^e/\eta\in\mu_\infty,\qquad
 \eta^m=\beta^{em},\qquad
 \mathbb Q(\eta^j)=K_\beta\quad(j\ge1),\qquad
 h(\eta)=\frac{\log M(\beta)}{d_\beta}.                               \tag{3}
```
Here $`h`$ is absolute logarithmic Weil height. Indeed, all relative conjugates differ from $`\beta`$ by $`m`$th roots of unity, and $`\eta^{jm}=\beta^{jem}`$ still generates $`K_\beta`$. In particular the classes of all these $`\eta`$ modulo torsion lie in the rational span of $`\Gamma`$.

We need a bound for the torsion when two such units $`\eta`$ differ by a root of unity. For the given $`\beta`$, take $`A=K_\beta(\mu_\infty)`$ and $`l=[A(\beta):A]`$. Since $`\beta^e\in A`$ and $`\mu_e\subset A`$, the automorphisms of $`A(\beta)/A`$ multiply $`\beta`$ by a subgroup of $`\mu_e`$ of order $`l`$. Thus $`l\mid e`$ and $`\gamma=\beta^l\in A`$. The binomial degree upper bound and base change to $`A`$ give $`[\mathbb Q(\beta):\mathbb Q(\gamma)]=l`$. Hence $`\log M(\gamma)=\log M(\beta)`$, and $`K_\beta\subseteq\mathbb Q(\gamma)`$ since $`\gamma^m=\beta^{lm}`$ generates $`K_\beta`$.

Write $`D_{\mathrm{ab}}=[\mathbb Q(\mu_\infty,\gamma):\mathbb Q(\mu_\infty)]\le d_\beta`$. The one-variable relative Dobrowolski inequality over abelian extensions of $`\mathbb Q`$ gives $`D_{\mathrm{ab}}h(\gamma)\gg(\log(2D_{\mathrm{ab}}))^{-4}`$. The infinite-base form follows by choosing a finite cyclotomic field where the relative degree has attained its minimum. Since $`\mathbb Q(\mu_\infty)/\mathbb Q`$ is Galois, it follows that
```math
 [\mathbb Q(\gamma)\cap\mathbb Q(\mu_\infty):\mathbb Q]
   =\frac{[\mathbb Q(\gamma):\mathbb Q]}{D_{\mathrm{ab}}}
   \ll H_0(\log(2d_\beta))^4.                                         \tag{4}
```
[Amoroso and Delsinne, Theorem 1.3 with rational ground field](https://www.esi.ac.at/preprints/esi1848.pdf#page=4).

## Packing the directions in one degree range

Fix $`d\ge1`$ and consider all $`\eta`$ with $`d\le d_\beta<2d`$. Choose a maximal multiplicatively independent list $`\eta_1,\ldots,\eta_k`$ among them. An empty range contributes nothing. Otherwise $`1\le k\le t`$. Its compositum $`K=\mathbb Q(\eta_1,\ldots,\eta_k)`$ has degree at most $`(2d)^k`$. Every other $`\eta`$ in this range belongs to $`K`$: some power is a product of integer powers of the frame elements after killing a torsion factor, and by (3) that power generates $`\mathbb Q(\eta)`$.

In the free unit lattice of $`K`$ modulo torsion, take the intersection $`\Lambda`$ with the real span of the $`k`$ logarithmic unit vectors of the frame. Dirichlet's theorem makes this a rank-$`k`$ lattice. On this span $`h`$ is a norm, half the normalized weighted sum of the absolute archimedean logs. Set $`R=H_0/d`$ and let $`\lambda_1,\ldots,\lambda_k`$ be the successive minima for its unit ball. All $`\lambda_i\le R`$ since the frame lies in the radius-$`R`$ ball. Independent vectors attaining these minima have multiplicatively independent unit representatives in $`K`$. The product inequality of Amoroso and Viada therefore gives
```math
 \prod_{i=1}^k \lambda_i
    \gg_k \frac{1}{[K:\mathbb Q](\log(3[K:\mathbb Q]))^{k^2(k+1)^2}} .
```
[Amoroso and Viada, *Small points on rational subvarieties of tori*, Corollary 1.6](https://ems.press/content/serial-article-files/43285#page=5).

For completeness, the number of lattice points in the radius-$`R`$ ball is $`\ll_k R^k/\prod_i\lambda_i`$. The lattice points span since all minima are at most $`R`$. Triangulate their convex hull using every point as a vertex. Every full-dimensional simplex has volume at least $`\det(\Lambda)/k!`$, and each point occurs in at least one of these simplices. The hull is contained in the radius-$`R`$ ball. Minkowski's second theorem bounds its volume divided by $`\det(\Lambda)`$ by $`2^kR^k/\prod_i\lambda_i`$. Combining the inequalities and $`[K:\mathbb Q]\le(2d)^k`$ gives
```math
 \#\{\eta\bmod\mu_\infty:d\le d_\beta<2d\}
       \ll_{t,H_0}(\log(2d))^{t^2(t+1)^2}.                            \tag{5}
```

## Counting the possible roots in the subgroup

Choose one representative $`\eta_0`$ in each class counted by (5). If $`\eta/\eta_0`$ is torsion, some positive powers of the same exponent coincide, so by (3) $`\mathbb Q(\eta)=\mathbb Q(\eta_0)=K_\beta`$. Then
```math
           \beta^e/\eta_0\in\mu_\infty\cap\mathbb Q(\gamma)
```
because $`l\mid e`$ and $`K_\beta\subseteq\mathbb Q(\gamma)`$. By (4), the possible phase orders $`v`$ satisfy $`\varphi(v)\le A_0\ll_{H_0}(\log(2d))^4`$, taking $`A_0\ge1`$. There are at most $`2A_0^3`$ complex roots of unity of those orders: $`\varphi(v)\ge\sqrt{v/2}`$ gives $`v\le2A_0^2`$, and each order contributes at most $`A_0`$ roots. Thus a given class in (5) has at most $`O_{H_0}((\log(2d))^{12})`$ possible values of $`\beta^e`$.

Fix the reduction of one such value and call it $`z`$. If an order-$`r`$ generator $`y`$ satisfies $`y^e=z`$ with $`e\le B/d`$, write $`s=\mathop{\mathrm{ord}}(z)`$. Then $`s\mid r`$, $`a=r/s=\gcd(e,r)`$ and $`e=au`$ with $`\gcd(s,u)=1`$. For each of at most $`B/(ad)`$ choices of $`u`$, the element $`y^a`$ is uniquely determined in the subgroup of order $`s`$. It has at most $`a`$ preimages under the $`a`$th-power map on the subgroup of order $`r`$. This also holds when $`s=1`$. We obtain at most $`B/d`$ residues per value of $`\beta^e`$, counting all exponents together. [Exact fiber formula](counting-exceptional-multipliers-of-one-prescribed-order.md#counting-the-preimages-of-one-seed).

Multiplying by (5) and the phase count bounds the whole degree range by $`O_{t,H_0}((B/d)(\log(2d))^{t^2(t+1)^2+12})`$. Summing over dyadic ranges beginning at $`D`$ gives (2), and $`D=1`$ gives (1). The constants depend on the fixed rank; no uniform claim as $`t`$ grows is needed.
