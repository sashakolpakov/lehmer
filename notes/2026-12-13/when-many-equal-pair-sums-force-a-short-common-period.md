# When many equal pair sums force a short common period

Fix an integer $r\ge2$ and $\eta>0$. Let $A$ be a nonempty set of $N$ elements of a cyclic group $G$ of order coprime to $r$, written additively. Suppose that multiplication by $r$ permutes $A$. If at least $\eta N^3$ ordered quadruples in $A^4$ satisfy $a+b=c+e$, there is an integer $m$ such that

```math
 1\le m\le C_{r,\eta}N,\qquad
 \#\{a\in A:ma=0\}\ge c_{r,\eta}N .                             \tag{1}
```

Here $C_{r,\eta}<\infty$ and $c_{r,\eta}>0$ are independent of the group order. Conversely, if at least $cN$ members are killed by some $m\le CN$, there are at least $(c^4/C)N^3$ equal-pair-sum quadruples. Indeed that subset has at most $m$ sums, since the kernel of multiplication by $m$ in a cyclic group has at most $m$ elements.

At a fixed auxiliary prime $\ell$, take discrete logarithms of the distinct roots of any polynomial over $\mathbb F_\ell$ with nonzero constant term. They lie in a finite cyclic group in which multiplication by $\ell$ permutes their set. Consequently **a positive fraction of equal products forces one binomial gcd**. If the number of equal products is at least $\eta d^3$, with $d$ the polynomial degree, then some $X^m-1$, $m=O_{\ell,\eta}(d)$, shares at least $c'_{\ell,\eta}d$ distinct roots with the polynomial. Indeed $N\ge\eta^{1/3}d$ because three roots determine the fourth. The constants in this inverse assertion can depend on the characteristic. The separate arithmetic bound on the fraction of original positions is uniform even when the prime varies. [Uniform bound from product counts](multiplicative-coincidences-among-residue-roots-force-binary-growth.md)

## Finding two overlapping dilates

The Balog–Szemerédi–Gowers theorem supplies $B\subseteq A$ with $|B|\ge\beta N$ and $|B+B|\le KN$, with $\beta>0$ and $K$ depending only on $\eta$. Put $\gamma=\beta^2/2$, choose an integer $T\ge1$ such that $\gamma r^T\ge4K$, and let $s=\lceil2/\beta^2\rceil$. The sets $r^{iT}B$, $0\le i<s$, all lie in $A$. Cauchy–Schwarz gives a total intersection size at least $s^2\beta^2N$ over ordered pairs of sets. The diagonal contributes at most $sN$. Therefore two distinct sets have intersection size at least $\gamma N$. Scaling back by the later power gives a set $C\subseteq B$ with $|C|\ge\gamma N$ and $tC\subseteq B$, where $t=r^{jT}$ for some $1\le j<s$. In particular $|C+tC|\le KN$. Here $tC$ means dilation by the integer $t$. [Balog–Szemerédi–Gowers, Theorem 6.2.1](https://people.maths.ox.ac.uk/greenbj/papers/additive-combinatorics.pdf)

## Concentration in one subgroup coset

The Green–Ruzsa theorem encloses $B$ in a translate of a coset progression of bounded rank and size $O_\eta(N)$. One may symmetrize its box about zero after translation, increasing the size by at most a factor depending on the rank. The properization theorem of Tao and Vu then encloses this box in a $(t+1)$-proper coset progression, still of size $O_{r,\eta}(N)$ because $t$ ranges over a fixed finite set. Write $H$ for its subgroup. Properness means that distinct integer coordinates in the enlarged box, scaled by $t+1$, specify distinct cosets of $H$. [Green and Ruzsa, Freiman's theorem in an arbitrary abelian group](https://arxiv.org/abs/math/0505198) · [Tao and Vu, Corollary 1.18](https://arxiv.org/abs/math/0701005)

For each box coordinate $x$, let $w_x$ count the elements of $C$ in its coset, and put $`X_i=\{x:w_x\ge i\}`$ for $i\ge1$. If $x,y\in X_i$, the coordinate $x+ty$ contributes at least $i$ distinct elements of $C+tC$. This follows by fixing an element of the second fiber and varying the first. A common translation of all output cosets has no effect. The sets $X_i+tX_i$ are nested, so properness gives

```math
          KN\ge |C+tC|\ge \sum_{i\ge1}|X_i+tX_i| .
```

For each fixed $t$, Bukh's theorem gives $|X+tX|\ge (t+1)|X|/2$ for all sufficiently large finite $X\subseteq\mathbb Z$. It applies also in the integer coordinate lattice by projecting any particular finite box into $\mathbb Z$ with sufficiently separated place values, preserving the sums in question. Choose a common size threshold $M$ for the finite set of possible $t$. It follows that the sum of $|X_i|$ over layers with $|X_i|\ge M$ is at most $2KN/(t+1)\le\gamma N/2$. All layers together sum to $|C|\ge\gamma N$. There must be at least $\gamma N/(2M)$ nonempty layers. Thus some coordinate has $w_x\ge\gamma N/(2M)$, putting that many members of $A$ in **one coset** of $H$. [Bukh, Sums of dilates](https://arxiv.org/abs/0711.1610)

Write $\kappa=\gamma/(2M)$ and call this coset $y+H$. Multiplication by $r$ permutes the cosets of $H$ and preserves $A$, so its orbit consists of at most $1/\kappa$ cosets, each containing at least $\kappa N$ members of $A$. If $u$ is the orbit length, $(r^u-1)y\in H$. Every member of $y+H$ is therefore killed by $m=|H|(r^u-1)$. The subgroup is contained in a translate of the enclosing progression and has size $O_{r,\eta}(N)$. This proves (1).

For example take $r=2$, $G=\mathbb Z/(2^n-1)\mathbb Z$, $n\ge3$, and $A$ the first $n$ powers of two. Doubling permutes $A$. Its pair sums lie between $2$ and $2^n$ as ordinary integers, so two are congruent only if equal as integers. Binary expansion distinguishes every unordered pair, including repeated entries. The energy is exactly $2n^2-n$, and every member has additive order $2^n-1$. In the binary selection problem, proving a positive bound through (1) would require an additional property of the collision factors that forces many equal products at some prime.
