# Bounded Mahler measure in short multiplicative relations

Fix an integer $k\ge3$ and a real bound $B>0$. Consider minimally multiplicatively dependent $k$-tuples of algebraic units modulo roots of unity. This means the tuple has a nonzero integer relation up to a root of unity, and every proper subtuple is multiplicatively independent. If every entry has logarithmic Mahler measure at most $B$, then all the entries belong to a fixed finite set of rational lines in $\overline{\mathbb Q}^{\times}/\mu_\infty$. Two nontorsion numbers belong to the same line when some nonzero powers have a root of unity as their quotient. The fields and all coefficients in the relation can vary.

In particular, for every $B>0$ there is $\eta(B)>0$ with the following property. If two independent units $\alpha,\beta$ have logarithmic Mahler measure at most $\eta(B)$, then every solution of

```math
        \gamma^s=\zeta\alpha^a\beta^b,\qquad sab\ne0,\quad\zeta\in\mu_\infty
```

has logarithmic Mahler measure greater than $B$. Here and below all logarithms are natural unless a base is specified. The statement applies to units of any signature.

## Energy of a set on a sphere

For a finite set $A$ in a real vector space, write $E(A)$ for the number of ordered quadruples with $a+b=c+d$. If the $m$ distinct elements of $A$ lie on one Euclidean sphere, then for absolute constants $C,c>0$,

```math
                 E(A)\le C m^3\exp[-c(\log(2m))^{1/9}].                 \tag{1}
```

Strict convexity excludes any three-term progression of distinct points on the sphere. Here is the passage from that observation to the energy saving. Put $K=m^3/E(A)$. Apply Balog–Szemerédi–Gowers to obtain a subset $A'$ of size at least $m/(2K)^{O(1)}$ with doubling at most $(2K)^{O(1)}$. The finitely generated additive subgroup spanned by $A$ is free abelian. Sending its basis to sufficiently separated powers of a positive integer preserves all equalities and inequalities among sums and differences of up to four elements on each side. Thus we can work in the integers. The Plünnecke–Ruzsa inequalities give $|2A'-2A'|\le (2K)^{O(1)}|A'|$. [Balog–Szemerédi–Gowers and Plünnecke–Ruzsa in Zhao's textbook](https://ocw.mit.edu/courses/18-225-graph-theory-and-additive-combinatorics-fall-2023/mit18_225_f23_lec_full.pdf#page=282)

Ruzsa's modeling lemma sends at least half of $A'$ by a Freiman 2-isomorphism into a cyclic group of size $Q=|2A'-2A'|$. The representatives in $[1,Q]$ have no nonconstant integer three-term progression. Their density is at least $(2K)^{-C_0}$ for an absolute $C_0$. If $K\ge m^\theta$ for a fixed sufficiently small $\theta>0$, (1) follows directly. Otherwise $Q\ge |A'|\ge m^{1/2}$ for large $m$. Bloom and Sisask bound the density above by $\exp[-c_0(\log Q)^{1/9}]$. Comparison proves (1), enlarging the constant for small $m$. [Ruzsa's modeling lemma, Theorem 7.7.3](https://ocw.mit.edu/courses/18-225-graph-theory-and-additive-combinatorics-fall-2023/mit18_225_f23_lec_full.pdf#page=267) · [Bloom–Sisask, bound for three-term progressions](https://arxiv.org/abs/2309.02353)

## Counting conjugate tuples

For a unit $u$ put $H(u)=[\mathbb Q(u):\mathbb Q]h(u)=\log M(u)$, with $h$ the absolute logarithmic Weil height. Normalize each unit as follows. Partition its distinct conjugates into classes whose quotients are roots of unity. Transitivity gives a common class size $t$. Replace $u$ by the product of the members of its own class. This product is a torsion multiple of $u^t$. The class products are permuted transitively and have pairwise nontorsion quotients. The degree drops by a factor $t$, the height increases by a factor $t$, and $H$ is preserved. Rational lines and all ranks of subtuples are preserved as well.

Write $u_1,\ldots,u_k$ for the resulting normalized units, ordered by their degrees $d_1\ge\cdots\ge d_k$, and put $N=[\mathbb Q(u_1,\ldots,u_k):\mathbb Q]$. In a common normal closure with group $G$, associate to a unit $w$ the real vector

```math
                       v(w)=(\log|\sigma w|)_{\sigma\in G}.
```

Each conjugate orbit gives a set $A_i$ on a Euclidean sphere because $G$ permutes the coordinates. The set has exactly $d_i$ points. Equality of two vectors would make the quotient of the two units a root of unity by Kronecker's theorem. For the same reason the diagonal conjugacy orbit of the tuple gives $N$ different tuples of vectors.

There are nonzero integers $b_i$ such that $\sum_i b_i v(u_i)=0$, and this holds on the whole diagonal orbit. Counting all solutions of the vector equation bounds the orbit above. Convolve the indicators of $b_i A_i$ for $i<k$ and pair with the indicator of $-b_k A_k$. Cauchy–Schwarz costs $\sqrt{d_k}$ in the last entry. The first two indicators convolved have squared $\ell^2$ norm at most $\sqrt{E(A_1)E(A_2)}$, by Cauchy–Schwarz on their difference multiplicities. Integer dilation preserves each individual energy. Convolving with each remaining indicator costs its $\ell^1$ norm $d_i$. Consequently (1) gives

```math
\begin{aligned}
 N &\le \sqrt{d_k}\,(E(A_1)E(A_2))^{1/4}
                          \prod_{3\le i\lt k}d_i
   \\ &\le C\exp[-c(\log(2d_1))^{1/9}]\prod_{i\lt k}d_i.
\end{aligned} \tag{2}
```

In the last step use $d_k^{1/2}\le(d_1d_2)^{1/4}$. In particular the saving depends on the largest degree even when the degrees are very different.

The first $k-1$ units are independent. The height-product theorem of Amoroso and David, applied in their joint field of degree at most $N$, gives

```math
             \prod_{i\lt k} h(u_i)\ge
                 \frac{c_k}{N(\log(3N))^{C_k}}.
```

For $k=3$, Pontreau permits $C_3=26$. Using (2) and $N\le d_1^k$ proves

```math
             \prod_{i\lt k} H(u_i)\ge
          c'_k\frac{\exp[c(\log(2d_1))^{1/9}]}{(\log(3d_1))^{C_k}}.    \tag{3}
```

[Amoroso–David's height-product bound in equation (2), and Pontreau's Corollary I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3)

The right side tends to infinity. Hence $H(u_i)\le B$ bounds $d_1$ in terms of $k,B$. Bounded degree and bounded measure allow only finitely many monic integral minimal polynomials, by their coefficient bounds. This proves finiteness of the normalized units themselves. For the assertion about $\gamma$, take the least positive $H$ in the finite list of normalized entries of all the bounded triples, with a positive arbitrary cutoff when the list is empty. Choose $\eta(B)$ smaller than this minimum and at most $B$. The triple $(\alpha,\beta,\gamma)$ is minimally dependent, so $H(\gamma)\le B$ would put its normalized inputs in the list and contradict preservation of $H$.

## All independent mixed products of normalized inputs

Fix $r\ge2$ and $B>0$. Suppose $u_1,\ldots,u_r$ are independent normalized units, $H(u_i)\le B$, and their largest degree is $d$. For all sufficiently large $d$ depending on $r,B$, every $\gamma=\prod_i u_i^{a_i}$, with all $a_i\ne0$, distinguishes every pair of distinct binary words of the same length.

Indeed the tuple obtained by adjoining $\gamma$ is minimally dependent. After normalizing $\gamma$ the largest degree lies between $d$ and $d^r$, even for arbitrary integral exponents, since $\gamma$ belongs to the joint field. Thus (3) forces the product of $r$ of the log measures to grow faster than every fixed power of $\log d$. If $\gamma$ admitted a signed-word relation, radial Jensen and the coefficient square sum would give $H(\gamma)\le [1+\log(d^r+1)]/2$. This would bound that same product by $O_{r,B}(1+\log d)$. In particular the assertion applies to every independent pair of conjugates of a single normalized source at sufficiently large degree and bounded measure. [Radial Jensen bound for a signed relation](a-dissociated-product-of-two-conjugate-slow-multipliers.md#from-mahler-measure-to-exact-binary-support)
