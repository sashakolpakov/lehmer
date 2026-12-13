# Collision probabilities with prescribed ternary checks on the original powers

Assign each ordinary binary site a reading $v_j$ in $G=\mathbb F_p$ and a checksum $u_j$ in a finite abelian group $Q$ of exponent $q$ with $p\nmid q$. These two assignments can be independent. Partition the sites into groups, and in each group reserve two disjoint lists $B,C$ whose binary sums cover its checksum group. Prescribe an arbitrary total checksum $r_i$ in each group. Remaining sites are free. Write $J$ for any dissociated subset of free readings, meaning its $2^{|J|}$ binary sums in $G$ are distinct.

There is a binary sampling law on every prescribed sequence of checksums whose endpoint collision probability is at most

```math
                       (1-1/(2q^2))^{|J|}.                       \tag{1}
```

For ternary checks suppose each group has $k\ge9$ bases of $\mathbb F_3^d$ as its checksum columns. Select eight bases in each group whose union contains at most $8/k$ of the group's sites in a fixed globally maximal dissociated set of readings. Split the eight bases into two groups of four. Each covers the checksum group by Yang Yu's four-bases theorem. If $b$ is the original dissociated rank, every prescribed sequence of checksums therefore admits a law with collision probability at most $(17/18)^{(1-8/k)b}$. This applies at every prime greater than three to the original geometric readings $v_j=y^j$. There is also a stronger estimate on the number of distinct endpoints obtained by adding three constrained words. [Yang Yu's four-bases theorem](https://arxiv.org/abs/2510.01300) · [Three constrained sums and ordinary support](how-much-prime-subset-sum-growth-survives-prescribed-ternary-checks.md)

## Conditioning the binary samples

In each correcting list choose one binary representative of every checksum. Sample independent uniform checksums on $B,C$ with these representatives, and sample the free bits fairly and independently. Condition on the prescribed total checksum of the group. Each target has probability $1/|Q|$. Samples from distinct groups stay independent. The calculations also allow any conditional law on words for each represented checksum.

For an endpoint character $\theta$ and checksum character $\chi$, write $f_A(\theta,\chi)$ for the joint Fourier transform of the free sites and $f_B,f_C$ for those of the two correcting lists. Character orthogonality gives the conditional endpoint transform as $\sum_\chi\overline{\chi(r_i)}f_A f_B f_C$. Parseval in $Q$ gives $\sum_\chi |f_B(\theta,\chi)|^2\le1$ because every checksum has equal probability, and gives the same bound for $C$. Consequently the absolute transform is at most $\max_\chi|f_A(\theta,\chi)|$. Write $\theta(v_j)=e^{2\pi i t_j}$. Since $\chi(u_j)^q=1$, the elementary inequality $|\sin(qt)|\le q|\sin t|$ bounds the squared contribution of every fair free bit by $1-q^{-2}\sin^2(\pi q t_j)$, independently of $\chi$.

Multiply across groups and use Parseval in $G$. One can discard every factor outside $J$. Each remaining factor is a trigonometric polynomial with constant $1-1/(2q^2)$ and frequencies $qv_j,-qv_j$. Since $q$ acts invertibly on $G$, dissociation leaves only the product of constants in its integral. This proves (1). Keeping every factor instead gives the return probability of the free readings multiplied by $q$ with independent coefficients equal to $1,-1$ with probability $1/(4q^2)$ each and zero otherwise.

## The actually fair word under the same constraints

One can use fair bits also on both correcting lists. Put $e_B=|Q|\sum_u\Pr(B=u)^2-1$ for the checksum law alone and define $e_C$ likewise. At any endpoint character the squared Fourier norms of the two lists are at most $1+e_B$ and $1+e_C$. At the identity endpoint character, remove the trivial checksum character and apply Cauchy–Schwarz. This gives $|Q|\Pr(r_i)\ge1-\sqrt{e_Be_C}$. Thus when $e_Be_C<1$ each group loses a factor at most

```math
          D_i=\frac{\sqrt{(1+e_B)(1+e_C)}}{1-\sqrt{e_Be_C}}
```

in the bound for its absolute conditional endpoint transform. For the actual fair law conditioned on all the specified checks, its collision probability is bounded by (1) times $\prod_i D_i^2$.

If a correcting list contains $w$ complete ternary bases then $e_B\le(1+2\cdot4^{-w})^d-1$. Indeed for one basis and one character each nonzero dual coordinate contributes $1/4$ to the squared fair transform. Hölder over the $w$ orientations, which permute the characters, bounds the sum of squared transforms including the identity by $(1+2\cdot4^{-w})^d$. Extra independent bits can only decrease it. This provides an explicit test at the actual fair law for each target as the checksum rank varies.

## Filling higher congruences with every local checksum fixed

Now read the sites in $O=\mathbb Z^d$. In each group let the checksum be reduction modulo $qO$. After prescribing it, subtract a fixed lift of its value and divide by $q$. These normalized group sums are integral. Suppose the free sites include $L$ disjoint integral bases of $O$ in total. For $m\ge2$, the law $\nu$ of the sum of the normalized outputs modulo $mO$ satisfies

```math
 \max_z |m^d\nu(z)-1|
 \le \left(\sum_{a\in\mathbb Z/m}
       [1-q^{-2}\sin^2(\pi a/m)]^{L/2}\right)^d-1.              \tag{2}
```

Use the uniform-checksum sampling above. For a normalized frequency $z\in(\mathbb Z/m)^d$ evaluate the original word at $z/(qm)$, up to a constant phase. The sine estimate now involves $\langle z,v_j\rangle/m$ at each free site. On each integral basis these coordinates permute the frequency vectors modulo $m$. Hölder across the $L$ bases bounds the sum of the absolute Fourier transforms by the power in (2), and the trivial frequency contributes exactly one. Fourier inversion proves the assertion. There is no coprimality requirement on $m$ and $q$ here.

In particular $L\ge C q^2 m^2\ln(2d)$ for a sufficiently large absolute $C$ gives positive probability to every one of the $m^d$ residue classes, at every choice of all the individual checksums. This follows from $\sin(\pi x)\ge2x$ for $0\le x\le1/2$ and summing the resulting Gaussian tail. If $O=\mathbb Z[\alpha]$ for an algebraic unit, any $d$ consecutive powers form such a basis. At any reduction where the prime binary equality through this width lifts to equality at $\alpha$, the $m^d$ different normalized totals give $m^d$ different actual prime endpoints.

There is an exact integral consequence already with one free power basis and two complete correcting lists. Let $F_r$ be all ordinary endpoints of this group with checksum $r$. Given a difference $s=a-a'$ of two free endpoints, set $u_j=u_0+j\bar s$ for $0\le j\le q$, and let $b_u,c_u$ be fixed ordinary representatives. The points $a+b_{u_j}+c_{r-\bar a-u_j}$ and $a'+b_{u_{j+1}}+c_{r-\bar a-u_j}$ both belong to $F_r$. Sum their differences over $0\le j<q$. The $b$ terms cancel, giving $qs$ as a sum of $q$ differences within this single fiber. Since the free sites include an integral basis, those differences generate exactly $qO$. Also averaging $a+b_u+c_{r-\bar a-u}$ over uniform $u$ shows that the convex hull of every $F_r$ contains one common translate of the whole free zonotope. The resulting complete higher residue coverage and concentration bounds still depend on the supplied bases or the original dissociated rank. An absolute positive exponent for unrestricted prime subset sums remains open.

## A linear bound for complete higher congruence coverage

For ternary checks the number of groups sufficient for every higher residue to occur grows only linearly with $m$. Require each group to have one free integral basis and two complete ternary correcting lists. Nine consecutive power bases per group suffice. Let $D_i$ be its set of normalized endpoints modulo $mO$ after the prescribed local checksum. For $g$ such groups and $c=2^{1/3}-1$,

```math
       |D_1+\cdots+D_g|^{1/d}\ge m-(m-1)(1-c/m)^g.               \tag{3}
```

For the proof, the three-word construction at any specified local checksum gives a translate of the free integral basis cube $A_i$ inside $D_i+D_i+D_i$. Indeed the three unnormalized readings sum to $3a+\lambda$ for every free $a$, with fixed $\lambda$, and subtracting the three copies of the checksum lift and dividing by three leaves $a$ plus a fixed integral translate. [Three words at a prescribed checksum](how-much-prime-subset-sum-growth-survives-prescribed-ternary-checks.md#three-words-with-the-same-prescribed-checks)

Take a nonempty set $X$ modulo $mO$ and set $s=|X|^{1/d}$. Choose a nonempty $X'\subseteq X$ minimizing $|X'+D_i|/|X'|$. Plünnecke's inequality gives $|X'+D_i+D_i+D_i|/|X'|\le (|X+D_i|/|X|)^3$. On the other hand its left side dominates $|X'+A_i|/|X'|$, which by the torus cube inequality is at least $(1-1/m+1/s)^d$. Thus $|X+D_i|^{1/d}\ge s(1+1/s-1/m)^{1/3}$. On $0\le u\le1$, concavity gives $(1+u)^{1/3}\ge1+cu$. Taking $u=1/s-1/m$ proves the increment $c(1-s/m)$ and iteration gives (3). [Petridis's minimal-growth lemma](https://arxiv.org/abs/1101.3507) · [Basis cubes on the finite torus](how-many-modular-checksums-fit-inside-a-single-binary-endpoint-fiber.md)

Take two disjoint halves with at least $\lceil(m/c)\ln(4d)\rceil$ groups each. By (3) each sum occupies a fraction at least $(1-1/(4d))^d\ge3/4$ of the torus. For every target the first sum intersects that target minus the second sum. Thus the constrained output reaches every one of the $m^d$ higher residues for every joint choice of its local ternary checksums. Bound (2) also estimates their actual probabilities under the stated law.
