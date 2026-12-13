# How much prime subset-sum growth survives prescribed ternary checks

Let $p>3$ be prime. Give the sites of a binary word arbitrary values $v_i$ in the additive group $C_p$. Let $K$ be the number of distinct sums of the selected values. Partition the sites to be checked into groups. In each group assign a vector over $\mathbb F_3$ to every site and split the sites into $k\ge9$ lists, each a basis of the same vector space. The dimension can vary between groups. Fix any target vector for each group. Let $F$ be the set of values in $C_p$ of the words satisfying **every** target. Additional sites may be left unchecked.

Then, simultaneously for every target profile,

```math
                 \binom{|F|+2}{3}\ \ge\ K^{\,1-8/k},
                 \qquad |F|\ \ge\ K^{(1-8/k)/3}.
```

In particular $k=9$ gives $|F|\ge K^{1/27}$. With $n=\lfloor\log_2 p\rfloor$ and $v_i=y^i$, this holds at the original width, for every $y$, without selecting primes or lifting $y$ to characteristic zero. The checksum vectors may depend on $p$ and $y$. To obtain the requested Lehmer bound one still needs an absolute positive exponent for $K$, or equivalently for one such prescribed family at every eligible multiplier on a density-one set of primes. The comparison supplies the same prime set and loses at most a factor of $27$ in the exponent for nine bases. [Finite-field criterion](https://arxiv.org/abs/1810.13363) · [Original-width quantifiers](https://github.com/1337isnot1337/solved-conjectures/pull/1319)

## Choosing the free sites

Number the bases around a circle in each group. For a start index $j$, set aside eight successive bases per group, taking their indices modulo $k$. The other sites are free. Let $A_j$ be their ordinary subset sums in $C_p$. Every checked site is free in exactly $k-8$ layouts. Then

```math
                     \prod_{j=1}^k |A_j| \ \ge\ K^{k-8}.
```

For a proof, take the lexicographically first binary word at each endpoint and choose uniformly among these $K$ words. Its entropy is $\ln K$. On any set of sites its projected patterns have distinct partial sums. Indeed, a later pattern having the same partial sum as an earlier one could be replaced on just those sites, contradicting the original choice. Hence the entropy on the free sites of layout $j$ is at most $\ln|A_j|$. Expand each projected entropy by the chain rule in the fixed site order. Conditioning on all earlier sites can only decrease each term. Summing over layouts proves the inequality, also for unchecked sites which occur in every layout. Fix a layout with $|A_j|\ge K^{1-8/k}$ and write $A=A_j$. This choice works for every target profile.

## Three words with the same prescribed checks

Split the eight reserved bases in each group into two lists $B,C$ of four bases each. Binary subset sums on either list give every checksum in that group's vector space, by Yu's four-basis theorem. The remainder of the proof uses only that surjectivity and word complementation. [Yang Yu, Theorem 3 and its additive-basis corollary](https://arxiv.org/html/2510.01300v2)

For list $B$, denote by $T_B$ its all-ones primary sum in $C_p$ and by $t_B$ half its all-ones checksum in the vector space. Choose once a binary word of checksum $t_B$, with primary sum $b_0$. Define $T_C,t_C,c_0$ in the same way. For a chosen free word let $w$ be its checksum in this group, let $r$ be the prescribed target, and put $h=r-w-t_B-t_C$.

Take three copies of the free word indexed by $j\in\mathbb F_3$. In list $B$ use checksums $t_B+jh$. Use the fixed central word at $j=0$, choose any word at $j=1$, and use its bitwise complement at $j=-1$. Their three primary readings sum to $b_0+T_B$. In list $C$ use checksums $t_C+(1-j)h$. Use its fixed word at $j=1$ and a complementary pair at the two remaining indices. Their primary readings sum to $c_0+T_C$. The same choices work for $h=0$, when a word and its complement have the same checksum.

In each of the three assembled words the checksum in this group is $w+t_B+t_C+h=r$. Make these choices independently in every group. Summing the three primary readings gives

```math
             \lambda+\{3a:a\in A\}\ \subseteq\ F+F+F,\qquad
             \lambda=\sum_{\rm groups}(b_0+T_B+c_0+T_C).
```

The shift and the free set are common to **all** target profiles. Multiplication by three is injective in $C_p$. There are at most $\binom{|F|+2}{3}$ unordered triples with repetitions from $F$, proving the bound. In particular, even the intersection of the triple sumsets over all target profiles contains the same translate of $3\cdot A$.

## Comparing the Cayley graphs of the full and restricted sets

Write $S$ for the full set of endpoints, so $|S|=K$. Put $m=\lceil k/(k-8)\rceil$ and $L=3m$. The same construction gives an inclusion for the entire original set, with a different common shift $\Lambda$,

```math
          \Lambda+\{3s:s\in S\}\subseteq
          \underbrace{F+\cdots+F}_{L\ {\rm summands}} .
```

Partition the $k$ basis indices into $m$ consecutive chunks, each of length at most $k-8$. Choose for each chunk a layout in which that chunk is free. Split any full word into subwords on the chunks, assigning unchecked sites to the first. Apply the three-word construction for the same target profile to each subword in its chosen layout and sum. The layout shifts give $\Lambda$. Subtraction cancels this shift. Thus every step $3v$ with $v\in S-S$ is a sum of exactly $L$ steps from $F-F$. For nine bases $L=27$.

For any symmetric probability law $\mu$ on the original steps $S-S$ there is a symmetric probability law $\nu$ on $F-F$ whose normalized Laplacian eigenvalues satisfy

```math
       1-\widehat\nu(\xi)\ \ge\ L^{-2}\bigl(1-\widehat\mu(3\xi)\bigr)
                 \qquad(\xi\in C_p).
```

For each $v$ choose one such path with increments $d_1,\ldots,d_L$. Sample $v$ from $\mu$, select an increment uniformly, and symmetrize its sign to define $\nu$. For the character $\chi_\xi(v)=\exp(2\pi i\xi v/p)$, telescoping the product of the $L$ unit phases and applying Cauchy–Schwarz gives

```math
             |1-\chi_\xi(3v)|^2
             \ \le\ L\sum_{j=1}^L |1-\chi_\xi(d_j)|^2 .
```

Averaging proves the claimed comparison at every frequency. Since $\xi\mapsto3\xi$ permutes $C_p$, the number of eigenvalues of the restricted Laplacian at most $t$ is at most the corresponding original count at $L^2t$. The comparison uses the specified choice of weights on restricted steps and needs no spectral gap assumption. An absolute bound on the original near-zero eigenvalue count would require additional input.

There is also an unweighted statement for vertex growth. Define $\Phi_D(t)$ as the least $|X+D|/|X|$ over $0<|X|\le t$. Then $\Phi_F(t)\ge\Phi_S(t)^{1/L}$. Indeed, for each such $X$, the subset form of Plünnecke's inequality gives a nonempty $X'\subseteq X$ whose growth upon adding $L$ copies of $F$ is at most $(|X+F|/|X|)^L$. These copies contain a translate of the scalar dilate $3\cdot S$. Its growth on $X'$ is at least $\Phi_S(t)$ by applying the inverse dilation to $X'$. [Petridis, New proofs of Plünnecke-type estimates for product sets in groups](https://arxiv.org/abs/1101.3507)

## Scalar checks and other moduli

For a scalar ternary checksum, any pair of nonzero coefficients has all three binary subset sums as possible residues. Thus four reserved sites per group suffice. For arbitrary signs on the sites of disjoint five-site groups, imposing any weighted sum of the bits modulo three in each group retains at least $K^{1/15}$ distinct primary endpoints. The remaining zero to four sites in a partition into consecutive five-site groups can stay free. This case uses only the three residues and the preceding construction.

More generally let each checksum group have odd exponent dividing $q$. Suppose each reserved list $B,C$ admits all checksum values as binary subset sums. Use $q$ copies indexed by $j$ modulo $q$, with the same checksum prescriptions. For list $B$ pair $j$ with $-j$ and fix the central word at zero. For list $C$ pair $j$ with $2-j$ and fix its central word at one. Each pair uses complementary words even if its checksum values coincide. Consequently a common translate of $`\{qa:a\in A\}`$ lies in the $q$-fold sumset for every target profile. This gives $|F|\ge|A|^{1/q}$ whenever scalar multiplication by $q$ is injective on $A$. The ternary basis input above is specific to the choice $q=3$.
