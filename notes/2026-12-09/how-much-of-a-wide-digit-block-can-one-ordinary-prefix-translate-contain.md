# How much of a wide-digit block can one ordinary prefix translate contain?

Let $y$ be a nonzero element of a prime field. Write $S_a(y)$ for the binary subset sums on its first $a$ powers, $K_a=|S_a(y)|$, and $H_a$ for the Shannon entropy in nats of the fair binary sum. Fix integers $a\ge0$, $b,r\ge1$. Take independent digits $U_j$ uniform on $`\{0,\ldots,r\}`$, write $\Phi_b(u)=\sum_{j<b}u_jy^j$, and measure the fraction of future words captured by the best translate of the actual prefix,

```math
 L_{a,b,r}=\max_z\Pr\{z-y^a\Phi_b(U)\in S_a(y)\}.
```

For $0<q\le1$ let $f_q(m)$ be the expected fair endpoint entropy on a $q$-random subset of the first $m$ sites, with the chosen subset revealed. Then at every prime and multiplier,

```math
 -\ln L_{a,b,r}\ \le\ r\log_2(r+1)\,[f_{1/r}(a+b)-f_{1/r}(a)] .            \tag{1}
```

The bound also holds at a nonzero algebraic number. In particular, for $a\ge1$ the right side is at most $r\log_2(r+1)b H_a/a$. At consecutive cuts $0=m_0<m_1<\cdots<m_k=n$, with one digit cap $r$, it gives

```math
 \sum_{i=1}^k-\ln L_{m_{i-1},m_i-m_{i-1},r}
       \le r\log_2(r+1)f_{1/r}(n)\le r\log_2(r+1)\ln K_n .             \tag{2}
```

Each overlap counts ordinary integer digit vectors with multiplicity one before evaluation. Equations (1) and (2) therefore apply even if many wide-digit vectors have the same residue. An upper bound on the product of these overlaps supplies a lower bound on ordinary binary support at the original width.

## Disjoint prefix sites for the same future block

For a finite set of positions $I$ let $h(I)$ denote its fair binary endpoint entropy. This set function is increasing and submodular. Its gain on adding one site is the mutual information between that bit and the new total, and adding independent bits to the total contracts the mutual information. For each $m$, $f_q(m)$ is the expectation of $h(I)$ over the random subset. Its successive differences decrease. Indeed the effect of adding site $m$ to a random past of length $m$ can only decrease when a further earlier site is supplied, and translating every index one step multiplies the endpoint by $y$. This proves the concavity assertion used after (1), since $f_q(0)=0$ and $f_q(a)\le H_a$.

Give each of the $a$ prefix sites an independent uniform label in $`\{1,\ldots,r\}`$ and let $A_i$ be the sites of label $i$. Put $B=[a,a+b)$. For any fixed $A_i$ and an independent $q$-random subset $B'$ of $B$, submodularity gives

```math
 \mathbb E[h(A_i\cup B')-h(A_i)\mid A_i]
              \ge q[h(A_i\cup B)-h(A_i)].
```

To see this, expose $B$ in physical order. If a site is retained, its gain with only the previous retained sites is at least its gain with all previous sites. For $q=1/r$, taking expectation over $A_i$ consequently bounds the expected full-block gain by $r[f_q(a+b)-f_q(a)]$.

For each color take just its prefix and a fresh independent copy of the $b$ fair future bits. Call their total $Z_i$. Let $`F_i\subseteq\{0,1\}^b`$ consist of all future words that can be completed to $Z_i$ by that color's prefix. Conditional on the masks, the expected loss $b\ln2-\mathbb E\ln|F_i|$ is at most $h(A_i\cup B)-h(A_i)$. Indeed, given $Z_i$, the future word has conditional entropy at most $\ln|F_i|$, while its mutual information with $Z_i$ is exactly this entropy gain. There is a joint choice of masks and totals for which

```math
 \frac1r\sum_{i=1}^r\ln\frac{2^b}{|F_i|}
             \le r[f_q(a+b)-f_q(a)].
```

For that choice put $`F=F_1+\cdots+F_r\subseteq\{0,\ldots,r\}^b`$. Every $u\in F$ has a simultaneous completion in the ordinary prefix,

```math
          \sum_i Z_i-y^a\Phi_b(u)\in S_a(y).
```

Choose one summand from each $F_i$ and combine the completing prefix words on their disjoint sites. The sharp sumset inequality in the Boolean cube gives $\ln|F|\ge[\log_2(r+1)/r]\sum_i\ln|F_i|$. Dividing by $(r+1)^b$ proves (1), and summing proves (2). The Boolean case of the sumset inequality is due to Hajela and Seymour and to Landau, Logan and Shepp. [Gonçalves and Radchenko, introduction and Corollary 2](https://arxiv.org/html/2607.01458v1#S1.SS1)

For example, suppose $a$ is a fixed positive fraction of $n$, $a+b\le n$, $\ln K_n=o(n)$, and $r\ln K_n=o(n)$. A choice of disjoint prefix sets realizes at least $(r+1)^{b(1-o(1))}$ different future coefficient vectors in one translate. If all cap-$`r`$ readings on these $b$ sites are distinct, the same number of distinct residues lies in that translate. The conclusion specifies a single portion of the preceding ordinary support used to read a fixed following block. A separate characteristic-zero argument counts independent sublists to give a support lower bound depending on the algebraic degree. [Earlier degree bound from independent sublists](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#bounding-the-degree-and-counting-its-polynomials) · [An earlier disjoint-color construction for individual future letters](how-much-of-the-next-power-block-fits-inside-a-randomly-thinned-prefix.md)

## One cut characterizes exponential growth

Fix any family of multipliers at widths $n\to\infty$. Its ordinary binary supports satisfy $K_n\ge\exp(hn)$ for some $h>0$ uniformly for all large $n$ if and only if there exist $0<\eta<1$, $c>0$ and an integer $r\ge1$ such that, with $a=\lfloor\eta n\rfloor$ and $b=n-a$,

```math
                        L_{a,b,r}\le e^{-cn}                              \tag{3}
```

uniformly for all large $n$. In the forward direction the same $\eta,c$ work **simultaneously for every** $r\ge1$. Thus the requested exponential subset-sum growth at high-order marks on a density-one set of primes can be tested against the best translate of one smaller ordinary prefix. A proof of (3) uniformly on that family would still be needed.

For the reverse implication, (1) and concavity give $\ln K_n\ge a(-\ln L_{a,b,r})/[rb\log_2(r+1)]$. For the forward implication normalize $0<h\le\ln2$. Choose $0<t<1/2$ with binary entropy $h_2(t)<h/2$, and choose $\eta$ small enough that $\eta\ln2<h/2$ and $\eta\ln2<t(1-\eta)\ln(3/2)/2$. Since $K_n\le 2^aK_b$, we have $\ln K_b>bh/2$.

Pick the lexicographically first representative of each binary $b$-site endpoint. Any set of coordinates shattered by these representatives has distinct binary sums. If two different binary patterns on the coordinates gave the same sum, the larger pattern could be replaced wherever it occurs by the smaller one with all exterior bits unchanged. Thus the representatives omit that larger pattern on the coordinates. By the Sauer–Shelah lemma and $\sum_{i\le tb}\binom bi\le\exp(bh_2(t))$, the block has a sublist of at least $tb$ sites with distinct binary sums.

Partition the integer digit alphabet into adjacent pairs and at most one singleton. Conditional on the pair or singleton selected at every site and all digits off the sublist, the paired sites on the sublist contribute independent fair bits with distinct binary sums. Each site is paired with probability at least $2/3$, simultaneously for all $r\ge1$. Averaging $2^{-k}$ over the number $k$ of its paired sites bounds every atom of the wide-digit endpoint by $(2/3)^{tb}$. Each prefix translate has at most $2^a$ residues, so $L_{a,b,r}\le2^a(2/3)^{tb}$. The choice of $\eta$ proves (3).
