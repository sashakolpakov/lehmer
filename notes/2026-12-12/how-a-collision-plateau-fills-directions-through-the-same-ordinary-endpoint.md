# How a collision plateau fills directions through the same ordinary endpoint

Let $x\in\mathbb F_p^\times$. Let $\mu_j$ be the endpoint law of $j$ independent fair bits on $1,x,\ldots,x^{j-1}$, put $u_j=\sum_y\mu_j(y)^2$, and write $E_j=-\log u_j$. Add $t\ge1$ sites after a prefix of length $m\ge0$. Write $a_i=x^{m+i}$ for $0\le i<t$, $f=\mu_{m+t}$, $u'=u_{m+t}$, and

```math
             H=E_{m+t}-E_m=\log(u_m/u').
```

Sample $Y$ with probability $f(y)^2/u'$ at $y$. This is the common endpoint of two ordinary words conditioned to agree. Independently choose a uniform $k$-subset $I$ of the $t$ new sites. For $L\ge1$ integral put $M=2L+1$. For every $\eta>0$,

```math
\Pr\left\{\max_{c\in\{-L,\ldots,L\}^I}
     \left|f\!\left(Y+\sum_{i\in I}c_i a_i\right)-f(Y)\right|
                        \ge\eta f(Y)\right\}
  \le \frac{C H}{t\eta^2}
  \begin{cases}
      M^2 & k=1,
      \\ M^2\log(2M) & k=2,
      \\ M^k & 3\le k\le t .
  \end{cases}                                                     \tag{1}
```

The constant is absolute, including when $k$ grows. The ordinary fiber size at $y$ is $2^{m+t}f(y)$. Thus on the complementary event the entire box has fiber sizes within relative error $\eta$ of that at a single sampled endpoint. In particular for $0<\eta<1$ the entire box lies in the ordinary support. The box image may have repeated residues. If the bound is $\epsilon<1$, at least $1-\sqrt\epsilon$ of the endpoint probability has this conclusion for at least $1-\sqrt\epsilon$ of the choices of directions, by Markov's inequality.

In particular take the empty prefix and the full natural width $n=\lfloor\log_2 p\rfloor$. Put $s=n^{-1}\log |S_n(x)|$, where $S_n(x)$ is the ordinary support. Cauchy–Schwarz gives $E_n/n\le s$. At a sequence with $s\to0$, for fixed $\eta>0$ nearly every sampled endpoint and direction admit a progression of radius $L=o(s^{-1/2})$ throughout which the ordinary fiber multiplicity changes by relative error less than $\eta$. For every $3\le k\le n$ the corresponding box conclusion holds whenever $s(2L+1)^k\to0$. In particular one may take ternary boxes with $k\le\log_3(1/s)-\omega(1)$. Conversely if the failure probability stays above $\gamma>0$ at fixed $k,L,\eta$, (1) gives $\log |S_n(x)|\ge c_{k,L}\gamma\eta^2 n$ at those marks. This test uses the same width and multiplier as the ordinary word.

If the $t$ powers are distinct and $2L<p$, the box has fewer than $M^k$ distinct residues with probability at most

```math
                        \frac{(4L+1)^k-1}{t-k+1}.                     \tag{1a}
```

Order the random sites uniformly. A coincidence gives a nonzero coefficient vector in $`\{-2L,\ldots,2L\}^k`$. Fix this vector and expose all sites except one with nonzero coefficient. The relation specifies one field element for its power, and at most one of the available $t-k+1$ sites realizes it. A union bound proves (1a). At the original width with order at least $n$, the rank bound for distinct ordinary powers gives $\log |S_n(x)|\gg\sqrt n$. Thus when $k\ge3$ and $s M^k\to0$, we have $M^k=o(\sqrt n)$ and $k=O(\log n)$. Also $4L+1=2M-1\le M^{3/2}$. Consequently (1a) tends to zero throughout this range. At such high-order marks a typical box through the sampled endpoint supplies all $M^k$ distinct ordinary endpoints with the fiber multiplicity estimate in (1). [Dissociated rank at logarithmic width, (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-concentrated-can-binary-sums-on-an-arbitrary-set-of-powers-be.md)

One endpoint can also be shared by boxes with many distinct positive corners. Retain the hypotheses $t=n$, $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and take $L=1$, $3^k s\to0$, and $3\le k\le c(\log n/\log\log n)^{1/4}$ for sufficiently small absolute $c$. The all-prime sparse subset estimate gives a unique sum $\sum_{i\in I}x^i$ for all but $O(k^2/n)$ of the $k$-subsets. By (1) and (1a), with probability $1-o(1)$ in $Y$, a proportion $1-o(1)$ of the $k$-subsets yield proper boxes through $Y$ satisfying the multiplicity bound. Intersecting these two families gives $(1-o(1))\binom nk$ distinct ordinary endpoints $Y+\sum_{i\in I}x^i$, each the corner of such a box at the same $Y$. Both bounds on $k$ permit it to tend to infinity when $s\to0$. [Uniform uniqueness estimate at logarithmic width, (1)](../../solved-conjectures/research/lehmer-mahler-measure/sparse-subsets-in-the-original-prime-cycle-window.md)

## The total change under translation in the added directions

Write $D_i=\sum_y|f(y+a_i)-f(y)|^2$. Fourier inversion gives

```math
                       \sum_{i\lt t}D_i\le4u'H.                         \tag{2}
```

Indeed at character $\xi$ put $s_i=\sin^2(\pi \xi a_i/p)$ and $G=\prod_{i<t}(1-s_i)$. The squared Fourier transform of $f$ equals $|\widehat\mu_m|^2G$. Let $\nu_m,\nu'$ be the probability laws on frequencies proportional to $|\widehat\mu_m|^2,|\widehat f|^2$, respectively. Then $\nu'=e^H G\nu_m$. On the support of $\nu'$ one has $\sum_i s_i\le-\log G$. Nonnegativity of relative entropy gives

```math
           \mathbb E_{\nu'}[-\log G]
             = H-D_{\mathrm{KL}}(\nu'\Vert\nu_m)\le H .
```

The energy of translation by $a_i$ has Fourier multiplier $4s_i$. Summing and applying Parseval proves (2). The argument and (1) hold with any starting probability law and any list of added field elements. More generally one may compare to the endpoint with any subset of sites omitted, and sum the translation energies over exactly those sites.

## Exchanging two sparse subsets

A single displaced endpoint can use more sites if one allows a common translation of the layer of $k$-subset sums. Choose two uniform disjoint $k$-subsets $I,J$ of the $t$ new sites, $2k\le t$, independently of $Y$. Put $a_I=\sum_{i\in I}a_i$. Then

```math
    \Pr\{|f(Y+a_I-a_J)-f(Y)|\ge\eta f(Y)\}
                  \le \frac{16kH}{t\eta^2}.                            \tag{2a}
```

Indeed sample $k$ uniform disjoint pairs of sites and orient each independently by a fair sign, putting the head of each pair in $I$ and its tail in $J$. Write $D(v)=\sum_y|f(y+v)-f(y)|^2$. For any $k$ vectors $v_r$ and independent fair signs $\varepsilon_r$ one has $\mathbb E D(\sum_r\varepsilon_r v_r)\le\sum_r D(v_r)$. In Fourier space the inequality is $1-\prod_r b_r\le\sum_r(1-b_r)$ with $b_r=\cos(2\pi\xi v_r/p)\in[-1,1]$, by telescoping. For a pair of sites $i,j$ the translation triangle inequality gives $D(a_i-a_j)\le2(D_i+D_j)$. Averaging over the pairs gives $\mathbb E D(a_I-a_J)\le (4k/t)\sum_i D_i$. Apply (2) and sum over the bad endpoints weighted by $f(y)^2/u'$ to get (2a).

At the original width with order at least $n$, take $2\le k\le c(\log n/\log\log n)^{1/4}$, $ks\to0$ and fixed $0<\eta<1$. With probability $1-o(1)$ over the common endpoint $Y$ and the reference subset $J$, (2a) holds without its exceptional event for a proportion $1-o(1)$ of the $k$-subsets disjoint from $J$. These disjoint subsets comprise a proportion $1-o(1)$ of all the $k$-subsets because $k^2/n\to0$. Applying the same sparse uniqueness estimate as above now supplies $(1-o(1))\binom nk$ distinct points in the translated layer $`Y-a_J+\{a_I:|I|=k\}`$ whose fiber sizes are within relative error $\eta$ of the fiber size at $Y$. The translate contains $Y$ itself at $I=J$. This conclusion permits $ks\to0$ in place of $3^k s\to0$ by testing the single exchange in (2a).

## Resistance of an integer box

Use the graph on $`\{0,\ldots,M-1\}^k`$ whose edges change one coordinate by one. The maximum effective resistance with unit edge conductances satisfies

```math
              R_{\max}\le C
                \begin{cases}
                   M & k=1,
                   \\ \log(2M) & k=2,
                   \\ 1/k & k\ge3 .
                \end{cases}                                          \tag{3}
```

For completeness, on a path the unnormalized Laplacian has eigenvalues $\lambda_j=4\sin^2(\pi j/(2M))\ge4j^2/M^2$ for $0\le j<M$. Its constant normalized eigenvector has squared value $1/M$ everywhere. The remaining normalized eigenvectors at site $v$ are $\sqrt{2/M}\cos(\pi j(v+1/2)/M)$, as follows by substitution at the interior points and both ends. The product graph has product eigenvectors and the eigenvalues add. At any vertex the diagonal of the Laplacian pseudoinverse is the expectation of the reciprocal of this sum on the event where it is positive, using the squared eigenvector values as independent coordinate probabilities. For dimension $d=1,2,3$ this expectation is at most

```math
           C_d M^{2-d}\sum_{j=1}^{M-1}\frac{j^{d-1}}{j^2}.
```

Here the indices are grouped by their largest coordinate, and each product probability is at most $(2/M)^d$. This gives the first two bounds and an absolute bound in dimension three. The resistance between two vertices is at most twice the sum of their pseudoinverse diagonals by the spectral formula for their difference.

For arbitrary $k\ge3$ group coordinates into $r=\lfloor k/3\rfloor$ triples and at most two leftover coordinates. Each triple eigenvalue sum is positive independently with probability $q=1-M^{-3}$. Conditional on being positive its reciprocal has expectation at most $C/q$ by the dimension-three bound. Given which $s>0$ triples are positive, the reciprocal of the whole sum is bounded by $s^{-2}$ times the sum of the reciprocals of the positive triples, by Cauchy–Schwarz. For $s$ binomial with parameters $r,q$, the expectation of $1/s$ on $s>0$ is at most $2\mathbb E[1/(s+1)]\le2/((r+1)q)$. If all triples vanish and the full sum is positive, the reciprocal is at most $M^2/4$. This event contributes at most $M^{2-3r}/4=O(1/(r+1))$. This proves the uniform bound in (3).

For fixed $I,y$, on the translated coefficient box take $g(c)=f(y+\sum c_i a_i)$. For any two vertices $v,w$ the squared difference of their values is at most $R_{\max}\sum_{e}|\nabla_e g|^2$ by Cauchy–Schwarz in the nonconstant Laplacian eigenbasis, with each undirected edge counted once. If the event of (1) holds at $y$, this bounds $\eta^2 f(y)^2$ by the same expression. Sum over $y$. Each edge in direction $i$ contributes $D_i$, even when some box vertices have the same image. There are $(M-1)M^{k-1}$ edges in that direction. Averaging over $I$ gives

```math
 \Pr(\text{event in (1)})\le
 \frac{R_{\max}(M-1)M^{k-1}}{\eta^2u'}\,
                       \frac{k}{t}\sum_{i\lt t} D_i .
```

Substituting (2) and (3) proves (1).

## How many translations can preserve the same endpoint law

There is also a high-order consequence for the measured loss. Fix $C_0>0$ and a positive integer $h$. At every prime with $t\le C_0\log p$ and $`\mathop{\mathrm{ord}}_p(x)\ge t`$, for any starting law of squared norm $u$ with $pu>2$, the squared norm $u'$ after adding the $t$ fair powers satisfies

```math
                 1-u'/u\ \gg_{h,C_0}\ \min(1,t^{2h+1}u^2).            \tag{4}
```

A common nonzero dilation of the powers leaves the assertion valid. To prove it assume $b=u/u'-1$ is positive and sufficiently small in terms of $h$. If it exceeds that threshold, (4) holds directly with an adjusted constant. The case $b=0$ cannot occur here, since (2) makes $f$ invariant under a nonzero translation, hence uniform, and then $u=u'=1/p$. Since $\log(1+b)\le b$, select at least $t/2$ directions $A$ with $D_i\le8b u'/t$. They are distinct. By the triangle inequality for translations in $L^2$, every $z$ in the $l$-fold sum of $`A\cup(-A)\cup\{0\}`$ satisfies

```math
                 \sum_y |f(y+z)-f(y)|^2\le 8 l^2 b u'/t.
```

Take $l=\lfloor\sqrt{t/(32b)}\rfloor$. At every such translation the correlation $\sum_y f(y+z)f(y)$ is at least $7u'/8$. As the correlations over the whole field sum to one, the $l$-fold sum has size at most $8/(7u')<p$ for small $b$ and $pu>2$.

Write $hA$ for the $h$-fold additive sumset. At this order and width the number of labeled $2h$-tuples giving equality of two $h$-sums from the full geometric list is $O_{h,C_0}(t^h)$. Indeed the short-cell estimate bounds the number of minimal vanishing signed $s$-tuples in the window by $O_{s,C_0}(t)$. Each relation partitions into at most $h$ such blocks, because a singleton cannot vanish. This also bounds the tuple count for the selected directions. Cauchy–Schwarz gives $|hA|\gg_{h,C_0}t^h$ from the $|A|^h$ ordered words. [Short-cell estimate (3)](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#lifting-short-cells-with-arbitrary-relative-phases)

For $t\ge4$ there are at least two elements in $A$, so $|hA|-1\gg_{h,C_0}t^h$ as well. Decrease the threshold on $b$ until $l\ge2h$. The previous $l$-fold sum contains $\lfloor l/h\rfloor$ copies of $hA$ added together. By Cauchy–Davenport and its strict size bound below $p$, its size is at least $1+\lfloor l/h\rfloor(|hA|-1)\gg_{h,C_0}l t^h$. Therefore $b\gg_{h,C_0}t^{2h+1}(u')^2$. For $t\le3$ the same conclusion, with a different constant, follows from the $l$-fold sum of $`\{0,a\}`$ for just one selected $a\ne0$, which has at least $\min(p,l+1)$ elements. Since $u'/u=1/(1+b)$, (4) follows.

For the ordinary prefix one may insert $u=u_m$ in (4) at every eligible width. When $E_m$ grows much faster than $\log t$, the right side can tend to zero for every fixed $h$. The box estimate describes the ordinary fibers that can then coexist at a small increment. These conclusions leave a uniform positive rate at logarithmic prime width open.
