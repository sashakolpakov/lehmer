# How many neighbors a primitive return needs after random coloring

Let $a_1,\ldots,a_n$ be nonzero elements of a finite abelian group. Write $Z=\sum_i X_i a_i$ for the sum of independent fair bits, $q=H(Z)/n$, and $\Sigma$ for the set of attainable sums. All entropies use natural logarithms. The following finite experiment gives a lower bound on $|\Sigma|$ from the distribution of **one neighboring site in a primitive part**.

1. Give all sites independent colors $C_i$ uniform on $`\{1,\ldots,k\}`$, for an integer $k\ge2$, independently of $X$. Within each color class choose a new binary word uniformly among words having the same sum as $X$ on that class. Make these choices independently across classes and call the resulting full word $Y$.
2. In each color class partition the support of $X-Y$ into nonempty zero subsums minimal under the inherited signs. On each part choose a rooted spanning tree and orient every edge toward its root. These choices may depend on the entire trial. For instance one may always use consecutive sites of a part in increasing order. Erase the colors from this directed forest.
3. Choose a site $J$ uniformly and independently. Condition on $J$ having an outgoing edge, and let $D$ be its destination. Define

```math
          B_k=\exp H(D\mid J,X,\ J\text{ has an outgoing edge}).
```

The conditioning weights forests in proportion to their number of edges. A source and the first tape are known when counting the possible destinations. The second tape and the colors are hidden. Any rule in step 2 gives

```math
       \frac{\ln|\Sigma|}{n}\ \ge\ q\ \ge
               \frac1k\ln\frac{2k}{k+B_k}.                          \tag{1}
```

If the experiment produces no edges almost surely, then $q=\ln 2$. Thus a single $k$ with $B_k\le k/2$ certifies $|\Sigma|\ge(4/3)^{n/k}$, independent of the group, the arities of the parts, and the locations of the input sites. If $q$ tends to zero then every rule satisfies $B_k\ge k(2e^{-kq}-1)$. Taking $k=\lfloor 1/(3q)\rfloor$ forces at least a constant times $1/q$ effective destinations at that scale.

## An equivalent test using a single changed bit

The rate can also be read, within a factor of $2\ln 2$, from one resampled bit without a graph or a choice of $k$. Fix **any** ordering of the sites. Choose $j$ uniformly from $1,\ldots,n$. Draw a fair word on the first $j$ sites, then draw independently and uniformly from the words with the same sum on those sites. Let $v$ be the probability that their last bits differ. Then
```math
                       \tfrac12-v\ \le\ q\ \le\ 2\ln 2\,(\tfrac12-v).       \tag{A}
```
Indeed put $Z_j=\sum_{i\le j}X_i a_i$ and $\pi_j=\Pr(X_j=1\mid Z_j)$. The probability of changing the last bit at step $j$ is $\mathbb E[2\pi_j(1-\pi_j)]$. Its deficit from $1/2$ is $2\mathbb E(\pi_j-1/2)^2$. On the other hand $H(Z_j)-H(Z_{j-1})=I(X_j;Z_j)$, since specifying the last bit translates the preceding sum law. This mutual information is the mean relative entropy of a Bernoulli variable of parameter $\pi_j$ from a fair bit. To check the sharp constants, put $x=2\pi_j-1$. The relative entropy is $\sum_{r\ge1}x^{2r}/(2r(2r-1))$, including at the endpoints by continuity. This lies between $x^2/2$ and $(\ln2)x^2$, since the coefficients are positive and sum to $\ln2$. Summing the increments proves (A).

In a prime cycle take the consecutive powers in order and use the original short width. The comparison is exact in terms of ordinary integer subset counts. If $c(z)$ counts sums of the preceding $j-1$ bits and $a_j$ is the last power, the change probability at this step is
```math
             2^{1-j}\sum_z\frac{c(z)c(z-a_j)}{c(z)+c(z-a_j)},
```
with a zero summand when both counts vanish. A uniform bound $v\le1/2-\delta$ is therefore an equivalent standalone target for the positive-fraction question. Indeed an exponential support gives a positive fraction of dissociated sites by applying Sauer's lemma to the lexicographically first representatives. Conversely each dissociated bit contributes a full bit of entropy after conditioning on all the unused sites. Equation (A) gives both directions for the resampling target. The open estimate concerns the actual power lists, with no choice of a gcd certificate. [Extraction from an exponential support](../2026-12-13/binary-entropy-on-curves-of-bounded-partial-degree.md)

For consecutive powers of an invertible multiplier, even the random choice of prefix length can be removed. Write $D_j=1/2-v_j$ for the deficit at a prescribed length $j$. After dividing the sum by the last power its law conditional on the last bit is that of this bit plus independent fair digits at $x^{-1},\ldots,x^{1-j}$. Going from $j$ to $j+1$ adds another independent digit at $x^{-j}$. The new posterior is the conditional expectation of the old posterior given the noisier observation. Jensen's inequality gives $D_{j+1}\le D_j$.

In particular, a uniform positive rate is equivalent to the existence of fixed $c,\eta>0$ such that $D_{\lceil cn\rceil}\ge\eta$ on every sufficiently large eligible input, with $0<c\le1$. One direction follows by summing the first $\lceil cn\rceil$ deficits. For the other, if $q\ge q_0>0$, choose $c=q_0/(2\ln2)$. Fewer than $cn$ increments precede that length, each at most $\ln2$. Each remaining increment is at most $2(\ln2)D_{\lceil cn\rceil}$, so $D_{\lceil cn\rceil}\ge q_0/(4\ln2)$. Only two explicit histograms enter this test at the prescribed width. The needed uniform lower bound for their difference is open.

### A finite list of run lengths at this one width

At $j=\lceil cn\rceil$ put $T=2^{j-1}$ and choose a pair $(z,h)$ uniformly among the $T$ pairs with $1\le h\le c(z)$, where $c(z)$ is the preceding histogram. On the circle of residues, in steps of the last power $a_j$, let $L$ be the length of the consecutive run containing $z$ in the set $`\{u:c(u)\ge h\}`$. These level sets are proper because $T<p$ at the original short widths. Write $\mu=c/T$ and let $\nu$ be its translate by $a_j$. Then
```math
  B:=\mathbb E[1/L]=\|\mu-\nu\|_{\rm TV},\qquad
  \frac{B^2}{2}\le D_j
   =\frac14\sum_z\frac{(\mu(z)-\nu(z))^2}{\mu(z)+\nu(z)}
   \le\frac B2 .
```
Every run on a fixed level contributes one to the sum of $1/L$ over its sites, and one incoming boundary edge. Summing those edges over levels gives $\sum_z(c(z)-c(z-a_j))_+$. For the remaining bounds use Cauchy–Schwarz and $|\mu-\nu|\le\mu+\nu$ term by term.

Consequently the full positive-fraction question is equivalent to this finite alternative. There are constants $0<c\le1$, $K\ge1$ and $\rho>0$ such that in every eligible large input, a proportion at least $\rho$ of these pairs lie in runs of length at most $K$. Indeed this gives $D_j\ge\rho^2/(2K^2)$, hence $q\ge c\rho^2/(2K^2)$. Conversely $D_j\ge\eta$ gives $B\ge2\eta$. Taking $K=\lceil1/\eta\rceil$ yields $\Pr(L\le K)\ge\eta$, since $B\le\Pr(L\le K)+1/(K+1)$. This supplies a concrete finite list of positive events with no auxiliary prime. It remains to show that the list captures uniform mass on every power input. [Level-set boundaries for a different multi-digit estimate](../2026-12-13/what-four-digit-collisions-force-on-every-dilated-superlevel-boundary.md)

## Counting the colors lost at the edges

For a subset $S$ of sites let $Z_S$ be its fair binary sum. Given $X$ and $C$, the entropy of each resampled word is the logarithm of its fiber size. Averaged over $X$ at fixed $C$, this is $|S|\ln 2-H(Z_S)$ for each color class $S$. Independent addition of the complement gives $H(Z_S)\le H(Z)$. Consequently

```math
        H(C,Y\mid X)
        =n\ln k+n\ln 2-\mathbb E_C\sum_{S\text{ a color class}}H(Z_S)
        \ge n\ln k+n\ln 2-knq .
```

Record the destination $L_i$ of the outgoing edge of site $i$, using a separate symbol $\bot$ if there is no edge. The nonzero $a_i$ exclude singleton primitive parts. Thus the sites incident to edges are exactly those where $X$ and $Y$ differ, so $X$ and $L$ determine $Y$. For any particular $L$ with $e$ edges, at most $k^{n-e}$ colorings are compatible with it. Each edge identifies the colors of its two ends and the underlying graph is a forest. Put $\ell=\Pr(L_J\ne\bot)=\mathbb E e/n$. Erasing the colors gives

```math
       H(C,Y\mid X)\le H(L\mid X)+n(1-\ell)\ln k.
```

By subadditivity, binary entropy concavity, and the definition of $B_k$,

```math
       H(L\mid X)\le\sum_i H(L_i\mid X)
                   \le n h(\ell)+n\ell\ln B_k ,
       \qquad h(t)=-t\ln t-(1-t)\ln(1-t).
```

Hence $kq\ge\ln2-h(\ell)+\ell\ln(k/B_k)$. Maximizing $h(t)+t\ln(B_k/k)$ over $0\le t\le1$ gives $\ln(1+B_k/k)$ and proves (1). If no edges occur, no two different full tapes can have the same sum. Any such pair would occur with positive probability when all sites have the same color.

## A test with prescribed neighbor lists

For each $i$ and $X$, rank its possible neighbors by any rule fixed before seeing the coloring and $Y$. Let $R$ be the rank of $D$ under the conditional law in step 3. For every $s>1$,

```math
                 B_k\le \zeta(s)\exp(s\,\mathbb E\ln R).             \tag{2}
```

Indeed $r^{-s}/\zeta(s)$ is a probability law on positive ranks, and entropy is at most cross-entropy. Conditional on $i,X$ the rank uniquely specifies the destination. In particular a bounded expected logarithmic rank certifies a rate whenever the right side of (2) is smaller than the chosen $k$. The ranks can have unbounded support.

For a simpler certificate, suppose each $i,X$ has a list of at most $d$ neighbors and an observed link misses its list with probability $\delta$. Recording the miss indicator and then the destination gives $B_k\le e^{h(\delta)}d^{1-\delta}(n-1)^\delta$. In particular for $k=8d$ and $\delta\le\ln2/\ln(n-1)$, with $n\ge3$, one gets $B_k\le4d$ and $|\Sigma|\ge(4/3)^{n/(8d)}$. The lists may depend on the first word, and a miss can go to any site. All these tests use finite distributions obtained by subset-sum comparisons on color classes. A uniform upper bound on this neighbor count for all eligible prime-power lists remains open.

## Counting isolated sites in a prescribed graph

Fix an undirected graph of maximum degree $d\ge1$ for each first tape $X$, before the colors and the second tape are seen. For each color, take the subgraph induced by the sites of that color where $X$ and $Y$ differ. Let $u$ be the expected number of isolated vertices in these subgraphs divided by $n$. This statistic requires only testing whether another changed site of the same color is present among the prescribed neighbors. Then

```math
       kq\ge\ln2-h(u)-(1-u)\ln(1+d/k).                               \tag{3}
```

Take a rooted spanning tree of each component of size at least two. Mark the isolated sites individually. Given $X$, the individual marks and the endpoints of the forest edges recover all changed sites and hence $Y$. If there are $e$ edges, there are again at most $k^{n-e}$ compatible colorings. Recording at each site the presence of an individual mark costs at most $nh(u)$ in total by entropy concavity. At the other sites the symbol is empty or one of at most $d$ destinations. Subtracting $\ln k$ for each outgoing edge, the entropy cost of a symbol conditional on being unmarked is at most $\ln(1+d/k)$. This follows by assigning weight $1$ to the empty symbol and $1/k$ to each allowed destination and applying the entropy bound from the normalized weights. Averaging over the unmarked fraction gives (3).

At $k=2d$, an isolated fraction at most $1/10$ already gives $q\ge[\ln2-h(1/10)-(9/10)\ln(3/2)]/(2d)>0$. An isolated fraction at most $1/16$ gives $q>0.079/(2d)$. The expression $h(u)+(1-u)\ln(3/2)$ is increasing throughout this range. Both conclusions hold regardless of which sites are isolated or how far they are from other sites in their color class.

A second bound detects any fixed deviation from the isolated fraction for independent tapes. Let $d_i(X)$ be the degree at site $i$ in the graph chosen from $X$ and write $D_{\rm bin}(u\Vert v)=u\ln(u/v)+(1-u)\ln((1-u)/(1-v))$. Then

```math
       u_0=\frac1{2n}\sum_i\mathbb E_X
              \left(1-\frac1{2k}\right)^{d_i(X)},\qquad
       q\ge\frac{D_{\rm bin}(u\Vert u_0)}{k(d+1)}.                  \tag{4}
```

Given the first tape, compare the law of $W=(C,Y)$ with independent uniform color-bit pairs at all sites. Its relative entropy averaged over $X$ is $n\ln(2k)-H(C,Y\mid X)\le knq$. At fixed $X$ the sum of the relative entropies on all closed vertex neighborhoods is at most $d+1$ times the full relative entropy. In the chain rule, each site costs at most its full conditional entropy deficit given all previous sites, and it occurs in at most $d+1$ neighborhoods. In the independent law the site changes with probability $1/2$, and each neighbor has probability $1/(2k)$ of changing and sharing its color, independently conditional on the site's color. This gives the displayed $u_0$. In each neighborhood pass to its isolation indicator by data processing. Joint convexity of binary relative entropy after averaging over sites and $X$ proves (4).

For example, at $k=2d$ Bernoulli's inequality gives $u_0\ge3/8$. If at most $1/3$ of all sites on average are isolated changes, then $q\ge1/[288k(d+1)]$ by $D_{\rm bin}(u\Vert u_0)\ge2(u-u_0)^2$.

For an explicit prime input take $p=257$, the first eight powers of $4$, and index them by $0,\ldots,7$. Here $4^4=-1\pmod{257}$, the order is eight, and $8>257^{1/3}$. For a signed difference $w$, equality of endpoints requires $\sum_{i=0}^3(w_i-w_{i+4})4^i=0\pmod{257}$. Its absolute value is at most $170<257$. Since its integer coefficients have magnitude at most two, the largest nonzero term would dominate the smaller terms. Thus $w_i=w_{i+4}$ for each $i$, also separately on each color class after extending its difference by zeros. Every primitive part is a pair $`\{i,i+4\}`$. The destination of any outgoing edge is determined by its source, giving $B_k=1$. With $k=2$, (1) gives $|\Sigma|\ge(4/3)^4$. Directly each pair contributes independently a digit in $`\{-1,0,1\}`$, and the same dominance estimate gives $|\Sigma|=3^4$.
