# Disjoint sets that recover the same powers after puncturing

Write $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ and let $x\in\mathbb F_p^\times$ have order at least $\lceil\log_2p\rceil$. Let $N$ be the number of ordinary binary sums on the first $a$ powers and set $s=\ln N$, $h=s/a$. Along any sequence with $h\to0$, fix $0<\sigma<\theta<1$. One can find $K=\lfloor h^{-\sigma}\rfloor$ disjoint sets of original positions satisfying the following conditions.

- Each set has at most $a h^\theta$ positions. Together they occupy at most $a h^{\theta-\sigma}$ positions.
- For every position $i$ outside their union **each set separately** contains a signed representation of $x^i$ on at most $O_\theta(s/\ln(1/h))$ positions. All positions used are strictly greater than $i$. The same $K$ sets serve every such $i$.
- The coefficients of each representation also recover $P(i)$ from the values at the positions used, as an exact integer or real identity, for every polynomial $P$ of degree at most $L$. One may take the largest nonnegative integer $L$ with $L(L+3)\ln(2a)/2\le s$.

The sets can all be chosen inside **any prescribed subset** of the positions with size exceeding $a h^{\theta-\sigma}$. The same conclusion then applies to every retained position outside their union. Thus one can discard an arbitrary fixed fraction before finding disjoint sets that recover all but $o(a)$ of the remaining powers. The estimates use the ordinary support on the original full prefix. Small weighted-mask density also implies $h\to0$ by the dissociated-rank and Sauer bound. For an admissible prime sequence the known unconditional bound $s\gg a(\ln\ln a/\ln a)^3$ implies $L\to\infty$. [Weighted-mask and support comparison](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md) · [Unconditional short-prefix estimate](how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

## A finite condition in terms of one Hamming layer

Let $T$ be the retained set and choose positive integers $t\le b\le a$, $K$, and an integer $L\ge0$. It suffices that

```math
 |T|>K(b-1),\qquad
 \binom bt > N\prod_{\ell=1}^L (1+t(a-1)^\ell).                        \tag{1}
```

The resulting sets have at most $b-1$ members each. Each representation at a covered position $i$ has the form

```math
        x^i=\sum_{j\in A}x^j-\sum_{j\in B}x^j,
        \qquad |A|=|B|+1\le t,                                           \tag{2}
```

with $A,B$ disjoint, all their sites in the chosen set, and $j>i$ at every site. Replacing $x^j$ in (2) by $P(j)$ gives the polynomial assertion. In particular each representation still works when all the positions outside that chosen set are unavailable.

Call a set of positions admissible for this proof if for every $u\le t$ its $u$-element subsets are distinguished by the tuple

```math
           \left(\sum_j x^j,\ \sum_j j,\ldots,\sum_j j^L\right).
```

The first entry is in $\mathbb F_p$ and the remaining entries are integers. At $L=0$ keep just the first entry. This property is hereditary. Every admissible set has at most $b-1$ positions, since the number of tuples at $u=t$ is at most the right side of the second inequality of (1).

Read $T$ in decreasing order, placing each position in the first existing bin to which it can be added while retaining admissibility. Start a new bin when all existing bins reject a position. By (1) this creates at least $K+1$ bins. Use the first $K$ bins as the required sets. Every position outside them was rejected by each of them at its time of arrival. Adding it to a rejecting bin caused some two $u$-element subsets with $u\le t$ to have the same tuple. Exactly one of the two contains $i$. If neither did, they already contradicted admissibility. If both did, removing $i$ would give the same contradiction in layer $u-1$. Cancel common positions and isolate $i$. This proves (2); equality of the integer entries supplies the moments through degree $L$, with the zeroth moment furnished by the equal layer. Each used site was read earlier, proving the strict ordering. [Disjoint one-sided representations from ordinary dissociated sets](disjoint-one-sided-representations-of-one-in-a-slow-power-list.md)

To obtain the asymptotic bounds take $b=\lfloor a h^\theta\rfloor$, $K=\lfloor h^{-\sigma}\rfloor$, and

```math
      t=\left\lceil\frac{4s}{(1-\theta)\ln(1/h)}\right\rceil .
```

The $a$ distinct powers and zero give $s\ge\ln(a+1)$, hence $s/\ln(1/h)\ge1$ eventually. Consequently $t/b\to0$ and $\ln(b/t)\ge(1-\theta-o(1))\ln(1/h)$. The elementary estimate $\binom bt\ge(b/t)^t$ gives log layer size at least $(4-o(1))s$. On the other side of (1), $t\le a$ and $\ln(1+t(a-1)^\ell)\le(\ell+1)\ln(2a)$ for $\ell\ge1$. Our choice of $L$ gives log tuple count at most $2s$. This proves (1) for every sufficiently large member of the sequence.

## A one-sided test at each individual position

There is also a conclusion for **every** position of the original prefix, including the endpoints. Each has $K$ pairwise disjoint sparse representations with the same moment property, all lying strictly on one side of that position. Here the sets used by different positions may vary. Apply (1) to the first $\lfloor a/2\rfloor$ positions and take any position outside the $K$ bins. Shifting all of its representations gives $K$ disjoint ways of representing one using positive offsets below $a/2$. Polynomial reproduction on the offsets follows by translating the polynomial argument. This supplies the required one-sided representations for each target in the first half of the prefix. Apply the same construction to $x^{-1}$ and reverse all offsets for targets in the other half. The ordinary support bound remains $N$ after inversion because reversal followed by scaling identifies the full binary sums.

In particular deleting fewer than $K$ potential helper sites leaves at least one of these sparse formulas for **any specified target**. A proof that some site at infinitely many alleged slow inputs fails this necessary condition would rule those inputs out. Whether every eligible multiplier admits a positive weighted-mask fraction remains open.

## A test using the conjugates after polynomial subtraction

At this short prime width, all signed equalities at $x$ lift simultaneously to one noncyclotomic monic irreducible $f$, if there is any collision. Under the small-support hypothesis collisions occur, and for every complex root $\gamma$ of $f$ all the constructed formulas hold at $\gamma$. The same signed coefficients therefore reproduce every sequence

```math
          z_j=P(j)+\sum_{f(\gamma)=0}c_\gamma\gamma^j,
                        \qquad \deg P\le L,
```

where the coefficients and $P$ can be complex. For each target $i$, write $`z^*_{i,1}\ge\cdots\ge z^*_{i,a-1}`$ for the decreasing rearrangement of the other $|z_j|$, followed by zeros. Put $w=2t-1$. For every integer $0\le e<K$,

```math
         (K-e)|z_i|\le\sum_{r=e+1}^{e+(K-e)w} z^*_{i,r}.                \tag{3}
```

Indeed delete $e$ positions carrying the largest magnitudes outside $i$. At most $e$ of its disjoint representations use a deleted site. Choose $K-e$ surviving representations and apply the triangle inequality to each. They use at most $(K-e)w$ distinct undeleted sites. This proves (3) including ties. Thus no choice of polynomial background or combination of conjugates can concentrate at one site after the next $e$ largest coordinates are removed, beyond the explicit bound (3). With arbitrary errors on fewer than $K/2$ sites, the majority of the $K$ predicted values reconstructs the exact value at each target. [Simultaneous short-prefix lifting](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## One heavy fiber suffices by Hamming packing

Let $E$ be minus the natural logarithm of the largest ordinary endpoint probability for independent fair bits on all $a$ powers. The recovery and puncturing conclusions above also hold with $s$ replaced throughout their rate estimates by $E$, with $h=E/a$. This can be applied without knowing the total number of endpoints. In this version take the largest nonnegative $L$ such that $(L+1)(L+2)\ln(2a)/2\le 2E$. Along the admissible prime sequences the degree tends to infinity as before by short-prefix lifting and the binary atom bound. [Binary atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Specifically, in the finite condition (1) the second inequality may be replaced by

```math
         \sum_{j=0}^t\binom bj>e^E\prod_{\ell=0}^L(1+a^{\ell+1}).       \tag{4}
```

Augment each original reading by the cardinality and the sums of the powers of the indices through degree $L$, all over the integers. There are at most $D=\prod_{\ell=0}^L(1+a^{\ell+1})$ possible values for these additional readings, so the largest augmented endpoint probability is at least $e^{-E}/D$. Its restriction to any bin has at least this large a peak, since the remaining independent bits act by convolution. If a $b$-site bin is admissible in the sense of the finite proof, each augmented endpoint fiber there has minimum Hamming distance at least $2t+2$. Indeed two members have equal cardinality, and a pair at distance at most $2t$ would give two distinct disjoint subsets in the same layer of size at most $t$ with equal tuples. The Hamming balls of radius $t$ about members of this fiber are therefore disjoint in the full $b$-dimensional binary cube. The peak is at most the reciprocal of the Hamming volume on the left of (4). This contradicts (4), so all bins have fewer than $b$ sites as required.

For the asymptotics use $b,K,t$ from the earlier proof with $E$ in place of $s$. One has $E\ge (\ln2/\ln3)\ln a$. In fact a maximal dissociated set of size $d$ spans every power as a signed sum on that set, so $3^d\ge a$ by distinctness. Conditioning on the other bits gives $E\ge d\ln2$. Thus $E/\ln(1/h)$ stays bounded below when $h\to0$, $L=0$ is allowed eventually, and the floor and ceiling estimates still hold. The logarithm of the left side of (4) is at least $(4-o(1))E$ by its $j=t$ term. The right side has logarithm at most $3E$ by the choice of $L$. This proves the one-heavy-fiber version, including (3) and robustness against lost helper sites.
