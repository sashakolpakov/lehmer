# Random masks of distinct sums and affine covers by progressions

Let $p$ be an $n$-bit prime and $x$ have multiplicative order at least $n$ modulo $p$. Put

~~~math
   F=\{0,\ldots,n-1\},\qquad A_I=\sum_{i\in I}\{0,x^i\},\qquad
   A=A_F,\qquad S=\ln|A|,\qquad s=S/n.
~~~

Use $bA$ for a sum of $b$ copies and $b\cdot A$ for multiplication by the scalar $b$. For small $s$ write

~~~math
             L=\ln(1/s),\qquad \eta=(1+\ln\ln L)/L .
~~~

## Two estimates at every prime

**Random restriction.** Retain sites independently with probability $1/h$ for any integer $h\ge1$ and call the retained set $I$. At sufficiently small $s$,

~~~math
    \boxed{\displaystyle
       0\le S-\mathbb E\ln|A_I|
             \ll S\left(\eta+\frac{\ln h}{L}\right).}                \tag{1}
~~~

The comparison is with the full count of **distinct** readings. It also gives a partition into any fixed number of parts, each retaining log count $`S-O_h(S\eta)`$. It uses a noisy copy of a representative chosen uniformly over distinct readings. The [fair-bit estimate on a random mask](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md) supplies only the conditional entropy in this argument.

**Affine covers.** Fix $`0<\epsilon,\delta<1`$ and an integer $r\ge0$. Take a possibly translated generalized arithmetic progression $`P\subseteq\mathbb F_p`$ of rank at most $r$ with $`|P|\le p^{1-\delta}`$. We allow noninjective parameters and impose no restriction on the steps. There are $`c,c_0,C>0`$ depending only on the fixed parameters such that, for sufficiently large $n$, if

~~~math
      s\le c,\qquad 1\le J\le(1-\epsilon)q,\qquad
      \ln q\le c_0 L/s
~~~

with $J,q$ integers, then

~~~math
   \boxed{\displaystyle
      \#\{a\in A:q a\notin JA+P\}\ge \tfrac12|A|\exp(-C S\eta).}    \tag{2}
~~~

Consequently any fixed $q>J\ge1$ gives **exponential binary growth** at every input admitting such a cover with at most $`|A|^{1-\nu}`$ exceptions, for any fixed $\nu>0$. Indeed take $c$ small enough that $`C\eta<\nu/2`$ and use $`|A|\ge n+1`$. The lower bound on the fraction missed in (2) is $\exp(-o(S))$ along any sequence with $s\to0$.

The target can also be $`P+\sum_j A_{T_j}`$ for arbitrary subsets of the positions with each position in at most $J$ of them. This follows from containment in $P+JA$. In particular one can use several overlapping arithmetic progressions of sites. The exact cover by a single translate is included by taking $r=0$.

## A noisy representative on the retained sites

Use the lattice $\Lambda$ of all integral relations on the powers in $F$. For $u=\ln\sqrt2$ take a greatest-rank minimizer $M\subseteq\Lambda$ of

~~~math
    B=\ln\det M+uk,\qquad k=n-\mathrm{rank}\,M,
~~~

where the determinant is covolume in the real span. We have

~~~math
                S/2\le B\le48S,\qquad k\ll S/L.                      \tag{3}
~~~

The bounds for $B$ follow from the [atom and support comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) since the negative log peak is at most $S$. The bound for $k$ is the [active-site estimate after (6)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) at price $\sqrt{B/n}$, using nesting up to $u$. In particular $\ln(n/B)=L+O(1)$.

Write $`f(v)=\sum_i v_i x^i\bmod p`$ on integer vectors. Choose one binary word for each reading in $A$ and let $U$ be uniform on these chosen words, independently of $I$. Thus $\mathsf H(U)=S$ and $f(U)$ determines $U$. Define $`W_i=0`$ off $I$. At each retained site independently, copy $`U_i`$ with probability $1/2$ and otherwise insert a fresh fair bit. Put $V=f(W)$.

Condition further on which sites use fresh bits. Given $U$ and the two masks, the reading is a translate of the fair sum on those fresh sites. They have independent density $1/(2h)$. By [the random mask bound (1)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers), using that Shannon entropy dominates negative log peak,

~~~math
           \mathsf H(V\mid U,I)\ge B-O\left(S\left(
                         \eta+\frac{\ln h}{L}\right)\right).         \tag{4}
~~~

To estimate the uncertainty in the other direction put $D=U-2hW$. Conditional on $U$ alone the entries of $D$ are independent, have mean $-1/2$ regardless of $U$, and have variance at most $3h$. Indeed the success probability of $`W_i`$ is $`(1+2U_i)/(4h)`$. Hence $`\mathrm{Cov}(D)\preceq3h\,\mathrm{Id}`$ even after averaging over $U$.

Project orthogonally off the span of $M$ by $\pi$ with $k$ orthonormal output coordinates. If $`M_0`$ is the saturation of $M$ in $\mathbb Z^n$, the image lattice $\Gamma=\pi\mathbb Z^n$ has determinant $`1/\det M_0`$. Each projected point permits at most $`[M_0:M]`$ readings under $f$, as in the [projected cube calculation](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube).

The Voronoi cell of $\Gamma$ has radius at most $\sqrt k/2$. In fact any $k$ independent projected coordinate vectors span a sublattice with this covering radius bound, by rounding coefficients and using that the projection is a contraction. Add an independent uniform vector on this cell to $\pi D$. The differential entropy is $`\mathsf H(\pi D)-\ln\det M_0`$ since the cells have disjoint interiors. Its total variance is at most $(3h+1/4)k$. The Gaussian upper bound at given total variance now gives

~~~math
   \begin{aligned}
        \mathsf H(U\mid V,I)&\le\mathsf H(f(D))
               \le\mathsf H(\pi D)+\ln[M_0:M]
           \\ &\le \ln\det M+\tfrac k2\ln(2\pi e(3h+1/4)).
   \end{aligned} \tag{5}
~~~

The first step holds because $f(D)+2hV=f(U)$. In dimension zero use only the index bound. Finally

~~~math
        \mathbb E\ln|A_I|\ge\mathsf H(V\mid I)
                = S+\mathsf H(V\mid U,I)-\mathsf H(U\mid V,I).
~~~

The determinant terms cancel by (4) and (5), proving (1). To get the partition, give each position an independent uniform color from $h$ colors. The expected sum of the nonnegative losses is bounded by $h$ times the error in (1). Some coloring attains at most this sum.

## Opposite completions and division of digits

Choose $h$ with $h\epsilon\ge2$. Use the partition $`I_1,\ldots,I_h`$ just obtained, with

~~~math
                     |A_{I_i}|\ge |A|\exp(-C_h S\eta).
~~~

Let $`B_0=\{a\in A:qa\in JA+P\}`$. Suppose $`2|A\setminus B_0|<\min_i|A_{I_i}|`$. Write $`\sigma_T=\sum_{i\in T} x^i`$ and $`\sigma=\sigma_F`$. Fix any binary representative of $a\in A$ and for each $i$ let $`v_i`$ be its reading outside $`I_i`$. For some $`b_i\in A_{I_i}`$ both

~~~math
             b_i+v_i,\qquad b_i+\sigma_{F\setminus I_i}-v_i
~~~

belong to $`B_0`$. For each of these tests at most $`|A\setminus B_0|`$ choices fail, by injectivity of translation. Subtract the two readings after multiplying by $q$, and sum over $i$. Each site occurs outside exactly $h-1$ colors. Consequently

~~~math
      q(h-1)(2a-\sigma)\in hJ(A-A)+h(P-P).
~~~

Since $-A=A-\sigma$, for a fixed translate $z$ we have

~~~math
    Q\cdot A\subseteq z+ D_0 A+h(P-P),\qquad
    Q=2q(h-1),\quad D_0=2hJ,\quad Q-D_0\ge2q.                         \tag{6}
~~~

The opposite completions retain the factor two on the left. Using one fixed empty completion would require a stronger inequality on $q/J$.

For a nonnegative integer $t$ divide every digit of a reading in $tA$ by $Q$ with remainder. With $b=\lfloor t/Q\rfloor$ this gives

~~~math
          tA\subseteq b z+ (D_0 b+Q-1)A+hb(P-P).
~~~

Here the remainder bound is $Q-1$ even when $t$ is a multiple of $Q$. Iterate while $`t\ge 2Q/(1-D_0/Q)`$. Each replacement decreases the current $t$ by at least $`(1-D_0/Q)t/2\ge t/(2h)`$. Summing the successive quotients $b$ as a geometric series, and using that $0\in P-P$, gives for every $t\ge1$

~~~math
           |tA|\le |(2h Q) A|\, |(2h^2 t)(P-P)|.                     \tag{7}
~~~

The same estimate holds for any nonempty set $P$ satisfying (6). For a progression of rank at most $r$, the second factor is at most $`(4h^2 t+1)^r|P|`$. Indeed split each enlarged difference interval into translates of its original parameter interval before taking the image.

For the first factor use [the projected cube count](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) with digits from zero through $m=2hQ$. Adding the cell of a projected coordinate basis now uses the dilation $m+1$ of the zonotope. Thus

~~~math
       \ln|mA|\le 2\ln\det M+k\ln(m+1)
           \ll_h S\left(1+\frac{\ln q}{L}\right).                     \tag{8}
~~~

With $`c,c_0`$ small this is at most $(\delta/3)\ln p$. Taking $t=\lfloor p^\alpha\rfloor$ for $\alpha=\delta/(4(r+1))$ gives $`|tA|<p`$ by (7). The final argument rules this out at sufficiently small $s$, completing (2) with $`C=C_h`$.

## Why exponentially many copies cover the field at small rates

For each fixed $`0<\alpha<1`$ there is $`c_\alpha>0`$ such that $`s\le c_\alpha`$ implies $`tA=\mathbb F_p`$ for $t=\lfloor p^\alpha\rfloor$ at all sufficiently large inputs. We include the argument at the original width since the [repeated sumset estimate](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md) there uses a longer word for its measure cutoff.

If $`tA\ne\mathbb F_p`$, the [small character lemma (3)](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#a-character-from-small-growth-of-an-arbitrary-set) gives a nonzero $\xi$ with all $\xi v/p$ for $v\in bA$ within $1/16$ of an integer, where $b\ge p^{\alpha/2}$ for large $p$. Indeed the logarithmic growth in that lemma is at most $`\log_2 p`$. For $1\le j\le n$ let $`W_j`$ be the rational span of modular relations on the first $j$ powers with coefficient magnitudes at most $b$, and $`k_j=j-\dim W_j`$. Every integral point of $`W_j`$ is a modular relation. To see this, the centered representatives of $\xi x^i/p$ obey every generating relation over the reals by adding its positive and negative sides separately, staying in $bA$ at every partial sum. Extend by linearity, then reduce modulo one.

In particular $`k_j\ge1`$. Select $`k_j`$ coordinate vectors independent modulo $`W_j`$. Digits from zero to $b$ at these sites give distinct values, so $`(b+1)^{k_j}\le p`$ and $`k_j\le 2/\alpha`$. On $`\lceil n/2\rceil\le j<n`$ the spaces are nonzero and $`W_j+TW_j\subseteq W_{j+1}`$ in polynomial notation. Highest degrees give $`k_{j+1}\le k_j`$. At the [last consecutive equality](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#the-last-pair-of-equal-codimensions), say $w,w+1$, we have $`w=n-O_\alpha(1)`$ and $`W_w`$ is the space of fitting multiples of a primitive polynomial $G$ of degree $`k_w`$, with both end coefficients nonzero. Thus $G(x)=0$ modulo $p$.

Take $`s<(\ln2)/3`$. Since $`|A|<2^w`$, a nonzero signed binary difference belongs to $`W_w`$. Hence $G$ is monic up to sign and has unit constant term by integral divisibility. Every root has modulus at most two by the geometric series bound for that signed difference. Thus the polynomials $G$ form a finite list depending only on $\alpha$. If all roots are roots of unity, $G$ divides a power of $T^a-1$ for bounded $a$, contradicting the order condition. Otherwise some root $\gamma$ has modulus greater than one. Indeed if all roots have modulus at most one, their successive powers give monic integral polynomials with bounded coefficients and hence a finite set of possible roots.

Choose a fixed stride $l=l(\alpha)$ large enough that for every remaining polynomial some root has $`|\gamma|^l>2`$. Binary choices at positions $`0,l,2l,\ldots<w`$ are distinct modulo $p$, since a collision belongs to $`W_w`$ but cannot vanish at $\gamma$ by the largest term. Therefore $S\ge (w/l)\ln2$, a contradiction for sufficiently small $`c_\alpha`$.

This argument leaves open uniform exponential growth without a restriction on the affine cover. At a hypothetical sequence with $s\to0$, (7) and (8) also force $`|(2h^2t)(P-P)|\ge p\exp(-O_h(S))`$ for every fixed $\alpha>0$ and fixed $q,J$ whenever the stated almost-all cover holds, even with unstructured $P$.
