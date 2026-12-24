# Large drops between blocks and the Vinogradov mean value theorem

We refine the [block count (3)](a-power-saving-below-the-transition-from-random-blocks.md#a-word-sampled-with-its-exponential-weight). At one expanding root $z$ with $`g=\ln|z|\ge\eta_0 H`$, where $`\eta_0>0`$ is fixed and $H=\ln M(\beta)\to0$, let $A=\ln(1/g)$. Use the returning signed multiplicity tables with probability proportional to $`W_t`$ in that note, for $`0<t\le H`$. Denote the total size by $k$ and the number of occupied blocks of length $B$ by $`N_B`$.

**Theorem.** For each $\epsilon>0$ there are constants $D,M$ depending only on $`\epsilon,\eta_0`$ with the following property. For each table use the same decomposition into primitive pieces and the same ordered replacement trees as in the block count. On the pieces of size greater than $A$ perform the following cuts.

* At a nonroot internal vertex, divide the modulus of the last child by the modulus of the output. Cut the edge to its parent if the ratio exceeds $g^{-D}$.
* Contract all remaining edges between internal vertices. Each resulting vertex has some number of **direct leaves** and some number of **internal children**, namely inputs across cut edges. A direct leaf contributes one occurrence of a signed site.

Cover every direct leaf belonging to a resulting vertex having at least $M$ direct leaves. All other terms, including all pieces of size at most $A$, are uncovered. Let $`N_{\rm large}`$ count blocks containing a covered site and let $`k_{\rm small}`$ count uncovered terms with multiplicity. Write $L=\ln(1/H)$ and $`Y=nH^2+\mathbb E_t k`$. Uniformly in $n,B,t$,

~~~math
  \boxed{\begin{aligned}
      \mathbb E_t N_{\rm large}
         &\le \epsilon Y/L+C_{\epsilon,\eta_0}Y/(gB),
      \\ \mathbb E_t k_{\rm small}
         &\le C_{\epsilon,\eta_0}(Y/L+nH^2).
  \end{aligned}}                                                     \tag{1}
~~~

The coefficient of $Y/L$ in the first bound can be prescribed before choosing the two constants in the definition of the cover. The second bound allows its own constant to depend on this choice.

## Concentration in a very small disk

Take an integer $d\ge4$, $m=d(d+1)/2$ and $D=2d+1$. Let $`a_1,\ldots,a_{2m}`$ be complex numbers of modulus at least one. For integer $R\ge1/g$, arbitrary $y\in\mathbb C$ and $g$ sufficiently small in terms of $d$,

~~~math
 \#\left\{0\le j_i\lt R:\left|\sum_{i=1}^{2m}a_i z^{j_i}-y\right|
                  \le g^D\right\}
                   \ll_d R^{2m}g^{d/10}.                              \tag{2}
~~~

The estimate is uniform in the angle of $z$ and the sizes of the coefficients.

By the pigeonhole principle on multiples of the angle, take $1\le h\le g^{-1/2}$ such that $w=z^h-1$ satisfies $`g\le|w|\ll\sqrt g`$. The lower bound uses $`|z|^h-1\ge g`$. In each residue modulo $h$ divide the exponents into progressions of length $N=\lfloor g^{-1/(4d)}\rfloor$, extending the final one if necessary. There are $O(R/N)$ progressions as $hN=o(1/g)$. Their starts are nonnegative. After multiplying each coefficient by its corresponding starting power we are reduced to the vectors $`a_i(1+w)^j`$ for $`0\le j<N`$, still with $`|a_i|\ge1`$.

Use a centered Gaussian random vector $G$ in the real plane with covariance $g^{-2D}I$. Its characteristic function at $v$ is $`\exp(-|v|^2/(2g^{2D}))`$, at least $e^{-1/2}$ on the desired disk about zero. Applying this majorant, taking absolute values and using Hölder on the law of $G$ bounds the count in one product of progressions by

~~~math
       e^{1/2}\prod_{i=1}^{2m}
       \left(\mathbb E_G
        \left|\sum_{j\lt N}\exp(\mathrm i\langle G,a_i(1+w)^j\rangle)
                         \right|^{2m}\right)^{1/(2m)}.
~~~

Each moment expands into Gaussian weights on differences between two sums of $m$ terms. If the two lists first differ in their sums of binomial coefficients $\binom j l$ at some $1\le l\le d$, their unscaled difference in complex value has modulus at least $`|w|^l/2`$. Indeed the leading coefficient is a nonzero integer and the remaining tail divided by $`|w|^l`$ costs $`O_d(N^{l+1}|w|)=o(1)`$ by binomial expansion. Thus the contribution of all such pairs is negligible, even after summing over $N^{2m}$ tuples. The other pairs have equal power sums through degree $d$ by triangularity. The [Vinogradov mean value theorem, Theorem 1.1 of Bourgain, Demeter and Guth](https://arxiv.org/pdf/1512.01565) bounds their count by $`O_{d,\tau}(N^{m+\tau})`$ for every $\tau>0$. Translating indices by one leaves the power sum conditions equivalent. Taking $\tau=1/4$ and summing over the progressions proves (2), since $(m-\tau)/(4d)>d/10$.

## The span between cuts

At each internal vertex the children are sorted by decreasing height, where height means log modulus at $z$. The original tree construction gives an output of modulus at most $g$ times the last child modulus. For a contracted vertex $V$ let $`l_V`$ be its number of original internal vertices and $`S_V`$ the sum of the gaps between consecutive child heights at those original vertices. Its inputs consist of its direct leaves and the outputs of its internal children. The following bounds hold.

1. The input heights lie in an interval of length at most $`S_V+D A l_V`$.
2. The output has modulus at most $g^D$ times the smallest input modulus.

For the first bound compare every input to the height of the last child at the top original vertex of $V$. All inputs lie above or at this height, since every replacement lowers the height. Along a path upwards the losses are at most the sums of the consecutive gaps and at most $D A$ for each uncut internal edge. This proves the bound. For the second, the edge at the top is cut or the output is zero.

Write $`L_0=\sum_V l_V`$ and $`S_0=\sum_V S_V`$. The [cost estimates proving (3)](a-power-saving-below-the-transition-from-random-blocks.md#a-word-sampled-with-its-exponential-weight) give

~~~math
        \mathbb E_t(A L_0+S_0)\ll_{\eta_0}
                      nH^2+\mathbb E_t k .                           \tag{3}
~~~

The expected number of terms on pieces of size at most $A$ is $O(nH^2)$ there. Each $V$ meets at most $`2+(S_V+D A l_V)/(gB)`$ blocks through its direct leaves.

Fix a large integer $K$ first. Call $V$ exceptional if its number of direct leaves exceeds $KA$, or $`l_V>K`$, or $`S_V>KA`$, or the number of internal children exceeds $K$. The sum of the numbers of internal children is at most $`L_0`$ by counting edges. By (3) the expected number of exceptional vertices is

~~~math
                   \ll_{\eta_0}\frac{nH^2+\mathbb E_t k}{KA}.         \tag{4}
~~~

The constant in (4) is independent of $D$. For all other vertices the input heights have spread at most $K(D+1)A$.

## Counting vertices with many direct leaves

Take $M=2m$ in the notation of (2). For $d$ sufficiently large depending on $K$, consider a nonexceptional vertex with $s\ge M$ direct leaves and $0\le b\le K$ internal children. Given the internal children in order, each up to translation, we count possible unions at this vertex, up to translation. We claim the count is at most

~~~math
                         g^{-(s+b-1)+d/20}.                           \tag{5}
~~~

The internal structure of the original replacements inside this vertex will be forgotten. Only their resulting sum and the signed multiplicity table are needed at the parent.

Take $R=\lceil(K(D+1)A+3)/g\rceil$. Normalize each input up to translation so its representative has modulus in $[1,e^g)$. For a direct leaf the representative is just its sign. Each actual input is its representative times an integer power of $z$. Translate all the inputs together so the smallest such integer is zero. The height spread shows all the exponents are in $[0,R)$, and the smallest input modulus is less than $e^g$. By the second span bound the resulting sum has modulus at most $e^g g^D$. The proof of (2) allows this factor $e^g$ by enlarging the absolute Gaussian majorant.

Select $M$ direct leaves and order them. The remaining $s-M$ leaves form a signed multiset with at most $\binom{2R+s-M-1}{s-M}$ possibilities. The internal children contribute at most $R^b$ choices. Given these data, use (2) on the selected leaves with all sign choices and target the negative of the already chosen terms. This bounds the total count by

~~~math
       C_d R^{M+b} g^{d/10}
                     \frac{(3R)^{s-M}}{(s-M)!}.
~~~

Every union admits at least one such choice, so no factor for which leaves were selected is needed. To compare with (5), write $j=s-M\le KA$. We have

~~~math
          \frac{(3gR)^j}{j!}
             \le \exp\big(O(KA\ln(D+2))\big).
~~~

This follows from $j!\ge(j/e)^j$ and monotonicity of $x\ln(3e gR/x)$ up to $KA$. Also $(gR)^{M+b}=\exp(o(A))$ for fixed $K,d$. Since $D=2d+1$, choosing $d$ sufficiently large makes $d/20$ larger than $1+O(K\ln(D+2))$ with room to spare. The extra one pays for the translation ignored by counting all $R$ positions. This proves (5).

## Exponential weight for the number of covered vertices

Let $J$ denote the number of nonexceptional vertices with at least $M$ direct leaves. We prove, with an absolute implied constant and an absolute sufficiently small $c>0$,

~~~math
       \sum_{\text{returning tables}} W_{2cg}
                       \exp((d/40)A J)\le \exp(C n g^2).               \tag{6}
~~~

For each primitive piece take its plane tree **before** the cuts. In this tree contract precisely the groups of original vertices corresponding to the $J$ counted vertices, leaving all other original vertices uncontracted. Designate each contracted vertex as marked even if the group was a singleton. For short primitive pieces use their uncontracted trees with no marks. Each remaining internal vertex has arity $a\ge2$. Given its child tables up to separate translations we have the following bounds up to a common translation.

* For an unmarked vertex the [one-root height estimate (9)](the-size-of-a-fiber-seen-from-a-collision.md#a-tree-using-one-conjugate) gives at most $C^a g^{-(a-2)}$ choices. Indeed there are $a-2$ continuing gaps and one finishing gap. It applies at the root as well, and permits repeated sites.
* At a marked vertex $a=s+b$ and (5) bounds the count, including its new weight, by $g^{-(a-1)+d/40}$. Only the ordered list of internal children is needed from the plane order there. The direct leaves are indistinguishable except for their signs and positions, which (5) already counts.

For clarity, no multiplicity from an ordering of the leaves inside a marked vertex is needed. For a fixed compressed tree one can build the **set** of possible signed tables at each marked vertex from its children's tables by taking all possible unions in (5). Parent operations use only these tables. An original primitive piece with its chosen tree is included in this enumeration, and for that compressed tree its exponential weight is determined by the number of marks.

For a tree with $r$ leaves we have $\sum(a-1)=r-1$ over the internal vertices. Each internal vertex saves at least one power of $g$ relative to $g^{-(a-1)}$, since $d\ge40$. There is at least one such vertex. Plane tree choices, marks and leaf signs cost at most $C^r$ with absolute $C$, by depth-first traversal on at most $2r-1$ vertices. Therefore after including at most $n$ translates and the activity $(cg)^r$, the total weighted primitive cost at size $r$ is at most $n(Cc)^r g^2$. Dropping the factorials inside one primitive piece only increases this bound. Choose $c$ small absolutely and sum in $r$. Passing to all tables using the [repeat-count factorials](a-power-saving-below-the-transition-from-random-blocks.md#a-word-sampled-with-its-exponential-weight) proves (6).

Jensen applied at $t$ to $\exp((d/40)A J)(2cg/t)^k$ now gives

~~~math
              \mathbb E_t J\ll_{\eta_0}\frac{Y}{d A} .               \tag{7}
~~~

Indeed the positive part of $\ln(t/(2cg))$ is bounded in terms of $`\eta_0`$, and the normalizer at $t$ is at least one. In particular the implied constant is independent of $K,d$.

The number of covered vertices is at most $J$ plus the number in (4). Using their block span bound, (3), (4) and (7) yields

~~~math
       \mathbb E_t N_{\rm large}
        \le C_{\eta_0}\left(\frac1K+\frac1d\right)\frac Y A
                             +C_{\eta_0}(1+D)\frac Y{gB}.
~~~

Choose $K$ large, then $d$ sufficiently large depending on $K$. Since $A\ge L$ this gives the first bound of (1). For the second bound use at most $`M L_0`$ uncovered terms on the long pieces by counting direct leaves, then apply (3) and add the expected $O(nH^2)$ terms on the short pieces.
