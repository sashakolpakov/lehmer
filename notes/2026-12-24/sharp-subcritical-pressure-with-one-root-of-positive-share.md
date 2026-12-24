# Sharp subcritical pressure with one root of positive share

## The estimate

Let $\beta$ be a nontorsion algebraic unit of log Mahler measure $H\to0$. Suppose that **one** expanding root has log modulus $g\ge\eta H$ for fixed $\eta>0$. There is no restriction on the number, arguments or distribution of the other conjugates.

On a finite set $I$ of integer positions let $`F_I(t)`$ be the Haar mean of $`\exp(t\sum_{j\in I}\Re\chi(\beta^j))`$ over characters of $\mathbb Z[\beta]$. Let $`D_0(t)`$ be the one-circle mean of $\exp(t\cos u)$. Write $`Z_I(z)`$ for the sum of $`z^{|\mathrm{supp}\,w|}`$ over all words on $I$ with letters $0,\pm1$ that read zero at $\beta$.

**Theorem.** For every fixed $`0<\lambda<1`$,

~~~math
 \boxed{\begin{aligned}
       0\le\ln F_I(\lambda H)-|I|\ln D_0(\lambda H)
                        &\ll_{\lambda,\eta} |I| H^5,
       \\ 0\le\ln Z_I(\lambda H/2)&\ll_{\lambda,\eta}|I|H^5 .
 \end{aligned}}                                                       \tag{1}
~~~

In particular $`\ln F_I(\lambda H)/|I|=(\lambda H)^2/4-(\lambda H)^4/64+O_{\lambda,\eta}(H^5)`$ for nonempty $I$. The [direct count at a fixed share](how-far-a-fixed-share-of-the-expanding-roots-controls-signed-returns.md) gave a range depending on the share. To reach every fixed $`\lambda<1`$ we keep a small positive coupling at positions outside a random collection of blocks. This allows us to ignore a small fraction of occurrences even if each of them lies in a different block.

## Words after cancelling opposite signs

Work first on $[0,n)$. Write $L=\ln(1/H)$, $t=\lambda H$, and allow different nonnegative couplings $`T_j`$. Use the normalized integral

~~~math
        G(T)=\mathbb E_\chi\prod_{j=0}^{n-1}
                    \frac{\exp(T_j\Re\chi(\beta^j))}{D_0(T_j)} .
~~~

We use a scalar argument for the constant vector. As in the [normalized expansion](how-far-a-fixed-share-of-the-expanding-roots-controls-signed-returns.md#taking-out-opposite-pairs-before-counting-hit-blocks),

~~~math
   G(T)=\sum_m w_T(m),\qquad w_T(m)=\prod_j d_{m_j}(T_j),
       \quad
       e^{-C v^2}\frac{(v/2)^s}{s!}\le d_{\pm s}(v)
                          \le\frac{(v/2)^s}{s!}\quad(s\ge1),          \tag{2}
~~~

where $`d_0=1`$, $0\le v\le H$, and $m$ runs through all integer words with $`\sum_j m_j\beta^j=0`$. Thus $G\ge1$. Regard $m$ as a table of $`k=\sum |m_j|`$ occurrences, with only one sign at each occupied site. Use probability $`w_t(m)/G(t)`$ and denote its expectation by $`\mathbb E_t`$.

For blocks of width $B=\lceil L^3/g\rceil$ with a possible shorter last block, we need the following estimate. For each fixed $\epsilon>0$ one can specify for each word some blocks, with $N$ the number specified and $`k_0`$ the number of occurrences outside them, so that for all sufficiently small $H$,

~~~math
 \boxed{\begin{aligned}
         L\,\mathbb E_t N &\le \epsilon\,\mathbb E_t k
                                     +O_{\epsilon,\eta}(nH^5),
         \\ \mathbb E_t k_0 &\ll_{\epsilon,\eta}
                         nH^5+L^{-1}\mathbb E_t k .
 \end{aligned}}                                                       \tag{3}
~~~

We explain the use of the [large drop estimate](large-drops-between-blocks-and-the-vinogradov-mean-value-theorem.md). Its proof counts trees using a single root and applies the Vinogradov mean value theorem to the positions attached to a vertex after contraction. The geometric count is independent of the weights. Here are details of how to use it for (2), including the improvement in the error.

* Choose a small absolute $c>0$ and use the auxiliary factorial weight $`\prod_j(cg)^{|m_j|}/|m_j|!`$. Only sign-consistent tables are needed. Every primitive piece of such a table has at least five occurrences, by the [short exclusions for multiplicities](primitive-returns-at-several-expanding-conjugates.md#the-first-correction-to-the-gaussian-moments).
* Use $A=\ln(1/g)$ and declare pieces up to $`C_1 A`$ short, with $`C_1`$ a sufficiently large absolute constant. The rank-one sum for short pieces starts at five and costs $O(ng^5)$ even with weight $e$ per occurrence. For the long pieces the [tree cost bound (5)](a-power-saving-below-the-transition-from-random-blocks.md#a-word-sampled-with-its-exponential-weight) has tail $`n\sum_{s>C_1 A,l\ge1}(Cc)^s g^{1+l/2}=O(ng^5)`$ on increasing $`C_1`$. The same cutoff works for the additional weight on the contracted vertices with many direct leaves, by the geometric tail in the large drop proof. The base of that tail is bounded away from one independently of the required saving per vertex.
* In each resulting Jensen bound compare the auxiliary weights with (2). The extra cost in the logarithm is at most $`(\ln^+(t/(2cg))+Ct^2)\mathbb E_t k=O_\eta(\mathbb E_t k)`$, with a constant independent of the block tolerance. For the expected number of terms on short pieces, removing all binomial choices of one specified piece costs at most a factor $e^{CH^2}$ per removed occurrence over the factorial bound, again by (2). Thus this expectation is $O(nH^5)$, exactly as for the short pieces in [the normalized argument](how-far-a-fixed-share-of-the-expanding-roots-controls-signed-returns.md#taking-out-opposite-pairs-before-counting-hit-blocks).
* Specify the blocks meeting the direct leaves at contracted vertices with sufficiently many direct leaves, on long pieces only. The bounds of the large drop argument now have $nH^5$ in place of $nH^2$. Since $A\sim L$ and $1/(gB)\le L^{-3}$, choosing the tolerance there sufficiently small gives (3). In particular the possibly large constant multiplying $1/(gB)$ is harmless.

## Two positive couplings on the same set of positions

Choose $`\lambda<\lambda_1<\lambda_2<1`$. Use a small constant $`\lambda_0\in(0,\lambda)`$ such that

~~~math
                         \ln G(\lambda_0 H)\ll_\eta n H^5 .           \tag{4}
~~~

This follows by summing the primitive factorial weights at this small activity as in the proof of (3), even without the extra costs. We may take $`\lambda_0<2c\eta`$.

Independently on each block choose coupling $`\lambda_1 H`$ at every site of that block with probability $H^6$, and otherwise use $`\lambda_0 H`$. Write $J$ for the union of the higher blocks. For every realization,

~~~math
       \ln G(T)\le \ln G(\lambda_0 H)+ C_{\lambda,\eta}|J|H^{1+\delta}
                                                                         \tag{5}
~~~

for some fixed $\delta>0$. Indeed, in the unnormalized integral, the derivative with respect to any single coupling is the tilted mean of its cosine. By [monotonicity and comparison with the pressure derivative](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character) this is at most $`P'_+(\lambda_1 H)`$, where $P(t)$ is the limiting log of $F$ per position. Convexity and [the power saving (1)](a-power-saving-below-the-transition-from-random-blocks.md#one-expanding-root-carrying-a-positive-share) give

~~~math
         P'_+(\lambda_1 H)
                \le \frac{P(\lambda_2 H)}{(\lambda_2-\lambda_1)H}
                \ll_{\lambda,\eta} H^\delta
~~~

for fixed intermediate parameters. The normalizing factors only reduce the increment. This proves (5). Since $B H^{1+\delta}=o(1)$, for a block of length $b\le B$ the log mean of its exponential factor in (5) is at most $O(H^6 b H^{1+\delta})$. Independence and (4) yield

~~~math
                           \ln\mathbb E_T G(T)\ll n H^5 .             \tag{6}
~~~

For the lower bound fix a word $m$ under the law at $t=\lambda H$. The probability that all its $N$ specified blocks get the higher coupling is $H^{6N}$. On this event every occurrence in these blocks gains the factor $`\lambda_1/\lambda`$ in the factorial estimate. Every other occurrence gets at least the factor $`\lambda_0/\lambda`$. In (2) the total exponential error in the ratio is at most $CH^2 k$ in the logarithm. Thus, putting $`\alpha=\ln(\lambda_1/\lambda)>0`$ and $`C_0=\ln(\lambda_1/\lambda_0)`$,

~~~math
      \mathbb E_T w_T(m)\ge w_t(m)
             \exp\big((\alpha-CH^2) k-C_0 k_0-6 L N\big).
~~~

Sum over the words and use Jensen under $`\mathbb E_t`$ to obtain

~~~math
       \ln\mathbb E_T G(T)\ge \ln G(t)+(\alpha-CH^2)\mathbb E_t k
                     -C_0\mathbb E_t k_0-6L\mathbb E_t N .            \tag{7}
~~~

Choose $`\epsilon<\alpha/24`$ in (3), and only then take $H$ small enough to absorb the term with coefficient $`O_{\epsilon,\eta}(C_0/L)`$. Equations (3), (6) and (7) give

~~~math
             \boxed{\displaystyle
                 \ln G(t)+(\alpha/2)\mathbb E_t k\ll nH^5.}           \tag{8}
~~~

The low coupling in (4) is important because it costs only a fixed amount per uncovered occurrence in (7). Requiring the randomly chosen blocks to cover those occurrences would cost a multiple of $L$ for each isolated one.

Divide by $n$ and pass to the limit to get $`P(\lambda H)-\ln D_0(\lambda H)\ll H^5`$. On any mask, the log unnormalized integral is at most $`|I|P(\lambda H)`$ by the [single-site insertion bound](a-power-saving-below-the-transition-from-random-blocks.md#the-cost-of-omitting-a-random-half-of-the-blocks). This gives the first line of (1). For the second, use the first at any slightly larger fixed $`\lambda'<1`$. The coefficients $`d_{\pm1}(\lambda'H)`$ are at least $\lambda H/2$ eventually, by (2), and all other coefficients are nonnegative.

## Removing all short returns to any fixed order

In fact the random block argument gives a stronger conclusion. Fix an integer $R\ge5$. In each of the expansions $G$ and $Z$ call a nonempty returning submultiset short if it uses fewer than $R$ occurrences. All submultisets inherit their signs. Let a subscript $\mathrm{short}$ mean that the word can be partitioned into short returns, and a subscript $\mathrm{free}$ that it has no short return. Include the empty word in both counts and count each word once. For general masks $`G_I(t)=F_I(t)/D_0(t)^{|I|}`$. At $t=\lambda H$ we have

~~~math
 \boxed{\begin{aligned}
    0\le \ln G_I(t)-\ln G_{I,\mathrm{short}}(t)
                    &\le\ln G_{I,\mathrm{free}}(t)\ll_{R,\eta,\lambda}|I|H^R,
    \\ 0\le \ln Z_I(t/2)-\ln Z_{I,\mathrm{short}}(t/2)
                    &\le\ln Z_{I,\mathrm{free}}(t/2)\ll_{R,\eta,\lambda}|I|H^R .
 \end{aligned}}                                                       \tag{9}
~~~

This reaches any fixed $`\lambda<1`$ in the [earlier estimate at a small fraction of the log measure](all-fixed-orders-at-a-positive-fraction-of-the-log-measure.md), assuming one root of positive share.

To prove the first inequality chain, peel off short returns deterministically. The weights are submultiplicative for sums of same-sign counts. Indeed $`d_{a+b}(t)\le d_a(t)d_b(t)`$ for positive integers $a,b$ by (2) and $\binom{a+b}a\ge2$ for small $H$. In the signed case peeled parts are disjoint. Also $`Z_{I,\mathrm{free}}(t/2)\le G_{I,\mathrm{free}}(\lambda'H)`$ for any slightly larger fixed $`\lambda'<1`$, eventually. It remains to bound $`G_{I,\mathrm{free}}(t)`$.

First take the full interval. Restrict the law at $t$ in the proof of (3) to free returns, dividing now by $`G_{\mathrm{free}}(t)\ge1`$. The estimates (3) apply with $nH^R$ throughout in place of $nH^5$. Indeed all primitive pieces have size at least $R$. Begin the rank-one sums at $R$, take $`C_1`$ large enough in terms of $R$ in the two geometric tails and use that removing a piece from a free word leaves another free word. The auxiliary $c$ can still be chosen absolutely small. In particular,

~~~math
                G_{\mathrm{free}}(\lambda_0 H)\le e^{O_R(nH^R)}.
~~~

Use the random couplings of (5) with block probability $H^{R+1}$. The upper bound (5) still applies to the full integral. The peeling inequality gives

~~~math
          \ln\mathbb E_T G(T)
             \le \ln G_{\mathrm{short}}(\lambda_0 H)+O(nH^R).         \tag{10}
~~~

For the lower bound we must restore the short words. For each free word $m$ exclude its support and all sites occurring with any of those sites in a primitive piece of size below $R$. There are at most $`O_R(k)`$ excluded sites by the rank-one count, since one occurrence fixes the translation. On the complement the short count at $`\lambda_0 H`$ is at least

~~~math
              G_{\mathrm{short}}(\lambda_0 H)\exp(-O_R(k H^5)).
~~~

Indeed decompose a short word into short primitive pieces and remove every piece touching the excluded sites. The possible removed multisets have total product-weight sum at most $`\exp(O_R(k H^5))`$ by multiplying geometric series, since each excluded site meets boundedly many pieces of weight $`O_R(H^5)`$. Submultiplicativity gives the claimed comparison.

Add any such complementary short word to $m$. The result uniquely determines both words. The union of the supports of all short primitive pieces present in it is exactly the support of the added word, since no such piece can mix the supports and none is contained in $m$. The weights multiply by disjointness, and the added word has at least its low-coupling weight under $T$ since (2) gives $`d_s(\lambda_1 H)/d_s(\lambda_0 H)\ge e^{-CH^2}(\lambda_1/\lambda_0)^{|s|}\ge1`$ eventually for all $s\ne0$. Thus the lower bound (7) now gains $`\ln G_{\mathrm{short}}(\lambda_0 H)`$, uses $`\ln G_{\mathrm{free}}(t)`$ in place of $\ln G(t)$ with expectations under the free law, and pays an extra $`O_R(H^5)\mathbb E_t k`$. The coefficient $6$ becomes $R+1$. Compare with (10) and take $\epsilon$ small depending on $R,\alpha$. This proves $`\ln G_{\mathrm{free}}(t)\ll n H^R`$.

For a finite mask $I$ repeat this argument directly with $n$ in every volume cost replaced by $`|I|`$. In the tree sums each translation class has at most $`|I|`$ placements, by anchoring one fixed leaf. In the random block estimate the contribution from a block meeting $I$ in $b$ sites is $O(H^{R+1}bH^{1+\delta})$ in (10), with $b\le B$ and the sum of the $b$ equal to $`|I|`$. No density assumption enters. This proves (9).

## Consequences at the critical subset size

Let $r\sim K nH^2$ for fixed $K>0$ and assume $D\ln(20n)=o(r)$ for degree $D$. For a uniform $r$-subset $A$ of the first $n$ sites, let $B(A)$ be the size of its class of equal sums. For every fixed real $\theta$ we now have, assuming only that one expanding root has $g\ge\eta H$,

~~~math
        \boxed{\displaystyle
        \frac1r\ln\mathbb E B(A)^{1+\theta/L}\longrightarrow
             \Psi(4K e^\theta),\qquad
       \Psi(x)=\begin{cases}
                  0&x\le1,
                  \\ \ln x-1+1/x&x>1 .
               \end{cases}}                                           \tag{11}
~~~

Indeed the [proof by interpolation](the-size-of-a-fiber-seen-from-a-collision.md#interpolating-the-two-counts) uses tightness only to ensure $g\gg H$ for the chain cost and to have $`\ln Z_{[0,n)}(\lambda H/2)=o(r)`$ for every fixed $`\lambda<1`$. Equation (1) gives the second input. All the other estimates and the lower bound there are unchanged. For a uniform ordered pair $(A,A')$ with equal sums, $`|A\setminus A'|/r`$ and $\ln B(A)/(rL)$ therefore both converge in probability to $`(1-1/(4K))_+`$.

The [rank estimate at every exponential rank](the-largest-classes-at-every-exponential-rank.md#a-bound-with-no-restriction-on-the-roots) now also holds with equality in (1) there under $g\ge\eta H$, including throughout the larger range $r=nH^{2+o(1)}$ with the stated degree condition. Indeed $`E=O_\eta(1)`$ there and the pressure bound is quadratic. Both conclusions apply in the original prime cycle on every reduction preserving binary sums.

The remaining case for extending (1) to arbitrary root distributions is $g/H\to0$. Even the sharp transition (11) is a necessary behavior along a hypothetical small-measure sequence with a root of positive share. It does not establish a positive lower bound for the measure.
