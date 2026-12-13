# Exponentially many disjoint multiplicative translates of the ordinary subset sums

Write $`A=S_n(x)\setminus\{0\}`$ for the nonzero sums of subsets of $1,x,\ldots,x^{n-1}$ in the minimizing prime field. Let $b_j=1+x^j$, $V_T=\prod_{j\in T}b_j$, and put $k=\lfloor n/3\rfloor$. Let $I$ consist of the first $k$ positive indices $j<n$ with $\varphi(2j)\ge501n/1000$. There are enough such indices for every sufficiently large $n$. On a permissible strengthened choice of the minimizing primes the following statements hold simultaneously.

* Among the $2^k$ masks $T\subseteq I$, the ones for which $V_T\in A$ are exactly the empty set and the $k$ singletons. More strongly, $A\cap V_TA$ is empty for every $|T|\ge2$.
* There is an explicit binary linear code $`\mathcal C\subseteq\{0,1\}^I`$ of size at least $2^k/(2(k+1))$ such that all sets $V_TA$ for $T\in\mathcal C$ are pairwise disjoint. In particular the products in this family are themselves distinct.
* For every nonzero scalar $s$, the masks with $sV_T\in A$, if nonempty, consist of a common set of compulsory indices with at most one additional index per mask. This still holds inside the full $n-1$ bit cube after arbitrarily fixing the other bits.

These conclusions hold outside an explicit exceptional set of dyadic primes of size at most $2^{0.998n}$, among all primes and marks satisfying the original minimizing hypotheses. This exclusion is compatible with the simultaneous exact minimum and with the construction in which the binomials generate the whole group. The exclusion of each two-factor product from $A/A$ already holds at every sufficiently large original minimizing mark. [Original minimum](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md) · [Generation in the prime field](ordinary-subset-sums-in-every-small-multiplicative-quotient.md)

## A linear number of indices with large primitive factors

Put $f(j)=j/\varphi(2j)=\prod_{q\mid j,\ q\text{ odd prime}}(1+1/(q-1))$. Its mean is
```math
 F=\prod_{q\text{ odd prime}}\left(1+\frac1{q(q-1)}\right)
 \le\exp\left(\sum_{m\ge1}\frac1{(2m+1)2m}\right)=e/2 .
```
Indeed $f(j)=\sum_{b\mid j}g(b)$ where $g$ is supported on odd squarefree integers and $g(b)=\prod_{q\mid b}1/(q-1)$ there. The series $\sum_b g(b)/b$ converges to $F$. If $f_R$ is obtained by retaining primes through $R$, the upper mean of $f-f_R$ is at most the tail over $b$ with a prime divisor above $R$, since at most $n/b$ multiples occur through $n$. Write this bound as $\eta_R\to0$.

For the constant used below, improve the bound on $F$ by omitting the terms at 9 and 15 and retaining the exact logarithm of the Euler factor at 3. This gives
```math
 \log F\le1-\log2-1/72-1/210-(1/6-\log(7/6))<0.276 .
```

For any fixed $0<\theta<1$ the upper limiting proportion of $j<n$ with $\varphi(2j)<\theta n$ is at most $\theta F$. To see this fix $\delta>0$ and discard $f-f_R>\delta$, at a cost at most $\eta_R/\delta$. At the remaining exceptional indices $j/n<\theta(f_R(j)+\delta)$. In each residue class of the fixed period of $f_R$, the fraction of its elements satisfying this last inequality is at most $\theta(f_R(j)+\delta)+o_R(1)$. Average over the residue classes, let $R\to\infty$, then let $\delta\to0$. For $\theta=501/1000$ the complementary lower density is at least $1-(501/1000)e^{0.276}>1/3$. Every qualifying $j$ exceeds $n/2$ because $\varphi(2j)\le j$.

Let $\alpha$ be the native unit at the mark, $H=\log M(\alpha)$ and $d=[\mathbb Q(\alpha):\mathbb Q]\le\log n$. Write $D_{2j}$ for the product of the primitive ideal norm contributions to $\Phi_{2j}(\alpha)$ supported on residue characteristics prime to $2j$. For every $j\in I$, uniformly,
```math
 \log D_{2j}\ge(1-o(1))\varphi(2j)H
                \ge(501/1000-o(1))nH .
```
The contributing prime ideals are disjoint for different $j$. Each divides $1+\alpha^j$ to at least the indicated valuation and divides no other $1+\alpha^i$ for $i\in I$. Indeed divisibility would require $i$ to be an odd multiple of $j$, and the interval contains no two such distinct integers. Each nonzero ordinary native endpoint $a$ is integral with $\log|N(a)|\le(n-1)H+d\log n=(1+o(1))nH$. It cannot carry the full primitive contributions of two different indices in $I$. [Primitive norm estimates on the whole upper half of the word](a-single-product-of-two-term-sums-at-the-minimizing-prime.md#points-of-exact-period-and-primes-of-exact-multiplicative-order)

Already at every original minimizing mark, if residues $a,b\in A$ satisfied $a b_j b_i=b$ for distinct $i,j\in I$, the same equality would hold for their native lifts. Indeed the finite native atom bound gives $(1-e^{-2H})/2\le (\log b_w)/w\le(\log 2)/4$, where $b_w$ is the exact short-prefix minimum. At $H=\log(5/4)$ the left side equals $9/50>(\log2)/4$. Thus $3H\le3\log(5/4)<\log2$. The difference of the two native sides, if nonzero, has norm at most $(5n)^d\exp(3nH)<p$. Equality would charge two primitive contributions to $b$, which is impossible. More generally the same proof excludes $aV_T=b$ whenever $T\subseteq I$, $|T|\ge2$, and $(2^{|T|}+1)^d n^d\exp((|T|+1)nH)<p$. [Native atom bound and the short minimum](counting-ordinary-sums-over-arithmetic-progressions-at-the-minimizing-multipliers.md)

## Lifting every comparison on the whole packet

The native ordinary support has at most $K=(1.17629)^n 2^{O(\log n)}$ distinct endpoints for sufficiently large prefix width $w$. Indeed at the fixed degree-ten Lehmer unit with measure $\lambda=1.1762808\ldots$, the archimedean word-box bound gives $b_w\le (2w+1)^{10}\lambda^w\le(1.17629)^w$ for all sufficiently large $w$. Concatenate minimizing blocks of width $w$ and allow all bits in the remaining block of length less than $w\le\log n$. [Measure of the comparison polynomial](https://wayback.cecm.sfu.ca/~pborwein/PAPERS/P184_1.pdf#page=1)

There are $n^{O(1)}$ possible minimal polynomials of the native lift in the signed dictionary of degrees at most $\log n$. For each such candidate satisfying the height and support bounds, fix a representative binary word for every native endpoint. Comparisons $aV_T=bV_{T'}$ are tested after canceling the common binomials. There are at most $K^2 3^k$ tests per candidate because each index is then on the left, the right, or neither. Each nonzero native difference in these tests is an algebraic integer of log absolute norm $O(n^2+dn)$, by bounding the powers in its factors at each conjugate. It thus has $O(n)$ rational prime divisors in the dyad $2^n<p<2^{n+1}$. Since $k\le n/3$, the total excluded primes are bounded by
```math
 n^{O(1)}(1.17629)^{2n}3^{n/3}<2^{0.998n}
```
for large $n$. At other primes every such comparison that is equal at $x$ also holds at $\alpha$. All modular factors are nonzero by the order of $x$. All nonzero ordinary endpoints have unique native values by full-width faithfulness. The exceptional count is negligible even compared to the sifted prime count in the strengthened construction. One can require the final disjointness and mask conclusions as additional finite tests when choosing the prime. [Related lifting argument for sparse changes anywhere in the word](how-many-binomial-masks-share-one-rescaling-of-the-ordinary-word.md)

## The fibers and the disjoint translates

Fix a nonzero modular target with at least one representation $aV_T$, $a\in A$. After lifting, all its representations give the same native value $z$. Let $U$ be the union of the represented index sets $T$. For any one representation $z=aV_T$ and any $j\in U\setminus T$, choose another representation using $j$. That representation makes $z$ divisible by the full primitive ideal contribution at $j$. No factor at an index of $T$ can contribute there, so the ordinary factor $a$ carries this contribution. The norm inequality gives $|U\setminus T|\le1$ for each represented mask. Thus all masks are $U$ or a single deletion from $U$. In particular there are at most $k+1$ representations, since fixing the mask determines $a$.

If the target itself lies in $A$, it has the representation with empty $T$. This forces $|U|\le1$ and excludes every representation by two or more binomials. Since $1\in A$ and each individual $b_j$ belongs to $A$, the claimed list of ordinary masks follows. For any scalar $s$ apply the fiber description to the target $sV_I$. Its representations by an ordinary value $sV_T$ use the complementary mask $I\setminus T$. Taking complements gives the compulsory-set assertion. Thus even after conditioning on arbitrary values of every bit outside the packet, the chance that a fair squarefree product lies in a given multiplicative translate of $A$ is at most $(k+1)2^{-k}$.

Two masks representing the same target differ in at most two positions. Let $r=\lceil\log_2(k+1)\rceil$ and choose $k$ distinct nonzero column vectors in $\mathbb F_2^r$. The kernel of the matrix with those columns is a binary code of minimum distance at least three and size at least $2^{k-r}$. Taking its codewords as masks proves disjointness. Consequently for every $E\subseteq A$ the map $(a,T)\mapsto aV_T$ from $E\times\mathcal C$ into the multiplicative group is injective.

This also gives an exact spectral identity for a walk made from one squarefree mask. Let $Q$ average translations by $V_T$ for uniform $T\in\mathcal C$, let $P_A$ project onto functions supported on $A$, and use counting measure on the group. Pairwise disjoint translates imply orthogonality of the translated copies of every function supported on $A$. Consequently
```math
 P_AQ^*QP_A=|\mathcal C|^{-1}P_A.
```
This provides exponentially many directions taking the entire ordinary set to disjoint locations. It also identifies a family on which trying to count additional ordinary outputs cannot prove exponential growth. The required positive lower bound on $n^{-1}\log |S_n(x)|$ remains open.

For comparison, the count of disjoint translates without a restriction on the coordinates used follows by greedy selection. From a product set of size $|V|$, each chosen translate of $A$ excludes at most $|A/A|$ scalars, hence one obtains at least $|V|/|A/A|$ disjoint translates. The packet result identifies the colliding masks in every translate of one specified coordinate cube, including the precise obstruction on the untranslated cube.
