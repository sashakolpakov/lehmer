# How many binary sums a small progression forces at every prime

Fix a rank $`r\ge1`$, a visit fraction $`0<\eta\le1`$ and a size exponent $`0\le\theta<\eta`$. A translated progression in $`\mathbb F_p`$ is a set
```math
 B=g_0+\{v_1g_1+\cdots+v_rg_r:0\le v_i\lt L_i,\ v_i\in\mathbb Z\}.
```
Use its actual cardinality, allowing coincidences in this presentation. Write $`J=\{0\le j<w:x^j\in B\}`$ and assume $`|B|\le p^\theta`$ and $`|J|\ge\eta w`$. A set of sites is dissociated if its binary sums are all different. Put $`D=\lceil8(r+2)/(\eta-\theta)\rceil`$.

* For each fixed $`C>0`$, at **every** sufficiently large prime with $`\mathop{\mathrm{ord}}_p(x)>2D^2`$ and every width $`w\to\infty`$ satisfying $`w\le C\ln p/\ln\ln p`$, there are at least $`c_{r,\eta,\theta,C}w`$ dissociated sites **among the visits**. In particular the ordinary support and the support on the visits both have exponential size, and their largest fair-word atoms are exponentially small. This includes $`w=\lfloor\log_2\lceil\log_2p\rceil\rfloor`$.
* At the full logarithmic width $`n=\lceil\log_2p\rceil`$, with the same order cutoff and visit hypotheses at width $`n`$, the negative logarithm of the largest ordinary atom is at least $`c_{r,\eta,\theta}n\ln\ln n/\ln n`$. The logarithm of the support on the visits satisfies the same lower bound up to an $`\eta/2`$ factor.

The earlier progression theorem obtains a fixed positive exponent at the full logarithmic width for $`\theta<1`$ after excluding a power-saving number of primes. Here the short-width result has a fixed positive exponent without prime exclusions, and the all-prime full-width estimate improves the unrestricted cubed logarithmic rate. [Earlier progression theorem](../2026-12-13/dense-visits-to-bounded-rank-progressions-force-exponential-binary-growth.md) · [Unrestricted estimate and every-prime inverse](../../research/lehmer-mahler-measure/lifting-small-geometric-binary-fibers-at-every-prime.md)

## Affine rank from the size of the progression

Let $`\alpha`$ be an algebraic integer of degree $`d`$ with an evaluation homomorphism $`\mathbb Z[\alpha]\to\mathbb F_p`$ sending it to $`x\ne0`$. Set $`H=\ln M(\alpha)`$. Suppose $`J'\subset[0,u)`$ is nonempty and $`x^j\in B`$ for $`j\in J'`$. Let $`t`$ be the affine dimension over $`\mathbb Q`$ of its native points $`\alpha^j`$. If $`t>r`$ and the denominator is positive, then
```math
 t\le r+\frac{d[\ln(2|B|)+r\ln(2t)]}
               {\ln p-(u-1)H-\tfrac d2\ln(32t)}.                       \tag{1}
```
A common shift of the exponents is allowed by dilating $`B`$. Thus $`u`$ can be the span of the chosen positions plus one.

Choose an anchor and $`t`$ linearly independent differences $`v_i=\alpha^{j_i}-\alpha^{j_0}`$. At the embedding $`\sigma`$, put $`b_\sigma=\max(1,|\sigma\alpha|^{u-1})`$, so that $`|\sigma v_i|\le2b_\sigma`$. Set
```math
 A=\frac{\ln p-(u-1)H}{d}-\tfrac12\ln(32t),\qquad h=\lfloor e^A\rfloor .
```
Under the denominator condition $`h\ge1`$. For independent uniform integers $`z_i\in[0,h]`$, let $`S=\sum_i(z_i-h/2)v_i`$. Each digit has variance $`h(h+2)/12\le h^2/4`$, and centering cancels cross terms. Thus
```math
 \mathbb E\,\frac1d\sum_\sigma |\sigma S/b_\sigma|^2\le th^2 .
```
At least half the tuples have that squared norm at most $`2th^2`$. Differences between retained tuples have squared norm at most $`8th^2`$ in these coordinates. Distinct tuples have a nonzero integral difference, of absolute norm at most
```math
 (h\sqrt{8t})^d\prod_\sigma b_\sigma
       =(h\sqrt{8t})^d e^{(u-1)H}\le p/2^d .
```
Here each embedding is counted, including both members of a complex pair. A difference vanishing under the reduction would have norm divisible by $`p`$: its multiplication matrix on the power order has a nonzero left nullvector modulo $`p`$ given by evaluation. Therefore all retained digit sums stay distinct in the prime field. Averaging saves a factor of $`\sqrt t`$ per embedding compared with using the triangle inequality on every tuple.

Every reduced difference has a coordinate representative in $`[-(L_i-1),L_i-1]`$ in coordinate $`i`$. The total coordinate interval for coefficients up to $`h`$ is covered by $`2th+1`$ intervals of length $`L_i`$. Thus $`(h+1)^t/2\le(2th+1)^r|B|\le[2t(h+1)]^r|B|`$. Since $`\ln(h+1)>A`$, this proves (1). Using differences removes the extra direction coming from the translated origin.

In particular, for $`d\le w`$, $`H\le(\ln w)/2`$, $`u\le w`$ and $`w\ln w=o(\ln p)`$, the linear rank of all visiting powers is at most
```math
  1+r+\frac{d\ln|B|}{\ln p}
            +O_r\!\left(\frac{w^2\ln(2w)}{\ln p}\right).              \tag{2}
```
At the short doubly logarithmic width the additive error tends to zero. At other widths (1) allows a direct test using the actual native rank, span and height.

## A positive fraction of the visiting sites

Set $`\Delta=\eta-\theta`$ and first take $`w\le(\Delta/100)\ln p/\ln\ln p`$. If the original prefix is dissociated, take all the visits. Otherwise a nonzero signed word vanishes at $`x`$. Remove any initial monomial and choose a monic irreducible factor with a root at $`x`$ modulo $`p`$. Its complex root $`\alpha`$ is a unit with $`d<w`$ and $`H\le(\ln w)/2`$ by Jensen and Parseval. The binary partitions agree over the entire prefix: a signed word $`W`$ vanishing at $`x`$ has
```math
 |N(W(\alpha))|\le w^d e^{(w-1)H}\lt p ,
```
so the norm is zero. The reverse implication follows by reduction.

Divide the sites into consecutive blocks of length $`d`$, allowing the final block to be shorter. Within one block there are at least
```math
 m\ge\frac{\eta w}{\lceil w/d\rceil}\ge\frac{\eta d}{1+d/w}
```
visits. They are linearly independent natively since any $`d`$ consecutive powers form a basis, and therefore dissociated at this prime. If $`d\ge\Delta w/4`$ this gives $`m\ge\eta\Delta w/8`$.

Otherwise $`m\ge(\eta-\Delta/4)d`$. Apply (1) to this block, with $`t=m-1`$ and $`u\le d`$. For large $`p`$ the denominator exceeds $`(1-\Delta/4)\ln p`$ by the chosen width cutoff. If $`d>D`$ then $`(t-r)/d\ge\eta-3\Delta/8`$, so (1) gives
```math
 \frac{\ln|B|}{\ln p}
   \ge (1-\Delta/4)(\eta-3\Delta/8)-o(1)>\theta .
```
Thus $`d\le D`$. Every conjugate of a root of a signed word has modulus at most two, by leading-term domination. There is a finite catalogue of the resulting monic unit polynomials of degree at most $`D`$, by the elementary symmetric coefficient bounds. Torsion of degree at most $`D`$ has order at most $`2D^2`$, since $`\varphi(q)\ge\sqrt{q/2}`$; its reduction has order dividing that order. Every remaining unit has an embedding of modulus $`>1`$ by Kronecker's theorem. Fix one $`l=l(D)`$ such that for every unit on the remaining list one embedding has $`|\sigma\alpha|^l\ge2`$. Choose the most frequent residue class modulo $`l`$ among the visits. Its binary sums are distinct by dominance at that embedding, hence also at the prime. This yields at least $`\eta w/l`$ dissociated visits.

For $`w\le C\ln p/\ln\ln p`$, divide into $`\lceil200(C+1)/\Delta\rceil`$ blocks of nearly equal lengths. One has visit fraction at least $`\eta`$, has length comparable to $`w`$, and meets the smaller width cutoff. Translate its starting exponent to zero and scale the progression accordingly. A dissociated subset of size $`k`$ bounds any largest ordinary or restricted fair-word atom by $`2^{-k}`$ after conditioning on the other bits.

There is an alternative hypothesis for any $`0\le\theta<1`$. Suppose the visits contain an arithmetic progression of at least $`\eta w`$ sites. Its stride $`s`$ is at most $`2/\eta`$ at large $`w`$. Read those sites as consecutive powers of $`x^s`$ times a common scalar and apply the theorem with visit fraction one. It suffices that $`\mathop{\mathrm{ord}}_p(x)>(2/\eta)\cdot2\lceil8(r+2)/(1-\theta)\rceil^2`$.

## The full logarithmic width

Write $`E_n=-\ln\max_y\Pr(\sum_{j<n}\varepsilon_j x^j=y)`$ for independent fair bits. Suppose $`E_n\le c n\ln\ln n/\ln n`$, with $`c>0`$ sufficiently small. The every-prime inverse gives a unit $`\alpha`$ reducing to $`x`$, with the entire binary partition preserved, and absolute constants such that
```math
 d\ln(2+n/d)\ll E_n,\qquad H\ll E_n/n .
```
The inverse applies with $`n\le2\ln p`$ for all large primes. These inequalities imply $`d\le C_0c n/\ln n`$ for an absolute $`C_0`$ and all sufficiently large $`n`$: substitute $`C_0c n/\ln n`$ into the increasing function on the left and use $`\ln(2+\ln n/(C_0c))\sim\ln\ln n`$. [Every-prime inverse, inequalities (2) and (3)](../../research/lehmer-mahler-measure/lifting-small-geometric-binary-fibers-at-every-prime.md)

In a length-$`d`$ block there are again $`m\ge\eta d/(1+d/n)`$ independent visits. Here $`d/n=o(1)`$ and $`H=o(1)`$. Apply (1) to the block. Its denominator is at least $`(1-\Delta/4)\ln p`$ by the last bound on $`d`$, on choosing $`c`$ sufficiently small in terms of $`\Delta`$. The same rank calculation forces $`d\le D`$. Since $`H=o(1)`$, all such units are torsion for sufficiently large $`p`$, by bounded-degree finiteness and Kronecker. Their orders contradict the assumed order cutoff. This proves the asserted lower bound on $`E_n`$. For the restricted support use $`\ln|\Sigma_J|\ge |J|\ln|\Sigma_n|/(2n-1)`$ and $`\ln|\Sigma_n|\ge E_n`$. [Subset sums on arbitrary masks](../../research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md)

For an exact colliding example take the Mersenne prime $`p=2^{61}-1`$ and $`x=1975947453787198142`$. Its first five powers lie in the twelve-element progression $`[0,2]+x[0,3]`$, since $`x^2=x+1`$. They yield 20 distinct binary sums. The short-width rank here is two.
```python
p, x = 2**61 - 1, 1975947453787198142
assert (x*x-x-1) % p == 0
box = {(i+j*x) % p for i in range(3) for j in range(4)}
powers = [pow(x, j, p) for j in range(5)]
sums = {0}
for v in powers:
    sums |= {(s+v) % p for s in sums}
assert len(box) == 12 and set(powers) <= box and len(sums) == 20
```

## A bound in terms of additive doubling alone

At the original width $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ assume the original order cutoff $\mathop{\rm ord}_p(x)\ge\lceil\log_2p\rceil$. Let $A\subseteq\mathbb F_p$ be any nonempty set of size at most $p^\theta$ which contains at least $\eta a$ of the powers, where $\Delta=\eta-\theta>0$. Put $K=|A+A|/|A|$ and
```math
         g(K)=\min\!\left(1,\left[\frac{\ln(2+\ln(2K))}{\ln(2K)}\right]^3\right).
```
At every sufficiently large prime, the visiting sites in $A$ contain a dissociated set of size at least $c_{\eta,\theta}a\,g(K)$. The constant and the onset are independent of $K$. In particular bounded doubling suffices for a positive exponent. Even for $K\le(\ln a)^L$, with $L>0$ fixed, the exponent per site is $\gg_{\eta,\theta,L}(\ln\ln\ln a/\ln\ln a)^3$.

Here is the uniformity argument. In the colliding case let $d<a$ and $H\le(\ln a)/2$ be the degree and log measure of the marked unit. It is nontorsion since a torsion factor of this degree would have order at most $2d^2<\lceil\log_2p\rceil$. If $d\ge\Delta a/4$, the block of independent visits in the preceding proof already gives $\gg_{\eta,\theta}a$ of them. Otherwise we claim
```math
                         d\ll_{\Delta}K^4\ln(2K).                      \tag{3}
```
This is automatic for $K>a$. For $K\le a$, Green and Ruzsa put $A$ in a coset progression of rank $r\ll K^4\ln(2K)$ and cardinality at most $|A|\exp(O(K^4\ln^2(2K)))$. Its cardinality is at most $p^{\theta+o(1)}$ uniformly for $K\le a$, so the subgroup is trivial. The additive error in the logarithm of the cardinality divided by $\ln p$ tends to zero because $a=O(\ln\ln p)$. The original visits remain in this one progression. In the block of length at most $d$, at least $m\ge (\eta-\Delta/4)d$ visiting powers are independent. Apply (1) with $t=m-1$. If $t\le r$ then $d\ll_\eta r+O_\eta(1)$. Otherwise the denominator is $(1-o(1))\ln p$ and $r\ln(2t)/\ln p=o(1)$, again uniformly. Thus $t\le r+(\theta+o(1))d$, which proves (3). [Green and Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2)

Voutier's degree bound and bounded-degree finiteness now yield $\min(1,H)\gg_\Delta g(K)$ using (3). The signed-relation selection estimate gives a dissociated set $I$ on the whole row of size $\gg a\min(1,H)$. All its translates in the integer exponents stay dissociated, since they scale the modular labels by powers of $x$. For the original visit set $J$ in $A$, the sum of $|J\cap(I+t)|$ over $-(a-1)\le t\le a-1$ is $|I||J|$. Some translate therefore gives a dissociated subset of the visits of size at least $\eta|I|/2$. In the collision-free case all visits can be retained. This proves the bound. [Voutier's degree estimate](https://doi.org/10.4064/aa-74-1-81-95) · [Selection estimate on the original powers](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

For instance one may fix $\eta=1$ and $\theta=1/2$ and minimize $K$ over the sets of at most $\sqrt p$ residues containing all the listed powers. Such sets always exist at these widths. The result gives the stated exponent from this entirely finite-group statistic at the individual multiplier. No bounded-doubling cover is known for all multipliers at which positive-rate growth remains to be proved.
