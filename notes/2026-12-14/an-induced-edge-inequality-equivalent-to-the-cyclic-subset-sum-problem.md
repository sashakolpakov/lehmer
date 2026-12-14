# An induced-edge inequality equivalent to the cyclic subset-sum problem

Let $x\in\mathbb F_p^\times$. On the additive group $C_p$ take the directions $x^0,\ldots,x^{a-1}$ and their negatives. For $A\subseteq C_p$ put
```math
       e_x(A)=\sum_{j=0}^{a-1}|A\cap(A+x^j)|.
```
This is the ordinary number of undirected edges inside $A$ when the positive directions are distinct up to sign and none equals its negative. The formula also works with indexed edge labels. Let $b$ be the maximum number of original positions whose binary sums are distinct, and let $Y$ be the number of binary sums on all $a$ positions. Write $r=(\log_2 Y)/a$. Define
```math
 L=\max_{|A|\ge2}\frac{e_x(A)}{|A|\log_2|A|}.
```
The following bounds hold for each individual input:
```math
                  \frac1r-\frac12\ \le\ L\ \le\ \frac{2a-1}{b}.     \tag{1}
```
In particular, **uniform exponential growth is equivalent to a uniform $O(n\log n)$ bound on the edges induced by any $n$ vertices of this one Cayley graph**. The constants are uniform on precisely the same family of inputs. For instance one may take $N=\lceil\log_2p\rceil$, $a=\lfloor\log_2 N\rfloor\ge6$ and $\mathrm{ord}(x)\ge N$. These hypotheses ensure the graph is simple. The generators are consecutive powers, so its degree is $2a$.

Quantitatively, $L\le C$ gives $Y\ge 2^{a/(C+1/2)}$. If $b/a\le1/2$, then $h_2(b/a)\ge1/(C+1/2)$, where $h_2$ is binary entropy in bits. Indeed lexicographically first binary representatives and the Sauer–Shelah bound give $Y\le\sum_{i\le b}\binom ai$. This also proves the implication from uniform exponential growth to a uniform positive retained fraction used in (1). [Binary representatives and dissociation](../../research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

## The two finite estimates

For the lower bound in (1) use as $A$ the actual set of all $Y$ binary sums. Its number of outgoing edges, counted once per positive generator, is at most $Y\log_2 Y/2$. Hence $e_x(A)\ge aY-Y\log_2 Y/2$. This is sharper than counting only the translates of the sums that omit one digit. [Endpoint cut and proof by internal edges of the binary cube](../../research/lehmer-mahler-measure/the-binary-support-itself-is-a-small-cut-in-the-power-cayley-graph.md#counting-internal-edges-in-the-binary-cube)

For any dissociated set $D$ of shifts in an abelian group, every finite vertex set $A$ satisfies
```math
                 \sum_{v\in D}|A\cap(A+v)|\le |A|\log_2 |A| .       \tag{2}
```
Indeed adding an independent fair bit in direction $v$ to a uniform point of $A$ increases its entropy by exactly $1-|A\cap(A+v)|/|A|$ bits. Independent additional noise can only decrease this increment, by data processing. The sum of the fair bits over $D$ already has entropy $|D|$, since all their sums are distinct. Summing the increments proves (2). [Dissociated-shift entropy estimate in the proof of the converse cut bound](../../research/lehmer-mahler-measure/the-binary-support-itself-is-a-small-cut-in-the-power-cayley-graph.md#what-any-cut-bounds-in-the-opposite-direction)

Choose a dissociated set $I\subseteq[0,a)$ of $b$ exponents. All its integer translates are dissociated, since they multiply its evaluations by a nonzero scalar. Apply (2) to each $(I+t)\cap[0,a)$ for $-(a-1)\le t\le a-1$. Each original exponent appears exactly $b$ times. Division by $b$ proves the upper estimate in (1). This averaging permits an arbitrary vertex set $A$, including one which is not itself a power sumset.

## The same question for probability distributions and vectors

For a probability distribution $\mu$ on $C_p$ let $H_2(\mu)$ denote its entropy in bits and let $T_v$ translate by $v$. The constant $L$ from (1) is also the **optimal** constant in
```math
         \sum_{j=0}^{a-1}(1-\mathrm{TV}(\mu,T_{x^j}\mu))
                               \le L H_2(\mu).                         \tag{3}
```
In fact the overlap is the sum of the pointwise minima of the two densities. Integrate the induced-edge count of $`A_t=\{z:\mu(z)>t\}`$ over $t\ge0$. The right side becomes at most $`L\int|A_t|\log_2|A_t|\,dt\le L H_2(\mu)`$: the measure is a mixture of the uniform laws on the nonempty $A_t$ with mixing density $|A_t|$, and entropy is concave. Uniform laws give the reverse comparison of optimal constants.

For normalized complex vectors $f\in\ell^2(C_p)$ define a second constant
```math
 S=\sup_{H_2(|f|^2)>0}
      \frac{\sum_{j=0}^{a-1}|\langle f,T_{x^j}f\rangle|^2}{H_2(|f|^2)}.
```
It obeys
```math
          \frac{(1-r/2)^2}{r}\ \le\ S\ \le
                      \ \min\left(2L,\frac{2a-1}{b}\right).             \tag{4}
```
Thus uniform boundedness of this quadratic correlation sum per bit of entropy is also equivalent to the desired exponential growth. A uniform bound $S\le C$ forces $Cr\ge(1-r/2)^2$. In (3) and (4) the entropy of any vector supported on at most $n$ sites is at most $\log_2n$.

For the first upper comparison put $\mu=|f|^2$ and $B_v=\sum_z\sqrt{\mu(z)(T_v\mu)(z)}$. Cauchy–Schwarz on $(\sqrt\mu-\sqrt{T_v\mu})(\sqrt\mu+\sqrt{T_v\mu})$ gives $\mathrm{TV}(\mu,T_v\mu)\le\sqrt{1-B_v^2}$. Thus $|\langle f,T_vf\rangle|^2\le B_v^2\le2(1-\mathrm{TV})$. Apply (3).

There is a sharper dissociated-shift estimate with constant one:
```math
                \sum_{v\in D}|\langle f,T_vf\rangle|^2
                                         \le H_2(|f|^2).              \tag{5}
```
Let $X$ have law $\mu$ and $B$ be an independent fair bit. The conditional entropy $H_2(B\mid X+Bv)$ is at least $B_v^2$. Indeed $h_2(t)\ge4t(1-t)$ for $0\le t\le1$: in the expansion of $1-h_2((1-u)/2)$ the coefficients of the even powers $u^{2m}$ are nonnegative and sum to one, so this expression is at most $u^2$ for $|u|\le1$. Writing $c=\mu(z)$ and $d=(T_v\mu)(z)$, the conditional entropy is therefore at least $\sum_z 2cd/(c+d)$, omitting zero denominators. By Cauchy–Schwarz this is at least $(\sum_z\sqrt{cd})^2$. The corresponding single-bit entropy increment is $1-H_2(B\mid X+Bv)$. Add the independent bits as in (2), obtaining (5). Translate the dissociated mask as before. For the lower bound in (4) use the normalized indicator of the binary endpoint set and apply Cauchy–Schwarz to its $a$ overlaps, whose average is at least $1-r/2$.

Both constants in the dissociated estimates (2) and (5) are sharp. For $x=2$, $p>2^{a+1}$ and $`A=\{0,\ldots,2^a-1\}`$ the $a$ directions are dissociated and the overlap fractions of this set are $1-2^{j-a}$. Consequently
```math
     1-\frac{1-2^{-a}}{a}\le L\le1,\qquad
     1-\frac{5/3-2^{1-a}+4^{-a}/3}{a}\le S\le1 .
```
The lower bound for $S$ uses the normalized interval indicator. These examples also occur at the stated eligible widths, since $p\mid 2^{\mathrm{ord}_p(2)}-1$ implies $\mathrm{ord}_p(2)\ge\lceil\log_2p\rceil$ for every odd prime.

## All powers of one algebraic unit

For any nontorsion algebraic unit $\alpha$ with $H=\ln M(\alpha)$, define $L_\alpha$ and $S_\alpha$ by taking all integer powers as directions in the additive group $\mathbb Q(\alpha)$, and taking suprema over finite vertex sets and finitely supported vectors respectively. Every particular numerator is finite, since the powers are distinct and the differences of a finite set are finite. If $b_\infty$ is the asymptotic density of a maximum dissociated subset of the consecutive powers, then
```math
       \frac{\ln2}{H}\le \min(L_\alpha,S_\alpha)\le\max(L_\alpha,S_\alpha)\le\frac1{b_\infty}
            \le 2\max\left(1,\frac{2\ln4}{H}\right),                 \tag{6}
```
with constants uniform in signature. Also $L_\alpha\ge1/2$ and $S_\alpha\ge1/4$ by using binary sums along a dissociated progression. Such a progression exists by taking a power with an exterior conjugate of modulus at least two.

The lower bound on $b_\infty$ in (6) is the all-width dissociation estimate. The densities of periodic dissociated patterns have supremum $b_\infty$. For any one of density $\delta$, all its translates are dissociated. Average (2) or (5) over translations modulo the period, which retains *each* exponent with probability $\delta$ irrespective of its position. This proves both upper bounds with $1/b_\infty$. At any original prime prefix for which the signed relations are exactly those of the marked unit $\alpha$, restricting these same translated patterns to the original width proves $L,S\le1/b_\infty$ directly on $C_p$. This step incurs no factor of two and it applies to all vertex sets and vectors there. [Periodic dissociation and approximation of the optimal density](../../research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md#repeating-finite-certificates) · [Uniform all-width constant](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

For the lower estimates use endpoints of the first $a$ powers with integer digits from $0$ through $M$. Each direction has overlap at least the fraction $M/(M+1)$, because every nonempty run in a coset modulo $\mathbb Z\alpha^j$ contains at least $M+1$ consecutive points. For fixed $M$ the number of endpoints is at most $C_{\alpha,M}(a+1)^{\deg\alpha}e^{aH}$. In the space of embeddings the extent at each expanding root $z$ is $O_{\alpha,M}(|z|^a)$, at a contracting root it is bounded, and at a root on the circle it is $O_M(a)$. Packing a translate of a fixed fundamental domain of the order at each endpoint gives the bound. Taking $a\to\infty$ and then $M\to\infty$ proves both lower estimates, using the uniform endpoint law for $S_\alpha$.

At a Salem number $\alpha=e^H$ the powers with exponents in any one residue modulo $q=\lceil(\ln2)/H\rceil$ are dissociated by domination at the positive exterior root. Hence **both $L_\alpha$ and $S_\alpha$ lie between $(\ln2)/H$ and $\lceil(\ln2)/H\rceil$**. Each records the inverse of the Salem logarithm to within less than one in these base-two units. At the primitive relative unit of a Salem field, $L_\alpha$ also counts all ordinary Euclidean unit edges in its compact image. [Unit distances in compact Salem embeddings](counting-plane-unit-distances-in-the-compact-image-of-a-salem-field.md)

The uniform induced-edge bound for the eligible finite cyclic graphs, and hence the general positive fraction, remain open.
