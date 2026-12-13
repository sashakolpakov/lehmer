# One changed site per primitive part at a cut of an algebraic power word

Let $`\alpha`$ be a nontorsion algebraic unit with one conjugate of modulus $`r>1`$ and one of modulus $`s<1`$. Fix integer $`M\ge1`$. A word occupies some of the integer exponents $`0,\ldots,n-1`$ and has a fixed sign at each occupied site. Fix a cut $`j`$ and color sites before it red and all others blue. A zero partition divides the word into nonempty sets whose signed readings at $`\alpha`$ vanish.

There is a threshold depending only on $`r,s,M`$ such that, whenever all parts exceed the threshold, changing exactly one color in each part makes the full list of red part readings $`M`$-dissociated. This means that no nonzero integer coefficient vector in $`[-M,M]`$ annihilates the readings. The cut can be prescribed anywhere. A prime reduction preserving the bounded tests gives the same conclusion in the original cyclic group.

## Choosing the changed sites

Put $`D=\lceil\ln(2M+1)/\ln\min(r,s^{-1})\rceil`$, $`L=\max(1,4(D-1))`$, $`C_+=M/(r-1)`$ and $`C_-=M/(1-s)`$. Define the interval of integer candidate exceptions by

```math
 U_j=\{0\le i\lt n:r^{i-j}\le 2C_+,\quad s^{i-j}\le 2C_-\}.
```

Its cardinality is bounded independently of the cut and width. It suffices that each part contain at least $`L`$ sites outside $`U_j`$, in particular if every part has size at least $`L+|U_j|`$. Join two candidate sites whose exponents differ by less than $`D`$. The maximum degree is at most $`2(D-1)`$. Haxell's independent transversal theorem gives one site $`i_B`$ per part, all at mutual distances at least $`D`$. When $`D=1`$ any choices work. Flip the colors of just these sites. [Haxell and Wdowinski, maximum-degree criterion](https://arxiv.org/abs/2305.10595)

Write $`x_B`$ for the original red reading of part $`B`$. For coefficients $`|c_B|\le M`$, put $`v=\alpha^{-j}\sum_Bc_B x_B`$. At the expanding place the red prefixes give $`|v_+|\le C_+`$ by summing $`Mr^{-k}`$ for $`k\ge1`$. At the contracting place use that each red prefix is the negative of its blue suffix. The geometric tail starting at $`j`$ gives $`|v_-|\le C_-`$. Both estimates use disjointness of parts.

A nonzero vanishing test after the flips would express $`-v`$ as a sum of the normalized powers $`\alpha^{i_B-j}`$ with coefficients $`\pm c_B`$. If the largest used pivot is $`i_{\rm max}`$, its contribution at the expanding place has magnitude at least $`r^{i_{\rm max}-j}`$. The preceding finite geometric tail has magnitude less than $`Mr^{i_{\rm max}-j}/(r^D-1)\le r^{i_{\rm max}-j}/2`$. The smallest used pivot $`i_{\rm min}`$ gives the corresponding bound at the contracting place. Hence

```math
        r^{i_{\rm max}-j}<2C_+,\qquad
        s^{i_{\rm min}-j}<2C_- .
```

Every used pivot must therefore belong to $`U_j`$, contrary to its selection. This proves the assertion for the complete word.

If the minimum part size is only $`L`$, discard the parts with fewer than $`L`$ candidates outside $`U_j`$. Every discarded part uses a different site of $`U_j`$ and fewer than $`L`$ more sites outside it. Their total mass is at most $`L|U_j|`$. Apply the full argument to the remaining word.

## One edited cut for many complete partitions

If a family of $`Z`$ partitions satisfies the full hypothesis with minimum part size $`g\ge2`$ on a word of $`m`$ sites, at most $`m/g`$ site colors change for each partition. The number of possible flip sets is at most $`\exp(mH_2(1/g))`$, where $`H_2(t)=-t\ln t-(1-t)\ln(1-t)`$. Thus one edited cut gives the asserted independence for at least $`Z\exp(-mH_2(1/g))`$ distinct complete partitions. The same flip set meets every part in each of those partitions exactly once. In particular the number of parts is fixed on this family. With $`M\ge2`$ and $`b`$ parts, the red and blue pieces together produce exactly $`3^b`$ distinct signed binary readings, all realizable in a translate of the ordinary endpoint set. [Counting the distinct readings of the colored pieces](independent-colored-sums-inside-primitive-partitions-of-an-ordinary-prime-power-list.md)

The edit count is sharp for a cut at the end of the word. Each untouched part would retain red reading zero. More generally, let $`u`$ be the number of unit-modulus conjugates, counting both embeddings in a complex pair. At the unedited cut the $`2^b`$ subset choices of the red readings have at most $`O_\alpha((n+1)^u)`$ distinct values. After normalization by $`\alpha^{-j}`$ these are elements of the lattice $`\mathbb Z[\alpha]`$. Every off-circle coordinate is bounded by a constant as above using the appropriate side, and every unit-circle coordinate has modulus at most $`n`$. Counting points after enlarging the box by a fixed fundamental cell gives the claimed bound. Flipping $`f`$ sites introduces at most $`2^f`$ possible corrections to those choices. Independence of the red readings therefore requires

```math
        f\ge b-u\log_2(n+1)-O_\alpha(1).
```

## Application if Salem numbers approach one

Suppose Salem numbers tend to one. In the [primitive-partition construction](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md#realizing-the-two-size-restrictions-at-primes), take the original units to be Salem. Every positive power still has the same degree, since its unique expanding conjugate has a unique preimage among the conjugates. More explicitly, the extension of $`\mathbb Q(\lambda^t)`$ to $`\mathbb Q(\lambda)`$ has one embedding fixing the expanding power, and separability makes the extension degree one. The root-of-unity class step is then unnecessary. The exclusions of short signed relations and subsequent tuning by powers work with Salem units throughout.

At stage scale $`a\downarrow0`$ the tuned unit $`\alpha>1`$ has binary support rate $`b(\alpha)\in[a,2a)`$. Lattice counting gives $`b(\alpha)\le\ln\alpha`$. Conversely the powers at spacing $`\lceil\ln2/\ln\alpha\rceil`$ have all binary sums distinct, by the largest differing site. Hence $`\ln\alpha\le b(\alpha)/(1-b(\alpha)/\ln2)`$ when $`b(\alpha)<\ln2`$. In particular $`\ln\alpha\asymp a`$. With $`r=\alpha`$ and $`s=\alpha^{-1}`$, the threshold $`L+|U_j|`$ is now bounded in terms of the stage parameters $`a,M`$ alone, uniformly in the degree and cut. Choose the required girth in advance to exceed this bound and tend to infinity.

For $`n=\lfloor\log_2p\rfloor`$, any nonzero reading with site coefficients bounded by $`M`$ has a nonzero integer norm of magnitude at most $`(Mn)^{\deg\alpha}\alpha^{n-1}<p`$ for all sufficiently large primes at the fixed stage. This preserves every required test at every degree-one reduction. The earlier positive-relative-density prime set and order threshold therefore give the following conclusion. With $`h=(\ln K_n(y))/n\to0`$, fix any cut at each prime and any stagewise finite $`M\ge2`$. There is one edited cut and one word on at least $`(1-O(h))n`$ sites with at least

```math
           \exp(-nH_2(1/g))\left(\frac{1}{22h}\right)^n
```

distinct complete primitive partitions. Each changed site belongs to a different part, and every part has one. Their red readings are simultaneously $`M`$-dissociated in each partition. This conditional Salem result preserves the original occupied word. For general small-Mahler units the binary rate bounds the sum of the expanding logarithms from below, which leaves the required individual moduli uncontrolled. A uniform upper bound on the simultaneous partition count remains open.
