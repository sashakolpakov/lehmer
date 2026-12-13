# How sign runs and exponent gaps bound primitive partitions at a Salem number

Let $`\beta=e^H>1`$ be a Salem number of degree $`d`$. Fix signs on $`m\ge1`$ occupied sites in any finite interval of integer exponents. A primitive part has zero signed sum and no proper nonempty zero subsum. In each part separately, read its sites in increasing order and divide them into nonempty pieces of constant sign. Pieces belonging to different parts may interleave arbitrarily.

Write $`Z_R(W)`$ for the number of unordered primitive partitions of this fixed word admitting the specified piece restrictions with exactly $`R`$ pieces in total. Put $`B=C_0(2+d+2\ln(2/(1-e^{-H})))(1+H^{-1})`$ with a sufficiently large absolute $`C_0`$. Suppose each allowed piece of $`j`$ sites has at most $`A^{j-1}`$ representations of any prescribed positive target by its unsigned powers. Then for $`1\le R\le m`$ and an absolute $`C`$,

```math
 \ln Z_R(W)\le(m-R)\ln A+
 C R\big[\ln(2B)+(d+1)\ln(2+m/R)\big].                         \tag{1}
```

Take $`A=1+1/H`$ for unrestricted same-sign pieces. Thus, at every fixed Salem source, partitions with $`o(m)`$ sign runs in total have an upper exponential rate per occupied site of at most $`\ln(1+1/H)`$, uniformly in the ambient width. Additional gap restrictions give smaller constants below. A choice between two allowed piece types costs at most $`R\ln2`$ and is absorbed in (1).

## Encoding an interleaved partition

For one primitive template of size $`s`$, translate its first site to zero and orient its first sign positively. Deleting that site leaves a representation of $`-1`$ with no nonempty zero subsum. For $`0<\epsilon\le1`$, its possible supports can be covered by at most $`e^{\epsilon s}`$ records, each specifying a single set of at most $`D_0s+1`$ allowed positions including the anchor. Here one may take

```math
 D_0=\max\{(100B)^{16},(C_1B/\epsilon)^4\}.
```

Indeed, run the heavy-bin and light-bin decomposition of prescribed-target representations until this density is reached. At every nonterminal density $`z>D_0`$, the next deterministic density bound is $`z^{2/3}`$ and the sum of node sizes is at most $`s`$. The total logarithmic record cost is at most $`Cs\sum_z B\ln(2z)/\sqrt z\le C'sB D_0^{-1/4}`$. Within each record the union of the terminal allowed sets has size at most $`D_0s`$, since the leaf sizes sum to at most $`s`$. This retains the actual exponent positions, including gaps in the allowed sets. The argument applies in every finite interval with the same bounds. [Density reduction and record costs, (3) and (4)](../2026-12-09/how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md#reducing-the-number-of-allowed-positions-per-term)

Suppose the part has $`r`$ pieces of specified lengths $`j_1,\ldots,j_r`$. Set $`\epsilon=r/s`$. Choose the last site of each of its first $`r-1`$ pieces from the record's allowed set. The logarithmic cost, including the record, is at most $`Cr[\ln(2B)+\ln(2+s/r)]`$ by the binomial bound.

At the cut immediately following any chosen site, record the normalized prefix value $`z_t=\beta^{-t}\sum_{i<t}\epsilon_i\beta^i`$, where $`t`$ is the cut exponent. It is an algebraic integer. At the expanding embedding its modulus is at most $`1/(\beta-1)`$ by the prefix sum, and at the contracting embedding at most $`1/(1-\beta^{-1})`$ by the complementary suffix. At each unit-circle embedding the next cut value, conditional on the previous value, is in a disk of radius $`j_i`$ about the rotated previous value. The initial value is zero. Subdivide the real coordinates and both coordinates of each complex pair into intervals of length $`1/3`$. Two distinct values in one product cell would have nonzero integral difference with absolute norm below one. Thus these internal cut values together cost at most

```math
 C r\big[d+\ln(2/(1-e^{-H}))\big]
       +(d-2)\sum_{i=1}^{r-1}\ln(1+j_i).
```

In (1) the first term here is absorbed in $`Cr[\ln(2B)+(d+1)\ln(2+s/r)]`$ because for $`H\le1`$, $`\ln(2/(1-e^{-H}))\le C+\ln(1+1/H)`$, and for $`H>1`$ it is bounded. The unnormalized boundary values, with total zero at the end, specify the exact target of each piece. Its sign is the sign of that real target. The number of choices at these prescribed targets is at most $`A^{s-r}`$ by assumption.

Decode the complete partition by selecting at each step the part containing the least remaining site. That site and its given sign fix the translation and orientation of the next normalized template. Record the $`R`$ piece lengths as a composition of $`m`$ and mark which pieces end parts. This costs at most $`\binom{m-1}{R-1}2^{R-1}`$ choices. Multiply the template bounds and use concavity, $`\sum r\ln(2+s/r)\le R\ln(2+m/R)`$. This proves (1) without paying for a shuffle of the parts.

There is also a restriction on a single partition at a cut before exponent $`t`$. Suppose $`q`$ open parts still have constant-sign prefixes, with first sites $`i_P\le t-L`$ for some integer $`L\ge1`$. In the contracting embedding the earliest site alone has normalized mass $`\beta^{t-i_P}`$. The opposite-sign suffix sites of this part must supply at least that mass. These suffixes are disjoint, so

```math
 \frac{\beta^L(\beta^q-1)}{\beta-1}
 \le\sum_P\beta^{t-i_P}
 <\sum_{j\ge t}\beta^{t-j}=\frac{\beta}{\beta-1}.
```

Thus $`q<H^{-1}\ln(1+\beta^{1-L})`$. In particular fewer than $`(\ln2)/H`$ new parts can start during one constant-sign run of the entire word. Every such part still has a constant-sign prefix at the end of that run. No part starts in the final run.

## Bounds for the positive representations

The unrestricted estimate $`(1+1/H)^{j-1}`$ holds at every real radix $`e^H>1`$. If all consecutive gaps in a piece belong to a fixed finite set $`E`$, the alternative $`A=|E|`$ follows because its ordered gaps determine the exponent set up to translation and a positive target fixes that translation. [Unrestricted exact-target estimate, (6)](../2026-12-09/which-primitive-templates-can-carry-the-required-growth-at-a-small-unit.md#a-uniform-additive-error-for-positive-targets)

For pieces with all gaps at least an integer $`\Delta\ge1`$, set $`\delta=H\Delta`$. The largest digit $`z`$ of any representation of $`y>0`$ lies in $`[(1-e^{-\delta})y,y]`$ by the geometric series. There are at most $`1-H^{-1}\ln(1-e^{-\delta})`$ possibilities at each nonfinal choice, and the final digit is unique.

A second estimate gives a strict leading-coefficient saving for every fixed $`\delta>0`$ as $`H\to0`$. Define

```math
 c(t)=1-(1-\ln2)(1-\exp(-(e^t-1))).
 \qquad A\le 1+c(H(\Delta-1))/H.                                  \tag{2}
```

Use the Dickman function $`D(x)=1`$ for $`x\le1`$ and $`xD'(x)=-D(x-1)`$ for $`x>1`$. It is positive and decreasing on $`[1,\infty)`$ and tends to zero. Integrating the differential equation gives $`xD(x)=\int_{x-1}^xD(t)\,dt\le D(x-1)`$ for $`x\ge1`$, hence $`-D'/D\ge1`$ there. For $`a\ge1`$ and $`b\ge1`$ this yields

```math
 \int_b^\infty D(a(u-1))\,\frac{du}{u}
 \le c(\ln a)D(b).
```

Indeed, before dilation the integral equals $`D(b)`$. On $`u\ge2`$, dilation reduces the integrand by a factor of at least $`e^{a-1}`$. This portion has at least a fraction $`D(2)=1-\ln2`$ of the undilated mass, since it is all that mass if $`b\ge2`$ and equals $`D(2)`$ otherwise.

For residual target $`y`$ and exponentiated cap $`C'`$ on the next digit put $`x=y/C'`$ and give the node potential $`D(x/\beta)`$. A nonfinal choice $`z`$ has $`v=y/z>1`$ with $`v\ge x`$. Its child has potential $`D(e^{H\Delta}(v-1)/\beta)`$. The intervals $`[v,\beta v]`$ have disjoint interiors. At every $`w`$ in such an interval the child potential is at most $`D(a(w/\beta-1))`$ with $`a=e^{H(\Delta-1)}`$. Integrate in $`dw/w`$ and set $`u=w/\beta`$. The portion below $`u=1`$ costs at most $`H D(x/\beta)`$, since it occurs only when $`x\le\beta`$. Above one the bound just proved gives at most $`c(\ln a)D(x/\beta)`$. Every interval has log-length $`H`$. The final exact digit is unique when feasible, in which case $`x\le1`$. Induction, starting at infinite cap, proves (2).

## Comparison with the finite power-word lower bound

For $`1<\beta\le2`$, native binary support at width $`n`$ has rate $`h_n=n^{-1}\ln K_n\to H`$ at fixed Salem source. Inductively its sorted real sums have maximum gap at most one. Adjoining $`\beta^n`$ translates the previous set, and the distance from the former maximum to the new copy's minimum is at most one. Hence $`K_n\ge1+(\beta^n-1)/(\beta-1)\ge\beta^n`$. The other direction follows from lattice counting in the embedding boxes, $`K_n\le O_\beta(n^{d-2}e^{nH})`$. The same counts and signed primitive partitions hold at primes for which the binary endpoint equalities agree on those sites, since every signed zero is an equality of two disjoint binary sums. In particular, at a degree-one reduction and width $`n=\lfloor\log_2p\rfloor`$, any nonzero native signed sum has nonzero integer norm of absolute value at most $`n^d e^{(n-1)H}`$. For fixed $`H<\ln2`$ this is less than $`p`$ at all sufficiently large primes, which proves the required agreement.

For example, allow each piece either gaps below $`1/(23H)`$ or gaps above $`3.2/H`$. The two elementary gap bounds give $`\limsup_{H\to0} HA\le\max(1/23,-\ln(1-e^{-3.2}))<1/22`$. At each fixed source the error per site in (1) tends to zero when $`R/m\to0`$, including a sum over all admitted $`R=o(m)`$. Thus in a width-first sequence of small Salem sources with $`h_n/H\to1`$, these partitions alone cannot reach the lower bound $`(1/(22h_n))^n`$. For simultaneous limits the explicit error in (1) must be controlled as $`d`$ and $`B`$ vary.

The general lower bound uses $`h=(\ln K)/n`$ measured on its actual prime list. Its tuned source can have other reciprocal signatures, and $`h/H\to1`$ is guaranteed here only in the stated Salem width-first regime (or with separate control of that ratio). Neither (1) nor the finite lower bound bounds the proportion of all primitive partitions having these piece restrictions. [Finite lower bound and prime transfer](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md)
