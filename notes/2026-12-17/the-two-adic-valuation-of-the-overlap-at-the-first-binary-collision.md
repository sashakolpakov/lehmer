# The two-adic valuation of the overlap at the first binary collision

Let $`Y_j(t)`$ count the distinct sums of subsets of $`1,t,\ldots,t^{j-1}`$. Suppose that $`Y_\ell(t)=2^\ell`$ and $`Y_{\ell+1}(t)<2^{\ell+1}`$. The integer

~~~math
                  J=2^{\ell+1}-Y_{\ell+1}(t)
~~~

counts the elements common to the first $`\ell`$-site support and its translate by $`t^\ell`$. Fix an integer $`k\ge0`$. If $`v_2(J)\le k`$, the following two bounds hold.

* For a nontorsion algebraic unit $`t`$ of degree $`d`$, its log Mahler measure satisfies $`H\gg_k d/(\ell+1)`$ and $`H\gg_k1/\ln(2+\ell)`$. In particular $`\ell\le C d`$ gives a uniform positive lower bound for $`H`$ at fixed $`k,C`$.
* For the prime marks below, with $`t=x^b`$ and $`n=\lceil\log_2p\rceil`$, the original ordinary support satisfies $`\ln Y_n(x)\gg_k n/\ln(2+\ell)`$ at every sufficiently large prime. This improves the unrestricted bound of order $`n(\ln\ln(3+\ell)/\ln(3+\ell))^3`$ on each bounded-valuation class. [First-collision progression and unrestricted bound](exactly-n-subset-sums-at-the-first-collision-suffice-for-a-uniform-gap.md)

The estimate also holds whenever one shortest signed relation has at most $`k+1`$ runs of nonzero coefficients. Here a run is a maximal interval of consecutive nonzero coefficients, ignoring their signs.

## Counting masks in the overlap

Normalize a signed relation by fixing its leading coefficient to one. Let $`\mathcal R`$ consist of the polynomials $`F(T)=T^\ell+\sum_{i<\ell}f_iT^i`$ with $`f_i\in\{-1,0,1\}`$ and $`F(t)=0`$. For each $`F`$ let $`z(F)`$ be the number of its zero coefficients. Then

~~~math
                        J=\sum_{F\in\mathcal R}2^{z(F)}.               \tag{1}
~~~

Indeed, each shared endpoint determines exactly two words, one with last bit zero and the other with last bit one, since the first $`\ell`$ sites are injective. Subtracting the former from the latter gives its normalized relation. Conversely the nonzero coefficients of this relation prescribe the two bits at their sites, while each zero coefficient permits either common value. Each choice gives a different shared endpoint. A relation must have nonzero constant coefficient, since otherwise dividing by $`T`$ would give a collision on the injective prefix (we assume $`t\ne0`$).

By (1), $`v_2(J)\le k`$ implies that some $`F`$ has at most $`k`$ zero coefficients. Its nonzero positions occupy at most $`k+1`$ runs. Reducing modulo two and multiplying by $`T+1`$ cancels the interior of every run. The product is nonzero, has span $`\ell+1`$, and has at most $`2k+2`$ nonzero coefficients. This last conclusion also follows directly from the run hypothesis.

## How much of the native cube can overlap

There is also an absolute constant $`c>0`$ such that every first collision at a nontorsion algebraic unit satisfies

~~~math
             1-J/2^\ell\ \ge\ \max\big(d/(2\ell),\,c/\ln(2+\ell)\big).
~~~

Write $`S_j`$ for the Shannon entropy of a fair $`j`$-bit sum using natural logarithms. The increments decrease: adding independent noise to a random variable decreases the mutual information between that variable and an input bit. Apply this to the mutual information between the first bit and the sum of all $`j+1`$ bits, which equals $`S_{j+1}-S_j`$ since the remaining $`j`$ sites have the width-$`j`$ law multiplied by the unit. The first $`\ell`$ bits are injective. At the next width, exactly $`J`$ endpoints have two equally likely representatives, and all others have one. Therefore

~~~math
                         S_{\ell+1}-S_\ell=(1-J/2^\ell)\ln2 .
~~~

Take independent width-$`\ell`$ sums $`U,V`$, and put $`A=U+t^\ell V`$, $`B=U-t^\ell V`$. They both have entropy $`S_{2\ell}`$ by bit complementation. Together they determine $`U,V`$. Their common reduction modulo $`2\mathbb Z[t]`$ is uniform on $`2^d`$ residues since $`\ell\ge d`$ and the first $`d`$ bits of $`U`$ supply all residues. Thus $`I(A;B)\ge d\ln2`$ by data processing, giving $`2S_{2\ell}\ge2S_\ell+d\ln2`$. Decreasing increments give the degree term in the claimed bound. [Two-block parity identity](the-entropy-surplus-when-two-ordinary-binary-blocks-are-added.md)

If $`H\le(\ln2)/2`$, the embedding-box bound below gives $`d/\ell\gg1/\ln(2+\ell)`$. For larger $`H`$ the finite-word maximum-atom estimate gives $`S_j\ge jI(H)`$ at every width. Decreasing increments therefore imply $`S_{\ell+1}-S_\ell\ge I(H)\ge I((\ln2)/2)>0`$. This proves the unconditional logarithmic estimate.

## Height and degree

Let $`P`$ be any monic irreducible integral nontorsion factor of this $`F`$, let $`\psi`$ be a root, write $`d=\deg P`$ and $`H=\ln M(P)`$. Its full reduction modulo two divides $`(T+1)\bar F`$. Apply the finite Frobenius determinant inequality with residual prime two, sparsity $`2k+2`$ and degree fraction one. It gives a computable $`c_k>0`$ such that

~~~math
                            H\ge c_k d/(\ell+1).                       \tag{2}
~~~

Multiplicity in the reduction of $`P`$ is allowed. [Finite Frobenius determinant inequality (1)](../2026-12-16/a-finite-frobenius-determinant-bound-for-sparse-residue-relations.md)

If the $`\ell`$-site prefix at $`\psi`$ is injective, then $`2^\ell\le(8\ell)^d e^{\ell H}`$. To see this, form boxes in the real embeddings and in one embedding from each complex conjugate pair, using coordinate intervals of length $`1/2`$ in both real and imaginary parts. Each coordinate of a sum has absolute value at most $`\ell\max(1,|\sigma\psi|)^{\ell-1}`$. Counting the boxes meeting those intervals gives the displayed bound. Two algebraic integers in the same box would have a difference of modulus less than one at every embedding, contradicting the integral norm unless they are equal. For $`H\le(\ln2)/2`$ this gives $`d/\ell\ge (\ln2)/(2\ln(8\ell))`$. Together with (2) it proves the logarithmic native bound. Larger $`H`$ satisfies that bound directly.

A sharper version uses the power-order discriminant deficit $`\Delta=d\ln d-\ln|\mathrm{disc}P|`$. The prefix collision entropy is $`\ell\ln2`$, and $`d\le\ell`$ since $`P\mid F`$. The prefix entropy estimate gives, with $`R=\ell/d`$,

~~~math
 R(\ln2-H)\le\Delta/(2d)+\tfrac12\ln(1+R)+H+O(1).
~~~

For $`H\le(\ln2)/2`$ the logarithm can be absorbed for large $`R`$. Thus $`H\gg_k(1+\max(0,\Delta/d))^{-1}`$. In particular, if $`H\to0`$ on this class then $`R\to\infty`$ and $`\Delta\ge(2\ln2-o(1))\ell`$. [Prefix collision entropy estimate (4)](../2026-12-09/what-near-invariance-of-one-binary-collision-forces-on-the-native-discriminant.md#prefix-collision-and-discriminant-deficit)

## Elementary constants for zero or one omitted site

For a reciprocal $`P`$, if $`v_2(J)\le1`$ one may take $`c_1=(\ln2)/4`$ in (2). With no omitted site, $`\bar P`$ divides $`T^{\ell+1}-1`$. With exactly one hole at $`s`$, reciprocity gives the reversed mask as another multiple of $`\bar P`$. Adding the two masks shows that $`\bar P`$ divides $`T^{|\ell-2s|}-1`$ if $`2s\ne\ell`$, using that $`T`$ is invertible modulo $`\bar P`$. For $`\ell=2s`$ the identity in characteristic two is

~~~math
 (T+1)(1+T+\cdots+T^{2s}+T^s)=(T^s-1)(T^{s+1}-1).
~~~

In general, suppose that $`\bar P`$ divides $`\prod_{i=1}^a(T^{q_i}-1)`$ with positive $`q_i`$. In $`\mathbb Z[\psi]/2`$ the product vanishes. So does $`\prod_i(\psi^{2^r q_i}+1)`$ for every $`r\ge0`$, by Frobenius. Multiplying these factors gives

~~~math
            \prod_i(\psi^{2^j q_i}-1)\ \in\ 2^{j+1}\mathbb Z[\psi].
~~~

The product is nonzero since $`\psi`$ is nontorsion. Its absolute norm is at least $`2^{(j+1)d}`$ and at most $`2^{ad}\exp(2^jH\sum_iq_i)`$. Take $`j=a`$. Here $`a\le2`$ and $`\sum_iq_i\le\ell+1`$, as required.

## Transfer at a prime

Let $`x\in\mathbb F_p^\times`$ have order at least $`n=\lceil\log_2 p\rceil`$. Suppose $`b`$ is a prime with $`b\ge(\ell+1)^{10}`$ and $`b\ell\le\log_2 n`$. At $`t=x^b`$ assume the $`\ell`$-site prefix is injective and the next width has a collision. These assumptions follow from the first-collision progression when its row partition is imposed. Under that partition the observed full overlap equals $`2^{(b-1)\ell}J`$, so its compressed valuation is directly accessible.

Choose $`F`$ as in (1) with at most $`k+1`$ runs and choose an irreducible monic factor $`P`$ of $`F`$ vanishing at $`x^b`$ modulo $`p`$. The order of $`x^b`$ is at least $`n/b>2\ell^2`$ for all sufficiently large $`n`$, uniformly in these parameters. A cyclotomic factor of degree at most $`\ell`$ has index at most $`2\ell^2`$ since $`v\le2\varphi(v)^2`$, so $`P`$ is nontorsion. Any native equality at its root $`\psi`$ reduces at $`x^b`$, hence the native $`\ell`$-site prefix is injective. By (2) and the box estimate, $`H\gg_k1/\ln(2+\ell)`$. Jensen and Parseval also give $`H\le\tfrac12\ln(\ell+1)`$ since $`P\mid F`$.

Even without the run or valuation hypothesis, any first relation supplies a factor with that same upper bound on $`H`$. Everything at compressed width $`\ell+1`$ then lifts: a nonzero signed difference there has log absolute norm at most $`\ell H+d\ln(\ell+1)=O(\ell\ln(2+\ell))<\ln p`$. Consequently the unconditional upper bound for the native overlap applies to $`J`$ at every such prime mark.

For all but bounded pairs $`(b,\ell)`$, the prime-degree radical $`P(T^b)`$ is irreducible. Indeed reducibility would put a $`b`$th root of $`\psi`$ in $`\mathbb Q(\psi)`$ by the prime-degree norm argument. This root generates the same field and has log measure $`H/b`$, contradicting Voutier's degree bound for unbounded pairs under the stated bound on $`b`$. Choose $`\xi`$ a root of $`P(T^b)`$ in the irreducible case, and a root of a marked irreducible factor in the bounded cases. The latter possibilities form a finite list of nontorsion units. Thus $`H'=\ln M(\xi)`$ lies between $`c'_k/\ln(2+\ell)`$ and $`C\ln(2+\ell)`$, and $`\deg\xi\le b\ell\le\log_2 n`$. Its minimal polynomial vanishes at $`x`$ modulo $`p`$. [Radical irreducibility and bounded exceptions](exactly-n-subset-sums-at-the-first-collision-suffice-for-a-uniform-gap.md#a-lower-bound-from-the-compressed-degree-at-any-eligible-prime)

Take $`q=\min(n,\lfloor\ln p/(2\max(1,H'))\rfloor)`$. Every signed difference at width $`q`$ that is nonzero at $`\xi`$ has log absolute norm at most $`qH'+(\deg\xi)\ln(2q)<\ln p`$ for large $`p`$, since $`(\ln n)^2=o(\ln p)`$. The partitions at $`x`$ and $`\xi`$ therefore agree at that width. The native maximum-atom estimate gives $`\ln Y_q(\xi)\ge q I(H')`$, where $`I`$ is increasing and $`I(u)/u\to1`$ as $`u\downarrow0`$. Hence

~~~math
 \frac{\ln Y_n(x)}n\gg \frac{\min(1,H')}{\max(1,H')}
                          \gg_k \frac1{\ln(2+\ell)} .
~~~

This bound still decreases with unbounded compressed width. The valuation argument supplies a constant lower bound for small native measures when $`\ell/d`$ is bounded. It leaves the case of diverging $`\ell/d`$ and unbounded discriminant deficit open. [Native maximum-atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
