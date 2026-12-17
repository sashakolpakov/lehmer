# The entropy of many independently selected blocks inside the original cyclic word

Let $`S_m(x)`$ be the distinct subset sums of $`1,x,\ldots,x^{m-1}`$ in $`\mathbb F_p`$. Write $`Y_m=|S_m(x)|`$, $`n=\lceil\log_2p\rceil`$ and $`g=(\ln Y_n)/n`$. Assume $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Entropy $`H`$ uses natural logarithms.

Fix $`0<\eta<1`$. For sufficiently small $`g\le s(\eta)`$, outside $`O_\eta(X^\eta)`$ primes up to $`X`$ and at all sufficiently large primes under consideration, let $`d`$ be the degree of the unit in the two-block theorem. In particular $`d\ln2\le ng`$ and the binary partition at the prime lifts exactly through width $`n`$. For every integer $`k\ge2`$ and $`0<\gamma<1`$, all but at most $`ng/(\gamma\ln2)`$ widths in

~~~math
             \lceil n/(2k)\rceil\le m\le\lfloor n/k\rfloor
~~~

have the following property. Place $`k`$ disjoint blocks of width $`m`$ anywhere among the first $`n`$ positions, starting at indices $`s_1,\ldots,s_k`$. Let $`U_i`$ be independent random elements of $`S_m(x)`$ with $`H(U_i)\ge\ln Y_m-\Delta`$, where $`\Delta\ge0`$. Set $`r=((1-\gamma)d\ln2-\Delta)_+`$, with $`y_+=\max(y,0)`$. Then

~~~math
 H\left(\sum_{i=1}^k x^{s_i}U_i\right)
 \ge \ln Y_m-\Delta+
 r\,\max\left\{\frac{\lfloor\log_2 k\rfloor}{6},
                  \frac{\log_2(k+1)-3}{2}\right\}.                  \tag{1}
~~~

For example, each $`U_i`$ can be uniform on its own prescribed selection of at least a fixed fraction $`\delta`$ of the distinct endpoints, with $`\Delta=\ln(1/\delta)`$. Take $`k=\lfloor1/(g\ln(1/g))\rfloor`$ as $`g\to0`$. At a fraction $`1-o(1)`$ of the indicated widths the combined sums number at least

~~~math
                  \delta Y_m\exp\big((1/2-o(1))d\ln(1/g)\big).       \tag{2}
~~~

All these choices use the original $`n`$ positions. The entropy estimate also applies to nonuniform laws with that same entropy deficit. [Lifts and prime-exception bound](expansion-of-two-dense-blocks-of-binary-sums-at-almost-every-slow-prime.md#one-exceptional-set-for-all-choices-at-the-prime)

## An entropy inequality in an integral lattice

For independent finitely supported $`X_i`$ in an integral lattice $`O`$, assume $`H(X_i)\ge a`$ and $`H(X_i\bmod 2O)\ge r`$ for each $`i`$, where $`r\ge0`$. We prove the right side of (1), with $`a`$ in place of $`\ln Y_m-\Delta`$, for the entropy of their sum. The factor $`1/2`$ on $`\log_2 k`$ is best possible as $`k\to\infty`$. For independent uniform bits in one dimension the sum has binomial law and entropy at most $`\frac12\ln k+O(1)`$. This follows by adding independent uniform noise on $`[-1/2,1/2]`$ and applying the Gaussian maximum-entropy bound at variance $`k/4+1/12`$. Here $`a=r=\ln2`$.

For independent $`U,V`$, the pair $`(U+V,U-V)`$ determines the two inputs in a torsion-free group. Its two coordinates have the same value modulo $`2O`$. Hence

~~~math
 H(U+V)+H(U-V)\ge H(U)+H(V)+H((U+V)\bmod 2O).
~~~

The last term is at least the parity entropy of either input by conditioning on the other. Every nonempty partial sum, with any choice of signs, therefore has parity entropy at least $`r`$.

For a nonempty set $`I`$ of indices let $`G(I)=H(\sum_{i\in I}X_i)-a\ge0`$ and put $`G(\varnothing)=0`$. For signs $`\epsilon_i`$ let $`G_\epsilon(I)`$ be the analogous signed quantity. When $`|I|=2^j`$, independent uniform signs give $`\mathbb E_\epsilon G_\epsilon(I)\ge jr/2`$. Split into equal halves and reverse all signs of the second half. This preserves their joint sign law. The preceding inequality gives the mean of the two child entropies plus $`r/2`$ at each merge. Induction starts at one input. For general $`k=|I|`$ retain a subset of size $`2^{\lfloor\log_2 k\rfloor}`$ and add the remaining independent inputs, which can only increase entropy. Thus the mean signed gain is at least $`r\lfloor\log_2 k\rfloor/2`$.

The unsigned sum satisfies the entropic Ruzsa inequality

~~~math
                   H(U-V)\le 3H(U+V)-H(U)-H(V)
~~~

for independent $`U,V`$. Indeed for independent $`X,Y,Z`$ the pair $`(X-Y,Y-Z)`$ determines $`X-Z`$. Its entropy conditional on $`X-Z`$ is at least its entropy conditional on $`X,Z`$, namely $`H(Y)`$. This proves the triangle inequality for difference entropies. With $`U'`$ an independent copy, adding the independent $`U`$ cannot increase the mutual information between $`U'`$ and $`U'+V`$. Therefore $`H(U+U')\le H(U+U'+V)\le2H(U+V)-H(V)`$. Use the triangle inequality on $`U,-U',V`$ to obtain the displayed bound. [Tao, sumset inequalities for Shannon entropy](https://arxiv.org/abs/0906.4387)

Partition $`I`$ into the plus and minus signs, giving $`I_+,I_-`$. The unsigned inequality gives $`3G(I)\ge G_\epsilon(I)+G(I_+)+G(I_-)`$. If one part is empty this still holds by $`G(I)\ge0`$. Define $`b(0)=0`$, $`b(k)=\lfloor\log_2k\rfloor`$ for $`k\ge1`$. If $`I_{1/2}`$ retains each index independently with probability one half, averaging yields

~~~math
 G(I)\ge \frac r6 b(k)+\frac23\mathbb E G(I_{1/2}).
~~~

This already proves the first gain in (1). Iterating the inequality and dropping the nonnegative remainder gives

~~~math
 G(I)\ge \frac r6\sum_{j\ge0}(2/3)^j\mathbb E b(B_j),
 \qquad B_j\ \text{has binomial law with parameters }k,2^{-j}.
~~~

For $`u=2^{-j}`$, integrating $`(1-u+uz)^k`$ on $`0\le z\le1`$ gives $`\mathbb E(1+B_j)^{-1}\le1/((k+1)u)`$. Concavity of the logarithm gives $`\mathbb E\log_2(1+B_j)\ge\log_2(k+1)-j`$. Since $`b(v)\ge\log_2(1+v)-1`$ also at $`v=0`$, the last series is at least $`r(\log_2(k+1)-3)/2`$. This proves the unsigned inequality.

## Transfer to disjoint positions at the prime

Use the marked degree-$`d`$ algebraic unit $`\alpha`$ in the two-block theorem and set $`O=\mathbb Z[\alpha]`$. Write $`A_j=\ln |S_j(\alpha)|`$. In the current range $`A_n=ng`$ and we can take $`d\le n/2`$. Every $`m`$ in our interval satisfies $`m+d\le n`$. Since $`A_j`$ is nondecreasing, each increment of $`A`$ occurs at most $`d`$ times in the sum of $`A_{m+d}-A_m`$ over that interval. That sum is at most $`dng`$. At most $`ng/(\gamma\ln2)`$ widths can therefore have $`A_{m+d}-A_m>\gamma d\ln2`$.

At every remaining width, each parity fiber of $`S_m(\alpha)`$ has size at most $`e^{A_{m+d}}/2^d`$. The $`2^d`$ endings formed by appending $`d`$ power-basis digits translate a fiber into disjoint residues modulo $`2O`$. Since $`A_m=\ln Y_m`$, the entropy conditional on parity of any law on these endpoints is at most $`\ln Y_m-(1-\gamma)d\ln2`$. Each input lifts uniquely by equality of the binary partitions. Its parity entropy is at least $`r`$. Multiplication by $`\alpha^{s_i}`$ preserves both its entropy and its parity entropy. Apply the lattice estimate to the independently lifted and scaled variables. Every possible total belongs to $`S_n(\alpha)`$ since the blocks are disjoint. Injectivity of reduction on this set preserves the entire output law, proving (1). [Parity-fiber counting argument](expansion-of-two-dense-blocks-of-binary-sums-at-almost-every-slow-prime.md#parity-classes-of-one-block)

For (2) take $`\gamma=\sqrt{kg}`$. The fraction of omitted widths is $`O(\sqrt{kg})=o(1)`$ since $`n/k\to\infty`$ by $`ng\ge\ln2`$. The witness has log Mahler measure at most $`g+O(e^{-c/g})`$, so its degree tends to infinity by finiteness at bounded degree. Thus $`r=(1-o(1))d\ln2`$ at fixed $`\delta`$, and $`\ln k\sim\ln(1/g)`$. Entropy is at most the logarithm of support size. The gain in (2) is additional to the selected one-block size. A positive uniform rate for the full support still requires control when $`d\ln(1/g)=o(n)`$.
