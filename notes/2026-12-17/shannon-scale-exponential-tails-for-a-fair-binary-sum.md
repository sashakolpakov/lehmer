# Shannon-scale exponential tails for a fair binary sum

Take any elements $`a_1,\ldots,a_n`$ of an abelian group and put $`X=\sum_i B_i a_i`$ for independent fair bits. Write $`\mu`$ for its law, $`I=-\ln\mu(X)`$ for its random information, and $`H=\mathbb EI`$ for its Shannon entropy. All entropies use natural logarithms. For $`0<\gamma\ne1`$ write $`H_\gamma=(1-\gamma)^{-1}\ln\sum_x\mu(x)^\gamma`$ over the support.

**Theorem.** The endpoint law satisfies

~~~math
 H_\gamma\le H/\gamma\quad(0\lt\gamma\lt1),\qquad
 H_\gamma\ge H/\gamma\quad(1\lt\gamma\le4).
~~~

More generally $`\gamma H_\gamma`$ is nondecreasing on $`0<\gamma\le4`$, taking the value $`H`$ at one. The comparison is uniform in the number of bits and the group. In exponential moment form the two bounds read

~~~math
 \ln\mathbb E e^{s(I-H)}\le\frac{Hs^2}{1-s}\quad(0\le s\lt1),
 \qquad
 \ln\mathbb E e^{s(H-I)}\le\frac{Hs^2}{1+s}\quad(0\le s\le3).
~~~

For $`H>0`$ this gives the following upper and lower tails by exponential Markov and optimization.

~~~math
 \Pr(I\ge H+u)\le \exp[-(\sqrt{H+u}-\sqrt H)^2]\quad(u\ge0),
~~~

~~~math
 \Pr(I\le H-u)\le
 \begin{cases}
 \exp[-(\sqrt H-\sqrt{H-u})^2],&0\le u\le15H/16,
 \\ \exp(9H/4-3u),&15H/16\le u\le H .
 \end{cases}
~~~

For $`u>0`$ the optimizing positive tilt on the upper side is $`1-\sqrt{H/(H+u)}`$. On the lower side it is $`\sqrt{H/(H-u)}-1`$, truncated at three. The upper moment bound also recovers $`\mathop{\mathrm{Var}} I\le2H`$ by differentiation at zero. The constant case $`H=0`$ is deterministic. Earlier work bounds varentropy for group walks and compares positive-order entropies with min-entropy for weighted real Bernoulli sums. The estimates here compare directly with Shannon entropy. [Hermon, Huang, Pedrotti and Salez](https://arxiv.org/abs/2409.16869) · [Li, Theorem 1.4](https://arxiv.org/pdf/2609.01529#page=2) · [Earlier binary variance bound](varentropy-and-support-size-for-sums-of-independent-binary-choices.md)

## Entropy conditional on an endpoint

Fix $`-1<t\le3`$, $`t\ne0`$, and put $`G=\mu(X)^t`$. Define $`\mathcal E(G)=\mathbb E[G\ln G]-\mathbb E[G]\ln\mathbb E[G]`$. On the product cube, entropy tensorization bounds $`\mathcal E(G)`$ by the sum of the expected one-bit entropies conditional on the other bits. For example, this follows by taking the relative entropy of the law of the cube tilted by $`G/\mathbb EG`$ against the product law and applying the chain rule in coordinate order. Conditioning on all the other coordinates decreases the conditional Shannon entropies further. In each one-bit entropy one may upper bound by the mean of $`G\ln(G/A)-G+A`$ for any $`A>0`$ fixed by the other bits. The excess is the same nonnegative expression evaluated at the conditional mean of $`G`$.

For bit $`i`$ take $`Y_i=X-B_i a_i`$ with law $`\nu_i`$, and choose $`A=\nu_i(Y_i)^t`$. Write $`q_b(x)=\Pr(B_i=b\mid X=x)`$. Bayes' rule gives $`\mu(X)=\nu_i(Y_i)/(2q_{B_i}(X))`$. Thus the conditional-on-$`X`$ contribution of this bit to the bound for $`\mathcal E(G)`$ is

~~~math
 G\left[\sum_{b=0}^1q_b(X)(2q_b(X))^t-1-tD_i(X)\right],
 \qquad D_i(X)=\sum_{b=0}^1 q_b(X)\ln(2q_b(X)).
~~~

Zero masses are omitted. For either sign of $`t`$ in the stated range, and every binary probability vector $`q`$, we have

~~~math
 \sum_b q_b(2q_b)^t-1\le t(1+t)\sum_b q_b\ln(2q_b).                    \tag{1}
~~~

To see this write $`q_0=(1+u)/2`$, $`q_1=(1-u)/2`$, and use symmetry to take $`0\le u\le1`$. The two sides agree through the first derivative at zero. The second derivative of the binary divergence is $`1/(1-u^2)`$. Dividing the second derivative of the left side by $`t(1+t)/(1-u^2)`$ gives

~~~math
 \frac{(1-u)(1+u)^t+(1+u)(1-u)^t}{2}.
~~~

For $`0<t\le1`$, concavity bounds this weighted mean by $`(1-u^2)^t\le1`$. For $`1\le t\le3`$, the same expression is $`(1-u^2)((1+u)^{t-1}+(1-u)^{t-1})/2`$. The power-mean inequality bounds it by $`(1-u^2)(1+u^2)^{(t-1)/2}\le1`$. For $`-1<t<0`$, convexity bounds it below by $`(1-u^2)^t\ge1`$, and the factor $`t(1+t)`$ is negative. In both cases the second derivative of the left side is bounded above by that of the right. Integrate twice and extend to the endpoints by continuity.

Conditional on $`X=x`$, the input word is uniform on its fiber of size $`2^n\mu(x)`$. Conditional Shannon entropy subadditivity at this *fixed* $`x`$ gives

~~~math
 \sum_i D_i(x)\le n\ln2-\ln(2^n\mu(x))=-\ln\mu(x).
~~~

Combining this inequality with (1) gives $`\mathcal E(G)\le t^2\mathbb E[GI]`$. Put $`K(t)=\ln\mathbb E\mu(X)^t`$. Then $`t(1+t)K'(t)\le K(t)`$, or equivalently

~~~math
 \frac{d}{dt}\left(\frac{1+t}{t}K(t)\right)\le0 .
~~~

The expression in parentheses tends to $`-H`$ at zero. For positive $`t`$ it is at most $`-H`$, and for negative $`t`$ it is at least $`-H`$. Both cases give $`K(t)\le-tH/(1+t)`$. The decreasing expression is $`-(1+t)H_{1+t}`$ and has the same limit $`-H`$ from both sides of zero. This gives monotonicity across the whole interval and proves the assertions.

## The probability of recovering independent endpoints

Suppose $`k`$ independent fair sums are observed through one of at most $`p`$ messages. Their groups, lengths and weights may differ. Write $`J`$ for the sum of their Shannon entropies. For any observation rule, the optimal probability $`s`$ of recovering the entire tuple with one guess obeys

~~~math
             s\le\exp\!\left(-\frac{(J-\ln p)_+^2}{4J}\right)\quad(J>0).
~~~

For a fixed deterministic decoder at most $`p`$ tuples are guessed. Hölder's inequality and independence give for $`0<t\le1`$ the log upper bound $`t\ln p/(1+t)-tJ/(1+t)^2`$. On putting $`v=t/(1+t)`$ this is $`v\ln p-v(1-v)J`$. Its minimum on $`[0,1/2]`$ is the claimed exponent. Randomizing cannot improve the optimum.

In particular the logarithmic success target $`-\ln s\ge B`$ holds whenever $`J\ge(\sqrt{L+B}+\sqrt B)^2`$ with $`L=\ln p`$. For the original five consecutive blocks, a violation at $`B=\ln\lceil\exp((\ln(2n))^2)\rceil`$, $`n=\lceil\log_2p\rceil`$, therefore forces $`5H\le L+O(\sqrt n\ln n)`$ at every prime. This conclusion uses the original residues and permits repeated subset sums with arbitrary multiplicities. [Consecutive-block test](the-decoding-threshold-for-separated-ordinary-subset-sums.md#one-guess-from-an-unbroken-ordinary-word)
