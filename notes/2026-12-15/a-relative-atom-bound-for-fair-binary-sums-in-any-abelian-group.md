# A relative atom bound for fair binary sums in any abelian group

Let $`g_1,\ldots,g_n`$ belong to an abelian group, and write $`\mu`$ for the law of $`S=\sum_i B_i g_i`$ with independent fair bits $`B_i`$. Put $`a=\max_z\mu(z)`$ and $`C=\sum_z\mu(z)^2`$. Then

~~~math
 C\ge a^{3/2},\qquad H_2(S)\le\tfrac32H_\infty(S),\qquad
 \frac{\max_z\mu(z)^2}{C}\le C^{1/3}.                                      \tag{1}
~~~

Here $`H_2=-\log C`$ and $`H_\infty=-\log a`$. The estimate includes arbitrary repeated weights and every finite cyclic group. For comparison, at order two Li's Theorem 1.4 gives the factor $`2`$ for real weights as part of a family of comparisons over all positive Rényi orders. [Li, Theorem 1.4](https://arxiv.org/html/2609.01529v2#S1)

## What the sum and difference of two bits record

Use $`D(P\Vert Q)=\sum_y P(y)\log(P(y)/Q(y))`$ for relative entropy. For a bit with bias $`s=2\Pr(B=1)-1`$ let $`J(s)`$ be its divergence from the fair bit. The function $`J`$ is even and increases on $`[0,1]`$. Let $`U,V`$ be independent bits with biases $`s,t`$. Let $`Q_+`$ and $`Q_-`$ be the laws of the integer sum and integer difference of two independent fair bits. Then

~~~math
 D(\mathcal L(U+V)\Vert Q_+)+D(\mathcal L(U-V)\Vert Q_-)
       =J(s)+J(t)+J(st).                                                       \tag{2}
~~~

Indeed the parity $`U\oplus V`$ is recorded by either statistic and its divergence from fair parity is $`J(st)`$. On even parity the integer sum distinguishes both possible pairs and the difference is constant. On odd parity the difference distinguishes the pairs and the sum is constant. The reference pair conditioned on either parity is uniform on its two choices. Thus, in the sum of the two divergence chain rules, the parity divergence is counted twice and each conditional divergence of the ordered pair is counted once. The divergence of the full pair is $`J(s)+J(t)`$, proving (2), including deterministic bits with the usual zero-mass convention.

## Conditioning on a fiber

Fix a value $`z`$ with $`\mu(z)=a`$ and let $`X,Y`$ be independent uniform words in its binary fiber $`F`$. Each word has divergence $`L=\log(1/a)`$ from a uniform fair word. Form the integer vectors $`Z^+=(X_i+Y_i)_i`$ and $`Z^-=(X_i-Y_i)_i`$. Compare them with the product laws $`Q_+^{\otimes n}`$ and $`Q_-^{\otimes n}`$. Under the fiber conditioning, their weighted sums are respectively $`2z`$ and $`0`$. Under the product reference laws those events have probabilities

~~~math
 \sum_y\mu(y)\mu(2z-y)\le C,\qquad \sum_y\mu(y)^2=C.
~~~

The first bound is Cauchy–Schwarz. A law supported on an event of reference probability at most $`C`$ has divergence at least $`\log(1/C)`$ by applying data processing to the indicator of that event. This gives the same lower bound on both vector divergences.

For the upper bound let $`s_i,t_i`$ be the conditional biases of $`X_i,Y_i`$ given the respective individual prefixes. Given the two prefixes these bits are independent. In the chain rule for either vector divergence, the past $`Z^\pm_{<i}`$ is a function of the two prefixes. The conditional law given this past is a mixture of the conditional laws given both prefixes. Convexity of divergence in its first argument therefore bounds the vector divergence by the sum of the expected one-coordinate divergences given both prefixes. Adding the two bounds and applying (2) gives

~~~math
 2\log(1/C)\le \sum_i\mathbb E[J(s_i)+J(t_i)+J(s_it_i)]
               \le 3L.
~~~

Indeed $`J(s_it_i)\le J(s_i)`$ since $`|t_i|\le1`$, and the chain rule for either fiber word gives $`\sum_i\mathbb E J(s_i)=\sum_i\mathbb E J(t_i)=L`$. This proves (1).

For the cyclic word with weights $`1,x,\ldots,x^{n-1}`$ put $`K=C^{-1}`$. Even the largest individual residue contributes at most $`K^{-1/3}`$ of the additive collision probability. Over a field the product of two independent copies of the word is zero with probability $`2\mu(0)-\mu(0)^2`$. Its squared contribution to the collision probability of the product is at most $`4K^{-4/3}`$. This estimate holds separately at each prime and each multiplier.
