# An extensive Shannon entropy surplus for two ordinary binary power bases

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$. Select the $`2d`$ positions in the disjoint intervals $`0,\ldots,d-1`$ and $`h,\ldots,h+d-1`$, with $`h\ge d`$. Write $`P`$ for the sum of these powers with independent fair binary digits. Its Shannon entropy in nats satisfies

~~~math
                 H(P)\ \ge\ \left(\tfrac32\ln 2+
                            \tfrac1{192}\ln(256/245)\right)d .
~~~

The surplus above $`(3d/2)\ln 2`$, the entropy of two identical bases, is proportional to the degree at every allowed stride. For consecutive blocks the earlier Shannon estimate already gave a surplus of at least $`d/36000`$. The bound above improves that coefficient and applies at every separated stride. The earlier cardinality and collision estimates also gave exponential gains in the degree. The proof here estimates a conditional mutual information to obtain the Shannon bound. [Entropy of independent binary bases](../../research/lehmer-mahler-measure/entropy-power-growth-from-independent-binary-bases.md) · [Strict collision bound](../../research/lehmer-mahler-measure/a-strict-collision-bound-for-two-consecutive-power-bases.md) · [Cardinality bound](../../research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md)

In the integral basis $`1,\alpha,\ldots,\alpha^{d-1}`$ let $`T`$ be the matrix for multiplication by $`\alpha^h`$. It is unimodular. The earlier rank and minor estimates give $`t>d/48`$ common rows on which two disjoint sets of $`t`$ columns give nonsingular rational minors. More explicitly, the rank distance from $`T`$ to every rational monomial matrix exceeds $`d/8`$, and the minimum such distance is at most $`6t`$ for the largest pair of minors. For the rank estimate, the required binomials $`\alpha^{h-u}-a`$ are nonzero for $`|u|<d`$ and $`a\in\mathbb Q^\times`$. A rational power of the unit would itself be a rational unit and hence $`\pm1`$, contradicting nontorsion. The minors may have arbitrary nonzero integer determinants. [Power-matrix rank estimate](../../research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md#multiplication-by-a-separated-power) · [Two minors on common rows](../../research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md#a-quantitative-bound-for-two-bases)

## The conditional entropy of the two opposite readings

Let $`U,V`$ be independent uniform binary vectors. Put $`P=U+TV`$, $`M=U-TV`$ and $`R=P\bmod 2=M\bmod 2`$. Both readings have entropy $`H(P)`$, by bit complementation in the second block, and together they determine the inputs. The shared residue is uniform and independent of $`V`$. Hence

~~~math
                2H(P)-3d\ln 2=I(P;M\mid R).
~~~

We estimate the conditional mutual information through the support of the **sum of the two readings**. Define the even function $`v`$ on the integers by $`v(0)=v(1)=1`$, $`v(2)=1/2`$ and $`v(t)=0`$ for $`|t|>2`$. If $`\xi`$ is the difference of two independent uniform binary vectors, then

~~~math
                  I(P;M\mid R)\ge-\ln\mathbb E\prod_i v((T\xi)_i).
~~~

Under the true conditional law, $`(P+M)/2`$ belongs to the binary cube. Relative entropy from the product of the two conditional marginals is therefore at least minus the logarithm of the probability of this event under that product law. Average over $`R`$ and apply Jensen's inequality. To compute the resulting probability sample independent binary vectors $`V,V'`$ and a single uniform parity vector $`R`$. In the first reading $`U`$ is determined by $`U=R\mathbin{\mathrm{xor}}(TV\bmod2)`$. In the second, $`U'`$ is obtained from $`V'`$ with the same $`R`$. The sum of the readings is $`U+U'+T(V-V')`$. In a coordinate where $`w=(T(V-V'))_i`$ is odd, the two binary digits are opposite and the sum lies in $`\{0,2\}`$ exactly when $`w=\pm1`$. For even $`w`$ the digits coincide. Their common value is fair while averaging over $`R_i`$, giving probability one at zero, one half at $`\pm2`$ and zero elsewhere. The independent coordinates of $`R`$ give the asserted product.

## Why two nonsingular minors give an extensive surplus

Retain the $`t`$ common rows and denote the projected random variable $`T\xi`$ by $`Z`$. Write $`\mu`$ for its law on $`\mathbb Z^t`$. Independence of the coordinates of $`\xi`$ and Parseval on the torus give

~~~math
                      \sum_k\mu(k)^2\ \le\ (70/256)^t .
~~~

Indeed the characteristic function of one digit difference at frequency $`y`$ is $`\cos^2(\pi y)`$. Its squared modulus in Parseval is $`\cos^4(\pi y)`$. Discard the factors from all columns outside the two minors, as these factors are at most one. Cauchy–Schwarz on the torus between the two remaining products gives the geometric mean of two integrals with eighth powers. The transpose of each integer minor maps the torus onto itself, preserving Haar measure since its determinant is nonzero. Each integral thus equals the $`t`$-th power of the mean of $`\cos^8(\pi y)`$, namely $`\binom84/2^8=70/256`$.

The weight in the support event has squared norm $`\sum_{j\in\mathbb Z}v(j)^2=7/2`$. Discarding unselected rows and applying Cauchy–Schwarz to the product weight and $`\mu`$ therefore gives

~~~math
    \mathbb E\prod_i v((T\xi)_i)
      \ \le\ \|v\|_2^t\|\mu\|_2
      \ \le\ (245/256)^{t/2}.
~~~

Consequently $`I(P;M\mid R)\ge (t/2)\ln(256/245)`$. The entropy identity and $`t>d/48`$ prove the stated bound. The same argument gives the explicit surplus $`(t/4)\ln(256/245)`$ for any two unimodularly related integral bases admitting the specified pair of minors.

At a prime where the binary word equality partition on these positions is preserved, all endpoint probabilities transfer. For a scalar reduction of $`\alpha`$ modulo $`p`$, it suffices to have $`p>(2d)^d M(\alpha)^{h+d-1}`$ by taking the integral norm of every nonzero native signed difference. The bound concerns two blocks. A uniform long-word entropy rate at every degree remains open.
