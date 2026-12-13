# Sumsets, products and projective maps between two slow strides

Put $`m=\lceil\log_2p\rceil`$ and $`A_m(x)=\{\sum_{0\le j<m}\epsilon_j x^j:\epsilon_j\in\{0,1\}\}`$. Let $`r<s`$ be the first two distinct primes greater than $`\sqrt m`$. Write $`A=A_m(w^r)`$ and $`B=A_m(w^s)`$. Assume that $`w`$ has order greater than $`\sqrt p`$ and coprime to $`rs`$.

For every fixed $`\eta>0`$, on a density-one set of primes, **every** such center with $`|A||B|\le p^{1/4-\eta}`$ satisfies the following estimate. For every fractional linear transformation $`g\in\mathrm{PGL}_2(\mathbb F_p)`$,

```math
 \#\{a\in A:g(a)\in B\}\le 3+s\,2^{\lceil m/s\rceil}.                 \tag{1}
```

The pole contributes no point. Consequently for every $`t\ne0`$ the sumset $`A+tB`$ has at least $`|A||B|/(3+s2^{\lceil m/s\rceil})`$ elements. For every $`u,v`$, each nonzero value of $`(a+u)(b+v)`$ likewise has at most $`3+s2^{\lceil m/s\rceil}`$ representations. Thus two exceptionally small power-word supports already have almost maximal cross sumsets and shifted product sets on the logarithmic scale. Every stride coprime to $`rs`$ through $`2m`$ simultaneously has binary support $`p^{1-o(1)}`$ at these centers. [Two-stride inverse and coprime-stride estimates](binary-subset-sums-at-all-strides-of-one-fast-multiplier.md#recovering-the-common-algebraic-source-from-two-small-supports)

## A common parameter for four matched points

Work on a dyad $`X=2^j<p\le2X`$, so $`m=j+1`$. The linked inverse provides a nontorsion unit $`\gamma`$ with degree $`d\le m/s`$ and Mahler measure at most two. Set $`K=\mathbb Q(\gamma)`$. There is a compatible native lift $`\theta\mapsto w`$ with $`\theta^{rs}=\gamma`$ and $`[K(\theta):K]=rs`$. Write $`E=K(\theta^r)`$, $`F=K(\theta^s)`$. Their degrees over $`K`$ are $`s,r`$, respectively, so $`E\cap F=K`$. Write $`A_0=A_m(\theta^r)`$ and $`B_0=A_m(\theta^s)`$. On the density-one set of the inverse, square-root support lifting gives $`|A_0|\le(1+o(1))|A|`$ and $`|B_0|\le(1+o(1))|B|`$. Therefore we can restrict in advance to catalogue entries with $`|A_0||B_0|\le X^{1/4-\eta/2}`$. The catalogue has $`\exp(O(m/\ln m))`$ entries even at degree $`m`$. All roots of the irreducible binomial over each $`K`$ give conjugate endpoint lists, so one representative per entry suffices.

For four points $`(a_i,b_i)\in A_0\times B_0`$ form the integral cross-ratio comparison

```math
 (a_4-a_1)(a_2-a_3)(b_4-b_3)(b_2-b_1)
 -(a_4-a_3)(a_2-a_1)(b_4-b_1)(b_2-b_3).                                \tag{2}
```

Delete dyadic primes dividing the absolute norm of a nonzero comparison. Every endpoint in the compositum at an embedding is bounded by $`m\max(1,|\theta|)^{sm}`$ at that embedding. Mahler measure at most two gives log norm $`O(drs\ln(2m)+sm)`$ for (2), by summing over the $`rs`$ roots of each conjugate of $`\gamma`$. The number of comparisons per entry is at most $`(|A_0||B_0|)^4\le X^{1-2\eta}`$. Thus these deletions cost $`X^{1-2\eta+o(1)}=o(X/\ln X)`$ primes after the union over the catalogue. Every eligible center at every remaining prime has the property that modular agreement of the two cross-ratios implies native agreement.

Choose any three distinct matched pairs if there are that many. Their two coordinate triples each consist of distinct native values. Every further pair has equal native cross-ratios in $`E`$ and $`F`$, hence their common parameter belongs to $`K`$. The first coordinate is a nonconstant fractional linear function $`h(t)=(u+vt)/(z+ct)`$ over $`E`$ of this parameter. In the basis $`1,\theta^r,\ldots,(\theta^r)^{s-1}`$ over $`K`$, each coordinate of $`h`$ is a rational function over $`K`$ of degree at most $`s`$. Indeed its coordinate column solves the linear system given by multiplication by $`z+ct`$, with right side the coordinates of $`u+vt`$. Cramer's rule gives this degree bound because the determinant is nonzero at every finite parameter in question, where the denominator is invertible in $`E`$. At least one coordinate function is nonconstant because $`h`$ is nonconstant. That coordinate of a word in $`A_0`$ is a binary sum at $`\gamma`$ with at most $`\lceil m/s\rceil`$ sites. Each of its at most $`2^{\lceil m/s\rceil}`$ possible values has at most $`s`$ preimages. Restoring the three anchors gives (1). Choosing a lift per modular point suffices throughout. Fractional linear transformations preserve the cross-ratio, as follows by substituting their formula in (2).

## All slopes for the degree-ten Lehmer unit

There is a stronger threshold for affine graphs with a fixed source. Take any fixed nontorsion unit $`\alpha`$ of log Mahler measure $`H<(\ln2)/4`$. Apply the two-stride forward construction with $`\theta^{rs}=\alpha`$. On a positive proportion of primes in every sufficiently large dyad, it gives fast coprime strides and

```math
 \max_{t\ne0,c}\#\{(a,b)\in A\times B:a+tb=c\}
       \le 2^{\lceil m/s\rceil},\qquad
 \max_{c\ne0}\#\{(a,b)\in A\times B:ab=c\}
       \le 2^{\lceil m/s\rceil}.                                      \tag{3}
```

For the proof let $`D_A=A_0-A_0`$, $`D_B=B_0-B_0`$. A signed sum at $`\alpha`$ on $`j`$ sites has absolute values bounded by $`j\max(1,|\sigma\alpha|)^j`$ at the embeddings $`\sigma`$. The standard integral-point bound for this box gives at most $`\exp(jH+O_\alpha(\ln(2j)))`$ distinct sums. For example, partition the real coordinates and both coordinates of a representative of each complex pair into intervals of their respective radius divided by $`3\exp((jH+d\ln(2j))/d)`$. Two distinct integers in one cell would have a nonzero difference of absolute norm below one. Multiplying the bounds across the $`s`$ independent lanes shows $`|D_A|\le\exp(mH+O_\alpha(s\ln(2m)))`$, and likewise with $`r`$ for $`D_B`$. There are at most $`\exp(4mH+o(m))`$ pairs of products $`d_A d_B`$ to compare, with $`d_A\in D_A,d_B\in D_B`$. Their nonzero difference norms have logarithms polynomial in $`m`$ as above. Thus outside $`o(X/\ln X)`$ primes all equalities between such products lift.

Given two distinct points on a line of nonzero finite slope in the modular grid, fix native lifts $`(a_1,b_1),(a_2,b_2)`$. For every other lifted point the equality

```math
 (a-a_1)(b_2-b_1)=(b-b_1)(a_2-a_1)
```

holds natively. It expresses $`a=a_1+q(a_2-a_1)`$ with $`q\in E\cap F=K`$. Any nonzero coordinate of $`a_2-a_1`$ now determines $`q`$, proving the affine bound. Likewise $`A_0\subseteq D_A`$ and $`B_0\subseteq D_B`$ since both contain zero. At a nonzero modular product, choose one lift $`a_1b_1`$. Every other pair gives $`a/a_1=b_1/b\in K`$ by the same sieve. Any nonzero coordinate of $`a_1`$ determines the ratio and gives the product bound.

For the degree-ten Lehmer unit both supports at these centers have size $`p^{0.23423252\ldots+o(1)}`$. Consequently their product set and **every** sumset $`A+tB`$ for $`t\ne0`$ have size $`p^{0.46846504\ldots+o(1)}`$. If the uniform Mahler gap fails, the same construction supplies arbitrarily small positive exponents with this simultaneous expansion. Inequalities (1) and (3) control combinations between the two slow supports. The positive lower bound on either individual exponent remains open. [Rates at the two slow strides](binary-subset-sums-at-all-strides-of-one-fast-multiplier.md#the-half-determinant-distinguishes-the-divisor-strides)

## The sharp two-stride criterion with all slopes prescribed

Write $`s(\alpha)=\lim_j j^{-1}\log_2|A_j(\alpha)|`$ and $`\sigma=\inf_\alpha s(\alpha)`$ over nontorsion algebraic units. Every sufficiently close approximation to this infimum satisfies the measure cutoff in (3). Indeed the native Gaussian collision inequality at scale one gives

```math
     2^{s(\alpha)}\ge
     \frac{\sum_{j\in\mathbb Z} e^{-j^2}}
          {\sum_{j\in\mathbb Z}e^{-M(\alpha)^2j^2}} .
```

At $`M(\alpha)\ge2^{1/4}`$ this ratio exceeds $`1.18`$. The numerator is at least $`1+2e^{-1}+2e^{-4}>1.7722`$, and the denominator is at most $`1+2e^{-\sqrt2}/(1-e^{-3\sqrt2})<1.494`$. The degree-ten example gives $`2^\sigma\le1.176281`$. [Finite-width Gaussian collision bound, equation (2)](when-a-binary-product-at-a-fractional-power-forces-growth-at-the-original-multiplier.md#from-ordinary-sums-in-the-field-to-a-bounded-list-of-integral-units)

Consequently one can require both estimates in (3) as additional hypotheses in the sharp two-stride test. The density-one lower exponent of $`\max(|A|,|B|)`$ is still exactly $`\sigma`$, even with these hypotheses and all the coprime-stride bounds imposed. The density-one lower estimate follows from the general high-order bound. In the other direction, given any $`\delta>\sigma`$ take a fixed unit with $`s(\alpha)<\min(\delta,\log_2(1.18))`$. The forward construction and (3) produce eligible centers with $`\max(|A|,|B|)<p^\delta`$ on a positive fraction of every sufficiently large dyad. This also shows that the density-one lower exponent of $`\min(|AB|,\min_{t\ne0}|A+tB|)`$ on this class is exactly $`2\sigma`$. For the lower direction of this last assertion, discard the zero factors for products. Both supports have size at least $`m`$ for large $`p`$ since the powers in each list are distinct. Divide the remaining pair count by the bound (3). For the upper direction the product of the two support sizes bounds each image. [Sharp two-stride test](binary-subset-sums-at-all-strides-of-one-fast-multiplier.md)
