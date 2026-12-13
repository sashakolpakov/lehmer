# The rectangular entropy profile of two slow binary readings

Let $`\alpha`$ be a fixed nontorsion algebraic unit. In an $`a`$ by $`b`$ rectangle choose independent fair bits $`e_{ij}`$ with indices starting at zero. The observation $`Z_{a,b}`$ consists of every row sum $`\sum_j e_{ij}\alpha^j`$ and every column sum $`\sum_i e_{ij}\alpha^i`$. Write $`H_u`$ for Rényi entropy in nats of order $`0\le u\le\infty`$. In particular $`H_0`$ is log support, $`H_1`$ is Shannon entropy, and $`H_2`$ is negative log collision probability. Put

```math
 J_u(\alpha)=\inf_{L\ge1}\frac{H_u(Z_{L,L})}{L^2},\qquad
 h_u(\alpha)=\inf_{L\ge1}\frac1L H_u\left(\sum_{i\lt L}e_i\alpha^i\right).
                                                                    \tag{1}
```

These constants give the exact joint and marginal rates for the two prescribed prime strides above the square root of the binary width. Take $`m=\lceil\log_2 p\rceil`$ and let $`r<s`$ be the first two primes above $`\sqrt m`$. At a native root $`\theta^{rs}=\alpha`$, evaluate one fair width-$`m`$ word $`U`$ at $`\theta^r,\theta^s`$. The joint entropy divided by $`m`$ tends to $`J_u(\alpha)`$, and each marginal entropy divided by $`m`$ tends to $`h_u(\alpha)`$. The statements hold for every $`u`$, including both endpoints.

If the native binary support exponent $`h_0(\alpha)/\ln2`$ is less than $`1/2`$, the same conclusions hold on a positive proportion of each sufficiently large prime dyad at compatible roots $`w^{rs}=\alpha\bmod p`$ of order exceeding $`\sqrt p`$. The conditional Shannon entropy of either reading given the other, divided by $`m`$, tends to $`J_1-h_1`$. The mutual information divided by $`m`$ tends to $`2h_1-J_1`$. These formulas apply to fixed sources arbitrarily close to the infimum defining the two-stride test. [Two-stride construction and preservation of the individual native partitions](binary-subset-sums-at-all-strides-of-one-fast-multiplier.md#how-many-distinct-native-sums-can-merge-modulo-the-prime)

## A cut in a one-dimensional word

For a length-$`n`$ word at $`\alpha`$, fix a cut after $`c`$ digits. If a second word gives the same total, their signed difference $`v_i`$ gives the algebraic integer

```math
       z=\sum_{i\lt c}v_i\alpha^{i-c}=-\sum_{i=c}^{n-1}v_i\alpha^{i-c}.
```

Integrality uses that $`\alpha`$ is a unit. At a conjugate of modulus $`R>1`$ the left side has modulus at most $`1/(R-1)`$. At $`R<1`$ the right side has modulus at most $`1/(1-R)`$. At a conjugate of modulus one the bound is $`n`$. The Minkowski embedding of the integers of $`\mathbb Q(\alpha)`$ is a fixed lattice. Disjoint balls of a fixed radius about its points, or a bounded fundamental domain, therefore bound the number of possible carries by $`K_\alpha(n)=C_\alpha(n+1)^v`$, where $`v`$ is the number of conjugates on the unit circle, counting both members of a complex pair. Increase $`C_\alpha\ge1`$ if necessary. In particular the bound is independent of $`n`$ for a hyperbolic unit.

For one fixed total, choose one realizing word. The difference of any other prefix sum from this prefix is $`\alpha^c z`$, so the total admits at most $`K_\alpha(n)`$ different pairs of segment sums. A cyclic rotation of the exponents preserves the two segments of a suitable cut, up to swapping and multiplying their sums by powers of $`\alpha`$. Consequently, at fixed original endpoint there are at most $`K_\alpha(n)`$ possible rotated endpoints. Applying the inverse rotation gives the same bound in the other direction.

For later use, if a discrete observation is refined by splitting each outcome into at most $`K`$ outcomes, each $`H_u`$ increases by at most $`\ln K`$. For $`u\ne0,1,\infty`$ apply the power mean inequality to the probabilities within each original outcome. The endpoint orders follow by support counting, the Shannon chain rule and the largest atom, respectively. Thus two observations with at most $`K`$ possible values given the other, in both directions, have all their Rényi entropies within $`\ln K`$, by taking their common refinement.

## From the prime strides to an ordinary rectangle

Put $`D=rs`$. By the prime number theorem, $`D=m+o(m)`$. First extend the word at its upper end to all $`D`$ sites. For every entropy order this changes the joint and each marginal entropy by at most $`(D-m)\ln2`$. In fact the extended law is a mixture of translates of the original law by an independent suffix. Its entropy increases by concavity of the relevant power sum for $`0<u<1`$ and convexity for $`u>1`$, together with the corresponding Shannon, support and maximum-atom facts. It is bounded above by the entropy of the original observation together with the fresh independent bits.

Write $`K=\mathbb Q(\alpha)`$. At large $`m`$, $`\theta^r`$ has degree $`s`$ over $`K`$, and $`\theta^s`$ has degree $`r`$. Indeed the nonzero class of $`\alpha`$ in the unit lattice modulo torsion is indivisible by all sufficiently large primes. Taking the relative norm in $`\beta^\ell=\alpha`$ then forces $`\ell`$ to divide the extension degree, which is at most $`\ell`$. Thus the reading at $`\theta^r`$ separates all exponents modulo $`s`$, giving $`s`$ independent lanes with powers of $`\alpha`$ in increasing order along each lane. The other reading separates exponents modulo $`r`$. [Native lane decomposition](binary-subset-sums-at-all-strides-of-one-fast-multiplier.md#independent-residue-classes-in-characteristic-zero)

Index the full word by $`n=ir+js\bmod D`$, with $`0\le i<s`$, $`0\le j<r`$ and $`0\le n<D`$. These are exactly the $`D`$ sites, each occurring once. For fixed $`i`$, increasing $`j`$ increments $`n`$ by $`s\bmod D`$. Thus this row is a lane at $`\theta^r`$, and its natural powers of $`\alpha`$ run in the standard cyclic order, rotated by an offset depending on $`i`$. For fixed $`j`$ the columns are the analogous rotated lanes at $`\theta^s`$. By the cut estimate, the native full joint observation and the ordinary $`Z_{s,r}`$ have at most

```math
                   K_\alpha(r)^s K_\alpha(s)^r
```

possible values given each other, in either direction. This costs $`O_\alpha((r+s)\ln(2m))=o(m)`$ in entropy for every order. The individual observations have the entropy of $`s`$ independent length-$`r`$ one-dimensional words, or $`r`$ independent length-$`s`$ words, exactly at full width. Rotating the digits has no effect on each marginal law.

## Finite rectangles approximate the limiting rates

A rectangle's observation is a deterministic function of the observations on two contiguous rectangular pieces cut along one direction. The observations of those pieces are independent. Thus $`H_u(Z_{a,b})`$ is separately subadditive in each side. The one-dimensional observation has the usual subadditivity. Tiling large rectangles by fixed $`L`$-squares and bounding the unused strips by their bit counts gives upper limit at most $`J_u`$ when both sides tend to infinity. Conversely, tiling increasingly large squares by copies of any fixed rectangle gives $`J_u\le H_u(Z_{a,b})/(ab)`$. These two estimates, and their one-dimensional analogues, identify (1) as the respective limits.

The finite-box calculation has a two-sided error bound, uniform in entropy order. Split a $`2L`$-square into four $`L`$-squares. Given a full row sum or column sum, each of its two half sums is determined by one of at most $`K_\alpha(2L)`$ segment pairs. Hence the tuple of all four observations has at most $`K_\alpha(2L)^{4L}`$ values given the full observation. Independence of the quadrants gives

```math
   0\le4H_u(Z_{L,L})-H_u(Z_{2L,2L})\le4L\ln K_\alpha(2L).
```

Divide by $`4L^2`$, iterate at $`2^jL`$ and pass to the limit. This proves

```math
  0\le \frac{H_u(Z_{L,L})}{L^2}-J_u
       \le\sum_{j\ge0}\frac{\ln K_\alpha(2^{j+1}L)}{2^jL}
       = O_\alpha\!\left(\frac{1+v\ln(2L)}L\right).                     \tag{2}
```

The same proof for a single cut gives the corresponding approximation for $`h_u`$. The constants in (2) can depend on the unit and its embeddings. This establishes the asserted exact rates in characteristic zero. For the prime-field assertion, the cited reduction result preserves the complete equality partitions of both individual readings, since their native supports are $`p^{h_0/\ln2+o(1)}`$ with exponent below one half. It therefore preserves their joint partition and all these entropies.

## How much information the two readings share at small Mahler measure

Put $`H=\ln M(\alpha)`$. For all $`n`$, the number of distinct sums at $`\alpha`$ is $`\le\exp(nH+O_\alpha(\ln(2n)))`$ by counting algebraic integers in their archimedean box. Consequently $`h_1\le h_0\le H`$. The distinct minimal polynomials of $`\theta^r,\theta^s`$ are $`P(T^s), P(T^r)`$ for $`P`$ the minimal polynomial of $`\alpha`$. Equality of two native joint words is exactly divisibility of their difference by the product, which is monic with unit constant and log Mahler measure $`2H`$. The uniform finite-width **fair collision** estimate for this polynomial gives

```math
    J_2\ge 2H-\frac{113}{2940}(2H)^3+O(H^4)\qquad (H\downarrow0).
```

Here the comparison theorem's error constant is absolute, and no degree bound on the product is needed. [Seven-site fair collision estimate](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md#a-sharp-coefficientwise-moment-bound-for-one-fair-layer)

Since $`J_0\ge J_1\ge J_2`$, the limiting mutual information and the deficit in the joint support compared with the product of the two marginal sizes satisfy

```math
 \begin{split}
       0\le 2h_1-J_1&\le \frac{226}{735}H^3+O(H^4),
       \\ 0\le 2h_0-J_0&\le \frac{226}{735}H^3+O(H^4).
 \end{split}                                                           \tag{3}
```

Thus conditioning on the first reading loses at most a cubic term per site from the Shannon information of the second, uniformly as the log Mahler measure tends to zero. In that regime both unconditional and conditional Shannon rates equal $`H+O(H^3)`$. The estimates still allow these rates to tend to zero with $`H`$. In the fixed-source prime-field statement, the small-$`H`$ bounds concern the limits along the corresponding prime families after fixing each unit.

## Conditional information at a typical first endpoint

Write $`A=U(\theta^r)`$, $`B=U(\theta^s)`$, and $`c_\alpha=J_1-h_1`$. All but an exponentially small total probability of first endpoints have the same conditional information rate. More precisely, for each fixed $`\epsilon>0`$ there is $`a=a(\alpha,\epsilon)>0`$ such that, outside a set of $`A`$-values of total probability at most $`e^{-am}`$, the conditional law of $`B`$ puts at least $`1-e^{-am}`$ of its mass on values satisfying

```math
      e^{-m(c_\alpha+\epsilon)}
      \le \Pr(B=b\mid A)
      \le e^{-m(c_\alpha-\epsilon)} .                                     \tag{4}
```

For any such first endpoint the conditional entropy per site differs from $`c_\alpha`$ by at most $`\epsilon+o(1)`$. The set in (4) has between $`(1-e^{-am})e^{m(c_\alpha-\epsilon)}`$ and $`e^{m(c_\alpha+\epsilon)}`$ values. This holds in the native model and under the preceding exact reduction of partitions.

Indeed, (2) is uniform in the order, and each finite-box entropy is continuous at order one. Thus $`J_u`$ and $`h_u`$ are continuous there. If $`L=-\ln\mu(Z)`$ is the information of a random observation with law $`\mu`$, then $`\mathbb E e^{tL}=\exp(tH_{1-t}(\mu))`$ for $`|t|<1`$. Apply Markov's inequality at small fixed positive and negative $`t`$ to the full joint and marginal observations. Convergence of their normalized Rényi entropies at those orders shows that their normalized informations lie within $`\epsilon/2`$ of $`J_1`$ and $`h_1`$ respectively, with failure probability $`O(e^{-a'm})`$ for some $`a'>0`$. Subtraction controls $`-\ln\Pr(B=b\mid A)/m`$. Markov's inequality for the conditional probability of failure, with a smaller positive exponent, proves (4). Each occurring conditional atom is at least $`2^{-m}`$, so the exceptional conditional mass contributes $`o(m)`$ to entropy.

A guarantee at every first endpoint is impossible even for the degree-ten Lehmer unit. At its positive real embedding all powers of $`\alpha`$ are positive. If the first native reading is zero, each independent lane therefore has every digit zero. The second reading is then zero as well. The complete equality-partition transfer preserves this singleton fiber at the selected primes.
