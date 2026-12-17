# How squared root multiplicities bound ordinary binary entropy in finite characteristic

Let $`Q`$ be any nonconstant monic polynomial over $`\overline{\mathbb F}_p`$ with $`Q(0)\ne0`$. Write $`r_y`$ for its root multiplicities and $`K=\sum_y r_y^2`$. Read $`n`$ independent fair bits as the coefficients of a polynomial $`U`$ of degree below $`n`$. For an absolute $`c>0`$, whenever $`n\ge2`$ and $`\log p\ge16\sqrt n\log(2n)`$, its collision entropy modulo $`Q`$ satisfies

~~~math
       -\log\Pr\{U\bmod Q=V\bmod Q\}
                    \ge cK\log(1+n/K),                                \tag{1}
~~~

where $`V`$ is an independent copy. Thus there are at least $`\exp(cK\log(1+n/K))`$ distinct ordinary subset sums in this quotient. All roots and multiplicities may be prescribed together, at arbitrary orders, degrees and spacings. At $`n=\lceil\log_2p\rceil`$ the characteristic hypothesis is automatic for all sufficiently large primes. It also holds up to a sufficiently small constant times $`(\log p/\log\log p)^2`$.

For the **ordinary scalar count**, fix $`x\in\mathbb F_p^\times`$. If distinct binary words give the same value at $`x`$, take the monic gcd $`Q_x`$ over $`\mathbb F_p`$ of all the nonzero colliding differences at this width, stripping initial powers of $`T`$. Every difference in this family vanishes at $`x`$, hence $`Q_x(x)=0`$. Equality at $`x`$ is equivalent to equality modulo $`Q_x`$. Thus

~~~math
          \log Y_n(x)\ge cK_x\log(1+n/K_x),\qquad
          K_x=\sum_{y\ne0}\mathrm{mult}_y(Q_x)^2 .                     \tag{2}
~~~

If the scalar reading is injective then $`Y_n(x)=2^n`$. In particular $`K_x\ge\kappa n`$ forces exponential growth even when $`\deg Q_x=o(n)`$. Along any sequence with $`Y_n(x)=\exp(o(n))`$, the **entire** common squared multiplicity is $`o(n)`$. Growth at the remaining multipliers is open. The quotient in (1) also gives joint readings of all Hasse derivatives of orders below $`r_y`$ at $`y`$.

For example, $`Q_x`$ can be linear at a multiplier with every residue represented. Take $`x=2`$ and a prime $`p\equiv1\pmod4`$ at the original width. Write $`B_a(T)`$ for the binary expansion of the integer $`a`$ read as a polynomial. The sums at 2 cover all residues. Both $`B_p`$ and $`B_{p+1}-1`$ are available collisions, since $`p+1<2^n`$. The last two bits of $`p`$ are 01, so $`B_{p+1}-1-B_p=T-2`$. Hence $`Q_x=T-2`$ and $`K_x=1`$. Almost all primes in this progression meet the published order cutoff: in a dyad $`(X,2X]`$, primes of order at most $`R`$ divide $`\prod_{j\le R}(2^j-1)`$, which has log size $`O(R^2)`$. Taking $`R=(\log_2(2X))^2`$ removes only $`O((\log X)^3)`$ primes there. Thus small $`K_x`$ genuinely leaves room for the full range up to $`Y_n(x)=p`$.

## Transfer through a shorter prefix

At width $`1\le t\le n`$ put $`L_t=t\log(t)/\log p`$. If distinct length-$`t`$ words agree modulo $`Q`$, let $`D`$ be the monic rational gcd of all their nonzero trimmed differences, normalized to leading coefficient one. This integral unit polynomial has measure at most $`\sqrt t`$, since it divides a signed difference and the measure is bounded by the Euclidean coefficient norm. A constant $`D`$ is allowed. With $`K(D)`$ the sum of squared complex root multiplicities, we claim

~~~math
                      \sqrt K\le\sqrt{K(D)}+3L_t.                      \tag{3}
~~~

Form the integer matrix whose rows are all monomial shifts of the trimmed differences with shifted degree below $`2t`$, in $`2t`$ coefficient columns. Its rational rank is $`2t-\deg D`$. Indeed divide the differences by $`D`$ and choose a cofactor $`A`$ of largest degree $`b`$. If $`b=0`$, shifts of a constant span the whole cofactor space. Otherwise a rational linear combination $`B`$ of the cofactors is coprime to $`A`$, by avoiding finitely many proper subspaces given by its irreducible factors. The multiples $`T^jB`$ for $`0\le j<b`$ span all remainders modulo $`A`$. They have degree below $`2b`$ and are combinations of allowed shifts in the cofactor space of degrees below $`2t-\deg D`$. Division by $`A`$ supplies all remaining multiples.

All rows reduce to multiples of $`\mathrm{lcm}(\bar D,Q)`$ because $`Q(0)\ne0`$. This least common multiple divides a trimmed host modulo $`p`$, hence has degree below $`t`$. Extending the residue field does not change matrix rank. The rank loss is therefore at least $`\deg\mathrm{lcm}(\bar D,Q)-\deg D`$. A nonzero maximal rational minor has absolute value at most $`t^t`$ by Hadamard. Each lost dimension makes its determinant divisible by another factor of $`p`$. With $`m_y`$ the multiplicity at $`y`$ in $`\bar D`$, this proves $`\sum_y(r_y-m_y)_+\le L_t`$.

Factor $`D=\prod P_i^{a_i}`$ over the rationals and put $`b_y=\max_{\bar P_i(y)=0}a_i`$, zero on the empty set. The squarefree layers $`\prod_{a_i\ge j}P_i`$ have total degree below $`t`$. In each layer of degree $`s`$ the discriminant bounds the loss of distinct roots modulo $`p`$, and its log absolute value is at most $`s\log s+(2s-2)\log M(D)\le2s\log t`$. Thus $`\sum_y(m_y-b_y)\le2L_t`$. At most $`\deg P_i`$ distinct residue roots can be assigned to any maximizing factor $`i`$, giving $`\sum_y b_y^2\le K(D)`$. The Euclidean triangle inequality proves (3). [Common minor and squarefree layers for a single marked root](../../research/lehmer-mahler-measure/how-many-derivatives-distinguish-all-binary-power-words.md#one-native-factor-for-the-whole-partition)

Take $`t=\min(n,\lceil\sqrt{Kn}\rceil)`$. The characteristic assumption gives $`3L_t\le(3/8)\sqrt K`$. If the prefix admits a nonzero collision, (3) gives $`K(D)\ge K/4`$. Every prefix collision modulo $`Q`$ is a collision modulo $`D`$ over the integers. The native entropy inequality therefore bounds its entropy below by $`c_0K(D)\log(1+t/K(D))`$, which by monotonicity is at least $`(c_0/4)K\log(1+t/K)`$. If the prefix is injective its entropy is $`t\log2\ge(\log2)K\log(1+t/K)`$. Adding independent remaining sites cannot increase collision probability, by the convolution inequality in $`\ell^2`$. Finally $`K\le n`$ gives $`t/K\ge\sqrt{n/K}`$ and $`(1+\sqrt{n/K})^2\ge1+n/K`$. For $`K>n`$ use $`t=n`$. This proves (1). [Native entropy inequality with repeated roots](../../research/lehmer-mahler-measure/how-every-root-multiplicity-affects-the-entropy-of-a-binary-word.md)

The characteristic scale has a cardinality obstruction. Take $`Q=(T-1)^r`$ with $`r=\lceil\sqrt n\rceil`$. The image has at most $`p^r`$ values, while the right side of (1) is at least an absolute constant times $`n`$. A uniform inequality of this strength thus requires $`\log p\gg\sqrt n`$. The proof loses a factor of $`\log(2n)`$ on this necessary scale.

One may strengthen $`K`$ in (1) by first taking the least common multiple of all Frobenius conjugates of $`Q`$. The partition of binary words is identical because their coefficients are in $`\mathbb F_p`$. In particular observing a root and its derivatives at a single point of degree $`s`$ supplies every conjugate at the same depth.

If a prescribed modulus contains a power $`T^b`$, write it as $`T^bQ`$ with $`Q(0)\ne0`$. The first $`\min(b,n)`$ bits are then recovered exactly. Conditional on those bits, the remaining word is observed modulo $`Q`$ up to an invertible power of $`T`$. Thus the collision entropy is $`\min(b,n)\log2`$ plus the entropy at width $`n-\min(b,n)`$ for $`Q`$, with a zero-width or constant-modulus contribution defined as zero.

## Entropy gained by a further interval

Write $`H_j`$ for the Shannon entropy in nats of $`j`$ consecutive fair sites modulo $`Q`$, starting at exponent zero. At any width $`v\ge2`$ put $`K_0=(\sqrt K-3v\log(v)/\log p)_+^2`$. For $`0\le u<v`$ one has

~~~math
               H_v-H_u\ \ge\ cK_0\log\!\left(1+
                                \frac{v-u}{K_0+u}\right),              \tag{4}
~~~

taking the right side as zero if $`K_0=0`$. No growth condition on the characteristic is needed in (4). In particular when $`K\ge\kappa n`$ at the original width, each added bit up to width $`n`$ contributes at least a positive constant depending only on $`\kappa`$, for sufficiently large $`p`$. One may use the gcd common to the collisions at width $`v`$ for a scalar observation.

To prove this, if width $`v`$ is injective, its shorter words are injective and every increment equals $`\log2`$. Otherwise take the native polynomial $`D`$ from (3) at width $`v`$. Observing a prefix of any length $`j\le v`$ modulo $`Q`$ determines its remainder modulo $`D`$, by padding differences with zeros. With $`K_0>0`$ we have $`K(D)\ge K_0`$. In the native remainder map with $`j`$ columns, let $`\lambda_i`$ be the diagonal of the orthogonal projection onto its real row space. The endpoint estimate used in the native entropy proof gives at one of the first and last sites $`\lambda_i\ge c_1 K(D)/(K(D)+j-1)`$. Indeed for $`j-1<\deg D`$ the row space is full. Otherwise inequality (3) of that proof gives $`\log(1/(1-\lambda_i))\ge K(D)/(10(j-1))`$ in one orientation. Reversal exchanges the two endpoint sites. [Endpoint projection estimate](../../research/lehmer-mahler-measure/how-every-root-multiplicity-affects-the-entropy-of-a-binary-word.md#prediction-on-either-orientation-of-the-same-physical-word)

For independent fair signs $`X_\ell=2U_\ell-1`$ the scalar observation $`Z=U\bmod Q`$ determines every linear combination of the signs in this row space. The predicted sign $`\mathbb E[X_i\mid Z]`$ has squared $`L^2`$ norm at least $`\lambda_i`$. In fact the best linear predictor from the row space has that squared norm, by orthonormality of the independent signs. The relative entropy of a sign with mean $`a`$ against a fair sign is at least $`a^2/2`$. Therefore the mutual information between $`X_i`$ and $`Z`$ is at least $`\lambda_i/2`$. For either endpoint site this information equals $`H_j-H_{j-1}`$: after fixing its bit the other sites form a translated consecutive reading, possibly multiplied by the unit $`T`$. Sum the increment bounds from $`j=u+1`$ through $`v`$ and bound the decreasing sum by its integral. This proves (4).

## Which prime multipliers still need a lower bound?

Here is a reduction with fixed constants at the published ordinary width. At each large prime take $`n=\lceil\log_2p\rceil`$ and retain multipliers of order at least $`(\log_2p)(\log_2\log_2\log_2p)`$. Pick two independent fair words and condition on their equal values at $`x`$. In addition to (2) use the following event on their nonzero difference. At least $`n/10`$ distinct nonzero roots $`y`$ are also zeros after one of the maps

~~~math
        y\mapsto-y,\ y^{-1},\ -y^{-1},\ \pm y^k,\ \pm y^{-k}
              \qquad (2\le k\le\lfloor n^{1/4}\rfloor),
~~~

where the choice may depend on $`y`$. Denote its conditional probability by $`\eta_x`$. The all-prime power-related-root bound with $`\kappa=1/10`$, $`\gamma=1/2`$ gives $`\log_2Y_n(x)\ge n/40+\log_2\eta_x-o(n)`$. Hence $`\eta_x\ge2^{-n/80}`$ is already sufficient for exponential growth. [Proof by reduction of the signed word modulo two](power-related-roots-of-one-ordinary-binary-collision.md)

It suffices to establish the following remaining statement. For every $`\epsilon>0`$ there exists $`\delta>0`$ such that at most $`O_\epsilon(X^\epsilon)`$ primes $`p\le X`$ have an eligible multiplier satisfying all three inequalities

~~~math
             K_x\lt n/10,\qquad \eta_x<2^{-n/80},\qquad Y_n(x)\le p^\delta .
~~~

Only noninjective readings need be included. Indeed each excluded alternative supplies $`Y_n(x)\ge p^{c_1}`$ for an absolute $`c_1>0`$ and all sufficiently large primes, by (2) or the bound just proved. Decrease $`\delta`$ to at most $`c_1/2`$. Conversely the original exceptional-prime assertion implies the restricted one by inclusion. At an odd prime the largest polynomial degree through $`\log_2p`$ is exactly $`n-1`$, and nesting of the ordinary prefix supports gives the equivalence with the condition at all those degrees. These are the quantifiers of Theorem 4(c). The original positive-gap conjecture is equivalent to that theorem's finite-group assertion. Establishing the displayed prime count remains open. [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)
