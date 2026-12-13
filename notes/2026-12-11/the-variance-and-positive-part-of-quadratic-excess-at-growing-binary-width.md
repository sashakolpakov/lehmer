# The variance and positive part of quadratic excess at growing binary width

Let $`0<u<\ln2`$. For a nontorsion algebraic unit $`\alpha`$, put $`g(\alpha)=\inf_m m^{-1}\ln K_m(\alpha)`$, where $`K_m(x)`$ counts the subset sums of $`1,x,\ldots,x^{m-1}`$. At an odd prime define

```math
 S_{p,m}=\sum_{\substack{x\in\mathbb F_p^\times\\
                  \mathrm{ord}_p(x^2)>p^{1/3},\ K_m(x)\lt e^{um}}}\chi_p(x).
```

Choose **any** integer widths $`m=m(X)\to\infty`$ with $`m=o(\ln\ln X/\ln\ln\ln X)`$, constant within each prime dyad $`X<p\le2X`$. Let $`\mathbb E_X`$ be the uniform mean on that dyad. If any nontorsion algebraic unit $`\beta`$ satisfies $`g(\beta)<u`$, then

```math
  \mathbb E_X (S_{p,m})_+\gg_{\beta,u}m,\qquad
  \inf_{b\in\mathbb R}\mathbb E_X|S_{p,m}-b|\gg_{\beta,u}m,\qquad
  \mathrm{Var}_X(S_{p,m})\gg_{\beta,u}m^2.                                \tag{1}
```

Moreover, there is a **fixed** number field depending only on $`\beta`$ such that the signed mean conditioned on the primes splitting in that field is $`\gg_{\beta,u}m`$. These conclusions hold whether or not $`\beta`$ is a square in its own field.

If every nontorsion unit satisfies $`g(\alpha)\ge u`$, the sum is empty at each sufficiently large prime, even simultaneously at every width $`m\ge2`$ with $`m^{3m/2}<p`$ and $`2m^2<p^{1/3}`$. Thus a sublinear positive-part mean, sublinear mean absolute deviation around any deterministic centering, or subquadratic variance along a subsequence in (1) implies $`\ln M(\alpha)\ge u`$ for **every** nontorsion unit. The numerical lower bound here is $`u`$: the positive part and fluctuations can detect units absent from the ordinary signed mean. At $`u=(\ln2)/4`$ that degree-independent measure bound would exceed the known degree-ten example, so (1) is already the unconditional alternative at that rate. [Ordinary signed mean](quadratic-residues-among-slow-binary-multipliers.md) · [Degree-ten example](the-limiting-sizes-of-all-slow-multiplicative-classes-in-a-prime-field.md#a-clique-of-explicit-size-on-more-than-one-third-of-primes)

## Positive multiplicities from odd power preimages

At each width let $`\mathcal P_m`$ be the monic irreducible nontorsion unit polynomials whose roots have $`K_m(\alpha)<e^{um}`$. For a root of such a polynomial $`P`$, let $`V_P`$ be the complex vector space of odd functions on the roots of $`P(Z^2)`$, with $`f(-z)=-f(z)`$. The Galois action permutes the pairs of opposite roots, hence preserves this space. Its dimension is $`\deg P`$. Its character is the number of fixed roots of $`P(Z^2)`$ minus the number of fixed roots of $`P`$, since the even functions are precisely the functions on the bases. A mean of this character over a finite splitting group is the dimension of its invariant subspace, zero or one. The latter case occurs precisely when $`\alpha`$ is a square in $`\mathbb Q(\alpha)`$. Write $`V_m=\bigoplus_{P\in\mathcal P_m}V_P`$. Every summand is a genuine representation, including the ones with zero mean. [Signed factor count](quadratic-residues-among-slow-binary-multipliers.md#what-the-prime-average-counts)

Suppose $`g(\beta)<u`$, and let $`P_0`$ be its minimal polynomial. By subadditivity choose a fixed $`L`$ with $`K_j(\beta)<e^{uj}`$ at every $`j\ge L`$. For each odd $`1\le t\le m/L`$ choose a $`t`$th root $`\gamma_t`$ of $`\beta`$. Grouping positions modulo $`t`$ proves $`K_m(\gamma_t)<e^{um}`$. Their polynomials $`P_t`$ are distinct for different $`t`$, because their positive absolute Weil heights are $`h(\beta)/t`$. On roots of $`P_t(Z^2)`$, the power map $`z\mapsto z^t`$ surjects onto the roots of $`P_0(Z^2)`$. The conjugates of $`\gamma_t`$ cover all conjugates of $`\beta`$, and opposite square roots map to opposite square roots since $`t`$ is odd. Pullback thus injects $`V_{P_0}`$ into $`V_{P_t}`$ equivariantly, even when the polynomial on all $`t`$th roots of $`\beta`$ is reducible. Hence $`V_m`$ contains the direct sum of $`\gg_{\beta,u}m`$ copies of $`V_{P_0}`$.

Remove the trivial part of $`V_{P_0}`$ and let $`U`$ denote the character of its orthogonal complement. It is nonzero, since a nontorsion algebraic unit has degree at least two and the trivial part has dimension at most one. It is real and bounded in absolute value by $`\deg P_0`$. On the uniform splitting group, $`U`$ has mean zero and the character inner product gives

```math
       \langle \chi_{V_m},U\rangle\ge
            \#\{t\le m/L:t\ \mathrm{odd}\}\,\langle U,U\rangle
            \gg_{\beta,u}m.                                               \tag{2}
```

All other irreducible multiplicities in the inner product are nonnegative. Thus contributions from any additional collection of slow polynomials cannot cancel the correlation. Conditioning on the subgroup fixing the splitting field of $`P_0(Z^2)`$ instead, every copy of $`V_{P_0}`$ is trivial on that subgroup. The conditional mean of $`\chi_{V_m}`$ is at least the number of selected copies times $`\deg P_0`$, since it is the dimension of the subgroup-invariant space. At any fixed $`m`$, Chebotarev transfers these identities to dyadic prime limits. The estimates below permit $`m`$ to grow on the same dyad.

## Recovering the complete signed count at a moving width

At any strict deficit a nonzero signed word difference $`W`$ vanishes. After monomial removal its endpoints have coefficients $`\pm1`$. Each irreducible factor $`P`$ is a monic unit polynomial up to sign, has degree below $`m`$ and has $`M(P)\le\sqrt m`$ by the coefficient norm. If $`P(x)=0\bmod p`$ for a scalar root, any word difference $`A`$ of the same width with $`P\nmid A`$ satisfies

```math
                1\le |\mathrm{Res}(P,A)|
                      \le m^{\deg P} M(P)^{m-1}\le m^{3m/2}.
```

Thus at primes beyond this bound every word equality at $`x`$ holds at a complex root and conversely. A cyclotomic label of degree below $`m`$ has conductor at most $`2m^2`$ by $`\varphi(N)\ge\sqrt{N/2}`$, and cannot be eligible in the stated range. This proves the pointwise zero alternative.

For the moving mean we may also assume all distinct labels have disjoint simple reduced root sets at every dyadic prime. Indeed for a squarefree pair product $`PQ`$, its polynomial discriminant bounds $`|\mathrm{Res}(P,Q)|^2`$ and is $`\exp(O(m\ln(2m)))`$ by Mahler's discriminant inequality. The same bound holds for one polynomial and for its square substitution, with their degrees at most doubled and their measures unchanged. The number of complex bases satisfying the strict deficit is $`O_u(m e^{um})`$: two independent fair words give each such base probability at least $`e^{-um}-2^{-m}\gg_u e^{-um}`$ of a nonidentical collision, and any nonzero difference has at most $`m-1`$ roots. This also bounds the number of labels. For each nontorsion label the logarithms of the norms of $`\alpha^{2j}-1`$ are at most $`m\ln2+2j\ln M(P)`$. Summing through $`j\le(2X)^{1/3}`$ and over the labels excludes $`X^{2/3+o(1)}`$ primes. Their contribution to each mean considered here is negligible since the absolute root counts are $`X^{o(1)}`$. At the remaining primes $`S_{p,m}`$ equals the signed root count attached to $`V_m`$.

Put $`Y=\ln X`$. For each orbit of roots, or orbit of pairs formed with a root from a fixed auxiliary polynomial, its field $`E`$ has degree $`O_{\mathrm{aux}}(m)`$ and satisfies $`\ln|\Delta_E|=O_{\mathrm{aux}}(m\ln(2m))`$. To verify the latter, first adjoin the fixed root. The relative different on adjoining a moving root divides its absolute monic minimal polynomial's derivative evaluated at that root. The norm of that derivative to $`\mathbb Q`$ in the compositum equals its absolute polynomial discriminant raised to an extension degree bounded by the fixed field degree. The tower discriminant formula gives the assertion. The same reasoning applies with any fixed number field in place of the single fixed root.

The dyadic number of degree-one prime ideals of $`E`$, divided by the dyadic number of rational primes, is $`1+O(\exp(-Y^{1/3}))`$ uniformly over these fields for sufficiently large $`X`$. Indeed $`[E:\mathbb Q]^{[E:\mathbb Q]}\ln(2|\Delta_E|)=Y^{o(1)}`$ at the stated moving width, and $`|\Delta_E|^{1/[E:\mathbb Q]}=Y^{o(1)}`$ as well. Stark's lower bound places any exceptional real zero at distance at least $`Y^{-o(1)}`$ from one. Apply the effective Chebotarev theorem to the trivial extension $`E/E`$ at both dyad endpoints. Its two exponential errors and the possible exceptional logarithmic integral give the stated estimate, including division by the ordinary dyadic prime count by the classical prime number theorem with error term. Prime ideals of higher residue degree contribute $`O([E:\mathbb Q]\sqrt{2X})`$ below $`2X`$. [Thorner and Zaman, Theorem 1.1 and Stark's estimate (1-4)](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=4)

The mean of a root fixed-point count equals the sum of these prime-ideal counts over its root orbits. The count for a product of two such characters uses ordered pairs of roots and their joint fields, with each orbit contributing once. The character $`U`$ is a fixed signed difference of permutation characters and possibly the trivial character. Thus $`\mathbb E_X S_{p,m}`$ and $`\mathbb E_X(S_{p,m}U)`$ agree with their group averages to additive error $`o(1)`$. There are at most $`O_{\mathrm{aux},u}(m^2 e^{um})`$ orbits in either calculation, by the root count. For conditioning on primes splitting in the fixed Galois field $`F`$ of $`P_0(Z^2)`$, multiply by the character on the embeddings of $`F`$ divided by $`[F:\mathbb Q]`$. This character ratio is the split-prime indicator at unramified primes. The same pair estimate applies.

In particular $`\mathbb E_X S_{p,m}\ge-o(1)`$, while (2) gives $`\mathrm{Cov}_X(S_{p,m},U)\gg_{\beta,u}m`$. Here $`\mathbb E_X U=O_\beta(\exp(-Y^{1/3}))`$ and $`|S_{p,m}|\le O_u(m e^{um})`$. For every real $`b`$, the covariance equals $`\mathbb E_X[(S_{p,m}-b)(U-\mathbb E_X U)]`$ and is at most $`2\deg(P_0)\mathbb E_X|S_{p,m}-b|`$. Cauchy–Schwarz gives the variance assertion. Taking $`b=0`$ and using $`2(S_{p,m})_+=|S_{p,m}|+S_{p,m}`$ gives the positive-part bound. Conditional prime averaging gives the fixed split-field conclusion above. Finally $`g(\alpha)\le\ln M(\alpha)`$ by the conjugate embedding bound, completing the implication for Mahler measure. [Fixed-source binary growth bound](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md)

## Fractional moments and the number of unsigned marks

Let $`N_m=|\mathcal P_m|`$. The same moving calculation gives $`N_m=\mathbb E_X\#\{x:\mathrm{ord}_p(x^2)>p^{1/3},\ K_m(x)<e^{um}\}+o(1)`$, since each irreducible root set has one Galois orbit. If some unit has $`g(\beta)<u`$, then at the widths of (1), for every fixed $`0<t<1`$,

```math
 \mathbb E_X (S_{p,m})_+^t
       \gg_{\beta,u,t} \frac{m^{2-t-o(1)}}{N_m^{2(1-t)}},\qquad
 \mathbb P_X\{S_{p,m}\ge c_{\beta,u}m\}
       \gg_{\beta,u}\frac{m^{2-o(1)}}{N_m^2}.                            \tag{3}
```

In particular when $`N_m\le m^{1+o(1)}`$ the fractional moment is at least $`m^{t-o(1)}`$. Conversely an upper bound $`O(m^{t-\epsilon})`$ for even one such moment forces $`N_m\ge m^{1+\epsilon/(2(1-t))-o(1)}`$ if a slow unit exists. The second statistic in (3) similarly gives a lower probability $`m^{-o(1)}`$ of positive linear excess throughout the sparse regime.

We bound the second moment of the scalar root count $`Z_P`$ of each label of degree $`d<m`$. Its log measure is at most a fixed $`H_0(u)`$ by the signed-word bound. The number of joint Galois orbits of ordered conjugate pairs is $`d^{o(1)}`$ uniformly at fixed $`H_0`$ as $`d\to\infty`$. Here are the details also for polynomials whose conjugates have torsion ratios. The independent pairs occupy at most $`O_{H_0}((\ln(2d))^{26})`$ orbits: their joint field degree is at least $`c_{H_0}d^2/(\ln(2d))^{26}`$ by Pontreau's product bound on heights, and this degree is their orbit size. [Independent-pair estimate](how-often-a-slow-binary-sum-at-one-prime-forces-many-at-other-primes.md#the-density-from-pairs-of-conjugates) · [Signed-word bound](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

Dependent pairs have the form $`\alpha'=\omega\alpha^{\pm1}`$ with $`\omega`$ a root of unity, since absolute heights of conjugates agree and are positive. Let $`L=\mathbb Q(\alpha)`$, let $`K\subseteq L`$ be its stable power field, put $`e=[L:K]`$, $`a_L=[L\cap\mathbb Q^{\mathrm{ab}}:\mathbb Q]`$, $`v=|\mu(L)|`$, and $`\eta=N_{L/K}(\alpha)`$. All powers of $`\eta`$ generate $`K`$, and $`\alpha^e/\eta\in\mu(L)`$, since the conjugates over $`K`$ have torsion ratios with $`\alpha`$. Write $`\eta'`$ for the associated norm of $`\alpha'`$. The identity $`(\alpha'/\alpha^{\pm1})^{ev}=(\eta'/\eta^{\pm1})^v`$ shows that the two stable norms lie on the same line. Equalities of some signed powers imply their stable fields are equal. It follows that $`\eta'/\eta^{\pm1}\in\mu(K)\subseteq\mu(L)`$, hence $`\omega^{ev}=1`$. The relative height bound over the abelian numbers applied to $`\alpha`$ gives $`a_L\ll_{H_0}(\ln(2d))^4`$, since $`[\mathbb Q^{\mathrm{ab}}(\alpha):\mathbb Q^{\mathrm{ab}}]=d/a_L`$ and $`h(\alpha)\le H_0/d`$. In particular $`v\le2a_L^2`$ by the totient bound. [Stable norm](../../solved-conjectures/research/lehmer-mahler-measure/counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md#the-smallest-measure-and-degree-on-one-line) · [Relative height, Theorem 1.2](https://arxiv.org/pdf/2612.08848#page=2)

Fix the first root $`\alpha`$. For each divisor $`b\mid ev`$, its stabilizer has at most $`a_L`$ orbits on the primitive $`b`$th roots of unity by the cyclotomic Galois action. The roots of unity of that order giving a conjugate $`\omega\alpha^{\pm1}`$ form an invariant subset. Thus, for both orientations, there are at most $`2a_L\tau(ev)`$ orbits of dependent pairs, where $`\tau\!\left(ev\right)`$ counts the divisors. Since $`ev\ll_{H_0}d(\ln(2d))^8`$ and the divisor function is $`b^{o(1)}`$ at large $`b`$, this proves the claimed subpower bound. In particular no positive power of the radical degree is lost.

On the moving dyad, each pair orbit again contributes at most an absolute constant to the prime mean. Its field $`E`$ has degree at most $`d^2`$ and $`\ln|\Delta_E|\ll_{u}m^2\ln(2m)`$ by the same relative different calculation, now adjoining two moving roots. The upper bound in Thorner and Zaman for the trivial extension $`E/E`$ applies since $`\ln(|\Delta_E|[E:\mathbb Q]^{[E:\mathbb Q]})=o(\ln X)`$. For this one-sided upper bound the exceptional logarithmic integral is harmless even without Stark repulsion. Thus $`\mathbb E_X Z_P^2\le m^{o(1)}`$ uniformly in all labels. The unsigned sum over the labels bounds $`|S_{p,m}|`$ pointwise for every sufficiently large dyadic prime, since the full native partitions match and the order filter only removes roots.

We obtain $`\mathbb E_X (S_{p,m})_+^2\le N_m^2m^{o(1)}`$ by the triangle inequality in $`L^2`$. For $`A=(S_{p,m})_+`$, Hölder gives $`(\mathbb E_X A)^{2-t}\le(\mathbb E_X A^t)(\mathbb E_X A^2)^{1-t}`$. Combine with (1) for the moment inequality in (3), and use Paley–Zygmund for the probability. These lower bounds leave open whether the probability stays bounded below uniformly in the sparse regime.

## The signed mean at larger widths and exceptional real zeros

Put $`Y=\ln X`$ and $`D_m=\dim V_m^{G}`$, the number of square-source labels. Uniformly for $`m\to\infty`$ with $`m\le c_uY^{1/3}`$ at a sufficiently small positive constant, the actual signed mean satisfies

```math
 \mathbb E_X S_{p,m}=D_m-
       \sum_{P\in\mathcal E_m}
        \frac{\displaystyle\int_X^{2X}t^{\beta_P-1}\,dt/\ln t}
             {\displaystyle\int_X^{2X}dt/\ln t}+o(1)\le D_m+o(1).         \tag{4}
```

Each label has at most one listed zero, with the precise membership in $`\mathcal E_m`$ described below. Using the bounded-measure polynomial count, the same estimate holds throughout $`m=o(Y^{1/3}(\ln Y)^{2/3})`$. Thus a linear deficit $`D_m-\mathbb E_X S_{p,m}\ge\kappa m`$ along these growing dyads requires at least $`\kappa m/2`$ labels for which

```math
           1-\beta_P\le\frac{1}{\ln X}
                    \ln\!\left(\frac{4N_m}{\kappa m}\right) .
```

In particular for $`N_m=O(m)`$ these zeros must lie within $`O_\kappa(1/\ln X)`$ of one, allowing the constant also to depend on the linear catalogue bound. Different labels can give the same number field or exceptional zero; this assertion counts labels.

For a square-source label, its signed contribution is the degree-one prime-ideal count of $`K=\mathbb Q(\alpha)`$. At the dyadic primes the full local power order is available because $`p`$ exceeds the polynomial discriminant. Hence each root reduces as a square, including when the square root is integral only in the maximal order. The effective prime-ideal theorem contributes main term one and, if present, one exceptional logarithmic integral with negative sign. Include its corresponding real zero in (4).

For a nonsquare label let $`L=K(\sqrt\alpha)`$. For a prime ideal of $`K`$ of norm an odd rational prime, the sign is $`+1`$ for splitting and $`-1`$ for inertia in $`L/K`$. The relative discriminant divides $`(4\alpha)=(4)`$, so $`\ln|\Delta_L|=O_u(m\ln(2m))`$. Apply Thorner and Zaman's Theorem 1.4 to the two elements of $`\mathrm{Gal}(L/K)`$, using the full abelian group. If the exceptional Hecke character is trivial its two integrals cancel in the signed difference. If it is quadratic, their difference is the negative of one exceptional logarithmic integral, and exactly this zero is included in (4). The main terms for nonsquare labels cancel. At both dyad endpoints, per label the absolute error divided by the prime count is

```math
       O_u\!\left(\exp[-c_uY/(m\ln(2m))]
                  +\exp[-c\sqrt{Y/m}]\right)
```

up to negligible higher-degree prime ideals. The sign of the exceptional term holds before taking the dyadic difference. Its normalized dyadic size is the positive integral ratio in (4), since the derivative of $`\mathrm{Li}(x^{\beta_P})`$ equals $`x^{\beta_P-1}/\ln x`$. The same order exclusions and pointwise partition lift apply here, and the loss from normalizing by the ordinary dyadic prime count instead of its logarithmic integral is negligible in the sum over labels. [Thorner and Zaman, Theorem 1.4](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6)

The elementary bound $`N_m\ll_u m e^{um}`$ absorbs the total error at $`m\le c_uY^{1/3}`$ on choosing small enough $`c_u`$. More generally every source has bounded log measure at fixed $`u`$ and degree below $`m`$, so $`N_m\le \exp(O_u(m/\ln(2m)))`$. The errors then sum to $`o(1)`$ in the larger range stated above. Each integral ratio in (4) is at most $`\exp(-(1-\beta_P)Y)\le1`$. All indices outside the displayed near-one range together contribute at most $`\kappa m/4`$, proving the count of necessary exceptional labels. [Bounded-measure polynomial count](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## A logarithmic probability bound for catalogues sparse at a nearby rate

Fix $`u<u'<\ln2`$ with both rates positive, and write $`N_m(v)`$ for the size of the native catalogue at rate $`v`$. At the moving widths in (1),

```math
       \mathbb E_X (S_{p,m})_+^2
          \ll_{u,u'} (\ln(2m))^{26}N_m(u)N_m(u').                       \tag{5}
```

Thus if a unit has $`g(\beta)<u`$ and $`N_m(u')=O(m)`$, the probability of positive signed excess at least $`c_{\beta,u}m`$ is $`\gg (\ln(2m))^{-26}`$. Each fractional moment of order $`0<t<1`$ is then $`\gg m^t/(\ln(2m))^{26(1-t)}`$. The larger catalogue can be read from the mean unsigned count at $`u'`$.

For a contributing $`\alpha`$ let $`K`$ again be its stable field, $`F=K(\mu_\infty)`$, and $`l`$ the least positive integer with $`\gamma=\alpha^l\in F`$. The extension generated by $`\alpha`$ over $`F`$ is cyclic of degree $`l`$ by its action on the radicals. In particular $`[\mathbb Q(\alpha):\mathbb Q(\gamma)]=l`$ and $`H(\gamma)=H(\alpha)\le H_0(u)`$. Among the roots above a fixed conjugacy orbit of $`\gamma`$, the possible exponents in this description are exactly the positive integers coprime to $`E_\gamma`$, the product of primes $`q`$ for which $`\gamma`$ admits a $`q`$th root in $`F`$. Each allowed exponent gives exactly one irreducible polynomial, and the canonical data are unique up to conjugacy. [Canonical powers and full relative degree](the-limiting-sizes-of-all-slow-multiplicative-classes-in-a-prime-field.md#from-one-finite-list-to-its-limiting-random-vector)

Put $`d_0=[K:\mathbb Q]\le m`$. Every nontorsion element of $`F`$ has height at least $`c/[d_0(\ln(2d_0))^4]`$ by the relative height bound over the abelian numbers. Hence $`e_0=[\mathbb Q(\gamma):K]\ll_u(\ln(2m))^4`$. Also each prime dividing $`E_\gamma`$ satisfies $`q\ll_u(\ln(2m))^4`$, by applying the same height minimum to its radical and using $`h(\gamma)\le H_0/d_0`$. In the preceding dependent-pair estimate the relative degree is $`e=le_0`$ and $`v=|\mu(\mathbb Q(\alpha))|\ll_u(\ln(2m))^8`$. Thus $`\tau(ev)\le\tau(l)\tau(e_0v)\le\tau(l)(\ln(2m))^{o(1)}`$, uniformly using the divisor bound. The independent-pair contribution already totals $`O_u((\ln(2m))^{26}N_m(u))`$.

For each canonical orbit occurring at rate $`u`$ let $`A`$ be its largest qualifying exponent $`l`$ at width $`m`$. We have $`A<m`$ by independence of the first $`A`$ powers over $`\mathbb Q(\gamma)`$. In the word at a root of exponent $`A`$, the $`A`$ lanes are independent and their support sizes multiply. Since the whole word qualifies, at least one of the two possible lane lengths satisfies $`\ln K_j(\gamma)<uj`$, with $`1\le j\le2m/A`$. Every length $`s\ge C_{u,u'}j`$ has $`\ln K_s(\gamma)\le\lceil s/j\rceil\ln K_j(\gamma)<u's`$, by padding. Consequently every permitted exponent $`l\le c_{u,u'}A`$ gives a polynomial in the wider catalogue.

If $`A>(\ln(2m))^6`$, taking primes in the interval $`[c_{u,u'}A/2,c_{u,u'}A]`$ gives $`\gg_{u,u'}A/\ln(2A)`$ permitted exponents at $`u'`$ by the prime number theorem and the bound on the primes of $`E_\gamma`$. On the other hand all selected exponents at $`u`$ together cost at most $`\sum_{l\le A}\tau(l)\ll A\ln(2A)`$. If $`A\le(\ln(2m))^6`$, each individual exponent instead costs $`(\ln(2m))^{o(1)}`$. Distinct canonical orbits are counted disjointly at the widened rate. Including the factor $`a_L\ll_u(\ln(2m))^4`$ from the dependent pairs bounds their summed contribution by $`(\ln(2m))^{6+o(1)}N_m(u')`$. The independent pairs dominate the resulting upper bound $`\sum_{P\in\mathcal P_m}\mathbb E_X Z_P^2\ll_{u,u'}(\ln(2m))^{26}N_m(u')`$. Apply Cauchy–Schwarz to the unsigned sum of the $`N_m(u)`$ root counts to obtain (5), then (1), Hölder and Paley–Zygmund as above.
