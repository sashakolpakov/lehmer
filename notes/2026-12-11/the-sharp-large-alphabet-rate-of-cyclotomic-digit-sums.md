# The sharp large-alphabet rate of cyclotomic digit sums

For a nonempty finite set $`A`$ of distinct complex roots of unity and an integer $`k\ge1`$, let $`K_k(A)`$ count the values of $`\sum_{a\in A} c_a a`$ with digits $`0\le c_a\le k`$. Let $`H_k(A)`$ be the Shannon entropy in nats of that sum for independent uniform digits. Write $`m_y=\prod_{\ell\le y}\ell`$ over primes, $`d_y=\varphi(m_y)`$, and $`r_y=d_y/m_y`$. With $`\gamma`$ Euler's constant, the following two joint limits hold:

```math
 \lim_{y,k\to\infty}\left(\frac{\ln K_k(\mu_{m_y})}{m_y}
                    -r_y\ln(k+1)\right)
 =\lim_{y,k\to\infty}\left(\frac{H_k(\mu_{m_y})}{m_y}
                    -r_y\ln(k+1)\right)
 =\frac{e^{-\gamma}}2.                                                   \tag{1}
```

The same joint limit holds for the min-entropy, and uniformly for every Rényi entropy of order from zero to infinity. Each limit allows arbitrary relative growth of $`y`$ and $`k`$. In particular if $`\ln k=o(\ln y)`$ and $`k\to\infty`$, the term subtracted in (1) tends to zero. If $`k`$ is fixed first, define the least possible per-root support and entropy rates by taking infima over all nonempty finite $`A`$. Then

```math
 \lim_{k\to\infty}\inf_A\frac{\ln K_k(A)}{|A|}
 =\lim_{k\to\infty}\inf_A\frac{H_k(A)}{|A|}
 =\frac{e^{-\gamma}}2=0.2807297\ldots .                                  \tag{2}
```

For each fixed $`k`$ both infima are at most $`e^{-\gamma}/2`$, including for binary digits. The previously proved binary lower bound is positive. In particular the largest subset of $`\mu_{m_y}`$ with all its binary sums distinct has upper limiting density at most $`e^{-\gamma}/(2\ln 2)\lt0.406`$. [Binary entropy, proportional dissociation and the prime-field application](an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md)

## The root lattice and an upper bound on the number of endpoints

For squarefree $`u`$ put $`d=\varphi(u)`$, and use the real vector space of conjugate-symmetric embedding coordinates of $`\mathbb Q(\zeta_u)`$. Give it the inner product $`\langle v,w\rangle=d^{-1}\sum_\sigma v_\sigma\overline{w_\sigma}`$. The roots have unit length. The $`u`$-column real matrix $`A`$ of the roots in orthonormal coordinates satisfies $`AA^*=(u/d)I`$. Indeed the embedding rows are the distinct primitive frequency rows of the discrete Fourier transform, and Parseval on conjugate-symmetric vectors gives $`\sum_{a\in\mu_u}\langle a,v\rangle^2=(u/d)\|v\|^2`$. Thus every independent uniform digit sum on these roots has scalar covariance $`k(k+2)u/(12d)`$ in each unit direction.

In the lattice $`\Lambda=\mathbb Z[\zeta_u]`$ use the product basis over $`\ell\mid u`$ of $`1,\zeta_\ell,\ldots,\zeta_\ell^{\ell-2}`$. Reduction with $`\Phi_\ell`$ spans the ring and the products number $`d`$. The embeddings run through all combinations of primitive residues at the different primes. Consequently the Gram matrix is the tensor product of the local Gram matrices. For $`\ell`$ a single prime, the local Gram has diagonal one and off-diagonal $`-1/(\ell-1)`$ by the sum of the nontrivial powers of $`\zeta_\ell`$. Its leading principal determinant of size $`i`$ equals $`(\ell/(\ell-1))^i(\ell-i)/\ell`$. The ratios of consecutive determinants give the squared Gram–Schmidt lengths. Tensoring the triangular Gram factorizations in lexicographic order shows that the full squared lengths $`L_j^2`$, as a multiset, are

```math
 \prod_{\ell\mid u}\frac{\ell}{\ell-1}\frac{b_\ell}{b_\ell+1},\qquad
                           1\le b_\ell\le\ell-1.
```

In particular the covolume $`V_\Lambda=\prod_j L_j`$ satisfies

```math
 \frac2d\ln V_\Lambda
    =\ln(u/d)-\sum_{\ell\mid u}\frac{\ln\ell}{\ell-1}.                 \tag{3}
```

Each digit vector centered at $`k/2`$ has Euclidean norm at most $`k\sqrt u/2`$. Applying the operator norm $`\sqrt{u/d}`$ puts all endpoints in a translated ball of radius $`ku/(2\sqrt d)`$. Choose $`Y`$ uniformly over the distinct endpoints. Add independent noise uniform on the centered fundamental parallelepiped of the product basis. Its total variance is $`d/12`$ since every basis vector has unit norm. The translates have disjoint interiors, so the differential entropy after adding the noise is $`\ln K_k(\mu_u)+\ln V_\Lambda`$. The covariance trace of $`Y`$ is at most the squared ball radius. The isotropic Gaussian maximizes differential entropy at a given total variance, giving

```math
 \ln K_k(\mu_u)\le \frac d2\ln\left(2\pi e\left(
              \frac{k^2u^2}{4d^2}+\frac1{12}\right)\right)-\ln V_\Lambda.
                                                                         \tag{4}
```

This argument needs only the trace bound for uniformly sampled endpoints. For $`u=m_y`$, (3) and (4) imply, uniformly in $`k\ge1`$,

```math
 \frac{\ln K_k(\mu_u)}u-r_y\ln(k+1)
 \le \frac{r_y}{2}\left(\sum_{\ell\le y}\frac{\ln\ell}{\ell-1}
                              +\ln(1/r_y)+O(1)\right).                 \tag{5}
```

Mertens' estimates give $`r_y\sim e^{-\gamma}/\ln y`$ and $`\sum_{\ell\le y}(\ln\ell)/(\ell-1)=\ln y+O(1)`$. For the latter one can replace $`\ell-1`$ by $`\ell`$ at bounded cost. The right side of (5) tends to $`e^{-\gamma}/2`$.

## Entropy at a fixed initial primorial

Fix $`Q\ge3`$, $`u=m_Q`$ and $`d=\varphi(u)`$. In integral product-basis coordinates form the matrix of all $`u`$ roots. Cauchy–Binet sums the squared determinants of all its $`d`$-column minors to $`(u/d)^d/V_\Lambda^2`$, because in orthonormal coordinates the frame matrix is $`(u/d)I`$. A largest absolute minor $`M`$ therefore satisfies

```math
 \ln M\ge \frac d2\sum_{\ell\le Q}\frac{\ln\ell}{\ell-1}
                               -\frac12\ln\binom ud.                     \tag{6}
```

The chosen columns generate a sublattice of index $`M`$. The other columns generate the quotient group $`G`$ of the full lattice by that sublattice. Write $`\pi_G`$ for the quotient map. Let $`B`$ be the independent uniform digit sum on the chosen columns and $`Z`$ that on the rest. Each remaining digit modulo the order of its column in $`G`$ tends to the uniform law as $`k\to\infty`$. Their joint residues are independent. Addition from the product of their cyclic subgroups onto $`G`$ has equal-sized fibers, so $`\pi_G(Z)`$ tends to uniform. In particular every quotient coset has a nonnegative digit representative with bounded digits for this fixed $`u`$. For instance choose the digits below the individual orders. Translating the chosen-column box by one such representative per coset gives $`M(k+1)^d`$ distinct endpoints for all sufficiently large $`k`$.

There is the same leading gain in Shannon entropy. The quotient residue is determined by $`B+Z`$. Conditional on the residue, $`B`$ and $`Z`$ are independent, so $`H(B+Z\mid \pi_G(Z))\ge H(B)=d\ln(k+1)`$. Continuity of entropy on the fixed finite quotient gives

```math
 \liminf_{k\to\infty}
      \big(H_k(\mu_u)-d\ln(k+1)\big)\ge\ln M.                           \tag{7}
```

## Passing from the initial group to all larger primes

At one step let $`q`$ be prime, $`u=\prod_{\ell<q}\ell`$, $`d=\varphi(u)`$ and $`X_1,\ldots,X_q`$ independent copies of the uniform digit sum on $`\mu_u`$. Products of $`\mu_u`$ and $`\mu_q`$ index each root of $`\mu_{uq}`$ once. Since $`\Phi_q`$ has degree $`q-1`$ over $`\mathbb Q(\zeta_u)`$, $`\sum_{j=1}^q X_j\zeta_q^j`$ determines exactly the differences $`D=(X_j-X_q)_{j<q}`$. The entropy loss from $`q`$ copies is $`H(X_q\mid D)`$.

Given $`D`$, the mean $`\bar X=q^{-1}\sum_jX_j`$ is a known translate of $`X_q`$. Reveal the integral basis coefficients of $`X_q`$ in reverse order. Given the later coefficients and $`D`$, the coordinate of $`\bar X`$ in the $`i`$th Gram–Schmidt unit direction lies in a known translate of the one-dimensional lattice of spacing $`L_i`$, and determines the next coefficient. Add uniform noise in a centered interval of this spacing. The Gaussian entropy bound and Jensen's inequality bound its average discrete conditional entropy by $`\frac12\ln(2\pi e(1/12+k(k+2)u/(12dqL_i^2)))`$. Here the expected conditional variance before adding noise is at most the unconditional variance $`k(k+2)u/(12dq)`$. The chain rule sums these bounds. [Detailed binary version of the conditional lattice argument](an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md#the-entropy-lost-on-adjoining-one-prime)

For a uniformly chosen length put $`T=\ln(u/(dqL_i^2))`$. The product formula for the lengths gives $`T=-\ln q+\sum_{\ell<q}\ln(1+1/b_\ell)`$, with independent uniform $`b_\ell\in\{1,\ldots,\ell-1\}`$. Its mean is $`O(1)`$ by the same prime sum as in (5). Its variance is $`O(\ln\ln(3q))`$, since $`\sum_{b\ge1}\ln^2(1+1/b)<\infty`$ and $`\sum_{\ell<q}1/(\ell-1)\ll\ln\ln(3q)`$. Each coordinate cost is at most $`\ln(k+1)+O(1)+\max(T,0)/2`$. Thus

```math
 \frac1d H(X_q\mid D)\le \ln(k+1)+O\big(1+\sqrt{\ln\ln(3q)}\big),       \tag{8}
```

with an absolute error constant independent of the cap. For normalized entropy the loss at this prime is $`H(X_q\mid D)/(uq)`$. On adjoining it, $`d/u`$ decreases by exactly $`d/(uq)`$. Consequently the terms $`\ln(k+1)`$ in (8) cancel exactly against this change in normalized rank when the subtracted expression in (1) is compared at two primorials. For all $`y\ge Q`$ and all $`k\ge1`$,

```math
 \frac{H_k(\mu_{m_y})}{m_y}-r_y\ln(k+1)
 \ge \frac{H_k(\mu_{m_Q})}{m_Q}-r_Q\ln(k+1)
                  - O\left(\frac{1+\sqrt{\ln\ln(3Q)}}{\ln Q}\right).     \tag{9}
```

Indeed $`d/u\ll1/\ln q`$, so the remaining tail is bounded by $`\sum_{q>Q}(1+\sqrt{\ln\ln(3q)})/(q\ln q)`$ over primes. Partial summation with $`\pi(t)\ll t/\ln t`$ gives the displayed tail bound.

By (6) and (7), as $`k\to\infty`$ the lower limit of the initial excess on the right of (9) is at least $`(r_Q/2)\sum_{\ell\le Q}\ln(\ell)/(\ell-1)-\ln\binom{m_Q}{d_Q}/(2m_Q)`$. The binomial term is $`O(r_Q\ln(e/r_Q))=o(1)`$ as $`Q\to\infty`$. The first term tends to $`e^{-\gamma}/2`$. For any desired accuracy choose $`Q`$ first, then $`k`$ sufficiently large for this fixed quotient. Estimate (9) holds for every $`y\ge Q`$. Together with (5) and $`H_k\le\ln K_k`$ this proves the two joint limits.

## An effective bound for the largest atom

For squarefree $`u\ge2`$, let $`P_k(\mu_u)`$ be minus the log of the largest atom for independent uniform digits. Writing $`d=\varphi(u)`$ and $`w=\omega(u)`$, one has the finite lower bound

```math
 P_k(\mu_u)-d\ln(k+1)
 \ge \frac d2\sum_{\ell\mid u}\frac{\ln\ell}{\ell-1}
      -\frac12\ln\binom ud-(u-d)\ln\frac{k+w}{k+1}.                      \tag{10}
```

Let $`C:\mathbb Z^u\to\mathbb Z^d`$ be the integral product-basis matrix in (6). Its integer kernel has a basis of indicators of prime fibers with at most $`w`$ basis vectors meeting each coordinate. To see this, order the primes. In the local map sending the $`\ell`$ coordinate vectors to the $`\ell`$ roots, the all-ones vector generates the kernel. The first $`\ell-1`$ standard coordinate vectors together with the all-ones vector give a unimodular basis. In the tensor of all the local maps choose the first axis on which the kernel line occurs. Take earlier standard basis vectors from the first $`\ell-1`$ choices, the all-ones vector on the chosen axis and arbitrary standard basis vectors on later axes. Recursively splitting each factor into its complement and kernel gives the asserted integral kernel basis. For a fixed axis its selected fibers are disjoint, proving the coordinate bound.

The Euclidean covolume of this kernel lattice in its span is $`J=\sqrt{\det(CC^*)}`$. Indeed supplement an integer kernel basis by integer lifts of the target basis, possible by the surjectivity of $`C`$. The resulting full basis of $`\mathbb Z^u`$ has volume one. Orthogonally projecting the lifts off the kernel yields a parallelepiped of volume the reciprocal of the kernel covolume. Its image under $`C`$ has volume one, and the Jacobian on that orthogonal complement is $`\sqrt{\det(CC^*)}`$. By (3) and the tight frame identity, $`\ln J=(d/2)\sum_{\ell\mid u}(\ln\ell)/(\ell-1)`$.

For each endpoint, translate a centered kernel basis cell to each preimage word. These cells have disjoint relative interiors and lie in the intersection of one affine kernel plane with an axis-parallel cube of side $`k+w`$, since each coordinate of the cell has absolute value at most $`w/2`$. Every parallel section of that cube has $`(u-d)`$-volume at most $`(k+w)^{u-d}\sqrt{\binom ud}`$. Indeed take an orthonormal basis of the kernel as columns of a matrix. The squared maximal-order coordinate minors sum to one by Cauchy–Binet. Projecting to the coordinates of a minor of absolute value at least $`\binom ud^{-1/2}`$ bounds the original volume by the claimed multiple of the projection volume. Dividing by $`J`$ bounds the fiber size. Dividing again by the total number $`(k+1)^u`$ of digit words proves (10).

Since $`P_k\le H_k\le\ln K_k`$, estimates (5) and (10) give the limit (1) also for $`P_k`$ whenever $`y\to\infty`$ and $`\pi(y)/k\to0`$. For the two joint limits in (1), without any restriction on relative speeds, (10) at $`Q=\min\{y,k\}`$ together with (9) makes the error in each centered rate $`O(\ln\ln(3Q)/\ln Q)`$ for $`Q\ge3`$. Indeed $`\pi(Q)/k\ll1/\ln Q`$, and (5) gives the same upper error with $`y`$ in place of $`Q`$. Here one uses $`r_Q=(e^{-\gamma}/\ln Q)(1+O(1/\ln Q))`$. For this remainder, partial summation of $`\sum_{\ell\le x}(\ln\ell)/\ell=\ln x+O(1)`$ gives a constant plus $`O(1/\ln x)`$ after subtracting $`\ln\ln x`$ from $`\sum_{\ell\le x}1/\ell`$. The higher powers in the logarithm of the prime product have a tail $`O(1/Q)`$, and Mertens' product formula identifies the constant.

The restriction on the largest atom can be removed entirely. For any list $`A`$ of elements of an abelian group, with one independent digit per position, and all positive integer caps $`k,l`$, one has

```math
 \frac{P_k(A)}{|A|}\ge \frac{\ln K_l(A)}{|A|}
                             -\ln\left(1+\frac l{k+1}\right).             \tag{11}
```

Choose one word representing each $`l`$-digit endpoint. Translating a largest $`k`$-digit fiber by each of the representatives creates $`K_l(A)`$ disjoint sets of words, because their endpoints are distinct. Every translated word lies in the $`(k+l)`$-digit cube. Comparing its cardinality with the total of these disjoint fibers proves (11).

For $`A=\mu_{m_y}`$ and $`Q=\min\{y,k\}`$ tending to infinity, take $`l=\lfloor k/\ln Q\rfloor`$. Then $`\min\{y,l\}\gg Q/\ln Q`$. The effective error already obtained for log support at cap $`l`$ is $`O(\ln\ln(3Q)/\ln Q)`$. The losses from (11) and the change in rank term are at most $`1/\ln Q`$ and $`r_y\ln((k+1)/(l+1))\ll\ln\ln(3Q)/\ln Q`$, respectively. Thus the centered limit in (1) holds for min-entropy with the same effective error and arbitrary relative growth. Any Rényi entropy of order in $`[0,\infty]`$ lies between min-entropy and log support, so the conclusion and error are uniform even for varying Rényi order.

## Infima over sets and transfer to prime fields

At fixed cap, entropy per root on an arbitrary subset of $`\mu_m`$ is at least the full group's entropy per root. Indeed the set function giving the entropy of the sum of independent digits is submodular by data processing, and summing the successive increments over the rotations of the subset proves the claim. The count version follows by choosing a uniform endpoint of $`\mu_m`$ and taking its lexicographically first digit word. Every restriction of that word is lexicographically first for its own restricted endpoint. The coordinate entropy covering inequality on all translations of a mask $`A`$ gives $`|A|\ln K_k(\mu_m)\le m\ln K_k(A)`$.

For $`b=m/\mathrm{rad}(m)`$ one has $`[\mathbb Q(\zeta_m):\mathbb Q(\zeta_m^b)]=b`$. Distinct powers through $`b-1`$ are independent over the smaller field, so splitting $`\mu_m`$ into $`b`$ cosets preserves the normalized entropy and log support of its squarefree radical group. Every squarefree conductor divides a primorial, and a partition into subgroup cosets makes both normalized quantities nonincreasing along a divisibility chain. Thus each infimum at fixed $`k`$ in (2) is exactly the decreasing limit of its corresponding normalized primorial quantity. Let $`y\to\infty`$ at fixed $`k`$ in (5) and (9), using $`r_y\ln(k+1)\to0`$. Taking $`k\to\infty`$ and then $`Q\to\infty`$ gives (2).

For min-entropy the large-cap minimax identity in (2) follows directly from (11) with $`l=\lfloor\sqrt{k}\rfloor`$. The support infimum for cap $`l`$ tends to $`e^{-\gamma}/2`$ and the counting loss in (11) tends to zero, uniformly over all the sets. The larger support rate at cap $`k`$ provides the matching upper bound after taking infima. This gives (2) for all Rényi orders uniformly, including orders that vary with $`k`$.

The equalities above count algebraic endpoints. If a prime-field classification lifts all signed unit-coefficient relations of total length at most $`s`$ to formal relations in separate cyclotomic classes, it transfers cap $`k`$ on $`t`$ distinct sites whenever $`kt\le s`$. Indeed the difference of two digit words has coefficient absolute sum at most $`kt`$, and each coefficient expands as repeated signed unit terms. Classes have independent input digits, so their formal entropies add and their support sizes multiply. This gives the uniform lower rate in (2) on such windows as $`k\to\infty`$. If the classification is stated only for distinct input terms, repeated terms require a separate lifting hypothesis. A field without this transfer condition can introduce further collisions, and all modular counts are at most the size of that field.

For a one-sided modular estimate the relation length can be substantially smaller. Suppose there are $`t`$ sites, and relations of length through $`s`$ lift as above. In (11) apply the translation argument inside the prime field and lift only the support at the smaller cap $`l`$, with $`lt\le s`$. Then

```math
 P_k(\text{modular sites})\ge \sum_C\ln K_l(C)
                            -t\ln\left(1+\frac l{k+1}\right),              \tag{12}
```

where $`C`$ ranges over the formal cyclotomic classes of sites. This bound also applies to every Rényi entropy at cap $`k`$. Whenever $`k\to\infty`$ and $`s/t\to\infty`$, the choice $`l=\lfloor\sqrt{\min\{k,s/t\}}\rfloor`$ tends to infinity, has $`l/k\to0`$, and obeys the lifting budget. Formula (2) applied to each class makes (12) at least $`(e^{-\gamma}/2-o(1))t`$, allowing $`kt`$ to exceed $`s`$.
