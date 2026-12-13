# When independent units have many power preimages at the same prime

Fix multiplicatively independent algebraic units $`\beta_1,\ldots,\beta_m`$ in the number field $`K=\mathbb Q(\beta_1,\ldots,\beta_m)`$, with $`m\ge1`$ fixed. Take $`n_p=\lfloor\log_2p\rfloor`$ and $`T_{i,p}=\lfloor t_i n_p\rfloor`$ for fixed $`t_i>0`$. At a degree-one prime $`\mathfrak p`$ of $`K`$ over $`p`$, write $`b_i`$ for the simultaneous reductions. Let $`Y_i(\mathfrak p)`$ count the distinct $`z\in\mathbb F_p^\times`$ of order greater than $`p^{1/3}`$ with $`z^a=b_i`$ for some $`T_{i,p}/2\le a\le T_{i,p}`$, divided by $`T_{i,p}`$. Ignore the finitely many primes with a zero denominator.

Let $`\delta_-(R),\delta_+(R)`$ be the lower and upper relative prime densities of having at least one $`\mathfrak p`$ with $`Y_i(\mathfrak p)\ge R`$ for every $`i`$. Put $`S=\ln R`$. Each density satisfies
```math
 \ln\delta_{\pm}(R)
   =-\frac{m+1}{\ln2}S
     \left(\ln S+\ln\ln S-1-
       \ln\frac{\pi\ln2}{(m+1)\sin(\pi/(m+1))}+o(1)\right).
                                                                         \tag{1}
```
The same estimate holds for dyadic relative densities. It also holds with every count enlarged to count pairs $`(a,z)`$ for $`1\le a\le T_{i,p}`$, allowing every order. A common reduction specifies a single Galois orbit of tuples of conjugates. A finite union over such orbits satisfies (1) when every included tuple is multiplicatively independent.

For unequal thresholds $`R^{\theta_i}`$ with fixed $`\theta_i>0`$, the logarithm of either density satisfies
```math
 \ln\delta_{\pm}(R;\theta)
   \sim -\frac{\sum_i\theta_i+\max_i\theta_i}{\ln2}\,S\ln S.             \tag{2}
```
The sum in this coefficient counts the separate radical conditions. The largest threshold accounts for the roots of unity shared by all coordinates at the same prime.

## The joint divisibility average

Write $`I_i=(p-1)/\mathrm{ord}_p(b_i)`$. We give weight one to each degree-one prime of $`K`$ over the rational prime in the prime average. For a vector of positive integers $`d_i`$ let $`L`$ be their least common multiple. The weighted limiting mass of $`d_i\mid I_i`$ for every $`i`$ is $`1/[E:K]`$, where $`E=K(\zeta_L,\beta_1^{1/d_1},\ldots,\beta_m^{1/d_m})`$. Indeed, outside finitely many primes the given prime of $`K`$ splits completely in $`E`$ exactly under these conditions. Each such prime gives $`[E:K]`$ degree-one primes of $`E`$. Their mean number over the rational primes is one by Chebotarev and Burnside's lemma. This applies also to dyadic means. In particular
```math
 w(d_1,\ldots,d_m):=\frac1{\varphi(L)\prod_i d_i}
    \le \frac1{[E:K]}\le C_K w(d_1,\ldots,d_m),                          \tag{3}
```
where the constant may depend on the chosen units. The lower bound comes from adjoining the roots of unity and the radicals in succession. For the upper bound, the ratio of $`\prod_i d_i`$ to the degree over $`K(\zeta_L)`$ divides a fixed integer by the mixed-index Kummer degree theorem. Also $`[K(\zeta_L):K]\ge\varphi(L)/[K:\mathbb Q]`$. All fields used in (3) are fixed before the prime limit. [Sgobba, Proposition 9](https://orbilu.uni.lu/bitstream/10993/43472/1/Sgobba1.pdf#page=7) · [Chebotarev density theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf)

## An upper bound from a joint moment

For one reduced unit the normalized number of all pairs is at most the number of divisors of $`I_i`$ through $`T_{i,p}`$. This follows by grouping the exponents by $`d=\gcd(a,p-1)`$, each contributing $`d`$ roots if $`d\mid I_i`$ and zero otherwise. For fixed cutoffs $`Q,h`$ put $`N=\prod_{q\le Q}q^h`$ over primes. Outside a set of primes of vanishing upper dyadic density as first $`h\to\infty`$ and then $`Q\to\infty`$, every eligible divisor of every $`I_i`$ divides $`N`$. This is the fixed-source divisor truncation applied separately to the finitely many minimal polynomials. It applies to all their scalar roots and takes the prime limit first. [Divisor truncation at logarithmic windows](the-prime-density-tail-for-power-preimages-of-one-unit.md#truncating-divisors-of-the-subgroup-index)

For real $`r\ge1`$, set $`g_r(1)=1`$ and define the multiplicative weight by $`g_r(q^j)=(j+1)^r-j^r`$ for $`j\ge1`$. It is nonnegative and $`\tau(A)^r=\sum_{d\mid A}g_r(d)`$. Expand $`\prod_i\tau(\gcd(I_i,N))^r`$, sum over degree-one primes and apply (3). Markov's inequality and then removal of the two cutoffs give
```math
 \delta_+(R)\le C_K R^{-mr}\mathcal E_m(r),\qquad
 \mathcal E_m(r)=
 \prod_q\left[1+\frac{q}{q-1}
       \sum_{\mathbf j\ne0}
       \frac{\prod_i g_r(q^{j_i})}{q^{\sum_i j_i+\max_i j_i}}\right].
                                                                         \tag{4}
```
Here each $`j_i`$ ranges over nonnegative integers. Passing from a marked prime to the event of at least one such prime costs no factor for this upper bound.

Let $`a=m\ln2/(m+1)`$, $`x=e^{ar}`$, $`d=m+1`$ and $`C_d=\pi/\sin(\pi/d)`$. Then
```math
                  \ln\mathcal E_m(r)\sim C_d\,x/\ln x.                   \tag{5}
```
Indeed, for $`b(\mathbf j)=\sum_i j_i+\max_i j_i`$ the ratio $`\sum_i\ln(1+j_i)/b(\mathbf j)`$ has its unique nonzero maximum $`a`$ at the vector of all ones. Use $`\ln(1+j)\le j\ln2`$ with equality only for zero and one, and $`\max_i j_i\ge(\sum_i j_i)/m`$ with equality only for a constant vector. The ratio tends to zero as $`\max_i j_i\to\infty`$. Hence all other nonzero vectors have ratio at most $`\lambda a`$ for some fixed $`\lambda<1`$. Take any $`\lambda\lt c<1`$. The local log factor in (4) is $`O_m(r\ln(2r))`$ at every prime, by replacing $`q^{-b(\mathbf j)}`$ with $`2^{-\sum_i j_i}`$ and summing the product of the one-variable bounds. Thus the primes through $`x^c`$ contribute $`o(x/\ln x)`$. At larger primes each other vector contributes at most $`2(x^\lambda/q)^{b(\mathbf j)}`$. For each $`b\ge2`$ there are $`O_m((b+1)^m)`$ such vectors and $`\sum_{q>x^c}q^{-b}\ll x^{-c(b-1)}`$ for large $`x`$, with an absolute constant for $`b\ge2`$ after including the first possible integer. The total is $`O_m(x^{2\lambda-c})=o(x/\ln x)`$.

For the all-ones vector the term is $`(2^r-1)^m/(q^m(q-1))`$. Replacing it inside the logarithm by $`(x/q)^d`$ changes the sum by $`O_m(\ln(2x)+2^{-r}x)`$, from summing $`O_m((1/q+2^{-r})\min(1,(x/q)^d))`$. Restoring the missing small primes to this comparison costs $`O_m(r x^c)`$. The prime number theorem now gives
```math
  \sum_q\ln(1+(x/q)^d)\sim
     \frac{x}{\ln x}\int_0^\infty\frac{d}{1+v^d}\,dv
     = C_d\,x/\ln x.
```
Partial summation gives the integral against $`\pi(xv)/(xv/\ln x)`$ after normalization. The range before $`xv=\sqrt x`$ contributes $`O_d(\sqrt x)`$ before normalization, and thereafter the prime number theorem bounds this ratio by a constant and gives pointwise convergence to one. The last integral is Euler's beta integral. In (4) take $`r=a^{-1}[\ln S+\ln\ln S+\ln(m/(a C_d))]`$. Then $`\ln \mathcal E_m(r)\sim m S/a`$, which gives the upper estimate in (1). [Prime number theorem](https://dlmf.nist.gov/27.12#E4) · [Euler's beta integral](https://dlmf.nist.gov/5.12#E1)

## Common prime divisors attain the upper exponent

For squarefree $`M`$, a lower bound for the mass where $`M\mid I_i`$ for every $`i`$ is $`\prod_{q\mid M}w_q`$, with $`w_q=1/(q^m(q-1))`$. By (3) this mass is at most $`C_K`$ times the same weight. Choose $`q_0`$ with $`C_K\sum_{q>q_0}w_q<1/2`$. For each large integer $`k`$ take $`\mathcal Q=\{q:q_0\lt q\le k^3,\ q\ \text{prime}\}`$. The mass where $`A\subseteq\mathcal Q`$ is exactly the set of primes in this range dividing all the $`I_i`$ is at least $`\tfrac12\prod_{q\in A}w_q`$. Subtract from the bound for divisibility by the product of $`A`$ the upper bounds for divisibility by one additional prime. Exact patterns of the common divisors are disjoint at a marked prime. At most $`[K:\mathbb Q]`$ marks lie over one rational prime.

Choose $`x`$ so that independent indicators with success probabilities $`x^d w_q/(1+x^d w_q)`$ on $`\mathcal Q`$ have mean sum $`\mu=k+2k^{2/3}`$. With $`B_d=C_d/d`$, the prime number theorem gives
```math
        x\sim k\ln k/B_d,\qquad
        \ln\prod_{q\in\mathcal Q}(1+x^d w_q)\sim d k.
```
To check these at $`x\asymp k\ln k`$, the kernel for the mean is $`1/(1+v^d)`$, of integral $`B_d`$. Partial summation and the prime number theorem apply as in (5). Replacing $`w_q`$ by $`q^{-d}`$ costs $`O_m(\ln(2x))`$ in either sum. The omitted small primes cost $`O_{q_0}(\ln x)`$ in the log product and $`O(q_0)`$ in the mean. The large-prime tails are $`O(x^d(k^3)^{1-d})=o(k)`$. Evaluating first at constant multiples of $`k\ln k`$ and using monotonicity proves the claim for the chosen $`x`$.

The variance is at most $`\mu`$, so with probability tending to one the number of successes is between $`k`$ and $`k+4k^{2/3}`$. Undoing the weights $`x^{d|A|}`$ on this interval gives a lower prime density $`D_k`$ of at least one reduction with at least $`k`$ common prime divisors satisfying
```math
       \ln D_k\ge -d k(\ln k+\ln\ln k-1-\ln B_d+o(1)).                 \tag{6}
```
The factors $`1/2`$ and $`1/[K:\mathbb Q]`$ only change the logarithm by a fixed constant.

For each divisor $`s`$ of the product of these common prime divisors, take $`a=sv`$ in $`[T_{i,p}/2,T_{i,p}]`$ with $`(v,p-1)=1`$. Then $`\gcd(a,p-1)=s`$ and precisely $`s`$ roots of $`z^a=b_i`$ exist. The coprime-exponent estimate applied to the fixed intervals for all $`i`$ and all divisors of $`\prod_{q\in\mathcal Q}q`$ gives at least $`c T_{i,p}/(s\ln(2k))`$ such exponents at each test, after discarding primes of upper density at most $`D_k/2`$. Indeed the quantile denominator is $`O(\ln(2+\ln(2m2^{|\mathcal Q|}/D_k)))=O(\ln(2k))`$. On the upper half of a fixed interval, the small-prime inclusion-exclusion still gives its length times the finite product plus a fixed error. Counting multiples of all the other prime divisors up to the right endpoint costs at most twice the previous relative loss. [Coprime-exponent quantile](how-often-a-slow-binary-sum-at-one-prime-forces-many-at-other-primes.md#how-many-exponents-are-coprime-to-the-order-of-the-prime-field)

Every $`b_i`$ at every marked prime has order exceeding $`p^{2/5}`$ outside a set of density zero, by taking the product of the norms of $`\beta_i^j-1`$ up to $`j=(2X)^{2/5}`$ in each prime dyad. The roots counted for distinct exponents at fixed $`i`$ cannot coincide since a common root would have order at most $`T_{i,p}`$. Hence all the $`Y_i`$ are at least $`c2^k/\ln(2k)`$. For any large $`R`$, choose the first $`k`$ for which this is at least $`R`$. Then $`k=(S+O(\ln\ln(3S)))/\ln2`$. Substitution in (6) proves the lower half of (1). All density estimates hold on dyads, and summing dyads gives the natural bounds.

## Unequal thresholds

Let $`i_0`$ attain the largest $`\theta_i`$. Apply (4) with coordinate orders $`r_i=(1+\mathbf1_{i=i_0})s/\ln2`$, where $`s=\ln S-3\ln\ln S`$. Put $`z=e^s`$. For any valuation vector the numerator of its local term is at most $`z^{\sum_i j_i+j_{i_0}}\le z^{b(\mathbf j)}`$. The local logarithm for $`q\le2z`$ is $`O_m(s\ln(2s))`$ by the same small-prime estimate as before. At $`q>2z`$, grouping vectors by $`b\ge2`$ bounds the local logarithm by $`O_m((z/q)^2)`$. Thus the log product is $`O_m(zs\ln(2s))=o(S)`$. The factor $`\exp(-S\sum_i\theta_i r_i)`$ gives the upper half of (2).

For the lower bound let $`M_i`$ be the product of the first $`k_i=\lceil\theta_i S/\ln2+C\ln(2S)\rceil`$ primes for a sufficiently large fixed $`C`$. These lists are nested. By (3) the density of a rational prime with a mark satisfying $`M_i\mid I_i`$ for all $`i`$ is at least $`1/([K:\mathbb Q]\varphi(\max_i M_i)\prod_i M_i)`$. The prime number theorem gives its logarithmic lower bound as the right-hand side of (2) up to $`o(S\ln S)`$. Apply the same coprime-exponent quantile to divisors of the largest $`M_i`$, losing at most half this density. Its denominator is $`O(\ln(2S))`$. Thus $`Y_i\gg 2^{k_i}/\ln(2S)\ge R^{\theta_i}`$ for each $`i`$ at all retained primes.

## Simultaneous slow binary supports

For fixed $`u_i>\ln M(\beta_i)`$, take $`t_i`$ sufficiently small depending on $`\beta_i,u_i`$. The native conjugate box bound gives $`K_j(\beta_i)\le e^{j u_i}`$ for all sufficiently large $`j`$, where $`K_j`$ counts the binary subset sums of the first $`j`$ powers. Splitting each word by position modulo $`a`$ and reducing these long words modulo $`\mathfrak p`$ gives $`K_{n_p}(z)\le e^{n_p u_i}`$ for all preimages counted by $`Y_i`$. Different coordinates give disjoint preimages outside a density-zero set of primes. A common preimage would force the reduction of $`\beta_i^b-\beta_j^a`$ to vanish for some $`a,b=O(\ln p)`$. Independence makes each difference nonzero. The product of their absolute norms within a dyad has logarithm $`O_{K,t}((\ln X)^3)`$. [Native binary counts at power preimages](how-large-the-prime-moments-of-one-family-of-power-preimages-must-be.md#application-to-the-count-of-slow-multipliers)

If Lehmer's conjecture fails, every $`u>0`$ admits arbitrarily long finite lists with $`\ln M(\beta_i)\lt u`$ such that every choice of one conjugate per unit is multiplicatively independent. To see this, for any fixed number field $`F`$ take $`c_F>0`$ bounding below the positive absolute logarithmic Weil heights of units in $`F`$, which exists by Northcott finiteness. If $`\alpha`$ is a nontorsion unit with $`\alpha^q\in F`$ for some $`q>0`$, set $`e=[F(\alpha):F]`$ and $`v=N_{F(\alpha)/F}(\alpha)`$. Then $`v^q=(\alpha^q)^e`$, so $`h(v)=e h(\alpha)\le\ln M(\alpha)`$ and $`\ln M(\alpha)\ge c_F`$. At each stage take $`F`$ to be the normal closure of the field of all earlier units and choose a unit with $`\ln M(\alpha)<\min(u,c_F)`$. A dependence of any conjugate of this unit on earlier conjugates would put some positive power in $`F`$. This proves the assertion and gives disjoint simultaneous families of slow binary multipliers with the densities above.
