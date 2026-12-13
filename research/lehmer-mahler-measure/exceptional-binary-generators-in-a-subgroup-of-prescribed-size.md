# Exceptional binary generators in a subgroup of prescribed size

Fix $`C>0`$ and $`0<\varepsilon<1`$. For each prime $`p`$, put $`n=\lceil C\log p\rceil`$. Call a nonzero residue $`y`$ exceptional when its order is at least $`(\log_2(p^2))^2`$ and the binary sums of $`1,y,\ldots,y^{n-1}`$ take at most $`p^\delta`$ values. In the prime field the lower order cutoff can instead be $`(\log_2 p)^2`$. Let $`E_p(r)`$ count the exceptional residues of exact order $`r`$.

For all sufficiently small fixed $`\delta>0`$ in terms of $`C,\varepsilon`$, the following hold on a set of primes of density one, simultaneously in $`\mathbb F_p^\times`$ and in the nonsplit norm-one subgroup of $`\mathbb F_{p^2}^\times`$.

* Every order $`r\le p^{1-\varepsilon}`$ satisfies $`E_p(r)\ll_{C,\delta,\varepsilon}\log p`$.
* Every subgroup $`G`$ of size at most $`p^{1-\varepsilon}`$ contains at most $`(\log p)(\log\log p)^{\log 2+o(1)}`$ exceptional elements in total.
* Given any $`\eta(p)\ge0`$ tending to zero, every subgroup of size at most $`p^{1/2+\eta(p)}`$ contains at most $`(\log\log p)^{4+o(1)}`$ exceptional elements, hence $`o(\log p)`$ in total. This last assertion needs only a sufficiently small fixed $`\delta`$ depending on $`C`$.

The same conclusions hold in the nonsplit group if exceptionality is tested using binary sums of $`y^j+y^{-j}`$, $`1\le j\le n`$. They therefore hold for the corresponding trace parameters $`y+y^{-1}`$. The subgroup and the exact order can be chosen after the prime and the exceptional parameters are known. The unweighted logarithmic count at orders of size $`p^{1-o(1)}`$ remains open. At a fixed algebraic source the preimages of one reduction can already give a positive multiple of $`\log p`$ at one exact order. [Preimages at one exact order](concentrating-exceptional-multipliers-at-prescribed-orders.md)

## A sieve for independent algebraic generators

On a dyad $`X\lt p\le2X`$, suppose a list of $`X^{\Gamma+o(1)}`$ nontorsion algebraic units, of degree $`O(\log X)`$ and bounded logarithmic Mahler measure, contains a lift of every exceptional residue under consideration outside a density-zero set of primes. Include all conjugates in the list, which costs at most $`O(\log X)`$. Fix one reduction of the algebraic integers in $`\overline{\mathbb Q}`$ into $`\overline{\mathbb F}_p`$ at each prime. All roots of a listed polynomial in the latter field occur as reductions of its complex roots at this one place. Products of chosen lifts therefore specialize simultaneously.

For integer $`k\ge1`$ and $`0\lt t<1`$, outside at most

```math
                     X^{k\Gamma+(1+1/k)t+o(1)}                       \tag{1}
```

primes in the dyad, all listed units whose reductions lie in any one subgroup of size at most $`p^t`$ have multiplicative rank below $`k`$ modulo roots of unity. The proof works for multiplicative subgroups of arbitrary finite extensions of the prime field.

Choose any independent $`k`$ members $`\alpha_i`$ of the list and set $`V=\lceil(2X)^{t/k}\rceil`$. The $`(V+1)^k`$ products with exponents between zero and $`V`$ cannot have different reductions in that subgroup. Some nonzero integer vector $`v`$ with $`\|v\|_\infty\le V`$ satisfies $`\prod_i\alpha_i^{v_i}=1`$ at the chosen place. The algebraic integer $`u=\prod_i\alpha_i^{v_i}-1`$ is nonzero by independence. Integrality holds also for negative exponents because the $`\alpha_i`$ are units. The compositum $`L=\mathbb Q(\alpha_1,\ldots,\alpha_k)`$ has degree $`O_k((\log X)^k)`$. The product formula and the height triangle inequality give

```math
 \log|N_{L/\mathbb Q}(u)|\le [L:\mathbb Q]\,
                    \Big(\log2+\sum_i |v_i|h(\alpha_i)\Big)
              \ll_k (1+V)(\log X)^k .
```

Each dyadic prime divisor costs $`\log X`$. Sum over $`O_k(V^k)`$ vectors and all independent tuples. This proves (1). For a single fixed tuple this box argument gives the familiar $`k/(k+1)`$ exponent for the order of a reduced group. Here the dyadic list varies and all subgroups are tested at once. [Pappalardi on orders of reduced groups](https://doi.org/10.1006/jnth.1996.0044)


At fixed $`C`$, the dyadic census supplies a list with $`\Gamma\to0`$ as $`\delta\downarrow0`$. In the split case one may use an upper exponent asymptotic to $`\delta^2/(8C\log(C/\delta))`$ as $`\delta/C\to0`$. In the nonsplit trace case one may replace $`8C`$ by $`4C`$. The proofs count the possible native polynomials across the dyad by degree and measure. The $`O_C(1)`$ possible widths and the choices of conjugate have subpower cost. A small ordinary support in the nonsplit group implies a small trace support, by taking the field trace of $`y`$ times a binary sum. [Split dyadic census](coupling-degree-and-shannon-entropy-in-the-count-of-small-binary-supports.md#counting-the-possible-minimal-polynomials) · [Nonsplit trace census](counting-small-nonsplit-trace-supports-at-every-prime.md)

Choose $`k`$ large enough that $`(1+1/k)(1-\varepsilon)<1`$, then choose $`\delta`$ sufficiently small to have

```math
                          k\Gamma+(1+1/k)(1-\varepsilon)<1.            \tag{2}
```

The exceptions in (1) have density zero. The classes of the lifts in each subgroup under consideration lie in a rational subspace in $`\overline{\mathbb Q}^{\,\times}/\mu_\infty`$ of dimension at most $`k-1`$. At fixed small $`\Gamma`$, taking $`k`$ of size $`1/\sqrt\Gamma`$ permits $`t=1-O(\sqrt\Gamma)`$. Taking $`k=1`$ in (1) rules out any exceptional generators of orders up to $`p^t`$ when $`\Gamma+2t<1`$.

## Counting generators and summing over orders

Let $`B\ll_C\log X`$ bound the degrees in the list, and let $`H_0`$ bound their logarithmic Mahler measures. In a division group of fixed rank, the number of distinct reductions of exact order $`r`$ of such units is $`O_{k,H_0}(B)`$, uniformly in the group and the order. This proves the first assertion using (2). [Fixed-rank exact-order count and primitive-degree tail](bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md)

Each rational line in the division group has a common stable field $`K`$, generated by every sufficiently divisible positive power of any of its representatives. Write $`d=[K:\mathbb Q]`$. In a dyadic range $`D\le d<2D`$, at most $`O_{k,H_0}((\log(3D))^{O_k(1)})`$ lines can support units of measure at most $`e^{H_0}`$. On each line there are at most another $`O_{H_0}((\log(3D))^{O(1)})`$ seed values. Every counted $`y`$ satisfies $`y^e=x_0`$ for one reduced seed and some $`e\le B/d`$. In particular the contribution of primitive degrees at least $`D\ge2`$ at a single order is

```math
                   \ll_{k,H_0}\frac{B}{D}(\log(3D))^{O_k(1)} .        \tag{3}
```


For a seed of order $`s`$, a preimage of exact order $`r`$ under some exponent $`e\le B/d`$ must have $`r=sv`$ with $`v=\gcd(e,r)\le B/d`$. At each such order the total number of preimages through all these exponents is at most $`B/d`$. Indeed write $`e=vu`$ with $`(s,u)=1`$. There are at most $`B/(dv)`$ choices of $`u`$, and over a given generator of the order-$`s`$ subgroup the $`v`$th powers of generators of the order-$`sv`$ subgroup have fiber size $`\varphi(sv)/\varphi(s)\le v`$. [Exact preimage formula](counting-exceptional-multipliers-of-one-prescribed-order.md#counting-the-preimages-of-one-seed)

Put $`\tau_{\le B}(m)=\#\{v\mid m:v\le B\}`$. Summing over the possible $`v`$ multiplies each seed bound by at most $`\tau_{\le B}(p-1)`$ or $`\tau_{\le B}(p+1)`$, respectively. Summing the resulting bounds over the primitive-degree dyads gives $`O_{k,H_0}(B\tau_{\le B}(p\pm1))`$ for the entire subgroup. Restricting to primitive degrees at least $`D`$ gives (3) times the same divisor factor.

For density-one primes the divisor factor is at most $`(\log B)^{\log2+o(1)}`$ with $`B`$ a fixed positive multiple of $`\log X`$. To see this, count primes $`\ell\le B`$ dividing $`p\pm1`$. Averaged over dyadic primes their number has mean $`\log\log B+O(1)`$ and variance $`O(\log\log B)`$. Apply Siegel–Walfisz to the individual congruences and to pairs of distinct primes with moduli at most $`B^2`$. The joint main terms factor, and the summed errors are $`o(1)`$. Additional powers $`\ell^a\le B`$, $`a\ge2`$, dividing $`p\pm1`$ have bounded expected count by the convergence of the sum of $`1/\varphi(\ell^a)`$ over primes $`\ell`$ and $`a\ge2`$. Thus the total number of prime-power divisors up to $`B`$ is at most $`(1+o(1))\log\log B`$ outside a density-zero set. Each divisor at most $`B`$ is a product of a subset of these prime powers. This proves the second assertion. [Siegel–Walfisz theorem](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes2.pdf#page=11)


## A count when the subgroup can have larger rank

At fixed $`\delta`$ and $`0\lt t<1`$ the same sieve can still improve the global census exponent when (2) is unavailable. For every fixed $`k\ge1`$, simultaneously for all subgroups $`G`$ of order at most $`p^t`$ on a density-one set of primes,

```math
   \#\{y\in G:y\text{ exceptional}\}
     \le p^{\max(0,\,\Gamma-(1-t)/k+t/k^2)+o(1)} .                  \tag{4}
```

To prove this, call the displayed nonnegative exponent $`\sigma`$. If a subgroup contains $`T\ge X^{\sigma+\rho}`$ distinct exceptional residues for fixed $`\rho>0`$, choose a compatible lift for each. At each of the first $`k`$ steps in selecting an independent tuple, the span of the lifts already selected accounts for at most $`O_{k,H_0}(B\tau_{\le B}(p\pm1))=O_{k,H_0}(B^2)`$ of the residues in $`G`$, by the bounded-rank count above. Therefore there are at least $`(T/2)^k`$ ordered independent tuples for large $`X`$. The norm sum proving (1) bounds the number of prime–tuple incidences by the same $`X^{k\Gamma+(1+1/k)t+o(1)}`$. Counting just one such subgroup at each prime, division by $`(T/2)^k`$ leaves at most $`X^{1-k\rho+o(1)}`$ primes. Take $`\rho\downarrow0`$ by a diagonal choice. For every fixed $`t<1`$, choosing $`k>t/(1-t)`$ saves a positive amount in the exponent whenever $`\Gamma>0`$.

## Subgroups at the square-root scale

In fact, for every prescribed $`\eta(p)\ge0`$ tending to zero, **every entire subgroup of size at most $`p^{1/2+\eta(p)}`$ contains at most $`(\log\log p)^{4+o(1)}`$ exceptional elements** on a density-one set of primes. We use (1) with $`k=2`$ and any fixed $`t>1/2`$ sufficiently close to $`1/2`$, taking $`\delta`$ small enough for $`2\Gamma+3t/2<1`$. All eligible lifts in each such subgroup therefore lie on one rational line modulo torsion.

First fix any $`b_X\to\infty`$ slowly enough that $`D_X=(\log X)/b_X\to\infty`$. Outside a density-zero set, every lift on the dyad coming from a subgroup in this range has primitive degree greater than $`D_X`$. To prove this, recall that for such a lift $`\beta`$ one has $`\beta^e=\xi\alpha`$, where $`e=[\mathbb Q(\beta):K]`$, $`\alpha=N_{\mathbb Q(\beta)/K}\beta`$ generates the stable field $`K`$, its logarithmic Mahler measure is bounded by $`H_0`$, and $`\xi`$ is a root of unity of order $`m\le O_{H_0}((\log(3B))^8)`$. This is the phase bound in the fixed-rank proof, using $`\varphi(m)\ge\sqrt{m/2}`$. At a lift with $`d\le D_X`$, the reduction of $`\alpha^m`$ is $`y^{em}`$ and hence lies in the same subgroup. The number of possible $`\alpha`$ of degree at most $`D_X`$ is $`\exp(O_{H_0}(D_X))`$ by the bounded-measure polynomial count, including conjugates. The possible $`m`$ add a polylogarithmic factor. [Phase bound](bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#counting-the-possible-roots-in-the-subgroup) · [Dubickas and Konyagin, bounded-measure polynomial count](https://doi.org/10.4064/aa-86-4-325-342)

Put $`Y=X^{1/2-1/\sqrt{b_X}}`$. All primes at which any such $`\alpha^m`$ has order at most $`Y`$ divide the product of the nonzero norms of $`\alpha^{mj}-1`$, $`1\le j\le Y`$. Each log norm is bounded by $`D_X\log2+mjH_0`$. The sum over all roots, powers and indices is $`o(X)`$. Indeed the saved factor $`X^{2/\sqrt{b_X}}`$ in $`Y^2`$ dominates $`\exp(O((\log X)/b_X))`$ and all polylogarithmic factors. This removes $`o(X/\log X)`$ dyadic primes.

Take $`Z=(2X)^{1/2+\sup_{X\lt p\le2X}\eta(p)}`$. Ford's shifted-prime divisor theorem excludes only another $`o(X/\log X)`$ primes for which $`p-1`$ or $`p+1`$ has any divisor in $`(Y,Z]`$. In fact $`2Y\le Z\le Y^2`$ and $`\log(Z/Y)/\log Y\to0`$ in this application. The order of the reduction of $`\alpha^m`$ divides $`p\pm1`$ and is at most $`Z`$. This proves the claimed exclusion of all primitive degrees up to $`D_X`$. [Ford, Theorems 1(v) and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf#page=12) · [Dyadic application to norm-one orders](many-long-period-parameters-in-the-nonsplit-trace-test.md#keeping-periods-above-the-square-root)

Choose $`b_X=\log\log(10+B)`$. Each remaining exponent $`e`$ is at most $`b=O_C(b_X)`$. In the common stable field $`K`$ of the one line, choose a generator $`\nu`$ of the intersection of that line with the free unit group of $`K`$ modulo torsion. Write $`a_K=[K\cap\mathbb Q^{\mathrm{ab}}:\mathbb Q]`$. Since $`[\mathbb Q^{\mathrm{ab}}(\nu):\mathbb Q^{\mathrm{ab}}]\le d/a_K`$, relative Dobrowolski gives $`d\,h(\nu)\gg a_K/(\log(2d))^4`$. Consequently every lift has

```math
    \beta^e=\nu^j\zeta,\qquad
    1\le |j|\ll_{H_0}\frac{(\log(2B))^4}{a_K},\qquad
    \varphi(\mathop{\mathrm{ord}}\zeta)\le e a_K .                       \tag{5}
```

Indeed $`\alpha`$ represents $`\nu^j`$ in the free unit group and $`d\,h(\alpha)\le H_0`$. The phase $`\zeta`$ belongs to $`\mathbb Q(\beta)`$, of degree $`e`$ over $`K`$. The cyclotomic field generated by $`\zeta`$ has intersection with $`K`$ of degree at most $`a_K`$. This proves (5), including $`a_K\ll_{H_0}(\log(2B))^4`$. [Relative Dobrowolski inequality](https://www.esi.ac.at/preprints/esi1848.pdf#page=4)

The usual lower bound for Euler's totient implies $`\mathop{\mathrm{ord}}\zeta\le T\ll b a_K\log\log(10+b a_K)`$. For each fixed $`j`$ the possible reduced phases are in one coset of $`G`$, since $`\nu^j\zeta=\beta^e`$ reduces into $`G`$. Its intersection with the roots of $`X^m-1`$ has at most $`\gcd(m,|G|)`$ elements. For either sign we therefore have

```math
 \sum_{m\le T}\gcd(m,|G|)
 =\sum_{\substack{v\mid |G|\\v\le T}}\varphi(v)\lfloor T/v\rfloor
 \le T\tau_{\le T}(p\pm1).
```

Here $`T\le(\log B)^5`$ eventually. The preceding divisor estimate, or just the first moment $`\sum_{v\le(\log B)^5}1/\varphi(v)=O(\log\log B)`$ and Markov's inequality, gives $`\tau_{\le T}(p\pm1)\le(\log B)^{o(1)}`$ on a density-one set. For each resulting seed the total number of preimages through exponents $`e\le b`$ is at most $`\sum_{e\le b}e=O(b^2)`$. Multiplying these bounds by the number of $`j`$ in (5) cancels $`a_K`$ and gives $`(\log B)^{4+o(1)}`$ for the entire subgroup, as asserted.


## A support exponent tending to zero

Prescribe any $`\delta(p)\to0`$ through positive values. On a density-one set of primes there exists a function $`\kappa(p)>0`$ tending to zero, depending on this threshold and on $`C`$, such that

```math
       \max_{r\le p^{1-\kappa(p)}} E_p(r)=o(\log p).
```

For each fixed accuracy $`v>0`$ one may apply the inverse at threshold $`v`$ once $`\delta(p)\le v`$. For ordinary sums at $`n=\lceil C\log p\rceil`$, the every-prime degree bound is $`8v\log_2 p`$ in both groups. In the nonsplit case use field size $`p^2`$, width coefficient $`C/2`$, and exponent $`v/2`$. For the trace test the proof pads the palindromic width $`2n+1`$ to $`N_v=\lceil(C+v)\log(p^2)\rceil`$ and gives degree at most $`32v\log_2(p^2)`$. The logarithmic Mahler measures are $`O_C(v)`$. At successively smaller fixed accuracies, begin each stage sufficiently late for all these estimates. This gives lifts of degree $`B=o(\log p)`$ and measure tending to one at every sufficiently large prime. Their number across each dyad, including conjugates, is $`X^{o(1)}`$ by the bounded-measure polynomial count. [Every-prime scalar degree bound](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md) · [Padded nonsplit width and measure bound](counting-small-nonsplit-trace-supports-at-every-prime.md#retaining-the-scalar-support-in-characteristic-zero)

For fixed $`\varepsilon>0`$, choose $`k`$ with $`(1+1/k)(1-\varepsilon)<1`$. Equation (1) gives rank below $`k`$ in each subgroup of size at most $`p^{1-\varepsilon}`$ outside a density-zero set of primes. The fixed-rank bound with one fixed measure ceiling gives $`O_{k,C}(B)=o(\log p)`$ at every exact order in this range. Next take $`\varepsilon=1/j`$ and begin each stage sufficiently late that the excluded dyadic proportion and the normalized upper count are at most $`1/j`$. This supplies the asserted slow $`\kappa(p)`$. Even on an arbitrary sequence of primes, a positive multiple of $`\log p`$ generators of one exact order at this moving threshold forces the rank of their compatible small-degree lifts to tend to infinity. For any prescribed $`\eta(p)\ge0`$ tending to zero, the moving-threshold exceptional set on density-one primes is empty up to $`p^{1/2+\eta(p)}`$. Indeed the entire list now has size $`X^{o(1)}`$, so the preceding norm and shifted-divisor argument applies directly to it. Positive lower proportions obtained from a hypothetical failure of Lehmer at fixed exponents may depend on the exponent. They give no uniform positive lower density at a prescribed moving threshold.


On density-one primes one can also preserve individual words. In the split group the fixed-exponent census already preserves the entire binary partition at $`n`$. For a nonsplit trace label at fixed small $`v`$, the number of native ordinary values through $`2n+1`$ is at most $`8p^{4v}\exp(N_v E)`$, where $`E=K(1+w)e^{-2w}`$ and $`w=\log2/(32v)`$. At the padded width $`N_v`$ it is at most $`p^{8v}\exp(N_v E)`$. Choose one word per distinct native value and exclude the prime divisors of the nonzero norms of their pairwise differences. At width $`l`$ each log norm is at most $`B\log l+l\log M(\alpha)`$. Across the dyadic label list the prime exclusions for width $`2n+1`$ are at most $`X^{\Gamma+8v+4(C+v)E+o(1)}`$, and at the padded width replace $`8v`$ by $`16v`$. Both exponents are below one for sufficiently small fixed $`v`$. These same labels give the complete ordinary binary partition and, by the palindromic words, the trace partition. For a moving threshold, any fixed multiple of $`n`$ has at most $`X^{o(1)}`$ native values by concatenation, so its complete binary partition transfers after $`X^{o(1)}`$ prime exclusions per dyad. [Exact recovery from distinct native representatives](counting-small-binary-supports-at-a-fixed-positive-exponent.md)
