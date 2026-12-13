# Which small prime products can share a reduced power polynomial

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$ with minimal polynomial $`P`$. Let $`A_n`$ be minus the log largest atom of its ordinary fair binary word and $`L=\ln(n/d)`$. Fix any rational prime $`\ell`$. In the algebraic closure of its residue field, let $`m`$ be the least common multiple of the multiplicative orders of the roots of $`P\bmod\ell`$. Let $`H`$ be the subgroup of $`(\mathbb Z/m)^\times`$ consisting of exponents preserving the multiset of those roots, with multiplicities. It contains $`\ell\bmod m`$. When $`P\bmod\ell`$ is irreducible, $`H=\langle\ell\bmod m\rangle`$ by the Frobenius orbit of a single root.

Suppose either the multiplicities in $`P\bmod\ell`$ have greatest common divisor one, or all powers of $`\alpha`$ preserve its degree. The former includes all squarefree reductions; the latter includes all Salem numbers. Let $`R=\lfloor e^{L/8}\rfloor`$. At all sufficiently large $`L`$, for every invertible coset $`gH`$,

```math
 \ln\!\left(1+\#\{1\le u\le R:u\bmod m\in gH\}\right)
               \le C\left(\ln L+\frac{A_n}{dL}\right).                  \tag{1}
```

The constant is absolute, also in the auxiliary prime. For example, if $`A_n/d=O(L^{3/2}/\sqrt{\ln L})`$, (1) bounds every such fiber by $`\exp[O(\sqrt{L/\ln L})]`$. This examines the ordinary integers in a short interval modulo $`m`$, not just the global index of $`H`$. Conversely a coset containing at least $`R^\delta`$ integers in that interval gives $`A_n\gg_\delta dL^2`$ for every fixed $`\delta>0`$.

## Collecting arbitrary strides at one residue polynomial

If $`B`$ is coprime to $`m`$, powering by $`B`$ permutes the ambient $`m`$th roots injectively. Write $`P_B`$ for the minimal polynomial of $`\alpha^B`$. The characteristic polynomial of this power is $`P_B^{e_B}`$ for $`e_B=[\mathbb Q(\alpha):\mathbb Q(\alpha^B)]`$. On reduction the multiplicities are those of $`P\bmod\ell`$, so $`e_B`$ divides their greatest common divisor. Under either hypothesis, $`e_B=1`$. If $`B_1,B_2`$ are in the same invertible coset of $`H`$, the two degree-$`d`$ polynomials $`P_{B_1},P_{B_2}`$ therefore agree modulo $`\ell`$. For distinct positive exponents they are coprime in characteristic zero because their roots have different positive absolute logarithmic Weil heights.

Take the integers counted by a fixed coset and call their number $`K`$. We may assume $`K\ge2`$, so one of them, $`u_0`$, exceeds one. Put $`J=u_0^{\lceil L/(3\ln u_0)\rceil}`$. The strides $`B=Ju`$ then all share one reduced polynomial and satisfy

```math
          e^{L/3}\le B\le e^{L/3}R^2\le e^{7L/12}.
```

Use $`k`$ of them, where $`k`$ is the largest power of two at most $`K`$. Put $`w=kd`$ and $`r=\lfloor e^{L/3}/4\rfloor`$. We have $`2r\le B`$ and $`wB\le n`$ at every leaf. The ordinary physical word tests $`P_B`$ on $`w`$ signed binomial digits of parameter $`r`$, by Fourier inversion and Hölder on the $`2r`$ residue groups. At the Gaussian width $`s^2=(r+1/2)/2`$ this gives $`A_n\ge D_{P_B}(s)-O(w/r)`$ with the normalized coefficient-lattice functional of the ideal-power estimate. [The physical word test and Gaussian normalization](using-powers-of-a-congruence-ideal-to-bound-every-binary-atom.md#testing-the-original-bits-and-finding-a-common-congruence)

Take a balanced tree with these $`k`$ leaves. Each merge of two products with $`a`$ leaves on each side takes place inside $`(\ell,G)^a`$, where $`G`$ is any leaf polynomial. Here the same ideal works throughout the tree. Thus its $`d`$-coordinate blocks give precisions $`\ell,\ell^2,\ldots,\ell^a`$. At every level the Gaussian standard deviation is at least $`s/\sqrt k\ge e^{cL}`$ for an absolute $`c>0`$. Once $`a\ge C_0L`$, the last half of those blocks pay at least $`c'L`$ per coordinate. After dividing by $`k`$, a whole level gives at least $`c''dL`$. At the other levels use the zero-congruence estimate, with only its exponentially small error. The root has degree $`kd=w`$, and the total normalized leaf and tail errors per degree are $`O(k/r+k e^{-c s^2/k})=o(1)`$. The number of paying levels is at least $`\log_2 k-\log_2 L-O(1)`$, which gives (1). [Multiplicities in the congruence ideal, equation (2)](using-powers-of-a-congruence-ideal-to-bound-every-binary-atom.md#the-restrictions-on-the-successive-coefficient-blocks)

## Multiplicative relations among small rational primes

Take any set $`\mathcal Q`$ of distinct rational primes not dividing $`m`$, of total logarithmic weight at most $`L/8`$. All of their squarefree subset products lie in $`[1,R]`$ and are different integers. Write $`s=|\mathcal Q|`$ and $`V=\ln L+A_n/(dL)`$. In the finite abelian group $`(\mathbb Z/m)^\times/H`$ the subset products of these primes have largest fiber at most $`e^{CV}`$ and at least $`2^s e^{-CV}`$ distinct values. If $`s_0`$ of the primes lie in one group element, the products of any $`\lfloor s_0/2\rfloor`$ of them have the same image. Thus $`\binom{s_0}{\lfloor s_0/2\rfloor}\le e^{CV}`$ and $`s_0=O(V)`$.

More generally at most $`O(V)`$ nontrivial signed multiplicative relations have pairwise disjoint supports. For disjoint relations choose either positive or negative side of each relation, independently. This gives two choices per relation, all with the same subset product in the quotient. For each $`t\ge1`$, remove the supports of a maximal disjoint collection of relations using at most $`t`$ primes each. This deletes at most $`O(tV)`$ primes and leaves no relation of support at most $`t`$.

An absolute $`c_0>0`$ makes the primes at most $`c_0L`$ have total logarithmic weight at most $`L/8`$. In particular, under $`A_n/d=O(L^{3/2}/\sqrt{\ln L})`$, these primes occupy $`\gg\sqrt{L/\ln L}`$ distinct multiplicative orbits of $`H`$ in $`\mathbb Z/m`$. The primes dividing $`m`$ already have distinct greatest common divisors with $`m`$. Each orbit of the remaining primes contains only $`O(\sqrt{L/\ln L})`$ of them, and the prime number theorem gives $`\gg L/\ln L`$ primes in total. When a positive fraction do not divide $`m`$, their subset products in the group quotient attain $`2^{s-o(s)}`$ distinct values, and deletion of $`o(s)`$ of them removes all relations of support $`t=o(\sqrt{L/\ln L})`$.
