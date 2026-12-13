# Counting exceptional multipliers of one prescribed order

For a nontorsion algebraic unit $`\beta`$, define its least power degree by $`d_*(\beta)=\min_{j\ge1}[\mathbb Q(\beta^j):\mathbb Q]`$. Fix $`D\ge1`$ and $`H_0>0`$. Let $`G`$ be a finite cyclic multiplicative subgroup of a field of characteristic $`p`$, and let $`B\ge1`$ be an integer. Among the elements of any prescribed order $`r`$ in $`G`$, at most $`C(D,H_0)B`$ are reductions of units satisfying

```math
       d_*(\beta)\le D,\qquad \log M(\beta)\le H_0,\qquad
                         [\mathbb Q(\beta):\mathbb Q]\le B.              \qquad (1)
```

All units, conjugates, and places giving these reductions are allowed. The bound over all orders is at most $`C(D,H_0)B`$ times the number of divisors of $`|G|`$ up to $`B`$. In particular it remains $`O_{D,H_0,k}(B)`$ when $`|G|`$ has at most $`k`$ prime factors counted with multiplicity.

Fix $`C>0`$ and sufficiently small $`\delta>0`$ in terms of $`C`$. In the prime field, suppose the multiplicative order is at least $`(\log_2 p)^2`$ and the binary sums of the first $`N=\lceil C\log p\rceil`$ powers take at most $`p^\delta`$ values. The lifting theorem assigns such a multiplier a nontorsion unit of bounded logarithmic Mahler measure and degree $`O_{C,\delta}(\log p)`$. Thus (1) gives $`O_{C,\delta,D}(\log p)`$ in every exact order for the multipliers admitting such a lift of least power degree at most $`D`$. The order can depend on the prime. The same conclusion holds in the nonsplit norm-one group of order $`p+1`$ and for its trace parameters $`x+x^{-1}`$, since passing to traces can only reduce the count. Different orders can still account for more than any prescribed multiple of $`\log p`$ on suitable primes. [Prime-field lifting](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md) · [Nonsplit lifting and trace comparison](testing-lehmer-on-the-nonsplit-norm-one-tori.md) · [Many long-period trace parameters](many-long-period-parameters-in-the-nonsplit-trace-test.md).

## A finite set of algebraic seeds

We show that $`\beta^e=\gamma`$ for some $`e\le[\mathbb Q(\beta):\mathbb Q]`$ and some $`\gamma`$ in a finite set depending only on $`D,H_0`$. Choose $`k`$ attaining the least power degree, set $`K=\mathbb Q(\beta^k)`$, $`d=[K:\mathbb Q]`$, $`e=[\mathbb Q(\beta):K]`$, and put $`\eta=N_{\mathbb Q(\beta)/K}(\beta)`$. Each conjugate over $`K`$ is $`\beta`$ times a $`k`$th root of unity. Consequently $`\beta^e=\eta\zeta`$ with $`\zeta^k=1`$. For every positive $`j`$, $`\eta^{jk}=\beta^{ejk}`$ has degree at least $`d`$ and lies in $`K`$. Hence $`\mathbb Q(\eta^j)=K`$ for every $`j`$. Writing $`h`$ for absolute logarithmic height gives

```math
                h(\eta)=e h(\beta),\qquad \log M(\eta)=\log M(\beta).
```

There are only finitely many possibilities for $`\eta`$, since the coefficients of its monic minimal polynomial are bounded by $`2^D e^{H_0}`$.

To bound the order of $`\zeta`$, take $`A=K(\mu_\infty)`$, where $`\mu_\infty`$ denotes all roots of unity, and put $`l=[A(\beta):A]`$. The Galois group of $`A(\beta)/A`$ embeds in $`\mu_e`$ by its action on $`\beta`$, since $`\beta^e\in A`$. Thus $`l\mid e`$ and $`\delta=\beta^l\in A`$. Also $`\delta^k\in K`$. The finite extension $`K(\delta,\mu_k)/K`$ is abelian, being contained in $`A`$. For each automorphism $`\sigma`$ over $`K`$, write $`c_\sigma=\sigma(\delta)/\delta\in\mu_k`$ and let $`\chi_\sigma`$ be its multiplier on $`\mu_k`$. Commutation gives

```math
                c_\sigma^{\chi_\tau-1}=c_\tau^{\chi_\sigma-1}.
```

Let $`g=\gcd(k,\{\chi_\sigma-1\}_\sigma)`$. The fixed subgroup of $`\mu_k`$ has size $`g`$, so $`\varphi(g)\le d`$. Choose integers $`n_\sigma`$ with $`\sum_\sigma n_\sigma(\chi_\sigma-1)\equiv g\bmod k`$. The product $`\xi=\prod_\sigma c_\sigma^{n_\sigma}`$ satisfies $`\tau(\xi)/\xi=c_\tau^g`$, showing that $`\delta^g/\xi`$ belongs to $`K`$. This is a nontorsion unit of height $`g h(\delta)`$. Positive heights of nontorsion units of degree at most $`D`$ are bounded below in terms of $`D`$ by Northcott's theorem. Since $`\varphi(g)\le D`$ bounds $`g`$, we obtain $`h(\delta)\ge c_D>0`$. Therefore

```math
  \frac e l=\frac{h(\eta)}{h(\delta)}\le \frac{H_0}{d c_D},
  \qquad
  \varphi(\mathop{\mathrm{ord}}\zeta)
       \le [K(\zeta):\mathbb Q]\le \frac{de}{l}.
```

The last inequality follows from $`K(\zeta)\subseteq A\cap\mathbb Q(\beta)`$ and $`[\mathbb Q(\beta):K(\zeta)]\ge[A(\beta):A]=l`$. This bounds the possible phases $`\zeta`$, and the finitely many products $`\eta\zeta`$ give the seeds. Include all their conjugates. At each prime, fix one reduction on the algebraic integers in $`\overline{\mathbb Q}`$. Its images of these conjugates include all seed residues arising at any place, since the reduced minimal polynomial factors as the product over the conjugates.

## Counting the preimages of one seed

Let $`x_0\in G`$ have order $`s`$, and count distinct $`y\in G`$ of order $`r`$ satisfying $`y^b=x_0`$ for some $`1\le b\le B`$. Any solution has $`s\mid r\mid |G|`$. Write $`r=st`$. Then $`b=tu`$ with $`\gcd(u,s)=1`$, since $`\gcd(b,r)=t`$. In the unique subgroup of order $`r`$, taking the $`t`$th power maps its generators onto the generators of the order-$`s`$ subgroup with constant fiber size $`\varphi(st)/\varphi(s)`$. Thus $`u`$ fixes the value $`y^t=x_0^{u^{-1}\bmod s}`$, and distinct unit residues $`u\bmod s`$ give disjoint fibers. For $`s=1`$ there is one residue class. The exact number is

```math
 \frac{\varphi(st)}{\varphi(s)}
  \#\{1\le u\le\min(s,\lfloor B/t\rfloor):\gcd(u,s)=1\}.               \qquad (2)
```

Since $`\varphi(st)/\varphi(s)\le t`$, (2) is at most $`B`$. Only $`t\le B`$ dividing $`|G|/s`$ can contribute. Summing over the finite seed list proves both stated bounds. In both groups the corresponding fixed-seed prime-mean bounds give $`O_{D,H_0}(B)`$ on average over primes for $`B\asymp\log X`$. [Fixed-seed prime mean](how-many-exceptional-multipliers-come-from-power-preimages.md#the-prime-mean-through-every-fixed-power-of-the-logarithm) · [Nonsplit prime mean](the-prime-mean-of-nonsplit-trace-parameters-from-one-source.md#what-a-logarithmic-mean-controls).

For a quantitative bound, suppose $`0<H_0<\log\theta_0`$ is fixed, where $`\theta_0`$ is the real root of $`T^3-T-1`$. Amoroso and Zannier give $`h(\delta)\gg(\log\log(5d))^3/(d\log^4(2d))`$ for $`\delta\in K(\mu_\infty)`$ nontorsion. The bound on $`\varphi(\mathop{\mathrm{ord}}\zeta)`$ above is then polynomial in $`D`$, as is the total number of possible phases, by $`\varphi(v)\ge\sqrt{v/2}`$. The Dubickas–Konyagin count of normalized degree-$`d`$ polynomials with $`\log M\le H_0`$ is at most $`\exp((H_0/2+o(1))d)`$ in this range. Counting roots and summing through $`D`$ gives $`C(D,H_0)\le\exp((H_0/2+o(1))D)`$ as $`D\to\infty`$. Thus more than $`LB`$ different elements of a single order force a least power degree of at least $`(2/H_0-o(1))\log L`$ among any assigned lifts of degree at most $`B`$ and measure at most $`e^{H_0}`$, as $`L\to\infty`$. [Amoroso–Zannier, Proposition 5.2](https://iris.unito.it/retrieve/5b05af7c-a919-4761-8619-e3353b682320/AbelianoLMS2.pdf#page=13) · [Dubickas–Konyagin, Theorem (ii)](https://doi.org/10.4064/aa-86-4-325-342).
