# Joint orders at a maximizing palindromic count

## A large order at the exact maximum

Let $p$ have $n$ bits, put $`u=\lfloor\log_2\log_2 n\rfloor`$ and write

~~~math
          P_m(x)=\sum_{i=1}^m\{0,x^i+x^{-i}\}.
~~~

As in the [palindromic count test](a-tauberian-test-from-one-count-of-palindromic-sums.md#the-finite-statistic), keep $x$ of order at least $n$ when $`\ln|P_v(x)|\le v/4000`$ for some $1\le v\le u$. Let $`a_n`$ be the maximum of $`k(p,x)=\lfloor\ln p/\ln|P_n(x)|\rfloor`$ over kept inputs, with zero for an empty maximum.

**Theorem.** Fix any $\epsilon>0$. If uniform exponential growth of ordinary binary sums fails, at every sufficiently large $n$ the maximum $`a_n`$ is attained with

~~~math
        \boxed{\displaystyle
        \frac{p-1}{\mathop{\mathrm{ord}}_p(x)}
              \le \exp\big((\ln\ln n)^\epsilon\big).}                \tag{1}
~~~

In fact there are unboundedly many such maximizing multipliers at **one prime**. They can be required to have identical partitions of the binary words by the values of their palindromic sums at radius $n$. Their number can be taken to tend to infinity even if we require them to obey no nontrivial multiplicative relation with all exponents of absolute value at most $\exp(\sqrt n)$.

Consequently, in testing boundedness of $`a_n`$ it suffices to test (1). Equivalently, it would suffice to force one collision of $(a,b)\mapsto a+xb$ on $`P_{Cn}(x)^2`$ for every kept input satisfying (1), with fixed integral $C$ at arbitrarily large bit lengths. Indeed a bounded maximum gives this by the [exact block rule](a-tauberian-test-from-one-count-of-palindromic-sums.md#why-both-integer-thresholds-agree-exactly), while under failure $`a_n\to\infty`$ and (1) retains the maximum. We do not prove the fixed bound.

The [earlier primitive-root construction](../2026-12-20/primitive-root-readings-from-independent-units.md) adjusts the algebraic unit and takes further roots after reduction. Here we preserve the maximizing polynomial itself, including its short prefix. The resulting index bound in (1) may be larger than one.

## The simultaneous statement on a conjugate orbit

For any sufficiently large $n$ with $`a_n>0`$, take **any** maximizing unit $\alpha$ in the [native formula (8)](a-tauberian-test-from-one-count-of-palindromic-sums.md#the-jump-sequence-and-its-abel-average). Write $d\le u$ for its degree, $`0<H=\ln M(\alpha)\le1/1000`$ and $`\alpha_1,\ldots,\alpha_d`$ for its conjugates. Put $K$ equal to their splitting field, $D=[K:\mathbb Q]$, $`G=\mathop{\mathrm{Gal}}(K/\mathbb Q)`$, and $R$ equal to the multiplicative rank of these conjugates modulo roots of unity. Write $e$ for the exponent of the abelianization of $G$ and $\tau(e)$ for its number of positive divisors.

For at least $`\pi_n/(2D)`$ of the $n$-bit primes, where $`\pi_n`$ counts all such primes, $p$ splits completely in $K$ and the reductions $`x_1,\ldots,x_d`$ at a common place satisfy all of the following.

* They are distinct, kept, and have the same binary partition at radius $n$ and the same $`k(p,x_i)=a_n`$.
* For **every** multiplicatively independent sublist $`\alpha_{i_1},\ldots,\alpha_{i_t}`$, the corresponding reductions satisfy

~~~math
 \prod_{j=1}^t x_{i_j}^{b_j}\ne1
       \qquad\left(0<\max_j |b_j|\le
                         \exp\left(\frac{n\ln2}{t+1}-\sqrt n\right)\right),
                                                                    \tag{2}
~~~

where the exponents are integers. In particular they generate a subgroup of order at least $p^{t/(t+1)}\exp(-t\sqrt n)$, by taking a box of nonnegative exponents.
* Outside a sublist of multiplicative rank at most an absolute constant $`C_0`$ **before reduction**, the indices $`(p-1)/\mathop{\mathrm{ord}}_p(x_i)`$ all divide one positive integer $T$ with

~~~math
                    \ln T\ll \tau(e)\ln^2(2d).                       \tag{3}
~~~

In particular the exceptional sublist has size at most $`C_0 d/R`$. Indeed, under a uniform element of $G$, the images of a basis of $R$ conjugate classes remain independent, and each is individually uniform in the orbit. The expected number in the exceptional sublist is its fraction times $R$, and is at most $`C_0`$. This is the [orbit rank argument](../2026-12-17/how-many-roots-of-one-ordinary-collision-can-lie-in-a-multiplicative-subgroup.md#how-much-of-a-conjugate-orbit-can-lie-in-low-rank).

By [Guralnick's cyclic quotient theorem](https://doi.org/10.1006/jabr.2000.8540), $e\le d$, since the exponent of a finite abelian group is the order of one cyclic quotient and $G$ acts transitively and faithfully on $d$ letters. Thus the right side of (3) is $d^{o(1)}$ as $d\to\infty$. The elementary divisor estimate used here follows by bounding $j+1\le \ell^{\delta j}$ at every sufficiently large prime $\ell$, and allowing a fixed factor per remaining prime, for any $\delta>0$.

Under failure of growth, $H\to0$ by the native formula, so $R\to\infty$. To recall the [argument with torsion ratios](../2026-12-20/primitive-root-readings-from-independent-units.md#many-independent-conjugates-from-one-unit), replace each class of conjugates modulo torsion by its product. The products form a single orbit of nontorsion units, with distinct classes and the same log measure $H$. Its size is at most $3^{R^2}$ by the finite integral action on the lattice of conjugate classes and reduction modulo three. Bounded size is impossible by the coefficient bound in bounded degree. We can therefore take at least $`R-C_0`$ independent conjugates outside the exceptional sublist. This gives (1) and the claimed independence by (2), since $t\le u$.

## Counting the split primes

Set $X=2^n$. We use the [uniform prime ideal count (1)](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md), based on [Cureton and Thorner, Theorem 1.1, version 2](https://hexagonmath.org/pdf/2610.00200v2#page=3). In any field of degree and log absolute discriminant both at most $X^{1/150}$, the number of prime ideals of rational prime norm in $(X/2,X]$ is $`(1+O(X^{-1/50}))\pi_n`$.

Here $D\le d!=n^{o(1)}$. For the minimal polynomial $P$ of $\alpha$, Hadamard gives $`\ln|\mathop{\mathrm{disc}}P|\le d\ln d+2(d-1)H`$. Adjoining its roots one at a time gives

~~~math
        \ln|\mathop{\mathrm{disc}} K|\le dD\ln|\mathop{\mathrm{disc}} P|.
~~~

Indeed at each step the relative discriminant divides the polynomial discriminant of the adjoined root over the preceding field, in turn dividing the discriminant of $P$ by monic factorization. Apply the tower formula. Thus no $n$-bit prime ramifies in $K$ or identifies distinct roots for large $n$. As $K$ is Galois, the count of split primes is $`(1+o(1))\pi_n/D`$.

The prime ideal estimate applies also to $`K(\mu_m)`$ for $m\le X^\delta$ and to $`K(\mu_\ell,\alpha_i^{1/\ell})`$ for primes $\ell\le X^\delta$, with $\delta=1/1000$. Here $`\mu_m`$ denotes the $`m`$th roots of unity. The polynomials $T^m-1$ and $`T^\ell-\alpha_i`$ have discriminants equal to $m^m$ and $\ell^\ell$ up to units, respectively. The same tower argument bounds both the degrees and log discriminants by $X^{2\delta+o(1)}$.

At a split prime, all the reductions preserve the partition at radius $n$. Indeed a nonzero difference has log absolute norm in the inversion-fixed subfield at most $`nH+(d/2)\ln(4n)<\ln p`$, by [the trace bound (4)](a-tauberian-test-from-one-count-of-palindromic-sums.md#counting-after-pairing-the-powers). The same applies to every shorter prefix. Each order exceeds $n$ by applying the norm bound $`d\ln2+nH<\ln p`$ to the first $n$ powers minus one. The native formula and block comparison therefore give the common maximum.

## Short relations and large prime divisors of the indices

Apply the [subgroup norm sieve](../2026-12-17/how-many-roots-of-one-ordinary-collision-can-lie-in-a-multiplicative-subgroup.md#transferring-the-rank-for-a-random-word) with growing $t$. Put $`B_t=\exp(n\ln2/(t+1)-\sqrt n)`$. For each independent sublist of length $t$ and each tested exponent vector, the product of the indicated powers of the $`\alpha_i`$ minus one is a nonzero algebraic integer in $K$. Its absolute norm has logarithm at most $`D(\ln2+tB_t H)`$, since all conjugates and their inverses have modulus at most $e^H$. Discard its $n$-bit prime divisors. The total number discarded is bounded by

~~~math
      \sum_{t=1}^d {d\choose t}(3 B_t)^t
                   D(1+tB_t)=o(\pi_n/D),
~~~

since $`B_t^{t+1}=X\exp(-(t+1)\sqrt n)`$ and $d\le u$. Thus (2) holds.

Write $`I_i=(p-1)/\mathop{\mathrm{ord}}_p(x_i)`$. For each prime $\ell>X^\delta$ dividing $p-1$, the conjugates with $`\ell\mid I_i`$ have rank below $1000$. Otherwise $1000$ independent reductions would generate a group of order at most $`(p-1)/\ell<X^{1-\delta}`$, contradicting (2) for $t=1000$ at large $n$. There are fewer than $1000$ such primes. The union of these sublists has rank at most $`C_0=10^6`$, as needed.

## Intermediate prime divisors

Choose $`Y=C_1 d^4`$ with a sufficiently large absolute $`C_1`$. We may assume $`\alpha_i`$ is not an $`\ell`$th power in its own field for any prime $\ell>Y$. Indeed a root there would be a nontorsion unit of degree exactly $d$ and log measure $H/\ell$, which contradicts the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md) in large degree. Increase $`C_1`$ for the finitely many smaller degrees.

For $`Y<\ell\le X^\delta`$ the extension $`K(\mu_\ell)`$ over $`\mathbb Q(\alpha_i)`$ has degree prime to $\ell$, since $\ell>d$, $D$ divides $d!$ and the cyclotomic step has degree dividing $\ell-1$. Taking the norm and using Bézout shows $`\alpha_i`$ remains a nonpower there. Hence for $`E_i=K(\mu_\ell,\alpha_i^{1/\ell})`$,

~~~math
 [E_i:K]=\ell[K(\mu_\ell):K]\ge\ell(\ell-1)/d.
~~~

The last root extension is a nontrivial splitting extension with group embedded in $`\mu_\ell`$. The cyclotomic intersection has cyclic Galois group over $\mathbb Q$ of order at most $e$.

Use the [intermediate divisor argument](../2026-12-20/primitive-root-readings-from-independent-units.md#intermediate-divisors), counting **places of $K$**. At a place above a split prime with $`\ell\mid I_i`$, there are all $`\ell`$th roots of unity in the residue field and $`\alpha_i`$ reduces to an $`\ell`$th power. By Hensel's lemma the place splits completely in $`E_i/K`$. For a fixed $i$ the number of such places is therefore at most $`2\pi_n/[E_i:K]`$. If any reduction has this property at one place, some reduction has it at every place above the same $p$, since they differ by permutation. Thus the total number of split rational primes lost to this entire range is at most

~~~math
       \frac{2\pi_n}{D}\,d^2\sum_{\ell>Y}\frac{1}{\ell(\ell-1)}
                            <\frac{\pi_n}{10D}.
~~~

This division by $D$ matters for a varying splitting field.

## Small prime powers in the common index bound

Sample a prime uniformly among all the split $n$-bit primes before any deletions. For $\ell^j\le X^\delta$, $\ell$ prime, the proportion with $\ell^j\mid p-1$ is at most

~~~math
       \frac2{[K(\mu_{\ell^j}):K]}
       \le \frac{4\gcd(e,\ell-1)\ell^{v_\ell(e)}}
                     {(\ell-1)\ell^{j-1}} .                          \tag{4}
~~~

Indeed these primes split completely in the indicated field. For odd $\ell$ the cyclotomic intersection has cyclic Galois group of order dividing both $e$ and $\varphi(\ell^j)$. At two its order is at most $`2\cdot2^{v_2(e)}`$ by the structure of the unit group modulo $2^j$.

For each prime $\ell\le Y$, let $`b_\ell`$ be the first exponent with $`\ell^{b_\ell}\ge X^{\delta/2}`$. These powers are below $X^\delta$ for large $n$. The probability any divides $p-1$ is $O(Yd X^{-\delta/2})=o(1)$ by the first bound in (4) and the intersection degree at most $2e$. For the truncated product

~~~math
               T=\prod_{\ell\le Y}\ell^{\min(v_\ell(p-1),b_\ell)}
~~~

over primes, sum the tail probabilities in (4), using the trivial bound one for the first $`v_\ell(e)`$ levels. This gives

~~~math
 \begin{aligned}
       \mathbb E\ln T
        &\le \ln e + 8\sum_{\ell\le Y}
                         \frac{\gcd(e,\ell-1)\ln\ell}{\ell-1}
         \ll \tau(e)\ln^2(2d).
 \end{aligned}
~~~

For the last bound expand the gcd as a sum of $\varphi(b)$ over common divisors. For each $b\mid e$, sum over $\ell-1=ba\le Y$ even without primality, at cost at most $`\ln Y\sum_{a\le Y}1/a`$ after using $\varphi(b)\le b$. By Markov's inequality (3) holds outside at most a tenth of the split primes with a suitable absolute constant. After the preceding deletions at least $`\pi_n/(2D)`$ primes remain. All the indices outside the large-prime sublist divide $T$, proving the theorem.

## All prefix profiles at the same prime

There is also a simultaneous choice for **all** the units eligible in the native formula at this $n$, including those that do not maximize it. Use one copy of each distinct conjugate orbit. One can take the same prime and reduction place for the whole list, preserving every individual palindromic binary partition at all radii through $n$, with (2) for every independent sublist across the orbits. The reductions are distinct. Outside **one** sublist of total rank at most $10^6$ all indices divide a common integer satisfying

~~~math
                         \ln T\le (\ln n)^{1/100}.                    \tag{5}
~~~

Thus every integer $k$ attainable by a kept input at bit length $n$ occurs at this one prime. For every sequence of such integers tending to infinity, (5) applies to a fraction tending to one of the roots in each corresponding orbit.

Here are the extra details. Use $N$ for the total number of distinct conjugates and redefine $K,D$ using the compositum. At the passing native prefix $v$ the [trace identity](a-tauberian-test-from-one-count-of-palindromic-sums.md#the-short-prefix-and-the-lift) gives at most $\exp(v/2000)$ ordinary readings of width $v-1$. Since $v\ge4000\ln2$, already $t=\lfloor v/1000\rfloor+1\le v-1$ satisfies $2^t>\exp(v/2000)$. Hence each conjugate solves a nonzero signed polynomial of width at most $b=\lfloor u/1000\rfloor+1$. This gives

~~~math
              N\le b3^b\le (\ln n)^{0.0016},
        \qquad \ln D\le N\ln(u!)\le(\ln n)^{0.002}
~~~

for all sufficiently large $n$, using $`\ln3/(1000\ln2)<0.0016`$. The empty case is vacuous. The same tower argument bounds $`\ln|\mathop{\mathrm{disc}} K|`$ by $D$ times the sum of log polynomial discriminants of all the adjoined roots, with repetition. This sum is at most $(\ln n)^{0.002}$, so the count of ramified rational primes is at most $(\ln n)^{0.002}$ as well. The estimates for the auxiliary fields still hold since $D=X^{o(1)}$. Distinct orbits cannot merge modulo $p$ because the log absolute resultant of two distinct minimal polynomials is $O(u^2)$ by bounding all root differences. The norm sieve proving (2) still costs $`o(\pi_n/D)`$ with $N$ in place of $d$, as $\ln D+N=o(\sqrt n)$. Therefore the same large-prime argument bounds the rank of the entire exceptional sublist.

Take $Y=(\ln n)^{0.006}$. Every prime $\ell>Y$ is prime to $D$, since $G$ embeds in a product of permutation groups of degrees at most $u$. As before, for $`Y<\ell\le X^\delta`$ each radical step has degree $\ell$. The cyclotomic step has degree $\ell-1$ at all primes unramified in $K$, by total ramification in $`\mathbb Q(\mu_\ell)`$, and we use only degree at least one at the remaining primes. The proportion lost among the split primes is thus

~~~math
               O\left(\frac{N(1+(\ln n)^{0.002})}{Y}\right)=o(1).
~~~

For the small primes use just $\min(1,2D/\varphi(\ell^j))$ in place of (4). The probability of reaching any truncation level is $O(YD X^{-\delta/2})=o(1)$. Summing the bound for each $\ell$ through the first $\lceil\ln(4D)/\ln\ell\rceil+1$ levels and using a geometric series beyond gives

~~~math
                    \mathbb E\ln T\ll Y\ln(2DY)
                                        =o((\ln n)^{1/100}).
~~~

This proves (5) at a proportion tending to one among the split primes. Finally, every kept finite input lifts to the native list by the short-prefix argument, and its integer $k$ is the same at each good reduction by the block rule. When $k\to\infty$ its log measure tends to zero, so the rank argument applies within that orbit.
