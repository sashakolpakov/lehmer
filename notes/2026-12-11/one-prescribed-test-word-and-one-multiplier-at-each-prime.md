# One prescribed test word and one multiplier at each prime

There is a finite-group test for Lehmer with **one specified multiplier and one specified ternary word per prime**. Both the signs and the occupied sites are fixed by the rule. Its nontrivial input at each prime is a template of length at most $`s(n)`$, for any preassigned $`s(n)\to\infty`$, where $`n=\lfloor\log_2p\rfloor`$. The rule enumerates integer polynomials, so the simplicity is in the number of tests per prime. The collection of templates across all primes is unbounded.

Here is a version also controlling the shape of the word on the original $`n`$ sites. Prescribe $`r(n)\to\infty`$. If a span cap $`f(n)\to\infty`$ is wanted as well, assume $`r(n)f(n)/n\to\infty`$. The word has at most $`r(n)`$ changes between the three symbols minus, zero and plus, for all sufficiently large $`n`$. The following two assertions are equivalent.

* Lehmer's conjecture holds.
* For some $`h_0>0`$ and a density-one set of primes, no sufficiently large prime in that set has an eligible prescribed multiplier $`y`$ with both $`h<h_0`$ and $`Z_{\rm loc}(U_p;y)\ge (1/(22h))^n`$. Here $`h=n^{-1}\ln|S_n(y)|`$, eligibility includes order greater than $`p^{1/3}`$, and the exactly computable count $`Z_{\rm loc}`$ is defined below.

Under failure, the witnesses for the second assertion occupy $`(1-O(h))n`$ sites, their counted parts have span at most $`f(n)`$ if requested, and the whole power list can be required to have no signed return of size at most any prescribed finite stage bound. At each sufficiently small stage the witnesses occur on a set of positive relative natural prime density. Neither the stages' densities nor the onset in the prime are uniform.

## Prescribing the polynomial and its root

Enumerate all pairs $`(V_j,P_j)`$ of a nonzero ternary template and a monic irreducible integer unit polynomial dividing it, with $`j\ge1`$. One may restrict to noncyclotomic $`P_j`$. Let $`T_j`$ be the physical length of the template, allowing zero end positions. For example order pairs first by template length and then lexicographically, listing the finite set of eligible factors in coefficient order. For an odd prime let $`k`$ be the exponent of two in $`p-1`$, and use $`j=1+\nu_2(k)`$. Every fixed index $`j`$ occurs at arbitrarily large values of $`k`$.

Independently of the selected template, choose a prime stride $`b=b(n)\to\infty`$ with $`b=o(n)`$, $`b\ge2n/r(n)`$ eventually, and $`b=o(f(n))`$ if imposed. One construction takes the least prime at least $`\sqrt{AM}`$, rounded up, where $`A=\max(1,2n/r(n))`$ and $`M=\min(n,f(n))`$ or $`M=n`$ without a cap. Then $`A=o(M)`$, and Bertrand's postulate gives all three properties. Use an inactive test if $`T_j>s(n)`$, $`T_j b>n`$, $`b\mid p-1`$, or $`P_j`$ has no nonzero root modulo $`p`$. Otherwise take the least positive representative $`z`$ of a nonzero root of $`P_j`$ modulo $`p`$. There is a unique $`y`$ with $`y^b=z`$ in the multiplicative group. This $`y`$ is the prescribed multiplier. Test it only if its order exceeds $`p^{1/3}`$.

For $`T=T_j`$ and $`t=\lfloor n/(Tb)\rfloor`$ use the coefficient word of

```math
 U_p(X)=(1+X+\cdots+X^{b-1}) V_j(X^b)
                  \sum_{e=0}^{t-1}X^{eTb},
```

padded by zeros to width $`n`$. Its $`tT`$ consecutive blocks of length $`b`$ each have one constant symbol. There are at most $`tT\le n/b`$ changes counting a final zero tail. Within each size-$`Tb`$ tile, split the sites into their $`b`$ residue classes modulo $`b`$. In each class the signed power list is a scalar multiple of the chosen template read at $`z`$. Count only partitions whose parts stay in one of these classes inside one tile. Calling the template's ordinary primitive partition count $`Z(V_j;z)`$, this gives the exact formula

```math
                  Z_{\rm loc}(U_p;y)=Z(V_j;z)^{bt}.
```

Primitivity of an individual part is decided by its own subsums. Consequently every counted partition is primitive also in the full word, where unions of different tiles or classes can admit other partitions. Each counted part lies in an interval of length at most $`Tb`$.

Even without designating $`P_j`$ and its least root, there are at most $`T_j-1`$ high-order candidates that can make this full word vanish when $`b\nmid p-1`$. For all sufficiently large primes an eligible order exceeds $`n`$. The two geometric factors cannot vanish there, since their numerators would force that order to divide $`b`$ or $`tTb\le n`$. The remaining equation is $`V_j(y^b)=0`$, and the power map is a permutation. The prescribed-root version uses only one of these candidates.

## Why the scheduling still sees a counterexample

Under failure take a good fixed source $`\alpha`$ and a finite native template $`V`$ from the [constant-factor partition bound](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md). Put $`P=P_\alpha`$. The pair has a fixed index $`j`$. The chosen native widths can give a strict margin over $`1/22`$ for the product of the limiting binary rate and the per-site partition base. They can also meet the minimum relation and occupancy conditions at the stage.

Let $`F`$ be the normal closure of the field of $`\alpha`$. In the cyclotomic tower $`E_k=\mathbb Q(\zeta_{2^k})`$, the fields $`F\cap E_k`$ eventually stabilize, being an increasing chain of subfields of the finite-degree field $`F`$. Thus $`[FE_{k+1}:FE_k]=2`$ for all sufficiently large $`k`$. Choose one such $`k`$ with $`1+\nu_2(k)=j`$. The nonidentity automorphism of $`FE_{k+1}`$ over $`FE_k`$ fixes $`F`$, fixes the $`2^k`$-th roots of unity, and acts nontrivially on the $`2^{k+1}`$-th roots. These three restrictions hold for its entire conjugacy class, as $`F`$ is normal and the cyclotomic quotient is abelian. Chebotarev gives a positive-density set of primes splitting completely in $`F`$ and satisfying $`\nu_2(p-1)=k`$. In particular the template choice and the split-prime condition occur together. [Chebotarev density theorem](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=2)

Delete the density-zero sets from the [varying-radical transfer](primitive-partitions-with-the-signs-fixed-by-one-normal-binary-sequence.md#arbitrarily-few-changes-of-sign-at-logarithmic-prime-width), including $`p\equiv1\pmod{b(n)}`$. At fixed source the relative degree of $`\theta_b^b=\alpha`$ is eventually $`b`$, and all binary equality partitions in its logarithmic window persist at every reducing root after this deletion. The norm sieve also makes every reducing root of $`P`$ have order greater than $`p^{1/3}`$. It therefore works for the stated least root, its unique $`b`$-th root has the same order, and $`h`$ tends to the limiting binary rate of $`\alpha`$. All signed returns through the original $`n`$ sites lift and split over the native residue classes. In particular the prescribed exclusions survive.

At this stage $`V_j=V`$ and $`T`$ are fixed, so the template guard eventually passes, $`Tb=o(n)`$, and $`bt/n\to1/T`$. The population fraction tends to the template population fraction. Every template partition survives at $`z`$, so the formula for $`Z_{\rm loc}`$ and the strict margin yield the threshold at all sufficiently large retained primes. Likewise $`Tb\le f(n)`$ eventually when the cap is imposed. This proves the consequences of failure. Conversely the [published finite cyclic criterion](https://arxiv.org/abs/1810.13363) under Lehmer gives a positive lower bound for $`h`$ at all eligible multipliers on a density-one prime set, which directly implies the stated test. The uniform estimate on the prescribed roots remains open.

If one wants the polynomial itself to depend only on the integer width $`n`$, replace the rule for $`j`$ by $`1+\nu_2(n)`$. The polynomial then agrees for every active prime of that width, regardless of the root or its order. For a fixed template index $`j`$ the chosen widths have gaps $`2^j`$. In every sufficiently large selected dyad a fixed positive proportion of the primes are faithful high-order split primes, as above without any fixed cyclotomic condition. Up to any large $`X`$ there is a completed selected dyad whose upper endpoint is at least a fixed positive fraction of $`X`$, depending only on $`j`$. The set of witnesses therefore has positive **lower** relative prime density at that stage. This still contradicts a density-one upper estimate. The prime-dependent scheduling above gives positive natural density.
