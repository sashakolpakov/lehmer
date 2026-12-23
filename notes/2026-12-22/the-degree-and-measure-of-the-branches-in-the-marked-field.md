# The degree and measure of the branches in the marked field

Let $\gamma$ be a nontorsion algebraic unit with minimal polynomial $P$ of exponent gcd one. Put $K=\mathbb Q(\gamma)$, $d=[K:\mathbb Q]$, $H=\ln M(P)$ and $`e_a=[K:\mathbb Q(\gamma^a)]`$ for positive integers $a$. For a monic integral multiple $G$ of $P$ with unit constant term define

~~~math
    Y(G)=\min\left\{\frac{\deg G}{d},\frac{\ln M(G)}{H}\right\}.
~~~

Both ratios are at least one. The measure here is that of the **marked unit itself**. The bound can be used even if there is a unit of much smaller measure in the same field having a positive power in common with $\gamma$.

Use the [polynomial assumptions (2)](branching-unless-the-prime-degree-loss-is-nearly-full.md#polynomial-statement) with $N$ shifts, $t\to0$, $X=Nt$, $\ell=\ln(1/t)$, $D=\deg G$, $Q=t^{-1/4}$. In particular the capped cost of $G$ at width $N$ exceeds the minimum among its divisors containing $P$ by $O(D)$. Fix a sufficiently small constant $`c_*>0`$. There are constants $\delta,c>0$ such that if

~~~math
          \#\{q\in[Q,4Q]\text{ prime}:e_q\lt q^{19/20}\}
                         \ge c_*Q/\ln Q ,
~~~

then for sufficiently small $t$,

~~~math
 \boxed{\displaystyle
          D\ell>t^\delta X\quad\Longrightarrow\quad
           \ln Y(G)\ge c\, t^{-\delta}\ell .}                        \tag{1}
~~~

One can count just the distinct irreducible factors with some root $z$ satisfying $z^a=\gamma^b$ for positive integers $a,b$, without multiplicities, in the two numerators defining $Y(G)$ on the right of (1).

In the [prime-field experiment](branching-over-disjoint-lists-of-prime-strides.md#two-logarithms-in-the-number-of-related-factors), write $S$ for the log number of ordinary sums, $R$ for the largest size of a set of positions with distinct subset sums, $`G_0`$ for the short-prefix polynomial after removing the substitution, and $`h_0`$ for its number of distinct related factors. Put

~~~math
      \mathcal T=\{q\text{ prime}: e_q\ge q^{19/20}\},\qquad
                    U=\min\{h_0,Y(G_0)\}.
~~~

Then under the same short-prefix conditions

~~~math
 \boxed{\displaystyle
              S\ll R\ln\big(2+|\mathcal T|+\ln(2+U)\big).}           \tag{2}
~~~

Indeed use [the summation over regular widths](branching-over-disjoint-lists-of-prime-strides.md#summation-at-the-original-multiplier). Every later polynomial divides $`G_0`$ and both numerators decrease weakly on passing to a divisor. For $`|\mathcal T|+\ln(2+U)\le t^{-\delta}`$, reducing $\delta$ if necessary, the prime count holds and either (1) or the [factor count (3)](branching-unless-the-prime-degree-loss-is-nearly-full.md#polynomial-statement) gives the required degree bound. Thus a bounded value of either ratio suffices for $S\ll R$ when $`|\mathcal T|`$ is bounded. We do not obtain such a bound in general.

## Degree losses on an adaptive product

Use the [prime selection and the two kinds of steps](branching-unless-the-prime-degree-loss-is-nearly-full.md#choosing-the-primes-and-the-kind-of-path) with $\rho=1/400$ and $b=\lceil 2t^{-\delta}\rceil$. Assume $D\ell>t^\delta X$. The argument constructing the steps does not use a bound on the number of factors. Each step replaces the polynomial $F$ by a divisor $F'$ containing $P$ with the [cost estimate (11)](branching-unless-the-prime-degree-loss-is-nearly-full.md#a-list-of-small-fibres). Thus the intermediate degree is at least $D/2$ and the slack is $o(D\ell)$ through $2b$ steps, as proved there.

Use the same dyadic interval $[Q',2Q')\subseteq[Q,4Q]$, and retain primes for which the part of $q-1$ supported on primes at most $Q^\lambda$ is at most $Q^{1/100}$. Here $\lambda>0$ is the small constant chosen in that proof and $`\delta<\lambda/8`$. At each step one distinguished prime $q$ is chosen. We may require the parts of all the distinguished $q-1$ supported above $Q^\lambda$ to be pairwise coprime. In fact in the large-fibre phase this is already imposed. If the procedure switches to small fibres, there are $\gg Q/\ln Q$ available primes with small fibres at the switch and their fibres stay small on passing to divisors. Pick each new list of $m=\lfloor t^{-0.16}\rfloor$ of them **after** selecting the preceding distinguished primes. Omit all primes used in earlier lists and every prime whose predecessor shares a prime factor $l>Q^\lambda$ with the predecessor of an earlier distinguished prime. The total cost through all steps is

~~~math
                  O_\lambda(bm+b Q^{1-\lambda})=o(Q/\ln Q).
~~~

Indeed each distinguished predecessor has $`O_\lambda(1)`$ such prime divisors and a fixed one excludes $O(Q^{1-\lambda})$ integers. The test is required only against previous distinguished primes. It places no pairwise condition within a list.

For any product $B$ of a subset of the distinguished primes we have

~~~math
                   e_B\le\prod_{q\mid B} Q^{1/100} e_q .             \tag{3}
~~~

To verify it, let $E=\mathbb Q(\gamma^B)$. By [cyclotomic containment (1)](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md#proof-of-the-containment), $`\gamma\in E(\mu_B)`$. This extension has degree dividing $`\prod_{q\mid B}(q-1)`$, coprime to $B$ by the dyadic interval. Taking the relative norm of $\gamma$ and using Bézout gives $`\gamma=\beta\prod_{q\mid B}\eta_q`$, with $\beta\in E$ and $`\eta_q^q=1`$. Its orbit over $E$ has size at most the product of the sizes of the orbits of the $`\eta_q`$. In the abelian group $`\mathop{\mathrm{Gal}}(E(\mu_B)/E)`$ the projection to the $`q`$th cyclotomic coordinate has small-prime part of size at most $Q^{1/100}$. Its remaining part is realized by a subgroup acting only at $q$, since none of the larger primes dividing $q-1$ divide any other predecessor in this product. Such a subgroup fixes $\gamma^q$ and its action on $`\eta_q`$ is determined by its action on $\gamma$. It gives at most $`e_q`$ images. This proves (3), including when some $`\eta_q=1`$.

## Large fibres

If $b$ large steps are completed, follow them backwards from $\gamma$. At the step with distinguished prime $q$, every current root $z$ has at least $Q t^{3\rho}$ choices of a root $y$ of the preceding polynomial with $y^q=z^q$. Thus choices multiply without identification of distinct terminal roots, since the prime coordinates of the ratio to $\gamma$ change only at their own step. Let $B$ be the product of these primes. There are at least $(Q t^{3\rho})^b$ roots of $G$ above $\gamma^B$ under the $`B`$th power map. Applying field embeddings gives at least as many above each of the $`d/e_B`$ distinct conjugates of $\gamma^B$. These fibres are disjoint.

All these roots have absolute logarithmic height $H/d$. Each irreducible factor containing one consists entirely of roots of this height. Hence both ratios, even restricted to the indicated distinct factors, are bounded below by

~~~math
       \frac{(Q t^{3\rho})^b}{e_B}
       \ \ge\ \left(\frac{Q^{0.97}}{4Q^{0.96}}\right)^b
~~~

by (3) and $q\le4Q$. This proves (1) in this case.

## Changes of prime and radicals in the original field

Otherwise follow just the last $b$ steps, all of the small-list kind, backwards from $\gamma$. At a step with distinguished prime $q$ and current root $z$, the [small-list construction (10)–(11)](branching-unless-the-prime-degree-loss-is-nearly-full.md#a-list-of-small-fibres) gives at least $t^{-0.02}$ pairs $(r,y)$ with $y^r=z^q$. Each $r$ contributes fewer than $t^{-3\rho}$ pairs, and the roots $y$ here belong to the corresponding integral input polynomial $`F_r`$. Keep one pair for each of $\lfloor t^{-0.01}\rfloor$ distinct $r\ne q$, possible since $0.02-3\rho>0.01$. In this phase $`e_q<t^{-\rho}`$ because all conjugates over $\mathbb Q(\gamma^q)$ occur in the marked fibre.

Let $A$ be the product of the chosen $r$ along a path, and $B$ the product of the distinguished primes, independent of the path. The terminal root $y$ satisfies $y^A=\gamma^B$, and $\gcd(A,B)=1$. Different paths give different $A$, by disjointness of the lists. Thus the terminal roots have distinct positive heights $(B/A)H/d$, so they use distinct irreducible factors. Each has degree at least $`d/e_B`$ since its field contains $\gamma^B$. As $B/A\ge2^{-b}$, the two ratios in (1) are at least

~~~math
       \frac{\lfloor t^{-0.01}\rfloor^b}{2^b e_B}
              \ge \left(\frac{t^{-0.005}}4\right)^b
~~~

by (3) and $Q^{1/100}t^{-\rho}=t^{-0.005}$. This proves (1).

In fact **$`\gamma`$ has an $`A`$th root in $K$** on every such path. For the induction suppose that at a node $z$ the previous products were $`A_0,B_0`$ and $`z\in K(\mu_{A_0})`$. This holds at the start with $`A_0=B_0=1`$. In the next pair $y^r=z^q$ the degree of $y$ over $\mathbb Q(z^q)$ is less than $r$, since its conjugates are among the fewer than $t^{-3\rho}$ preimages in $`F_r`$. The norm and Bézout give an $`r`$th root of $z^q$ in $\mathbb Q(z^q)$. Since $`z^{A_0}=\gamma^{B_0}`$ and $`r\nmid q B_0`$, this gives an $`r`$th root of $\gamma$ in $`K(\mu_{A_0})`$. The degree over $K$ divides $`\varphi(A_0)`$, which is coprime to $r$ by the same dyadic interval. Taking the norm down to $K$ gives an $`r`$th root of $\gamma$ there. Combining coprime radicals by Bézout gives the $`(rA_0)`$th root in $K$, and $`y^{rA_0}=\gamma^{qB_0}`$ puts $y$ in $`K(\mu_{rA_0})`$, closing the induction.

Taking the least common multiple of all path denominators also gives a radical of $\gamma$ in $K$. It contains at least $b\lfloor t^{-0.01}\rfloor$ distinct prime factors, by looking at one node in each list. Its root generates $K$, since a power of that root is $\gamma$. Its log Mahler measure is therefore $H$ divided by that least common multiple. The degree and measure amplification in (1) used the actual terminal factors before taking this common root.
