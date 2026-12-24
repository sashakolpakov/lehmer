# A slow product in every large list of roots at one base

## Two counts at one multiplier

Let $X=2^n$ and take primes $`X/2<p\le X`$. For $`x\in\mathbb F_p^\times`$ put

~~~math
        S_j(x)=\ln\left|\sum_{i=0}^{j-1}\{0,x^i\}\right|.
~~~

Take a base $b$ of order at least $n$, and any list $`x_i`$ with integer labels $`1\le h_i\le n`$ satisfying

~~~math
 \begin{aligned}
          x_i^{h_i}&=b,
    \\ ((m_i+1)h_i-n) S_{m_i}(b)+(n-m_i h_i)S_{m_i+1}(b)&\le sn,
                  \qquad m_i=\lfloor n/h_i\rfloor .
 \end{aligned}                                                       \tag{1}
~~~

Each $`x_i`$ has order at least $n$ and $`S_n(x_i)\le sn`$ by grouping positions modulo $`h_i`$. The test charges the full product of the row counts before addition. It allows composite labels, repeated labels and arbitrary choices of roots.

Require all $2^k$ products $`\prod_{i\in A}x_i`$ for $`A\subseteq\{1,\ldots,k\}`$ to be distinct. Let $`I^0_n(s)`$ be the $\lceil X/n^2\rceil$-th largest maximum list size over the primes, maximizing over bases as well, with zero allowed and padding by zeros. For $C>0$ let $`P^0_n(s,C)`$ be the analogous size after adding just

~~~math
                       S_n(x_i x_j)>Csn\qquad(i\ne j).                \tag{2}
~~~

Use the [fixed exponent normalization](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#the-count-for-both-tests)

~~~math
   M_*(n)=\frac n{\ln n}U(\ln_3 n),\qquad
   U(y)=\begin{cases}1,&y\le1,\\ yU(\ln y),&y>1,\end{cases}
~~~

where $`\ln_j`$ denotes $j$ iterations. Use the [single-unit count](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#an-experiment-at-the-original-bit-length) $\kappa(s)$ defined below.

**Theorem.** With absolute positive constants $`c_1,c_2`$, at every sufficiently small fixed $s>0$,

~~~math
    c_1\kappa(s)
       \le \liminf_{n\to\infty}\frac{I^0_n(s)}{M_*(n)}
       \le \limsup_{n\to\infty}\frac{I^0_n(s)}{M_*(n)}
       \le c_2\kappa(s).                                             \tag{3}
~~~

For each $\eta>0$ there exists a finite $`C_\eta`$, independent of $s$, such that for every sufficiently small fixed $s>0$,

~~~math
    \boxed{\displaystyle
      \limsup_{n\to\infty}\frac{P^0_n(s,C_\eta)}{M_*(n)}
                                  \le\eta\,\kappa(s).}               \tag{4}
~~~

The upper bounds hold even pointwise outside $o(X/n^2)$ primes at each fixed tolerance. In particular when $\kappa(s)>0$, a list of size at least $`2\eta\kappa(s)M_*(n)`$ at a remaining prime has two distinct indices whose product has at most $`e^{C_\eta sn}`$ binary sums. Disjoint pairs of this kind can be removed until fewer than $`2\eta\kappa(s)M_*(n)`$ entries remain.

**Consequence.** Under failure of uniform exponential binary growth, $\kappa(s)>0$ at every small level. Then for every $C(s)\to\infty$,

~~~math
                \lim_{s\downarrow0}\limsup_{n\to\infty}
                       \frac{P^0_n(s,C(s))}{I^0_n(s)}=0 .            \tag{5}
~~~

Thus it would suffice to obtain any constant lower comparison $`P^0_n(s,s^{-1/2})\ge c I^0_n(s)`$ with **the same** $c>0$ for all small $s$ and arbitrarily large $n$ at each fixed $s$. This comparison is open. At a single fixed level with $\kappa(s)>0$, the [recursive construction](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#realizing-the-construction-in-prime-fields) already gives both counts of order $`M_*(n)`$ for $C=s^{-1/2}$. It satisfies (1) and even the near-maximal tests at every mixed product. Its lower constant for the latter tests depends on $s$.

The common base and the row budget in (1) are used here. For general connected lists the [fixed exponent bounds](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#the-count-for-both-tests) apply. The proof below does not establish their analogue of (5).

## A uniform supply of distinct products

For a nontorsion algebraic unit $\beta$ use the same binary log count in characteristic zero. For $\theta\in(0,1]$, $m=\lfloor1/\theta\rfloor$, use

~~~math
      D_\beta(\theta)=((m+1)\theta-1)S_m(\beta)
                                +(1-m\theta)S_{m+1}(\beta),\qquad
      \kappa(s)=\max_\beta|\{\theta:D_\beta(\theta)\le s\}|.
~~~

If $\kappa(s)=0$, the lower bound of (3) is immediate. Otherwise there is a unit $\beta$ with $`D_\beta(\theta)\le s`$ throughout $(0,\kappa(s)/2]$. Indeed take a maximizer and apply [the estimate for smaller row parameters (4)](the-decrease-of-the-inverse-rank-at-adjacent-scales.md#moving-a-single-admissible-row) to its largest admissible point, which is at least $\kappa(s)$.

Set $T=\kappa(s)n/2$. Take the [recursive denominators (6)–(7)](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#a-recursive-construction-with-large-reduced-denominators) at $T$, with fixed parameters $B=1$, $c=1/2$ and $R=10$. There are $`\gg M_*(T)`$ integers $h\le T$ with dissociated reciprocals, meaning no nontrivial signed sum of the reciprocals is zero. All are squarefree and their prime factors from smallest to largest grow at least by squaring. Consequently for any $Y\ge10$,

~~~math
                    \sum_{\ell\mid h,\ \ell>Y,\ \ell\ {\rm prime}}
                                  \frac1{\ell-1}\le \frac4Y .          \tag{6}
~~~

The constants in the construction are independent of $\beta,s$. We need to retain a fixed fraction after reduction as well.

### Accounting for prime divisors of the group order

Choose a fixed large $Y\ge100$ containing below it every prime ramified in the normal closure of $\mathbb Q(\beta)$. Let $Q$ be the product of the primes through $Y$. Take $F$ to be the splitting field obtained by adjoining to that closure all $Q$-th roots of all conjugates of $\beta$. It is unramified at every prime $\ell>Y$. Indeed each binomial has unit constant term and discriminant a unit away from $Q$, and unramified local extensions stay unramified under compositum.

Use primes splitting completely in $F$. For a fixed Galois field $E$ the number of such primes in the interval is asymptotic to $X/(2[E:\mathbb Q]\ln X)$ by the [prime ideal theorem used in the original construction](slow-generators-with-fast-products-throughout-a-multiplicative-box.md#choosing-the-generators), since apart from ramification the degree-one primes occur in complete fibers. For each fixed prime $\ell>Y$ the fraction in this family with $\ell\mid p-1$ therefore tends to $1/(\ell-1)$. In fact the corresponding primes split completely in $`F(\mu_\ell)`$, and the cyclotomic field is totally ramified at $\ell$, so its intersection with $F$ is trivial. Total ramification also follows from Eisenstein applied to $`\Phi_\ell(1+T)`$.

Fix a second cutoff $`Y_1>Y`$ large enough in terms of $F$. For every $h$ omit primes with some $\ell\mid h$ above $Y$ dividing $p-1$. In $`Y<\ell\le Y_1`$ the omitted fraction is at most $8/Y$ for large $n$, by the preceding finite set of asymptotics and (6). Above $`Y_1`$ it is $`O_F(1/Y_1)`$ by [Brun–Titchmarsh](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1024.pdf#page=6) and (6), since $\ell\le n$. In particular the total is below $1/4$ for a suitable $`Y_1`$. Averaging retains at least half the denominators at $`\gg_F X/n`$ primes. For each retained $h$ one may solve $`x_h^h=\bar\beta`$ in the prime field. Indeed the small-prime part divides $Q$ and the remaining part is coprime to $p-1$.

The orders are at least $n$ outside polynomially many primes by the norms of $\beta^j-1$, $`1\le j<n`$. The graph is complete and grouping positions modulo $h$ gives $`S_n(x_h)\le nD_\beta(h/n)\le sn`$. Put $`V=\mathop{\rm lcm}_{h} h`$ on the full list before omissions. Each nonzero signed vector gives a nonzero integer $`b=\sum_h c_h V/h`$. A product coincidence forces $\bar\beta^b=1$. Here $\ln V\le(1+o(1))T$ by the prime number theorem and the number of signed vectors is $\exp(o(n))$ by [the rational upper bound (5)](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#dissociated-rational-numbers). Since $`|b|\le nV`$, excluding the prime divisors of the nonzero norms costs at most $\exp(T+o(n))=o(X/n)$ primes. This proves the lower bound of (3) since $`M_*(T)\sim\kappa(s)M_*(n)/2`$ at fixed $s$.

## Small quotients in dissociated reciprocal sets

Let $D\ge1$ be an integer. For a real $T\ge1$ let $`H_D(T)`$ be the largest size of a collection of dissociated reciprocals $1/h$, $1\le h\le T$, with no two distinct denominators in a ratio $a/b$ for $1\le a,b\le D$. Then

~~~math
             \lim_{D\to\infty}\limsup_{T\to\infty}
                        H_D(T)/M_*(T)=0 .                           \tag{7}
~~~

The point is that a bound on small quotients passes to every depth of the recursion.

Indeed the [weighted reciprocal proof of (5)](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#dissociated-rational-numbers) gives

~~~math
       H_D(T)\le C\frac T{\ln T}
                   +\sum_{T/\ln T\lt q\le T}H_D(T/q)
~~~

with an absolute $C$ and primes $q$. Denominators with no prime factor above $T/\ln T$ are handled by the common denominator estimate there. Dividing all denominators sharing a large prime by that prime preserves both dissociation and the forbidden ratios.

Given $\rho>0$, choose a sufficiently large fixed $`T_0`$ with $`\rho M_*(T)\ge1`$ for $`T\ge T_0`$. For $`T/q<T_0`$ use $`H_D(T/q)\le T_0`$, giving a total including the first term at most $`C_{T_0}T/\ln T`$. By the [first recursion comparison (3)](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#a-comparison-for-the-recursion) choose $`T_1>T_0`$ so that at every $`T>T_1`$,

~~~math
    \rho\left(M_*(T)-\sum_{T/\ln T\lt q\le T/T_0} M_*(T/q)\right)
                                  \ge C_{T_0}T/\ln T .
~~~

For $`D\ge T_1`$ the count is one on $`[T_0,T_1]`$. Induction on $\lfloor T\rfloor$ gives $`H_D(T)\le\rho M_*(T)`$ for all $`T\ge T_0`$. This proves (7) with a useful uniform version. For $D=1$ we use the earlier absolute bound $`H_1(T)\ll M_*(T)`$ at large $T$.

## Recovering the small quotients from products

Fix $s$ and $\epsilon>0$. For every sufficiently large $n$, each label in (1) satisfies

~~~math
                    h_i\le T=(2\kappa(s)+\epsilon)n .                 \tag{8}
~~~

Indeed for $`h_i\ge\epsilon n`$ the row at $b$ of length $`m_i`$ has a binary collision, since $`S_{m_i}(b)\le sn/h_i\le2s m_i`$. Thus $b$ is a root modulo $p$ of a nonzero signed word from a fixed finite list. As in the [transfer of short rows](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#transferring-short-rows-and-long-readings), the order excludes cyclotomic factors for large $n$ and reduction of the corresponding unit $\beta$ preserves every row count through $\lfloor1/\epsilon\rfloor+1$, by excluding finitely many nonzero resultants. Condition (1) gives $`D_\beta(h_i/n)\le s`$. The [largest admissible parameter bound](the-decrease-of-the-inverse-rank-at-adjacent-scales.md#a-bound-for-two-consecutive-decreases) yields $`h_i/n\le2\kappa(s)`$ for small $s$. If $\kappa(s)=0$ there is no admissible positive parameter by the strict measure bound for a nonempty sublevel set.

Now suppose $`h_i=g a`$, $`h_j=g b'`$ with $1\le a,b'\le D$. Set $r=gab'$. At the original prime,

~~~math
               (x_i x_j)^r=b^{a+b'} .
~~~

For $n$ large and $s$ small enough in terms of $D$ we have $r\le n$ by (8), choosing $\epsilon$ small as well. Hence, writing $`m=m_i`$, subadditivity of $`S_j(b)`$ gives

~~~math
 \begin{aligned}
   S_n(x_i x_j)
    &\le r S_{\lceil n/r\rceil}(b^{a+b'})
     \le r S_{(a+b')\lceil n/r\rceil}(b)
    \\ &\le\left(r+\frac{(a+b')(n+r)}{m}\right)S_m(b)
     \le 9D h_i S_m(b)\le9Dsn.
 \end{aligned} \tag{9}
~~~

Here $`r\le D h_i`$, $`m\ge n/(2h_i)`$, and both coefficients in (1) are nonnegative and sum to $`h_i`$. The second inequality restricts a binary reading to positions in a progression. Thus condition (2) with $C=9D$ rules out every such pair, regardless of the choice of roots.

### The finite group count

It remains to estimate the number of labels. Assume $T\le n$ by taking $s,\epsilon$ small. The following argument is at fixed $T/n>0$. Write $L=\ln T$.

Labels supported on primes at most $T/L$ contribute $O(T/L)$ entries. Their least common multiple $A$ has $\ln A=O(T/L)$ by the prime number theorem for the first powers and $O(\sqrt T\ln T)$ for further powers. For a sublist of size $k'$ supported there, raising its $2^{k'}$ distinct products to $A$ gives powers of $b$ with exponents between zero and $k'A$. Since the powering map has fibers of size at most $A$,

~~~math
                     2^{k'}\le A(1+k'A).
~~~

This proves the bound even for repeated labels.

Each other label is $q h$ with a unique prime $q>T/L$ and $h\le L$. For a fixed such $q$ the same argument with $`A=q\,\mathop{\rm lcm}(1,\ldots,\lfloor L\rfloor)`$ bounds the group size by $O(L)$. Outside $o(X/n^2)$ primes fewer than $\lceil n^{1/4}\rceil$ such $q$ divide $p-1$, by the [count of multiples](the-buchstab-factor-in-counting-slow-multipliers.md#the-square-root-and-all-mixed-products). Discard their groups at total cost $o(T/L)$.

In each remaining group consider signed relations $`\sum_i c_i/h_i'=0`$ on the inner labels $`h_i'=h_i/q`$. By the common-base identity in (1) the corresponding signed product raised to $`qA_0`$ is one, where $`A_0=\mathop{\rm lcm}(1,\ldots,\lfloor L\rfloor)`$. Its order divides $`A_0`$ since $q\nmid p-1$. Take a maximal collection of disjointly supported nonzero such relations over all groups, each relation inside one group. With $j$ relations, choosing the positive or negative part of each gives $2^j$ distinct products whose ratios have order dividing $`A_0`$. Thus $`2^j\le A_0`$ and removing all their supports costs $O(L^2)$ entries. All remaining groups have dissociated reciprocals.

For (3) bound the remaining count by $`\sum_{T/L<q\le T} H_1(T/q)\ll M_*(T)`$ using the first recursion comparison and bounding the terms below $`T_0`$ separately. For (4) take $D$ as in (7) for $\rho>0$. Within each group (9) excludes all ratios there since dividing by $q$ preserves ratios. The remaining count is at most

~~~math
   \sum_{T/L\lt q\le T} H_D(T/q)
                      \le \rho M_*(T)+O_\rho(T/L).
~~~

Divide by $`M_*(n)`$, use $`M_*(T)/M_*(n)\to 2\kappa(s)+\epsilon`$ and let $\epsilon\downarrow0$. The error $`O_\rho(T/L)`$ vanishes after normalization because $`U(\ln_3 n)\to\infty`$. Taking $`2\rho<\eta`$ proves (4).
