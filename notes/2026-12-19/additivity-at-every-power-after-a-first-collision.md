# Additivity at every power after a first collision

A single fixed first collision forces the log counts at **all distinct fixed powers** to add, with error small relative to the two-block loss. It also forces almost all primes in a precise finite-list sense to reproduce the full excess, and a proper divisor of the colliding exponent to lose the whole excess.

## Statement

Use [the power fiber notation and estimates](the-size-of-a-power-fiber-at-arbitrary-exponents.md#the-arithmetic-bound) at ordinary binary minima in width $n=2^j$, with log count $S$, rate $s=S/n$, two-block loss $b$, nontorsion polynomial $P$ of degree $D$, log measure $H=\ln M(P)$ and excess $X=S-nH$. Suppose $s,b\to0$ and there is a fixed first collision $q$. Thus raising the distinct roots of $P$ to the $q$-th power fails to be injective and every proper divisor acts injectively. Write $p$ for the least prime divisor of $q$ and $L=q/p$. We have $p=2$ or $3$, $L>1$ and the common fiber size at $q$ is $p$.

Let $G_v$ be the polynomial of powered roots with maximum multiplicity in each fiber. Write $r(v)$ for the common size of a nonempty fiber and $e_v=E_{G_v}(n)$ for log shift volume at $n$ shifts minus $n\ln M(G_v)$. At each fixed power nonempty fibers have equal size and multiplicities agree within each fiber for all sufficiently late indices, by the cited theorem since $X/S\to0$. Put $k_v=v/r(v)$.

For a fixed finite nonempty set $I$ of positive exponents let $V_m(I)$ be the log number of different tuples of readings of the same $m$ bits at the multipliers $x^v$ for $v\in I$ in the chosen prime cycle. The following formulas apply for $m\le n$ with $m/n$ bounded below and $(m-1)\max I<n$. They also apply at $m=n$ on the [nonexceptional indices for simultaneous strides](the-loss-at-many-strides-of-the-same-minimizing-word.md#a-polynomial-valid-over-the-whole-range-of-widths).

**Theorem.** Uniformly over the subsets of any fixed list,

~~~math
 \boxed{\begin{aligned}
   V_m(I)&=mH\sum_{v\in I} k_v+\sum_{v\in I}e_v+o(X)
                       =\sum_{v\in I}V_m(\{v\})+o(X),
   \\ e_1&=X+o(X),\qquad
        e_v=o(X)\quad\text{if }L\mid v .
 \end{aligned}}                                                      \tag{1}
~~~

For every fixed $v$ coprime to $q$,

~~~math
                 k_v=v,\qquad e_v=X+o(X).                              \tag{2}
~~~

For a fixed list $I$ of such exponents the joint excess in (1) equals $|I|X+o(X)$. In particular, revealing other fixed powers does not reduce the contribution of any of these exponents at scale $X$.

## A polynomial of negligible excess

Use [the contraction theorem (15)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#excluding-first-collisions-at-every-fixed-exponent-with-least-prime-at-least-five), giving $e_q=o(X)$ and $U(P)=o(X)$ for the radial term. The [full excess identity (9)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#the-entire-shift-excess-after-removing-the-cyclotomic-factors) yields $e_1=X+o(X)$.

In a $q$-fiber the $p$ distinct points have distinct $L$-th powers, by minimality of $q$. These powers exhaust the $p$-th roots of the common $q$-th power. Multiplicities agree. Hence

~~~math
                         G_L(T)=G_q(T^p).
~~~

Splitting shifts by residue classes gives $e_L\le p e_q=o(X)$ by monotonicity of excess. For any fixed multiple $v$ of $L$ we have $e_v=o(X)$ as well. Indeed the polynomial counting **summed** multiplicities on raising the roots of $G_L$ to $v/L$ is $G_v^{r(v)}$ by injectivity at $L$. Apply the [power and product rules (10)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#a-scalar-product-for-the-excess) and the bounded norm of the fixed pushforward. All $G_i$ in a fixed list have degree $o(X)$, bounded log measure and excess $O(X)$ by the same estimates.

Write $w_A$ for the angular vector of a polynomial $A$ in those rules. We use $`2E_A(n)=\|w_A\|^2+o(X)`$, additivity under products up to $o(\sqrt X)$ in norm, and the nonpositive upper bound $o(X)$ on the scalar product of coprime integral polynomials.

For each fixed $i$ define

~~~math
                 U_i=G_{iL}(T^L),\qquad D_i=U_i/G_i.
~~~

The powers $iL$ are multiples of $L$, so $E_{U_i}(n)\le L e_{iL}=o(X)$. The inclusion $G_i\mid U_i$ follows by taking maximum multiplicities. Thus $D_i$ is integral and its excess is $O(X)$ by the [signed combination estimate (6)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations). In particular

~~~math
                        w_{D_i}=-w_{G_i}+o(\sqrt X).
~~~

For any integral polynomial $A$ in the same size range coprime to $U_i$, pairing first with $G_i$ and then with $D_i$ gives

~~~math
                      \langle w_{G_i},w_A\rangle=o(X).                \tag{3}
~~~

This applies to $A=G_j$ whenever $j\ne i$ is fixed. A common root with $U_i$ would give a common root of $G_{jL},G_{iL}$, impossible by [coprimality at distinct powers](one-representative-per-power-fiber-at-a-binary-minimum.md#comparing-two-powers). Consequently $E_{\prod_{i\in I}G_i}(n)=\sum_{i\in I}e_i+o(X)$. Apply [the joint count formula (14)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#computing-the-projected-volume-and-the-joint-excess) with $U(P)=o(X)$ to prove (1).

This also gives $`\ln|\mathop{\mathrm{Res}}(G_i,G_j)|=o(X)`$ for distinct fixed indices. Indeed retain the resultant in the proof of the nonpositive scalar product bound (12) of the same note. The degree and width errors are $o(X)$ and (3) gives equality to that precision.

## Keeping the full excess at many powers

We first prove that (2) holds for every fixed $v$ coprime to $L$ such that raising to the $vL$-th power is injective on the roots of $P$. The monic integral polynomial $G_v(T^v)/P$ is then coprime to $U_1=G_L(T^L)$. In fact a common root would have the form $\xi z=\eta z'$ with $z,z'$ roots of $P$ and $\xi^v=\eta^L=1$. Injectivity gives $z=z'$, and coprimality gives $\xi=\eta=1$. But $G_v(T^v)$ has exactly the multiplicity of $P$ at such a root, so division removes it.

Use (3) with this quotient, which again has excess $O(X)$ by the signed combination estimate. If $\pi_v$ is the angular pushforward, the substitution rule uses its adjoint $`\pi_v^*`$. Since powering is injective,

~~~math
 \begin{aligned}
    2e_v &= \|\pi_v w_P\|^2+o(X)
         =\langle w_P,w_{G_v(T^v)}\rangle+o(X)
         \\ &=\|w_P\|^2+o(X)=2X+o(X).
 \end{aligned}
~~~

For $v$ coprime to $q$, the product $vL$ lacks the full $p$-part of $q$. By [uniqueness of the first collision](uniqueness-of-the-first-colliding-exponent.md#statement) applied through $\max(q,vL)$, it must act injectively. This proves (2).

## A positive divisor formula

The following calculation applies also **without** a first collision. Keep the hypothesis $s,b\to0$ and take any fixed $N$ for which the $N$-th power is injective on the distinct roots of $P$ throughout the sequence. There are nonnegative numbers $\lambda_d$ for $d>1$ dividing $N$, depending on the index, such that $`\sum_{d\mid N,\,d>1}\lambda_d\le1`$ and, simultaneously for all $v\mid N$,

~~~math
      \boxed{\displaystyle
      \frac{e_v}{e_1}=1-\sum_{\substack{d\mid v\\d>1}}\lambda_d+o(1).}    \tag{4}
~~~

Here $e_1\gg X$ by the [recurrence count estimate (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) applied to $P$, since its remainder reading determines the minimizing reading and $D=\deg P=o(X)$. In detail that estimate gives $S\le nH+O(E_P(n)+D)$.

To prove (4), define

~~~math
         A_v=G_v(T^v),\qquad
         C_d=\prod_{\zeta\ \text{of order }d}
                         \zeta^D P(T/\zeta).
~~~

Each $C_d$ is monic and integral by Galois invariance. The rotations in $A_N$ are pairwise coprime by injectivity. Thus $C_1=P$ and $A_v=\prod_{d\mid v}C_d$. All the required degrees are $o(X)$ and the log measures bounded. The excesses of the $A_v$ are $O_N(X)$ by the power and substitution rules, and those of the $C_d$ are $O_N(X)$ by the signed combination estimate, recursively dividing out the proper divisors. By the product and adjoint formulas,

~~~math
       2e_v=\langle w_P,w_{A_v}\rangle+o(X)
                 =2e_1+\sum_{\substack{d\mid v\\d>1}}
                          \langle w_P,w_{C_d}\rangle+o(X).
~~~

Every summand in the last sum is at most $o(X)$ by coprimality. Take $\lambda_d=\max(0,-\langle w_P,w_{C_d}\rangle/(2e_1))$. Using $v=N$ shows the total is at most $1+o(1)$, so rescale to one if necessary. This proves (4).

When a first collision $q$ is present and $N$ is any fixed multiple of $L$ acting injectively, $e_L=o(X)$ and $e_1=X+o(X)$. Therefore all but $o(1)$ of the mass in (4) lies on divisors of $L$. In particular

~~~math
                  e_v=e_{\gcd(v,L)}+o(X)\qquad(v\mid N).              \tag{5}
~~~

For example, if $L$ is prime, each of these powers contributes either the whole excess or zero at leading order.

## A Dirichlet series for losses measured entirely in the prime cycle

Here we again assume just $s,b\to0$ at ordinary minima. At each fixed stride $v$ use the two consecutive halves of the progression inside the original word,

~~~math
   m_v=\lfloor n/(2v)\rfloor,\qquad
   Q(v)=2\ln Y_{m_v}(x^v)-\ln Y_{2m_v}(x^v).
~~~

For every fixed $v$ coprime to six, the power is eventually injective on the nontorsion roots. Applying the joint count formula (14) at the two widths gives

~~~math
                   Q(v)=e_v+U(P)+o(X),\qquad Q(1)=X+o(X).
~~~

In particular $Q(1)>0$ eventually. This comparison uses only indices below $n$ in the original word. No exclusion for future changes of minimizer is necessary.

Along any subsequence where $Q(v)/Q(1)$ has simultaneous limits $g(v)$ at all $v$ coprime to six, there exist unique numbers $\mu_d\ge0$ for $d>1$ coprime to six, with $\sum_d\mu_d\le1$, such that

~~~math
             \boxed{\displaystyle
                     g(v)=1-\sum_{d\mid v,\,d>1}\mu_d.}                \tag{6}
~~~

Such a further subsequence always exists by (4) and diagonal selection. In detail, for any finite list take $N$ its least common multiple. Apply (4) to all divisors of $N$, scaling the weights by $e_1/X\le1+o(1)$. Induction on divisors shows convergence of these weights to $`\mu_d=1-g(d)-\sum_{1<k<d,\,k\mid d}\mu_k`$. They are independent of $N$. Nonnegativity and the bound on every finite subsum follow by using the lcm of its indices.

Thus, with $\zeta_6(w)=\sum_{(v,6)=1}v^{-w}$, absolute convergence and (6) give for $\Re w>1$

~~~math
         \frac{\sum_{(v,6)=1}g(v)v^{-w}}{\zeta_6(w)}
                =1-\sum_{d>1,\,(d,6)=1}\mu_d d^{-w}.                \tag{7}
~~~

The right side extends continuously to $\Re w\ge0$ by summability. Throughout $\Re w\ge1$ its distance from one is at most $1/5$. The value of the normalized series at one is visible in ordinary averages,

~~~math
      \lim_{T\to\infty}
       \frac{\sum_{v\le T,\,(v,6)=1}g(v)}
            {\#\{v\le T:(v,6)=1\}}
                =1-\sum_{d>1,\,(d,6)=1}\frac{\mu_d}d\ \ge\ \frac45 . \tag{8}
~~~

Indeed multiples of each fixed $d$ have relative density $1/d$ and the tail costs at most the remaining total mass. The same limit holds on $(T/2,T]$. For pairwise coprime strides in the domain, the sum of the deficits $1-g(v)$ is at most one since the nontrivial divisors are disjoint. For instance $Q(5)+Q(7)\ge(1-o(1))Q(1)$.

The order of limits in (8) matters. It gives a bound on the distribution over strides after taking a limit of ordinary minimizers. Summability of the losses over the **widths** is still needed for uniform exponential growth.

## How much support a progression can miss

There is a direct reading of (6) using the original minimum once and just **one** shorter count per stride. For every fixed $v$ coprime to six, put $l_v=\lceil n/v\rceil$. The progression $0,v,\ldots,(l_v-1)v$ lies inside the word. The joint formula (14) at $l_v$ gives

~~~math
  S-\ln Y_{l_v}(x^v)=Q(1)-Q(v)+o(X).
~~~

Indeed $(vl_v-n)H=O_v(H)=o(X)$ as $D=o(X)$ and $D\ge1$. Consequently for any fixed finite set $I$ of pairwise coprime strides coprime to six,

~~~math
 \boxed{\displaystyle
   \sum_{v\in I}\ln\frac{Y_n(x)}{Y_{l_v}(x^v)}
                  \le (1+o(1))\ln\frac{Y_{n/2}(x)^2}{Y_n(x)} .}        \tag{9}
~~~

This positive estimate applies throughout the small-loss regime $s,b\to0$. The implicit error may depend on $I$. To see the bound without passing to a subsequence, apply (4) with $N$ the lcm of $I$ and use the disjoint sets of nontrivial divisors. The right side is $(1+o(1))X$ and every summand on the left is nonnegative. The same holds on replacing the progression at any stride by another progression of the same length fitting in the word, since a shift scales its sums by a unit.

## A covering bound with at most one omitted stride

Now let $I$ be **any** fixed finite list of distinct pairwise coprime positive strides. There is a subset $I'$ obtained by deleting at most one member such that (9) holds for $I'$ and so does the following covering bound. Write $A$ for the full set of binary sums in the prime cycle and $B_v$ for the sums restricted to the length-$`l_v`$ progression of stride $v$. Then there exist sets $T_v\subseteq A$ with

~~~math
    \boxed{\displaystyle
        A\subseteq T_v+B_v-B_v\quad(v\in I'),\qquad
                \sum_{v\in I'}\ln|T_v|\le (1+o(1))Q(1).}             \tag{10}
~~~

There is no deletion if the lcm of $I$ acts injectively, in particular if all strides are coprime to six. For a list without pairwise coprimality there is a multiplicity cost, made explicit below.

Indeed put $`N=\mathop{\mathrm{lcm}}(I)`$. If $N$ fails injectivity, let $q$ be the unique first collision dividing $N$ by the [uniqueness theorem](uniqueness-of-the-first-colliding-exponent.md#statement) and let $p$ be its least prime. Delete the sole stride divisible by $p$. The new lcm acts injectively, so the proof of (9) applies. All errors are uniform here since only finitely many sublists occur.

For each remaining stride take $T_v$ maximal with the translates $a+B_v$, $a\in T_v$, disjoint. Maximality proves the covering and $|T_v||B_v|\le |A+A|$. The [fixed sumset estimate (25)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps) gives $\ln|A+A|\le S+o(X)$ by reduction of the lift. Summing and using (9) proves (10).

For clarity, when pairwise coprimality is dropped, deleting every multiple of $p$ still makes the new lcm injective. The upper bound in (10) must then be multiplied by the largest number of remaining strides divisible by any one prime, or one if that number is zero. Indeed in (4) each nontrivial divisor is charged at most that many times. In particular for $`I=\{1,\ldots,N\}`$ with fixed $N$, one may keep all odd strides or all strides coprime to three at this multiplicity cost.

The estimate controls many covers simultaneously. It leaves open the upper bound on the sum over widths in the [first-doubling test](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test).
