# A quadratic bound on every finite list of distinct powers

Write $h(z)=\ln M(z)$ for the log Mahler measure of an algebraic unit and $H_d$ for the least positive such value through degree $d$. Let $\alpha$ be a nontorsion unit of degree $d$ whose minimal polynomial has exponent gcd one. This means it is not a polynomial in $X^a$ for any $a>1$.

**Theorem.** There is a root of unity $\xi\in\mathbb Q(\alpha)$ such that, putting $\delta=\xi\alpha$, $d_0=\deg\delta$ and $h_0=h(\delta)$, we have

~~~math
 \begin{gathered}
   d_0\mid d,\qquad H_{d_0}\le h_0=(d_0/d)h(\alpha),
   \\ \boxed{\displaystyle
    \frac1M\sum_{j=1}^M\ln^+\frac{j h_0}{h(\alpha^j)}
       =\frac1M\sum_{j=1}^M\ln^+\frac{d_0}{\deg(\alpha^j)}\le C .}     \tag{1}
 \end{gathered}
~~~

Here $C$ is absolute, $\ln^+ t=\max(0,\ln t)$, and $M$ can be any positive integer. For every $0<\eta\le1$ and every $`I\subseteq\{1,\ldots,M\}`$ of size at least $\eta M$ this implies

~~~math
       \boxed{\displaystyle
          \sum_{j\in I} h(\alpha^j)\gg_\eta M^2 h_0
                         \ge M^2 H_{d_0}.}                             \tag{2}
~~~

There is no hypothesis comparing $h(\alpha)$ with $H_d$. In particular it applies when the original unit has many cyclotomic twists among its conjugates. The same $\delta$ works at all widths. In fact the [linear counting theorem (10)](#counting-all-the-exponents-at-once) below proves a uniform first moment and gives a quadratic bound for **any** finite set of distinct positive exponents, regardless of their size. We also give a [finite choice of multiplier](#a-finite-choice-of-multiplier), a [comparison with a regularized Laplace sum](#a-sharp-cutoff-and-a-laplace-sum-in-the-finite-group) and a [bound for arbitrarily sparse lists in the finite group](#arbitrarily-sparse-choices-and-the-starting-multiplier).

## The field and the twist

Let $N$ be the lcm of all finite orders of ratios of conjugates of $\alpha$ to $\alpha$ itself. Write $K=\mathbb Q(\alpha)$ and $E=\mathbb Q(\alpha^N)$. For every $j$ we have $E\subseteq\mathbb Q(\alpha^j)$, by considering embeddings fixing $\alpha^j$. The [cyclotomic containment](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md#proof-of-the-containment) puts $K$ inside $E$ extended by the roots of unity of prime orders dividing $N$, and also order four if $4\mid N$. Thus $`G=\mathop{\mathrm{Gal}}(K/E)`$ is abelian. Every conjugate with a torsion ratio is in $K$, since it is conjugate over $E$. In particular $K$ contains $\mu_N$.

Write $c_\sigma=\sigma(\alpha)/\alpha\in\mu_N$. These ratios satisfy

~~~math
                  c_{\sigma\tau}=c_\sigma\,\sigma(c_\tau).             \tag{3}
~~~

Let $A$ be the product of the full prime powers in $N$ for which the roots of unity of that prime order belong to $E$, and $B=N/A$. There is $\xi\in\mu_B$ such that

~~~math
              \sigma(\delta)/\delta=(c_\sigma)_A
                   \quad\text{for all }\sigma\in G,\qquad \delta=\xi\alpha ,
~~~

where the subscript means projection to the component of order dividing $A$. This is the [twist in the stride factorization](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#removing-the-components-supported-on-b). Indeed for each prime $l\mid B$ take $\tau$ acting nontrivially on $\mu_l$. The map $v\mapsto\tau(v)/v$ is bijective on the $l$-primary subgroup of $\mu_N$. Choose the component of $\xi$ that cancels the $l$-component of $c_\tau$. By (3) and commutativity the modified $l$-component at every $\sigma$ is fixed by $\tau$, hence trivial.

Put $J=[K:\mathbb Q(\delta)]$. Since $\delta^N=\alpha^N$, its field contains $E$. Its absolute logarithmic height equals that of $\alpha$, giving $d_0=d/J$ and $h_0=h(\alpha)/J$. In particular $\delta$ is nontorsion.

## A second prime for each odd prime

For a prime $r\mid |G|$ write $S_r$ for the Sylow $r$-subgroup. Let

~~~math
      t_r=[S_r:S_r\cap\mathop{\mathrm{Gal}}(K/\mathbb Q(\delta))].
~~~

On $S_r$ the ratio $\sigma(\delta)/\delta$ has only an $r$-primary component. Indeed at any other $l\mid A$ the action on the $l$-power roots of unity is trivial, since it fixes $\mu_l$ and the kernel of reduction to order $l$ is an $l$-group. Equation (3) then gives a homomorphism from an $r$-group to an $l$-group, which must vanish. In particular $t_r>1$ implies $r\mid A$.

Let $`G_j=\mathop{\mathrm{Gal}}(K/\mathbb Q(\alpha^j))`$ and $e_j=|G_j|$. The ratios for $\delta$ on $S_r\cap G_j$ are $j$-th roots of unity. Their number is the index of the stabilizer of $\delta$ in $S_r\cap G_j$, and is at most $r^{v_r(j)}$. Hence

~~~math
              |S_r\cap G_j|\le \frac{|S_r|}{t_r}\, r^{v_r(j)} .        \tag{4}
~~~

For **each odd** $r$ with $t_r>1$ we can choose a prime $p_r\mid N$ such that

~~~math
    p_r\equiv1\bmod r,\qquad
    p_r\nmid j\quad\Longrightarrow\quad
                  |S_r\cap G_j|\le |S_r|/t_r .                         \tag{5}
~~~

To prove this, write $r^a$ for the exponent of $S_r$. First $t_r\le r^a$. In fact every ratio $\sigma(\delta)/\delta$ on this subgroup has order dividing $r^a$. If its order is $r^b>1$, the action of $\sigma$ on that group of roots of unity is by an exponent $v\equiv1\bmod r$, since $r\mid A$. The product along $r^a$ iterations is one, so $r^b$ divides $1+v+\cdots+v^{r^a-1}$. This last sum has valuation exactly $a$ by factoring it into $a$ geometric sums of length $r$, each congruent to $r\bmod r^2$ by binomial expansion for odd $r$. Thus $b\le a$. Counting the possible ratios proves the bound on $t_r$.

Now $S_r$ acts faithfully on the collection of $\mu_p$ for primes $p\mid N$ together with $\mu_4$ if $4\mid N$, by the containment above and $\mu_N\subset K$. The action on $\mu_4$ is trivial for odd $r$. Take an element of order $r^a$. Some projection to $`\mathop{\mathrm{Aut}}(\mu_{p_r})`$ has order $r^a$, since the order is the lcm of the orders of its projections. This gives $r^a\mid p_r-1$.

If $p_r\nmid j$, any $\sigma\in G_j$ has trivial $p_r$-component in $c_\sigma$. For all $\tau\in G$, commutativity in (3) then gives

~~~math
                       \sigma((c_\tau)_{p_r})=(c_\tau)_{p_r},
~~~

where the subscript denotes the full primary component. By the definition of $N$ some such component has order divisible by $p_r$. Thus $\sigma$ acts trivially on $\mu_{p_r}$. Inside $S_r$ that kernel has index at least $r^a\ge t_r$, proving (5).

This argument allows a noncyclic Sylow subgroup. The earlier [degree-preservation proof](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#many-degrees-stay-unchanged) used uniqueness of a subgroup of order $r$ under an assumption on the original measure. Here the index needed is $t_r$, and a single projection detects at least that much index.

## Averaging and one more stride

Multiplying (4) and (5) over the Sylow subgroups and using $\prod_r(|S_r|/t_r)=J$ gives

~~~math
 \ln^+\frac{e_j}{J}\le v_2(j)\ln2+
      \sum_{\substack{r\ {\rm odd}\\t_r>1,\ p_r\mid j}} v_r(j)\ln r
                       =: L(j).                                      \tag{6}
~~~

The two ratios in (1) are both $e_j/J$. The average of $v_2(j)$ through $M$ is at most one. For each other summand the average of $\mathbf1_{p_r\mid j}v_r(j)$ is bounded by

~~~math
              \sum_{b\ge1}\frac{1}{p_r r^b}=\frac{1}{p_r(r-1)} .
~~~

Since $p_r\ge r+1$, the sum after multiplication by $\ln r$ converges even over all integers $r\ge3$. This proves (1). On $I$ there are at least $\eta M/2$ indices with $L(j)\le 2C/\eta$ by Markov's inequality. Sum $h(\alpha^j)\ge jh_0 e^{-2C/\eta}$ on those indices and use the sum of the first $\lceil\eta M/2\rceil$ integers to obtain (2).

Let $\mathcal Q$ be the primes in $[Q,4Q]$ with $Q$ large and $s=|\mathcal Q|\asymp Q/\ln Q$. Uniformly in $M$,

~~~math
            \frac1{Ms}\sum_{j\le M}\sum_{q\in\mathcal Q}L(jq)\ll1 .     \tag{7}
~~~

Indeed the terms already present at $j$ are controlled by (6). The extra exponent when $q=r$ costs on average at most $\ln q/p_q$ for each eligible $q$. When $q=p_r$ the new term costs on average at most $(\ln r)/(r-1)$. Summing this last bound once per $r\le4Q$ and dividing by $s$ gives $O((\ln Q)^2/s)$. This proves (7).

In particular, among the products $jq$ with $j\in I$ and $q\in\mathcal Q$, there are $\gg_\eta Ms$ **distinct** integers $v$ satisfying $\deg(\alpha^v)\gg_\eta d_0$. Indeed apply Markov's inequality to (7). Repeated products cost at most $s^2M/Q=o(Ms)$ ordered pairs since $jq=ir$ with distinct primes implies $r\mid j$.

## A finite choice of multiplier

Fix a sufficiently large odd prime $p$, set $n=\lceil\log_2p\rceil$ and take $x$ of order at least $n$ modulo $p$. Put $u=\ln\sqrt2$ and define

~~~math
 B_n(z)=\min_\Lambda\big((n-\mathop{\mathrm{rank}}\Lambda)u+
                  \ln\det\Lambda\big)
~~~

over integer lattices of polynomial relations of degree below $n$ at $z$, using Euclidean covolume and $\det0=1$. Take the greatest rank at ties. This is a finite comparison by [squared minors](../2026-12-18/one-integer-ratio-at-the-full-width-of-a-prime-cycle.md), or directly by bounding the integer exterior coordinates of a basis by $e^{nu}$. The nonzero exterior vector determines the rational span and the index in its saturation, which leave only finitely many choices.

Among powers of $x$ of order at least $n$, choose $y$ minimizing $B_n$, breaking ties by the greatest minimizing rank. This uses only the given cyclic group. Put $b=B_n(y)/n$. If $b$ is bounded below then the ordinary word at $x$ already has a positive exponential rate by the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Assume $b$ sufficiently small.

The [exact mask theorem](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives a nontorsion unit $\alpha$ reducing to $y$, with $h(\alpha)\le b$, degree $d=o(n)$ as $b\to0$, and identical cost and minimizing lattices at width $n$. We claim its minimal polynomial has exponent gcd one.

Suppose instead $P_\alpha(X)=P_\gamma(X^m)$ where $m>1$ and $\gamma=\alpha^m$. Then $\deg\gamma=d/m$ and $h(\gamma)=h(\alpha)$. The order of $y^m$ is at least $n$. Otherwise for some $j<n$ the nonzero norm of $\gamma^j-1$ would be divisible by $p$, while its log absolute value is at most $(d/m)\ln2+jh(\gamma)<\ln p$.

Split the $n$ sites by residue modulo $m$. The relation kernel at $\alpha$ splits orthogonally into the kernels at $\gamma$ on the corresponding lengths, since $1,\alpha,\ldots,\alpha^{m-1}$ are independent over $\mathbb Q(\gamma)$. The greatest-rank minimizer splits too. Indeed changing the sign of an entire block preserves the kernel and the unique greatest-rank minimizer. Its rational span therefore splits by the blocks. The minimizer is saturated in the ambient integer lattice since the native kernel is saturated and replacing by the saturation cannot increase covolume. This proves the splitting, with each component a greatest-rank minimizer.

Reorder these blocks consecutively with a longest block first. The resulting direct sum lattice is feasible at $\gamma$ and hence at $y^m$. It has the optimal cost and rank for $y$. Thus it must be a greatest-rank minimizer at $y^m$ by the finite choice above. Its first block has a nonzero minimizer since some block does, by $b<u$ and padding. There is a row in the first block with nonzero constant coefficient, by the [end-coordinate property and isometric inclusion](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Shift the first block minimizer to start on the very last site of the first block. It fits since the lengths differ by at most one. This is an isometric embedding into the kernel at $y^m$, so its image must belong to the greatest-rank minimizer there. Yet the shifted row restricts on the first block to a single nonzero monomial, impossible in the native kernel at $\gamma$. This proves the claim.

## Every dense sublist of the finite readings

Let $W(T)=\sum_{i=0}^{n-1}B_iT^i$ use independent fair bits. Take $1\le M\le1/(512b)$, and let $I$ be as in (2). Write

~~~math
  A_I=-\ln\max_v\Pr((W(y^j))_{j\in I}=v),\qquad
  Y_{I,k}=\#\{(W(y^j))_{j\in I}:\textstyle\sum B_i=k\}.
~~~

Put $D=Md_0$, $R=n/D$. For $b$ sufficiently small in terms of $\eta$ and $|2k/n-1|\le1/64$,

~~~math
 \boxed{\displaystyle
    \min(A_I,\ln Y_{I,k})\gg_\eta
       n\min(1,M^2 h_0)+D R^{1/4}(\ln R)^{3/4}.}                      \tag{8}
~~~

One can replace $h_0$ by $H_{n-1}$ in the first term. The [degree bound (4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives $d\ll nb^{5/4}$, so $R\gg b^{-1/4}$.

Use the cost at threshold $u$ for the vector at width $w=n$ or $\lfloor n/3\rfloor$. Every minimizing relation $F$ for that vector satisfies $F(\alpha^j)=0$ for all $j\in I$. Indeed dilating the coefficient positions by $j$ embeds the minimizing lattice into the ordinary kernel at $y$ on a mask in $[0,\lfloor n/(256b)\rfloor)$. By isometric inclusion and the exact mask theorem the image is in the native relation lattice at $\alpha$. Conversely native relations reduce to modular ones, so the two vector costs agree.

The native cost is at least $w\min(u,\sum_{j\in I}h(\alpha^j))$. Indeed the irreducible polynomials are distinct by their absolute logarithmic heights. Every relation is divisible by their product. Put a lattice basis in echelon form in increasing degree. Each Gram–Schmidt residual remains divisible by this product over the reals and has nonzero integer leading coefficient. Jensen and Parseval give the claimed cost. This proves the first term via (2).

For the second term apply the [union estimate and extraction](counting-all-the-degrees-in-a-common-binary-relation.md#from-the-union-to-the-word) at width $w$. More explicitly, at $N'=\lfloor w/4\rfloor$, $R'=N'/D$ and $Q=\sqrt{R'\ln R'}$ the bound after (7) supplies $\gg_\eta sD$ distinct powered roots for the primes in $[Q,4Q]$. Different positive exponents have disjoint sets of conjugates. The successive resultant estimate applies on this full interval. The argument only needs the stated lower bound on the union, even if the sum of the original degrees exceeds $D$. Thus the native negative log peak is $\gg_\eta D R^{1/4}(\ln R)^{3/4}$, and so is the cost.

By the binary comparison the modular negative log peak is at least the cost divided by 48. Taking the larger of the two bounds pays for half their sum. For the fixed cardinality assertion use $w=\lfloor n/3\rfloor$. Extending each possible weight among those $w$ sites by fixed additional sites gives $(w+1)Y_{I,k}\ge e^{A_I(w)}$ with $A_I(w)$ the corresponding negative log peak. Also $Y_{I,k}\ge n-k+1\ge w+1$ by fixing $k-1$ sites and varying one. Indeed for each $j\in I$ the first $n$ powers of $y^j$ are distinct, since any equality would lift by the [short-vector assertion (3)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) to an equality at the nontorsion unit. This proves (8).

## A consequence with no upper bound on the number of readings

At the selected $y$ take $I=[1,M]\cap\mathbb Z$, now with **arbitrary** $M\ge1$. Set $`H_*=\min(1,H_{n-1})`$. Then for all sufficiently large primes and $|2k/n-1|\le1/64$,

~~~math
  \boxed{\displaystyle
       \min(A_I,\ln Y_{I,k})\gg n\min\{M^2 H_*,\sqrt{M H_*},H_*^{1/4}\}.} \tag{9}
~~~

Indeed the first coordinate alone gives $\gg nb$ for the peak. For the fixed count use the preceding extension argument and $B_n(y)\le4B_{\lfloor n/3\rfloor}(y)$ by concatenation and padding. This settles $b$ bounded below. When $M\ge n$ the first $n$ coordinates distinguish every word by the Vandermonde matrix on the distinct nonzero elements $1,y,\ldots,y^{n-1}$. Each indicated layer contains exponentially many words, for instance by varying the choices on $\min(k,n-k)$ disjoint pairs and fixing the other bits.

Otherwise assume $b$ sufficiently small and $M<n$. Use only

~~~math
       m=\min\{M,\lfloor H_*^{-1/2}\rfloor\},\qquad
       w=\left\lfloor n\min\left\{\frac13,\frac{1}{512mb}\right\}\right\rfloor .
~~~

Then $w\gg n\min(1,1/(mb))$ since $m<n$ and $b$ is small. The proof of (8) on these $w$ sites still gives the measure term for the first $m$ readings because $mw\le n/(512b)$. Adding independent bits cannot increase the peak, and the extension argument for a fixed count uses the first coordinate to ensure $Y_{I,k}\ge w+1$. As $`m^2H_*\le1`$, we have a lower bound of order

~~~math
                    n\max\{b,\min(m^2H_*,mH_*/b)\}.
~~~

The maximum is at least $`\min(m^2H_*,\sqrt{mH_*})`$ by taking the geometric mean in the second case. This proves (9). The multiplier was fixed before choosing $M$. The estimate still allows the rate to tend to zero with $`H_*`$.

## Counting all the exponents at once

In fact there is an absolute $C_1$ such that for every real $T>0$,

~~~math
   \boxed{\displaystyle
     \#\{j\ge1:h(\alpha^j)\le T h_0\}\le C_1 T,\qquad
     \frac1M\sum_{j\le M}\frac{j h_0}{h(\alpha^j)}\le C_1.}            \tag{10}
~~~

Consequently for **any** $k$ distinct positive integers $j$, the sum of the $k$ log measures is at least $k(k+1)h_0/(2C_1)$ by sorting the values. The bound concerns a twist in the same field, and $h_0\ge H_d$. The estimate with $H_d$ improves the $T^{1+o(1)}$ in the [divisor list](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md). The earlier [linear count under a near-minimum assumption](../2026-12-18/uniform-averages-of-the-degree-loss-over-all-powers.md#counting-powers-by-their-log-measure) used a subgroup expansion. To handle arbitrary Sylow subgroups we use only the index on the twist.

### The powers of two

For an odd $r$ with $t_r>1$ the argument for (5) used a prime $p_r$ with $r^{a_r}\mid p_r-1$ where $r^{a_r}$ is the exponent of $S_r$. Moreover $p_r\mid B$, since the action on $\mu_{p_r}$ is nontrivial. On the other hand $r\mid A$. Thus no associated prime is itself a source.

At two with $t_2>1$ write $2^{a_2}$ for the exponent of $S_2$. We have $t_2\le 2^{1+a_2}$. Indeed restrict to the subgroup of $S_2$ acting trivially on $\mu_4$ if $4\mid N$, the whole group otherwise. Its index is at most two. On this subgroup the geometric-sum argument works at two, since for $v\equiv1\bmod4$ each factor $1+v^{2^i}$ has valuation one. If $4\nmid N$ the ratios already have order at most two. Thus there are at most $2^{a_2}$ images of $\delta$ on the subgroup, proving the assertion.

If $a_2\ge2$, a projection to an odd $p_2\mid B$ has order $2^{a_2}$ on an element of that order, as the projection to order four has order at most two. The same commutation argument shows that when $p_2\nmid j$ the index of $S_2\cap G_j$ in $S_2$ is at least $2^{a_2}$. If $a_2=1$, simply use $t_2\le4$ and omit this source.

Thus with $\mathcal R$ the primes having a chosen $p_r$,

~~~math
        \frac{e_j}{J}\le4D(j),\qquad
        D(j)=\prod_{\substack{r\in\mathcal R\\p_r\mid j}}
                     r^{\min(a_r,v_r(j))}.                             \tag{11}
~~~

Indeed at each prime combine (4) with the trivial bound by $|S_r|$, and use the projection when $p_r\nmid j$. The absolute factor four is needed at most once.

### A convergent product

For a possible value $D$ of $D(j)$ write $P(D)$ for the product of the **distinct** primes $p_r$ with $r\mid D$. The separation of sources from associated primes proves $D P(D)\mid j$. If $h(\alpha^j)\le T h_0$ then $j\le4TD$, giving at most $4T/P(D)$ such indices for this $D$. Also the contribution to the mean in (10) is at most $4D/(D P(D))$. It suffices to bound, uniformly in the unit,

~~~math
    \sum_D\frac1{P(D)}
       \ \le\ \prod_{p}\left(1+\frac{B_p-1}{p}\right),\qquad
             B_p=\prod_{r:p_r=p}(1+a_r).
~~~

Here the product allows every choice of the exponents from zero through $a_r$. Since $\prod_{r:p_r=p} r^{a_r}\mid p-1$, we have $B_p\le\tau(p-1)\ll p^{1/4}$ by the elementary divisor bound.

If a group has two or more sources or a single exponent at least two, its smallest source $r$ satisfies $r^2\le p-1$. Such groups have distinct smallest sources, so their contribution to $\sum_p(B_p-1)/p$ is $O(\sum_{r\ge2} r^{-3/2})$. It remains to sum $1/p_r$ for singleton groups of exponent one.

In a dyadic interval $X\le r<2X$, put $p_r=kr+1$. For $k>\ln X$ the sum is $O(1/(\ln X)^2)$ by the elementary upper bound for the number of primes. For smaller $k$ use the [prime-pair estimate (8) and mean bound (9)](../2026-12-18/uniform-averages-of-the-degree-loss-over-all-powers.md#an-elementary-estimate-for-pairs-of-primes). The sum is at most

~~~math
   \frac{C}{(\ln X)^2}
             \sum_{k\le\ln X}\frac1k\left(\frac{k}{\varphi(k)}\right)^2
       \ll\frac{1+\ln\ln X}{(\ln X)^2}
~~~

for $X\ge4$. Both bounds sum over dyadic intervals. This proves (10).

## A sharp cutoff and a Laplace sum in the finite group

Assume $b$ is sufficiently small. For the selected $y$ let $Z_j(y)$ be the number of vectors obtained by adding separately in each position class modulo $j$ in the ordinary $n$-bit word. Let $c_j=n^{-1}\ln Z_j(y)$. We have, for every $j\ge1$,

~~~math
   \frac1{48}\min\{u,h(\alpha^j)\}\le c_j\le 2jb.                     \tag{12}
~~~

For the lower bound, the cost on each class at $u$ equals the native cost by the mask theorem on the first $n$ positions. After removing the initial nonzero scalar, use the echelon bound for $\alpha^j$ and sum over classes. For the upper bound each class gives at most the original number of distinct sums by setting all other bits to zero. In particular, for $0<v<u/48$,

~~~math
          \left\lfloor\frac{v}{2b}\right\rfloor
             \le\#\{j\ge1:c_j\le v\}\ll v/h_0 .                       \tag{13}
~~~

The same inequalities hold counting just the ordinary readings at $y^j$ on $1\le j\le\lfloor1/(512b)\rfloor$, with the left side truncated to that many indices. Indeed use the longer mask theorem for the lower bound and split the dilated word across $j$ consecutive blocks of width $n$ for the upper bound.

Set $v_0=u/96$ and use the finite sum

~~~math
   \mathcal L(t)=\sum_{j\ge1}(e^{-tc_j}-e^{-tv_0})_+,\qquad t>0 .
~~~

All terms at $j\ge n$ vanish. If $`N(v)=\#\{j:c_j\le v\}`$ then

~~~math
   \mathcal L(t)=t\int_0^{v_0}e^{-tv}N(v)\,dv,\qquad
     \frac{c}{tb}\le\mathcal L(t)\le\frac{C}{t h_0}
                    \quad(2/v_0\le t\le1/(4b)).                       \tag{14}
~~~

The upper bound follows from (13) for all $t>0$. For the lower bound retain $j\le1/(2tb)$, each contributing at least $e^{-1}-e^{-2}$. Conversely $N(v)\le\mathcal L(1/v)/(e^{-1}-e^{-2})$ on $0<v\le v_0/2$. Thus the bounds pass in both directions with absolute constants. A degree-independent upper bound on $t\mathcal L(t)$ for all $t\ge 2/v_0$ is still missing. The term with $j=1$ alone would then give a uniform ordinary exponent, since $c_1$ is the ordinary rate and the finite choice only decreases the lattice cost.

## Arbitrarily sparse choices and the starting multiplier

Assume again that $b$ is sufficiently small. Let $I$ now be any nonempty subset of $[1,\lfloor1/(512b)\rfloor]$ and put $l=|I|$. For $|2k/n-1|\le1/64$ the measure part of (8) improves to

~~~math
   \boxed{\displaystyle
          \min(A_I,\ln Y_{I,k})\gg n\min(1,l^2 h_0)}                  \tag{15}
~~~

with an absolute constant independent of the density. Indeed the two widths in that proof require only the mask inclusion and the sum of the log measures. Apply the sorted bound following (10) to that sum. In particular one can delete any readings in the allowed interval and retain the quadratic dependence on the number left.

There is also a bound at $x$ **without selecting** $y$. Suppose $b_x=B_n(x)/n$ is sufficiently small, take its exact mask lift $\gamma$, and let $m$ be the exponent gcd of its minimal polynomial. Write $\beta=\gamma^m$, so $\beta$ has exponent gcd one. For every $j$ with $g=\gcd(j,m)$,

~~~math
                      h(\gamma^j)=h(\beta^{j/g}).                     \tag{16}
~~~

Indeed the $m$ rotations over $\mathbb Q(\beta)$ are all conjugate to $\gamma$, so raising to $j$ gives $m/g$ distinct conjugates of $\gamma^j$ over that field. They all have the same $(m/g)$-th power $\beta^{j/g}$. Thus the degree ratio over $\mathbb Q(\beta^{j/g})$ is at least $m/g$ and cannot be larger by the defining binomial. This offsets the ratio of absolute heights.

Each value of $j/g$ occurs at most $\tau(m)$ times. Thus the unrestricted stride count (13) at $x$ has upper bound $C\tau(m)v/H_{n-1}$. The same upper bound holds for ordinary readings at $x^j$ in the shorter range through $1/(512b_x)$. For a joint reading at $x$ with $l$ distinct indices in that range the lower bound in (15) becomes

~~~math
                         c n\min(1,l^2 H_{n-1}/\tau(m)).
~~~

For the last assertion sort the log measures with repetitions, using (10) and (16) to bound their counting function. The minimal polynomials of the original powers $\gamma^j$ are still distinct, since the absolute heights distinguish them.
