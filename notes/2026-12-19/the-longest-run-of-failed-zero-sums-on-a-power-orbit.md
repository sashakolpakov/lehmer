# The longest run of failed zero sums on a power orbit

The [one-class problem](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#finite-group-question) asks for a signed zero sum with a nonzero sum on the multiples of a fixed stride. We allow a search along successive powers of the multiplier. There is a sharp alternative. Either the first multiplier always works, or even a search of length $\log_k n-O_k(1)$ can fail at a positive proportion of the primes of every sufficiently large bit length $n$.

The examples are simultaneous. In a single prime field a family of linearly many multipliers has a prescribed pattern of failures. In every other entry of the pattern the number of possible nonzero answers grows exponentially.

## The finite problem with a longer search

For an odd prime $p$ put $n=\lceil\log_2 p\rceil$. For $q\ge2$ and a nonzero residue $x$ write

~~~math
 T_q(x)=\left\{\sum_{i=0}^{n-1}b_{qi}x^{qi}:
           b_j\in\{-1,0,1\},\quad\sum_{j=0}^{qn-1}b_jx^j=0\right\}.
~~~

A failure means $`T_q(x)=\{0\}`$. A run of length $s$ at stride $k$ consists of failures at

~~~math
            x,\quad x^k,\quad x^{k^2},\ \ldots,\quad x^{k^{s-1}},
                         \qquad \mathop{\mathrm{ord}}_p(x^{k^s})\ge n .
~~~

The order condition at the last step implies all the earlier order conditions.

**Theorem 1.** Let $k\ge68$ be fixed. Write $h$ for the infimum of positive log Mahler measures of algebraic units.

* At every prime every run satisfies $k^s\le n/ \log_2(k+1)$. In particular the length is at most $\log_k n$.
* If $kh\ge\ln2$ there is no run of length one.
* If $kh<\ln2$ there are constants $\lambda,\tau>0$ such that at a positive proportion of the primes of every sufficiently large bit length, **simultaneously** for all $s\ge1$ with $k^s\le\lambda n$, there are at least $\tau n/k^s$ disjoint runs of length $s$. Each ends just before a multiplier at which $|T_k|\ge e^{\tau n}$. All their orders exceed $p^{1/3}$ and are prime to $k$. Disjointness is asserted at each fixed length.

Consequently it suffices for uniform exponential growth to improve the upper bound $\log_k n$ at a **single** fixed $k\ge68$ by any additive quantity tending to infinity. It suffices even to do this on a density-one set of primes, or in infinitely many bit lengths. Equivalently, it is enough to prove the following for some fixed $k\ge68$ and some $g(n)\to\infty$ with $g(n)=o(\ln n)$. For every sufficiently large prime and every $x$ of order greater than $p^{1/3}$ prime to $k$, one of the first $\lfloor\log_k n-g(n)\rfloor$ multipliers in the displayed search gives a nonzero answer. This is still open.

## The universal bound and strict descent

Write $B_m(z)$ for the number of binary sums on $1,z,\ldots,z^{m-1}$, taking $B_0=1$. At a failure, equality of two binary readings on $kn$ sites implies equality separately on every class modulo $k$ by the [successive recovery argument](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#recovering-all-classes-by-peeling-off-just-the-first-one). This holds at every shorter width by padding. Hence, for $m\le kn$, a run of length $s$ gives the exact product

~~~math
        B_m(x)=\prod_{j=0}^{k^s-1}B_{\ell_j}(x^{k^s}),
            \qquad \ell_j=\#\{0\le i\lt m:i\equiv j\bmod k^s\}.         \tag{1}
~~~

Indeed split each class again at the next multiplier. The partial readings are independent choices and the common scalar on a class is nonzero.

At $m=kn$ we cannot have $r=k^s\ge kn$ since the product would be $2^{kn}>p$. Each nonempty factor is at least two, so $r\le\log_2 p<n$. Then every $\ell_j\ge k$. Each factor is at least $k+1$ by the empty sum and the distinct singletons, since $\ell_j\le n$. Thus $r\log_2(k+1)<n$.

There is also a strict inequality at each failure,

~~~math
                           B_n(x^k)\lt B_n(x).                           \tag{2}
~~~

Indeed, for **any** nonzero $x$ we have $B_{kn}(x)<B_n(x)^k$. Some two distinct length-$`n`$ binary words coincide since $2^n>p$. Divide their nonzero difference polynomial by its initial power of the variable. Shift so its nonzero constant term sits at site $n-1$. The rest fits in the second length-$`n`$ block. This gives a collision in concatenation of block values with different first block values. Apply (1) for $s=1$ to obtain (2). In particular a minimum of $B_n$ over multipliers of order at least $n$ at the same prime must work whenever its $`k`$th power still has order at least $n$.

The absence of even one failure when $kh\ge\ln2$ follows from the [exact cutoff](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#an-exact-threshold). We prove the remaining assertion in stronger form.

## A simultaneous pattern at the same prime

**Theorem 2.** Fix $k\ge68$ with $kh<\ln2$. There exist $\lambda,\eta>0$ such that for a positive proportion of the primes in each sufficiently large bit length, there is a residue $y$ of order $m>p^{1/3}$ coprime to every prime through $k$. For

~~~math
      1\le r\le\lambda n,\qquad (r,m)=1,
                 \qquad x_r\in\langle y\rangle,\quad x_r^r=y,
~~~

the $x_r$ are distinct and the following holds simultaneously for $2\le q\le k$,

~~~math
 \boxed{\begin{aligned}
          q\mid r     &\quad\Longrightarrow\quad T_q(x_r)=\{0\},
          \\ q\nmid r    &\quad\Longrightarrow\quad
                \ln |T_q(x_r)|\ge\eta n\,q/\gcd(q,r).
 \end{aligned}}                                                       \tag{3}
~~~

In fact the two conclusions hold for every $`r`$th root of $y$ that exists in the prime field, even without $(r,m)=1$. For the indicated canonical choices, $x_r^a=x_{r/a}$ whenever $a\mid r$. At these same primes, for every real $1\le V\le\lambda n$,

~~~math
               \#\{1\le u\le V:(u,km)=1\}\gg_k V .                  \tag{4}
~~~

Constants here and below may depend on the fixed unit chosen in the proof.

To deduce Theorem 1 take $V=\lambda n/k^s$. For each $u$ in (4) use $r=uk^s$ and successive $`k`$th powers. The indices are $uk^s,uk^{s-1},\ldots,uk,u$. Only the last is prime to $k$ and each of the others is divisible by $k$. They are disjoint across $u$ since the largest power of $k$ dividing an index identifies its position. Decrease $\tau$ to handle both (4) and the final bound in (3).


## Counting distinct values before excluding primes

Choose a nontorsion unit $\delta$ of least positive log measure $H$ up to a fixed degree bound large enough that $kH<\ln2$. Take least degree at ties and write $E=\mathbb Q(\delta)$, $d=[E:\mathbb Q]$. Two consequences are useful.

* Every positive power of $\delta$ generates $E$, by taking the relative norm to its power field. The norm would be nontorsion of no larger log measure, since its power is a positive power of $\delta$ and grouping the embeddings cannot increase the log measure.
* For **every** $r\ge1$, $X^r-\delta$ is irreducible over $E$. A proper monic factor of positive degree $a<r$ would have root product $v\in E$ with $v^r=\delta^a$, a nontorsion unit of log measure at most $aH/r$.

Choose $\xi_r^r=\delta$. For all but $o(2^n/n)$ primes of bit length $n$ we claim the following simultaneous assertion. For every degree-one reduction of $\delta$ to $y$ and every $r\le\lambda n$ with any choice $x^r=y$ in the field,

~~~math
 \boxed{\displaystyle
    P(x)=0\pmod p\quad\Longleftrightarrow\quad P(\xi_r)=0
   \quad(\deg P\lt kn,\ P\in\mathbb Z[X],\ \max_i|P_i|\le2).}           \tag{5}
~~~

Here $P_i$ denotes a coefficient. The positive $\lambda$ is sufficiently small depending only on $\delta,k$. Reduction extends to the ring $\mathcal O_E[\xi_r]$ by monic irreducibility. A nonzero value vanishing upon reduction has integral norm divisible by $p$, for instance by reducing its monic minimal polynomial.

A direct norm estimate alone would allow an unwanted factor $\ln n$ in the restriction on $r$. Instead we first count the **distinct algebraic values** as in the [sieve for powers of a fixed unit](../2026-12-13/multiplicatively-independent-families-that-miss-one-binary-determinant.md#excluding-relations-on-every-transversal). Separate the $kn$ sites into classes modulo $r$. A class of length $w$ gives at most

~~~math
                          e^{wH}(Cw)^d
~~~

different values at $\delta$ for coefficients of magnitude at most two. Indeed every embedding $\sigma$ has modulus bounded by $2w\max(1,|\sigma\delta|)^w$, and two distinct integral readings differ by at least one in some embedding. Use boxes of side $1/3$ in the real and complex coordinates. Taking $\lambda<1$, the log number of possibilities for $P(\xi_r)$ is therefore at most

~~~math
          knH+dr\ln(C(1+kn/r))
                   \le n\big(kH+d\lambda\ln(C(1+k/\lambda))\big)
                   \le n(\ln2-\epsilon)                              \tag{6}
~~~

for some $\epsilon>0$ and sufficiently small $\lambda$. The middle inequality follows from monotonicity in $r$. The log absolute norm of any one nonzero value is at most $dr\ln(2kn)+knH$, using $\deg\xi_r=dr$ and $\ln M(\xi_r)=H$. Only $O_{\delta,k}(\ln n)$ primes of bit length $n$ can divide it. Summing over all values and $r$ proves (5). Decreasing $\lambda$ later is harmless.


## The order of the reduction and the number of usable indices

By [Perucca and Sgobba, Theorem 6](https://orbilu.uni.lu/bitstream/10993/36399/1/PeruccaSgobba2.pdf#page=3) applied to the torsion-free group generated by $\delta$, a positive density of prime ideals of $E$ have the reduction order prime to every prime through $k$. For the natural prime count see also [Sgobba, Theorem 21](https://arxiv.org/pdf/2110.08911#page=16) with the trivial extension and prescribed valuations zero. Subtract the counts at $2^n$ and $2^{n-1}$. The $O_d(2^{n/2})$ higher residue degree ideals are negligible, and each rational prime accounts for at most $d$ ideals. Hence a positive proportion of the rational primes in every sufficiently large bit length have such a degree-one reduction.

We can discard all primes for which some reduction has order at most $2^{n/3}$. They divide the product of the norms of $\delta^i-1$ through that bound, of log absolute value $O_{\delta}(2^{2n/3})$. Also discard the primes excluded in (5). The remaining proportion is at least a fixed $\theta>0$.

For clarity, we obtain (4) on all initial segments at once. Fix a large integer $W>k$ and put $P_W=\prod_{\ell\le W}\ell$ over primes and $b_W=\varphi(P_W)/P_W$. We have $b_W\gg W^{-1/2}$ by including every odd integer from three through $W$ in the product of $1-1/\ell$ along with the prime two, and taking logarithms. By [Brun–Titchmarsh](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36) and the prime number theorem, the mean over all primes of bit length $n$ of

~~~math
                  \sum_{\substack{W<\ell\le\lambda n
                              \\ \ell\ {\rm prime},\ \ell\mid p-1}}1/\ell
~~~

is $O(\sum_{j>W}j^{-2})=O(1/W)$. Indeed each modulus $\ell\le\lambda n$ costs a proportion $O(1/\ell)$. Taking $W$ sufficiently large, the proportion where this sum exceeds $b_W/4$ is less than $\theta/2$.

At each retained prime, the count of $u\le V$ prime to $P_W$ is at least $b_W V/2$ for $V\ge2P_W$ by using complete periods. Removing the multiples of larger primes dividing $p-1$ costs at most $b_W V/4$ whenever $V\le\lambda n$. For $1\le V<2P_W$ use $u=1$. This proves (4) since $m\mid p-1$. Finally $(r,m)=1$ gives a unique $`r`$th root in the subgroup of order $m$, also of order $m$. Equality of two such roots implies $m\mid r-r'$, which is impossible for distinct indices in the range.


## Why a nondivisor gives exponentially many answers

For any $r\le\lambda n$ and $x^r=y$, (5) and the independence of $1,\xi_r,\ldots,\xi_r^{r-1}$ over $E$ show that every signed zero sum on $qn$ sites vanishes separately on each class modulo $r$. If $q\mid r$, the multiples of $q$ are a union of these classes. This proves the first line of (3).

Suppose $g=\gcd(q,r)$ and $b=q/g>1$. There are $r/g$ classes $j\bmod r$ containing multiples of $q$, namely $0\le j<r$ divisible by $g$. In each such class choose $0\le l_j<b$ with $q\mid j+rl_j$. For

~~~math
                         v=\lfloor gn/r\rfloor-1
~~~

use the following two disjoint lists of positions for $0\le i<v$,

~~~math
             j+r(l_j+bi),\qquad j+r(l_j+1+bi).
~~~

They fit since the second index is at most $r-1+rbv<qn$. Exactly the first list lies in the multiples of $q$. Write $U$ for the binary set on the first $v$ powers of $\delta^b$. Factoring out the common power of $\xi_r$, the two lists give $U$ and $\delta U$.

We have $H(\delta^b)=bH<\ln2$ since every power retains degree. The [triangular Gaussian bound and its concavity estimate](the-rank-of-the-residue-classes-in-one-signed-zero-sum.md#what-a-failure-forces-at-all-shorter-powers) give

~~~math
           \ln |U|\ge\tfrac34 vbH,\qquad
           \ln |U+\delta U|\le vbH+d\ln(Cv).
~~~

For the second bound use the same embedding boxes as in (6), with $|\sigma\delta|\le e^H<2$. In particular one fiber in $U^2$ of the sum $u_1+\delta u_2$ has log size at least $vbH/2-d\ln(Cv)$. Its first coordinates are all different. Decrease $\lambda$ so that $v\ge gn/(2r)$ and this log size is at least $vbH/4$ for every such $v$. This is possible because $H>0$ is fixed and $v\ge 1/\lambda-2$.

Choose one binary representation for each coordinate and subtract a fixed pair in this fiber. This gives signed zero sums within class $j$ whose parts on the multiples of $q$ have that many distinct values, including zero. Choose independently on all $r/g$ classes. The resulting parts remain distinct upon addition at $\xi_r$ by independence over $E$, and after reduction by (5) applied to the difference of two signed words. This is why the coefficient bound in (5) is two. Therefore

~~~math
                       \ln|T_q(x)|\ge\frac rg\,\frac{vbH}4
                               \ge\frac18 nbH .
~~~

This proves (3) with $\eta=H/8$, and completes both theorems. The matching upper and lower scales for a run leave the unbounded additive improvement in the finite question unresolved.
