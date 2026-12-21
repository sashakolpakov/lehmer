# Recovering the collision radius at the full prime width

## Two bounds in every large interval of primes

Let $p$ be an $n$-bit prime. Use exactly $n$ positions and multipliers in the single interval

~~~math
                  \sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2.          \tag{1}
~~~

For two independent uniform binary polynomials $f,g$ of length $n$ put

~~~math
     C_i=\Pr\{(T-x)^i\mid f-g\bmod p\},\qquad
     d_k(p,x)=\frac1n\ln\frac{C_1^k}{C_k}.
~~~

Let $L_k=(\ln\rho_k)_+$ for the [series of minimum collision ratios](the-radius-of-the-series-of-minimum-collision-ratios.md). Its definition allows arbitrarily large primes relative to the word length. Equivalently write $`C_i(m;P)=\Pr\{P^i\mid f-g\}`$ over the integers at length $m$, with $P$ any monic irreducible unit polynomial having nontorsion roots. Then

~~~math
        L_k=\sup_{P,m}
          \left(\frac1m\ln\frac{C_1(m;P)^k}{C_k(m;P)}\right)_+ .
~~~

**Theorem.** For every fixed order $k\ge2$ the following hold.

* For each fixed $\lambda>L_k$, the number of pairs $(p,x)$ in (1) with $d_k(p,x)>\lambda$ at bit length $n$ is
  $O((\ln n)\exp(2n(\ln2-\lambda)/k))$ for all sufficiently large $n$. The same upper bound holds for all orders of $x$ exceeding $2n^2$.
* For each fixed $0<\lambda<L_k$, a positive proportion of $n$-bit primes have an $x$ in (1) with $d_k(p,x)>\lambda$, for **every sufficiently large** $n$. The proportion may depend on $k,\lambda$.

In particular, letting $M_k(p)=\max_x(d_k(p,x))_+$ in (1), with empty maximum zero, we have

~~~math
      \boxed{\displaystyle L_k=\inf_{\mathcal S}
                  \limsup_{\substack{p\to\infty\\p\in\mathcal S}}
                              M_k(p),}                               \tag{2}
~~~

where $\mathcal S$ ranges over sets of primes of relative density one. The two bounds also imply (2) along any unbounded sequence of bit lengths if density one is required within those lengths. The first removes $o(2^n/n)$ primes at each length for any fixed positive slack above $L_k$. The second survives deletion of that many primes. For (2) over all primes, apply the first separately at each slack and take the infimum. A set of relative density one omits $o(2^n/n)$ primes from each dyadic interval by the prime number theorem.

The [full-length test](#three-probabilities-at-full-bit-length) gives the implication for the positive gap using only two ordinary probabilities and one higher order probability, all at the same prime.

## Counting pairs of differences

We prove the first bound for $k\ge2$. Assume $0<\lambda<\ln2$ since $C_k\ge2^{-n}$ by identical pairs. Write $V=C_1$. A nonzero difference giving an ordinary collision has an irreducible factor $P$ which vanishes at $x$ modulo $p$. Choose the first such factor in a fixed ordering, after removing powers of $T$ and adjusting the sign. Its leading and constant coefficients are units since the extreme nonzero coefficients of a difference are signs. It cannot be cyclotomic since an order $r$ with $\varphi(r)\le n$ has $r\le2n^2$. Assign zero differences to the first available label among those occurring for nonzero differences. At a pair with $d_k(p,x)>\lambda$ a label must exist because identical pairs alone would give negative $d_k$.

The probability mass assigned to any label $P$ is at most $C_1(n;P)$. Since $C_k(n;P)\le C_k$, the definition of $L_k$ gives

~~~math
            C_1(n;P)^k\le e^{n L_k} C_k
                              \lt e^{-n(\lambda-L_k)}V^k .
~~~

Consequently for two independent differences the probability of two **nonzero** ordinary collisions with different labels is at least

~~~math
          V^2(1-e^{-n(\lambda-L_k)/k})-2^{1-n}V
                            \ge \tfrac12 e^{-2n(\ln2-\lambda)/k}
~~~

eventually. Here $V>\exp(-n(\ln2-\lambda)/k)$ by identical pairs in $C_k$.

For a fixed pair of nonzero differences form the monic polynomial $A$ which is the product of all their distinct irreducible factors, omitting $T$. A pair with distinct labels forces a double root of $A$ modulo $p$, so $p$ divides its nonzero integer discriminant. The degree is at most $2n$ and $M(A)\le n$ by Parseval, Jensen and multiplicativity of Mahler measure. Squaring the Vandermonde determinant and bounding each row by its length gives

~~~math
               \ln|\mathop{\mathrm{disc}}A|\le
                  2n\ln(2n)+4n\ln n .
~~~

In fact the number of pairs contributed is $O(\ln n)$. If $t$ distinct roots are double modulo $p$, the Sylvester matrix of $A,A'$ has nullity at least $t$ modulo $p$ by their common factor. Thus $p^t$ divides the discriminant, by integer row and column reduction. Sum over the primes, using $\ln p\ge(n-1)\ln2$. The cases with fewer than two factors contribute nothing. Averaging over the two differences and retaining the $V^2$ term gives the stronger bound

~~~math
            \sum_{p,x:\ d_k(p,x)>\lambda} C_1^2\ll\ln n
                         \qquad(\lambda>L_k).                         \tag{*}
~~~

The sum is over the stated bit length and orders greater than $2n^2$. The lower bound on $V$ proves the first assertion.

## Repeating an integer table before reduction

Fix a monic irreducible unit polynomial $P$ of degree $d$ with nontorsion root $\alpha$ and $H=\ln M(P)<1/2$. Choose a fixed word length $m$. We will realize the limiting normalized logs of its collision probabilities at every large bit length $n$. A finite collection of orders may be used at once.

Take either of the two largest primes $b$ at most $n/m$. Both are $(1+o(1))n/m$ by the prime number theorem. For sufficiently large $n$ the polynomial $Q_b(T)=P(T^b)$ is irreducible for both choices. Indeed, if $\beta^b=\alpha$ has degree $e<b$ over $\mathbb Q(\alpha)$ then $u=N_{\mathbb Q(\beta)/\mathbb Q(\alpha)}(\beta)$ satisfies $u^b=\alpha^e$. Since $b$ is prime, Bézout produces a unit $\gamma$ in $\mathbb Q(\alpha)$ with $\gamma^b=\alpha$. Its log measure is at most $H/b$, impossible for nontorsion units of fixed bounded degree as $b$ grows. This is the [norm argument for repetition (5)](the-radius-of-the-series-of-minimum-collision-ratios.md#repeating-a-finite-table-at-every-long-length), using coprimality with the finitely many small primes.

The [residue class identity (6)](the-radius-of-the-series-of-minimum-collision-ratios.md#repeating-a-finite-table-at-every-long-length) gives for $s=n-bm=o(b)$

~~~math
      C_i(n;Q_b)=C_i(m;P)^{b-s} C_i(m+1;P)^s,\qquad
      \frac{\ln C_i(n;Q_b)}n=\frac{\ln C_i(m;P)}m+o(1).               \tag{3}
~~~

The same holds on the first $n/k$ positions with length $m/k$ on the right if both $n,m$ are multiples of a fixed $k$. Indeed the number of longer classes is then $s/k$.

## Keeping the probability after reduction

For a positive proportion of the $n$-bit primes, $P$ has a root $y$ in (1). Here we use [the prime ideal count in a dyadic interval](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval) with the square root of $\alpha$ adjoined. The relative degree is at most two and $2H<1$. Specifically, in the fixed field $\mathbb Q(\alpha,\sqrt\alpha)$, the total log weight of degree-one primes over $(X,2X]$ is $X+o(X)$ by the [prime ideal theorem](https://arxiv.org/pdf/1508.00887#page=2). The roots of order at most $\sqrt p$ cost at most

~~~math
    2\sum_{t\le\sqrt{2X}}\ln|N_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^t-1)|
                       \le 2HX+O_P(\sqrt X).
~~~

Reduction gives a square and hence order at most $(p-1)/2$. Only boundedly many prime ideals lie above each prime, giving the assertion.

Discard primes with $p-1$ divisible by both choices of $b$. This costs $O_m(2^n/n^2+1)$ integers. For each retained prime take a choice with $\gcd(b,p-1)=1$ and $x^b=y$. Thus $x$ is a root of $Q_b$ with exactly the same order as $y$.

We now compare the collision probabilities for a reading of length $l\le n$ and order $i$ in our finite list. The integer probability $C_i(l;Q_b)$ is a lower bound for the modular probability. Consider a fixed difference $h$ which fails divisibility by $Q_b^i$ over the integers. Some Taylor coefficient $h_j(T)=[u^j]h(T+u)$, with $j<i$, has $h_j(\beta)\ne0$, by irreducibility and separability. Any additional modular collision forces $p$ to divide this nonzero norm. Its log absolute value is at most

~~~math
       d b\, i\ln(n+1)+n H=O_{P,m,i}(n\ln n)
~~~

by the coefficient sum bound $(n+1)^i$ and $M(Q_b)=M(P)$. Thus each such difference can contribute at $O_{P,m,i}(\ln n)$ primes for each choice of $b$.

Weighting by the actual probabilities of the differences, the sum of the additional probabilities over the retained primes is $O_{P,m,i}(\ln n)$. Outside $O_{P,m,i}(2^n\ln n/n^3)$ more primes, the increase is at most $n^3 2^{-n}$. Since $C_i(l;Q_b)\ge2^{-l}$, the change in the logarithm is at most $\ln(1+n^3)$. This holds simultaneously for the fixed list, for both choices of $b$ and for both lengths in (3) when used. We retain a positive proportion of primes at each sufficiently large bit length.

## The lower bound for the radius

Fix $0<\lambda<L_k$ and choose $m,P$ giving a strictly larger normalized log ratio. We have $-\ln C_1(m;P)<m(\ln2)/k$ by identical pairs. The [truncated Gaussian bound (2)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) gives $-\ln C_1(m;P)\ge m\Phi_{\pi^2}(H)$ by the power basis and Jensen on the monic residuals. In fact $\Phi_{\pi^2}(1/2)>(\ln2)/2$. To see this put $z=\pi/(2\sqrt{e-1})>7/6$. Using the Gaussian integral in the denominator of the defining ratio gives

~~~math
    \Phi_{\pi^2}(1/2)\ge\tfrac12+\ln\mathop{\mathrm{erf}}(z)
                  >\tfrac12+\ln(7/8)>(\ln 2)/2 ,
~~~

where $`1-\mathop{\mathrm{erf}}(z)\le e^{-z^2}/(z\sqrt\pi)<1/8`$ by integration of the Gaussian tail. Thus $H<1/2$ by monotonicity, even for $k=2$. Apply (3) and the probability comparison at orders one and $k$. The strict margin survives for every sufficiently large $n$, proving the second bound.

## Three probabilities at full bit length

The [three-count test](three-binary-collision-counts-and-one-extra-ordinary-collision.md#a-comparison-at-two-lengths-in-the-same-prime-cycle) can now be restricted as follows. For $k$ a power of two and $n$ a multiple of $k$ use the full $n$-bit word and its first $n/k$ positions. Let $U,V$ denote ordinary collision probabilities on the short and full words respectively. Let $W=C_k$ on the full word.

Uniform growth is equivalent to the following assertion for some $0<\delta<1$. For every sufficiently large power of two $k$, there are arbitrarily large multiples $n$ of $k$ such that, at a fraction $1-o(1)$ of the $n$-bit primes, every multiplier in (1) satisfies

~~~math
                     U^{k^2}\ge V^{k+1}
                   \quad\Longrightarrow\quad
                       W\ge V^{k+1-\delta}.                           \tag{4}
~~~

The fraction tends to one as $n$ grows along the chosen sequence at each fixed $k$. The sequence of lengths may itself consist only of powers of two.

Under growth the stronger conclusion $W\ge V^k$ holds everywhere for large $k$. Under failure take $1-\delta<\theta<1$ in [the examples (3)](three-binary-collision-counts-and-one-extra-ordinary-collision.md#why-a-fixed-saving-suffices). For arbitrarily large powers of two $k$ this supplies a fixed $m$ divisible by $k$ and a fixed $P$ with $H<1/2$, for which the hypothesis is strict and the conclusion fails strictly in characteristic zero. The two lengths in (3) and the weighted probability argument preserve both strict comparisons at a positive fraction of primes of **every** sufficiently large bit length divisible by that $k$. This contradicts the assertion. We have not proved the fixed saving in (4).

## An ordinary average over all the primes and multipliers

Let $\mathcal P_n$ be the set of $n$-bit primes. The weighted estimate (*) gives an exact limit for the average of the largest ratio including the option one,

~~~math
       \lim_{n\to\infty}\frac1n\ln\left(
             \frac1{|\mathcal P_n|}\sum_{p\in\mathcal P_n}e^{nM_k(p)}
                                    \right)=L_k .                      \tag{5}
~~~

Indeed for $d_k>\lambda>L_k$, identical pairs give $C_1^k/C_k\le2^n C_1^2$. Hence all such ratios together, even summed over the multipliers, contribute $O(n\ln n)$ to the average by (*) and the prime number theorem. The remaining maximum is at most $e^{n\lambda}$. The second part of the theorem gives the matching lower rate for $L_k>0$, and the option one suffices otherwise.

The same limit holds **without taking a maximum**. In fact there is an exact formula for two lengths. Fix integers $s\ge1$, $k\ge2$, $r\ge2s$. Put $n=sj$. Write $U$ for the ordinary collision probability on the first $j$ positions, retaining $C_k$ for the full length $n$. Put

~~~math
  \begin{aligned}
        A_{s,k,r}(n)
         &=1+\frac1{|\mathcal P_n|}
            \sum_{p\in\mathcal P_n}
            \sum_{\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2}
                              \frac{U^r}{C_k},
        \\ T_{s,k,r}&=\sup_P\sup_{l\ge1}
             \left(\frac1{sl}\ln\frac{C_1(l;P)^r}{C_k(sl;P)}\right)_+ .
  \end{aligned}
~~~

The supremum runs over the same polynomials as before and positive lengths $l$. Then

~~~math
       \boxed{\displaystyle
         \lim_{j\to\infty}\frac{\ln A_{s,k,r}(sj)}{sj}=T_{s,k,r}.}     \tag{6}
~~~

For the lower bound consider any strictly positive contribution to the supremum. It requires $-\ln C_1(l;P)<sl(\ln2)/r\le l(\ln2)/2$ by identical pairs in $C_k$. Hence $H_P=\ln M(P)<1/2$ as above. Repeating the length $sl$ table and reducing it at the two lengths as in (3), with $s$ the fixed ratio of lengths in place of $k$, proves the lower bound. This argument works with any fixed derivative order.

For the upper bound put $U'=U-2^{-j}$ and use $U^r\le 2^{r-1}(2^{-jr}+(U')^r)$. The diagonal term contributes $O_r(2^{2n-jr})=O_r(1)$ after averaging. For each $(p,x)$ label the nonzero short differences that collide at $x$ by irreducible factors as above. Write $u_P$ for the mass at label $P$. For pairs where no $u_P$ reaches $U'/2$, the proof of (*) shows $\sum_{p,x}(U')^2\ll\ln n$ over these pairs. Indeed two distinct labels occur with probability at least $(U')^2/2$, and the discriminant bound holds also at length $j$. Thus these pairs contribute at most $O_r(n\ln n)$ to the average.

For the remaining pairs with $U'>0$ choose $P$ with $u_P\ge U'/2$. We have $u_P\le C_1(j;P)$ and $C_k\ge C_k(n;P)$, hence

~~~math
             (U')^r/C_k\le 2^r \exp(n T_{s,k,r}).
~~~

For each fixed $B>0$, labels with $H_P\le B$ give at most $\exp(o_B(j))$ possible multipliers per prime. Indeed the [count of bounded-measure polynomials (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) gives $\exp(O_B(j/\ln(2j)))$ polynomials of degree at most $j$, with at most $j$ roots each. This part is therefore within the required rate.

For labels with $H_P>B$, the [Gaussian lattice bound on difference probabilities](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#the-endpoint-derivative) at order one gives

~~~math
             u_P\le C_1(j;P)\le
                  \exp(-j(\ln2-\delta_B)),\qquad
                      \delta_B=O(\exp(-c e^{2B})).
~~~

Here the minimum log covolume per rank of the relation lattice is at least $H_P$ by Jensen on echelon rows. At any fixed prime $\sum_x U'\le j$, since each nonzero short difference has at most $j$ roots. Thus the large-measure part contributes at most

~~~math
                   2^n j\, 2^{r-1}
                      \exp(-(r-1)j(\ln2-\delta_B))
~~~

before the fixed factor $2^{r-1}$ from the initial split. Since $r-1\ge s$, its upper exponential rate per $n$ tends to at most zero as $B\to\infty$. This proves (6) on taking the limits in that order.

In particular $A_k(n)=A_{1,k,k}(n)$ has exact rate $L_k$. Apply the [growing order criterion (1)](a-quantitative-test-for-binary-collisions-at-growing-orders.md#an-allowed-error-and-the-length-where-it-matters). Uniform growth is equivalent to

~~~math
       \lim_{\substack{k\to\infty\\k\text{ a power of two}}}
          k\ln k\cdot\liminf_{n\to\infty}\frac{\ln A_k(n)}n=0.         \tag{7}
~~~

One may replace the inner lower limit by the upper limit, or take it only along powers of two. All sums in this test are finite with positive rational summands. The limits are in the indicated order. Estimating the main contribution from the remaining slow multipliers in (6) is still open.
