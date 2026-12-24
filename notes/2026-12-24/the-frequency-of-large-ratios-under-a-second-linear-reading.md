# The frequency of large ratios under a second linear reading

One can choose three lists of integer weights before seeing the prime, multiplier, auxiliary modulus or set of positions. Their median collision ratio has a sharp threshold in the auxiliary modulus. The same lists work for every set of retained positions.

These checks use linear recurrences of bounded order. The proof does not give the conclusion for the specific weights $2^i$ of [the binary second reading](a-second-binary-reading-at-the-full-prime-width.md).

## A uniform formula

Take an $n$-bit prime $p$, $`x\in\mathbb F_p^\times`$, and any subset $I$ of the positions $0,\ldots,n$. For independent uniform binary words on $I$ let $`d_i`$ be the first minus the second bit. Write

~~~math
   C_I=\Pr\left(\sum_{i\in I}d_ix^i=0\bmod p\right),
   \qquad K_I=2^{|I|}C_I .
~~~

For $j$ in $0,\ldots,n$ outside $I$, let $`Q_{I,j}`$ be the probability of hitting $x^j$ divided by $`C_I`$. Appending the bit at $j$ gives

~~~math
       K_{I\cup\{j\}}=K_I(1+Q_{I,j}),\qquad 0\le Q_{I,j}\le1 .
~~~

The upper bound follows by Cauchy–Schwarz on a translated probability mass function. For integer weights $`a_i`$ and a prime $q$ impose also $`\sum_{i\in I}d_i a_i=0\bmod q`$ in the denominator and target $`a_j\bmod q`$ in the numerator. Use $`K_I(a,q)`$ and $`Q_{I,j}(a,q)`$ for these joint statistics. The same identity and bounds hold.

**Theorem.** There are absolute constants $c>0$ and $b\ge1$ with the following property. For every sufficiently large $n$ one can fix three lists, each of the form

~~~math
              a_i=\sum_{s=1}^b u_s v_s^i,\qquad
              0\le u_s,v_s\lt 2^n,\qquad 0\le i\le n ,              \tag{1}
~~~

with $v^0=1$. For **every** prime $`2^{n/2}\le q\le 2^n`$, at least two of the lists satisfy, simultaneously for all $p,x,I,j$ as above,

~~~math
 \begin{aligned}
     K_I(a,q)&=\left(1+\frac{K_I-1}{q}\right)(1+O(2^{-cn})),
     \\ Q_{I,j}(a,q)&=\frac{Q_{I,j}K_I}{K_I+q-1}+O(2^{-cn}).
 \end{aligned}                                                       \tag{2}
~~~

The exceptional set of $q$ for **each individual list** has size at most $2^{n/8}$. Independent uniform choices of all the parameters in (1) succeed with probability $`1-2^{-\Omega(n)}`$. The order $b$ from the proof can be very large.

In particular write $`R_{I,j}(q)`$ for the median of the three ratios. For any fixed $`0<\tau<1`$ put

~~~math
              W=1+(Q_{I,j}/\tau-1)K_I .
~~~

Within the indicated prime range the inequality $`R_{I,j}(q)>\tau`$ holds below $`W-O_\tau(2^{-cn}K_I)`$ and fails above $`W+O_\tau(2^{-cn}K_I)`$. This follows by solving (2) with $\tau$ shifted by the error in each direction. Thus a count of large ratios differs from the number of primes below $W$ in the range by at most $`O_\tau(1+2^{-cn}K_I)`$. For one individual list add at most $2^{n/8}$ to the error.

## Removing one position recovers the collision count at every slow multiplier

Let $B$ be the first $n$ positions. Write $`K=K_B`$, $`g=-(\ln C_B)/n`$ and $`Y_n`$ for the number of distinct ordinary binary sums there. For each $j\in B$ let $`M_j`$ count the primes in the theorem with $`R_{B\setminus\{j\},j}(q)>1/3`$. Along **any** sequence with $g\to0$, uniformly over the primes and multipliers,

~~~math
                M_j=(1+o(1))\frac K{\ln K}
                 \quad\text{for all but }o(n)\text{ positions}.      \tag{3}
~~~

In fact all but $o(n)$ positions work simultaneously at every prime modulus from $2^{n/2}$ to $(1-o(1))K$. The mean, median and maximum of $`M_j`$ each have the asymptotic in (3). These count asymptotics hold also for any one list alone.

To prove this, put $`a'_j=\Pr(d_j\ne0\mid\sum_{i\in B} d_ix^i=0)`$. Partition the returns by whether $`d_j`$ vanishes. Then

~~~math
       K_{B\setminus\{j\}}=(1-a'_j)K,\qquad
       Q_{B\setminus\{j\},j}=\frac{a'_j}{1-a'_j},\qquad a'_j\le1/2 .
~~~

The bound follows from $Q\le1$. Thus the threshold $W$ at $1/3$ is exactly $`1+(4a'_j-1)K`$, always at most $1+K$. Moreover

~~~math
               \frac1n\sum_{j\in B}(1/2-a'_j)\le\sqrt{g/2}.
~~~

Indeed the number $S$ of nonzero digits without conditioning is binomial with parameters $n,1/2$. For $t>0$, restrict the expectation of $\exp(t(n/2-S))$ to ordinary returns and apply Jensen there. This gives

~~~math
      e^{-ng}\exp\left(t\sum_{j\in B}(1/2-a'_j)\right)
                    \le \cosh(t/2)^n\le e^{nt^2/8}.
~~~

Optimize in $t$. Therefore all but $O(ng^{1/4})$ positions have $W\ge 1+(1-4g^{1/4})K$. Now $K=2^{n-o(n)}$ and the prime number theorem gives (3) by the uniform threshold estimate. The upper threshold for every position gives the mean and maximum assertions.

For any $n$-bit prime and multiplier of order at least $n$, let $M$ count the primes $q$ accepted at **some** position. Unconditionally

~~~math
     M \ll \frac{2^n}{n}
         \exp\left[-\left(\tfrac94-o(1)\right)n
                         \left(\frac{\ln\ln n}{\ln n}\right)^3\right].
~~~

Indeed the upper threshold $1+K+O(2^{-cn}K)$ holds for every position with the same absolute constant. Apply the [degree bound for Rényi entropy of order two](the-degree-correction-in-the-finite-prime-bound.md#a-lower-bound-at-every-multiplier) to $g$ and use the prime number theorem. For any one list the $2^{n/8}$ possible exceptional primes are common to all positions and are absorbed by this bound.

Replacing the vanishing exponent in this last bound by a positive constant is equivalent to uniform exponential growth. The same equivalence holds with the median of $`M_j`$ in place of $M$. Indeed failure gives a sequence with $g\to0$ by $`C_B\ge1/Y_n`$, and growth implies $g$ bounded away from zero by the elementary packing argument below.

## The full endpoint and uniform growth

For the first $k$ positions write $`K_k,Q_k,R_k`$ with the next position $j=k$. Fix lists as in the theorem. Put

~~~math
       N(p,x)=\#\{q\text{ prime}:2^{n/2}\le q\le2^n,\ R_n(q)>1/2\}.
~~~

Uniform exponential growth means the number of ordinary binary sums $`Y_n`$ on the first $n$ powers is at least $2^{\gamma n}$ for some $\gamma>0$ for all sufficiently large $n$, every $n$-bit prime, and every multiplier of order at least $n$. It is equivalent to the existence of some $\eta>0$ such that

~~~math
                       N(p,x)\le2^{(1-\eta)n}                         \tag{4}
~~~

for all these $p,x$. One can use any one of the three lists alone in (4). More precisely the two possibilities have the following implications.

* Under growth there is $\eta>0$ such that for all such $p,x$ and every $q\ge 2^{(1-\eta)n}$ in the range, $`R_{I,j}(q)\ll 2^{-\eta n}`$ for **all** subsets $I$ of the first $n$ positions and every allowed $j$.
* Under failure, for each $`0<\delta<1/4`$ and all large $n$, at a positive fraction of the primes there are $`\gg_\delta n`$ generators of a common subgroup of order in $(\sqrt p,(p-1)/2]$ with

~~~math
         R_k(q)>1-\delta\qquad
         ((1-\sigma)n\le k\le n,\quad 2^{n/2}\le q\le2^{(1-\delta)n})
                                                                         \tag{5}
~~~

simultaneously, for some $\sigma>0$ depending on $\delta$ and all primes $q$ there. The prime number theorem and the individual exception bound then disprove (4) for every $\eta>0$ by taking $`\delta<\eta`$.

For the first implication take a largest ordinary fiber $A$ on the first $n$ positions, of size at least $`2^n C_n=K_n`$. The integer vectors in $A+2A+\cdots+2^{t-1}A$ using **scalar dilates** have one common reading at $x$ and number $`|A|^t`$ by bit uniqueness. Adding one binary representative of each ordinary value gives disjoint translates in the box from $0$ to $2^t$ in each coordinate. Thus

~~~math
             Y_n\le(1+2^{-t})^n C_n^{-t}.
~~~

Under growth take $t$ fixed with $`\log_2(1+2^{-t})<\gamma/2`$. Then $`K_I\le K_n\le 2^{(1-\gamma/(2t))n}`$ for all the indicated sets. Use (2) with $`0<\eta<\min(c,\gamma/(4t))`$.

For (5), under failure take a fixed nontorsion algebraic unit $\alpha$ of arbitrarily small positive log Mahler measure $H$ by the [common lift](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients). At that unit $`Y_m\le e^{mH}(1+2m)^D`$ for $D=\deg\alpha$ by [embedding packing](a-sharp-transition-for-the-weighted-middle-power.md#the-sharp-law-on-a-long-reduction). Cauchy–Schwarz gives $`C_m\ge1/Y_m`$. Since $`C_{m+1}/C_m=(1+Q_m)/2`$, for $H$ sufficiently small there are arbitrarily large $m$ with $`Q_m>1-\delta/2`$ at the unit. Otherwise the product would eventually decay faster than that lower bound.

Freeze such a large $m$. The [interleaved rows and preservation of their entire partition](one-ratio-of-three-digit-counts-shared-by-many-generators.md#an-exact-product-on-many-residue-classes) give $`Q_k=Q_m(\alpha)`$ throughout $(1-\sigma)n\le k\le n$ and $`Y_n\le e^{3Hn}`$ at the [stated primes and generators](one-ratio-of-three-digit-counts-shared-by-many-generators.md#choosing-the-same-subgroup-at-a-positive-fraction-of-primes). In that argument use the binary difference weight $1/2$ and the order cutoff $\sqrt p$. Indeed each stride $r$ in (9) there has $\lfloor k/r\rfloor=m$ throughout this interval for sufficiently small fixed $\sigma$, and the norm exclusion through $(m+1)r$ costs $`O_\alpha(n\ln n)e^{6Hn}`$ primes. Choose $`3H<(\delta/4)\ln2`$ and decrease $\sigma$ to at most $\delta/4$. Then

~~~math
         K_k\ge 2^k/Y_n\ge2^{(1-\delta/2)n}.
~~~

Now (2) proves (5). The unconditional estimate (4) is open.

## Anti-concentration of a long linear combination

We first prove an estimate independent of the orbit. On the signed cube $`\{-1,0,1\}^{n+1}`$ take any law $\mu$ with largest point mass at most $2^{-n/4}$. Let $`D_1,\ldots,D_l`$ be independent samples. Given any $A>0$, for every sufficiently large fixed $l$ depending on $A$, all sufficiently large $n$, every prime $q\ge2^{n/2}$ and nonzero $`z_s\in\mathbb F_q`$,

~~~math
          \Pr\left(\sum_{s=1}^l z_sD_s\in\{-1,0,1\}^{n+1}
                         \bmod q\right)\le 2^{-An}.                 \tag{6}
~~~

To see this, expose one vector by coordinates. Call a step active if, given the past, the largest next probability is at most $1-\epsilon$. There are constants $\kappa,\epsilon>0$ such that at least $\kappa n$ steps are active except with probability $`\le2^{-n/10}`$. Indeed predict the most probable symbol deterministically at each step. Choose $\kappa$ small enough that the number of strings with at most $2\kappa n$ prediction errors is bounded by

~~~math
                  \sum_{t\le 2\kappa n}\binom{n+1}t2^t\le 2^{n/8},
~~~

using the binomial bound. Their positions and alternative symbols determine the string. The probability of at least $\kappa n$ errors at inactive steps is at most $2^{n+1}\epsilon^{\kappa n}$ by conditioning successively on each prescribed set of steps. Take $\epsilon$ small enough and use the point mass hypothesis.

Now expose the $l$ columns in parallel by rows. Except with probability at most $2^l2^{-nl/20}$ at least half the columns have $\kappa n$ active steps each. Consequently at least $\kappa n/8$ rows have at least $\kappa l/8$ active entries, by counting all active entries. Whether a row qualifies is known before exposing it.

In such a row, given the past, the entries are independent. Each active entry has two symbols of masses at least $\epsilon/2$ (take $`\epsilon<1/3`$). Thus its scaled characteristic function at $`t\in\mathbb F_q`$ has modulus at most $`\exp(-c_\epsilon\|ut/q\|^2)`$ for some $u\ne0$ given by the scaled difference of the two symbols. Here the norm denotes distance to the nearest integer. This follows by expanding the squared modulus and keeping this pair in the deficit from one. With $h$ active entries, Fourier inversion and Hölder bound the largest row-sum mass by

~~~math
       \frac1q\sum_{t=0}^{q-1}\exp(-c_\epsilon h\|t/q\|^2)
                           \ll_\epsilon h^{-1/2}+q^{-1}
~~~

since each $u$ permutes the frequencies. Thus at each qualifying row the conditional chance of a signed value is at most $C/\sqrt l$ for large $n$. Multiply this bound at the first $\lceil\kappa n/8\rceil$ qualifying rows, bounding the probability that they all occur and all succeed by successive conditioning. Together with the exception bound this proves (6) on taking $l$ large.

## High moments for a random linear form

Fix $p,x,I,q$. Let $\mathcal D$ consist of the signed vectors supported on $I$ with $`\sum_i d_i x^i=0\bmod p`$. Put $`w(d)=2^{-|\mathrm{supp}(d)|}`$. Then $`K=K_I=\sum_{\mathcal D} w(d)`$ by counting binary pairs. Fix $\rho>0$ small enough that there are at most $2^{n/16}$ signed vectors with fewer than $\rho n$ nonzero entries, again by the binomial bound. First handle the dense vectors, those with at least $\rho n$ nonzero entries.

For uniform $`a\in\mathbb F_q^{n+1}`$ put

~~~math
       S(a)=\sum_{\substack{d\in\mathcal D\\d\ \mathrm{dense}}}
                w(d)\left({\bf1}_{a\cdot d=0}-1/q\right).
~~~

For some fixed even $s$ we claim

~~~math
             \mathbb E S(a)^s \ll_s 2^{-12n}(1+K/q)^s.               \tag{7}
~~~

In the expansion take a tuple of rank $r$ over $`\mathbb F_q`$, with $h=s-r$. If any column lies outside the span of all the others its factor is independent and centered, so the expectation vanishes. In all cases the expectation in absolute value is at most $2^s q^{-r}$. Indeed retaining the zero tests on a subtuple of rank $r'$ gives $q^{-r'}$ and the omitted tests give a factor $1/q$ each, with at least $r-r'$ omissions.

Choose $r$ basis columns from the tuple. For each remaining column its coefficients in this basis range over a bounded list depending only on $s$. They are obtained by solving a nonsingular signed $r$ by $r$ system with signed right side, reduced modulo $q$. Thus the number of coefficient patterns is $`O_s(1)`$. For each pattern the basis columns determine the rest. Summing over the basis columns, the contribution is bounded by

~~~math
                        O_s((K/q)^r 2^{-\rho n h}) .                  \tag{8}
~~~

Choose an integer $`H_0`$ with $`\rho H_0\ge 12`$. This proves the desired bound for $`h\ge H_0`$. In the remaining nonzero terms $`1\le h<H_0`$. Take $s$ so large that $r\ge48$. If $`K<2^{n/4}`$ then (8) suffices since $K/q\le2^{-n/4}$.

Otherwise let $\mu(d)=w(d)/K$ on $\mathcal D$, including zero. Its point masses are at most $2^{-n/4}$. Every basis column occurs with nonzero coefficient in at least one remaining column, by the vanishing condition above. Some remaining column therefore uses at least $r/h$ basis columns. Enlarge $s$ so that this exceeds the threshold of (6) with $A=12$. When summing over the basis, drop independence in the linear algebra sense and sample the $r$ columns independently from $\mu$. Even allowing all other constraints to be dropped, (6) bounds by $2^{-12n}$ the probability that this specified combination is signed. This supplies the required factor in the sum over the basis, proving (7).

## A bounded number of geometric sequences suffices

For now choose all parameters in (1) uniformly and independently modulo $q$. Fix at most $s$ signed vectors with rank $r$ and take their basis polynomials $`P_1,\ldots,P_r`$ whose coefficients are the basis vectors. As the $`v_t`$ are chosen, expose the vectors

~~~math
                          (P_i(v_t))_{i=1}^r .
~~~

Until their span is full the conditional probability of no increase in rank is at most $n/q$. A nonzero linear functional annihilating the current span gives a nonzero polynomial of degree at most $n$. Thus failure of full span after $b$ choices has probability at most $2^b(n/q)^{b-s+1}$ by summing over positions of failed steps before full rank.

Conditional on success, the independent $`u_t`$ give uniform readings of all $r$ basis vectors, exactly as for uniform $a$. Hence each centered product in (7) changes in expectation by at most $2^{b+1}(n/q)^{b-s+1}$. The sum of the product weights is at most $K^s\le 2^{(n+1)s}$. Taking $b=4s+40$ preserves (7). Finally uniform integer parameters in (1) have joint residue probabilities at most $2^{2b}$ times the uniform ones, so the same bound with a changed constant holds for the even moment.

Markov's inequality gives

~~~math
     |S(a)|\le2^{-n/s}(1+K/q)
~~~

except with probability $`O_s(2^{-11n})`$ for each choice. There are at most $2^{4n+1}$ choices of $p,x,I,q$, so this holds simultaneously for all choices and all three lists with exponentially high probability.

## Removing the sparse exceptions

For one list and one nonzero sparse signed vector $d$, the polynomial in the parameters giving $a\cdot d$ is nonzero of total degree at most $n+1$. Over the integers the probability it vanishes is at most $(n+1)2^{-n}$ by the polynomial zero bound on a grid. This bound follows by induction on the number of variables, separating the leading coefficient in the last variable and then counting roots there. With high probability no such integer vanishes for any list. Each has absolute value at most $b(n+1)2^{n(n+1)}$, hence at most $`O_b(n)`$ prime divisors in our range. This bounds the total number of exceptional primes per list by $`O_b(n)2^{n/16}\le2^{n/8}`$.

For any given prime $q$, the probability one list has a nonzero sparse return modulo $q$ is at most

~~~math
                 2^{n/16} 2^{2b}(n+1)/q
~~~

by the same polynomial bound modulo $q$. Indeed one of the signed coefficients is nonzero there. By independence the probability that some prime is exceptional for two lists is at most

~~~math
          O_b\left(n^2 2^{n/8}\sum_{m\ge 2^{n/2}}m^{-2}\right)
                              =2^{-\Omega(n)} .
~~~

At every nonexceptional prime for the list, only the zero vector contributes among sparse vectors. The centering terms for the other sparse vectors have total absolute value at most $2^{n/16}/q$. With the dense bound this proves the first formula of (2), since $1+(K-1)/q$ is comparable to $1+K/q$. Dividing that formula for $`I\cup\{j\}`$ by the one for $I$ and subtracting one proves the second. This completes the proof.
