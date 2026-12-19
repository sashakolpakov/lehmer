# Calibrating the Abel mean with coprime rational bases

A large scalar can step across the middle of the four-digit profile with a log increment much larger than the error we want to measure. Here a single list of pairwise coprime integers makes the last index fall within $o(d)$ of the predicted cap in log count. The Abel mean at this index and the one at twice the actual first crossing both have a positive margin.

A second improvement comes from separating the two sources of error in residue entropy. The cyclotomic part is paid once for the **whole list**, even when the product of the moduli is much too big to fit in a single volume estimate. Only the dimension error has to be paid in each batch.

## The finite test

Assume failure of uniform growth and take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) at primes $p$ of bit length $n=2^j$. Let $B$ be the binary sums on the first $n$ powers of the selected multiplier $y$, starting at exponent zero. A dot denotes scalar multiplication. Put

~~~math
 \begin{aligned}
     S&=\ln|B|,\qquad \rho=S/n,\qquad T=\ln(1/\rho),
                      \qquad Q=2S-\ln|B+y^n\cdot B|,
     \\ \lambda&=S/d,\qquad \Xi=d+Q\rho/T,\qquad
                     \Omega=\Xi+\sqrt{dQ\rho}.
 \end{aligned}
~~~

Here $d$ is the degree of the lifting unit $\beta$ with minimal polynomial $P$. We give a way to specify $d$ in the prime field below. For coprime integers $a>b\ge1$ define

~~~math
 \begin{aligned}
   f(l)&=\ln|b^l\cdot B+a^l\cdot B|-S,\qquad
       m=\min\{1\le l\le n:f(l)\ge S/2\},
   \\ A_v&=\frac1v\sum_{l=1}^{v-1}(1-1/v)^{l-1}
                      \left(f(l)-\frac lv f(v)\right).
 \end{aligned}
~~~

Take any even $N\asymp\sqrt\lambda$. Write $L=\lambda/N$, $R=\lfloor L/100\rfloor$ and $D=\mathrm{lcm}(1,\ldots,R)$. Use the list

~~~math
       a_i=1+D\left(\left\lfloor\frac{e^L-1}{D}\right\rfloor+i\right),
                                      \qquad 1\le i\le R .
~~~

**Theorem 1.** For each fixed $0<\epsilon<1/4$ one can retain at least $(1-\epsilon)R$ indices so that **every pair** $a>b$ from the retained list satisfies

~~~math
 \boxed{\begin{aligned}
     &0\lt Nd\ln a-S=o(d),\qquad 2m\in\{N,N+2\},
     \\ &\frac{d^2}{\Xi}\ll A_N\ll\Omega,\qquad A_{2m}\gg d^2/\Xi .
 \end{aligned}}                                                       \tag{1}
~~~

The lower constants can depend on $\epsilon$. They can be taken proportional to $\epsilon$ for all sufficiently large indices depending on $\epsilon$.

In particular, in the range $Q\rho\ll dT$ the calibrated mean is at least of order $d$. At $Q\rho\asymp dT$ the upper bound is of order $d\sqrt T$. The preceding [argument with pairs of primes](a-rational-base-with-a-larger-first-crossing-abel-mean.md) used $d^2/\Omega$ on the lower side. Here the calibration removes the potentially large last step from the upper side as well.

## Separating the cost of all prime divisors

Let $O=\mathbb Z[\beta]$, and regard $B$ also as the set of distinct native readings, using the lift. Let $V$ be uniform on $B$ and put

~~~math
                     E(t)=d\ln t-\mathrm H(V\bmod tO)
~~~

for a positive integer $t$, using Shannon entropy with natural logarithms. Take the [short auxiliary polynomial](averaging-all-strides-to-bound-the-cyclotomic-correction.md#the-quantities-at-the-suffix) $J=PC$, of degree $k\ll\Xi$. Put

~~~math
     I(t)=\ln |O/(C(\beta)O+tO)|.
~~~

**Theorem 2.** Uniformly for $\ln t\le\lambda/2$,

~~~math
  \boxed{\displaystyle
       E(t)\le I(t)+O(\Xi),\qquad
       \ln\max_r |B\cap(r+tO)|
                     \le S-d\ln t+I(t)+O(\Xi).}                      \tag{2}
~~~

For any list of pairwise coprime integers $t_i$, with no size restriction,

~~~math
                  \sum_i I(t_i)\ll\Omega .                            \tag{3}
~~~

Consequently in every sublist with $\sum_i\ln t_i\le\lambda/2$,

~~~math
                  \sum_i(E(t_i)-I(t_i))_+\ll\Xi.                     \tag{4}
~~~

### Proof of the entropy bounds

Use the lattice $\Lambda=\mathbb Z[Z]/(J)$ with the [Lewis metrics and volume comparison (7)–(8)](the-dimension-cost-at-the-four-digit-crossing.md#a-lattice-retaining-the-extra-dimensions). Write $\pi:\Lambda\to O$ for reduction modulo $P$, $K=\ker\pi$ and $L_t=\pi^{-1}(tO)$. At width $n$ write $D_\Lambda=-\ln\det\Lambda$ and $F(U)=\max_{U'\subseteq U}(-\ln\det U')$ over sublattices including zero. By [the binary case of (9)](the-dimension-cost-at-the-four-digit-crossing.md#a-lattice-retaining-the-extra-dimensions),

~~~math
                 S=D_\Lambda-F(K)+O(\Xi).
~~~

The [ball argument](linear-equations-on-several-binary-words.md#three-disjoint-counts) gives

~~~math
            \ln\max_r |B\cap(r+tO)|\le F(L_t)-F(K)+O(k).
~~~

Indeed lift the elements of one fiber by binary words, subtract a fixed lift, and add the lattice points of $K$ of norm at most $\sqrt k$. The translates are disjoint and lie in the ball of radius $3\sqrt k$ of $L_t$.

To bound $F(L_t)$, the ideal $L_t$ is stable under multiplication by $Z$. By the [two contractions argument](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks), the greatest rank optimizer at some width between $n$ and $n+k$ has invariant rational span. Returning to width $n$ costs at most $O(\Xi)$ by the volume comparison. Denote that optimizer by $U$. If $U\subseteq K$, use $F(K)$. Otherwise its saturation inside $\Lambda$ is $D_1\Lambda$ for some monic $D_1\mid C$. Indeed the invariant rational space is an ideal, hence given by a divisor of $J$ over the rationals. The nonzero image modulo $P$ excludes $P$ as a factor. Monic division gives the integral saturation.

The image of this saturation in $O/tO$ has log size at least $d\ln t-I(t)$ because it contains the image of $C(\beta)O$. The image of $U$ is zero. Thus the index in the saturation is at least $\exp(d\ln t-I(t))$. Every saturated sublattice of $\Lambda$ has negative log covolume at most $D_\Lambda$ since $\Lambda$ has a basis of lengths at most one. This gives

~~~math
          F(L_t)\le\max\{F(K),D_\Lambda-d\ln t+I(t)\}+O(\Xi).
~~~

Since $d\ln t\le S/2$, these estimates give the fiber bound and hence (2) by bounding entropy below by minus log peak probability.

The finite group $O/C(\beta)O$ has log order $\ln|\mathrm{Res}(P,C)|\ll\Omega$. Indeed use the [all-stride estimates (10)–(11)](averaging-all-strides-to-bound-the-cyclotomic-correction.md#returning-to-the-word), with their notation. We have $Y\ll\Omega$, $RhH\ll Y$ for the parameters there, and $X/R+dRH\ll\Omega$. Hence $\mathcal B(\nu,\mu_C)\ge-O(\Omega)$. The potential comparison gives $\mathcal B(\mu_P,\mu_C)\ge\mathcal B(\nu,\mu_C)-h\delta$ and the log resultant is $hH-\mathcal B(\mu_P,\mu_C)$, as the roots of $C$ are on the circle. This proves the assertion also when $C=1$ by taking log order zero.

For coprime $t_i$, the Chinese remainder theorem gives $\sum_i I(t_i)=I(\prod_i t_i)$, proving (3). Also $\sum_i E(t_i)\le E(\prod_i t_i)$ by subadditivity of entropy. Apply (2) to the product in the sublist after discarding all nonpositive differences to get (4).

## Choosing the list and controlling all its moduli

We use the [selected scales](a-rational-base-with-a-larger-first-crossing-abel-mean.md#the-test-in-the-prime-field). In particular $Q\ll S/j$ and $Q\ll d\ln n\ll dj$. Multiplying these inequalities gives

~~~math
                    Q/d\ll\sqrt\lambda,\qquad
                    \Omega/d=o(\sqrt\lambda).                         \tag{5}
~~~

For the second assertion use $\rho\to0$ and $\lambda\to\infty$. Thus $N,L,R$ all dominate $\Omega/d$ by factors tending to infinity.

The list is pairwise coprime. Indeed a common prime factor would divide an index difference and hence $D$, whereas every entry is one modulo $D$. Also $\ln D\le4R$ by repeated halving. For $r\ge2$, the quotient of the least common multiples through $r$ and through $\lceil r/2\rceil$ divides $\binom r{\lfloor r/2\rfloor}$. Each new prime power contributes one prime, which divides this binomial by the factorial valuation formula. Induction gives the claimed bound. Therefore every entry lies in $(e^L,e^L+RD]$, and

~~~math
               \max_i N|\ln a_i-L|=o(1).                             \tag{6}
~~~

For $c>0$ a sufficiently small absolute constant take

~~~math
          u=\left\lfloor c\epsilon N d/\Xi\right\rfloor .
~~~

This tends to infinity and is at most $N/32$. We claim that at least $(1-\epsilon)R$ of the entries satisfy

~~~math
                   E(a_i^l)\le 10^{-4}d\qquad(1\le l\le u).            \tag{7}
~~~

Indeed it suffices to prove this at $u$ since $E(t)$ cannot decrease upon passing to a multiple, by the constant size of the reduction fibers. Use moduli $t_i=a_i^u$. By (3), the number with $I(t_i)>10^{-4}d/2$ is $O(\Omega/d)=o(R)$, without batching. Partition the indices into batches of size $\lfloor N/(4u)\rfloor$ with possibly one shorter batch. Each has total log modulus at most $\lambda/2$ by (6). By (4) the number with $E(t_i)-I(t_i)>10^{-4}d/2$ is at most

~~~math
                   O\left(\frac{\Xi}{d}(1+Ru/N)\right)
                         \le o(R)+O(c\epsilon R)
~~~

over all the batches. This proves (7).

## Two endpoints with one lower bound

For each pair from (7), the [compressed class estimate (6)](a-rational-base-with-a-larger-first-crossing-abel-mean.md#almost-full-dimension-in-the-sum-of-two-classes) gives, as in [the two-class sum (9)](a-rational-base-with-a-larger-first-crossing-abel-mean.md#the-first-crossing-for-a-nearby-pair),

~~~math
                     f(l)\ge dl\ln a+d/2\qquad(1\le l\le u).           \tag{8}
~~~

For clarity, put $t=a^l$ and $s=b^l$. By (7) at least $t^d e^{-d/50}/2$ classes modulo $tO$ have size at least $\exp(S-d\ln t-d/50)$, and likewise for $s$. Indeed, for residue probabilities $p_i$ modulo $tO$ the random variable $\ln(t^d p_i)$ has mean at most $10^{-4}d$ and negative part of mean at most $1/e$. Thus at least half the mass has absolute log ratio at most $d/50$. For the selected classes in the two copies, divide the translated classes by $t$ and $s$ respectively. Their sum has size at least $\exp(S-d/50-o(d))(1/t+1/s)^d$ by that estimate. The original outputs from distinct class pairs are disjoint by coprimality. This gives $f(l)\ge d\ln(t+s)-3d/50-o(d)$, implying (8) by (6). The prime-field transfer works up to $N+2$ since $d\ln(2na^{N+2})+n\ln M(P)=o(n)$.

By the [two-coefficient formula (2)](the-abel-excess-from-a-congruence-on-the-cyclotomic-factors.md#statement) and the [bound on the correction (1)](averaging-all-strides-to-bound-the-cyclotomic-correction.md#the-bound-at-the-first-crossing),

~~~math
                f(l)=\min(S,dl\ln a)+O(\Omega)
                                 \qquad(1\le l\le N+2).              \tag{9}
~~~

By (5) one whole step $d\ln a$ is much larger than $\Omega$. Thus all $l<N/2$ are below the crossing and $N/2+1$ is above, proving the two alternatives in (1). Equations (6) and (9) give $f(l)=lS/N+O(\Omega)$ through $N$, including the endpoint. This proves $A_N\ll\Omega$.

For either $v=N$ or $v=2m$ we have $f(v)/v\le S/N<d\ln a$. Hence (8) gives an excess at least $d/2$ through $u$. The sequence $f$ is subadditive by the Ruzsa triangle inequality for the centrally symmetric binary set up to translation, with automorphism $a/b$. Apply the [trimmed Abel inequality (9)](a-strict-lower-bound-at-the-four-digit-crossing.md#trimming-both-ends-of-a-subadditive-profile) at $u+1$. The paired weight differences are bounded below by an absolute positive constant. It follows that

~~~math
                        A_v\gg ud/v\gg\epsilon d^2/\Xi.
~~~

This proves (1). The second possible value $2m=N+2$ can include a large final step in the excess. The lower bound at $N$ avoids any gain from that step.

## A dimension-scale lower bound at shorter Abel lengths

Keep the same endpoint and let the ratio in the Abel sum vary. For $2\le M\le N$ real write

~~~math
    \mathcal A(M)=\frac1M\sum_{l=1}^{N-1}(1-1/M)^{l-1}
                                   \left(f(l)-\frac lN f(N)\right).
~~~

The scale $Nd/\Xi$ tends to infinity by (5). For **any** sequence $2\le M_0=o(Nd/\Xi)$ we can discard just $o(R)$ list entries so that all remaining pairs satisfy, uniformly,

~~~math
 \boxed{\displaystyle
          \inf_{2\le M\le M_0}\frac{\mathcal A(M)}d
                        \ge \ln2-o(1).}                              \tag{10}
~~~

For example $M_0=\sqrt{Nd/\Xi}$ always works. This removes the factor $d/\Xi$ on the lower side at shorter lengths, even if $\Xi/d$ tends to infinity. The upper bound $\mathcal A(M)\ll\Omega$ follows from (6) and (9) for every pair at all these lengths.

To see (10), choose an integer $w$ with $M_0=o(w)$ and $w=o(Nd/\Xi)$. Perform the same batching as in (7) with $u=w$. By (3) and (4),

~~~math
             \frac1{Rd}\sum_{i=1}^R E(a_i^w)
                \ll \frac{\Omega}{Rd}+\frac{w\Xi}{Nd}=o(1).
~~~

Here the cost of the last incomplete batch is absorbed by the first term. Thus after discarding $o(R)$ indices, the entropy deficits are uniformly $o(d)$ through $w$. Apply the typical class argument of (8) with $d/50$ replaced by $\delta d$ for some $\delta=o(1)$ tending to zero slowly enough. More explicitly take $\delta^2$ to be the maximum retained deficit divided by $d$, plus $d^{-1/2}$. The two exceptional probability bounds are then $O(\delta)$ and $e^{-\delta d}$. The compression estimate still applies since its size hypotheses only get stronger. Thus for $1\le l\le w$,

~~~math
         g(l):=f(l)-l f(N)/N
            \ge d\ln(1+(b/a)^l)-o(d)=(\ln2-o(1))d .
~~~

There is no need to estimate the tail termwise. The [partial sum inequality (2)](one-abel-average-controls-every-smaller-dilate-of-a-binary-sumset.md#the-triangle-inequality-and-a-decreasing-sequence) gives $P_i=\sum_{l=1}^i g(l)\ge0$ through $N-1$ by subadditivity and $g(N)=0$. With $z=1-1/M$, partial summation gives

~~~math
 \mathcal A(M)
  =\frac{z^{N-2}}M P_{N-1}
    +\frac1{M^2}\sum_{i=1}^{N-2}z^{i-1}P_i
  \ge (\ln2-o(1))d\left(1-z^w(1+w/M)\right).
~~~

Indeed $P_i\ge i(\ln2-o(1))d$ through $w$. The factor in parentheses tends to one uniformly for $M\le M_0$, proving (10).

### The contribution that depends on the congruence

In the notation $D(a,b)$ of the [dual congruence count (1)](the-abel-excess-from-a-congruence-on-the-cyclotomic-factors.md#statement), distinguish the function $D(a,b)$ from the integer $D$ in the list construction. At every $2\le M\le N$ one has

~~~math
     \mathcal A(M)=
         \frac1M\sum_{l=1}^{N-1}(1-1/M)^{l-1}D(a^l,b^l)+O(\Xi).       \tag{11}
~~~

Indeed the upper bound $D(a^l,b^l)\ll\Omega$ and (5) keep the cap inactive up to $N-1$, since even the very last step is much larger than $\Omega$. At $N$ the lower bound $D(a^N,b^N)\ge-O(\Xi)$ in that theorem and (6) give $f(N)=S+O(\Xi)$. Replacing the log Euclidean length of the coefficient pair by $l\ln a$ costs $O(d)$ after multiplying by $d$. This proves (11). In particular the endpoint terms in the [uncalibrated formula (3)](the-abel-excess-from-a-congruence-on-the-cyclotomic-factors.md#statement) are no longer needed. The error in (11) can still be as large as the lower bound in (10).

## Reading the exact degree before choosing the scalars

Here is a finite rule on this sequence. Take any nonzero difference $F$ of two binary words of length $n$ satisfying

~~~math
                        F(y)=0,\qquad F'(y)\ne0\quad\bmod p .
~~~

Factor over the integers. There is a unique irreducible factor vanishing at $y$ modulo $p$, and its degree is $d$. Indeed every such difference is divisible by $P$ by the lift. Its coefficients include a unit at the leading term, and the derivative test precludes a second vanishing factor.

We verify existence. If every collision were divisible by $P^2$ over the integers, the binary count modulo $P^2$ would equal $\exp S$. On the real space corresponding to the expanding roots of $P$ take the inverse of multiplication by $Z$ with **two** copies in the sense of a single Jordan block of size two for each root. Explicitly use the real polynomial quotient by $\prod_{|z|>1}(Z-z)^2$, with the product over the roots of $P$. The operator of multiplication by $Z^{-1}$ is contractive in spectral radius, has cyclic vector one and absolute determinant $\exp(-2\ln M(P))$. The [dimension-independent determinant theorem (1)](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md) applies eventually. The resulting sign attractor has positive finite volume. Covering it by its length-$`n`$ cylinders requires at least $\exp(2n\ln M(P))$ distinct prefixes by the volume ratio. Reversing the signs and changing signs to bits shows that their number is at most the number of binary readings modulo $P^2$. This contradicts $n\ln M(P)\sim S$.

We may therefore choose a collision with $P^2\nmid F$. Since $P$ is irreducible and separable, $F'(\beta)\ne0$. Its nonzero absolute norm has log at most $2d\ln n+n\ln M(P)=o(n)$, less than $\ln p$. Thus $F'(y)\ne0$ as required. Even the start of the calibrated list can be determined by integer comparisons, since $e^L=|B|^{1/(dN)}$.

## A finite obstruction using disjoint pairs

For the preceding test one can drop the input $\Xi$ entirely. Use $N$ the closest even integer to $\sqrt{S/d}$, breaking ties downwards, and set

~~~math
                        M_*=(n/S)^{1/3}.
~~~

Fix $0<\delta<\ln2$. Call a pair bad if for **some integer** $`2\le M\le \min(N,M_*)`$ it satisfies $\mathcal A(M)\le(\ln2-\delta)d$. The choice of $M$ can depend on the pair. On the selected sequence every matching of bad pairs, meaning pairs with no list entry used twice, has size

~~~math
 \boxed{\displaystyle
             O_\delta\left(\frac{\Omega+M_*\Xi}{d}\right)
                        \ll_\delta \frac R T .}                       \tag{12}
~~~

Indeed $Q/d\gg T\rho^{-1/3}$ by the [degree bound](the-dimension-cost-at-the-four-digit-crossing.md#the-finite-bounds) and $Q/d\ll N$ by (5). Hence $`M_*/N\ll1/T`$, and

~~~math
     \frac{\Omega+M_*\Xi}{d N}
        \ll \frac{M_*}N+\frac{M_*\rho}T+\sqrt{\frac{\rho}{N}}
        \ll 1/T .
~~~

Take $`w=\lceil C_\delta M_*\rceil`$ with $C_\delta$ a sufficiently large constant. For any fixed $\eta>0$ the batching argument discards at most $O_\eta((\Omega+w\Xi)/d)$ entries to make all the remaining deficits through $w$ at most $\eta d$. Choose $\eta$ sufficiently small in terms of $\delta$. Specifically, use a class tolerance $\tau d$ for $\tau=\min(1/100,\delta/20)$ and $\eta=\tau/10$ in the typical class argument. The loss there is at most $3\tau d+o(d)$. In the partial summation proof of (10) the relative loss from stopping at $w$ is at most $(1+C_\delta)e^{-C_\delta}$, since $w/M\ge C_\delta$. Taking $C_\delta$ large makes the resulting total loss strictly less than $\delta d$. Thus every bad pair has at least one discarded endpoint. This proves (12).

In particular the following would suffice for uniform growth. At every sufficiently large dyadic width in the [finite near-minimum range](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#what-would-prove-uniform-growth) with sufficiently small $\rho$, use the collision rule above when it succeeds and the list has $R\ge T$. For definiteness use the lexicographically first eligible difference, with coefficient order $-1,0,1$ from the constant term upwards. Produce at least $R/\sqrt T$ disjoint bad pairs for some absolute $\delta>0$. Only the prime-field counts, integer factorization of a binary difference and scalar arithmetic enter this target. The selected sequence has $R/T\to\infty$ by the degree bound, so (12) would contradict this conclusion.

The proof has no method forcing such pairs. In particular, the lower bound at shorter lengths remains compatible with the upper bound $O(\Omega)$ for the full calibrated mean.
