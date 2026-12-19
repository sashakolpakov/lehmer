# The first missing strides from one exponential average

At a single prime and multiplier we count the strides that fail a binary sumset test. There is a first-order difference between geometric averaging and cutting the list off sharply. Let $R$ bound the logarithm of the least common multiple of the successful strides. Through $R$ the first-order failure count can vanish. With geometric weights halving every $R$ strides the average must already lose at least $(\ln 2-o(1))/\ln R$.

We prove a Tauberian converse. Attaining this bound at **one** geometric parameter determines the number of failures in **every** interval of strides on that scale. If uniform growth fails, the bound is attained at almost all bit lengths in the precise sense below. This leaves a strict inequality in a single geometric average as a sufficient open problem.

## One finite experiment

Fix a bit length $n$. Take a prime $2^{n-1}<p<2^n$ and $y\in\mathbb F_p^\times$ of order at least $n$. Use

~~~math
 A=\left\{\sum_{i=0}^{n-1}b_i y^i:b_i\in\{0,1\}\right\},
      \qquad |A|^{68}\le 2^n .
~~~

For $2\le q\le n$ call the stride successful if some $x\in\mathbb F_p^\times$ satisfies

~~~math
              x^q=y,\qquad |A+xA|^q\le 2^{\lfloor\sqrt n\rfloor}|A|^q .
                                                                    \tag{1}
~~~

Use $e_q=0$ on success and $e_q=1$ on failure, including $q>n$. The roots may vary independently. This uses the [divisor series test](a-divisor-sum-from-binary-expansion-and-its-eisenstein-boundary-values.md#finite-counts) without the restriction $q\mid n$. All strides must use the same $A$.

For each input put $`L=\mathop{\rm lcm}\{q:e_q=0\}`$ using $1$ for the empty lcm. Compute

~~~math
             R_n=\max\{2,\ \max_{p,y}\ln L\}.
~~~

An empty inner maximum is discarded. For a scale $R>1$ and $c>0$ define

~~~math
 \begin{aligned}
  A_c(R)&=(1-z)\sum_{q\ge2}e_q z^{q-2},
                 & z&=\exp(-1/(cR)),
  \\ N_c(R)&=\sum_{2\le q\le cR}e_q .
 \end{aligned}
~~~

The infinite tail in $A_c$ is simply $z^{n-1}$. In particular $A_c$ is one minus a finite weighted sum over the successes.

## The bound and the converse

**Theorem 1.** For any sequence of inputs and $R\to\infty$ with $\ln L\le R$, at each fixed $c>0$,

~~~math
 \boxed{\begin{aligned}
  (\ln R)A_c(R)&\ge -\ln(1-e^{-1/c})-o(1),
  \\ \frac{\ln R}{R}N_c(R)&\ge F(c)-o(1),
               &F(c)&=\sum_{1\le j\lt c}(c/j-1).
 \end{aligned}}                                                       \tag{2}
~~~

If $(\ln R)A_c(R)\to-\ln(1-e^{-1/c})$ for **one** $c>0$, then

~~~math
 \boxed{\displaystyle
     \frac{\ln R}{R}\sum_{aR\lt q\le bR,\ q\ge2}e_q\ \longrightarrow
                      \ F(b)-F(a)\qquad(0\le a\lt b<\infty).}             \tag{3}
~~~

The first line of (2) is then attained at every fixed smaller geometric scale $c'R$, $0<c'<c$. In fact on $[2,bR]$ the failures differ in only $o(R/\ln R)$ places from the integers with a prime factor greater than $R$.

**Theorem 2.** A positive uniform binary growth rate is equivalent to bounded $R_n$. If the rate has infimum zero, then $R_n\to\infty$ and there exists a set $\mathcal E$ with

~~~math
                          \sum_{n\in\mathcal E}\frac1{n\ln n}<\infty
~~~

such that at every sufficiently large $n\notin\mathcal E$ one can choose a single input attaining both asymptotics in (2) with $R=R_n$ as $n\to\infty$. The choice works for every fixed $c>0$. In particular any input minimizing $A_{1/\ln2}(R_n)$ at those bit lengths satisfies (3).

Thus on the failure hypothesis the fraction missed through $2R_n$ can be as small as $(1/2+o(1))/\ln R_n$. On the same inputs the geometric average with weights halving every $R_n$ strides is $(\ln2+o(1))/\ln R_n$. These are the first nonzero terms at the transition where the [unscaled smooth-number estimates](abel-and-cesaro-averages-of-all-strides-at-the-full-bit-length.md#the-finite-counts) allow the failure fraction to go to zero.

## Counting multiples of the omitted primes

First ignore (1) and use only that every successful stride divides $L$. Write $P$ for the primes dividing $L$. If $s=|P|$, the product of the first $s$ primes is at most $e^R$. The prime number theorem in the form $\sum_{\ell\le t,\ \ell\ {\rm prime}}\ln\ell\sim t$ implies that the $`s`$th prime is at most $(1+o(1))R$ when $s$ grows, and always

~~~math
                    s\le\pi(R)+o(R/\ln R).
~~~

Replacing the primes of $P$ in increasing order by the first $s$ primes maps the integers supported on $P$ injectively to integers no larger than the originals. Thus their mass for either decreasing weight in (2) can only increase. For every fixed $\epsilon>0$, all these images have prime factors at most $(1+\epsilon)R$ for large $R$.

Here are the two estimates for the missing mass. At any fixed $a>0$ count integers having a prime divisor $\ell>aR$. Through $bR$ for fixed $b$, the multiples $j\ell$ are counted once for large $R$, since two such primes would have product greater than $bR$. The count, multiplied by $(\ln R)/R$, tends to

~~~math
                          \sum_{j\ge1}(b/j-a)_+ .                   \tag{4}
~~~

Indeed for each $j<b/a$ subtract $\pi(aR)$ from $\pi(bR/j)$. This uses only the [prime number theorem](https://arxiv.org/abs/2204.01980). For the geometric mass multiplied by $\ln R$, the limit is

~~~math
       \frac1c\int_a^\infty\sum_{j\ge1}e^{-jt/c}\,dt
            =\sum_{j\ge1}\frac{e^{-ja/c}}j
            =-\ln(1-e^{-a/c}).                                      \tag{5}
~~~

For justification first hold $j$ fixed and use the prime number theorem as a Riemann sum on bounded intervals. On $[2^i aR,2^{i+1}aR)$ the scaled contribution is bounded by $O_{a,c}(2^i e^{-j2^i a/c})$, summable over $i\ge0$ and $j\ge1$. Counting with multiplicity costs $o(1)$ because multiple counting starts beyond $a^2 R^2$ and even weighting each such term by its index leaves a negligible geometric tail. Taking $a=1+\epsilon$ and then $\epsilon\downarrow0$ proves (2).


## Why one Abel value fixes the individual intervals

Write $`e^*_q`$ for the indicator that $q$ has a prime factor above $R$. Fix the $c$ giving equality in the first line of (2), and set

~~~math
       w_q=(\ln R)(1-z)z^{q-2},\qquad
       W(t)=\frac1{c(e^{t/c}-1)},\qquad \nu=\frac{\ln R}{R}.
~~~

The total weight of the positive changes from $`e^*`$ to $e$ equals the total weight of the negative changes up to $o(1)$ by (5). Let $D$ be the primes through $R$ missing from $P$, and $E$ the primes in $P$ greater than $R$. We have $|E|\le |D|+o(1/\nu)$.

Every negative change is a multiple of some prime in $E$. The total weight of all multiples of a prime $\ell$ is exactly

~~~math
            \sum_{j\ge1}w_{j\ell}
               =\nu\, cR(1-z)z^{-2} W(\ell/R).
~~~

In particular the negative weight is at most $\nu |E| W(1)+o(1)$. Conversely fix $0<\delta<1$ and a positive integer $J$. For primes $\ell\in D$ with $\delta R\le\ell\le R$, the first $J$ multiples are distinct across all these primes for large $R$. Each contributes a positive change since its other factor is at most $J$. Thus, with $W_J(t)=c^{-1}\sum_{j=1}^J e^{-jt/c}$,

~~~math
                \nu\sum_{\ell\in D,\ \ell\ge\delta R}W_J(\ell/R)
                             \le\nu |D| W(1)+o(1).                   \tag{6}
~~~

The truncation error upon replacing $W_J$ by $W$ tends uniformly to zero on $[\delta,1]$ as $J\to\infty$, and $\nu |D|$ is bounded. For each fixed $0<\epsilon<1$, take $\delta<1-\epsilon$. Subtract the term $W(1)$ for all primes on the left. The upper limit of

~~~math
     \nu\,\#\{\ell\in D:\delta R\le\ell\le(1-\epsilon)R\}
              \big(W(1-\epsilon)-W(1)\big)
~~~

is at most $\delta W(1)$ by the prime number theorem for the omitted initial segment. Send $\delta$ to zero and then $\epsilon$ to zero, using the prime number theorem again on the final segment. Since $W$ decreases strictly, $\nu |D|\to0$. The same holds for $\nu |E|$.

Both the negative and the positive weights therefore tend to zero. Each place through $bR$ costs at least a constant times $\nu$ for fixed $b$. This proves the symmetric difference assertion and (3). At any smaller fixed scale the ratio of the new geometric weights to $w_q$ is bounded independently of $q,R$. This proves the remaining assertion. For larger scales there is a tail issue. A bound on $\ln L$ alone permits changing all entries beyond $2cR\ln\ln R$ to failures at cost $o(1)$ in the scaled average at $c$ while forcing a scaled average tending to infinity at $3c$.

### A quantitative cost for changing the primes

In fact along any subsequence on which $\nu |D|\to h\in[0,1]$,

~~~math
   \liminf\big((\ln R)A_c(R)+\ln(1-e^{-1/c})\big)
      \ \ge\int_0^h\big(W(1-t)-W(1+t)\big)\,dt
      \ \ge |W'(1)|h^2.
~~~

Use the positive and negative weight bounds preceding (6) without assuming equality. Among the omitted primes in $[\delta R,R]$ there are at least $(h-\delta-o(1))/\nu$ when $\delta<h$. Their sum of $W_J$ costs least for the largest primes there. The negative weight is largest using the first $(h+o(1))/\nu$ primes above $R$. Thus the prime number theorem gives the lower bound $`\int_{1-h+\delta}^1 W_J(t)\,dt-\int_1^{1+h} W(t)\,dt`$, first using arbitrarily small slack in both counts. Send $J$ to infinity and $\delta$ to zero. For $h=1$ the integral diverges and for $h=0$ use (2). The second inequality follows term by term from $W(t)=c^{-1}\sum_{j\ge1}e^{-jt/c}$ and $\sinh x\ge x$ for $x\ge0$.

## Bounding the lcm for the actual binary sets

Put $u=(\ln 2)/68$, let $H_j$ be the least positive log Mahler measure among algebraic units of degree at most $j$ with infinity for an empty class, and put $B_j=\max(0,\ln(u/H_j))$ with zero for that empty class. The [degree estimate](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length) gives $B_j\le3\ln\ln j+O(1)$ for large $j$.

For a sufficiently large absolute constant $C$ put

~~~math
      d_+=\lceil C\sqrt n\rceil,\qquad
      d_-=\left\lfloor\frac{\sqrt n}{(\ln n)^6}\right\rfloor .
~~~

We claim that for every sufficiently large $n$,

~~~math
                           R_n\le\max(2,B_{d_+}).                     \tag{7}
~~~

Write $S=\ln|A|$ and $t(x)=\ln(|A+xA|/|A|)$. By the [binary count at the given cutoff](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and the degree estimate, $S\gg n/(\ln n)^3$. For every successful $q$ choose a witnessing $x_q$. Then

~~~math
       q t(x_q)\le(\ln2)\sqrt n,\qquad
       t(x_q)=o(\min(S,n/q))
~~~

uniformly. We can ignore the empty list.

The [quantitative inverse proof](bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#a-quantitative-inverse-theorem) gives a **common** unit $\beta$ of degree $d\le d_+$, with $H(\beta)=\ln M(\beta)<u$ and units $\alpha_q$ in its field satisfying $\alpha_q^q=\beta$. We detail the simultaneous use since separately bounding each stride would lose the lcm.

* For $S/n$ below a sufficiently small fixed constant, use the [common height estimate (1)–(3)](a-height-bound-proportional-to-actual-dilate-expansion.md#the-estimate). It gives $d\ll\min_{a\ne0}t(a)$, a strict measure saving, and all these power identities simultaneously since $qt(x_q)+d\ll\sqrt n$.
* Above that constant, start the [first projection](bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#first-projection-and-the-dimension-bound) with a successful dilation of least $t$. Its dimension $f$ satisfies $f\le3t\ll\sqrt n$. The [common factor construction](bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#the-common-factor-and-its-height) then takes **every** $a$ with $t(a)\le S/2$ at this one projection. The [power argument](bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#dividing-by-the-number-of-powers) applied separately to each $x_q$ uses only these same lifts and $qt(x_q)=o(n)$. Every selected factor satisfies $nH(\beta)+0.38d\le S$.

Choose integers $b_q$ with $\sum b_q L/q=1$, possible by the definition of lcm. The unit $\gamma=\prod_q\alpha_q^{b_q}$ has $\gamma^L=\beta$ and generates the same field. Thus

~~~math
                     L H_{d_+}\le L H(\gamma)=H(\beta)\lt u,
~~~

proving (7). In particular the estimates in (2) apply **unconditionally** at $R=3\ln\ln n+O(1)$ with a sufficiently large absolute additive constant.

## Realizing all divisors at the same bit length

For large $n$ and **any** positive integer $M$ with $\ln M\le B_{d_-}-1$, there is a single permitted pair at bit length $n$ successful at every divisor of $M$ above one. Indeed $M\ll(\ln n)^3$ and a unit $\alpha$ attaining $H_{d_-}$ gives $\beta=\alpha^M$ with $H(\beta)\le u/e$. Use a prime of exactly $n$ bits admitting a degree-one reduction of $\alpha$. This is the [uniform prime ideal argument](abel-and-cesaro-averages-of-all-strides-at-the-full-bit-length.md#a-uniform-construction-in-the-other-direction) from [Thorner and Zaman](https://arxiv.org/pdf/1803.02823#page=2), applicable since $H(\alpha)<0.4$ and $d_-\ln n=o(n)$. It allows a possible exceptional real zero.

Reduce $\beta$ to $y$ and $\alpha^{M/q}$ to $x_q$. No nonzero difference of two readings at $\beta$ vanishes on reduction. Its log absolute norm in $\mathbb Q(\alpha)$ is at most

~~~math
                d_-\ln n+nM H(\alpha)\le d_-\ln n+nu/e<\ln p .
~~~

The same holds for $\beta^j-1$ at $1\le j<n$. Thus $y$ has the required order. In fact $\mathbb Q(\beta)=\mathbb Q(\alpha)$ if $\alpha$ is chosen of least degree among the minimizers. Otherwise the relative norm to the smaller field has log measure at most $H(\alpha)$ and may be torsion in general, but here its $`M`$th power is a positive power of $\beta$, which is nontorsion. This contradicts that degree choice.

Write $d=\deg\alpha$. By the [binary volume estimate](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) and the embedding box count,

~~~math
         nH(\beta)\le S\le \ln |A+x_qA|
                         \le nH(\beta)+O(d\ln(2n)).
~~~

Indeed in every embedding $\sigma$ each mixed reading has modulus at most $3n\max(1,|\sigma\beta|)^n$ and distinct native readings differ by at least one in some embedding by integrality of the norm. Counting boxes of side $1/3$ proves the upper bound, also for $A$ alone. Hence $S\le nu$ and $qt(x_q)\ll M d_-\ln(2n)=o(\sqrt n)$ for all divisors together.

It follows that $R_n\to\infty$ if $\inf_j H_j=0$, while (7) bounds $R_n$ if the infimum is positive. The equivalence with uniform binary growth follows from the [all-prime estimate](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) in one direction and from this construction with $M=1$ in the other.


## Matching the two degree cutoffs

Suppose now $\inf_j H_j=0$. Set $`\mathcal E=\{n:B_{d_+}-B_{d_-}>1\}`$ for large $n$. In fact

~~~math
                  \sum_n\frac{B_{d_+}-B_{d_-}}{n\ln n}<\infty .       \tag{8}
~~~

To see this, take $e^i\le n<e^{i+1}$ and put $V_i=B_{\lceil C e^{(i+1)/2}\rceil}$. The difference is at most $V_i-V_{i-\lceil 20\ln i\rceil}$ for large $i$, since the latter degree cutoff is below $d_-$. The weights of the block sum to $O(1/i)$. Each nonnegative increment $V_j-V_{j-1}$ occurs with total weight $O((\ln j)/j)$. Since $V_j=O(\ln(2j))$, summation by parts proves (8). This also proves the assertion for $\mathcal E$.

Off $\mathcal E$, choose the largest integer $Y$ with

~~~math
            \psi(Y)=\ln\mathop{\rm lcm}(1,\ldots,Y)\le R_n-2 .
~~~

By (7) the right side is at most $B_{d_-}-1$ eventually. The prime number theorem gives $Y\sim R_n$. Use the input constructed above for $M=\mathop{\rm lcm}(1,\ldots,Y)$. Every failure must have a prime factor greater than $Y$ or be divisible by a prime power $\ell^a>Y$ with $\ell\le Y$. In the second case take just the least such power per prime. The sum of their reciprocals is $O(Y^{-1/2})$, by counting at most $\sqrt Y$ small primes and summing $j^{-2}$ over integers $j>\sqrt Y$ for the rest. Multiples of an integer $v\ge2$ have weight $O_c(1/v)$ under $A_c$ by the geometric series, and count at most $cR_n/v$ through $cR_n$. The second case therefore disappears at the normalization in (2).

Apply (4)–(5) with $Y/R_n\to1$, by squeezing between $1-\epsilon$ and $1+\epsilon$. This proves attainment in (2) and finishes Theorem 2. The very same argument with abstract successes given by the divisors of $M$ shows that the tail modification discussed after (6) really is possible under the lcm condition alone.

## What a strict improvement would give

In this experiment put $a_n=\min_{p,y} A_{1/\ln2}(R_n)$, using one if there is no input. An entirely finite-count sufficient condition for uniform growth is that for some $\epsilon>0$ and a set of bit lengths $\mathcal S$ with $\sum_{n\in\mathcal S}1/(n\ln n)=\infty$,

~~~math
                   (\ln R_n)a_n\ \ge\ \ln2+\epsilon
                     \qquad(n\in\mathcal S).                          \tag{9}
~~~

Indeed, if uniform growth fails, infinitely many of these lengths lie outside $\mathcal E$, where the left side tends to $\ln2$. It also suffices to show that every minimizer on such a set has more than $(1+\epsilon)R_n/\ln R_n$ failures in $(R_n,2R_n]$, since $F(2)-F(1)=1$.

With [one extra collision test](the-exact-divisors-of-one-binary-set-at-every-large-bit-length.md#one-abel-value-at-every-length) the analogous implication holds for an arbitrary infinite set of bit lengths. Divisibility forces the constant $\ln2$ and allows equality in the limit. Proving a further obstruction from the actual binary sets, or proving that $R_n$ stays bounded, remains open.
