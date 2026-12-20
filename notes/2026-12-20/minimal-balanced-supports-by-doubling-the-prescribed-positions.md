# Minimal balanced supports by doubling the prescribed positions

Use the [long prime inputs](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half) forced by failure of uniform exponential growth. Write $n$ for the bit length, $H$ for the log measure of the lifting unit, $M=nH$ and $l$ for the [rarest even size](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#a-test-using-only-existence-of-signings), so $l\sim M/2$. The arguments also work directly at the unit, taking even $l\sim M/2$, under $d\ln(6n)=o(M)$.

A balanced support is a nonempty set admitting signs with zero sum of the signed powers and zero sum of the signs. Call it minimal when no nonempty proper subset admits such signs, regardless of the signing. Count each support just once. Put

~~~math
          a=1+1/\sqrt 2,\qquad 2/a=4-2\sqrt 2=1.17157\ldots .
~~~

For $s\le l$ let $N_s$ count the minimal balanced supports in the full interval of $n$ sites. Write $A_s$ for their number up to translation, so $N_s\le nA_s$.

## A weighted bound and a dichotomy

We have

~~~math
          \boxed{\displaystyle
              \sum_{2\le s\le l} N_s (aH/2)^s\ge\exp(-o(M)).}        \tag{1}
~~~

More importantly, for any integers $2\le b\le l$ such that

~~~math
                   \sum_{2\le s\lt b} N_s (aH)^s=o(M),                 \tag{2}
~~~

the lower bound (1) holds with the sum restricted to $b\le s\le l$. For example, take $b\sim\eta M$ for fixed $0<\eta<1/2$. Under (2) there is a size $b\le s\le l$ with

~~~math
       \boxed{\displaystyle
                   A_s^{1/(s-1)}\ge\frac{4-2\sqrt2-o(1)}{H}.}       \tag{3}
~~~

Thus one can force a base strictly above $1/H$ on sizes proportional to $M$ if the shorter supports can be erased cheaply. The actual condition needed is weaker than (2). In the sample below one only needs to be able to hit the shorter supports by deleting $o(M)$ sites with probability bounded below. In particular an arbitrary concentration of the shorter supports on a common set of $o(n)$ sites causes no problem.

The exponential error in (1) matters. Small supports alone could account for (1), and it does not give (3) at a fixed positive fraction of $M$ without an additional argument. Nor does (3) attain the base $2/H$ for [all successful supports](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#a-test-using-only-existence-of-signings) at these sizes.

## A containment estimate on one sample

For a set $J$ of sites let $C(J)$ be the collision probability of two independent fair binary sums. Let $B(J)$ be the analogous probability requiring equality of both the sums and the binary weights. For $E\subseteq J$ write $C_2(J,E)$ for the ordinary collision probability when each power on $E$ is multiplied by two.

Let $X,Y$ be two fair words on $J$ conditioned to agree in sum and weight, and let $D$ be their set of differences. Then

~~~math
       \boxed{\displaystyle
          B(J)\Pr(E\subseteq D\mid J)\le
                 2^{-|E|}\sqrt{C(J\setminus E) C_2(J,E)}.}           \tag{4}
~~~

Indeed drop the weight equation on the left before conditioning. With $\theta_i$ the angles of one Haar character at the powers, the resulting joint probability is

~~~math
           2^{-|E|}\int \prod_{i\in E}\cos\theta_i
                         \prod_{i\in J\setminus E}\cos^2(\theta_i/2).
~~~

Cauchy–Schwarz against the nonnegative product on $J\setminus E$ proves (4), since $\cos^2\theta_i$ is the fair binary collision factor at twice the power. This works for arbitrary lists on any abelian group, including directly in the prime cycle. It requires no independence or disjointness among the edges one will test.

## Using the half moment

Fix a small constant $\delta>0$ with $(1-\delta)a\ln 2>1$ and take a prefix of length $m=\lfloor (1-\delta)n/a\rfloor$. Put $L=mH$ and retain sites of that prefix independently with probability $q=aH$, obtaining $K$. Then $|K|\sim aL\sim (1-\delta)M$ in probability. We work at the unit. All original binary equalities agree with those at the selected prime, and this is enough to transfer minimal balanced supports. The doubled lists can stay at the unit throughout.

Two estimates on this sample will be used,

~~~math
 \begin{aligned}
    \max_{E\subseteq K} C_2(K,E)&\le \exp(-L+o(M))
                           &&\text{with probability tending to one},
    \\ \mathbb E\sqrt{C(K)}&\le\exp(-L/2+o(M)).
 \end{aligned}                                                       \tag{5}
~~~

The first is the [simultaneous alphabet estimate (1)](choosing-the-integer-alphabets-after-seeing-the-random-positions.md#the-threshold) with digit sets $`\{0,1\}`$ and $`\{0,2\}`$ since $a\ln 2>1$. Conditional on size the sample is uniform. The second is the [fractional moment formula (2)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement) with order $1/2$ and fair bits. The identity $a(1-2^{-1/2})=1/2$ places this moment precisely at its transition. Both results apply at the prefix width since $d\ln(6m)=o(L)$.

Under (2) the expected number of shorter supports in $K$ is $o(M)$. Delete one site from every such support, keeping a set $J$ with $|K\setminus J|=o(M)$ in probability. More generally use any such deletion on an event of probability bounded below. Intersect this event with the typical size and first estimate in (5), choosing deterministic error bounds tending to zero after normalization by $M$.

A deletion of $h$ positions increases an ordinary collision probability by at most $2^h$, by requiring agreement on those bits. Thus for any $E\subseteq J$, (5) bounds $C_2(J,E)$ by $\exp(-L+o(M))$ and we have $C(J\setminus E)\le 2^h C(K\setminus E)$. Also $B(J)\ge \exp(-L-o(M))$ by Cauchy–Schwarz since the [embedding boxes](../2026-12-19/the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit) allow at most $\exp(L+o(M))$ readings even with the weight recorded. Consequently (4) gives

~~~math
       \Pr(E\subseteq D\mid J)\le
                2^{-|E|}\exp(L/2+o(M))\sqrt{C(K\setminus E)} .        \tag{6}
~~~

Conditional on the common reading and weight, the two words are independent and identically distributed. Hence $\mathbb E(|D|\mid J)\le |J|/2$ since every bit differs with probability at most one half. The probability of identical words is $2^{-|J|}/B(J)=o(1)$ by $a\ln 2>1$. By Markov and $|J|/(2l)\to1-\delta$, the chance of $1\le |D|\le l$ is bounded below. Such a difference contains a minimal balanced support of size between $b$ and $l$.

Sum (6) over the possible supports $E$ and average over $K$, retaining the good event on the left. For each fixed $E$ in the prefix of size $s$,

~~~math
       \mathbb E\big[\mathbf1_{E\subseteq K}\sqrt{C(K\setminus E)}\big]
           \le \left(\frac q{1-q}\right)^s\mathbb E\sqrt{C(K)}.
~~~

This follows by pairing samples containing $E$ with those omitting it completely. By (5) the factor $\exp(L/2)$ cancels. Since $s\le l=O(M)$ and $q=o(1)$, replacing $q/(1-q)$ by $q$ costs only $\exp(o(M))$. This proves the restricted form of (1), with $b=2$ giving (1) itself. If $b\sim\eta M$, pass to a largest summand and use $\ln n=o(M)$ to obtain (3).

## A distribution at the exact rarest size

There is also an unconditional statement at $l$ itself. There exists a probability law on balanced supports $V$ of **exactly** that size with

~~~math
        \boxed{\displaystyle
           \Pr(E\subseteq V)\le \exp(o(M)) (aH/2)^{|E|}
                         \quad\text{for every prescribed set }E.}     \tag{7}
~~~

The error is uniform over sets. This is a law we construct, with no assertion of uniform sampling among the successful supports. It follows, for example, that any family of subsets of sizes at least $\eta M$ meeting every such $V$ by containment has at least $((4-2\sqrt2-o(1))/H)^s$ members at some size $s$. This applies to minimal supports if every successful $l$-set contains a minimal support of at least that size.

We first show that without deletion the difference $D$ above has $|D|\sim aL/2$ in probability. For small fixed $t>0$ let $C_t(K)$ be the collision probability on $K$ for independent bits with a bias chosen to give difference probability $(1-t)/2$. By the [typical collision theorem (1)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement),

~~~math
                      C_t(K)\le\exp(-L+o(M))
~~~

with probability tending to one, since $a\ln(2/(1+t))>1$ for small $t$. For $u>0$ small let $t=(e^u-1)/(e^u+1)$. Tilting the two original fair words by $e^{\pm u|D|}$ before conditioning changes the probability of a differing bit to $(1\pm t)/2$. After dropping the balance equation, the resulting probability of equal sums is at most $C_t(K)$ for either sign. Indeed for the larger difference probability the Fourier factor is $(1-t+(1+t)\cos\theta)/2$, bounded in absolute value by $(1+t+(1-t)\cos\theta)/2$ for every angle. Thus

~~~math
                 \mathbb E(e^{\pm u|D|}\mid K)
                      \le\left(\frac{1+e^{\pm u}}2\right)^{|K|}
                         \frac{C_t(K)}{B(K)}.
~~~

For each fixed deviation from $|K|/2$ proportional to $M$, choose $u$ sufficiently small. Exponential Markov gives the asserted concentration using $B(K)\ge\exp(-L-o(M))$.

For fixed sufficiently small $\delta>0$ condition the preceding experiment on the good event of (5), typical size, and

~~~math
              \delta M/4\le r:=l-|D|\le 3\delta M/4 .
~~~

This has probability tending to one. By (6) and the same averaging over $K$, the inclusion probability for any fixed subset $E_1$ of the prefix of size at most $l$ is bounded by $\exp(o(M))(aH/2)^{|E_1|}$. The deficit $r$ is even. Use a disjoint next block of $m'=\lfloor\delta n\rfloor$ sites, which fits since $(1-\delta)/a+\delta<1$. Given the first experiment, draw a uniform $r$-subset of this block conditioned on admitting a balanced signing. By the [single-size estimate (4)](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#sizes-comparable-with-the-log-count) this conditioning costs at most $\exp(C\delta M)$ for an absolute $C$ and all sufficiently large widths at each fixed $\delta$. Indeed $r/(m'H)$ stays in a fixed compact subinterval of $(0,1)$, so uniformity follows by subsequences. Before conditioning, any prescribed $s$ sites belong to the correction with probability at most $(r/m')^s\le(aH/2)^s$.

Take the union of the two supports. Their signings join, giving size exactly $l$. Splitting $E$ between the blocks proves (7) with error $C\delta M+o(M)$ in the exponent. Finally let $\delta$ decrease sufficiently slowly. The containment consequence follows by a union bound and $\ln n=o(M)$.
