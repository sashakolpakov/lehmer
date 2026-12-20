# A balanced relation with uniform bounds on prescribed sites

A successful set admits signs on all its positions with the same number of each sign and zero signed sum of the corresponding powers. We construct a distribution on successful sets of a prescribed size. It gives a bound for **every family** that has a member inside each successful set. In particular the members can be minimal successful subsets, with no requirement that they inherit the signs on the larger set.

Take nontorsion algebraic units with $H=\ln M(\beta)\to0$, where $M(\beta)$ is Mahler measure. Use $n$ positions starting at zero, $M=nH$, and assume $d\ln(6n)=o(M)$ for the degree $d$. The results apply unchanged at the [long prime reductions](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half) forced by failure of uniform binary growth, since all ordinary binary equalities on the interval agree. All auxiliary estimates can be taken at the unit.

## A bound at every prescribed size in a range

For even $l$ with $l/M\to\lambda\in(0,1/(2\ln2)]$ there is a law on successful $l$-sets $V$ such that, simultaneously for every $s$ and every $s$-set $E$, $0\le s\le l$,

~~~math
 \boxed{\displaystyle
     \Pr(E\subseteq V)
         \le e^{o(M)}
           \left(\frac{H}{2\ln2}\right)^s
                  \frac{(2l)_s}{(2l)^s}.}                            \tag{1}
~~~

Here $(b)_s=b(b-1)\cdots(b-s+1)$. In particular this covers the rarest size $l\sim M/2$. The [earlier estimate (7)](minimal-balanced-supports-by-doubling-the-prescribed-positions.md#a-distribution-at-the-exact-rarest-size) there had $(1+1/\sqrt2)H/2$ per site and no falling factorial.

Let $\mathcal F_s$ be any families of $s$-sets such that every successful $l$-set contains at least one member of their union. A union bound gives

~~~math
        \sum_{s=1}^l|\mathcal F_s|
           \left(\frac H{2\ln2}\right)^s
           \frac{(2l)_s}{(2l)^s}\ge e^{-o(M)}.                       \tag{2}
~~~

If all members have size at least $\eta M$ for some fixed $\eta>0$, at some size

~~~math
 \boxed{\displaystyle
      H|\mathcal F_s|^{1/s}
               \ge 2\ln2\,\exp(J(s/(2l)))-o(1),
    \qquad J(u)=1+\frac{1-u}{u}\ln(1-u).}                             \tag{3}
~~~

Indeed the log of the factorial correction is $-sJ(s/(2l))+O(1)$ by integration. The right hand constant increases from $2\ln2$ to $e\ln2$. The same conclusion holds counting up to translation, since $\ln n=o(M)$. We give below a separate criterion for passing over short minimal sets.

## Doubling inside a single reading

Take any set $J$ of positions and independent fair binary words $X,Y$ there. Write $B(J)$ for the probability that they agree in sum and number of ones, and $D$ for their set of disagreements. Put

~~~math
    P(J)=\max_{c_i\in\{1,2\},\,v}
                 \Pr\left(\sum_{i\in J}c_i X_i\beta^i=v\right).
~~~

For every $E\subseteq J$,

~~~math
       \boxed{\displaystyle
     \Pr(E\subseteq D\mid\text{agreement in sum and size},J)
                  \le 2^{-|E|}\frac{P(J)}{B(J)}.}                    \tag{4}
~~~

Indeed before imposing agreement the event of disagreement on $E$ has probability $2^{-|E|}$. Given it, reveal $Y$ off $E$. The bits of $X$ remain independent and fair. The required sum equation is

~~~math
      \sum_{i\in J\setminus E}X_i\beta^i+
                  2\sum_{i\in E}X_i\beta^i
            =\sum_{i\in J\setminus E}Y_i\beta^i+\sum_{i\in E}\beta^i.
~~~

Ignore the size equation for this upper bound and divide by $B(J)$. This calculation works in any abelian group. A nonempty $D$ under the conditioning is successful.

## Sampling and deletion

Take a prefix of length $m\asymp n$, let $L=mH$ and choose a uniform $k$-subset $K$ there with $k/L\to a>1/\ln2$. With probability tending to one the [largest fiber theorem (2)](the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) gives

~~~math
                           P(K)\le e^{-L+o(M)} .
~~~

Even after deleting any $h=o(M)$ positions to leave $J$, we have $P(J)\le 2^h P(K)$ by fixing their bits. Also $B(J)\ge e^{-L-o(M)}$ by Cauchy–Schwarz, since the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) bounds the number of binary readings on the prefix by $e^{L+o(M)}$, and there are at most $k+1$ sizes. Thus (4) costs only $2^{-|E|}e^{o(M)}$ on this sample, uniformly.

We can restrict to samples admitting the desired deletion with probability bounded below. Choose a deletion deterministically on that event. Restrict further to the high probability estimates just given and then draw the pair conditional on agreement **for that $J$**. For a fixed $s$-set $E$ in the prefix, the averaged bound becomes

~~~math
          \Pr(E\subseteq D)\le
              e^{o(M)}\, 2^{-s}\frac{(k)_s}{(m)_s}.                 \tag{5}
~~~

The last factor is the original probability that $K$ contains $E$. In particular the collision probability itself does not reweight the sampling of positions.

We also have $|D|/k\to1/2$ in probability, including after the deletions. For the upper tail, expand $e^{u|D|}$ as a product over positions for $u>0$ and use (4). The conditional expectation is at most $e^{o(M)}((1+e^u)/2)^{|J|}$. For the lower tail, tilting by $e^{-u|D|}$ before conditioning changes the disagreement probability to $r=1/(1+e^u)$. The signed differences have the law of differences of independent bits of common bias $b$ with $2b(1-b)=r$. For small fixed $u>0$, $a\ln(1/(1-r))>1$. Hence the [typical biased collision estimate (1)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement) bounds the ordinary collision probability on $K$ by $e^{-L+o(M)}$ with probability tending to one. Deleting $h$ positions increases it by at most $(1-r)^{-h}$ by forcing agreement there. Dropping the size condition in the tilted numerator and dividing by $B(J)$ now gives the same expectation bound with $-u$ in place of $u$. For each fixed deviation, use sufficiently small fixed $u$ and exponential Markov. Samples missing the biased collision bound have probability tending to zero.

## Filling to the prescribed size

Fix small $\delta>0$, take $a=(1+\delta)/\ln2$, and put

~~~math
        k=\lfloor2(1-2\delta)l\rfloor,\qquad
        m=\lfloor k/(aH)\rfloor,\qquad m'=\lfloor\delta n\rfloor .
~~~

For each fixed $\delta$ the two consecutive blocks of lengths $m,m'$ fit, by the assumed range of $\lambda$. Apply (5) in the first block with no deletions. Condition also on $\delta l\le r=l-|D|\le 3\delta l$, an event of probability tending to one. Given the result, in the second block take a uniform $r$-set conditioned on success. This costs at most $e^{O_\lambda(\delta M)}$ by [the single-size estimate (4)](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#sizes-comparable-with-the-log-count). Indeed $r$ is even and $r/(m'H)$ stays in a compact subinterval of $(0,\infty)$ independent of $\delta$ for large inputs. The estimate is uniform there by subsequences. Shift back to the start of the block when testing success.

The union $V$ is successful. If $E$ has $s_1$ sites in the first block and $s_2$ in the second, (5) and the uniform probability of inclusion before conditioning in the second block give

~~~math
    \Pr(E\subseteq V)
       \le e^{O_\lambda(\delta M)+o(M)}
             2^{-s_1}\frac{(k)_{s_1}}{(m)_{s_1}}(C_\lambda H)^{s_2}.
~~~

Other positions are impossible and we can suppose $s_2\le 3\delta l$. Replacing $`(m)_{s_1}`$ by $m^{s_1}$ costs $e^{O(l^2/m)}=e^{o(M)}$. Since $k\le2l$, the normalized factorial $`(k)_{s_1}/k^{s_1}`$ is at most $`(2l)_{s_1}/(2l)^{s_1}`$. Extending this last product through $s=s_1+s_2\le l$ costs at most $2^{s_2}$. Finally $k/(2m)\sim (1+\delta)H/(2\ln2)$. This proves (1) with an additional $O_\lambda(\delta M)$ in the exponent. Let $\delta$ decrease sufficiently slowly.

## A criterion for minimal supports

Call a successful set minimal when no nonempty proper subset is successful. Here and throughout, success for the empty set is excluded. Write $N_s$ for the number of minimal sets of size $s$ on the $n$ positions, and $A_s$ for their number up to translation. Take $b\sim\eta M$ with $0<\eta<1/(2\ln2)$. Suppose for some fixed $a_0>1/\ln2$ that

~~~math
                       \sum_{1\le s\lt b}N_s(a_0H)^s=o(M).              \tag{6}
~~~

Then for some $s$ in the indicated window,

~~~math
     \boxed{\begin{gathered}
          b\le s\le(1+o(1))M/(2\ln2),
       \\ H A_s^{1/(s-1)}
                   \ge 2\ln2\,\exp(J(s\ln2/M))-o(1).
     \end{gathered}}                                                  \tag{7}
~~~

In fact (6) can be replaced by the ability to destroy all the shorter successes by deleting $o(M)$ sites from a uniform $\lfloor a_0 M\rfloor$-set with probability bounded below. Under (6) this follows by expectation and Markov, deleting one site per short minimal set present. The property passes to any smaller uniform sample by subsampling and keeping the deletions that remain relevant.

Apply (5) with $m=n$ and $k=\lfloor aM\rfloor$ for $1/\ln2<a<a_0$ after these deletions. With probability tending to one $D$ is nonempty and has size at most $(1+\delta)k/2$ for any fixed $\delta>0$. It therefore contains a minimal successful set of size between $b$ and this upper cutoff. Consequently

~~~math
            \sum_{s=b}^{\lfloor (1+\delta)k/2\rfloor}
                         n A_s\,2^{-s}\frac{(k)_s}{(n)_s}
                                  \ge e^{-o(M)}.
~~~

Take a largest summand, use $\ln n=o(M)$ and the same factorial estimate as in (3), and let $a\downarrow1/\ln2$ and $\delta\downarrow0$ sufficiently slowly. This proves (7). The power $1/(s-1)$ is allowed because $s\asymp M$ and $\ln(1/H)=o(M)$.

The unsolved point in this implication is the short end. The error in (2) is subexponential in $M$, which need not mean subexponential in the size of a short minimal member. The [two-stage argument](minimal-supports-at-the-critical-density-by-sampling-in-two-stages.md#ordinary-minimal-supports-in-every-degree-range) works without (6) at a smaller base.
