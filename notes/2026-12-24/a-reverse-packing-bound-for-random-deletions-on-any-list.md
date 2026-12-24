# A reverse packing bound for random deletions on any list

## A comparison on a fixed slice

Take a list of $n$ elements of an abelian group. Write $L(D)$ for the fewest deletions from $D$ that make all its binary subset sums distinct. Let $I$ be a uniform $b$-set, $1\le b\le n$, and put $\beta=b/n$. Fix any set $J$ of positions. Write $`N_k(J)`$ for the number of words on $J$ with digits $0,\pm1$, exactly $k$ nonzero digits, and sum zero. Include the all-zero word and put

~~~math
          Z_{J,h}(z)=\sum_{k=0}^h N_k(J)z^k,\qquad
          Z_J(z)=Z_{J,|J|}(z).
~~~

For all such lists and sets,

~~~math
  \boxed{\displaystyle
    \frac{\ln Z_{J,\lfloor b/4\rfloor}(\beta/8)}{3\ln2}
         \le \mathbb E L(I\cap J)
         \le \ln Z_{J,b}(\mathrm e\beta).}                            \tag{1}
~~~

The lower estimate adds **all** returning supports up to the cutoff before taking a logarithm. It has no additive error even if only one support can occur.

For the [packing upper estimate](a-growing-exponent-for-signed-returns-at-every-prime.md#ordinary-subsets-at-every-prime) take an inclusion-maximal family of pairwise disjoint nonempty returning supports in $I\cap J$. Their union $F$ meets every nonempty return there, so $`L(I\cap J)\le |F|`$. Joining one signing on each gives a return on the union. Thus $e^{L(I\cap J)}$ is bounded by the sum of $`e^{|F|}`$ over all signed returns supported there. Each prescribed $k$-set occurs with probability at most $\beta^k$. Take expectations and use Jensen's inequality.

## Tilting the sample without paying for a tail

Choose $`0<q<1`$, put $p=q/(2-q)$ and use

~~~math
          a_k=\Pr\{\mathrm{Bin}(n-k,q)\le b-k\}\qquad(0\le k\le b).
~~~

We prove the more general comparison

~~~math
 \boxed{\displaystyle
    (\ln2)\,\mathbb E L(I\cap J)\ \ge
          \ \ln\left(1+\sum_{k=1}^b a_k N_k(J)(p/2)^k\right).}     \tag{2}
~~~

Take a Bernoulli sample $U$ of density $p$ with law $\nu$, and put $w(U)=2^{L(U\cap J)}$. For $D=U\cap J$ we have

~~~math
            w(U)\ge Z_D(1/2).                                       \tag{3}
~~~

Indeed the right hand side is the number of ordered pairs of binary words on $D$ with equal sum divided by $`2^{|D|}`$. Each signed difference on $k$ positions admits $`2^{|D|-k}`$ such pairs. For any first word, prescribing the bits of the second word on a minimum deletion determines that word uniquely if it exists.

Write $`B=\mathbb E_\nu w`$ and draw $U$ instead under the law $\mu=w\nu/B$. Expose its membership bits in order. Each next conditional probability $`\tau_i`$ of membership lies in $[p,q]$. Adding one position increases $L$ by zero or one, so the ratio of the two conditional averages of $w$ with that bit fixed to one and to zero lies in $[1,2]$. Thus the odds are multiplied by a factor in $[1,2]$ and $q=2p/(1+p)$.

Use independent uniforms at the successive thresholds $`\tau_i`$ and use the same uniforms with threshold $q$ to make a Bernoulli sample $V$ of density $q$. Then $U\subseteq V$. Given the entire outcome $U$, the uniforms are independent on their prescribed subintervals, since every threshold depends only on the preceding membership bits. The conditional probabilities of adding each site outside $U$ to $V$ are therefore independent with parameters

~~~math
               \frac{q-\tau_i}{1-\tau_i}\le\frac{q-p}{1-p}.
~~~

Write $`A=\{|V|\le b\}`$, $`h=\mathbb E[\mathbf1_A/w(U)]`$ under the coupling. We have $`0<h\le 1/B`$ and $`\Pr(A)=a_0`$. Conditioning on each size of $V$ up to $b$ gives a uniform set which can be completed uniformly to size $b$. Monotonicity and conditional Jensen give

~~~math
  (\ln2)\,\mathbb E L(I\cap J)
  \ \ge\ \mathbb E[\ln w(U)\mid A]\ \ge\ \ln(a_0/h).
~~~

To retain a lower bound even for rare returns, subtract the constant term **before** restricting to $A$. With $K(U)=\Pr(A\mid U)$,

~~~math
            B(a_0-h)=\mathbb E_\nu[(w(U)-1)K(U)] .
~~~

For a fixed $k$-set $F$, $k\le b$, we have $`\mathbb E_\nu[\mathbf1_{\{F\subseteq U\}} K(U)]\ge p^k a_k`$. Indeed, given $U$, the chance of staying within $b$ sites only decreases if all the extra probabilities are raised to $(q-p)/(1-p)$. Under $\nu$ conditional on $F\subseteq U$, this enlarged sample includes $F$ and has independent membership of probability $q$ elsewhere. Apply this bound to every nonempty term of (3). Since $`(a_0-h)/h\ge B(a_0-h)`$, we obtain (2).

Use $q=\beta/2$. Then $p/2\ge\beta/8$ and $`a_k\ge1/3`$ for $k\le b/4$ by Markov's inequality. Concavity of the logarithm proves (1). For $b\to\infty$ and $`k\le h_0=o(b)`$, one may instead take $q=(1-\eta)\beta$ with $\eta\to0$, $\eta\sqrt b\to\infty$ and $`h_0=o(\eta b)`$. The binomial variance bound then gives $`a_k=1-o(1)`$ uniformly, with $p/2\ge(1-\eta)\beta/4$.

The tilt used in the [random multiplier estimate (3)](a-growing-exponent-for-signed-returns-at-every-prime.md#counting-with-random-multipliers) concerns a product sample. Here the factor $`a_k`$ inside the logarithm is useful for passing to a prescribed size without subtracting a binomial error from the desired lower bound.

## A test on any shorter set of powers

Take the list $1,y,\ldots,y^{n-1}$ in a field with $y\ne0$. For any nonempty $J\subseteq[0,n)$, let $m=\max J-\min J+1$ and put

~~~math
 D_b=\frac{\mathbb E L(I)}b,\qquad
 P(J,z)=\frac{\ln Z_J(z)}{\beta |J|}.
~~~

Every translate fitting in the list has the same return polynomial since translation multiplies the reading by a common nonzero scalar. For these $n-m+1$ translates each site occurs at most $`|J|`$ times. A minimum deletion on $I$ restricts to a feasible deletion on every intersection. Apply (1) to each translate to obtain

~~~math
  \boxed{\displaystyle
     D_b\ge
      \frac{n-m+1}{3n\ln2}
          \frac{\ln Z_{J,\lfloor b/4\rfloor}(\beta/8)}{\beta |J|}.}   \tag{4}
~~~

For $m\le n/2$ and $`|J|\le b/4`$ this uses the full polynomial and gives $`D_b\ge P(J,\beta/8)/(6\ln2)`$. Positions in $J$ need not be consecutive. The cost of embedding the test in a much longer word is bounded independently of $m$.

For larger sets the tail at $\beta/32$ satisfies

~~~math
 \sum_{k>b/4}N_k(J)(\beta/32)^k
       \le\sum_{k>b/4}\left(\frac{\mathrm e b}{16k}\right)^k
       \ll \exp(-c b)
~~~

for an absolute $c>0$, by $`N_k(J)\le 2^k\binom nk`$. It follows that for every nonempty $J$ of span at most $n/2$,

~~~math
            P(J,\beta/32)\le 6(\ln2)D_b+
                                  O(e^{-cb}/\beta).                 \tag{5}
~~~

The same estimate holds for $J=[0,n)$ by direct use of (1).

### At the common sample size

Use $s,W,T,b,\mathcal R$ from [the common sample theorem (4)–(5)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#a-common-sample-size-for-almost-every-stride). If uniform growth fails, at all its retained minima and strides $r\in\mathcal R$ take $y=x^r$. We then have simultaneously for the full list and **every** nonempty set of span at most $n/2$,

~~~math
              P(J,\beta/32)\le(6\ln2+o(1))D_b .                     \tag{6}
~~~

Indeed $Q\le ns=o(b)$, $\ln(1/\beta)=O(W)=o(b)$ and $`D_b\ge\exp(-(1+o(1))Q)`$ by that theorem. Thus the error in (5) is $`o(D_b)`$ even when the mean deletion fraction is tiny.

For each fixed constant $C>0$, the same argument at the enlarged size $b'=\lceil(1+32C)b\rceil$ gives

~~~math
              P(J,C\beta)\le \exp(-c' W\ln W)                       \tag{7}
~~~

for large $W$, with $P$ still normalized using the original $\beta$. Indeed $b'\le n$ eventually, and the [upper bound on deletions](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted) applies unchanged up to constants. In its proof $`\ln(d_y/(\mathrm e b'))`$ differs from $`\ln(d_y/(\mathrm e b))`$ by $`O_C(1)`$. The normalized error in (5) is negligible here since $b\sim ns\exp(W-T)$ and $ns\ge\ln 2$.

### Extension through the original prime and beyond it

In fact (7) holds on the original prime for every nonempty $J$ of span at most $n/(32\sqrt s)$. At the minimizing unit $\alpha$ of that theorem, with $x^r$ replaced by $\alpha^r$, it holds for **every finite nonempty** $J$ of nonnegative positions.

To see the second assertion, take an integer $M$ arbitrarily large with $M\ge 2n$ and $M\ge2m$. At $\theta=\alpha^r$ the log count divided by $M$ is at most $3\sqrt s$ by partition into blocks of length at most $n$ and (8) of the common sample theorem. It is at least $\ln M(\theta)\gg\sqrt s\exp(-T/4)$ by the same native support estimate used there, writing $M(\theta)$ for Mahler measure. The single-digit argument there excludes coefficient one-norm up to $\exp(3T/2)$ at **every** length at $\theta$, because all exponents at $\alpha$ are multiples of the same large prime.

One can reduce to a prime bigger than $2^M$ preserving all these conclusions. Indeed let $B$ be the minimal polynomial of $\theta$, with unit constant term. Given a finite forbidden list of primes, choose a sufficiently large multiple of their product. The value of $B$ there has absolute value greater than one and no forbidden prime divisor. A prime divisor yields the reduction, and we forbid also all primes dividing the absolute norms of the finitely many nonzero differences and nonzero short readings being tested. Include differences of any two powers to ensure order at least $M$.

Use the upper deletion argument with this length $M$ and sample size $\lceil(1+32C)M\beta\rceil$. The rate bounds just proved give the same bounds on the dissociated fraction up to constants by Sauer, and the signed return estimate applies at every such prime. Now (5) at length $M$ implies (7) at $\theta$ since all signed comparisons on $J$ after translation are preserved. The rounding and tail errors are uniform since $M\ge 2n$.

Finally, through span $m\le n/(32\sqrt s)$ the original prime preserves all signed comparisons at $\alpha^r$. With $f,H$ as in (6) of the common sample theorem, a nonzero signed reading after translation back to the origin has log absolute norm at most $`mrH+f\ln(2m)\le (1+o(1))n/16+o(n)<\ln p`$ since $H\sim s$ and $f\ln(4n)=o(ns)$. This proves the first assertion.

Consequently the following is another sufficient positive estimate for [the remaining test (9)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-remaining-inequality). On the same set of widths and below the same rate threshold, seek a minimizing pair, one allowed stride and one nonempty set $J$ of span at most $n/(32\sqrt s)$ for which

~~~math
                   \ln Z_J(C\beta)\ge \beta |J| s^A                \tag{8}
~~~

with some absolute $A,C>0$. This contradicts (7) under failure. In particular one can sum returning words on any much shorter list whose length is chosen after inspecting the multiplier. Conversely if the maximum version of (9) holds, (1) gives (8) for $C=\mathrm e$ when the full list is allowed. Finding the required mass in (8) remains open.
