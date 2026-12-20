# A transition in the tail at the square root exponent

Let $p$ be uniform among the $n$-bit primes, $q$ the first prime at least $\sqrt n$ and $D=n/q$. Write $L_n(y)$ for the log number of distinct sums of subsets of $1,y,\ldots,y^{n-1}$ in the prime field divided by $n$. Fix $0<a<b<\ln2$. Let

~~~math
       N_p=\#\{y\in\mathbb F_p^\times:a\lt L_n(y)\lt b,\quad
               L_n(y^q)\lt a,\quad \mathop{\rm ord}_p(y^q)>p^{1/3}\}.
~~~

Let $h$ be the infimum of positive log Mahler measures of algebraic units. We give a quantitative obstruction to $h<a$ using rare primes at a prescribed bit length. For $a\le(\ln2)/68$ the [all-prime lower bound](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives $N_p=0$ eventually if $h\ge a$.

## The finite tail and the second moment

Suppose $h<a$. By [primitive descent](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#radical-degrees) fix a nontorsion unit $\beta$ of log measure $H<a$ whose minimal polynomial $P$ satisfies that $P(X^r)$ is irreducible for every positive integer $r$. Write $d=\deg P$. Take $B_p$ to be the part of $N_p$ with $P(y^{qj})=0$ for some $1\le j\le D$.

For every fixed $c>0$ and $C>0$,

~~~math
 \boxed{\begin{aligned}
     \Pr\!\left(B_p>D\exp\!\left(c\ln2\,
                           \frac{\ln n}{\ln\ln n}\right)\right)
                &= n^{-\min(2c,1)+o(1)},
     \\ \Pr(B_p>C n)&\asymp_{P,a,b,C}1/n .
 \end{aligned}}                                                       \tag{1}
~~~

For every fixed $r>0$ we also have

~~~math
      \boxed{\displaystyle
        \mathbb E\min(1,B_p/n)^r\asymp_{P,a,b,r}
                           n^{-\min(r/2,1)} .}                        \tag{2}
~~~

All the lower bounds hold for $N_p$ itself. In particular **any** of the following estimates along some unbounded sequence of bit lengths would imply $h\ge a$.

* $\Pr(N_p>Cn)=o(1/n)$ for one finite $C>0$.
* $\mathbb E\min(1,N_p/n)^r=o(1/n)$ for one fixed $r\ge2$.
* For one fixed $0<c<1/2$, an upper bound $O(n^{-2c-\epsilon})$ with some $\epsilon>0$ at the threshold in the first line of (1).

Only a single fixed polynomial family is used in the upper bounds in (1) and (2). We do not have the required upper estimates for the full count.

The [limiting law at fixed rescaled thresholds](the-mean-number-of-roots-along-a-radical-family.md#distribution-of-the-contribution-to-one-prescribed-power) does not by itself imply (1). The change at $c=1/2$ comes from primes where the prescribed $q$ divides the multiplicative index of a root.

## The upper bounds

Write $M=p-1$, $I(x)=M/\mathop{\rm ord}_p(x)$ for each root $x$ of $P$ at $p$ and $X_s$ for the number of those roots with $s\mid I(x)$. Use the [uniform splitting estimate (3)](the-mean-number-of-roots-along-a-radical-family.md#a-uniform-estimate-for-splitting),

~~~math
       \mathbb E X_s\ll_P\frac1{s\varphi(s)}
                 \quad\left(s\le L=\frac{n}{(\ln n)^2}\right).        \tag{3}
~~~

In particular $\Pr(X_q>0)\ll_P 1/n$. Outside this event, if $q\mid M$ then $B_p=0$. Otherwise the power $q$ permutes the group. For each $x$ and $j$ the number of solutions of $y^{qj}=x$ is $\gcd(j,M)$ if $\gcd(j,M)\mid I(x)$ and zero otherwise. Grouping $j$ by this divisor gives

~~~math
         \frac{B_p}{D}\le \sum_{P(x)=0}\tau_{\le D}(I(x)),\qquad
          \tau_{\le D}(v)=\#\{s\le D:s\mid v\}.                      \tag{4}
~~~

Each divisor $s$ appears at most $D/s$ times with weight $s$.

We first prove that the right side of (4) has bounded moments of every fixed order. An auxiliary estimate, for positive integers $k$, is

~~~math
                     \mathbb E\,\tau_{\le D}(M)^k
                                        \ll_k (\ln n)^{O_k(1)} .     \tag{5}
~~~

Indeed expand the power, group by the least common multiple $s\le D^k$ and use [Brun–Titchmarsh](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36) and the prime number theorem to bound $\Pr(s\mid M)\ll_k1/\varphi(s)$. This gives at most a constant times $\sum_{s\le D^k}\tau(s)^k/\varphi(s)$. The Euler product through $D^k$ has local factors $1+O_k(1/\ell)$ by summing $(j+1)^k/\varphi(\ell^j)$ over $j\ge1$. This proves (5) by the prime reciprocal sum bound.

If for some $x$ the least common multiple of the divisors in (4) exceeds $L$, adding divisors until first passing $L$ gives a preceding divisor of $I(x)$ in $(L/D,L]$. By (3) this costs probability at most $n^{-1/2+o(1)}$, since $\sum_{s>v}1/(s\varphi(s))\ll1/v$. The latter bound follows by dyadic summation of $\sum_{s\le t}s/\varphi(s)\ll t$ using $s/\varphi(s)=\sum_{j\mid s}\mu^2(j)/\varphi(j)$. On this event (5) and Cauchy–Schwarz make each fixed moment contribution $o(1)$. Otherwise the least common multiple itself is an $s\le L$ dividing $I(x)$, so the moment of order $k$ is at most

~~~math
          O_P(d^{k-1})\sum_{s\ge1}\frac{\tau(s)^k}{s\varphi(s)}<\infty
~~~

by (3) and the power mean inequality. This proves the moment assertion. In particular outside $X_q>0$, the probability of $B_p>Cn$ is $O_{P,C}(n^{-2})$ by the fourth moment. The same argument gives the upper half of (2), using the moment of order $r$ outside $X_q>0$ and the cap on that event.

### A growing threshold

Fix $0<\eta<1/4$. Except on a set of probability smaller than any fixed negative power of $n$, $M$ has at most $\lceil\ln n\rceil$ distinct prime divisors between $n^\eta$ and $D$. Indeed for $k=\lceil\ln n\rceil$ the products of $k$ such primes are at most $D^k=\exp(O((\ln n)^2))$, still in the uniform Brun–Titchmarsh range. Summing the probabilities of divisibility by these products gives at most

~~~math
       \frac{O(1)}{k!}
           \left(\sum_{n^\eta\le\ell\le D,\ \ell\ {\rm prime}}
                                    \frac1{\ell-1}\right)^k
                              \le \frac{O_\eta(1)^k}{k!}.
~~~

Thus the parts of divisors $\le D$ supported on these primes have at most $(1+\lceil\ln n\rceil)^{1/\eta}$ possibilities, since each part has at most $1/\eta$ prime factors with multiplicity.

For a root $x$ let $S(x)$ be the part of $I(x)$ supported on primes below $n^\eta$. If $S(x)>L$, a partial product of its prime factors belongs to $(L/n^\eta,L]$. By (3) this occurs for some $x$ with probability at most $n^{-1+\eta+o(1)}$. Otherwise $\tau_{\le D}(I(x))\le (\ln n+2)^{1/\eta}\tau(S(x))$ outside the preceding exceptional set. By (3) the probability of $\tau(S(x))>t$ for any root with $S(x)\le L$ is at most

~~~math
        O_P(1)t^{-k}\sum_{s\ge1}\frac{\tau(s)^k}{s\varphi(s)}
           \le O_P(1)t^{-k}\exp(O(k\ln(2k)\,2^{k/2}))
~~~

for any integer $k\ge2$, by the [Euler product bound](the-mean-number-of-roots-along-a-radical-family.md#a-sharp-tail-independent-of-the-family). Take

~~~math
        t=\frac{\exp(c\ln2\,\ln n/\ln\ln n)}
                           {d(\ln n+2)^{1/\eta}},\qquad
        k=\left\lfloor(1-\eta)\frac{2}{\ln2}\ln\ln n\right\rfloor .
~~~

The bound is $n^{-2c(1-\eta)+o(1)}$. Combining the exceptions, including $X_q>0$, and letting $\eta\downarrow0$ proves the desired upper exponent in (1).

## Splitting with an odd index

Let $R$ be odd and squarefree with $R\le n^{1/2+o(1)}$. Set $K=\mathbb Q(\beta)$ and $E=K(\mu_R,\beta^{1/R})$. Count degree-one prime ideals of $K$ over the bit interval which split completely in $E/K$. Their number divided by the number of rational primes of the interval is

~~~math
             \frac{1+o(1)}{[E:K]}\ \ge\ \frac{1-o(1)}{R^2}.          \tag{6}
~~~

Among those ideals, for each prime $\ell$ unramified in $K$ and not dividing $R$ with $R\ell\le n^{1-\epsilon}$ for a fixed $\epsilon>0$, the proportion with $\ell\mid M$ is $O_P(1/\ell)$.

These are the [splitting calculation (4)–(6)](more-than-linearly-many-multipliers-with-a-matching.md#counting-prime-ideals-with-a-common-radical) with its size conditions written in terms of $R$. At $s=1,\ell$ the abelian subgroup over $K(\mu_{Rs})$ for $E(\mu_s)/K$ has odd order dividing $R$. Its conductor and discriminant parameter has logarithm $O_P(Rs\ln(2Rs))=o(n)$, by the local conductor bound there. The errors in [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3) are therefore $o(1)$ at both ends of the bit interval. For $s=1$ the exceptional zero argument in the linked calculation applies to every such odd squarefree $R$. A possible simple real zero sufficiently close to one descends through the odd subgroup to the cyclotomic extension of $K$, then to a quadratic extension of $K$ with discriminant at most $|\Delta_K|^2 R^d$ by tame ramification. The reciprocal distance from one is $O_P(\ln(2R)+\sqrt R)=o(n)$ by Stark's bound. The exceptional term is negligible, proving (6) after removing higher residue degrees. For $s=\ell$ only the upper estimate is needed and the identity class permits dropping the subtractive term. The field $E$ is unramified at $\ell$, so $[E(\mu_\ell):E]=\ell-1$. This proves the conditional bound. Each selected ideal gives a reduction $x$ with $R\mid I(x)$, and each rational prime accounts for at most $d$ ideals.

Choose a closed interval $[u,v]\subset(0,1)$ of positive length on which the [radical support function](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#the-interval-traversed-by-one-polynomial) is strictly between $a$ and $b$. For every $uD\le j\le vD$, all solutions of $y^{qj}=x$ for any root $x$ then contribute to $B_p$, outside an exponentially small proportion of primes. Indeed the [transfer estimate (6)](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#transferring-the-interval-to-a-prime) gives the rate at $y$ since $qj/n=j/D$. The rate at $y^q$ is at most $F(j/n)<a$ since $j/n\le1/q$ and $\limsup_{t\downarrow0}F(t)\le H<a$. The same transfer excludes reductions $x$ of order at most $p^{1/3}$. Its proof bounds both exceptional proportions by $O_P(e^{-\delta n})$ for some $\delta>0$, so (6) absorbs the exclusions. For a single $x$ different $j$ yield disjoint solutions since the order of $y$ exceeds $p^{1/3}>n$ for large $n$.

## Moderate thresholds

Let $0<c<c'<1/2$ and let $R$ be the product of the odd primes through $c'\ln n$. Then $R=n^{c'+o(1)}$ and

~~~math
            \tau(R)=\exp((c'+o(1))\ln2\,\ln n/\ln\ln n)
~~~

by the prime number theorem. Take the splitting ideals in (6) and discard the cases $q\mid M$. Their relative cost is $O_P(1/q)$ by the conditional bound, since $Rq\le n^{1-\epsilon}$ for some fixed $\epsilon>0$.

For each $s\mid R$ take $j=s\ell$ with $\ell$ prime in $[uD/s,vD/s]$. There are $\gg_{u,v} D/(s\ln n)$ choices by the prime number theorem, uniformly because the left endpoint exceeds a fixed positive power of $n$. In particular these primes exceed every factor of $R$. The numbers $j$ are distinct since their unique prime factor above $c'\ln n$ recovers $\ell$. Keep $\ell\nmid M$. Before removal the total weight, assigning weight $s$ to each choice, is at least a constant times $D\tau(R)/\ln n$. The expected fraction of weight removed on the splitting ideals is $o(1)$ by the conditional estimate, since every $\ell$ tends uniformly to infinity and $R\ell\le RD\le n^{1-\epsilon}$ for some fixed $\epsilon>0$. A proportion tending to one retains at least half the weight. Each retained choice gives exactly $s$ solutions since $\gcd(qj,M)=s\mid I(x)$. Thus on a proportion at least $n^{-2c'+o(1)}$ of all primes,

~~~math
                  B_p\gg_{u,v} D\tau(R)/\ln n
                              >D\exp(c\ln2\,\ln n/\ln\ln n)
~~~

for large $n$, with the implied constant absorbed in the strict comparison. Letting $c'$ decrease to $c$ gives the lower exponent in this range.

## A linear threshold

Now let $z$ be a sufficiently large fixed integer and put $A=\prod_{3\le\ell\le z,\ \ell\ {\rm prime}}\ell$ and $R=Aq$. This time the splitting event itself guarantees $q\mid I(x)$. By (6) it has probability $\gg_{P,z}1/n$ for at least one root $x$.

We claim that on at least half the splitting ideals, for every $s\mid A$ there are at least

~~~math
          \frac{(v-u)D}{2s}
                 \prod_{\ell\le z,\ \ell\ {\rm prime}}(1-1/\ell)      \tag{7}
~~~

integers $k$ in $[uD/s,vD/s]$ coprime to $M$. First exclude all primes through $z$ by periodicity, which gives twice (7) up to $O_z(1)$. Write $f_z$ for the product there. The number removed by the remaining prime factors of $M$ is at most

~~~math
      \frac{vD}{s}
                  \sum_{\substack{z<\ell\le D,\ \ell\ {\rm prime}
                                   \\ \ell\mid M}}1/\ell .
~~~

For $z<\ell\le n^{1/4}$ the conditional expectation of this sum of reciprocals is $O_P(1/z)$ by (6), choosing $z$ beyond the primes ramified in $K$. The constant is independent of the fixed $z$ for all sufficiently large $n$ depending on $z$, since $[E(\mu_\ell):E]=\ell-1$ and the relative errors vanish. For $n^{1/4}<\ell\le D$ the earlier factorial estimate makes the sum at most $(1+\ln n)n^{-1/4}$ outside a set of probability smaller than any fixed inverse power of $n$. This remains negligible relative to (6). Since $f_z\gg z^{-1/2}$ by including all odd integers from three to $z$ and using $\ln(1-1/j)=-1/j+O(1/j^2)$ there, Markov's inequality proves the claim for sufficiently large fixed $z$.

Put $j=sk$. For a retained $k$, $\gcd(qj,M)=qs\mid I(x)$, so there are exactly $qs$ solutions. Different $s$ give disjoint choices of $j$ since $\gcd(j,M)=s$. Summation of (7) yields

~~~math
                B_p\ge \tfrac12(v-u) f_z\tau(A)\,n .
~~~

As $z\to\infty$, $f_z\tau(A)\to\infty$ by the prime number theorem. Choose $z$ before letting $n$ grow, large enough that the coefficient exceeds $C$. Passing from ideals to primes loses at most the fixed factor $d$. This proves the linear lower bound and the remaining cases $c\ge1/2$ of (1), since every fixed threshold in its first line is $o(n)$.

For $r\ge2$ the linear lower bound gives the lower bound in (2). For $0<r<2$ use the [nonzero limiting law (9)](the-mean-number-of-roots-along-a-radical-family.md#distribution-of-the-contribution-to-one-prescribed-power) to obtain $B_p\gg_{P,a,b}D$ on a positive proportion of primes. This proves (2).

In particular the normalized variables $B_p/D$ have converging means but their squares are not uniformly integrable. Indeed on $B_p>n$ their squares exceed $q^2$ on a proportion $\gg1/n$ of the primes. Replacing the finite experiment by its limiting law would miss this part of the second moment.

The untruncated moments also satisfy

~~~math
               \mathbb E(B_p/n)^r=n^{-\min(r/2,1)+o(1)}
                                   \qquad(r>0\ \text{fixed}).
~~~

Indeed $\gcd(qj,M)\le q\gcd(j,M)$ gives $`B_p/n\le d\,\tau_{\le D}(M)`$ on every prime by grouping $j$ as in (4). On $X_q>0$ use Hölder with any fixed integer $k>r$, (5) and the probability $O_P(1/n)$ to bound this part of the moment by $O_{P,k,r}(n^{-1+r/k}(\ln n)^{O_k(1)})$. Let $k$ grow after taking the logarithmic upper limit in $n$. The complement has the bound $O_{P,r}(n^{-r/2})$ already proved and (2) supplies the lower bound. For $0<r<2$ this gives the stronger two-sided order $n^{-r/2}$ up to constants.
