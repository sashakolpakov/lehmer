# A fixed radius test with one permutation for all primes of a given length

## One integer from a permutation

Take $N\ge3$. At this length consider **all** odd primes $p$ with $`2^{N-1}<p<2^N`$ and all $x$ of order at least $N$ modulo $p$. An input means a pair $(p,x)$. Write $m(p,x)$ for the largest number of sites in $`V=\{0,\ldots,N-1\}`$ on which distinct subsets have distinct sums of powers of $x$, and put

~~~math
                        m_*=\min_{p,x}m(p,x).
~~~

Use $N$ if the family is empty. One may also use any prescribed subfamily throughout.

Reserve $i=\lfloor N/2\rfloor$. Choose **one permutation** of the $n=N-1$ remaining sites uniformly. For each $1\le b\le n$ use the first $K=\lfloor n/b\rfloor$ disjoint consecutive blocks of size $b$ in this permutation, ignoring the remainder. A block $J$ passes at $(p,x)$ if at least half its subsets $U$ can be paired injectively with subsets $W$ of $J$ so that

~~~math
       \sum_{j\in U}x^j-\sum_{j\in W}x^j=x^i\pmod p,
       \qquad |U\mathbin{\triangle}W|\ge b/3,
~~~

and the pairing uses at most $2^{\lfloor b/256\rfloor}$ different sets $U\mathbin{\triangle}W$.

Let $B$ be the least $b$ such that **some single input** passes on at least half the blocks of that size. Use $B=N$ if there is none. Both the input and the pairings may be chosen after the permutation is known. Compute the polynomial

~~~math
            F_N(z)=\frac1{n!}\sum_\pi z^{B(\pi)} .
~~~

**Theorem.** For absolute constants $c,C>0$,

~~~math
  \boxed{\begin{aligned}
    \Pr(B\le b)&\le(Cb/m_*)^{cN} &&(1\le b\lt N),
    \\ \Pr(B>b)&\le C\exp(-cb/m_*) &&(1\le b\lt N),
    \\ -\ln F_N(1/2)&\asymp m_* .
  \end{aligned}}                                                       \tag{1}
~~~

In particular the small-block estimate has $N$ in the exponent, even after searching all the primes and multipliers. It allows the **fixed** radius $1/2$ to see the same scale as the median. A lower tail with only $b$ in its exponent would not justify that step.

## Exposing a chosen collection of blocks first

For one uniform block at a fixed input, the [two probability bounds (2)](matching-with-a-small-binary-space-of-allowed-changes.md#one-probability-at-a-prescribed-dimension) with $\delta=1/16$, $\lambda=1/256$ give

~~~math
      1-C_1\exp(-c_1 b/m)\le \Pr(J\text{ passes})
                        \le (C_0b/m)^{c_0 b},\qquad m=m(p,x).          \tag{2}
~~~

We use the weaker test there for the upper bound and the stronger one for the lower bound.

Suppose $b\le n/2$, so $K\ge2$. If at least half the blocks pass, we can specify $h=\lfloor K/2\rfloor$ passing blocks. Expose these first in any fixed order. At every exposure there are $M\ge n-(h-1)b\ge n/2+b$ sites still available. For every history, the conditional probability of passing the next block is at most

~~~math
          \frac{\binom nb}{\binom Mb}(C_0 b/m)^{c_0 b}
                           \le 2^b(C_0b/m)^{c_0 b}.                    \tag{3}
~~~

Indeed the next block is a uniform subset of the remaining sites. Its set of passing possibilities is contained in the original set of passing possibilities. This handles the dependence between blocks.

There are at most $2^K$ choices of blocks and fewer than $4^N$ inputs. We have $h\ge K/3$, $bh\ge n/6$ and $bh\le n$. Therefore whenever $`C_0b/m_*\le1`$, a union bound also over every smaller block size gives

~~~math
        \Pr(B\le b)\le n\,4^N 2^{2n}
                           (C_0b/m_*)^{c_0 n/6}.
~~~

All prefactors are absorbed by increasing $C$ in (1) and taking, for example, $`c\le c_0/12`$. For $b>n/2$ or larger bases choose $C$ large enough that (1) is trivial.

Conversely take an input attaining $`m_*`$. Each block has the original uniform marginal, so the expected fraction failing is at most $`C_1\exp(-c_1 b/m_*)`$. Markov's inequality proves the upper tail with no condition on the dependence. For an empty family this bound follows by increasing $C$.

## Abelian and Tauberian directions

Choose $a>0$ so small that $Ca\le 1/2$. Splitting at $`a m_*`$ gives

~~~math
          F_N(1/2)\le 2^{-cN}+2^{-a m_*}.
~~~

The first term also bounds the probability of the empty event if $`a m_*<1`$. Since $B\ge1$, the sum gives $`-\ln F_N(1/2)\gg m_*`$ including bounded $`m_*`$. Conversely, for a sufficiently large absolute $A$ we have $`\Pr(B\le\lceil A m_*\rceil)\ge1/2`$ by the second bound or by $B\le N$. Thus $`F_N(1/2)\ge 2^{-1-\lceil A m_*\rceil}`$, proving (1). The same argument gives, uniformly for $`1\le v\le N/m_*`$,

~~~math
                       -\ln F_N(e^{-v})\asymp v m_* .                  \tag{4}
~~~

For a direct converse at the fixed radius, if $`F_N(1/2)\le e^{-\eta N}`$, then for every $b\le\eta N/(2\ln2)$ we have

~~~math
                       \Pr(B\le b)\le 2^b F_N(1/2)\le e^{-\eta N/2}.
~~~

Even the weaker condition $`\Pr(B>\lfloor a_0 N\rfloor)\ge\epsilon`$ for some fixed $`a_0,\epsilon>0`$ implies $`m_*\gg_{a_0,\epsilon} N`$ by (1), and hence exponential decay of $`F_N(1/2)`$. At a possibly smaller positive fraction of $N$, the proportion allowing early success is then exponentially small.

## One ordinary generating series

Form the series with nonnegative rational coefficients

~~~math
             \mathcal F(w)=\sum_{N\ge3}F_N(1/2)\,w^N .
~~~

Its radius $\mathcal R$ satisfies

~~~math
        \boxed{\displaystyle
            \ln\mathcal R=\liminf_{N\to\infty}
                          \frac{-\ln F_N(1/2)}N
                       \asymp\liminf_{N\to\infty}\frac{m_*}N .}        \tag{5}
~~~

The identity is the root test. By the [binary Sauer bound](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#the-late-tail) the ordinary count lies between $2^{m(p,x)}$ and $`\sum_{j\le m(p,x)}\binom Nj`$. Thus for the full family **uniform exponential growth is equivalent to $\mathcal R>1$**. All coefficients are defined by the single permutation experiment without a choice of a minimizing input in advance.

One can also phrase the remaining problem using only positive real derivatives. It suffices and is necessary that an absolute $`D<\infty`$ satisfy

~~~math
      \lim_{r\uparrow1}\frac{\mathcal F^{(j)}(r)}{j!}
                            \le D^{j+1}\qquad(j=0,1,2,\ldots).         \tag{6}
~~~

In fact for $a>0$, expand $(1+a)^N$ and interchange nonnegative sums. This gives

~~~math
            \mathcal F(1+a)
             =\sum_{j\ge0}a^j
                 \lim_{r\uparrow1}\frac{\mathcal F^{(j)}(r)}{j!}
~~~

with infinity allowed. For (6) take $`a<1/D`$. Conversely convergence at one such $1+a$ bounds each derivative divided by $j!$ by $\mathcal F(1+a)a^{-j}$. Ordinary convergence or any finite list of derivative bounds at one is insufficient for this argument. The uniform estimate (6) is open.

## A common binary space on all the passing blocks

The theorem still holds if the pairing requirement is strengthened. On each block identify the sites in increasing order with $1,\ldots,b$. Require a **single** binary subspace of dimension $\lfloor b/256\rfloor$ for all the passing blocks at that size. Its nonzero weights must lie within $b/16$ of $b/2$. In every passing block, for every coset, require an injection covering a fraction at least $15/16$ with the same target difference and with the binary change belonging to that coset.

Indeed the coset containing zero gives the original requirement in each passing block. For the reverse probability bound, choose one uniform subspace independently of the permutation and reuse it. Each block separately has the strong probability bound in (2), so Markov again gives the second line of (1). Existence of a common space has probability at least that of success with the random one. This version still uses only the permutation in defining $`F_N`$.

## One adjacent ratio along an arbitrary subsequence

Take the full family of inputs. Write $`a_N=F_N(1/2)`$ and

~~~math
        D_j=\lim_{r\uparrow1}\frac{\mathcal F^{(j)}(r)}{j!}
             =\sum_{N\ge\max(3,j)}\binom Nj a_N .
~~~

Every $`D_j`$ is finite, even without the desired growth bound. For $j\ge3$ let $`M_j=\lceil j\ln^4(3j)\rceil`$ and consider the entirely finite ratio

~~~math
        T_j=\frac{\displaystyle\sum_{N=j}^{M_j}\binom N{j+1}a_N}
                     {\displaystyle\sum_{N=j}^{M_j}\binom Nj a_N}.
~~~

**Dichotomy.** The following two alternatives are exhaustive.

* Under uniform exponential growth, both $`D_{j+1}/D_j`$ and $`T_j`$ are bounded.
* Under failure of uniform exponential growth, both ratios tend to infinity.

In particular a fixed bound for $`T_j`$ at **arbitrarily sparse unbounded orders** suffices. In fact a positive fraction of the denominator coming from $N\le A j$ for a fixed $A$ along such a subsequence also suffices.

### The tail and the upper bound

The [unconditional dimension estimate (2)](../2026-12-20/linear-additive-dimension-in-an-ordinary-power-window.md#one-algebraic-lift-controls-all-choices-of-positions) applied with width $N$, and the log measure bound there, imply

~~~math
      2^{-N}\le a_N\le
            \exp\left(-cN\left(\frac{\ln\ln N}{\ln N}\right)^3\right)
~~~

for large $N$ by (1). This proves finiteness of all the derivatives. For sufficiently large $j$, the two tails with $`N>M_j`$ in the ratio are each at most $e^{-4j}$. Indeed the exponent $cN(\ln\ln N/\ln N)^3$ there is at least $4(j+1)\ln N$. To check this divide by $\ln N$ and use eventual monotonicity of $N(\ln\ln N)^3/\ln^4 N$ and its value at $`M_j`$, which divided by $j$ tends to infinity. Thus even after multiplication by $N^{j+1}$ we can sum the majorant $N^{-3(j+1)}$. Both truncated sums are at least $2^{-j-1}$, giving

~~~math
                 T_j=\frac{D_{j+1}}{D_j}(1+O(e^{-3j})).
~~~

If uniform growth holds then $`a_N\le e^{-\eta N}`$ for a fixed $\eta>0$ and all large $N$. For $N\ge A j$ with $A$ sufficiently large the bound $\binom N{j+1}\le(\mathrm e N/(j+1))^{j+1}$ is at most $e^{\eta N/2}$. The resulting tail is $o(2^{-j})$ upon enlarging $A$. On $j\le N\le A j$, the quotient of binomial weights is $(N-j)/(j+1)\le A$. This proves the required upper bound.

### Escape of the mass under failure

Failure gives $`m_*(N)/N\to0`$ along **all** lengths by the [dimension comparison (3) and the reductions at every large bit length](../2026-12-20/the-abel-limit-of-additive-dimensions-at-finite-primes.md#upper-bounds-at-every-large-bit-length). In detail, a sequence of small rates gives $`m_*(N)/N\to0`$ along a subsequence since $`2^{m_*}`$ is a lower bound on the counts. The lower comparison in (3) of that note forces the infimum of the algebraic dimension rates to vanish. Its upper comparison then gives the assertion at all lengths. Consequently $`-\ln a_N=o(N)`$ by (1).

Fix $A\ge1$. The total denominator from $N\le A j$ is at most $2^{\lfloor Aj\rfloor+1}$ by the binomial sum identity. For a fixed integer $L>2^{A+2}$, the single term at $N=L j$ in the same denominator is at least

~~~math
                 \binom{Lj}{j} a_{Lj}\ge L^j\exp(-o(j)).
~~~

This term is inside the finite truncation eventually. The fraction from $N\le A j$ therefore tends to zero exponentially for every fixed $A$. But $`T_j`$ is exactly the mean of $(N-j)/(j+1)$ under the denominator weights. This proves divergence as well as the assertion about a positive fraction. The proof uses the reduction at all large lengths. A radius of one alone would give no such conclusion for an arbitrary nonnegative series.

Thus the obstruction can be stated without derivatives. For some finite $A$, retain a positive fraction of the weighted length count below $A j$ for infinitely many $j$. This last step remains open.

## A single random order for all lengths

In the permutation experiment we may use only powers of two for $b$, with the same default $N$. The early bound persists by inclusion, and in the late bound we can use the largest power of two at most $b$, losing at most a factor two in the exponent. Generate all the permutations by ordering the nonnegative integers by independent uniform labels on $[0,1]$ and restricting to each finite list of sites. Write $`B_N`$ for the dyadic test.

Under uniform growth the early bound gives $`\Pr(B_N\le aN)\le 2^{-cN}`$ for some $a,c>0$. Hence almost surely $`\liminf_N B_N/N>0`$. Under failure take lengths $`N_j`$ increasing with $`m_*(N_j)/N_j\le j^{-4}`$. By the upper tail, the chance of $`B_{N_j}>2N_j/j^2`$ is $O(e^{-c j^2})$. Summability now gives $`\liminf_N B_N/N=0`$ almost surely. Neither implication uses independence between lengths.

## A linear cutoff and a finite inequality for the mean

We can reduce the lengths needed for a test at $j$ to **exactly $j$ through $2j$** by changing the weights. This also gives an estimate in the positive direction at a single length. For $j\ge3$ put

~~~math
     W_{j,N}=4^{-j}\binom{2j}{N-j}a_N,\qquad
     A_j=\sum_{N=j}^{2j}W_{j,N},\qquad
     G_j=\frac{\sum_{N=j}^{2j}(2j-N)W_{j,N}}{j A_j}.
~~~

The rational number $`G_j`$ is the mean fractional distance from the right endpoint. In terms of $2j$ independent fair bits, add the number of ones to $j$, discard lengths greater than $2j$, and weight each remaining length by the permutation average $`a_N`$.

**Theorem.** There is an absolute $C$ such that for every $j\ge3$,

~~~math
    \boxed{\begin{aligned}
        jG_j^2 &\le -\ln A_j
                    \le -\ln a_{2j}+\ln(2j+1),
        \\ -\ln A_j &\le C\sum_{k=3}^{j-1}G_k+C\ln j .
    \end{aligned}}                                                       \tag{7}
~~~

In particular $`m_*(2j)\gg jG_j^2-\ln(2j+1)`$ whenever the right side is positive. For the full family the following are equivalent.

1. The ordinary binary sums grow uniformly exponentially.
2. $`\liminf_{J\to\infty}J^{-1}\sum_{j=3}^J G_j>0`$.
3. $`\limsup_{j\to\infty}G_j>0`$.

Thus even a margin along an arbitrarily sparse subsequence would suffice. Conversely a positive result forces a margin at a positive lower density of indices.

### Proof of the finite estimates

For $\lambda\ge0$, apply Jensen's inequality under the normalized weights and then use $`a_N\le1`$. Extending the binomial sum to its full range gives

~~~math
          A_j\exp(\lambda jG_j)
             \le \sum_{N=j}^{2j}W_{j,N}\exp(\lambda(2j-N))
             \le \cosh^{2j}(\lambda/2)
             \le \exp(j\lambda^2/4).
~~~

The last inequality follows by integrating $\tanh v\le v$ for $v\ge0$. Set $`\lambda=2G_j`$. The term $N=2j$ alone gives $`A_j\ge a_{2j}/(2j+1)`$ by maximality of the central binomial coefficient. This proves the first line of (7).

For the second line, first observe that $`1-G_j`$ is bounded below by an absolute positive constant. Indeed $`a_N\ge2^{-N}`$ gives

~~~math
       A_j\ge (9/32)^j\Pr\{\mathrm{Bin}(2j,1/3)\le j\}
                       \ge (9/32)^j/2 .
~~~

The last comparison follows by coupling with fair bits. The contribution of $N-j\le\epsilon j$ is at most

~~~math
                   4^{-j}\exp(2j H(\epsilon/2)),
       \qquad H(v)=-v\ln v-(1-v)\ln(1-v).
~~~

This is the usual binomial bound, obtained by weighting the sum by powers of $\epsilon/(2-\epsilon)$. Choose $\epsilon>0$ small enough that $`2H(\epsilon/2)<\ln(9/8)`$. The indicated contribution is then $`o(A_j)`$, and $`1-G_j`$ is the mean of $(N-j)/j$. The finitely many smaller indices also have a uniform positive lower bound by the term at $N=2j$ and $`a_{2j}\ge2^{-2j}`$.

Compare consecutive weights at the same $N$, counting the new weight as zero at $N=j$. With $u=(N-j)/j$ we get

~~~math
      \frac{W_{j+1,N}}{W_{j,N}}
        =\frac{(2j+2)(2j+1)(N-j)}
                 {4(3j+1-N)(3j+2-N)(3j+3-N)}
        \ge (1+3/j)^{-3}\frac{u}{(2-u)^3}.
~~~

Indeed $2-u\ge1$. The function $u/(2-u)^3$ is convex on $[0,1]$. Discard the new lengths beyond $2j$ and use Jensen again to obtain

~~~math
              \frac{A_{j+1}}{A_j}\ge
                         (1+3/j)^{-3}\frac{1-G_j}{(1+G_j)^3}.
~~~

Since $`1-G_j`$ is bounded below, the negative logarithm of the right side is at most $`C G_j+9/j`$. Sum over $j$ to obtain the second line of (7).

### Proof of the equivalence

Under growth, (1) gives $`a_N\le e^{-cN}`$ for large $N$. Then $`A_j\le e^{-cj}`$, so the second line of (7) gives assertion 2. Assertion 2 implies 3 since $`0\le G_j\le1`$. Under failure we proved above that $`-\ln a_N=o(N)`$ on all lengths. The first line of (7) then gives $`G_j\to0`$, which rules out 3.

The open inequality can therefore be written using only one interval of integers and positive weights. Find a constant $\epsilon>0$ such that for infinitely many $j$,

~~~math
       \sum_{N=j}^{2j}(2j-N)\binom{2j}{N-j}a_N
            \ \ge\ \epsilon j\sum_{N=j}^{2j}\binom{2j}{N-j}a_N .        \tag{8}
~~~

The construction of each $`a_N`$ requires finitely many counts. The quantifier over $j$ is still unbounded.

## A positive lower bound and the exact radius

Unconditionally the mean in assertion 2 satisfies, for sufficiently large $J$,

~~~math
       \boxed{\displaystyle
       \frac1J\sum_{j=3}^{J-1}G_j\gg
                     \left(\frac{\ln\ln J}{\ln J}\right)^3 .}         \tag{9}
~~~

Indeed $`A_J\le\max_{J\le N\le2J}a_N`$ and the unconditional estimate above gives a lower bound of order $J(\ln\ln J/\ln J)^3$ for $`-\ln A_J`$. The telescoping inequality (7) loses only $O(\ln J)$ in the sum. A fixed lower bound in place of the decaying right side of (9) along any sequence $J\to\infty$ would prove (8).

The weighted lengths also retain the exact radius information. Set $\eta=\ln\mathcal R$, $`p_0=1/(1+e^\eta)`$ and $`L=2p_0`$. Then

~~~math
        \limsup_j A_j^{1/j}=
               e^{-\eta}\left(\frac{1+e^{-\eta}}2\right)^2
                           =\frac{L}{(2-L)^3}.                        \tag{10}
~~~

Along every subsequence attaining this upper limit, $`G_j\to1-L`$.

Indeed, by (5), $0\le\eta\le\ln2$ and $`a_N\le e^{-\eta N+o(j)}`$ uniformly on $[j,2j]$, where one may take the positive part of the error. Replacing $`a_N`$ by $e^{-\eta N}$ gives the weights of $N-j$ under $`\mathrm{Bin}(2j,p_0)`$ times the $`j`$th power of the right side in (10). This proves the upper bound. For the reverse, take $N\to\infty$ with $`-\ln a_N/N\to\eta`$. Use $j=\lceil N/(1+L)\rceil$, so $j\le N\le2j$ eventually and $`N-j=2jp_0+O(1)`$. The binomial mass there is at least a constant times $1/j$, since the mode has mass at least $1/(2j+1)$ and the consecutive ratios within a bounded distance of it stay bounded above and below. Keeping this one term proves (10).

Finally the binomial mass at $`|(N-j)/j-L|\ge\epsilon`$ is at most $2\exp(-\epsilon^2 j)$ for fixed $\epsilon>0$ by the binomial tail bound. The uniform $e^{o(j)}$ error still leaves this contribution exponentially negligible along any subsequence attaining (10). This proves the asserted convergence of the mean. The identity determines the limit along these subsequences in terms of the radius. Proving $\mathcal R>1$ is precisely the unresolved part.
