# Signed ratio tests on the cycles of one permutation

The first equality at each width gives a test on a single uniform permutation of the original bit length. We prove an exact formula for its loss of probability as the length increases, and a bound for every multiplier in every sufficiently large prime cycle. The test uses the raw first widths. It avoids both the running maximum and the ninth power in the [coefficient sign argument](a-positive-series-from-first-signed-widths.md#a-finite-count-at-each-index).

## The experiment

Use the first widths $r_k$ from the linked finite count and $r_1=0$. To recall the construction, for each $k\ge2$ take $w=k^4$, and the primes of $w^2$ bits with a multiplier $x$ of order at least $w^2$. Write $A_b(x)$ for subset sums of the first $b$ powers starting at one and $D_b(x)=A_b(x)-A_b(x)$. Let $d$ be the least degree in $[1,w)$ of an integer polynomial vanishing at $x$ with coefficient one-norm at most $2^{d+1}$, using $w$ by default. Choose any minimizer of $|A_w(x)|2^{k^3 d}$. If the minimum is at least $2^{w/1024}$ or there is no pair, use $r_k=0$. Otherwise use the first $1\le b\le w$ for which

~~~math
                D_b(x)\cap 2^k D_b(x)\ne\{0\},
~~~

taking $r_k=w$ if necessary. Fix the tie choices throughout.

Draw a uniform permutation of $N$ labels, one of them distinguished. For each cycle of length $k$, independently shuffle $k^2$ white cards and $r_k$ red cards. The cycle fails if its first card is red. Thus its failure probability is

~~~math
                 u_k=\frac{r_k}{k^2+r_k}=k b_k.
~~~

One can run this test without first finding $r_k$. When the score cutoff gives $r_k=0$ the cycle succeeds automatically. Otherwise randomly order $k^2$ white cards and $w$ cards numbered $1,\ldots,w$. Let $b$ be the **smallest** number preceding the first white card, with default $w+1$. The cycle fails if $b\le r_k$. Thus $b=w+1$ gives success, $b=1$ gives failure, and for the remaining outcomes it suffices to test for a nonzero ratio on just the first $b-1$ sites. Its presence gives success. Indeed failure means some card numbered at most $r_k$ precedes all the white cards.

Let $Q_N$ be the probability all cycles **other than** the one containing the distinguished label succeed. Let $`D_N^*`$ be the probability that the distinguished cycle is the only failure. All the probabilities are rational.

**Theorem.** We have $Q_1=1$ and

~~~math
           Q_N-Q_{N+1}=\frac{D_N^*}{N+1},\qquad
           \ln|A_m(x)|\gg m Q_m                                      \tag{1}
~~~

at every sufficiently large prime of bit length $m$ and every $x$ of order at least $m$. Uniform exponential growth is equivalent to either of the following assertions.

1. Along an unbounded sequence of sizes the probability $Q_N$ stays above an absolute positive constant.
2. We have $`\sum_{N\ge1}D_N^*/(N+1)<1`$.

The series is always at most one. The strict inequality is open.

## The loss identity

Let $T_N$ be the probability of success on **all** cycles and put $T_0=1$. The distinguished cycle has length uniform on $1,\ldots,N$, since each length gives $(N-1)!$ permutations by choosing and ordering the other members and then permuting the complement. Conditional on that cycle, the complement is uniform. Hence

~~~math
      NQ_N=\sum_{j=0}^{N-1}T_j,\qquad
      NT_N=\sum_{k=1}^N(1-u_k)T_{N-k},\qquad
      T_N=Q_N-D_N^*.
~~~

It follows that $(N+1)Q_{N+1}=NQ_N+T_N$, giving the first part of (1). In particular,

~~~math
                Q_N=1-\sum_{k\lt N}\frac{D_k^*}{k+1}.
~~~

## A finite comparison with the exponential

Write $V_j=\sum_{k=1}^j u_k/k$ and $V_0=0$. For **any** probabilities $0\le u_k\le1$,

~~~math
            e^{-V_{N-1}}\le Q_N\le e^{1-V_{N-1}} .                     \tag{2}
~~~

Indeed for $|z|<1$ the recurrence for $T_N$ gives

~~~math
      \sum_{j\ge0}T_j z^j=
         \exp\left(\sum_{k\ge1}(1-u_k)z^k/k\right).
~~~

Truncate the exponent through $N-1$. Evaluating the resulting exponential at one bounds $NQ_N$ from above by positivity, giving the upper bound since $\sum_{k<N}1/k\le1+\ln N$. For the lower bound put $h_j=[z^j]\exp(\sum_{k\ge1}u_k z^k/k)$. Multiplication of the two exponentials gives $1/(1-z)$. Sum its first $N$ coefficients to obtain

~~~math
                 N=\sum_{i+j\lt N}h_i T_j\le e^{V_{N-1}}N Q_N .
~~~

This proves (2), including $N=1$.

There is a useful refinement at the same cost. Write $\mu_N=N^{-1}\sum_{k<N}u_k$. Since $Q_{N-i}\ge Q_N$,

~~~math
   N=\sum_{i\lt N} h_i(N-i)Q_{N-i}
     \ \ge\ Q_N\sum_{i\lt N}(N-i)h_i
     \ \ge\ Q_N e^{V_{N-1}}N(1-\mu_N).
~~~

In the last step take the coefficients of the exponential with the exponent truncated at $N-1$. Include the additional nonpositive terms $i\ge N$, then evaluate the exponential and its derivative at one. In particular

~~~math
         1\le Q_N e^{V_{N-1}}
                 \le \min\{e,1/(1-\mu_N)\}=1+O(\mu_N).               \tag{3}
~~~

## Returning to the original bit length

Use the degree bound from [the comparison of first widths](a-positive-series-from-first-signed-widths.md#a-uniform-error-bound-for-the-widths),

~~~math
       E_s=\min\left\{\frac{\ln2}{1024},
                   \inf_\alpha\left(H(\alpha)+\frac{d(\alpha)\ln2}s\right)
                      \right\},
~~~

where the infimum is over nontorsion algebraic units of degree $d(\alpha)$ and log measure $H(\alpha)$. By (3)–(4) at that link for the raw $b_k$, for a fixed real $C$ we have

~~~math
    V_{N-1}=\ln(1/E_N)+C+O(\ln(2N)/N).
~~~

Consequently (2) gives $Q_N\asymp E_N$. The [argument after (8)](a-positive-series-from-first-signed-widths.md#the-absolutely-convergent-series) gives $\ln |A_m(x)|/m\gg E_m$ for every eligible pair at bit length $m$. This proves the second part of (1). The characterization by the positive limit of $E_N$ gives both equivalences.

In fact the limiting probability is exactly

~~~math
                 \lim_{N\to\infty}Q_N=e^{-C}\lim_{N\to\infty} E_N .
~~~

If $E_N\to0$ this follows from (2). Otherwise $\sum u_k/k$ converges, so $\mu_N\to0$ by removing a fixed initial segment, and (3) applies.

## Matching the least count at almost every size

Let $s_m$ be the minimum of $\ln|A_m(x)|/m$ at primes of **exactly** $m$ bits and orders at least $m$. In the case of a zero limiting probability there is also a converse to the lower bound in (1), with the same constant $C$ as above. Write

~~~math
       R_j=\max_{2^j\le m<2^{j+1}}
                \left|\ln\frac{s_m}{e^C Q_m}\right| .
~~~

Then for all sufficiently large starting indices $j_0$,

~~~math
                \boxed{\sum_{j_0\le j\le J} R_j\ll(\ln J)^2 .}          \tag{4}
~~~

In particular, outside at most $O(\sqrt J(\ln J)^2)$ bands through $J$, the relative error is $O(1/\sqrt j)$ simultaneously at **every bit length** in the band.

Indeed $E_s\to0$. For $l=\lfloor m/(\ln m)^2\rfloor$ we have

~~~math
                     E_m\le s_m\le E_l
~~~

eventually. For the lower bound use the same simultaneous degree and measure estimate as in (1), now using $E_m\to0$ if the pair already has rate above its fixed cutoff. For the upper bound take a unit attaining $E_l$ below its cap. Its degree $d$ satisfies $d\le l$, so $d\ln m=o(m)$. The [uniform reducing prime estimate (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) gives a reducing root at an eligible pair. The [power basis bound (2)](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) gives a log count at most $mH+d\ln(2m)\le m E_l$ eventually.

For $2^j\le m<2^{j+1}$ put $h_j=\lfloor 2^j/(j+1)^2\rfloor\le l$ for large $j$. We have

~~~math
   \mu_m\le h_j/m+\sum_{h_j\le k\lt m}u_k/k
               \le O(1/j^2)+\ln(E_{h_j}/E_{2^{j+1}}).
~~~

Here the cumulative approximation has error $O(\ln(2h_j)/h_j)$ at these endpoints. By (3), $R_j\ll 1/j^2+\ln(E_{h_j}/E_{2^{j+1}})$. Every nonnegative adjacent log decrease of $E$ occurs at most $O(\ln J)$ times on summing these intervals through $J$, as $h_j\ge 2^{j-O(\ln j)}$. The sum of decreases through $2^{J+1}$ is $O(\ln J)$ by the degree bound. This proves (4).

The comparison uses the same permutation experiment throughout. It leaves open whether its success probability has a positive limit.

## A deterministic subset of the symmetric group

There is also a version with **no auxiliary randomness and no distinguished cycle**. For a permutation of $`\{1,\ldots,N\}`$, in every cycle of length $k\ge2$ measure the forward distance $i$ from its smallest label to its second smallest. The allowable distances satisfy

~~~math
                   \boxed{i k^2>(k-1-i)r_k.}                          \tag{5}
~~~

Fixed points always pass. Write $\mathcal G_N$ for the set of permutations passing at every cycle. Then

~~~math
        \ln |A_m(x)|\gg m\,\frac{|\mathcal G_m|}{m!},\qquad
        \lim_{N\to\infty}\frac{|\mathcal G_N|}{N!}
                   =e^{L-C}\lim_{N\to\infty} E_N ,                    \tag{6}
~~~

where $0\le L\le1$ is given below. In particular the density always has a limit. Proving that a fixed positive fraction pass along **any unbounded sequence** of sizes would suffice for uniform growth.

For $i=k-1$ the cycle always passes. Otherwise put $B=\lceil i k^2/(k-1-i)\rceil-1$. Whenever the score is below its cap and $B<k^4$, condition (5) asks for a nonzero ratio at the one prescribed prefix $B$. When $B\ge k^4$ the condition is automatic. No separate search for a first occurrence is needed.

Conditional on the partition into cycle supports, the cyclic orderings are independent and uniform, so each distance is uniform on $1,\ldots,k-1$. Thus the failure probabilities are

~~~math
        v_1=0,\qquad
        v_k=\frac{\lfloor(k-1)u_k\rfloor}{k-1},\qquad
        L=\sum_{k\ge2}\frac{u_k-v_k}k\le\sum_{k\ge2}\frac1{k(k-1)}=1.
~~~

Use $\widetilde Q_N,\widetilde T_N$ for the probabilities above with these failure probabilities, so $\widetilde T_N=|\mathcal G_N|/N!$. The two estimates in (2) give $\widetilde T_N\le \widetilde Q_N\le e^2 Q_N$ and the same limiting argument using (3) gives $\lim \widetilde Q_N=e^{L-C}\lim E_N$. If this is zero, $\widetilde T_N$ tends to zero. Otherwise $\sum v_k/k$ converges and the probability the distinguished cycle fails is $N^{-1}\sum_{k\le N}v_k\to0$. This bounds $\widetilde Q_N-\widetilde T_N$ and proves (6).
