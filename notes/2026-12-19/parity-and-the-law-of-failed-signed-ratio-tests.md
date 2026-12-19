# Parity and the law of failed signed ratio tests

One can allow arbitrarily many failures in the [permutation test](signed-ratio-tests-on-the-cycles-of-one-permutation.md#a-deterministic-subset-of-the-symmetric-group) and ask only about **parity**. No distinguished cycle or extra random choices are used. We prove a Poisson approximation for the number of failures even when the minimizing degrees change abruptly.

## A single parity statistic

Let $\pi$ be uniform on permutations of $1,\ldots,N$. A cycle of length $k\ge2$ fails if the forward distance $i$ from its least label to its second least satisfies

~~~math
                           i k^2\le(k-1-i)r_k ,
~~~

where $r_k$ is the [first signed width](a-positive-series-from-first-signed-widths.md#a-finite-count-at-each-index) at the scalar $2^k$. Fix the selections throughout. A fixed point always passes. Let $X_N$ count failed cycles and put

~~~math
       u_k=\frac{r_k}{k^2+r_k},\qquad
       v_k=\frac{\lfloor(k-1)u_k\rfloor}{k-1}\quad(k\ge2),
       \qquad u_1=v_1=0,\qquad \lambda_N=\sum_{k\le N}v_k/k .
~~~

Thus $\lambda_N$ is the expected number of failures, as also follows from (4) below. Denote total variation distance between probability laws by $d_{\rm TV}$, the supremum over events of the absolute difference of probabilities.

**Theorem 1.** For the entire sequence,

~~~math
     d_{\rm TV}\big(\mathcal L(X_N),\mathrm{Pois}(\lambda_N)\big)
                       \longrightarrow 0,\qquad
     d_{\rm TV}\big(\mathcal L(X_N),\mathrm{Pois}(\lambda_N)\big)
                       \ll \frac1{1+\lambda_N}.                        \tag{1}
~~~

Let $q$ be the limiting fraction of permutations passing every cycle. Then

~~~math
           \boxed{\displaystyle
             \lim_{N\to\infty}\Pr(X_N\text{ even})=\frac{1+q^2}{2}.}   \tag{2}
~~~

In particular, to prove uniform exponential growth of the original subset counts it suffices to prove

~~~math
                     \limsup_{N\to\infty}\Pr(X_N\text{ even})>1/2 .
~~~

This strict inequality would follow even from a fixed positive parity bias on an arbitrarily sparse unbounded sequence of sizes. It remains open. If uniform growth fails, the residues of $X_N$ become uniform modulo every fixed integer $h\ge2$, and $X_N$ tends to infinity in probability.

Indeed the [comparison with the degree bound](signed-ratio-tests-on-the-cycles-of-one-permutation.md#returning-to-the-original-bit-length) gives, for some real constant $C'$,

~~~math
                 \lambda_N=\ln(1/E_{N+1})+C'+O(\ln(2N)/N),            \tag{3}
~~~

since rounding $u_k$ down to $v_k$ costs a convergent sum with tail $O(1/N)$. Here $E_s$ is the minimum of the log measure plus $(\ln2)d/s$ over nontorsion units of degree $d$, capped above by $(\ln2)/1024$. It has positive limit exactly in the case of uniform exponential growth. In particular $\lambda_N=O(1+\ln\ln(3N))$.

By (1) we have $q=\exp(-\lim\lambda_N)$ with $e^{-\infty}=0$. A Poisson variable of mean $\lambda$ has generating function $\exp(\lambda(z-1))$. Taking $z=-1$ proves (2). If $\lambda_N\to\infty$, every other fixed root of unity except one also gives a vanishing limit. Fourier inversion on the finite cycle proves the residue assertion, and every fixed finite set of counts has vanishing probability by (1).

## Removing one failed cycle

Set $X_0=0$. For any function $f$ on nonnegative integers,

~~~math
           \mathbb E[X_N f(X_N)]
                =\sum_{k=1}^N\frac{v_k}{k}
                           \mathbb E f(1+X_{N-k}).                    \tag{4}
~~~

To verify this, count a permutation with a specified failed cycle of size $k$. Choose its labels, order them cyclically with a failure, and permute the remainder freely. The number divided by $N!$ is

~~~math
             \binom Nk (k-1)! v_k (N-k)!/N!=v_k/k .
~~~

Conditional on this choice the remainder is uniform and inherits an ordering of its labels. Only relative order enters the test.

For each $k$ we will couple the two variables $X_N$ and $X_{N-k}$ so that

~~~math
       B_N=\sum_{k=1}^N\frac{v_k}{k}
                     \mathbb E|X_N-X_{N-k}|\ll 1 .                    \tag{5}
~~~

We also prove $B_N\to0$ if $\sum_k v_k/k$ converges.

### A bound for translated failure probabilities

Write $w_i$ for the weights from [the running maximum argument](a-positive-series-from-first-signed-widths.md#the-running-maximum-costs-a-summable-error). Then $0\le w_i\le1$, $i w_i$ is nondecreasing and

~~~math
                   \sum_{i\le N}|v_i-w_i|\ll\ln^2(2N).
~~~

Indeed (3) of that argument implies $\sum_{i\ge l}|u_i-w_i|/i\ll\ln(2l)/l$. Removing the denominator on $l\le i<2l$ costs a factor at most $2l$. Sum dyadically and use $|v_i-u_i|\le1/(i-1)$ for $i\ge2$.

For $1\le k\le N/2$ it follows that

~~~math
       \sum_{i=1}^{N-k}|v_{i+k}-v_i|
                 \ll k(1+\ln(N/k))+\ln^2(2N).                        \tag{6}
~~~

In fact $w_{i+k}\ge i w_i/(i+k)$ bounds each downward change by $k/(i+k)$. By cancellation the total upward change is at most the total downward change plus $k$. This proves (6) on adding the errors above.

### Coupling the ordered cycle lengths

Take independent cuts at positions $j\ge1$ with probabilities $1/j$, including the certain cut at one. At size $n\ge1$ use cuts through $n$ and a forced endpoint at $n+1$. Read the gaps from right to left. Their lengths have the law of successive cycle lengths when removing the cycle of the least remaining label at each step. In fact the last random cut is uniform on $1,\ldots,n$ by the product of the probabilities of no later cut. Given its position $j$, the earlier cuts are independent with their original laws and give the same experiment at size $j-1$. This is exactly the recursion for the uniform permutation.

Attach an independent uniform variable on $[0,1]$ to each random cut. Mark the gap starting there if the variable is at most $v_i$ for its length $i$. Conditional on the cycle supports the cyclic orders are independent, so the number of marks has law $X_n$. Use the same cuts and variables for both sizes.

Put $m=N-k$. If there is at least one additional cut between $m+1$ and $N$ inclusive, the two counts differ by at most the number of additional cuts plus one. This event contributes at most $2\sum_{j=m+1}^N 1/j$ to the expected difference. When $m>0$ and there is no such cut, only the last gap changes. Its old length is uniform on $1,\ldots,m$, independently of the absence of additional cuts. With the shared variable, the conditional expectation of the absolute difference is exactly

~~~math
                        \frac1m\sum_{i=1}^m|v_{i+k}-v_i|.
~~~

For $k\le N/2$ use (6) to bound the full expectation by

~~~math
              O\left(\frac{k}{N}(1+\ln(N/k))
                         +\frac{\ln^2(2N)}N\right).
~~~

Summing with weights $v_k/k\le1/k$ costs $O(1)$, since $\sum_{k\le N}\ln(N/k)\le N$ by integration. For $k>N/2$ use just one for the last-gap change and $2/N$ for the weights. The double sum costs $O(1)$ since

~~~math
           \sum_{m=0}^{N-1}\sum_{j=m+1}^N 1/j=N .
~~~

This proves (5), including $m=0$. If $\lambda_N$ stays bounded then $\mathbb E|X_N-X_{N-k}|\le2\sup_N\lambda_N$, while the expectation at each fixed $k$ tends to zero by the small-$`k`$ estimate. Summability of $v_k/k$ gives $B_N\to0$ by dominated convergence.

## The Poisson estimate

For completeness, take $\lambda=\lambda_N>0$, a Poisson variable $Z$ with this mean and probabilities $s_i=\Pr(Z=i)$. Given any event $A$ on the nonnegative integers, set $h(i)=\mathbf1_A(i)-\Pr(Z\in A)$ and

~~~math
             f(j+1)=\frac{\sum_{i=0}^j s_i h(i)}{\lambda s_j},
                        \qquad f(0)=0 .
~~~

Then $\lambda f(j+1)-jf(j)=h(j)$ for all $j\ge0$ and

~~~math
                    |f(j+1)-f(j)|\le 2/\lambda\quad(j\ge1).
~~~

Indeed for $j<\lambda$ the lower tail through $j-1$ divided by $s_{j-1}$ is at most $\lambda/(\lambda-j)$ by a geometric bound. For $j>\lambda$ the upper tail from $j$ divided by $s_{j-1}$ is at most $\lambda/(j-\lambda)$, and the numerator for $f(j)$ can be written using this tail by centering. Hence $`|j-\lambda|\,|f(j)|\le1`$, which gives the difference bound also at equality.

Taking the expectation of the equation at $X_N$ and using (4) now shows

~~~math
      |\Pr(X_N\in A)-\Pr(Z\in A)|
         \le \sum_{k=1}^N\frac{v_k}k
             \mathbb E|f(1+X_N)-f(1+X_{N-k})|
         \le 2B_N/\lambda_N .
~~~

If $\lambda_N=0$ both laws are concentrated at zero. Otherwise apply (5), using its vanishing conclusion when the limiting mean is finite and positive. Together with the trivial bound one, this proves (1).
