# Counting separated sets of positions with a common frequency

## An overlap bound for arbitrary laws

On a list of $n$ distinct powers of a nontorsion algebraic unit of log measure $H\to0$, let $C(A)$ be the collision probability for fair binary sums on the positions $A$. We can also use any reduction preserving binary equalities. Let $h\sim H$, $d\to\infty$ in **nats** and fix $`0<\rho\le1`$. Suppose $m=\lfloor \rho d/h\rfloor$ and write

~~~math
             W=\ln(1/H),\qquad R=\ln(nh/d)\ge0 .
~~~

Consider independent copies $A,A'$ of any random $m$-set satisfying

~~~math
                         C(A)\ge e^{-d}
~~~

almost surely. This includes sets with Shannon entropy or log support at most $d$. In each of the following ranges use fixed integers $`0\le a<k`$.

* For $R=o(W/\ln W)$ take $a=0$ and $k=1$.
* For $R\le(a/2-\epsilon)W$ one may use any fixed $a\ge1$ and $\epsilon>0$.

For every fixed $`0<v<\rho(1-a/k)`$ we have

~~~math
   \boxed{\displaystyle
    \Pr\{|A\cap A'|>vm\}
          \ge\exp\left(-[k-(k-a)\rho+o(1)]d\right).}                \tag{1}
~~~

Equivalently, a family of such sets with pairwise intersections at most $vm$ has log cardinality at most $(k-(k-a)\rho+o(1))d$. To see the equivalence, consider the graph joining distinct members with intersection at most $vm$. If two positive masses lie on nonadjacent vertices, move their combined mass to whichever has larger neighbor mass. This does not decrease the probability of an edge. At termination the support is a clique. A clique of size $N$ gives edge probability at most $1-1/N$, attained by the uniform law.

For the first range the exponent is **$`1-\rho`$**, for every fixed separation $`v<\rho`$. With $\rho=1$, the log size is $o(d)$ for every fixed $`v<1`$. For comparison, at the [smaller-than-growth sample size](the-number-of-small-binary-sumsets-below-the-growth-scale.md#a-test-using-separated-sets-of-positions) with $d=b\ln 2/L$, the previous exponent for $`0<\rho<1`$ was $b\ln(1/\rho)$.

## A frequency that nearly contains a prescribed set

Work on the algebraic list $`y_i`$ and let $\mu$ be Haar probability on the characters. Write $`c_i(\chi)=\Re\chi(y_i)`$. For each set $A$ in the family put

~~~math
       \frac{d\nu_A}{d\mu}(\chi)=
           \frac1{C(A)}\prod_{i\in A}\frac{1+c_i(\chi)}2 .
~~~

This is a probability density by orthogonality and is bounded by $e^d$. Its relative entropy is nonnegative, so

~~~math
       \sum_{i\in A}\mathbb E_{\nu_A}(1-c_i)
           \le 2\sum_{i\in A}\mathbb E_{\nu_A}
                         [-\ln((1+c_i)/2)]\le 2d .                  \tag{2}
~~~

Fix a small constant $`0<\sigma<1`$ with $`\sigma a<\epsilon`$ when $a\ge1$. Take $K=\lfloor H^{-(1-\sigma)}\rfloor$. For a tuple of $k$ frequencies form

~~~math
  U=\{i:1-c_i(\chi_j)\le H^{1-\sigma/2}\text{ for all }j\le k\}.
~~~

By (2), under $`\nu_A^k`$ the expected fraction of $A$ missed by $U$ is $`O_{\rho,k}(H^{\sigma/2})`$. Thus a fraction $1-o(1)$ of $A$ is covered with probability $1-o(1)$, with deterministic tolerances uniform over $A$.

On the other hand for each fixed $q>0$,

~~~math
           \mu^k\{|U|\ge qd/h\}
                \le \exp(-(q(k-a)-o(1))d).                         \tag{3}
~~~

Indeed put $`w_i(\chi)=((1+c_i(\chi))/2)^K`$. At every site of $U$ the product of the $k$ such weights is at least $`1-O_k(H^{\sigma/2})`$. For any fixed $`0<t<k-a`$,

~~~math
       \ln\mathbb E_{\mu^k}
          \exp\left(tH\sum_i\prod_{j=1}^k w_i(\chi_j)\right)=o(d).
~~~

For $a\ge1$ this is the [iterated pressure estimate (4)–(7)](testing-a-large-binary-mask-with-few-random-positions.md#iterating-the-pressure-for-one-character), with $t$ taken sufficiently close to $k-a$ and monotonicity for smaller $t$. For $a=0,k=1$ its first step alone suffices. The constant Fourier term of $`w_i`$ is $O(K^{-1/2})$ and its other coefficients are nonnegative with total at most one. By convexity over harmonics and invariance of Haar measure under each positive integer power, the [uniform subcritical estimate (1)](a-uniform-rate-below-the-transition-by-additive-energy.md) bounds the log integral above by

~~~math
           O_t\left(nH(K^{-1/2}+\exp(-c_t W/\ln W))\right)=o(d).
~~~

This proves (3) by Markov's inequality and letting $t$ increase to $k-a$.

## Counting the sets that one tuple can cover

Choose $s>k/(k-a)$ so close to it that $`v<\rho/s`$. For each $A$, with probability $1-o(1)$ under $`\nu_A^k`$ we have both

~~~math
           |A\cap U|\ge (1-o(1))m,\qquad |U|\le s d/h .
~~~

The second follows from (3) and $`d\nu_A^k/d\mu^k\le e^{kd}`$. Thus the event for each $A$ has probability at least $(1-o(1))e^{-kd}$ under the **same** law $\mu^k$.

If $l$ members of a separated family satisfy both conditions at one tuple, sum their indicators on $U$ and use Cauchy–Schwarz. This gives

~~~math
       l^2(1-o(1))m^2\le |U|(l m+l(l-1)v m).
~~~

Thus $l$ is bounded by a constant depending only on $\rho,v,s$. Moreover $l=0$ unless $`|U|\ge(\rho-o(1))d/h`$. Apply (3) with $q$ approaching $\rho$ from below. For a family of size $N$,

~~~math
            N(1-o(1))e^{-kd}
              \le O_{\rho,v,s}(1)\exp(-((k-a)\rho-o(1))d).
~~~

This proves (1). The restriction to a binary comparison preserving reduction is used only to define the original collision probabilities. The frequency argument takes place entirely at the lift.

## Two finite sufficient estimates

Use the [dyadic alternative and the omitted indices](the-number-of-small-binary-sumsets-below-the-growth-scale.md#a-sufficient-inequality-entirely-in-the-prime-cycle). The following are separate sufficient estimates for uniform growth, each sought on a set of indices with divergent reciprocal sum. On the branch where the minimum log count per position is small, one may choose any one minimizing pair with valid parameters and $1\le m\le n$.

* At one retained stride use its $h,b,L$, put $d=b\ln2/L$ and $m=\lfloor 3d/(4h)\rfloor$. Here $R=L+\ln L-\ln(\ln2)=o(W/\ln W)$. It suffices to exhibit a law on $m$-sets of collision probability at least $e^{-d}$ for which $`\Pr(|A\cap A'|>m/4)\le e^{-0.26d}`$.
* At the [original multiplier](testing-a-large-binary-mask-with-few-random-positions.md#a-packing-test-at-the-original-multiplier) use $h=s$, $b=\lfloor ns^{25/24}\rfloor$, $L=\ln(ns/b)$, $d=b\ln2/L$ and the same rule for $m$. Here $R\sim W/24$. It suffices to obtain $`\Pr(|A\cap A'|>m/4)\le e^{-1.26d}`$ for such a law.

Under failure, (1) rules out the first estimate with $k=1,a=0$ and the second with $k=2,a=1$, giving exponents $1/4$ and $5/4$ respectively. All the tests concern binary words in the prime cycle. Constructing a law achieving either gain remains open.
