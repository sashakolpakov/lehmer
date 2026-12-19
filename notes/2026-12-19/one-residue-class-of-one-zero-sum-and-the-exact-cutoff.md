# One residue class of one zero sum and the exact cutoff

Here is a test with no count threshold, no expansion parameter and only one marked multiplier. A pigeonhole argument supplies a signed zero sum. The question is whether one can force a prescribed part of it to be nonzero.

## Finite group question

**Prove there is a fixed integer $k\ge68$ with the following property.** At every odd prime $p$ write $n=\lceil\log_2 p\rceil$. Take any $x\in\mathbb F_p^\times$ such that $x^k$ has order at least $n$. Find coefficients $`b_j\in\{-1,0,1\}`$ with

~~~math
             \boxed{\displaystyle
        \sum_{j=0}^{kn-1} b_j x^j=0,\qquad
        \sum_{i=0}^{n-1} b_{ki}x^{ki}\ne0.}                           \tag{1}
~~~

Both comparisons are in the prime field. Only the class of multiples of $k$ is tested. One can require the first nonzero coefficient to be $+1$ by changing the overall sign. This problem is open. It suffices to prove the assertion on a density-one set of primes, or for all primes in infinitely many bit lengths. One may restrict to $p\equiv1\bmod k$ and even require $x$ to have order at least $kn$ in the test.

## An exact threshold

Let $h$ be the infimum of the positive log Mahler measures of algebraic units. For **each fixed** $k\ge68$ we have

~~~math
 \boxed{\displaystyle
   \text{(1) holds at every eligible input}
                       \quad\Longleftrightarrow\quad kh\ge\ln2.}      \tag{2}
~~~

If $kh<\ln2$, at every sufficiently large bit length a positive proportion of the primes admit an input violating (1), even with both additional restrictions above. The proportion may depend on $k$ and the chosen unit. Thus the finite group question is equivalent to uniform exponential growth of ordinary binary subset sums by the [all-prime bound](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and the [construction at small measure](the-exact-divisors-of-one-binary-set-at-every-large-bit-length.md#no-skipped-indices-at-the-same-bit-length).

In particular, if $h>0$ the failing values among $k\ge68$ form the exact initial interval $68\le k<(\ln2)/h$. Equality at the endpoint always gives (1).

## Recovering all classes by peeling off just the first one

Fix $p,k,x$ as in the question, put $y=x^k$ and write

~~~math
        A=\left\{\sum_{i=0}^{n-1}a_i y^i:a_i\in\{0,1\}\right\},
            \qquad B=|A|,\qquad
        \Pi(u)=\sum_{j=0}^{k-1}x^j u_j \quad(u\in A^k).
~~~

The set of all possible values of the second sum when the first vanishes is exactly

~~~math
                    T=\{u_0-v_0:u,v\in A^k,\ \Pi(u)=\Pi(v)\}.
~~~

This follows by subtracting the binary words independently on each of the $k$ residue classes. In each nonempty fiber, fixing one representative shows that at most $|T|$ different first coordinates occur. Once a first coordinate is fixed, subtract it and divide by $x$. This gives a fiber for the same operation with $k-1$ coordinates. Pad such a tuple by zeros at the end to see that its first coordinate still has at most $|T|$ choices. Continue down to the last coordinate, which is uniquely determined. Hence

~~~math
                  B^k\le |\Pi(A^k)|\,|T|^{k-1}
                         \le p\,|T|^{k-1}.                           \tag{3}
~~~

In particular $`T=\{0\}`$ is equivalent to injectivity on the entire product. It is also equivalent to saying that every signed zero sum through $kn$ sites vanishes separately in all $k$ classes. At $p\equiv1\bmod k$, the latter is equivalent to saying that every such polynomial vanishing at $x$ vanishes at all the products $\omega x$ with $\omega^k=1$. Indeed the values on that orbit are the length-$`k`$ discrete Fourier transform of the class sums, invertible since $p\nmid k$.

By the [original binary estimate](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime), with $u=(\ln2)/68$ we have $\ln B\ge n\min(u,h)$. Consequently

~~~math
        \ln |T|\ge \frac{kn\min(u,h)-\ln p}{k-1}.
~~~

If $kh\ge\ln2$ the numerator is strictly positive since $k\ge68$ and $p<2^n$. This gives (1), including equality in (2). Conversely any one failure has $B^k\le p<2^n$, so by the same estimate it actually supplies a unit of degree at most $n/40$ and log measure strictly below $(\ln2)/k$.

There is also an unconditional range at **each** prime. Every failure has $n\ge68$ since $B\ge2$, and the unit just obtained satisfies the [degree lower bound](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length). Thus $k\ll(\ln n/\ln\ln n)^3$. In particular (1) holds above an absolute constant times that expression at all sufficiently large $n$.

## Building a failure at every large bit length

Suppose $kh<\ln2$. Choose a degree bound admitting a nontorsion unit of log measure below $(\ln2)/k$. Take $\delta$ of least positive log measure $H$ up to that degree bound. This minimum exists by finiteness for bounded degree and measure. Put $E=\mathbb Q(\delta)$ and $d=[E:\mathbb Q]$. We claim $X^k-\delta$ is irreducible over $E$. Indeed a proper monic factor of positive degree $s<k$ would give a unit $v\in E$ by taking the product of its roots, with $v^k=\delta^s$. It is nontorsion of degree at most $d$ and log measure at most $sH/k<H$ by the absolute height formula, contradicting minimality.

Take $\xi^k=\delta$ and $K=E(\xi)$. The field has degree $kd$ and the log measure of $\xi$ is $H$, since each conjugate of $\delta$ gives its full set of $`k`$th roots. In the fixed field obtained by adjoining a primitive $`k`$th root of unity to $K$, take a degree-one reduction above a prime of bit length $n$. The [prime ideal theorem in a fixed field](a-positive-proportion-of-root-degrees-in-the-same-prime-field.md#a-common-set-of-primes) supplies a positive proportion of such primes at every sufficiently large $n$. Except at primes dividing $k$, the $`k`$th roots of unity stay distinct, so $p\equiv1\bmod k$.

Put $x=\bar\xi$. Any polynomial $P$ of degree below $kn$ with coefficients in $`\{-1,0,1\}`$ satisfies, when $P(\xi)\ne0$,

~~~math
       \ln|N_{K/\mathbb Q}P(\xi)|
                     \le kd\ln(kn)+(kn-1)H<\ln p
~~~

for all sufficiently large $n$, by $kH<\ln2$ and $\ln p>(n-1)\ln2$. No such nonzero value vanishes upon reduction. Applying this to $X^a-1$ for $1\le a<kn$ gives order at least $kn$, in particular $`\mathop{\mathrm{ord}}(x^k)\ge n`$.

Now if $P(x)=0$, write

~~~math
                0=P(\xi)=\sum_{j=0}^{k-1}\xi^j P_j(\delta),
              \qquad P_j(Y)=\sum_{i=0}^{n-1} b_{ki+j}Y^i .
~~~

Independence of $1,\xi,\ldots,\xi^{k-1}$ over $E$ gives $P_j(\delta)=0$ for every $j$. Thus $P_0(x^k)=0$, violating the requested existence in (1). This completes (2).

The [simultaneous divisibility result](divisibility-from-injective-pair-sums-at-one-prime.md#the-problem-in-a-cyclic-group) gives many bounded and injective sums together at one prime under failure of uniform growth. For the exact threshold (2) the single test (1) suffices.
