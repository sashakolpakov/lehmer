# How many extra positions fit under the concatenation bound

For an odd prime $p$ write $n=\lceil\log_2p\rceil$. Let $x$ have order at least $n$ in $\mathbb F_p^\times$. Write

~~~math
             A_m=\#\left\{\sum_{i=0}^{m-1}e_i x^i:
                                         e_i\in\{0,1\}\right\}.
~~~

Concatenating $L$ blocks gives $A_{Ln}\le A_n^L$. How many further positions can be added on the left before that same upper bound fails?

## A sharp threshold for two counts

Fix an integer $L\ge68$ and any positive integer function $t=t(n)$ with $t/\ln n\to+\infty$ and $t=o(n)$. For example, take $t=\lceil(\ln n)^2\rceil$ or $t=\lceil\ln n\ln\ln n\rceil$ for large $n$.

**Theorem.** These statements are equivalent.

1. Every nontorsion algebraic unit $\beta$ satisfies $M(\beta)\ge2^{1/L}$.
2. At every sufficiently large prime and all eligible multipliers,

~~~math
                      \boxed{\displaystyle
                           A_{Ln+t}\le A_n^L .}                         \tag{1}
~~~

3. At arbitrarily large bit lengths, all but a vanishing fraction of the primes of that length satisfy (1) at every eligible multiplier.

In fact any single violation at a sufficiently large input yields a unit reducing to that same $x$ with degree $d\le n/40$ and

~~~math
                 \ln M(\beta)\le\frac{\ln p}{Ln}-\frac{0.38d}{n}
                                  < \frac{\ln2}{L}.                    \tag{2}
~~~

Conversely a single unit strictly below the threshold forces a violation at a positive fraction of the primes of every sufficiently large bit length. The proportion and starting length may depend on the unit. One can require the violating multipliers to have order at least $n^B$ for any fixed $B$.

The positive-gap question is therefore exactly whether (1) holds for **one** $L\ge68$. This remains open. The [four-count test](a-factor-of-two-in-four-ordinary-subset-counts.md#a-version-with-no-numerical-margin) can use a change of just one position by canceling the logarithmic term at two scales.

## From a violation to a unit

A violation requires $A_n^L<p$. Hence $A_n^{68}<2^n$. Apply the [binary inverse theorem (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) to obtain (2). This proves the first implication. It uses only that the left side of (1) counts a subset of the field, so the same proof even permits an arbitrary number of further positions when the stated measure bound holds.

## From a unit to violations

Fix a nontorsion unit $\beta$ of degree $d$ with $0<H=\ln M(\beta)<(\ln2)/L$. Let $a_m$ be the ordinary count at $\beta$ in characteristic zero. The norm packing bound gives

~~~math
                     \ln a_m\le mH+d\ln(1+2m).
~~~

Indeed a signed word of length $m$ has modulus at most $m\max(1,|\sigma\beta|)^m$ in each embedding $\sigma$, and distinct readings are separated by at least one in the maximum norm by integrality. Pack balls of radius $1/2$ in the embedding space with one plane per complex pair.

We also have $\ln a_m\ge mH$ by the [exact lower bound for small units](primitive-root-readings-from-independent-units.md#choosing-the-size-of-the-support), since $H<(\ln2)/68$. For clarity, if at some fixed $m$ this failed, reduce at arbitrarily large split primes, omitting the divisors of the norms of $\beta^i-1$ through $m$. The binary inverse theorem at length $m$ would give units of bounded degree and strictly smaller measure reducing to the same multiplier. There are only finitely many candidate minimal polynomials by coefficient bounds. One of them would have resultant with the minimal polynomial of $\beta$ divisible by infinitely many primes, forcing the two monic irreducibles to agree.

The fixed-field prime ideal theorem in the normal closure gives a positive proportion of split primes in each sufficiently large bit length. The primes where any reduction has order below $n^B$ divide a product of nonzero norms with logarithm $O_\beta((1+n^B)^2)$, hence have vanishing proportion. We take $B\ge1$.

At length $w=Ln+t$ every nonzero signed word value has absolute norm at most $w^d e^{wH}<2^{n-1}<p$ for large $n$ because $LH<\ln2$ and $t=o(n)$. Thus no extra binary equality occurs in reduction through length $w$. At each such multiplier,

~~~math
             \ln\frac{A_{Ln+t}}{A_n^L}
                  \ge tH-Ld\ln(1+2n)\longrightarrow+\infty.           \tag{3}
~~~

This contradicts statement 3 and proves the equivalence. In particular in (1) one can allow a multiplier $\exp(o(t))$ at least one on the right without changing the equivalence.

## When the extra positions first exceed the bound at a fixed unit

Suppose additionally that $H\le1/400$, and let $b$ be the number of conjugates of $\beta$ on the unit circle, counting both members of each pair. The [two embedding counts](a-factor-of-two-in-four-ordinary-subset-counts.md#one-fixed-sequence-of-counts-under-failure) give $\ln a_m=mH+b\ln m+O_\beta(1)$. Thus at the same reductions for $0\le t=o(n)$,

~~~math
          \ln\frac{A_{Ln+t}}{A_n^L}
                   =tH-(L-1)b\ln n+O_{\beta,L}(1).
~~~

The first nonnegative integer $t$ giving strict excess is

~~~math
                     \frac{(L-1)b}{H}\ln n+O_{\beta,L}(1).             \tag{4}
~~~

Indeed for $t=0$ concatenation holds, and the displayed log ratio is positive a sufficiently large constant above the predicted crossing and negative a sufficiently large constant below. If $b=0$ the first excess occurs within a bounded number of positions. When $b>0$, a test allowing only $o(\ln n)$ extra positions would miss this fixed unit. Formula (4) explains the logarithmic scale in the general test.

## How often can the inequality fail?

There are absolute constants $L_0,C$ such that for every sufficiently large $n$ and integer $L\ge L_0$, at any one prime of that bit length at most

~~~math
                        \exp\left(\frac{C n}{L^2\ln L\ln n}\right)    \tag{5}
~~~

eligible multipliers can violate (1), even allowing arbitrary extra positions. In particular a fixed sufficiently large $L$ works outside a set of $p^{o(1)}$ multipliers at each prime.

For a violation the negative log collision probability $K_n$ of a uniform binary sum satisfies $K_n\le\ln A_n< n(\ln2)/L$. Put $a=K_n/n$. By the [single length bound (2)](the-binary-collision-rate-up-to-the-last-fraction-of-the-prime.md#a-lower-bound-at-a-single-length) there is a nontorsion unit reducing to $x$ of degree $O(K_n/\ln(1/a))=O(n/(L\ln L))$ and log measure $O(1/L)$. The [degree-dependent lower bound](https://arxiv.org/pdf/1211.3110#page=3) therefore permits a violation only for $L=O((\ln n)^3)$, so the logarithm of the degree cutoff is comparable to $\ln n$. Applying the [linear height bound (1)](a-linear-height-bound-for-the-logarithm-of-the-polynomial-count.md) bounds the sum of degrees of all candidate minimal polynomials by (5). Each contributes at most its degree in roots at a given prime. The list of polynomials works simultaneously at all primes of the given bit length.
