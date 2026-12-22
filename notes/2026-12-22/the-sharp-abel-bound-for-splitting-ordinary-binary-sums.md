# The sharp Abel bound for splitting ordinary binary sums

## Two statistics using the same subsets

Take any $n$ elements of a finite abelian group. For a set $V$ of indices let $`r_V(y)`$ count the subsets with sum $y$. Use either of the following two counts throughout.

~~~math
       N(V)=\max_y r_V(y),\qquad
       M(V)=2^{-|V|}\sum_y r_V(y)^2.
~~~

Write $Q$ for the choice. Take a uniform $k$-set $V$ and divide it uniformly into two parts $U,W$ whose sizes differ by at most one. Let

~~~math
   a_k=\mathbb E\ln Q(V),\qquad
   d_k=\mathbb E\ln\frac{Q(V)}{Q(U)Q(W)}
       =a_k-a_{\lfloor k/2\rfloor}-a_{\lceil k/2\rceil}.
~~~

For $M$, the ratio inside the logarithm is the reciprocal of a conditional probability. Choose two independent fair subsets of $V$ given that their sums agree. It asks for agreement separately on $U$ and $W$.

**Theorem.** For $`0<z<1`$ and either choice,

~~~math
 \boxed{\displaystyle
  0\le D_Q(z)=2(1-z)^2\sum_{k=1}^n d_k z^{k-1}
                         \le\tfrac12\ln2 .}                          \tag{1}
~~~

This holds for each finite list. For the first $n$ powers of an element of order at least $n$ at an $n$-bit prime, **uniform exponential growth is equivalent to saving a fixed positive constant in (1)** at $z=e^{-1/h}$, for all integers $1\le h\le cn$ with some absolute $c>0$ and all sufficiently large inputs. Either choice alone suffices.

There is a second equivalent target for $N$. For a random disjoint pair of $m$-sets it would suffice to prove, for some fixed $c,\epsilon>0$ and every $1\le m\le cn$,

~~~math
       \mathbb E\ln \frac{N(U\cup W)}{N(U)N(W)}
                                 \le (1-\epsilon)m\ln2.              \tag{2}
~~~

The elementary upper bound here is $m\ln2$. Near equality in (2) at one sparse sample size forces an entire range of ordinary sumset counts. We prove this for arbitrary lists below.

## Exact deficit and the location of the change

For disjoint sets both choices of $Q$ are supermultiplicative under union. For $N$ add two maximizing sums, and for $M$ keep separate agreements. On adjoining one element $Q$ increases by a factor between one and two. For $N$ this follows by splitting on its bit. For $M$ the multiplicity vector becomes the sum of two translates and the normalizing denominator doubles, so the upper bound follows by Cauchy–Schwarz.

Extend the list by zeros after $n$, keeping the entire original list at all larger sizes. Thus set $`a_j=a_n+(j-n)\ln2`$ for $j>n$ and define $`d_j`$ there by the same formula in $a$. These extended $`d_j`$ are nonnegative. Indeed $`j\ln2-a_j`$ is nondecreasing and subadditive up to $n$ and is then constant, preserving subadditivity. Write $`\Delta_j=a_{j+1}-a_j\in[0,\ln2]`$. Let $`D_Q^\infty`$ include the extended tail. Summing the contribution of each increment gives

~~~math
       D_Q^\infty(z)=2\sum_{j\ge0}w_j\Delta_j,\qquad
       w_j=(1-z)z^j\big(1-(1+z)z^j\big).
~~~

Indeed $`\Delta_j`$ enters $`a_k`$ for $k\ge j+1$ and enters the subtracted terms once for $k\ge2j+1$ and again for $k\ge2j+2$. Set $`r=\min\{j:z^j\le1/(1+z)\}`$. The positive part of the weights sums to $z^r-z^{2r}$. Hence

~~~math
 \begin{aligned}
 \tfrac12\ln2-D_Q^\infty(z)
    ={}&2\ln2\,(z^r-1/2)^2
       \\ &+2\sum_{j\lt r}|w_j|\Delta_j
           +2\sum_{j\ge r}w_j(\ln2-\Delta_j).
 \end{aligned}                                                       \tag{3}
~~~

The finite sum has the extra nonnegative deficit $`D_Q^\infty-D_Q`$. This proves (1).

For $h\to\infty$, $h=o(n)$, and $z=e^{-1/h}$ we have $r\sim h\ln2$. Near equality $`D_Q(z)\to(\ln2)/2`$ forces, uniformly on bounded ranges of $j/r$,

~~~math
                a_j=(j-r)_+\ln2+o(r).                              \tag{4}
~~~

Indeed on $j\le Cr$ outside $`|j-r|<\eta r`$ the absolute weights are at least $`c_{C,\eta}/r`$ for every fixed $C>1$, $\eta>0$ eventually. Use (3) and then send $\eta$ to zero. Conversely (4) implies near equality by the defining sum for $`D_Q`$, since $`0\le d_k\le k\ln2`$ and the limiting integral is

~~~math
  2\ln2\int_0^\infty e^{-u}
       \big((u-\ln2)_+-(u-2\ln2)_+\big)\,du
                =\tfrac12\ln2 .
~~~

## From one split to every sample size

For **either** choice of $Q$, assume $m\to\infty$, $m=o(n)$ and

~~~math
                         d_{2m}=m\ln2-o(m).                           \tag{5}
~~~

Then for uniform $k$-sets $V$, $k=O(m)$, each of the following equals $\min(k,m)\ln2+o(m)$ in mean absolute error,

~~~math
        k\ln2-\ln Q(V),\qquad
        \mathsf H(X_V),\qquad \ln|Y_V|.                              \tag{6}
~~~

Here $`X_V`$ is a fair subset sum given $V$ and $`Y_V`$ its support. Also $`\ln|Y_{[n]}|=o(n)`$ on the whole list. Thus (5) and near equality in (1) are interchangeable at $h\sim m/\ln2$, by (4).

Since $`a_{2m}\le a_m+m\ln2`$, (5) gives $`a_m=o(m)`$ and $`a_{2m}=m\ln2+o(m)`$. For a random disjoint pair $U,W$ of size $m$, the nonnegative quantities

~~~math
 \ln Q(U),\quad\ln Q(W),\quad
                 m\ln2+\ln Q(U)-\ln Q(U\cup W)
~~~

therefore have sum $o(m)$ in mean. Off an event of probability $o(1)$ we can bound them by $\eta m$ for a deterministic $\eta\downarrow0$ with $\eta m\to\infty$.

On these pairs we claim that some class of at least $2^m e^{-O(\eta m)}$ joint words of equal sum has both projected multiplicities at most $e^{O(\eta m)}$. Here the multiplicity is the number of completions of one specific word on one side. For $N$ take a largest class and use the two side bounds immediately.

For $M$ let $\mu,\nu$ be the two fair subset sum laws. The estimates are

~~~math
      \max(\|\mu\|_2^2,\|\nu\|_2^2)\le2^{-m}e^{\eta m},
        \qquad \|\mu*\nu\|_2^2\ge2^{-m}e^{-\eta m}.
~~~

Remove atoms above $2^{-m}e^{4\eta m}$ in each law. Each removed part has mass at most $e^{-3\eta m}$. The change in the convolution has Euclidean norm at most $2e^{-3\eta m}2^{-m/2}e^{\eta m/2}$ by the triangle inequality for sums of translates. The remaining convolution thus has squared norm at least $2^{-m}e^{-\eta m}/4$ eventually. It has mass at most one, so its maximum is at least this large. Take all surviving pairs at that maximum. Multiplying by $2^{2m}$ gives the claimed count, and the removal rule bounds the number of completions.

A uniform pair from the class has marginal bit entropies at least $m\ln2-O(\eta m)$ on each side. Couple each marginal to independent fair bits on its own side with expected Hamming distance $`O(\sqrt\eta\,m)`$ by the [chain rule coupling](from-one-nearly-maximal-difference-count-to-all-short-sumsets.md#aligning-two-disjoint-samples). This gives a coupling of the two fair sums with entropy of their total $o(m)$ on average. Indeed the initial total is fixed and the changes have entropy $`O(\sqrt\eta\,m\ln(3/\eta))`$ by the coordinate bound on a sparse ternary vector. On the exceptional masks the trivial cost is $2m\ln2$.

Now apply the [replacement argument (6)](from-one-nearly-maximal-difference-count-to-all-short-sumsets.md#concentrating-the-additional-bits) with this coupling. It uses only the $o(m)$ entropy cost of replacing one uniform mask by another in the presence of independent noise. Explicitly, for a fixed multiple of $m$ sites, first use a fixed large number $t$ of pieces per block and then take $t$ to infinity after the limit in $m$. The replacement cost is $O(t)o(m)$ at fixed multiple, and the resulting entropy is at most $m\ln2+O(m\ln(t+1)/t)+O(t)$. The same holds for boundedly many uniform $m$-sets with arbitrary dependence, with independent bits conditional on them.

The initial entropy on a single $m$-set is at least $m\ln2-o(m)$ in mean since both negative log peak and negative log collision probability bound Shannon entropy from below. With this set as independent noise the [translation coupling (7)–(8)](from-one-nearly-maximal-difference-count-to-all-short-sumsets.md#from-entropy-to-support-by-moving-along-a-translation-orbit) bounds log support on every fixed multiple by $m\ln2+o(m)$ in mean. Indeed the sum of squares of the translate distances is $o(m)$ in mean, so their total entropy error is $o(m)$ by Cauchy–Schwarz and concavity. For $k\le m$ use inclusion and $`a_m=o(m)`$. For $k\ge m$ use monotonicity of the negative log peak or collision probability under independent addition, together with the upper estimate on log support. These bounds sandwich all three quantities in (6) in mean absolute error. Finally partition all $n$ sites into groups of size at most $rm$ in a random order. Submultiplicativity of support gives a limsup at most $(\ln2)/r$ for the full log count per site. Let $r$ increase.

## A finite estimate for the whole list

For $3m\le n$ put

~~~math
          \varepsilon=\min\{1,(1+m\ln2-d_{2m})/m\},\qquad
          s=n^{-1}\ln|Y_{[n]}|.
~~~

Both choices satisfy the unconditional bound

~~~math
        \boxed{\displaystyle s\ll m/n+\varepsilon^{1/4}\ln(3/\varepsilon).}              \tag{7}
~~~

In the proof of (6) choose $\eta$ separately for every pair, equal to the sum of the three nonnegative quantities there plus one, divided by $m$. Its mean is $O(\varepsilon)$ when $\varepsilon$ is small. The truncation argument works since $\eta m\ge1$ and $`2e^{-2\eta m}<1/2`$. For either statistic the marginal entropy deficiencies of the two projections, added together, are $O(\eta m)$. Hence the expected number of changes in the two couplings together is $O(m\sqrt \varepsilon)$ by Jensen. Summing the coordinate entropies and averaging now costs $O(m\sqrt \varepsilon\ln(3/\varepsilon))$.

Let $`h_j`$ denote the mean Shannon entropy of a fair sum on a uniform $j$-set. Use the replacement argument at $2m$ with $t=\lceil \varepsilon^{-1/4}\rceil$. Since $\varepsilon\ge1/m$ and $`h_m\ge m\ln2-O(m\varepsilon)`$, it gives

~~~math
  h_{2m}-h_m\ll
     tm\sqrt \varepsilon\ln(3/\varepsilon)+t+(m/t)\ln(t+1)+m\varepsilon
                      \ll m \varepsilon^{1/4}\ln(3/\varepsilon).
~~~

The increments of $`h_j`$ are nonincreasing by data processing on adding independent noise, averaged over the order of the sites. Thus $`h_n\le h_m+((n-m)/m)(h_{2m}-h_m)`$. Use the [binary support bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) $`\ln|Y_{[n]}|\le96h_n`$ to finish. Large $\varepsilon$ is immediate.

For example, when $m/n$ is at most a sufficiently small absolute multiple of $s$, inversion gives

~~~math
                1+m\ln2-d_{2m}
                    \gg m\left(\frac{s}{\ln(3/s)}\right)^4.
~~~

Indeed at $\varepsilon=c(s/\ln(3/s))^4$ the second term in (7) is $`O(c^{1/4}(1+|\ln c|)s)`$, and it decreases with decreasing $\varepsilon$ in this range. The needed uniform saving would replace this dependence on the unknown full rate by an absolute constant.

## The two implications for powers

If uniform growth fails, take inputs from the [last whole block test](a-finite-abel-test-at-the-last-whole-block.md#the-finite-average) with defect tending to zero. With $m$ nearest the base-two logarithm of the full count, $m\to\infty$, $m=o(n)$. The [sample estimate (3)](the-critical-sample-size-after-the-last-whole-block.md#the-largest-atom-on-every-initial-sample) sandwiches both negative log peak and negative log collision probability between $\min(k,m)\ln2+o(m)$ bounds at $k=m,2m$, also in mean. Thus (5) holds, and (1) tends to equality at $h$ nearest to $m/\ln2$.

Conversely, assume uniform growth. If a fixed margin for (2) were impossible, choose $m=o(n)$ with $`d_{2m}/(m\ln2)\to1`$. If a fixed margin in (1) were impossible, choose $h=o(n)$ with $`D_Q(e^{-1/h})\to(\ln2)/2`$. We check that these scales must diverge. For fixed $k$, any nonempty ternary sign pattern returns with probability at most $1/(n-k+1)$ by exposing all but one of its nonzero positions in a uniform ordered sample and using distinctness of the powers. Each word in a largest class gives a distinct signed return by subtraction of a fixed member. Thus since $M\le N$, for either choice we have $`a_k\le\ln(1+(3^k-1)/(n-k+1))\to0`$. This precludes bounded $m$ in (2) and bounded $h$ in (1), using the summable geometric tail for the latter.

In the second case (4) now gives (5) with $m$ nearest to $h\ln2$. In either case the conclusion $`\ln|Y_{[n]}|=o(n)`$ contradicts uniform growth. This proves both equivalences, also with $M$ in place of $N$ in (2).

## Connection with the original difference count

On arbitrary lists, near equality in (1) implies, with $m$ nearest to $h\ln2$ as above,

~~~math
      \limsup A(e^{-t/m})\le 2\ln2\,(e^{-t}-e^{-2t})
                   \quad(t>0),\qquad
      \limsup\sup_{0\lt z<1} A(z)\le(\ln2)/2 ,
~~~

where $A$ is the [original weighted count](abel-averaging-and-recovery-for-differences-in-one-class.md#a-finite-inequality), provided $h\to\infty$ and $h=o(n)$ **and the choice is $N$**. Indeed (6) gives exactly the peak and support estimates used in the [upper bound (9) and its tail argument](from-one-nearly-maximal-difference-count-to-all-short-sumsets.md#the-abel-upper-bound). No near-maximality of a coefficient of $A$ is assumed here. These comparisons do not establish a strict margin for the split itself.
