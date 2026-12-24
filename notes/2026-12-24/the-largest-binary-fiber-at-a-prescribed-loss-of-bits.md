# The largest binary fiber at a prescribed loss of bits

On a set $I$ of positions let $M(I)$ be the largest number of binary words on $I$ with a common sum. We use the hypotheses and notation of [the partial loss theorem (3)–(4)](real-collision-moments-and-partial-binary-loss.md#the-cost-of-a-partial-loss-of-bits), with the additional assumption $\Lambda=o(\ln(1/H))$. This holds at all the retained strides there. In particular $I$ is a uniform $b$-subset of the first $n$ positions, $D$ is the log count per site in bits, $\rho=b/n$, $\Lambda=\ln(D/\rho)$, $v=j/b\le1-\eta$, $\ln(1/v)=o(\Lambda)$ and $F(v)=v+(1-v)\ln(1-v)$.

**Theorem.** Uniformly in this range,

~~~math
       \boxed{\displaystyle
         -\ln\Pr\{M(I)\ge2^j\}
           = j(\Lambda+\ln\Lambda)+bF(v)+o(j).}                       \tag{1}
~~~

By the pigeonhole principle the segment construction for the partial loss theorem gives the upper bound on the negative log. For the other direction a moment of one fiber pays for all the positions on which its words agree. We remove this cost by recording just the positions where the words differ, and bounding how many common completions have been forgotten.

## A moment for several words giving one sum

For $K$ a positive integer let $`T_{K+1}(I)`$ be the probability that $K+1$ independent uniform binary words on $I$ all have the same sum. Define

~~~math
      G_*(z,K)=\sum_{I\subseteq[0,n)}z^{|I|}T_{K+1}(I).
~~~

Suppose the list consists of distinct powers of a nontorsion algebraic unit of log measure $H$ or a reduction preserving binary equalities. As $K\to\infty$, $K=o(\ln(1/H))$, for every fixed $\epsilon\in(0,1)$ and $0\le z\le(1-\epsilon)KH$ we have

~~~math
 \boxed{\displaystyle
       n\ln(1+z2^{-K})\le\ln G_*(z,K)
              \le nz2^{-K}\big(1+O_\epsilon(e^{-c_\epsilon K})\big).} \tag{2}
~~~

For the lower bound all $K+1$ words can be identical. To prove the upper bound lift the readings to the algebraic list $`y_i`$. For independent Haar characters $`\chi_1,\ldots,\chi_K`$ write

~~~math
         \Phi_{i,l}=\prod_{a=1}^l\frac{1+\chi_a(y_i)}2,\qquad
         \Phi_{i,0}=1 .
~~~

Use the $K$ characters to compare the first $K$ words to the last one. Its factor is $`(1+\overline{\prod_a\chi_a(y_i)})/2`$, turning $`\Phi_{i,K}`$ into its real part. Thus

~~~math
             G_*(z,K)=\mathbb E\prod_i(1+z\Re\Phi_{i,K}).
~~~

These factors are positive for large $K$ since $KH\to0$. Tilt the joint character law by this product, writing $`\mathbb E_*`$ for tilted expectation, $B$ for relative entropy against the initial law and $`B_l`$ for conditional relative entropy at step $l$ given previous characters. Thus $`\sum_l\mathbb E_* B_l=B`$ and

~~~math
             \ln G_*(z,K)\le z\,\mathbb E_*\sum_i\Re\Phi_{i,K}-B .
~~~

### A cutoff before the last character

Fix a sufficiently small $a>0$ in terms of $\epsilon$, and set $m=\lfloor(1-a)K\rfloor$. The squared modulus $`|\Phi_{i,m}|^2`$ is the product of the $m$ factors $`(1+\Re\chi_l(y_i))/2`$. Hence the [large-product estimate (6)](a-relative-error-for-growing-collision-moments-on-one-set.md#sites-with-large-product) gives a constant $`c_a>0`$ such that for $`E=\{i:|\Phi_{i,m}|>e^{-c_a m}\}`$,

~~~math
       \mathbb E_*|E|\le n e^{-3m}+\frac{1+2a}{1-2a}\frac B{mH}.      \tag{3}
~~~

The entropy of the marginal law of the first $m$ characters is at most $B$.

At each step we have $`\Phi_{i,l}=\Phi_{i,l-1}(1+\chi_l(y_i))/2`$. Expand recursively up to $m$ for all sites and from $m$ to $K$ only on $E^c$. For the omitted sites use $`\Re\Phi_{i,K}\le1`$ and $`-\Re\Phi_{i,m}\le1`$. This gives

~~~math
  \sum_i\Re\Phi_{i,K}
      \le n2^{-K}+(1+2^{m-K})|E|
               +\sum_{l=1}^K\Re\sum_i u_{i,l}\chi_l(y_i),
~~~

where $`u_{i,l}=2^{l-K-1}\Phi_{i,l-1}`$, set to zero on $E$ when $l>m$. These coefficients are known before step $l$. They all have magnitude at most $`e^{-c'_a K}`$ for sufficiently large $K$, by the power of two for $l\le m$ and the cutoff for later $l$.

### Controlling the complex terms

Use $t=KH/a$. For each realization of the earlier characters,

~~~math
       \ln\mathbb E_\mu
           \exp\left(t\Re\sum_i u_{i,l}\chi(y_i)\right)
            \ll_a nH\left(\exp(-e^{c''_a K})+H\right)               \tag{4}
~~~

where $\mu$ is Haar law for the next character. In the absolutely convergent exponential expansion only zero readings survive integration. Replacing all complex coefficients by their absolute values majorizes the integral. Increasing them all to the upper bound also majorizes it, by positivity of the resulting expansion. Now use the [arbitrary gaps bound](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#arbitrary-gaps-between-the-selected-positions) and the [inverse cube estimate (1)](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound) at parameter $`\lambda H=t e^{-c'_a K}`$. The two errors are $O(nH e^{-c/\lambda^3})$ and $O(nH^2\lambda^2)$, proving (4).

The entropy inequality conditionally bounds the mean increment by the right side of (4) divided by $t$, plus $`B_l/t`$. Summing costs $aB/(KH)$ in entropy and $`O_a(n(\exp(-e^{c''_a K})+H))`$ otherwise. The latter is $o(n 4^{-K})$ by the size hypothesis on $K$. Substituting (3), the coefficient of $B$ after multiplication by $z$ is at most

~~~math
       (1-\epsilon)\left(a+(1+2^{m-K})
                    \frac{1+2a}{1-2a}\frac K m\right)<1
~~~

for small enough fixed $a$ and large $K$. The term $n e^{-3m}$ is exponentially smaller than $n2^{-K}$. This proves (2).

## Keeping only the sites of disagreement

Return to the parameters of (1) and fix $`0<\epsilon<1/4`$. Choose

~~~math
      K=\left\lfloor
           \frac{\Lambda+\ln\Lambda-4}{\ln2}
           \right\rfloor,\qquad
      q=K+1,\qquad z=(1-\epsilon)KH,\qquad
      u=\frac{z2^{-K}}{1+z2^{-K}} .
~~~

Then $K\sim\Lambda/\ln2$, $K=o(\ln(1/H))$ and

~~~math
           A=\ln\frac{u}{2\rho}
               =\Lambda+\ln\Lambda-q\ln2+\ln(1-\epsilon)+o(1).        \tag{5}
~~~

The choice of the fixed subtraction in $K$ ensures $1\le A\le5$ for large $\Lambda$.

For any set $J$ let $`N_l(J)`$ count ordered $q$-tuples of equal-sum binary words on an $l$-subset of $J$, summing over these subsets, with both bits occurring at each of their sites. With $`N_0=1`$ we have

~~~math
 T_q(J)=2^{-K|J|}\sum_l 2^{-l}N_l(J),\qquad
 \frac{G_*(z,K)}{(1+z2^{-K})^n}
                   =\sum_l (u/2)^l N_l([0,n)).
~~~

For the first identity every unused site gives two choices of the common bit. The second follows by summing over supersets. Since $`n z2^{-K}=O_\eta(b)`$, $\ln(1/v)=o(K)$ and $\rho=o(v)$, (2) implies

~~~math
                  \sum_l (u/2)^l N_l([0,n))\le\exp(o(j)).           \tag{6}
~~~

In fact the log is at most $`O_\eta(b(e^{-c_\epsilon K}+\rho))`$.

### Common completions in one fiber

Fix a bad $I$, meaning $M=M(I)\ge 2^j$. Take $q$ independent words uniformly from a fiber of size $M$. Let $`D_0`$ be their set of varying sites. Put

~~~math
      \gamma=\sqrt{\frac{1+\ln(1/v)}{K}},\qquad
      l_0=\lceil(1-\gamma)j\rceil .
~~~

Then $\gamma\to0$ and $\gamma K\gg 1+\ln(1/v)$ with the ratio tending to infinity. Also $j\to\infty$ by (3) in the partial loss theorem.

Except with probability $o(1)$ we have $`|D_0|\ge l_0`$. Indeed, for any prescribed $`l_0-1`$ sites the probability that all $q$ words agree outside them is at most $`(2^{l_0-1}/M)^K`$, by fixing the first word. Multiply by $`\binom b{l_0-1}`$ and use $`(l_0-1)\ln2-j\ln2\le-\gamma j\ln2`$.

For a prescribed $l$-set $D'$ and fiber target $c$, let $`a_y`$ count words of sum $y$ on $D'$ and $`b_y`$ those of sum $c-y$ on $I\setminus D'$. We have $`\sum_y a_y b_y=M`$. If the words agree outside $D'$ and have more than $e^{\gamma l}$ possible common completions there, their number is at most

~~~math
           \sum_{b_y>e^{\gamma l}} b_y a_y^q
             \le M^q\exp(-\gamma l K).
~~~

Indeed $`a_y\le M e^{-\gamma l}`$ in this sum. Sum the probability over all choices of $D'$ of all sizes $`l\ge l_0`$. The total is $o(1)$ since $\ln(\mathrm e b/l)=O(1+\ln(1/v))$ there. Thus for at least half the tuples the actual set $`D_0`$ has at least $`l_0`$ positions and there are at most $`e^{\gamma|D_0|}`$ common completions. Their restrictions are counted by $`N_l(I)`$, giving

~~~math
           \frac12 2^{qj}\le
                    \sum_{l\ge l_0} e^{\gamma l} N_l(I).             \tag{7}
~~~

### Averaging the count

Write $`(b)_l`$ for a falling factorial. For every $`l_0\le l\le b`$,

~~~math
 \frac{(b)_l}{(n)_l}
       \le \rho^l \frac{(b)_{l_0}}{b^{l_0}}\exp(O(b^2/n))
       \le \rho^l \exp(-bF(v)+o(j)).
~~~

The product $`(b)_l/b^l`$ decreases in $l$. Stirling's formula at $`l_0`$ gives $`-b F(l_0/b)+O_\eta(1)`$ for the log, while $`|l_0-j|=o(j)`$ and $b^2/n=o(j)$. Since $`\mathbb E N_l(I)=N_l([0,n))(b)_l/(n)_l`$, (6) and (7) imply

~~~math
 \begin{aligned}
       \Pr\{M(I)\ge2^j\}
        &\le 2^{1-qj}\exp(-bF(v)+o(j))
                  \exp(-(A-\gamma)l_0)
                  \sum_l (u/2)^l N_l([0,n))
        \\ &\le \exp\big(-j(q\ln2+A)-bF(v)+o(j)\big).
 \end{aligned}
~~~

Substitute (5) and let $\epsilon\downarrow0$ to obtain (1). In particular the rounding in $K$ cancels from the rate per lost bit.

## Consequence for the remaining inequality

For every sample $I$ we have

~~~math
    b-\log_2|A(I)|\ \le\ b+\log_2 C(I)\ \le\ \log_2 M(I)
                 \ \le\ L(I),
~~~

where $L(I)$ is the fewest deletions making the remaining binary sums distinct. The last bound follows by specifying the deleted bits in one fiber. The first three statistics have the same tail exponent (1) through the $o(j)$ error above.

Thus the [sufficient test (5)](real-collision-moments-and-partial-binary-loss.md#a-finite-test-for-uniform-growth) can use the event that **some sum has at least $2^j$ representations**. It only requires this single fiber on each counted sample. Its probability must exceed the segment construction by a fixed factor greater than one in the $j$-th root. This gain remains open.
