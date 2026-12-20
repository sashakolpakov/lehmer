# How two balanced returns intersect at the rarest size and its double

Use the [long prime inputs](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half) forced by failure of uniform exponential growth. Take $n=\lceil\log_2 p\rceil$ and the first $n$ powers of a multiplier of order at least $n$. Write $S$ for the natural log of the number of binary sums, $H$ for the log measure of the lifting unit and $M=nH$. Thus

~~~math
           S\sim M,\qquad H\to0,\qquad nH^2\to\infty .
~~~

A balanced return of size $k$ uses $k$ distinct positions, sums to zero with coefficients $\pm1$, and has equally many plus and minus signs. Choose uniformly among all such **signed** returns. A support is therefore weighted by its number of valid signings. We write $B$ for its support and take $k$ even. Our results also apply at the lifting unit itself.

Two scales matter. An intersection containing a positive fraction of a support has a different exponential rate from that of two ordinary subsets. At the smaller scale $M^2/n$ we obtain the same exponent as for ordinary subsets as soon as one signed return has size asymptotically at least $M$. We will see both laws at the sizes $l$ and $2l$, where $l$ is the [rarest even size](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#a-test-using-only-existence-of-signings) and $l\sim M/2$.

## A prescribed fraction of the support

Let $A,B$ be independent uniform balanced returns of size $k$ with $k/M\to\lambda>0$, identifying them with their supports. Put

~~~math
          p_j=\frac{\binom kj\binom{n-k}{k-j}}{\binom nk},
     \qquad f(v)=v\ln u-u,\qquad u=\min(1,v).
~~~

For $j/M\to v\in(0,\lambda)$, and also for $j=0$ or $j=k$,

~~~math
 \boxed{\displaystyle
     \frac1M\ln\frac{\Pr(|A\cap B|=j)}{p_j}
             \longrightarrow 2f(\lambda-v/2)-2f(\lambda).}           \tag{1}
~~~

Indeed first select ordinary uniform supports and independent signs. Conditioning on the intersection size gives the [two-row experiment (2)](a-rank-formula-for-prescribed-overlaps-of-signed-returns.md#the-setting-and-the-formula-for-subsets). The conditional chance of both returns has log $2Mf(\lambda-v/2)+o(M)$, and the unconditional chance has log $2Mf(\lambda)+o(M)$ by the one-row case. Divide to get (1).

For instance at size $2l$ with intersection $l$ the excess over the ordinary probability has log asymptotic to

~~~math
                   \left(\frac12+\frac32\ln\frac34\right)M.
~~~

The constant is positive. At size $l$ with intersection asymptotic to $l/2$ the corresponding constant is $2(f(3/8)-f(1/2))>0$. These statements count each support with its signing multiplicity.

## The smaller intersection scale

Take $k/M\to\lambda\ge1$ finite, and $r/M\to\rho\in(0,\infty)$. Let $A$ be an independent $r$-set with **any** law satisfying

~~~math
             \max_{|I|=r}\Pr(A=I)\le
                             e^{C M}\binom nr^{-1}                   \tag{2}
~~~

for some fixed $C$. This includes a uniform successful support, a uniform signed return with its signs forgotten, and a uniform unrestricted subset. For the first two examples use the [first two moments at this size](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#sizes-comparable-with-the-log-count), for $r$ even. They give probability at least $e^{-O(M)}$ of success in both experiments before conditioning.

Write $\mu=rk/n$, so $\mu\to\infty$ and $\mu=o(M)$. For any $0\le j=o(M)$,

~~~math
 \boxed{\displaystyle
       \Pr(|A\cap B|=j)=
         \frac{\binom rj\binom{n-r}{k-j}}{\binom nk}\,
                        \exp(o(\mu+j)).}                             \tag{3}
~~~

This holds also for the conditional probability given $A$, outside an exceptional family of $A$ of probability $e^{-\omega(M)}$. In particular for $j/\mu\to z\in[0,\infty)$ the log probability divided by $\mu$ tends to $z-z\ln z-1$, taking $0\ln0=0$. This follows from Stirling or by expanding the falling factorials. For $j/\mu\to\infty$ with $j=o(M)$ the log probability is $j\ln(\mu/j)+j+o(j)$.

At the rarest size $l$, take $A$ uniformly among the $g_l$ successful sets, counting each once. Take $B$ from a uniform signed return of size $2l$. Then

~~~math
              \boxed{\displaystyle
         -\ln\Pr(A\cap B=\varnothing)\sim\frac{2l^2}{n}.}             \tag{4}
~~~

The estimates on scale $M$ alone allow arbitrary constant multiples of the right hand side. We need finer control of the individual coefficients.

## The sign field in the Fourier integral

Use $F=[0,n)\cap\mathbb Z$. Choose a Haar character of $\mathbb Z[\beta]$ at the lifting unit and an independent uniform angle $\phi$. Write $\theta_i$ for its angle at $\beta^i$ plus $\phi$. Given the angles, choose independent auxiliary signs $\sigma_i$ with means $\cos\theta_i$. For each set $I$ of positions let

~~~math
     K_b^I=\binom{|I|}b^{-1}
          \sum_{\substack{J\subseteq I\\ |J|=b}}\prod_{i\in J}\sigma_i,
                  \qquad K_0^I=1.
~~~

The expectation of the product at a specified $J$ is the probability that fair signs on $J$ give a balanced return, by averaging the auxiliary signs and using orthogonality. Thus with $q_k$ the balanced return probability on an unrestricted uniform $k$-set, for any fixed $r$-set $A$,

~~~math
   q_k=\mathbb E K_k^F=e^{-M+o(M)},\qquad
    \frac{\Pr(|A\cap B|=j\mid A)}
      {\binom rj\binom{n-r}{k-j}/\binom nk}
           =\frac{\mathbb E[K_j^A K_{k-j}^{F\setminus A}]}{q_k}.       \tag{5}
~~~

Here the value of $q_k$ uses $\lambda\ge1$. Reverse all auxiliary signs simultaneously if necessary to make their full mean $U$ nonnegative. Both integrands in (5) are unchanged as $k$ is even.

We recall the [Krawtchouk comparison and pressure estimate (5)](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#removing-the-averaging-at-two-consecutive-sizes). For clarity the exponential moment needed here is

~~~math
                             \mathbb E e^{M U}\le e^{o(M)}.            \tag{6}
~~~

Before the simultaneous reversal the sum of signs has symmetric law. Bounding the exponential of its absolute value by the sum of the two exponentials and conditioning on the angles costs at most

~~~math
          2(\cosh H)^n\,\mathbb E\prod_{i\lt n}(1+\tanh H\cos\theta_i).
~~~

Bound each factor by its exponential, discard the balance coordinate and increase $\tanh H$ to $H$ by nonnegative Fourier expansions. This gives (6) by the [critical pressure bound](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) since $nH^2=o(M)$.

On any fixed sign field let $I$ have size $m$ and signed mean $u_I$. The kernels satisfy

~~~math
        (1-b/m)K_{b+1}^I=u_I K_b^I-(b/m)K_{b-1}^I .
~~~

Indeed multiply the elementary symmetric sum by the sum of the signs and separate repeated sites, using $\sigma_i^2=1$. Through $b=o(m)$, if $u_I\ge\gamma>0$ then

~~~math
    K_b^I>0,\qquad K_{b+1}^I/K_b^I=u_I+O_\gamma(b/m).                 \tag{7}
~~~

This follows inductively since a previous ratio at least $\gamma/2$ gives the displayed error. If $|u_I|\le\gamma$, induction instead gives $|K_b^I|\le(2\gamma)^b$ for all such indices.

Fix $\epsilon>0$ small. The contribution of $U\le1-\epsilon$ to either expectation in (5), even in absolute value, is at most $q_k e^{-c_\epsilon M}$ for some $c_\epsilon>0$, uniformly over $A$. To see this, first take $\gamma>0$ so small that $\lambda\ln(4\gamma)<-2$. For $U\le\gamma$ the mean off $A$ has absolute value at most $2\gamma$ eventually. Use the small-mean bound at $k-j\sim\lambda M$. For $\gamma\le U\le1-\epsilon$ the mean off $A$ is $U+O(r/n)$. Apply (7) to $K_{k-j}^{F\setminus A}$ and bound $|K_j^A|\le1$. For either integrand (6) now bounds the log of the absolute contribution divided by $M$ by

~~~math
          \max_{\gamma\le u\le1-\epsilon}(\lambda\ln u-u)+o(1)<-1
~~~

since $\lambda\ge1$. The same argument works for all $j$ up to any given $o(M)$ cutoff.

## Removing the sites without losing the intersection scale

When $U>1-\epsilon$ the remaining sign mean stays at least $1-2\epsilon$ during deletion of all sites of $A$. With $`I'=I\setminus\{i\}`$, $m=|I|$, we have exactly

~~~math
     \frac{K_k^I}{K_k^{I'}}=
          1-\frac km+\frac km\,\sigma_i\frac{K_{k-1}^{I'}}{K_k^{I'}}.
~~~

By (7) the log of this ratio is $O((\epsilon+k/n)k/n)$ at a positive site and $O(k/n)$ at a negative site. If at most $\eta r$ sites of $A$ are negative with $\eta<1/8$, this gives

~~~math
      \left|\ln\frac{K_k^{F\setminus A}}{K_k^F}\right|
                  \ll(\epsilon+\eta+k/n)\mu.
~~~

The sign mean on $A$ is then at least $1-2\eta$. Both remaining comparisons use (7). Uniformly for $j=o(M)$,

~~~math
    \left|\ln\frac{K_j^A K_{k-j}^{F\setminus A}}{K_k^F}\right|
             \ll(\epsilon+\eta+k/n+j/r)(\mu+j).                       \tag{8}
~~~

In particular the product is positive there, including for odd $j$.

To apply (8) fix any small $\eta>0$ and any large $D>1$. Conditional on any field with $U>1-\epsilon$, the probability over $A$ that more than $\eta r$ of its positions are negative is at most

~~~math
                  e^{CM}2^r(\epsilon/2)^{\eta r}.
~~~

Indeed a uniform sample without replacement has at most $(\epsilon/2)^b$ probability of negatives in any specified $b$ slots, and (2) controls the change of law. Since $r/M\to\rho>0$, choose $\epsilon\le\eta$ small enough to bound this by $e^{-2(D+2)M}$. Fubini and Markov imply that except on a family of $A$ with probability at most $e^{-(D+2)M}$, the omitted high-mean fields have probability at most $e^{-(D+2)M}$ under the original field law. Both integrands in (5) have absolute value at most one.

For each remaining $A$, remove those fields and the low-mean fields from both expectations. The error is at most $q_k e^{-c M}$ for some $c>0$ depending on $\eta,D$. On the remaining fields (8) applies with a positive denominator whose integral is $(1+O(e^{-cM}))q_k$. As $\mu+j=o(M)$, the removed error does not affect either logarithmic bound from (8). Let $\eta$ tend to zero and $D$ tend to infinity sufficiently slowly by a diagonal choice, using the estimates first for fixed $\eta,D$. This proves the conditional assertion (3). It also proves the unconditional one by averaging the ratio in (5), since even on the exceptional family its absolute value is at most $1/q_k$.
