# One forced endpoint and the entropy of all the powers

## A test using only the original list

Let $p$ be an odd $n$-bit prime and $x$ have order at least $n$. Put $`Y=\#\{\sum_{i<n}b_i x^i:b_i\in\{0,1\}\}`$, where exponents start at zero. Define $C_k(v)$ to be the number of ordered $k$-tuples of exponents from $0,\ldots,n-1$ whose powers sum to $v$ in $\mathbb F_p$. Allow repeated exponents and count the empty tuple at zero. Write

~~~math
     E_k=\frac1{2n^k}\sum_v |C_k(v)-n C_{k-1}(v-1)|,\qquad
     R=\min\big(\{n\}\cup\{1\le k\le n:E_k\le1/2\}\big).
~~~

Thus $E_k$ is the total variation distance between the law of the sum and its law with the first exponent forced to zero. It decreases weakly in $k$ by convolution. The [centered test](the-first-drop-when-one-random-power-is-replaced-by-one.md#a-comparison-of-integer-counts) used negative exponents as well as positive ones. Testing at the endpoint gives the following sharper comparison.

**Theorem.** For every $1\le k\le n$ and every fixed $\eta>0$,

~~~math
 \boxed{\begin{aligned}
      k E_k^2 &\le 128\ln Y,
      \\ E_k\le 1-\eta &\quad\Longrightarrow\quad
                       \ln Y\ll_\eta k\ln(en/k).
 \end{aligned}}                                                      \tag{1}
~~~

In particular

~~~math
                 \boxed{R\ll\ln Y\ll R\ln(en/R).}                     \tag{2}
~~~

The lower bound follows by taking $k=R-1$ when $R>1$. The upper bound at the cap follows from $Y\le2^n$. Hence uniform exponential growth is equivalent to a fixed $0<c<1$ such that at every sufficiently large eligible input, with $k=\lfloor cn\rfloor$,

~~~math
             \sum_v\min\{C_k(v),nC_{k-1}(v-1)\}<\tfrac12 n^k .       \tag{3}
~~~

The fraction on the right can be replaced by any fixed number strictly between zero and one, allowing $c$ to change. In particular a uniform growth rate forces $E_k\to1$ uniformly when $k/n\to0$. The bound (3) remains open.

The two ingredients for the upper bound are a smoothing inequality for repeated sums and an exact identity transferring information from one end of an interval to the other.

## The lower bound

At each of the $n$ positions take an independent Poisson count of mean $a$. Let $\delta(a)$ be the distance between the law of the sum with its total count in $\mathbb F_p\times\mathbb Z$ and its translate by $(1,1)$. The [slice comparison (4)](the-first-drop-when-one-random-power-is-replaced-by-one.md#passing-to-independent-counts-and-back) uses just the number of available positions, so

~~~math
         \delta(k/(2n))\ge E_k/4,\qquad
              1-\delta(4k/n)\ge(5/36)(1-E_k).                         \tag{4}
~~~

Use the first mean $a=k/(2n)$. Generate the counts by giving each site a flag of probability $2ae^{-a}$. A flagged site has a fair bit for its count and otherwise we use the residual count law. This is possible since both the zero and one masses are at least $ae^{-a}$. Reveal all flags and unflagged counts. The output, including the total count, now has conditional entropy at most $\ln Y+\ln(n+1)\le2\ln Y$.

Read the flagged bits in increasing order, always conditioning also on the earlier bits. At a flagged site $i$ the conditional distance for its two values, averaged over revelations and past bits, is at least $\delta(a)$. Indeed after subtracting the known contributions and scaling the first coordinate by $x^{-i}$, one can average over the future revelations by convexity of total variation. The noise left is the original Poisson law on exponents $1,\ldots,n-1-i$. Adding independent counts at the missing sites reduces the distance to $\delta(a)$ or leaves it unchanged. The mutual information of a fair bit is at least half the square of the distance by Pinsker's inequality. Thus the chain rule and Jensen give

~~~math
        2\ln Y\ge n a e^{-a}\delta(a)^2\ge k E_k^2/64 .
~~~

The use of a suffix here is the reason we reveal bits in order.

## Smoothing by repeated copies of one noise

Let $P$ be a law on a finite abelian group, $g$ an element, $\tau_g$ translation and $`b=1-\|P-\tau_gP\|_{\rm TV}>0`$. Let $Q$ be the law of the sum of $r\ge0$ independent copies of $P$, an independent $Ng$ with $N$ Poisson of mean $u>0$, and any further independent noise. For relative entropy we have

~~~math
     \boxed{\displaystyle
       D(\tau_g Q\Vert Q)\le \frac{C}{b(r+1)}
                     +(1-b/2)^r\ln(1+1/u)}                            \tag{5}
~~~

with an absolute $C$.

Indeed write $A(v)=\min(P(v),P(v+g))$. The measure $(A+\tau_g A)/2$ has mass $b$ and is bounded by $P$. Thus each copy with probability $b$ gives a sample of $A/b$ plus an independent fair bit times $g$. Otherwise take the residual law. Condition on these choices and all contributions except the bits and $N$. Given $\ell$ active bits the remaining random multiple of $g$ has coefficient $B+N$ for $B$ binomial with parameters $\ell,1/2$.

To increase the coefficient by one change the pair to

~~~math
       B'=\min(B+1,\ell),\qquad N'=N+\mathbf 1_{\{B=\ell\}} .
~~~

By the chain rule and convexity the relative entropy of this new pair with respect to the old pair is at most

~~~math
      D(\mathcal L(B')\Vert\mathcal L(B))
                 +2^{-\ell}D(\mathcal L(N+1)\Vert\mathcal L(N)).
~~~

Indeed only the last value of $B$ triggers a change of $N$. The last divergence equals $\mathbb E\ln((N+1)/u)\le\ln(1+1/u)$. Bound the first divergence by the chi-squared divergence

~~~math
       \mathbb E\left(\frac{B}{\ell+1-B}+
                    \mathbf1_{\{B=\ell\}}-1\right)^2\ll\frac1{\ell+1}.
~~~

For $\ell>0$ and $B\le3\ell/4$ the denominator is at least $(\ell+1)/4$ and $\mathbb E(2B-\ell-1)^2=\ell+1$. On the remaining event the square is at most $(\ell+1)^2$ and the probability is at most $(2/3^{3/4})^\ell$ by taking the expectation of $3^B$. The case $\ell=0$ is immediate. Mapping the pair to the sum and forgetting the conditioning can only decrease divergence. Now $\ell$ has binomial law with parameters $r,b$, so $\mathbb E[1/(\ell+1)]\le1/(b(r+1))$ by integrating its generating function on $[0,1]$, and $\mathbb E 2^{-\ell}=(1-b/2)^r$. This proves (5).

## Entropy increments at the two ends

Let $F_m(t)$ denote the entropy of the sum on the first $m$ powers with independent Poisson counts of mean $t$, now **without** the total count. Put $F_0=0$ and $J_m(t)=F_m(t)-F_{m-1}(t)$. Removing the leftmost site or the rightmost site gives the same entropy by rescaling. Therefore $J_m(t)$ is the information about **either** endpoint count in the sum. In particular $J_m(t)$ decreases weakly in $m$ since extending on the right adds independent noise to the observation of the left endpoint.

Suppose $E_k\le1-\eta$ and put $a=4k/n$. It suffices to treat $a\le5\eta/144$ since $\ln Y\le n\ln2$. Take $P$ to be the law of the sum on sites $1,\ldots,n-1$ at mean $a$. Projecting away the count in (4) and then removing the count at site zero gives

~~~math
          b=1-\|P-\tau_1P\|_{\rm TV}\ge 5\eta/36-2a\ge5\eta/72 .
~~~

Removing one Poisson count changes its sum law by distance at most $1-e^{-a}\le a$.

With any fixed independent background, vary the intensity $u$ of the Poisson count at a single site of label $g\ne0$. The sum law $Q_u$ has full support for $u>0$ since $g$ generates the additive group. Differentiating the Poisson masses and then the entropy gives

~~~math
         \partial_u Q_u=\tau_g Q_u-Q_u,\qquad
         \partial_u\mathsf H(Q_u)=D(\tau_g Q_u\Vert Q_u).
~~~

The derivative of entropy is nonincreasing since increasing $u$ convolves both laws by the same noise. Its integral down to zero gives the entropy difference by continuity on the finite group.

Keep all nonzero exponents in the original interval at intensity $t$. Their sum contains $r=\lfloor t/a\rfloor$ independent copies of $P$ and independent leftover noise. Apply (5) to the first site with $g=1$ and integrate in $u$ from zero to $t$. Since the average of $\ln(1+1/u)$ on this interval is $\ln(1+1/t)+\ln(1+t)/t$, we get

~~~math
 \frac{J_n(t)}t\le B_a(t):=
    \frac{C_\eta}{1+t/a}
     +C_\eta e^{-c_\eta t/a}\big(1+\ln(1+1/t)\big).                  \tag{6}
~~~

In particular, at any $t\ge1$,

~~~math
          J_m(t)\ll_\eta k/n\quad(m\ge n),\qquad
          F_{2n}(t)-F_n(t)\ll_\eta k .                               \tag{7}
~~~

An endpoint derivative at $u=t$ is at most the average $J_n(t)/t$ for **either** end. In the interval of length $2n$, every site is an endpoint of some contained interval of length $n$. After scaling, the same bound applies to its derivative there. Adding the other terms only decreases divergence. Thus at equal intensities every partial derivative is at most $B_a(t)$ and

~~~math
                        F_{2n}'(t)\le 2n B_a(t).
~~~

## From a smooth law to all binary sums

Take $T=1/a$. Then

~~~math
            F_{2n}(T)\le 2n\int_0^T B_a(t)\,dt
                          \ll_\eta na\ln(e/a).
~~~

The rational term integrates to $C_\eta a\ln(1+a^{-2})$. For the other term set $t=av$ and use $1+1/(av)\le(1+1/a)(1+1/v)$, with $\ln(1+1/v)$ integrable near zero.

At $T$ each site derivative is at most $B_a(T)\ll_\eta a^2$. By Pinsker the sum law is within $O_\eta(a)$ in total variation of its translate by each site label. Independently choose a uniform representative from a set of binary words giving each of the $Y$ sums exactly once. Add its contributions one at a time to the Poisson sum. Even for dependent bits the [entropy estimate (2)](one-unit-translation-of-a-biased-binary-sum-around-the-middle.md#a-linear-bound-even-for-dependent-digits) bounds the increase at each step by the original translation distance times $\ln2$. Conditioning on the initial Poisson sum shows that the final entropy is at least $\ln Y$. Thus

~~~math
               \ln Y\le F_{2n}(T)+O_\eta(na)\ll_\eta k\ln(en/k).
~~~

This completes (1). The estimate (7) controls the next block without the logarithm. It gives a [bound on the measure of a lifting unit](an-early-endpoint-drop-forces-a-small-unit-of-controlled-degree.md) at the same prime.
