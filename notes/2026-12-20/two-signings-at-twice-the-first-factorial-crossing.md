# Two signings at twice the first factorial crossing

A first-moment estimate and a second-moment estimate can agree to exponential order while their probability distributions on sets of positions separate almost completely. Here one can detect the separation by looking at the first and last occupied positions.

## One finite statistic

Take an odd $n$-bit prime $p$, a multiplier $x$ of order at least $n$, and positions $0,\ldots,n-1$. Put $g_i=x^i$ in the prime field and

~~~math
      S=\ln\left|\left\{\sum_{i\in A}g_i:A\subseteq[0,n)\right\}\right|,
                \qquad s=S/n .
~~~

For a set $W$ of positions let $T(W)$ count sign choices on **all** its positions with

~~~math
           \sum_{i\in W}\sigma_i=0,\qquad
           \sum_{i\in W}\sigma_i g_i=0,\qquad \sigma_i\in\{-1,1\}.
~~~

The first sum is over the integers. Use $T(\varnothing)=1$. Write $\mathbb E_k$ for the uniform law on $k$-sets. Define

~~~math
      D_h=\frac{\mathbb E_{2h} T}{\binom{2h}h},
           \qquad q=\min\{1\le h\le n/2:(2h)^{2h}D_h\ge (2h)!\}.
~~~

Use $q=\infty$ if there is no crossing. At the single size $k=4q$, when defined and $\mathbb E_k T>0$, form

~~~math
      Y=\frac{T}{\mathbb E_k T},\qquad
      B=\mathbb E_k Y^2
        =\frac{\binom nk\sum_{|W|=k}T(W)^2}
                       {(\sum_{|W|=k} T(W))^2}.
~~~

**Theorem.** If uniform exponential growth of the ordinary subset count fails, there are inputs with $s\to0$, $2q\sim S\to\infty$ and

~~~math
    \boxed{\displaystyle
        B\longrightarrow\infty,\qquad \ln B=o(q).}                    \tag{1}
~~~

Moreover for $U=\min W$, $V=n-1-\max W$, and every fixed $C>0$,

~~~math
     \boxed{\displaystyle
        \frac{\mathbb E_k[T^2\,{\bf1}_{s\min(U,V)\le C}]}
             {\mathbb E_k T^2}\longrightarrow0 .}                    \tag{2}
~~~

In particular **any constant upper bound** on $B$ at every sufficiently large eligible input with $q\le\delta n$ and $\mathbb E_{4q} T>0$, for some fixed $0<\delta<1/4$, would imply a positive growth exponent. The exponential estimate for $B$ alone misses this test.

The [moving-width argument](recovering-the-end-gaps-at-a-moving-integer-crossing.md#one-signing-and-two-signings) shows that the inputs can be chosen so that weighting by $T$ instead gives limit $1-e^{-2C}$ in (2). It also gives a test using the relative size of three moments, without an absolute bound on $B$.

## A lower bound from one signing

Use the sequence in the [disjoint endpoint comparison](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#one-finite-test). More generally take any even $k$ with $k/S\to\lambda>1$, and use the same definition of $Y$ at this size. Let $\mathbb P_0$ denote uniform sampling, and $\mathbb P_j$ the law obtained by weighting by $T^j$ and normalizing, for $j=1,2$. The law $\mathbb P_1$ samples a uniform successful signing and keeps the set of its positions.

For any fixed $a,b\ge0$ we have

~~~math
 \begin{aligned}
    \mathbb P_0(sU\ge a,\ sV\ge b)&\to e^{-\lambda(a+b)},
    \\ \liminf\mathbb P_1(sU\ge a,\ sV\ge b)&\ge e^{-(\lambda-1)(a+b)} .
 \end{aligned}                                                       \tag{3}
~~~

The first statement follows by taking the ratio of the binomial coefficients after deleting $\lceil a/s\rceil+\lceil b/s\rceil$ sites and before deletion. The second is the [bound after (14)](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#from-the-comparison-to-empty-ends). The formulas also hold with strict thresholds by shifting them by one lattice step, including at zero.

For $1<r\le\lambda$ test with $L_C=\min(sU,C)+\min(sV,C)$. Hölder gives

~~~math
    \mathbb E_k Y^r\ \ge
       \ \frac{(\mathbb E_{\mathbb P_1}e^{(r-1)L_C})^r}
            {(\mathbb E_{\mathbb P_0}e^{r L_C})^{r-1}} .
~~~

Write $`I_C=\int_0^C e^{-(\lambda-r)t}\,dt`$. Expand each of the two factors in the numerator expectation using
$`e^{w\min(X,C)}=1+w\int_0^C e^{wt}{\bf1}_{X\ge t}\,dt`$ for $X\ge0$. Applying (3) and Fatou to the positive terms bounds its lower limit by $(1+(r-1)I_C)^2$ from below. The denominator expectation converges to $(1+r I_C)^2$ by bounded convergence. Consequently

~~~math
   \boxed{\displaystyle
      \liminf\mathbb E_k Y^r\ \ge
        \ \frac{(1+(r-1)I_C)^{2r}}{(1+r I_C)^{2(r-1)}} .}              \tag{4}
~~~

For $r<\lambda$, sending $C$ to infinity gives
$((\lambda-1)/\lambda)^{2r}(\lambda/(\lambda-r))^2$.
For $r=\lambda$ the right side grows as a positive constant times $C^2$. Thus the normalized moment at the critical order diverges for **every real** $\lambda>1$. At $k=4q$ use $\lambda=r=2$. This proves the first assertion in (1).

There is a direct Abelian interpretation. At $r=\lambda$ replace the truncation by the weight $e^{(r-1)(1-\eta)s(U+V)}$ with $0<\eta<1$. The expectation under $\mathbb P_1$ has lower limit at least $\eta^{-2}$ by the same expansion. The expectation of its Hölder conjugate power under $\mathbb P_0$ tends to $\eta^{-2}$. Indeed the uniform joint survival for integer deletion lengths $l,d$ is at most $\exp(-k(l+d)/n)$ by the binomial ratio, giving an integrable majorant for fixed $\eta$. Hence the lower limit of the moment is at least $\eta^{-2}$. The limit in the inputs precedes $\eta\downarrow0$.

## Splitting a pair of signings

Put $w(W)=2^{-|W|}T(W)$ and $A_j(k)=\mathbb E_k w(W)^j$. We will need a consecutive-size result for $A_2$. For $k/S\to\lambda\ge2$ we prove

~~~math
      \boxed{\displaystyle
           \ln A_2(k)=-2S+o(S),\qquad
           A_2(k+2)/A_2(k)\to1.}                                    \tag{5}
~~~

Take two independent fair signings of a uniform $k$-set, calling the agreement positions $J$ and the disagreement positions $K$. Both signings are valid precisely when the first signing is separately valid on $J$ and on $K$. This follows by addition and subtraction since $p$ is odd. The agreement bits are independent of the first signing. With the inner expectation over uniform disjoint sets of the specified sizes this proves

~~~math
   A_2(k)=\sum_{\substack{0\le j\le k\\j\ {\rm even}}}
        2^{-k}\binom kj\, B(j,k-j),\qquad
   B(j,l)=\mathbb E_{|J|=j,\,|K|=l} w(J)w(K).                         \tag{6}
~~~

Under $\mathbb P_2$ one can sample the two valid signings along with the set. Its split sizes then have probabilities proportional to the summands of (6).

For any pool $I$ omitting $o(n)$ sites, the [consecutive-size theorem (1)](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#the-statement-in-the-prime-cycle) gives, when $j/S\to v>0$ through even sizes,

~~~math
   \frac1S\ln\mathbb E^I_j w\longrightarrow f(v),\qquad
   \frac{\mathbb E^I_{j+2}w}{\mathbb E^I_j w}\longrightarrow\min(v,1)^2,
      \qquad f(v)=v\ln\min(v,1)-\min(v,1).
~~~

Indeed the extra factor multiplying the disjoint probability is $2^{-j}\binom j{j/2}$. All these limits are uniform over the omitted sets with any given $o(n)$ upper bound on their size. Thus for $j/S\to v$ with $0<v<\lambda$ the log of a summand in (6) divided by $S$ tends to

~~~math
       L(v)=\lambda\big(h(v/\lambda)-\ln2\big)+f(v)+f(\lambda-v),
       \qquad h(t)=-t\ln t-(1-t)\ln(1-t).
~~~

Condition first on one set and apply the uniform estimate to the other, then average. At the endpoints the same expression with $f(0)=h(0)=h(1)=0$ gives an upper limit, by using $w\le1$ on the smaller set.

For $0<v<\lambda/2$ the derivative is $\ln(\lambda-v)$ for $v<1$, and $\ln((\lambda-v)/v)$ for $v\ge1$. It is strictly positive. By symmetry the unique maximum occurs at $\lambda/2$, with value $-2$. There are $O(S)$ terms and the nearest even size attains the maximum up to $o(S)$ in the log. This proves the first part of (5), and the probability of $|j-k/2|>\epsilon S$ under the two-signing law is exponentially small in $S$ for each fixed $\epsilon>0$.

To prove the ratio, keep $j$ fixed when passing from $k$ to $k+2$. For every sequence $j/k\to1/2$ the binomial weights have ratio

~~~math
               \frac{(k+2)(k+1)}{4(k+2-j)(k+1-j)}\to1.
~~~

The ratio $B(j,k+2-j)/B(j,k-j)$ tends to one as well. Indeed condition on $J$ and use the consecutive-size theorem on its complement since $(k-j)/S\to\lambda/2\ge1$. Take a band $|j-k/2|\le\epsilon_n S$ with $\epsilon_n\downarrow0$ slowly enough to retain probability $1-o(1)$ in **both** sums. Summand ratios tend to one uniformly there, proving (5). At $\lambda=2$ we have $\ln A_1(k)=-S+o(S)$, so (5) finishes (1).

## The positions under the second moment

At $k/S\to2$, both sizes in (6) are asymptotic to $S$ in probability. Given the sizes and the set $K$, the law of $J$ is exactly that of the support of one successful signing on the pool omitting $K$. The [endpoint theorem after arbitrary deletions (15)](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#uniform-control-after-arbitrary-deletions) gives probability $o(s)$ for any particular site within the first or last $1+\lfloor C/s\rfloor$ positions to belong to $J$, uniformly on the shrinking band above. A site of $K$ has probability zero of belonging to $J$. Other sites in those windows have retained rank no larger than their original rank from the corresponding end. Reversing the roles of $J,K$ and summing proves (2).

For later use, write $E$ for the event that the left endpoint is occupied. For any $\lambda\ge2$ we have

~~~math
        \boxed{\displaystyle
          \limsup \mathbb P_2(E)/s\le \lambda-2.}                     \tag{7}
~~~

Here we need the endpoint bound for one signing of size $j/S\to v\ge1$ after $o(n)$ arbitrary deletions. If the endpoint survives, its probability under that signing law is at most $(v-1+o(1))s$. In fact apply [comparison (5) and the slot argument (13)–(14)](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#from-the-comparison-to-empty-ends) on the retained pool. For the exponential mean of the displacement cosine, fill the deleted sites by the cosine correlation inequality. This only increases the mean. The full interval has the original endpoint, and all but a fraction $2\delta+o(1)$ of the other sites are still at distance at least $\delta n$ from the original ends. This gives the stated upper bound by first taking the exponential parameter down to $v$ and then sending $\delta$ to zero. If the endpoint is deleted the inclusion probability is zero.

Apply this argument to each side of (6), conditioning on the other. Take the shrinking band slowly enough that the omitted probability is $o(s)$, possible since $\ln n=o(S)$ and each fixed band has exponentially small omitted probability. The two bounds add to $(\lambda-2+o(1))s$, proving (7). The right endpoint has the same probability by shift invariance of the counts on intervals of equal length.

Finally at $\lambda=2$, for any fixed $0<\eta<1$,

~~~math
       \mathbb P_2\left(\ln\frac{Y}{\sqrt B}
                       \ge (1-\eta)s(U+V)\right)\longrightarrow1 .
~~~

On the exceptional event the density $Y^2/B$ is bounded by $e^{2(1-\eta)s(U+V)}$. This majorant has uniformly bounded moment of some order greater than one under $\mathbb P_0$ by the joint tail bound after (4). Its integral on $s(U+V)>C$ is uniformly small for large $C$. On the complementary region use (2).
