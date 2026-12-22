# The likelihood ratio of a shift and rare positions in a matched list

A translation with positive overlap while the walk still has an entropy deficit must have a particular dependence on the individual draws. For a positive fraction of random prefixes there must be a set of order $n/m$ positions, any one of which raises the remaining chance of a match by a fixed amount. The prefix ends a fixed fraction of the way before the last of the $m$ draws.

The first step is a bound on the probability of **any fixed positive likelihood ratio**. The second is a sampling lemma on a pair of nested lists. It uses rejection sampling to turn the absence of large jumps into a bound in relative entropy.

## The likelihood ratio bound

Use either setting of the [fixed alphabet theorem](entropy-from-any-fixed-number-of-choices-at-a-random-power.md#the-sampling-theorem). Thus $x$ is a multiplier of order at least $n$ at an $n$-bit prime or a nontorsion algebraic unit. Use $`0<\sigma\le\gamma`$ with $\sigma\to0$ and $M=n\sigma\to\infty$, where $\gamma$ is the local cutoff there at a prime and $\ln M(x)$ in the unit case. Here $M(x)$ denotes Mahler measure.

Let $`I_1,I_2,\ldots`$ be independent uniform indices in $[0,n)$. Use nats and put

~~~math
        Z_m=\sum_{j=1}^m x^{I_j},\qquad
        \mu_m=\mathcal L(Z_m),\qquad V_m=\mathsf H(Z_m).
~~~

For a nonzero displacement $y$ set

~~~math
       f_m(z)=\min\left(1,\frac{\mu_m(z-y)}{\mu_m(z)}\right)
           \quad(\mu_m(z)>0),\qquad B_m(y)=\mathbb E f_m(Z_m).
~~~

This is the conditional chance of being matched at sum $z$ under a maximum matching that treats words with the same sum uniformly. Its mean is the [ordinary overlap](matching-at-every-nonzero-translation-of-the-ordinary-walk.md#the-uniform-bound). For every **fixed** $`0<a\le1`$, uniformly in $m=O(M)$ and $y\ne0$,

~~~math
         \boxed{\displaystyle
             \Pr(f_m(Z_m)\ge a)\le V_m/M+o(1).}                     \tag{1}
~~~

In particular the right side bounds the mean of $`f_m(Z_m)^s`$ up to $o(1)$ for every fixed $s>0$. Split at $a$ and then let $a$ tend to zero.

### Biased probes

If a random variable $W$ has mass function $\nu$ and an independent bit $D$ is one with probability $p\le1/2$, the entropy increase on adding $uD$ is bounded by

~~~math
   \mathsf H(W+uD)-\mathsf H(W)
        \le p\left(1+\ln(2/b)+\ln(1/p)\Pr(\nu(W+u)< b\nu(W))\right) \tag{2}
~~~

for $`0<b\le1`$. Indeed this increase is the information about $D$. Use the mean of the two divergences to the mixture. The contribution of $D=0$ is at most $p$ and the log density ratio given $D=1$ is at most $\ln(2/b)$ on the good event and $\ln(1/p)$ everywhere.

Take $q\ge2$ fixed and let $W$ be the sum using independent Poisson counts of mean $t/n$ at the powers through $[0,qn)$, with $t=m+n^{2/3}$. As in the [comparison on translated windows](matching-at-every-nonzero-translation-of-the-ordinary-walk.md#placing-many-translated-windows-in-a-single-sum), we can assume $M\gg n/\ln^4(2n)$ by increasing $\sigma$ if needed, which strengthens (1). For a unit of degree greater than $n$ this adjustment may be unavailable. In that case the counts are determined by the sum. A shift with positive overlap has a unique integral count difference of coordinate sum zero, so a match requires at least one occurrence of a specified index. Thus $`\Pr(f_m\ge a)\le m/(an)=o(1)`$ in that case. In the remaining cases the same comparison gives

~~~math
               \mathsf H(W)\le q V_m+o(M).
~~~

Fix $`0\le i<(q-1)n`$. The count $T$ in the length-$`n`$ window starting at $i$ is Poisson of mean $t$ with $\Pr(T\ge m)=1-o(1)$. On this event the first $m$ draws in the window contribute $`x^i Z_m`$, independently of the rest given the count. Write $F$ for $`f_m(Z_m)`$ there and zero otherwise. Then

~~~math
    \mathbb E[F\mid W]\le\nu(W-x^i y)/\nu(W).
~~~

This follows by multiplying by the mass of $W$ and using $`f_m(z)\mu_m(z)\le\mu_m(z-y)`$ before convolution. Hence for $u=-x^i y$,

~~~math
         \Pr(\nu(W+u)< b\nu(W))
             \le 1-\Pr(f_m(Z_m)\ge a)+b/a+o(1).                    \tag{3}
~~~

Indeed the joint probability of $F\ge a$ and the bad event is at most $b/a$.

Choose $\lfloor(q-1)M/h(p)\rfloor$ probes at indices $i$ in this range, where $h(p)$ is the binary entropy in nats. For fixed $p$ the [sampling theorem](entropy-from-any-fixed-number-of-choices-at-a-random-power.md#the-sampling-theorem) gives a deterministic list on which the sum of independent $p$-bits on the directions $-x^i y$ has entropy at least $(q-1)M-o(M)$. The [width extension](matching-at-every-nonzero-translation-of-the-ordinary-walk.md#placing-many-translated-windows-in-a-single-sum) to $(q-1)n$ applies unchanged. Adding this sum to $W$ independently gives at least the same entropy. Each increment is at most (2) on the original $W$ by data processing.

Combine (2) and (3), divide by $(q-1)M$ and use $p\ln(1/p)/h(p)\le1$. We obtain

~~~math
   \Pr(f_m(Z_m)\ge a)
       \le \frac{q}{q-1}\frac{V_m}M+
                \frac b a+\frac{p(1+\ln(2/b))}{h(p)}+o(1).
~~~

Take the upper limit with the parameters fixed, then let $p$ decrease to zero, $b$ decrease to zero and $q$ increase. This proves (1).

## Large jumps at single positions

Suppose now $m\to\infty$, $m=O(M)$ and for a fixed $\eta>0$

~~~math
             V_m\le (1-\eta)M,\qquad B_m(y)\ge\eta .                 \tag{4}
~~~

For $0\le j\le m$ let

~~~math
       F_j(i_1,\ldots,i_j)
             =\mathbb E[f_m(Z_m)\mid I_1=i_1,\ldots,I_j=i_j] .
~~~

There are constants $`0<\theta<1`$, $c,C>0$ depending only on $\eta$ such that for $j=\lfloor\theta m\rfloor$ the following holds at all sufficiently large inputs. With probability at least $c$ over the prefix $`A=(I_1,\ldots,I_j)`$,

~~~math
    \boxed{\displaystyle
       c\,n/m\le
         \#\{i\in[0,n): F_{j+1}(A,i)-F_j(A)\ge c\}
                     \le C\,n/m .}                                  \tag{5}
~~~

In particular at $m\sim\lambda M/\ln(1/\sigma)$ with $`0<\lambda<1`$, multiset counting gives $`V_m\le(\lambda+o(1))M`$. Thus excluding (5) for every fixed choice of the constants would prove vanishing matching at this scale. The scale $n/m$ in (5) is then comparable to $\ln(1/\sigma)/\sigma$.

### Why a larger list still has many failures

Fix $\epsilon>0$ sufficiently small in terms of $\eta$. Take $N=\lceil(1+\epsilon)m\rceil$. On the $N$ independent indices let $G$ be the average of $`f_m`$ of the sum over a uniform $m$-subset of the slots. The same convolution inequality used in (3) gives

~~~math
                    \mathbb E[G\mid Z_N]\le f_N(Z_N).
~~~

The increments of $`V_m`$ are nonincreasing by data processing. Hence $`V_N\le(N/m)V_m\le(1-\eta/2)M`$ for large inputs. Applying (1) at $N$ gives, for each fixed $\tau>0$,

~~~math
                \liminf\Pr(G\le\tau)\ge\eta/2 .                      \tag{6}
~~~

Indeed on $`f_N(Z_N)<a`$ the probability mass with $G>\tau$ is at most $a/\tau$. Let $a$ decrease to zero after taking the limit.

## A lemma for nested lists

Let $W$ be a symmetric $[0,1]$-valued function of $s$ independent draws, all of the same law on a finite set. Write $`W_j`$ for its mean given the first $j$ draws. Let $G$ be the average of $W$ on all $s$-subsets of $N$ independent draws of the same law. Assume fixed $`a_0,b_0,\delta>0`$, $s\to\infty$ and

~~~math
    \mathbb EW\ge a_0,\qquad N\ge (1+\delta)s,\qquad
                      \liminf\Pr(G\le\tau)\ge b_0
                                \quad\text{for every fixed }\tau>0 .
~~~

Then for some $d>0$ depending only on these three constants, eventually

~~~math
                \sum_{j=0}^{s-1}\mathbb E
                        (W_{j+1}-W_j-d)_+\ge d .                    \tag{7}
~~~

### Tilting the next draw

Let $\mathbb Q$ be the law of the $s$ draws tilted by $W/\mathbb EW$. At step $j$ with $`W_j>0`$ the density for the next draw relative to the original law is $`r=W_{j+1}/W_j`$. Write $`\mathbb E_j`$ for expectation over one original draw at this prefix and set

~~~math
       v_j=\mathbb E_j (W_{j+1}-W_j)^2,\qquad
       e_j=\mathbb E_j(r-B)_+ .
~~~

Choose constants $`0<\gamma<1`$, $B>1$ and $`0<\xi<1`$ with
$`\gamma B<1`$ and $\gamma(1-\xi)>1/(1+\delta)$. At prefixes with $`W_j=0`$ stop. We also stop before making a draw at any of the following conditions, for constants $u>0$ small and $K$ large,

~~~math
            W_j\lt u,\qquad \sum_{h=0}^j v_h>K,\qquad e_j>\xi .
~~~

The first condition is checked also at the end. Under $\mathbb Q$ the chance of ever hitting $`W_j<u`$ is at most $`u/a_0`$, by summing over first hitting prefixes, whose density is $`W_j/\mathbb EW`$. The chance of exceeding $K$ is at most $`1/(a_0K)`$ since the sum of the expected $`v_j`$ in the original law is the variance of $W$, at most one. Also

~~~math
  \sum_{j\lt s}\mathbb E_{\mathbb Q}[\mathbf1_{\{W_j\ge u\}}e_j]
    \le \frac1{a_0}\sum_{j\lt s}
        \mathbb E(W_{j+1}-W_j-(B-1)u)_+.                           \tag{8}
~~~

This uses the same prefix density. Choose $u,K$ so the first two probabilities sum to less than $`b_0/16`$. If (7) fails at a sufficiently small $d\le(B-1)u$, then (8) is below $`d/a_0`$. Thus the third stopping probability under $\mathbb Q$ is at most $`d/(a_0\xi)`$.

### Accepting draws from a longer list

Use successive original independent candidate draws. While at an unstopped prefix, mark each candidate independently given the past and its value with probability $\gamma\min(r,B)$. On a mark, append that draw to the prefix. After stopping or completing $s$ acceptances use independent flags of probability $\gamma$.

At each unstopped stage the unconditional success probability is $`\gamma(1-e_j)\ge\gamma(1-\xi)`$. Given the prefix, the accepted draw has density $`\min(r,B)/(1-e_j)`$. Its total variation distance from the tilted next-draw law is at most $`e_j`$, the removed mass before renormalizing. Couple the accepted sequence on an unlimited supply with $\mathbb Q$ while the prefixes agree. By (8) the probability of a disagreement before stopping is at most $`d/a_0`$. It follows that with probability at least $`1-b_0/8`$ the algorithm finishes with $W\ge u$ on its accepted draws, taking $d$ sufficiently small. The probability that it has neither stopped nor finished after $N$ candidates is $o(1)$ by comparison with $\mathrm{Bin}(N,\gamma(1-\xi))$.

Call the joint law of candidates and flags up to $N$ just constructed $`\mathbb P_1`$, and use independent $\gamma$-flags on the same product law of candidates for $`\mathbb P_0`$. We claim

~~~math
             D_{\rm KL}(\mathbb P_1\Vert\mathbb P_0)
                       \le C_{\gamma,\xi} K/u^2 .                    \tag{9}
~~~

In the chain rule at each candidate the candidate law is unchanged. The divergence for a flag of parameter $p$ against $\gamma$ is at most $(p-\gamma)^2/(\gamma(1-\gamma))$, by $\ln x\le x-1$. The expected divergence of a flag at the current prefix is thus at most $`C_\gamma v_j/u^2`$, since clipping at $B>1$ only decreases the distance to one. The expected number of trials there is at most $1/(\gamma(1-\xi))$ conditional on reaching the prefix. The sum of $`v_j`$ over reached unstopped stages is at most $K$ on every path, proving (9).

Both laws give the same product distribution for the $N$ candidates. Consider the event that $G\le\tau$, at least $s$ flags are marked and the first $s$ marked draws have $W\ge u$. Its $`\mathbb P_1`$ probability is at least $`b_0/2`$ eventually, for each fixed $\tau>0$, if (7) fails. Under $`\mathbb P_0`$ its probability is at most $\tau/u$. Indeed conditional on the unordered list of candidates and the independent flags, the first $s$ marked candidates are a uniform sublist. The binary divergence bound on this event now forces the left side in (9) to be at least $`(b_0/2)\ln(u/\tau)-\ln2`$. Taking a sufficiently small fixed $\tau$ rules out failures of (7) arbitrarily late. This proves the lemma.

## Keeping the jumps away from the final draw

Apply the lemma with $s=\lceil(1+\epsilon/2)m\rceil$ and $W$ the average of $`f_m`$ over $m$-sublists of $s$ independent indices. Then $`\mathbb E W=B_m(y)`$ and the average on the enlarged $N$-list is exactly $G$ in (6). We explain the use of the intermediate size $s$.

For a symmetric function $f$ on $m$ iid draws use its orthogonal decomposition

~~~math
              f=\sum_{A\subseteq[1,m]} h_{|A|}(I_A).
~~~

Intervals indexing slots here include both endpoints. Each kernel $`h_r`$ for $r>0$ has mean zero in each coordinate separately. Indeed use inclusion and exclusion on the conditional means given the coordinate subsets, with coefficient $`(-1)^{|A|-|D|}`$ for $D\subseteq A$ in the term of $A$. Independence gives the zero means, and orthogonality follows by integrating a coordinate in the symmetric difference. Write $`w_r=\binom mr\mathbb E h_r^2`$, so $`\sum_r w_r=\mathbb E f^2`$.

Apply this to $`f=f_m(Z_m)`$. In $W$, each $r$-slot kernel on the $s$ slots has coefficient $\binom mr/\binom sr$ by uniform sampling. Thus its total degree-$`r`$ squared norm is $`w_r\binom mr/\binom sr`$. Given the first $j$ slots only the terms supported there remain. The increment through $j+1$ picks up only terms containing that new slot. Hence uniformly over $`j<s`$,

~~~math
        \mathbb E(W_{j+1}-W_j)^2
          \le \sum_{r=1}^m \frac r s \frac{\binom mr}{\binom sr} w_r
          \le C_\epsilon/s ,                                        \tag{10}
~~~

since $\binom mr/\binom sr\le(m/s)^r$.

Consequently the last $\lceil\kappa s\rceil$ steps contribute at most $`C_\epsilon(\kappa+1/s)/d`$ to (7), using $`(z-d)_+\le z^2/d`$. Take fixed $\kappa>0$ small so this is below $d/2$ for large inputs. Some $j\le (1-\kappa)s$ therefore satisfies

~~~math
            \mathbb E(W_{j+1}-W_j-d)_+\ge d/(2s).
~~~

For the original $m$-slot function set

~~~math
       D_r=\mathbb E(F_{r+1}-F_r-d)_+,\qquad 0\le r\lt m .
~~~

These quantities increase weakly with $r$. Fix a distinguished draw and expose the other draws one at a time. The differences of the conditional means with and without disclosing the distinguished draw are a martingale in the filtration that includes it. Their laws are those of $`F_{r+1}-F_r`$ by symmetry. Apply conditional Jensen.

Now in $`W_{j+1}-W_j`$ the terms from sublists omitting slot $j+1$ cancel. Among the other sublists let $R$ be the number of slots used from the previous $j$. It is the number of distinguished members in a uniform sample of $m-1$ from $s-1$, of which $j$ are distinguished. Its mean is at most $(1-\kappa/2)m$ for large $m$. Conditional Jensen over the sublist choices gives

~~~math
       d/(2s)\le\mathbb E(W_{j+1}-W_j-d)_+
                                \le (m/s)\mathbb E D_R .
~~~

Indeed for a fixed sublist containing the new slot the increment has the law of $`F_{R+1}-F_R`$. With $\theta=1-\kappa/4$ the probability $R>\theta m$ is exponentially small in $m$. For example, expose the selected slots one by one. Two choices at the next draw can be coupled by transposing their labels in the remaining sample, so the martingale of conditional means of $R$ has increments bounded by one. Apply the bounded increments inequality. Monotonicity of $`D_r`$ now gives $`D_{\lfloor\theta m\rfloor}\gg_\eta 1/m`$.

Finally at $r=\lfloor\theta m\rfloor$ condition on any prefix $A$. The remaining $m-r$ positions are iid. The centered one-slot projections of the remaining function are orthogonal, with the same squared norm, so

~~~math
        \frac1n\sum_{i\lt n}(F_{r+1}(A,i)-F_r(A))^2
                                  \le\frac1{m-r}.
~~~

Thus the fraction giving a jump at least $d$ is always $`O_\eta(1/m)`$. Its mean is at least $`D_r\gg_\eta 1/m`$, since the jumps are at most one. A fixed positive fraction of prefixes must attain a fixed positive multiple of $1/m$. This proves (5). The remaining question is whether such positive jumps can persist for powers at a subcritical sample size.
