# How many subsets of a nearly equally spaced sample admit equal sums?

The spacing can be taken arbitrarily close to the packing limit if we ask how many **subsets** of the sample are successful. At one fixed size of the sample we recover the full exponential count without multiplicities. The proof uses a generating function in the number of occupied sites and a fractional moment in the number of signings.

## A finite test at a prime

Take $n=\lceil\log_2 p\rceil$ for a prime $p$, and $x$ of order at least $n$ modulo $p$. Write $b$ for the least integer such that the distinct binary sums of $1,x,\ldots,x^{n-1}$ number at most $2^b$. Choose

~~~math
           k=2b,\qquad h=\lfloor 0.99\,n/k\rfloor .
~~~

Use this test when $k/n$ is small. Choose a uniform $k$-set $K$ of positions with all consecutive gaps greater than $h$, including the last gap around the cycle of $n$ positions. For $D\subseteq K$, let $T(D)$ count the assignments of signs to **all** its sites giving zero sum of the signed powers, with equally many signs of each kind. Say $D$ is successful if $T(D)>0$. Include the empty assignment.

If uniform exponential growth fails, then along a sequence with $b\to\infty$ and $b/n\to0$, for every fixed $\epsilon>0$,

~~~math
 \boxed{\displaystyle
     \#\{D\subseteq K:\ T(D)>0,\ \big||D|-b\big|\le\epsilon b\}
                              \ \ge\ 2^{(1-\epsilon)k}}             \tag{1}
~~~

with probability at least $1-e^{-c_\epsilon k}$ for some $c_\epsilon>0$. The assertion holds with any fixed number in $(0,1)$ in place of $0.99$. It also holds for ordinary spacing on a line. The powers always have their original integer exponents.

Consequently a sufficient inequality for uniform growth would be that on at least half of these samples the count is less than $2^{0.999k}$ for $\epsilon=0.001$, for every sufficiently large input with $k/n$ sufficiently small. One may use any other fixed small positive $\epsilon$ consistently on both sides. Uniform growth itself excludes this sparse range. The sufficient inequality is open.

The [result on spacing the entire signed set](forbidding-opposite-signs-at-short-shifts-of-an-equal-sum.md#spacing-all-selected-positions) uses a small exclusion distance and tests success on all selected sites. Here the sample may have much tighter spacing, and its unused positions matter.

## The two generating functions

Work at a nontorsion algebraic unit $\beta$ of degree $d$ with $H=\ln M(\beta)\to0$, $M=nH\to\infty$ and $d\ln(6n)=o(M)$. Alternatively work on the [long prime reductions](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half), where all binary equalities agree and $b\ln2\sim M$. Use any $k$ with $M/k\to\rho\in(0,\infty)$ and any integer $h\ge0$ with $hk/n\le1-\delta$ for a fixed $\delta>0$. In particular $k/n\to0$. Use either spacing convention above.

Set

~~~math
       F_K(z)=\sum_{D\subseteq K}T(D)z^{|D|},\qquad
       G_K(z)=\sum_{D\subseteq K:T(D)>0}z^{|D|}.
~~~

For each fixed $0<z\le 1/2$ put $r=2z/(1+2z)$ and $\mathcal H(r)=-r\ln r-(1-r)\ln(1-r)$. Then in probability,

~~~math
     \boxed{\displaystyle
          \frac1k\ln F_K(z)\longrightarrow
                   \max(0,\ln(1+2z)-\rho).}                          \tag{2}
~~~

When $\rho<\ln(1+2z)$ there is a sharper coefficient conclusion. In a window $\big||D|-rk\big|\le\eta k$ the number of successful subsets has log divided by $k$ tending, as the window narrows, to

~~~math
          \boxed{\displaystyle
                \mathcal H(r)-(\rho-r\ln2)_+.}                       \tag{3}
~~~

Precisely, for each tolerance choose a sufficiently small fixed $\eta>0$. The conclusion within that tolerance holds for this or any smaller fixed positive $\eta$ outside an event of probability exponentially small in $k$, with the rate allowed to depend on the window and tolerance. The same probability convention holds for (2). For $z=1/2$ and $\rho=(\ln2)/2$, formula (3) gives (1).

## Concentration of the positions

Let $\mathcal K$ be the family used to sample $K$ and let $L_j$ count the allowed $j$-sets. For line spacing the count is $\binom{n-h(j-1)}j$, by subtracting $h$ from each internal gap. On the circle it is $\frac n{n-hj}\binom{n-hj}j$, by starting at a marked site and composing $n-hj$ into $j$ positive gaps. In particular

~~~math
       \ln(k! L_k)= k\ln n+O_\delta(k).
~~~

We need the following estimate on weighted suffixes. For $k/2\le j\le k$, numbers $|f_i|\le C$, and $0<\theta\le1$,

~~~math
      \ln\sum_{\substack{|A|=j\\A\ {\rm allowed}}}
                      \exp\left(\theta\sum_{i\in A}f_i\right)
          \le \ln L_j+\theta\,\frac jn\sum_i f_i
                             +O_{\delta,C}(\theta^2 k+\ln k).        \tag{4}
~~~

For a proof use a stationary process on a line. When free, select the current position with probability $p_0=j/(n-hj)$. After a selection skip the next $h$ positions. This Markov chain has probability $1/(1+hp_0)$ of being free and marginal selection probability $j/n$. Every allowed configuration of size $j$ has probability at least

~~~math
           (1+hp_0)^{-1}p_0^j(1-p_0)^{n-j-hj+h}.
~~~

Indeed start free, and at most $h$ skipped sites can fall beyond the end. The log of this bound is $-\ln L_j+O_\delta(\ln k)$ by Stirling, since $hp_0=O_\delta(1)$ and increasing $n-hj$ by $h$ changes the log binomial by $O_\delta(1)$.

For completeness, the log moment generating function of the centered sum in this process is $O_{\delta,C}(\theta^2 k)$. Divide the independent uniforms driving the process into consecutive blocks of length $\lceil n/k\rceil$, with possibly a shorter last block. Reveal the initial state and then the blocks. The number chosen per block need not be bounded when $h$ is small. It is dominated by a binomial of mean $O_\delta(1)$, uniformly given the past. Two chains using the same future uniforms agree after the first full block with every uniform greater than $p_0$, since this block has length at least $h$. Such a block has probability bounded below in terms of $\delta$. Thus the expected total discrepancy of future weighted sums from any two initial states is bounded by a constant, by summing a geometric series of expected contributions per block. Each martingale difference of the conditional expected total has conditional mean zero and absolute value bounded by a constant plus $C$ times the binomial count in its block. Its conditional exponential moment at $\theta$ is at most $1+O_{\delta,C}(\theta^2)$ by Taylor's inequality with remainder bounded by $\theta^2 y^2 e^{|y|}/2$ for a difference $y$. Iterate over $O(k)$ blocks. Comparing with the lower bound on the probability of a configuration proves (4).

## A fractional moment on the same sample

For $0\le t<1$ and any fixed $z>0$ use

~~~math
      Z_t(K,z)=\sum_{D\subseteq K} z^{|D|}T(D)^{1+t},\qquad
      A=\ln(1+2z),\qquad B_t=\ln(1+2^{1+t}z)-A .
~~~

We claim that for every $\epsilon>0$ outside an event of probability at most $e^{-c k}$, with $c>0$ depending on the fixed parameters,

~~~math
      \boxed{\displaystyle
           \frac1k\ln Z_t(K,z)\le
                     (A-\rho)_++(B_t-t\rho)_++\epsilon.}             \tag{5}
~~~

Here the first term pays for one signing and the second measures the additional choices of signs on the same subset. We prove (5) using the [rank estimate (3) for independent probes](the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes). In the next argument only two signings are needed.

### Tilting and the block

Fix $0<\theta<1$. Give $K$ probability proportional to $Z_t(K,z)^\theta$. Given $K$, draw $D$ with weight $z^{|D|}T(D)^{1+t}$ and then draw two independent uniform successful signings on $D$. Order $K$ uniformly. Write $W_0$ for the ordered positions, $W_1$ for these positions with the first signing, and $W_2$ for them with both. A signing uses the symbol zero off $D$. The possible pairs of symbols are $(0,0)$ and $(\pm1,\pm1)$ with independent signs. By the entropy chain rule,

~~~math
 \begin{aligned}
       \ln\left(k!\sum_{K\in\mathcal K}Z_t(K,z)^\theta\right)
        ={}&(1-\theta)\mathsf H(W_0)
           +\theta(1-t)\mathsf H(W_1)+\theta t\mathsf H(W_2)
            \\ &+\theta\ln z\,\mathbb E |D| .
 \end{aligned}                                                       \tag{6}
~~~

Indeed the difference of the last two word entropies is $\mathbb E\ln T(D)$, and $W_1$ already determines $D$. Since $1\le Z_t(K,z)\le(1+2^{1+t}z)^k$, the position entropy is at least $k\ln n-O(k)$.

Use the [exchangeable block proof of (6)–(7)](the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber) on the full letters of $W_2$. Here their vector values are the two symbols times $\beta^i$ and sum to zero. Take a short prefix $P$ of full letters, a following short block, then a suffix of length $j$. Given the prefix, mark each possible letter of next-letter probability at least $\alpha/n$. Let $d_2(i)$ be the rational rank of the marked symbol pairs at $i$ and $d_1(i)$ the rank of their first projections. For $a=1,2$ let $Y_a$ be the block sum in projection $a$. With errors arbitrarily small on scale $k$,

~~~math
             \mathsf H(Y_a\mid P)\ge
                      H\,\mathbb E\sum_i d_a(i)-\xi k .              \tag{7}
~~~

Here and below one may work on further subsequences of any subsequence. We detail why the block estimate applies to both projections.

* The full letters are exchangeable with at most five symbols per site. The lower position entropy just proved bounds the drop available in their one-step entropies through the first half of the word by a constant. Use a block with arbitrarily small entropy drop, prefix much shorter than block and block length a small fixed positive fraction of $k$.
* The full block sum entropy given the prefix is $O(k)$ since the suffix determines the sum given the prefix and the full word has entropy at least $k\ln n-O(k)$. Its projection has the same upper bound. In the [comparison with independent probes](transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) use the same full letters and the same prefix for either sum. The drop is measured on full letters. One representative of each marked projected direction still has mass at least $\alpha/n$. The comparison uses only these masses, the entropy drop, the block sum bound and exchangeability.
* Apply the independent rank estimate to each direction list. The scalar and two-dimensional estimates can use a common sufficiently large constant in the probe probability $e^{-L/\delta'}$ by the scaling in that proof. Equivalently apply the two estimates with separate probes, choosing the entropy drop small enough for both and the two intensities afterwards. This gives (7) for any fixed small $\alpha,\xi>0$, with $(k-j)/k$ arbitrarily small. No independence assumption is made on the positions in the suffix.

For each projected word the conditional mutual information between its block and suffix given $P$ is at least the corresponding left side of (7), since both determine $Y_a$. To bound an entropy in (6) above one can give the full prefix first, then charge the projected block and suffix separately and subtract that mutual information. For $W_0$ use zero as the lower bound. The weighted cost of prefix and block is at most $(k-j)\ln(5n)$. For the last term in (6) the cost of their occupied sites is at most $(k-j)|\ln z|$.

### Charging the suffix

Given $P$, for a marked letter at site $i$ the possible first signs are zero alone when $d_1(i)=0$, and at most $0,+1,-1$ otherwise. If $d_2(i)=1$ the second sign is determined by the first on marked letters. If $d_2(i)=2$ its entropy given the first costs at most $\ln2$ on occupied sites. Consequently the contribution of the signs in the two projected entropies, with relative weights $1-t,t$ and the term $\ln z$ per occupied position, is bounded at site $i$ by

~~~math
                f_i=A d_1(i)+B_t(d_2(i)-d_1(i)).
~~~

This is the entropy bound against the weights $1,z,z$ on the first signs, with $z$ replaced by $2^t z$ when the second sign is free. It holds conditional on the suffix positions. The probability per slot of using an unmarked letter given $P$ is at most $5\alpha$ by exchangeability. Exposing those exception flags and paying at most $\ln5+|\ln z|$ per exception costs $O(k\alpha\ln(1/\alpha))$ in total by concavity. This also covers sites with no marked letter.

The position entropy in the suffix has weight one. Bound it plus the expected sum of $\theta f_i$ by the log of the corresponding weighted count of ordered suffixes, dropping the restrictions from earlier positions. By (4) this costs at most

~~~math
                 \ln(j! L_j)+\theta\frac jn\sum_i f_i
                                  +O_{\delta,z}(\theta^2 k+\ln k).
~~~

This bound is conditional on $P$ and uniform in the resulting weights. Furthermore $\ln(j! L_j)+(k-j)\ln n\le\ln(k! L_k)+O_\delta(k-j+1)$. For example, in $`\ln((n-hj)_j)`$ adding one more site at fixed upper argument costs $\ln n+O_\delta(1)$, and shifting that argument down by $h$ costs $O_\delta(hk/n)$. The line and circle count corrections are bounded.

Insert these estimates and (7) in (6) and subtract $\ln(k! L_k)$. Increase $j$ to $k$ in the nonnegative weight term. The net contribution per site, before averaging over $P$, is

~~~math
       \frac{\theta k}{n}\left[
         (A-M/k)d_1(i)+(B_t-tM/k)(d_2(i)-d_1(i))\right].
~~~

Both ranks appearing as multipliers are zero or one. Let the block and cutoff errors tend to zero at fixed $\theta$. We get

~~~math
    \limsup\frac1k\ln\mathbb E_{K\ {\rm uniform}} Z_t(K,z)^\theta
        \le\theta\big((A-\rho)_++(B_t-t\rho)_+\big)
                           +O_{\delta,z}(\theta^2).
~~~

The constant in the quadratic term comes from (4), independently of $\theta$. Markov's inequality with sufficiently small fixed $\theta$ proves (5).

## Recovering the coefficients without multiplicities

For $z\le1/2$, two independent binary words with common bit bias $v$ satisfying $2v(1-v)=r$ agree in sum and size with probability $F_K(z)/(1+2z)^k$. The [embedding bound](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) gives at most $e^{M+o(k)}$ possible readings including the size. Cauchy–Schwarz therefore gives the lower bound in (2) for every $K$, using also the empty term. Use (5) with $t=0$ for the upper bound.

Now suppose $A>\rho$. The derivative of $\ln(1+2ze^s)$ at $s=0$ is $r$. For any fixed $\eta>0$ take small fixed positive and negative $s$ with $ze^s<1$ and $\ln(1+2ze^s)>\rho$. The upper estimate (5) with $t=0$ is valid on both sides, including when $z=1/2$. Thus the sum in $F_K(z)$ outside the window $\big||D|-rk\big|\le\eta k$ is exponentially smaller than $F_K(z)$, except on an exponentially small event. Indeed on the upper tail multiply $F_K(ze^s)$ by $e^{-s(r+\eta)k}$ for positive $s$, and on the lower tail use $r-\eta$ and negative $s$.

Write $`F^*,G^*`$ for the two sums restricted to this window at $z$. For small fixed $t>0$ Hölder gives

~~~math
                 (F^*)^{1+t}\le (G^*)^t Z_t(K,z).
~~~

Using (5) and the preceding lower bound, the lower estimate for $`k^{-1}\ln G^*`$ up to arbitrarily small errors at fixed $t$ is

~~~math
                    A-\rho-(B_t/t-\rho)_+ .
~~~

Take $t$ small since $B_t/t\to r\ln2$. To pass to the number of sets subtract $r\ln z$ with error at most $\eta|\ln z|$. Since $A-r\ln z=\mathcal H(r)+r\ln2$, this gives (3) from below. The reverse bounds follow by counting all subsets in the window and by $`G^*\le F_K(z)`$. All tolerances, including the error in (5) divided by $t$, can be fixed before sending $k$ to infinity. This proves the exponential probability assertion.

The passage from (2) to (3) uses bounds on both sides of the chosen argument and the extra fractional moment. A value of $F_K$ alone could be accounted for by many different signings of very few sets.

## Using more than half of the sample

There is an extension of (2) and (3) to $1/2<r\le e^{-\rho}$, with $z=r/(2(1-r))$. The additional ingredient is the [comparison of positive and negative correlations (2)](typical-ternary-returns-and-joint-equations-on-overlapping-masks.md#a-finite-comparison-for-any-partition).

First suppose $1/2<r<e^{-\rho}$. Write $f$ for the map from binary words on $K$ to their sum and size, and $S_f$ for the number of its values. Write $A_f(c)$ for the probability of equal readings of fair words with independent pairs of bits, whose signs have correlation $c$ at each site. Thus

~~~math
             A_f(1-2r)=(1+2z)^{-k} F_K(z).
~~~

Take $2r-1<c<2e^{-\rho}-1$. The positive correlation $c$ corresponds to disagreement probability $(1-c)/2$ with $\ln(2/(1+c))>\rho$. By (2) at this positive correlation, $A_f(c)\le e^{-M+\epsilon k}$ except on an exponentially small event, for any fixed $\epsilon>0$ and all sufficiently large inputs. Since $S_f\le e^{M+o(k)}$, the comparison with $w=(2r-1)/c<1$ gives

~~~math
             S_f A_f(1-2r)\ge
                   (S_f A_f(c))^{-2w/(1-w)}.
~~~

Taking $\epsilon$ small gives the required lower bound for (2). The upper bound still follows from (5). At $r=e^{-\rho}>1/2$ approximate from below and use monotonicity of $F_K$ in $z$ and continuity of the proposed limit. For each prescribed tolerance the approximant is fixed first, so the exceptional probability is still exponentially small. The same extraction as before applies to give (3), since (5) holds on both sides even at this endpoint.

For example let $r_0$ be the unique solution of $r_0 2^{r_0}=1$ in $(1/2,1)$. For any fixed $1/2\le r\le r_0$ choose $k$ nearest $b/r$ in the prime test, so $\rho=r\ln2$ on the same sequence. With probability tending to one, the count of successful subsets of size within $\eta k$ of $b$ is at least

~~~math
                         \exp(k(\mathcal H(r)-\epsilon))
~~~

for any fixed $\epsilon,\eta>0$. Indeed the positive-part deduction in (3) vanishes. The imposed minimum gap can therefore approach $r_0 n/b$ from below while retaining the full exponential count in a window around $b$. This last assertion takes fixed fractions first. It does not establish the count at one exact integer size or at the full spacing $n/b$.
