# Adding random subset sums to exponentially many starting sets

## A bound for ordinary subset sums

Let $p$ be an odd $n$-bit prime and let $x$ have order at least $n$ modulo $p$. Write $\Sigma(A)$ for the set of ordinary binary sums of $x^i$ over positions in $A$. Fix a pool $I$ of $m$ positions among $0,\ldots,n-1$. Use the [local scale](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass)

~~~math
 \begin{gathered}
 \gamma=\min\big(\{1/100\}\cup
    \{\ln M(\beta):\ \beta\text{ a nontorsion algebraic unit},
           \ \deg\beta\le n/20,\ P_\beta(x)=0\bmod p\}\big),
 \\ 0<\sigma\le\gamma,\qquad \sigma\longrightarrow0,\qquad
                   M=m\sigma\longrightarrow\infty .
 \end{gathered}
~~~

Here $P_\beta$ is the minimal polynomial and $M(\beta)$ is Mahler measure. The same results hold at a nontorsion algebraic unit of log measure $\sigma\to0$, using any $m$ distinct integer exponents. Write $y_i$ for the powers in either setting. All logarithms are natural.

Fix $0\le\tau<1$, $C<\infty$ and $\lambda>0$. Before sampling, specify a nonempty family $\mathcal F$ of nonempty finite sets $B$ in the additive group, with

~~~math
          \ln|\mathcal F|\le CM,\qquad
                   \max_{B\in\mathcal F}\ln|B|\le\tau M+o(M).
~~~

Draw a uniform $k$-subset $V$ of $I$, where $k/M\to\lambda$. With probability tending to one, **simultaneously** for every $B\in\mathcal F$ and every $A\subseteq V$,

~~~math
 \boxed{\displaystyle
 \ln\frac{|B+\Sigma(A)|}{|B|}
      \ \ge\ M\big(|A|/k-\tau\big)_+\min(1,\lambda\ln2)-o(M).}        \tag{1}
~~~

Thus at $k\sim M/\ln2$, the sample multiplies the size of each starting set by at least $\exp((1-\tau-o(1))M)$. This applies, for instance, to all subsets of a specified list of $O(M)$ group elements used as generators of binary sumsets, retaining those sumsets with log size at most $\tau M$. The choice of the starting set and the deletions from $V$ can depend on each other.

The scale differs from the [small sample bound](../2026-12-24/the-cost-of-adding-random-powers-to-an-arbitrary-set.md#a-smaller-sample-and-an-arbitrary-starting-set), which requires $k=o(M)$ in the corresponding notation. There is no small doubling assumption here. The coefficient in (1) is sharp on the long intervals described below. The scale $M$ can still be sublinear in $m$.

### A formulation with only prime cycle parameters

Use all $n$ sites as the pool. Put

~~~math
              T=\frac94 n\left(\frac{\ln\ln n}{\ln n}\right)^3,
                    \qquad k=\lfloor T/(2\ln2)\rfloor .
~~~

For every eligible $p,x$, prescribe any family of at most $\exp(CT)$ nonempty starting sets with $|B|\le\exp(T/2)$. With probability tending to one a single sample works simultaneously for every member,

~~~math
 \boxed{\displaystyle
           |B+\Sigma(V)|\ \ge\ |B|\exp(T/4-o(T)).}                   \tag{1a}
~~~

In particular when $\ln|B|\sim T/2$, each summand has log size at most $T/2+o(T)$ and the sumset has log size at least $3T/4-o(T)$. This is the reason to take a sample of half the size needed for the full exponent $T$.

Indeed [Dobrowolski's bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2) gives $\gamma\ge(1-o(1))T/n$ by eventual monotonicity and the positive minimum in bounded degree. Take $\sigma=\min(\gamma,T/n)$, so $M\sim T$. Now use (1) with $\tau=1/2$ and $\lambda\ln2=1/2$.

## The probability of a smaller gain

At each $i\in A$ allow any alphabet $L_i$ of $a\ge2$ distinct integers in $[0,L]$, with $a,L$ fixed. Let $S(A)$ be the set of sums with these alphabets. Write

~~~math
 \begin{aligned}
 N(B,A)&=\max_z\#\{w\in\prod_{i\in A}L_i:
                     z-\textstyle\sum_{i\in A}w_i y_i\in B\},
 \\ D_*(B,A)&=|A|\ln a-\ln N(B,A),
 \\ D_0(B,A)&=\ln |B+S(A)|-\ln|B|.
 \end{aligned}
~~~

The number $`D_*`$ is the increase in min-entropy when independent uniform digits are added to an independent uniform point of $B$. Indeed each word determines the starting point for a prescribed output. In particular $`D_*\le D_0`$, by counting all pairs of starting points and words. Every Rényi entropy gain, including Shannon entropy, lies between these two bounds.

Fix $\tau<\alpha\le1$, let $l/k\to\alpha$ with $l\le k$, put $c=\lambda\ln a$, and take

~~~math
                  0\lt b<(\alpha-\tau)\min(1,c).
~~~

Write $P_b$ for the probability that some $B\in\mathcal F$, some $l$-subset $A\subseteq V$ and some choice of the alphabets give $`D_*(B,A)\le bM`$. With binary relative entropy $D(v\Vert u)=v\ln(v/u)+(1-v)\ln((1-v)/(1-u))$ and its limiting conventions, we have

~~~math
 \boxed{\displaystyle
 \limsup\frac{\ln P_b}{M}\le
   -\lambda\min_{\tau\le u\le\tau+b}
          D\left(\alpha-\frac{b+\tau-u}{c}\ \Big\Vert\ u\right).}     \tag{2}
~~~

The minimum is strictly positive. The same upper bound applies to $D_0$. On long intervals **both limits equal the right side** for a single specified starting set and fixed consecutive alphabets. Thus even the exponential number of options in (1) costs nothing at this scale.

For fixed $\alpha$, (2) proves the lower bound (1) with $`D_*`$ and $c$ in place of the binary gain and $\lambda\ln 2$. To obtain it for all sizes, a failure with a fixed positive error and probability bounded away from zero would give one size with failure probability at least a constant divided by $k+1$. Pass to a subsequence with a limiting fraction $\alpha$. Nonnegativity handles $\alpha\le\tau$, and otherwise (2) contradicts this probability. Let the error tend to zero slowly.

## Charging the choice of a starting set once

Pass to a subsequence with $-\ln P_b/M\to R<\infty$. Conditional on success, choose $V$ uniformly and choose the witnesses $B,A,(L_i),z$ deterministically given $V$, with $z$ attaining $N(B,A)$. Draw $q$ independent uniform words in the indicated fiber, with $q\ge2$ fixed. Put zero digits on the other sites of $V$. Randomly order the $k$ positions, recording each position and its $q$ digits. This gives an exchangeable list $W$ with position list $W_0$. In nats,

~~~math
 \begin{aligned}
  \mathsf H(W_0)&=\ln\big(m(m-1)\cdots(m-k+1)\big)+\ln P_b
                    =k\ln m-RM+o(M),
  \\ \mathsf H(W)&=\mathsf H(W_0)+q\,\mathbb E\ln N(B,A)
                    \ge\mathsf H(W_0)+q(l\ln a-bM).
 \end{aligned}                                                       \tag{3}
~~~

The first error uses $k^2/m=o(M)$. Give the letter with digits $(w_1,\ldots,w_q)$ at $i$ the vector value $(w_2-w_1,\ldots,w_q-w_1)y_i$. Its total over the list is

~~~math
                    (b_1-b_2,\ldots,b_1-b_q)
              \quad\text{for some } b_1,\ldots,b_q\in B .
~~~

The common target $z$ disappears. The entropy of the total is at most

~~~math
             \ln\sum_{B\in\mathcal F}|B|^q
                         \le (C+q\tau)M+o_q(M),                      \tag{4}
~~~

where here the last error divided by $M$ tends to zero for fixed $q$. This is the only charge for the family.

### A common prefix for three entropy bounds

Use the [exchangeable prefix and block estimates (6) and (7)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber). Given a short prefix $F$ of $W$, let $\pi$ be the conditional law of the next letter and $\nu$ its position marginal. For fixed small $\delta>0$, mark the letters of conditional probability at least $\delta/m$. Write $d_i$ for the rational rank of the digit difference vectors of marked letters at $i$, taking zero for an empty list. For arbitrary $\epsilon>0$ we can arrange on a further subsequence

~~~math
 \begin{aligned}
    \mathsf H(W_0)&\le k\mathbb E\mathsf H(\nu)+\epsilon M+o(M),
    \\ \mathsf H(W)&\le k\mathbb E\mathsf H(\pi)+\epsilon M+o(M),
    \\ \mathsf H(W)&\le k\mathbb E\mathsf H(\pi)
             -\sigma\mathbb E\sum_i d_i+(C+q\tau)M+\epsilon M+o(M).
 \end{aligned}                                                       \tag{5}
~~~

Here is why a variable total is allowed. The lower bound on position entropy in (3) and the fixed digit bound keep all the next-letter conditional entropies within $O_q(1)$ of $\ln m$ through half the list. Take a short prefix followed by a block of length comparable to $M$ at fixed parameters, with arbitrarily small drop in next-letter entropy across the block. Such a choice follows by subdividing the initial part of the list and using monotonicity, as in the cited construction. The first two bounds are the chain rule, charging the full prefix even for the position list.

Given the prefix and suffix, the block sum $U$ is determined by the total. Thus the conditional mutual information of block and suffix given $F$ is at least $\mathsf H(U\mid F)$ minus (4). Subtract this mutual information in the second chain rule bound. In particular $\mathsf H(U\mid F)=O_q(M)$ by (3). The cited estimate (7) gives $\mathsf H(U\mid F)\ge\sigma\mathbb E\sum_i d_i-\epsilon M/2-o(M)$. Its independent comparison uses just the fixed finite direction list, exchangeability, the small entropy drop, the mass cutoff and this $O_q(M)$ upper bound. Taking the prefix cost below $\epsilon M/2$ gives the third line. This use of a variable total is also the [block argument for one target list](../2026-12-20/the-largest-mass-of-a-set-of-targets-for-a-sum-of-powers.md).

### Counting marked letters

Put

~~~math
                  u=\mathbb E\sum_i\frac{d_i}{mq},\qquad
                  v=\mathbb E\sum_i\nu_i\frac{d_i}{q}.
~~~

By data processing,

~~~math
               \ln m-\mathbb E\mathsf H(\nu)\ge D(v\Vert u).         \tag{6}
~~~

Indeed keep the same prefix law in both experiments. Sample a position using $\nu$ or uniformly, then output one with probability $d_i/q$.

At a fixed site all marked tuples lie in a rational subspace of dimension at most $d_i+1$ by taking the inverse image of the difference span. Projection to at most $d_i+1$ coordinates is injective there. For one alphabet there are therefore at most $a^{d_i+1}$ such tuples. Including the inactive tuple, the number is at most $1+\binom{L+1}{a}a^{d_i+1}$. The total omitted mass is at most $(L+1)^q\delta$. Encoding the omission flag, then allowing all tuples on the omitted mass, gives

~~~math
       \mathbb E\mathsf H(\pi)\le
          \mathbb E\mathsf H(\nu)+qv\ln a+O_L(1)+o_{\delta\to0}(1)
~~~

for fixed $q$. Also, for each site we can encode activity and the alphabet first, with a bounded cost, then use $q\ln a$ only on active sites. The probability of activity of this slot averaged over the prefix is $l/k$ by exchangeability. This gives the same bound with $l/k$ in place of $v$. In particular we can use $\min(v,l/k)$ without assuming that the marked directions only occur at certain sites.

Combine the last two lines of (5) by taking the better bound. Insert (3), use $\mathsf H(\nu)\le\ln m$, divide by $qM$ and use (6) in the first line of (5). Taking limits first in the input size, then in the errors for fixed $q$, then in $q$, gives some $u,v\in[0,1]$ with

~~~math
              R\ge\lambda D(v\Vert u),\qquad
              b\ge c(\alpha-v)_++(u-\tau)_+.                        \tag{7}
~~~

Indeed the charge $C/q$ and the terms $(R+O_L(k/M))/q$ disappear. Compactness and lower semicontinuity justify the passage to limit points.

In (7) necessarily $u\le\tau+b$. For $u\le\tau$ we have $v\ge\alpha-b/c>\tau$, so increasing $u$ to $\tau$ cannot increase the divergence. For $\tau\le u\le\tau+b$ the smallest allowed $v$ is $\alpha-(b+\tau-u)/c$. It exceeds $u$ at both endpoints by the strict bound on $b$, hence throughout by linearity. Decreasing $v$ to this value cannot increase the divergence either. This proves (2).

## Matching lower bounds on intervals

Use the first $m$ powers of a nontorsion unit of log measure $\sigma\to0$ and degree $d$ with $d\ln(6m)=o(M)$. For examples under the prime hypotheses use reductions at $m$-bit primes with $d(\ln m)^2=o(m)$ as well. The [cutoff proof](how-many-binary-sums-survive-a-prescribed-number-of-changes.md#when-the-bounds-are-attained) gives $\gamma=\sigma$ there and permits arbitrarily long reductions at each fixed unit. The [norm and embedding bounds](how-many-binary-sums-survive-a-prescribed-number-of-changes.md#when-the-bounds-are-attained) preserve equality of bounded digit sums there and bound the log count on the first $\lfloor um\rfloor$ sites by $uM+o(M)$ for every fixed digit bound. We can work throughout at the unit before reduction. Existence of a sequence of these units is conditional on failure of the uniform gap.

Use fixed alphabets $0,\ldots,a-1$. Let $B$ be their sumset on the first $\lfloor\tau m\rfloor$ sites, taking $`\{0\}`$ at $\tau=0$. Then

~~~math
                              \ln |B|=\tau M+o(M).
~~~

For the lower bound when $\tau>0$, take a random sample of $\sim\tau M/\ln a$ sites inside this prefix. The [largest fiber theorem (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) gives a sample with at least $\exp(\tau M-o(M))$ distinct sums. Set all other digits to zero.

Take $\tau<u<\tau+b$ and $\alpha-(b+\tau-u)/c<v<\alpha$. The probability of finding exactly $\lfloor vk\rfloor$ sampled sites among the first $\lfloor um\rfloor$ positions is

~~~math
                          \exp(-kD(v\Vert u)+o(M)).
~~~

This follows from the hypergeometric formula and Stirling's estimate since $k=o(m)$. Use these sites in $A$ and fill up to $l$ arbitrarily. The starting set and all contributions inside the prefix together use bounded digits there, even when the sites overlap. Therefore

~~~math
           D_0(B,A)\le (u-\tau)M+(l-\lfloor vk\rfloor)\ln a+o(M)
                            < b M .
~~~

Approximating any finite minimizer in (2) from this open range proves equality of the rates. The endpoint $u=0$ cannot be a finite minimizer since the required $v$ is strictly positive.

For typical samples take the earliest $l$ sites. When $c\le1$, the prefix of relative length $\tau$ contains $(\tau+o(1))k$ sampled sites in probability, giving a gain at most $c(\alpha-\tau)M+o(M)$ for $\alpha>\tau$. When $c>1$, the prefix of relative length $\alpha$ contains $(\alpha+o(1))k$ sites, so at most $o(k)$ more digits are needed and the gain is at most $(\alpha-\tau)M+o(M)$. For $\alpha\le\tau$ the gain is $o(M)$ by the first prefix. This proves sharpness of (1) and its alphabet extension.

### Why iteration alone does not give a linear exponent

On the same conditional examples, take the prefix starting set above and add binary sumsets from **any** sequence of masks in the full interval. If each site is used at most $r$ times, even with $r$ growing, the final sumset has log size at most

~~~math
                         M+O_a(d\ln((r+1)m)).
~~~

Indeed each output has a single digit vector with entries at most $r+a-1$, so the embedding count applies before reduction. For disjoint masks this is $M+o(M)$ regardless of how many rounds are used. Even $d\ln(r+1)=o(M)$ suffices. Thus (1) can be sharp while every such iteration stays at a sublinear scale. Whether these examples exist is exactly the unresolved issue.

## How much information is needed to choose a bad starting set

For a random starting set $B$ of the allowed size, the typical bound in (1) still holds if $\mathsf I(V;B)=O(M)$, with no restriction on the number of possible starting sets. The probability here is joint. The same holds for the min-entropy bound above with arbitrary alphabets.

Indeed suppose some fixed positive error occurs with joint probability at least $\eta>0$ on a subsequence. Given $V$, let $E_V$ be the set of starting sets for which such a failure occurs for some choice of sites and alphabets. For at least a fixed positive fraction of samples, both

~~~math
          \Pr(B\in E_V\mid V)\ge\eta/2,\qquad
               D(\mathcal L(B\mid V)\Vert\mathcal L(B))\le K M
~~~

hold for a fixed $K$. The first follows by averaging and the second by Markov's inequality for the divergence, choosing $K$ sufficiently large. Under the marginal law, $E_V$ then has mass at least $\exp(-2(KM+\ln2)/\eta)$ by binary data processing. Draw $\lceil\exp((2K/\eta+1)M)\rceil$ independent starting sets from the marginal law before sampling. For each of the indicated samples at least one draw witnesses failure with probability tending to one. Averaging gives a deterministic family contradicting the simultaneous bound.

## All dilations at once

In the prime setting suppose also that $\ln|\Sigma(I)|=O(M)$. Then (1) and (2) hold with **all** sets $tB+s$ for $B\in\mathcal F$, $t\ne0$ and arbitrary $s$, even if $\ln p/M$ tends to infinity.

Indeed all word sums lie in the sum $P$ of $L$ copies of $\Sigma(I)$, so $\ln|P|=O_L(M)$. If two distinct outputs are in a common translate of $-tB$, then $t$ is a ratio of a difference in $P$ to a nonzero difference in $B$. Over the original family this gives only $\exp(O(M))$ possibilities. Add the resulting dilates to the family and include $`\{0\}`$ for fibers using only one distinct output. Translations are already free in $N$. This proves the assertion by (2).

In particular on the long prime reductions above, an adversary can choose any arithmetic progression of length at most $\exp(\tau M)$ after seeing the sample, including its common difference. The same gain is guaranteed. All these estimates use $M=m\sigma$. They do not supply an absolute positive lower bound for the ordinary log count divided by $m$.
