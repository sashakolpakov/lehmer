# One successful stride from a whole interval

Keep the word length fixed and restrict the exponents to multiples of $D$. How much can this reduce the number of occurrences changed by resampling at a fixed sum? We give two sufficient inequalities for uniform exponential growth. In each one **a single successful stride**, chosen after seeing the input, suffices. Under failure of growth the entire interval fails on the same input.

## The finite experiment

Let $p$ be an $n$-bit prime, $`y\in\mathbb F_p^\times`$ and $m$ a positive integer. Use natural logarithms and put

~~~math
    Y(m,y;k)=\left\{\sum_{i=0}^{m-1}a_i y^i:0\le a_i\le k,
                                      a_i\in\mathbb Z\right\},
    \qquad \sigma=\frac{\ln |Y(m,y;1)|}{m}.
~~~

Draw a uniform ordered word of length $j$ on the first $m$ powers starting at one, allowing repetitions. Given its sum, independently resample uniformly among words of length $j$ with that sum. Cancel common occurrences with multiplicity and let $R(m,y;j)$ be the expected fraction of the original word left over. Set

~~~math
     m_D=\lceil m/D\rceil,\qquad
     R_D=R(m_D,y^D;j),\qquad R=R_1.
~~~

This is the [parity experiment](one-parity-deletion-at-the-same-word-length.md#a-single-finite-comparison) with a choice of stride. Uniform exponential growth means that the binary subset sums of the first $n$ powers have cardinality at least $e^{c n}$ for some absolute $c>0$, at every sufficiently large $n$-bit prime and every multiplier of order at least $n$. For each test below we may restrict to inputs satisfying, for **every** integer $D$ in its interval,

~~~math
   \begin{aligned}
          m_D&\ge n/(\ln n)^4,\qquad
                 \mathop{\mathrm{ord}}_p(y^D)>p^{1/4},
   \\ \ln|Y(m,y;m)|-\ln|Y(m_D,y^D;1)|&\le(\ln m)^2 .
   \end{aligned}                                                       \tag{1}
~~~

Thus the loss in log support is small even when the original list allows digits through $m$.

## A direct test starting with the whole list

Take $m=n$, $`\mathop{\mathrm{ord}}_p(y)>p^{1/3}`$, $a=\ln(1/\sigma)$, and

~~~math
         j=\left\lceil 4n\sigma/a\right\rceil .
~~~

Fix $`0<\epsilon<1`$ and $`0<\gamma<(1-\epsilon)/2`$. It would suffice to prove, at all sufficiently large $n,a$ satisfying (1) and $R\ge2/3$,

~~~math
     \boxed{\displaystyle
        \max_{1/(\sigma a^\epsilon)\le D\le 1/(\sigma a^{\epsilon/2})}
                       R_D\ \ge\ \exp(-a^\gamma).}                    \tag{2}
~~~

For example take $\epsilon=1/3$ and $\gamma=1/4$. Under failure of growth we construct inputs with $n,a\to\infty$, $R\ge3/4-o(1)$ and a simultaneous upper bound $\exp(-c a^{(1-\epsilon)/2})$ throughout the interval for an absolute $c>0$. This test takes one step.

## A test using shorter strides

There is also a comparison in which even the largest allowed stride is at most the inverse square root of the support rate. Take $n/(\ln n)^4\le m\le n$, $`\mathop{\mathrm{ord}}_p(y)>p^{1/4}`$, $`1\le j<m`$ and

~~~math
       t=j/m,\qquad b=\ln(1/t),\qquad u=\sigma/t.
~~~

Assume (1) together with

~~~math
        tb/5\le\sigma\le \exp(-3b^{2/3}),\qquad
        R\ge \exp(-\sqrt u).
~~~

The second sufficient inequality, at all sufficiently large $n,b$, is

~~~math
      \boxed{\displaystyle
          \max_{\exp(b^{2/3})\le D\le \sigma^{-1/2}}
                         R_D\ \ge\ e^{-b^{1/8}}R .}                  \tag{3}
~~~

The interval contains integers by the upper bound on $\sigma$. Both (2) and (3) are open. The proofs of their sufficiency use the same family of powers, and each works independently of the other.

## Powers with uniform control at many strides

Suppose that uniform exponential growth fails. Choose [strict degree records](one-parity-deletion-at-the-same-word-length.md#choosing-powers-with-no-degree-loss) $\alpha$ with $`H_0=\ln M(\alpha)\to0`$. All their positive powers have the same degree $d$ and their log measures scale by the exponent. Set $`L_0=\ln(1/H_0)`$, $`K_*=\lfloor\sqrt{L_0}\rfloor`$ and use the [single power exclusion](a-single-power-removes-all-short-signed-relations.md#descent-through-prime-powers) to form $`\beta=\alpha^{M_{K_*}}`$. Then

~~~math
         H=\ln M(\beta)=M_{K_*}H_0,\qquad
         L=\ln(1/H)=L_0-O(\sqrt{L_0})\sim L_0 .
~~~

No nonzero integer polynomial of coefficient one-norm at most $`K_*`$ vanishes at any $\beta^q$, $q\ge1$. Indeed substituting $T^q$ preserves the cost.

Take [arbitrarily large reducing primes](../2026-12-21/the-degree-and-measure-forced-by-one-large-sampling-probability.md#reductions-with-growing-degree) with $x$ the reduction of $\beta$ of order above $p^{1/3}$. Choose the bit lengths so that $d\le\sqrt{\ln n}$ and $H^{-1}\le(\ln n)^3$. For each $1\le q\le H^{-1}$ write

~~~math
       w_q=\lceil n/q\rceil,\quad h_q=qH,\quad
       \sigma_q=w_q^{-1}\ln|Y(w_q,x^q;1)|,\quad
       F_q(j)=R(w_q,x^q;j).
~~~

The order at $x^q$ exceeds $p^{1/4}$ for large $n$ and $`w_q\ge n/(\ln n)^3`$. Digits through $`w_q`$ give exactly the same equality partition at $\beta^q$ and at $x^q$. Indeed $`q(w_q-1)<n`$ and a nonzero difference has log absolute norm at most $`nH+2d\ln n<\ln p`$.

Uniformly on any range with $`\max h_q=o(1)`$ we have

~~~math
      nH\le\ln|Y(w_q,x^q;1)|
         \le\ln|Y(w_q,x^q;w_q)|\le nH+O(d\ln n).                    \tag{4}
~~~

For the upper bound count embedding boxes as in [the support comparison](one-parity-deletion-at-the-same-word-length.md#how-little-support-can-be-lost), using maximum exponent below $n$. Thus the binary log support per site is uniformly small. The same comparison at the unit $\beta^q$ gives the lower bound $`w_q h_q\ge nH`$. In particular $`\sigma_q\sim h_q`$. For a step from $q$ to $qD$ the new width is exactly $`\lceil w_q/D\rceil`$. When both log measures are uniformly small, (4) gives the support loss in (1) since $`d\ln n=o((\ln w_q)^2)`$.

Use a common integer length $j\sim4nH/L$ at all strides. Write $`t_q=j/w_q`$ and $`b_q=\ln(1/t_q)`$. Then

~~~math
       t_q\sim 4h_q/L,\qquad
       b_q=\ln L-\ln h_q-\ln4+o(1),\qquad
       \sigma_q/t_q\sim L/4 .                                      \tag{5}
~~~

Here the last relation uses (4). At the full list the [counting lower bound](how-much-of-one-coordinate-can-zero-relations-capture.md#a-positive-lower-bound-for-the-same-experiment) gives $`F_1(j)\ge1-\sigma_1/(t_1b_1)-o(1)=3/4-o(1)`$.

## The estimate at the other end

For any $q$ with $`h_q=o(1)`$ and $`\sqrt{h_q L}/\ln L\to\infty`$, we claim

~~~math
                      F_q(j)\le \exp(-c\sqrt{h_q L}) .              \tag{6}
~~~

This holds uniformly if the two conditions hold uniformly. For an integer vector $v$ of count differences of the two words, the positive counts must be present in one word and the negative counts in the other. For a prescribed multiset of size $s$ the expected number of selections from either word is at most $`t_q^s`$ by the multinomial factorial moments. Hence the probability of this exact $v$ is at most $`t_q^{\|v\|_1/2}`$, using the uniform marginal of just the first word and equality of lengths.

The two words give the same sum at $\beta^q$ by the transfer above, since $`j\le w_q`$. Write $W$ for the generating function of integer returns on these powers, with weight $z$ per unit of coefficient one-norm. Jensen gives

~~~math
            j F_q(j)=\tfrac12\mathbb E\|v\|_1
             \le \ln\mathbb E e^{\|v\|_1/2}
             \le \ln W(\sqrt{e t_q}).
~~~

Apply the [linear dependence on the excluded cost in the contour bound](merging-several-neighbors-at-once-in-the-return-polynomial.md) with $`K=\lfloor c_1\sqrt{h_q L}\rfloor`$. This tends to infinity and is at most $`K_*`$. By (5), $`K\sqrt{e t_q}/h_q\le (2\sqrt e+o(1))c_1`$. Taking $`c_1`$ sufficiently small gives

~~~math
             \ln W(\sqrt{e t_q})\ll w_q\sqrt{t_q}\,2^{-K}.
~~~

Since $`\ln(1/t_q)=O(\ln L)=o(K)`$ in this range, division by $j$ gives (6).

## Failure of the direct comparison

Use $y=x$ and $m=n$ in (2). We have $`\sigma=\sigma_1\sim H`$ and $a=L+o(1)$, so its prescribed $j$ satisfies (5). At every stride $D$ in (2),

~~~math
        (1+o(1)) L^{-\epsilon}
             \le h_D\le (1+o(1)) L^{-\epsilon/2}.
~~~

In particular $D\le H^{-1}$ eventually and (1) holds simultaneously. Equation (6) applies throughout this interval and gives $`R_D\le\exp(-c a^{(1-\epsilon)/2})`$. This proves the claimed failure of (2).

In fact (2) may allow a **choice of the word length as well**. Replace its prescribed length by any integer in $`[4n\sigma/a,8n\sigma/a]`$, using the same length for the two experiments. We may require $R\ge2/3$ for every such length. On the constructed inputs the counting lower bound gives $`R\ge3/4-o(1)`$ uniformly on the interval. In (5) the leading constant $4$ in the expression for $`t_q`$ becomes a parameter in $[4,8]$, up to a relative error tending to zero. The proof of (6) works uniformly by reducing $`c_1`$ once. Thus every pair of a length and a stride fails simultaneously.

## Why one successful choice at each stage suffices

There is a stronger form of (3). Allow **all** strides $2\le D\le \sigma^{-1/2}$, imposing (1) throughout this larger interval. Keep the other hypotheses for (3). It suffices to find one stride satisfying

~~~math
              \boxed{\displaystyle R_D\ge D^{-b^{-13/24}} R.}       \tag{7}
~~~

Indeed, on the interval of (3) the factor in (7) is at most $e^{-b^{1/8}}$. Thus (3) would give (7). For $D=2$ the allowed relative loss in (7) is of order $b^{-13/24}$.

Choose $j=\lceil 4nH/L\rceil$, start at $q=1$ and at each step take the current list $`m=w_q`$, $y=x^q$. Stop when

~~~math
                     \sigma_q>\exp(-3b_q^{2/3}).                    \tag{8}
~~~

Initially (8) is false. Before stopping, a choice of $D$ in (7) replaces $q$ by $qD$ and leaves $j$ unchanged. Let us verify the hypotheses on any path of these choices.

For $q\le H^{-1}$ we always have $`b_q\ge \ln L-O(1)`$. The current $`h_q`$ is small initially. At every subsequent step with current $`h_q=o(1)`$, (4) gives $`h_q\le \sigma_q`$ and so

~~~math
       h_{qD}\le\sqrt{h_q}\le \exp(-3 b_q^{2/3}/2).
~~~

This keeps all measures uniformly small, including at any proposed next step and at the stopping point. More explicitly, induction keeps them at most $\exp(-(\ln L)^{2/3})$ for large $L$, a range where (4) holds uniformly. This verifies (1) for every competing stride. Also $`b_q\le L+\ln L+O(1)`$, so $`t_q b_q/5\le\sigma_q`$ by (5).

For every step $`\ln D\le 2(b_q-b_{qD})`$ once $L$ is large. In fact $`b_q-b_{qD}=\ln(w_q/w_{qD})=\ln D+o(1)`$ uniformly and $D\ge2$. Along any path where (7) has held so far the total logarithmic loss is bounded above by

~~~math
       \sum_{\rm steps}\frac{\ln D}{b_q^{13/24}}
         \le 2\int_0^{b_1} z^{-13/24}\,dz
         =O(L^{11/24}).
~~~

Thus $`F_q(j)\ge\exp(-O(L^{11/24}))`$ by the initial lower bound. As $`\sigma_q/t_q\sim L/4`$, this verifies the remaining condition $R\ge\exp(-\sqrt u)$ all along the path.

If a successful stride were always available, the path would reach (8) since $q$ at least doubles at each step and stays at most $H^{-1}$. At that point (5) gives

~~~math
         \ln L-O(1)\le b_q\le \ln L+3 b_q^{2/3}+O(1).
~~~

Hence $`b_q\sim\ln L`$, $`h_q\ge\exp(-O((\ln L)^{2/3}))=L^{-o(1)}`$, and (6) gives

~~~math
                        F_q(j)\le\exp(-L^{1/2-o(1)}).
~~~

This contradicts the path lower bound. Consequently some input before stopping has **no successful stride** in (7). In particular it fails (3) throughout its interval. The argument permits arbitrary dependence of the proposed stride on the input. The unresolved part is to prove a lower bound such as (2), (3) or (7) for even one of the permitted choices.
