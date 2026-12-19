# How often a product fits in a longer word at the original prime width

A Tauberian selection of widths gives a test on products at the **full bit length of the prime**. It allows a growing digit set, arbitrary translations in both factors, and an arbitrary affine image of the target. The probabilities below sample binary sums uniformly among their distinct values.

## The test in the prime field

For each sufficiently large $j$, let $n=2^j$. At primes of bit length exactly $n$ consider multipliers $x$ of order at least $n$. Minimize $|B|$ over these pairs, where

~~~math
 \begin{aligned}
    B&=\left\{\sum_{i=0}^{n-1} e_i x^i:e_i\in\{0,1\}\right\},
    & C&=B+x^n\cdot B,
    \\ S&=\ln|B|,\qquad \rho=S/n,
    & Q&=2S-\ln|C|.
 \end{aligned}
~~~

For an integer $L\ge1$, the additive sumset $LC$ consists of the sums on the first $2n$ powers with digits $0,\ldots,L$. For independent uniform $a,b\in B$ set

~~~math
       \Pi(L)=\max_{u,v,z,\lambda\in\mathbb F_p,\ \lambda\ne0}
       \Pr\big((a-u)(b-v)\in z+\lambda\cdot(LC)\big).
~~~

**Theorem.** If uniform exponential growth fails, then along an infinite sequence of $j$ we have $\rho\to0$ and, for **every** minimizing pair at each of these widths,

~~~math
 \begin{aligned}
        Q&\gg \max\left\{\frac{S}{j(\ln j)^2},
                         \frac{n(\ln j)^3}{j^4}\right\},
        \\ \ln\Pi(L)&\le
         -\frac{Q}{2}+
         O\left(Q\,\frac{\ln(2+T)+\ln L}{1+T}\right)
                              \qquad(T=\ln(1/\rho),\ L\ge1).
 \end{aligned}                                                        \tag{1}
~~~

All constants are absolute. In particular, for each fixed $0<\epsilon<1/2$ some absolute $\gamma=\gamma(\epsilon)>0$ gives

~~~math
         \boxed{\displaystyle
    \Pi(\lfloor\rho^{-\gamma}\rfloor)\le
                        \exp\big(-(1/2-\epsilon)Q\big)}               \tag{2}
~~~

eventually along this sequence. If $\ln L=o(T)$ the exponent in (1) is at most $-(1/2-o(1))Q$.

Thus to prove a positive uniform rate it would suffice to show, for one $\epsilon>0$ and **every** arbitrarily small fixed $\gamma>0$, that some arrangement catches more than the fraction in (2) at one minimizer per sufficiently large width with $\rho$ sufficiently small and $Q\ge S/(j(\ln j)^3)$. The threshold on $j$ and the rate cutoff may depend on $\gamma$. It also suffices to use the single alphabet size $L=\lfloor\exp(\sqrt T)\rfloor$. There is no need to count the number of representations of any value. A product of two binary words automatically fits with digits through $n$ by ordinary convolution. The smaller alphabet is the unproved part of this approach.

## Selecting a decrease with control of its entire future

For this proof write $s_i$ for the minimum log binary support divided by the width $2^i$ over nontorsion algebraic units. By the [ordinary comparison and degree bound](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths),

~~~math
         s_i\downarrow0,\qquad
         s_i\gg(\ln i/i)^3,\qquad
         d_i=s_i-s_{i+1}\ge0,\qquad \sum_{k\ge i}d_k=s_i
~~~

under the failure hypothesis. The [two-block estimate (2)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#two-blocks-suffice-for-the-loss-at-a-single-multiplier) implies $d_{i+1}\ge c_0 d_i$ for an absolute $0<c_0<1$ at all large indices.

There are infinitely many $i$ satisfying all three conditions

~~~math
 \boxed{\displaystyle
   d_i\ge l_i=\max\left\{\frac{s_i}{i(\ln i)^2},
                        c_1\frac{(\ln i)^3}{i^4}\right\},
   \qquad i d_i\le1,\qquad
   d_{i+t}\le t d_i\quad(t=1,2,\ldots) .}                            \tag{3}
~~~

First, for sufficiently small fixed $c_1>0$ the sum of $l_k$ over $k\ge i$ is at most $s_i/2$ for all large $i$. Indeed the first term contributes $O(s_i/\ln i)$ by monotonicity and the second contributes $O(c_1(\ln i/i)^3)$. Thus infinitely many $d_i\ge l_i$.

Suppose (3) fails from some point on. Start at any sufficiently late $i$ with $d_i\ge l_i$. If $i d_i>1$ move forward one index. The new decrease is at least $c_0 d_i>c_0/i$, hence exceeds the new threshold. Otherwise jump to an $i+t$ with $d_{i+t}>t d_i$. This also preserves the first condition since $l_i$ decreases. There must eventually be a step of the first kind, since successive jumps of the second kind alone would keep the decreases bounded away from zero.

After that first unit step, every visited index satisfies $i d_i\ge c_0$. In either type of step the decrease at the endpoint obeys

~~~math
                 d_{i+t}\ge c_0 t/i\ge c_0\ln((i+t)/i).
~~~

For a step of the first kind use $t=1$ and $i d_i>1$. Summing over the distinct endpoints contradicts convergence of $\sum_i d_i$ by telescoping the logarithms. This proves (3). Only the first two comparisons to the future will be needed here.

## Using the actual bit length

Take $j=i+1$ at the indices in (3). For any fixed $A$,

~~~math
            j(s_j-s_{j+A})\ll_A 1 .
~~~

In particular these bands are eventually outside the exceptional set of [the original prime width theorem (1)](the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments), since $s_j^{1/3}/\ln(1/s_j)\to0$. Thus $\rho=s_j$ at the prime minimum. Moreover **every** minimizing multiplier has a lift to a minimizing unit $\alpha$ with the same binary partition through width $4n$. To see the extra width, use [the degree bound (10)](the-original-prime-width-at-almost-every-dyadic-scale.md#a-modular-improvement-must-be-small) on that lift with the fixed $A$ there. It gives

~~~math
      [\mathbb Q(\alpha):\mathbb Q]\ln(4n)
               \ll n j(s_j-s_{j+A})s_j^{1/3}/\ln(1/s_j)=o(n).
~~~

The log measure of $\alpha$ is at most $s_j$. Hence every nonzero difference of binary readings through width $4n$ has absolute norm bounded by $(4n)^{[\mathbb Q(\alpha):\mathbb Q]}\exp(4ns_j)<p$, as needed.

Let $L_m$ denote the native binary log count at $\alpha$ at width $m$. Then the [two-block estimate (2)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) gives the first line below, and comparison at $4n$ gives the second,

~~~math
 \begin{aligned}
   Q&=2S-L_{2n}\gg n d_i,
   \\ Q'&=2L_{2n}-L_{4n}
          \le4n(s_j-s_{j+2})
          \le12n d_i\ll Q .
 \end{aligned}                                                        \tag{4}
~~~

Here we used $L_{2n}\le2S$ and (3). This proves the lower bound for $Q$ in (1). The control of the *next* loss is what permits extra digits in the target.

## From cardinalities to the probability

The native rate at $2n$ is between $\rho/2$ and $\rho$. Apply the [digit estimate (2)](all-ideals-at-a-single-slow-binary-word.md#statement) at $2n$ with the unit ideal, for which the quotient is trivial. Reducing the enlarged alphabet can only decrease cardinality. By (4),

~~~math
           \ln |LC|\le 2S-Q+
               O\left(Q\,\frac{\ln(2+T)+\ln L}{1+T}\right).
~~~

The [translated square estimate (1)](products-of-two-ordinary-binary-sums-at-every-prime.md#the-quantitative-estimates) bounds the number of quadruples giving equal nonzero products $(a-u)(b-v)=(a'-u)(b'-v)$ by

~~~math
              \exp\left(2S+O\left(Q\frac{\ln(2+T)}{1+T}
                                          +\ln(2+S)\right)\right).
~~~

The height condition there holds since $f\ll Q/T\le S/T=o(\ln p)$. At most $2\exp S$ input pairs have product zero, so the same bound holds including zero. Also $\ln(2+S)\ll j$ is absorbed by the other error using (1)'s first line and $T=O(\ln j)$.

Cauchy–Schwarz bounds the square of the number of input pairs caught by any affine copy of $LC$ by $|LC|$ times this quadruple count. Divide by $\exp(4S)$ and take logarithms to prove (1). For (2), choose $\gamma$ small enough that the $\ln L$ contribution is at most $\epsilon Q/2$ and then take $j$ sufficiently large.

The test uses just the original prime field. The selection proof explains why it suffices to obtain the opposite probability bound when $Q$ exceeds the indicated threshold. Establishing that lower bound remains open.
