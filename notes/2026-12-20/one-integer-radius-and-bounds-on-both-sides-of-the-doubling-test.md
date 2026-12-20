# One integer radius and bounds on both sides of the doubling test

Use the [energy polynomial and its two tests](a-circle-of-zeros-from-two-values-of-the-energy-polynomial.md#two-tests-in-the-prime-cycle). We give a single choice of the integer $j$ from the number of distinct ordinary sums. We also prove the doubling bound above and below a range of radii, and a finite correction inside the remaining range.

## One radius per input

At an odd prime $p$ write $n=\lceil\log_2 p\rceil$ and take $x$ of order at least $n$. Let $S$ be the natural log of the number of distinct subset sums of the first $n$ powers. Use

~~~math
           b=\lceil S/\ln2\rceil,\qquad
           j=\lceil 3b/16\rceil,\qquad r=j/n.
~~~

Thus $b$ is the least number of bits sufficient to distinguish the sums. The polynomial $Z(z)=\sum_l E_l z^{2l}$ counts ordered equalities of two pairs of successful $l$-sets as defined in the linked test. Include the empty equality. Let $N(r)$ count its zeros in the closed disk with multiplicity.

**Theorem.** If uniform growth fails, along one sequence with $j/n\to0$ we have

~~~math
       \boxed{\displaystyle
        \frac1j\log_2\frac{Z(2r)}{Z(r)}\longrightarrow\frac{32}3,
               \qquad \frac{N(r)}j\longrightarrow\frac{32}3 .}       \tag{1}
~~~

Thus either $Z(2r)\le 1024^j Z(r)$ or $N(r)\le10j$ would suffice, even allowing the choice between the two separately at each input. Require this only at the single $j$ above whenever $j/n$ is sufficiently small and $p$ sufficiently large. Conversely uniform growth makes that range empty for a sufficiently small fixed cutoff. The estimate at this radius is open.

Indeed use the long prime reductions in the [summation formula (5)](a-circle-of-zeros-from-two-values-of-the-energy-polynomial.md#summing-the-individual-layers), with $S\sim M=nH$, $T_0=2M/\ln2$ and $r_0=T_0/(4en)$. Since $j/T_0\to3/32$,

~~~math
              r/r_0\longrightarrow 3e/8,\qquad
              1<3e/8<3e/4\lt e .
~~~

Both evaluation points lie strictly inside the linear part in log radius. The log ratio is $T_0\ln2+o(T_0)$ and the [finite converse (6)](a-circle-of-zeros-from-two-values-of-the-energy-polynomial.md#a-finite-converse-from-two-positive-values) at $r_0$ gives $N(r)\sim T_0$ by monotonicity. This proves (1).

A second choice uses only the number of pairs of binary words that agree in size and sum. For two independent uniform binary words let $P$ be this probability and put $B=-\ln P$. We may replace $S$ by $B$ in the definition of $b$, since [both are asymptotic](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half) to $M$ on these reductions.

## A bound at every prime above a threshold

Now let $j$ be any positive integer with $j\to\infty$ and $r=j/n\to0$. We prove

~~~math
       \boxed{\displaystyle
         \frac1j\log_2\frac{Z(2r)}{Z(r)}
              \le \frac4{\ln2}
                    \left(1+\frac{\min(S,B)}j\right)
                    +O\left(r+\frac{\ln(1+j)}j\right).}              \tag{2}
~~~

In particular the bound with constant $10$ holds eventually for $j\ge(7/5)\min(S,B)$, since $4(1+5/7)/\ln2<9.90$. The proof applies to any list of residues.

Write $g_l$ for the number of successful $l$-sets, with $g_0=1$, $g_l=0$ for odd $l$, and put $G(t)=\sum_l g_l t^l$. Take two independent binary words with bit probability $q\le1/2$ where $2q(1-q)=2r/(1+2r)$. The support of their difference has independent retention probability $2r/(1+2r)$. If size and sum agree, the support is successful. Thus

~~~math
          G(2r)\ge (1+2r)^n
                \Pr_q(\text{size and sum agree}).                   \tag{3}
~~~

The probability is at least $e^{-B}$. In the Fourier integral for equality in the product of the prime cycle and the integers, the factor at site $i$ is $1-2q(1-q)(1-\cos\theta_i)$, where $\theta_i$ is the phase of the character evaluated at $(x^i,1)$. Each factor is nonnegative and minimized at $q=1/2$. Also $nq\le2j$ so a word has size at most $4j$ with probability at least $1/2$. The number of possible readings in that range is at most $(4j+1)e^S$. Cauchy–Schwarz gives probability at least $e^{-S}/(4(4j+1))$.

There are at most $D_l=\binom{n+2l-1}{2l}$ possible sums of two indicator vectors of $l$-sets, allowing all nonnegative coordinates with the right total. Hence $g_l^4\le E_l D_l$. By Hölder,

~~~math
 \begin{aligned}
     G(2r)^4
        &\le Z(r)
          \left(\sum_{l=0}^n (D_l(4r)^{2l})^{1/3}\right)^3
       \\ &\le Z(r)(1-e^{-1/(2j)})^{-2}
                           (1-4re^{1/(2j)})^{-n}.
 \end{aligned}
~~~

For the second line insert $e^{l/j}$ inside the cube root and apply Hölder again. Sum the geometric series for the compensating weights, then bound the remaining sum by the full binomial series. We take $r$ sufficiently small. Using (3) yields

~~~math
            \ln Z(r)\ge 4j-4\min(S,B)-O(jr+\ln(1+j)).
~~~

Together with $\ln Z(2r)\le8j$ this proves (2).

## The lower range

For powers of the multiplier let $\gamma$ be the [local unit cutoff](a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md#an-estimate-at-every-prime). Along any sequence as in (2) with $j\le(2/9)n\gamma$, take $\sigma=9j/(2n)\le\gamma$ in the [all-prime upper bound following (5)](a-circle-of-zeros-from-two-values-of-the-energy-polynomial.md#summing-the-individual-layers). The ratio of $2r$ to the reference radius $\sigma/(2e\ln2)$ is $8e\ln2/9$, strictly between one and $e$. Thus

~~~math
     \limsup \frac1j\log_2\frac{Z(2r)}{Z(r)}
          \le\frac9{(\ln2)^2}\ln\left(\frac{8e\ln2}{9}\right)
             <9.67.                                                  \tag{4}
~~~

Here we used $Z(r)\ge1$. Therefore when testing arbitrary sparse radii, the only range still needed for constant $10$ is

~~~math
               (2/9)n\gamma\lt j<(7/5)\min(S,B).
~~~

The single radius in (1) can be used instead.

## The finite saving inside the range

Set $s=er\le1/4$ and $P_s=1+4s+s^2$. For $ns\ge1$ we have

~~~math
   \boxed{\displaystyle
       \log_2\frac{Z(2r)}{Z(r)}
          \le n\ln P_s-\ln Z(r)-\ln(ns)+O(1).}                       \tag{5}
~~~

Moreover, at any zero $r e^{\mathrm i\theta}$ with $0<|\theta|\le\pi$,

~~~math
   \boxed{\displaystyle
       \frac{\pi}{|\theta|}
        \le n\ln P_s-\ln Z(r)-\tfrac32\ln(ns)+O(1).}                  \tag{6}
~~~

Here $n\ln P_s=4enr-7e^2nr^2+O(nr^3)$. The gain from the quadratic term and the log correction alone is sublinear in $j$ in the sparse limit.

To count the unrestricted quadruples, drop success and first allow the four sizes to differ. Each coordinate is absent, single or doubled with respective weights $1,4s,s^2$. Divide by $P_s$ and take the product law. Given the types with $k$ single sites, the probability of all four sizes being equal is zero for odd $k$, and otherwise

~~~math
                       \binom{k}{k/2}^2/4^k\ll1/(k+1).
~~~

Indeed the single sites must split equally for each of the two independent pairs. Since $k$ is binomial with mean $4ns/P_s$, averaging gives $Z(s)\ll P_s^n/(ns)$. By convexity of $\ln Z(e^t)$,

~~~math
                 \log_2(Z(2r)/Z(r))\le\ln Z(er)-\ln Z(r),
~~~

which yields (5).

The sum of coordinate types scored as $0,1,2$ has maximum atom $O((ns)^{-1/2})$. In fact the squared modulus of one characteristic function at $t$ is at most $1-(8s/P_s^2)(1-\cos t)$ from the absent and single terms alone. Take the product and integrate the resulting Gaussian bound on $[-\pi,\pi]$. For $k$ at least half its mean, the extra equal-size condition costs a factor $O(1/(ns))$ given the types, and for smaller $k$ use the exponentially small binomial tail. Hence

~~~math
                         E_l s^{2l}\ll P_s^n(ns)^{-3/2}.
~~~

Let $X$ be the degree with law $\Pr(X=2l)=E_l r^{2l}/Z(r)$. Put $w=n\ln P_s-\ln Z(r)-(3/2)\ln(ns)+C$ for an absolute constant large enough that $\Pr(X=a)\le e^{w-a}$ at every degree and $w\ge0$. The latter follows by increasing the constant since the probabilities sum to one. Then $\mathbb E(X-w)_+=O(1)$. At a zero, $\mathbb E e^{\mathrm i\theta X}=0$. If $|\theta|w\le\pi$, rotating by $-\theta w/2$ and taking real parts gives

~~~math
             0\ge\cos(|\theta|w/2)-|\theta|\mathbb E(X-w)_+ .
~~~

Use $\cos(u/2)\ge1-u/\pi$ for $0\le u\le\pi$. This proves (6), which also holds directly for $|\theta|w>\pi$. The excluded angle here is of order $1/j$ near (1). The sector test following the finite converse would require a saving on a fixed positive angle.
