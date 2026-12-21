# Occupancy of every interval at the two return lengths

## The two conditional laws

Use the [finite balancing estimate](a-finite-lower-bound-for-the-shorter-return-by-balancing-many-blocks.md) at a prime $p$ and nonzero multiplier $x$. Write $R_j(m)$ for the probability that two independent ordered lists of $j$ uniform indices in $[0,m)$ have equal sums of the corresponding powers of $x$, with replacement. Take $R_0(m)=1$. For a positive integer $k$ suppose $q=4k/n$ is sufficiently small and $R_{4k}(n)\ge e^{-4k}$. Let $K$ be the maximum, over cuts in $[0,n]$, of the number of possible signed prefix readings among all returning pairs at length $4k$. Take

~~~math
 B(z)=\ln\sum_{l\ge0}\frac{(z/2)^{2l}}{(l!)^2},\qquad
 \tau-B(\tau)=q,\qquad u=\tau/2,\qquad \gamma=B'(\tau).
~~~

In particular $\tau=q+O(q^2)$ and $\gamma=O(q)$. Our error parameter is

~~~math
 A=\ln(2nK)+
    \left[\ln((2e)^{2k}R_k(n))-
             n\left(B(\tau)+\frac q2\ln(q/\tau)\right)\right]_+ .    \tag{1}
~~~

Thus only the excess over the [quadratic and cubic lower bound](a-finite-lower-bound-for-the-shorter-return-by-balancing-many-blocks.md#a-bound-at-the-original-prime) enters, using the full expression before expansion.

Let $\Pr_j$ denote the law of the two lists on $[0,n)$ conditioned to return at length $j$. For any interval $I$ of length $m$, let $a(I),b(I)$ count the draws there in the first and second list respectively. The following bounds have absolute constants.

**Long lists.** For every $v>0$,

~~~math
   \Pr_{4k}\left(\max\{|a(I)-qm|,|b(I)-qm|\}\ge v\right)
               \le \exp\left(C A-c\frac{v^2}{qm+v}\right).           \tag{2}
~~~

In particular for $r\ge0$ with probability at least $1-e^{-r}$ both deviations are $O(\sqrt{qm(A+r)}+A+r)$ simultaneously on **all** intervals.

**Short lists.** Partition the positions into $l$ consecutive nonempty intervals of lengths $m_i$. For any integers $j_i$ with $\sum_i j_i=k$ impose

~~~math
                       m_i u\gamma\le j_i\le m_i u .
~~~

The probability under $\Pr_k$ of **both** lists having exactly $j_i$ draws in each interval is at least $e^{-C l A}$. This remains true if the sums are also required to agree separately on each interval.

**Omitted intervals.** If $U$ is a union of $l\ge1$ intervals with $|U|\le n/2$, the short lists satisfy

~~~math
        \ln\Pr_k(\text{neither list visits }U)
                      =-|U| B(\tau)+O(l A).
~~~

Here $B(\tau)=q^2/4+q^3/8+O(q^4)$. In particular omitting a prescribed half of the word at one end costs $2k^2/n+4k^3/n^2+O(k^4/n^3+A)$ in the negative logarithm when $n$ is even.

Thus when $A=o(k)$, an imbalance of a fixed positive fraction of $k$ at the long length is exponentially unlikely. At the short length every specified balanced profile in the displayed range costs only $o(k)$ in the logarithm whenever $l A=o(k)$. The lower occupancy endpoint is of order $m_i q^2$.

## A coefficient estimate at every width

For $t\ge0$, $\lambda>0$ write

~~~math
 D_{+}(t;\lambda)=
  \begin{cases}
       0 & t\le\lambda,
       \\ t\ln(t/\lambda)-t+\lambda & t>\lambda .
  \end{cases}
 \qquad
 Z_j(m)=e^{-mB(\tau)}\frac{(mu)^{2j}}{(j!)^2}R_j(m).
~~~

Here $mu$ means $m$ times $u$. For $1\le m\le n$ and $0\le j\le4k$ we have

~~~math
   \ln Z_j(m)\le -D_{+}(2j;m\tau)+O(A),                                \tag{3}
~~~

with the matching lower bound whenever $mu\gamma\le j\le qm$. First, by Stirling and (1), $\ln Z_k(n)\le O(A)$. The [balancing comparison (2)](a-finite-lower-bound-for-the-shorter-return-by-balancing-many-blocks.md#a-comparison-at-an-arbitrary-shorter-width) gives

~~~math
                 \ln R_j(m)\ge -qm-O(\ln(2nK))\qquad (j\le qm).      \tag{4}
~~~

For $j\ge mu$ this proves the stated lower bound through $j=qm$, by Stirling and $q+B(\tau)=\tau$.

### Filling below the transition

Suppose $mu\gamma\le j\le mu$. Choose

~~~math
                  h=\left\lfloor\frac{j-mu\gamma}{u(1-\gamma)}
                                  \right\rfloor .
~~~

Then $0\le h\le m$ and $0\le j-hu-(m-h)u\gamma<u$. Let $P,Q$ be independent Poisson variables of mean $hu$ and $S$ an independent sum of $m-h$ independent variables with probabilities $e^{-B(\tau)}u^{2v}/(v!)^2$ at $v\ge0$. We have $\mathbb E S=(m-h)u\gamma$ and $`\mathop{\mathrm{Var}}S\ll m u^2`$. Use returns on the first $h$ sites and identical multiplicities on the others. The [factorial decomposition](a-finite-lower-bound-for-the-shorter-return-by-balancing-many-blocks.md#filling-the-remaining-positions) gives for each integer $0\le j'\le j$

~~~math
 Z_j(m)\ge e^{qh}R_{j'}(h)\Pr(P=Q=j')\Pr(S=j-j').                    \tag{5}
~~~

For $h=0$ use only $j'=0$ and interpret its return probability as one.

Choose $s_0$ nearest to $\mathbb E S$, so $0\le s_0\le j$. Then $\Pr(S=s_0)\ge(2n)^{-C}$. To see this, the mass function is log concave with interval support, since this holds for each summand and is preserved by convolution. Indeed the matrix of translates with entries $p_{i-j}$ has nonnegative ordered two-by-two minors by the ratio criterion, and matrix multiplication preserves this by Cauchy–Binet. For these one-sided sequences the sums for each entry are finite. The deterministic case is immediate. Both events $S\le s_0$ and $S\ge s_0$ have probability at least $c/(1+n^2)$ by Cauchy–Schwarz applied respectively to the positive parts of $s_0+1-S$ and $S-s_0+1$, whose means are at least $1/2$ and second moments $O(1+n^2)$. Truncating at $C'(1+n)^3$ loses less than half this lower bound by the second moment estimate for $S$. Thus some atom on each side, allowing equality, has mass at least $(2n)^{-C}$. Use log concavity between them.

Set $j'=j-s_0$. We have $|j'-hu|\le 1/2+u$. For $h=0$ this forces $j'=0$. Otherwise $hu\ge u\gg1/n$, so Stirling gives $\Pr(P=Q=j')\ge (2n)^{-C}$, also when the mean is below one. For $j'\ge2$ we have $j'\le qh$ since $q/u\to2$ and $j'/(hu)\le j'/(j'-1/2-u)$. Apply (4) there. For $j'=1$ use $R_1(h)\ge1/h$. In every case (5) gives $\ln Z_j(m)\ge-O(\ln(2nK))$.

### Upper bounds by embedding and balancing

For $m\le n/4$ and $0\le j\le mu$, concatenation gives

~~~math
                    Z_j(m)Z_{k-j}(n-m)\le Z_k(n).
~~~

The second factor lies in the range just proved, since $(n-m)u\gamma\le k-j\le(n-m)u$ for small $q$. Hence $\ln Z_j(m)\le O(A)$.

For $m>n/4$ and $j\le mu$, take $h=\lfloor m/4\rfloor$, $j'=\lfloor jh/m\rfloor$. The balancing comparison gives

~~~math
                \ln R_{j'}(h)\ge (h/m)\ln R_j(m)-O(\ln(2nK)).
~~~

Indeed its proof works with any initial list length $j$ in place of $4k$ by replacing the total number of steps by $2jh$ and requiring $j'\le jh/m$. Each returning pair extends to the original width and length by zero padding and adding identical draws to both lists, so its prefix count is at most $K$. The case $j'=0$ is automatic. Since $m/h$ is bounded, Stirling gives $\ln Z_j(m)\le (m/h)\ln Z_{j'}(h)+O(\ln(2nK))$. Rounding costs $O(\ln(2n))$ because the main factorial term $2y(1+\ln(hu/y))$ changes by at most that much over a unit interval, with value zero at zero. This proves the upper estimate for $j\le mu$.

At $j_0=\lfloor mu\rfloor$ this implies $\ln R_{j_0}(m)\le -qm+O(A)$ by Stirling. For larger $j$ use monotonicity of $R_j(m)$, which is an even moment of the modulus of an average of unit characters. Substitution proves (3).

## Counting prescribed occupancies

For a partition as above, prescribe nonnegative integers $a_i,b_i$ of total $j$ in each list. Set $t_i=a_i+b_i$ and $\lambda_i=m_i\tau$. Define

~~~math
      L(a,b)=a\ln\frac{2a}{a+b}+b\ln\frac{2b}{a+b}
~~~

with terms having zero multiplier interpreted as zero. For either $j=k$ or $j=4k$, the log of the conditional probability of these counts is at most

~~~math
      D_{+}(2j;n\tau)
           -\sum_{i=1}^l\big(D_{+}(t_i;\lambda_i)+L(a_i,b_i)\big)
           +O(l A).                                                   \tag{6}
~~~

When $a_i=b_i$ and $m_i u\gamma\le a_i\le qm_i$ for every $i$, there is a matching lower bound with the same error, even requiring separate returns.

To prove this, give pairs of multiplicity tables on width $m$ with total number of draws $t$ the weight

~~~math
                e^{-mB(\tau)} u^t\prod_{h,\pm}\frac1{c_h^\pm!},
~~~

where $c_h^\pm$ are the two counts at site $h$. At whole width and fixed list lengths $j,j$ this gives the desired conditional law on returning tables after division by $Z_j(n)$, by the multinomial coefficients. The weights multiply on disjoint intervals. There are at most $K^{l-1}$ possible vectors of internal prefix readings, again by padding to length $4k$. Fixing these specifies the signed target of each interval, since the two exterior readings are zero.

On a single interval of width $m$ and counts $a,b$, let $t=a+b$. The probability of any given signed target under uniform draws is at most $R_{\lfloor t/2\rfloor}(m)$. Indeed Fourier inversion bounds it by the mean of $|T/m|^t$ for the sum $T$ of the $m$ characters, and translating the index interval scales the frequency by a nonzero factor. Thus the total weight in this block is at most

~~~math
 e^{-mB(\tau)}\frac{(mu)^t}{a!b!}R_{\lfloor t/2\rfloor}(m)
     \le \exp\big(-D_{+}(t;m\tau)-L(a,b)+O(A)\big).
~~~

For the second step compare with (3) at $\lfloor t/2\rfloor$ by Stirling. Changing the total by one costs $O(\ln(2n))$ since $m\tau\gg1/n$ and $t\le8k$. Multiplying these bounds, counting prefix vectors and using the lower bound in (3) on the denominator proves (6). For the lower bound impose target zero in each block, obtaining exactly $\prod_i Z_{a_i}(m_i)/Z_j(n)$ when the counts are balanced. Use the other directions in (3).

At $j=k$ every term in (6) apart from the error vanishes for the profiles in the second assertion of the note. At $j=4k$ put $\rho=8k/(n\tau)=2q/\tau$, which lies in $[3/2,2]$ for small $q$. The excess $\sum_i D_{+}(t_i;\lambda_i)-D_{+}(8k;n\tau)$ is the sum over blocks of

~~~math
     D_{+}(t;\lambda)-t\ln\rho+(\rho-1)\lambda
               \gg \frac{(t-\rho\lambda)^2}{t+\rho\lambda}.
~~~

Indeed above $\lambda$ the left side is $t\ln(t/(\rho\lambda))-t+\rho\lambda$, bounded below by the displayed expression times $1/2$ by integrating the second derivative $1/t$. Below $\lambda$ use $(\rho-1-\ln\rho)\lambda\gg\lambda$. Also $L(a,b)\ge (a-b)^2/(2t)$ for $t>0$ by convexity with the second derivative bound for binary relative entropy. Since $\rho\lambda=2qm$, these two losses together are at least a constant times $v^2/(qm+v)$ when either count differs from $qm$ by at least $v$. In fact with $v'$ the larger absolute deviation, $2v'\le |t-2qm|+|a-b|$ and $t\le2qm+2v'$. The case $t=0$ follows from the first loss alone.

Use a partition into the specified interval and the at most two complementary intervals. Summing over the polynomial number of count choices proves (2). The additional factor of at most $n^2$ for all intervals is absorbed by increasing the constant multiplying $A$.

## Prescribing identical counts on selected sites

Take a union $U$ of $l\ge1$ intervals and let $M=n-|U|\ge n/4$. For a prescribed vector of nonnegative integers $(v_i)_{i\in U}$ with sum $S\le k/2$, the probability that both lists have exactly these multiplicities on $U$ satisfies

~~~math
 \begin{aligned}
  &\ln\Pr_k\big(c_i^+=c_i^-=v_i\text{ for every }i\in U\big)
  \\ &\qquad=\sum_{i\in U}\ln\left(e^{-B(\tau)}
                                    \frac{u^{2v_i}}{(v_i!)^2}\right)
          -D_{+}(2(k-S);M\tau)+O(l A).
 \end{aligned} \tag{7}
~~~

Indeed the displayed product law gives exactly the weight at the prescribed sites. The remaining signed reading must vanish and both lists have $j=k-S$ entries left. Take the at most $l+1$ intervals of the complement with lengths $m_i$. As in (6), the total remaining weight is at most

~~~math
              \exp\big(-D_{+}(2j;M\tau)+O(l A)\big).
~~~

To check this, the prescribed sites contribute zero signed readings, so prefix targets on the other intervals can still be chosen in at most $K^{l+1}$ ways. Drop the nonnegative losses $L$ and use $\sum_i D_{+}(t_i;m_i\tau)\ge D_{+}(2j;M\tau)$ by convexity of $D_{+}(t;1)$ and homogeneity. Summing over counts costs at most $(k+1)^{2(l+1)}$.

For the reverse inequality distribute $j$ entries per list proportionally to the $m_i$, rounding each $j m_i/M$ up or down to an integer $j_i$ of total $j$. Require a separate return in each interval. Before rounding every count lies between $m_i u\gamma$ and $qm_i$ since $q/8\le j/M\le q$. The lower estimate of (3) remains valid after rounding with an extra $O(\ln(2n))$ per block. In detail, if $qm_i<2$ then $j_i\le2$ and the identical-draw bound $R_{j_i}(m_i)\ge m_i^{-j_i}$ suffices. Otherwise the interval $[m_i u\gamma,qm_i]$ has length at least one and the chosen count lies within one step of an integer in it. Adjacent return probabilities satisfy $R_a(m_i)/m_i\le R_{a+1}(m_i)\le R_a(m_i)$ by appending identical draws and by monotonicity. The factorial normalization and the loss $D_{+}$ likewise change by at most $O(\ln(2n))$ in logarithmic cost per step. Before rounding the sum of the $D_{+}$ losses is exactly $D_{+}(2j;M\tau)$, proving the reverse inequality. Finally $|\ln Z_k(n)|\ll A$ by (3), proving (7).

When $M\ge n/2$ the loss $D_{+}$ vanishes and (7) compares these probabilities directly with independent draws from the displayed law. Taking all $v_i=0$ gives the asserted omission estimate.

There is also a distinction between avoiding a region and having identical multiplicities there. For $|U|\le n/2$ write $\mathcal D_U$ for the latter event. Then

~~~math
 \begin{aligned}
   \Pr_k(\mathcal D_U)&\ge e^{-C l A},
   \\ \Pr_k\left(\left|\sum_{i\in U}c_i^+-|U|u\gamma\right|\ge v
                            \ \middle|\ \mathcal D_U\right)
        &\le \exp\left(C l A-c\frac{v^2}{|U|q^2+v}\right)
                                     \qquad(v>0).
 \end{aligned}                                                        \tag{8}
~~~

Indeed the product law has mean total $|U|u\gamma=O(nq^2)=o(k)$ as $q\to0$, so at least half its mass has $S\le k/2$ by Markov. Sum (7) on that range for the first assertion. The upper bound on each vector by $e^{O(l A)}$ times its product probability holds even when $S>k/2$, by the upper bound argument in (7), which only requires $S\le k$ for a possible vector. Under the product law the log moment generating function of the total is

~~~math
            |U|\big(B(\tau e^{z/2})-B(\tau)\big).
~~~

Its derivative at zero is $|U|u\gamma$ and its second derivative is $O(|U|q^2)$ for $|z|\le1$ by the series. Apply exponential Markov with either sign and magnitude a small constant times $v/(|U|q^2+v)$, then use the two probability comparisons to get (8).

These estimates quantify what near equality forces. They do not exclude the simultaneous profiles or prove a linear gain in the shorter return.
