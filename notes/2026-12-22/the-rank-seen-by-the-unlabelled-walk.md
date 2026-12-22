# The rank seen by the unlabelled walk

Let $p$ be an $n$-bit prime, with $x$ of order at least $n$. Take independent uniform positions $`I_i`$ from $0,\ldots,n-1$, and use the [unlabelled walk](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#bounds)

~~~math
    Z_j=\sum_{i=1}^j x^{I_i},\qquad V_j=\mathsf H(Z_j)
      \quad\text{in bits},\qquad
    K=\min\{j\ge1:V_j\le j\},\qquad g=V_{K+1}-V_K .
~~~

We bound the information about **one unrevealed position** from below by the rank of a real projection. The proof uses a separate exponential test for each possible value of the position. This works even at sample counts much smaller than the rank. For long walks we sum the rank contributions over all later scales with an error paid only once per dimension.

## An increment bound before the full width

Take $K=o(n)$, so $K\to\infty$ and $`K-1<V_K\le K`$. Let $`\Lambda_m`$ be the lattice of integral relations on the first $m$ powers. Put

~~~math
    B_t(m)=\min_{M\subseteq\Lambda_m}
        \{\ln\det M+t(m-\mathop{\mathrm{rank}}M)\},
       \qquad u=\ln\sqrt2,\qquad B=B_u(n),\qquad v=4B/n .
~~~

We take covolumes in the span and use greatest rank to break ties. Let $`w<n`$ be the last width at which the codimensions at threshold $v$ agree at $w,w+1$ and the minimizer is nonzero. Write $R$ for their common codimension, as in the [rank bound for labelled bits](the-rank-in-the-late-tail-of-the-ordinary-transition.md#existence-of-the-tied-prefix).

Define

~~~math
       \psi(a)=\frac{(1+a)\ln(1+a)-a}{a^2}
              =\int_0^1\frac{1-t}{1+at}\,dt,\qquad \psi(0)=1/2 .
~~~

Uniformly for $j\to\infty$, $j=o(n)$,

~~~math
    \boxed{\displaystyle
    V_{j+1}-V_j\ge (1-o(1))\frac{R-1}{j\ln2}\,\psi(8B/j).
    }                                                               \tag{1}
~~~

In particular for $j\ll B$ this is a lower bound of order $R\ln(1+B/j)/B$, and for $B=o(j)$ the coefficient of $(R-1)/j$ tends to $1/(2\ln2)$. At the crossing we obtain, with an absolute constant,

~~~math
                         \boxed{R\ll K g.}                           \tag{2}
~~~

Thus a crossing with $g\to0$ requires $R=o(K)$. This bound uses no assumption on the labelled variance.

Here are the required facts about the tied width. Write $L=\ln(en/K)$. The [walk bound (1)](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#bounds) and [binary cost comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) give

~~~math
        B\ll K+(1+Kg)\ln(en/(1+Kg))\ll K(1+g L)=o(n).               \tag{3}
~~~

Indeed $g\le1$ and $(1+Kg)\ln(K/(1+Kg))\le K/e$. The tied-width argument linked above uses only $B=o(n)$ after proving that estimate. It gives $n-w\le R=o(n)$ and activity of every coordinate at $w$. In detail, the zero lattice already costs more than $B$ at $\lfloor n/3\rfloor$. A minimizing span there uses both endpoints and its fitting translates belong to every larger minimizing span. At $\lceil3n/4\rceil$ the codimension is thus $o(n)$ by the [active coordinate bound (3)](the-active-codimension-during-thinning-of-ordinary-powers.md#a-deletion-inequality-with-the-active-codimension). Thereafter it decreases weakly and stays positive since $`B<\ln p`$. Counting strict drops gives the claim.

Let $P$ project off the minimizing span at $w$. The same active coordinate bound gives

~~~math
   \max_i \|P e_i\|^2\le 2v,\qquad
           R\ln(1/(2v))\le2B.                                      \tag{4}
~~~

Also $R\ge2$. Otherwise at the tie the [shift description](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives a linear integer polynomial of nonzero constant term vanishing at $x$ modulo $p$, with its $w-1$ shifts of log covolume at most $B$. Both end coefficients have absolute value one by Gram–Schmidt from either end and $B=o(w)$, contradicting the order assumption.

## Testing an unrevealed position

For the next calculation take any orthogonal projection $Q$ in $\mathbb R^n$ of rank $r$ with $Q\mathbf1=0$ and $`\|Qe_i\|^2\le h`$ for every site. Put $`a_i=Qe_i`$, $`T_m=\sum_{l=1}^m a_{I_l}`$. Use nats in this calculation. Then

~~~math
                \mathsf I(I_1;T_m)\ge
                     \frac r m\psi(nh/m).                          \tag{5}
~~~

In fact for each $i$, $`X=\langle a_i,a_{I_1}\rangle`$ has mean zero, variance $`\|a_i\|^2/n`$ and $`|X|\le h`$. For $t\ge0$, Taylor's formula with integral remainder gives

~~~math
         \ln\mathbb E e^{tX}\le
              \frac{\|a_i\|^2}{nh^2}(e^{th}-1-th).
~~~

We may assume $h>0$. Compare the law of $`T_m`$ given $`I_1=i`$ to its unconditional law. Relative entropy is at least the mean of $`t\langle a_i,T_m\rangle`$ under the first law minus the log exponential moment under the second, by tilting the second law. This gives

~~~math
        \|a_i\|^2\left(t-\frac m{nh^2}(e^{th}-1-th)\right).
~~~

Taking $th=\ln(1+nh/m)$ and averaging over $i$ proves (5). In particular for $`0\le j<l`$, the information about the first $l-j$ draws from $`T_l`$ is at least

~~~math
                       r\sum_{m=j+1}^l \frac{\psi(nh/m)}m .          \tag{6}
~~~

Indeed the chain rule subtracts each revealed contribution from the observation, leaving the same experiment with one fewer draw.

## How much of this test survives at the prime

Use the subspace of the image of $P$ perpendicular to the constant vector on the prefix, extended by zero on the suffix. Its projection $Q$ has rank at least $R-1$ and satisfies (5) with $h=8B/n$. For $1\le l\le n$, in nats,

~~~math
                \mathsf H(T_l\mid Z_l)
                    \ll R(l/n)\ln(en/l).                            \tag{7}
~~~

First disclose just the multiplicity of each suffix site. Each count has mean $l/n$, so its entropy by comparison to a geometric law is at most $(1+l/n)\ln(1+l/n)-(l/n)\ln(l/n)$. There are at most $R$ such sites.

Write $N$ for the vector of prefix multiplicities and draw an independent copy $N'$ conditional on the residue and those suffix multiplicities. Given this information the entropy of $PN$ is at most that of the difference $P(N-N')$, by conditioning the difference further on $N'$. The difference belongs to the rank-$`R`$ lattice $`P\Lambda_w`$, which is weakly stable by optimality, meaning all its sublattices have covolume at least one. By total variance,

~~~math
           \mathbb E\|P(N-N')\|^2
              \le 2\mathop{\mathrm{tr}}\mathop{\mathrm{Cov}}(PN)
              \le 2lR/n.
~~~

Here the covariance of the entire count vector is $(l/n)(I-\mathbf1\mathbf1^{\mathsf T}/n)$. Compare the difference law to normalized Gaussian weights $`e^{-t\|z\|^2}`$ on this lattice with $t=2\pi e\ln(2n/l)$. The [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) bounds the log normalizer by $-R\ln(1-l/(2n))$. The entropy is at most that log normalizer plus $t$ times the mean squared norm. Since $`T_l`$ is a function of $PN$, this proves (7).

Now $`(V_l-V_j)\ln2`$ is the mutual information in nats about the first $l-j$ positions from $`Z_l`$. Adjoin $`T_l`$ and use (6)–(7) to get

~~~math
  (V_l-V_j)\ln2\ge
      (R-1)\sum_{m=j+1}^l \frac{\psi(8B/m)}m
                  -O\left(R\frac{l}{n}\ln\frac{en}{l}\right).         \tag{8}
~~~

For (1) put $\delta=\sqrt{(j/n)\ln(en/j)/\psi(8B/j)}$. Then $\delta\to0$ uniformly in the stated regime. For $j\ge B$ this follows by boundedness below of $\psi$. For $`j<B`$ use $\psi(8B/j)\gg (j/B)\ln(1+B/j)$, giving $\delta^2\ll(B/n)\ln(en/B)$. Take $l=j+\lceil j\delta\rceil$. The left side of (8) is at most $`(l-j)(V_{j+1}-V_j)\ln2`$ by data processing. The sum is at least $(l-j)\psi(8B/j)/l$, while the error relative to the main term is $O(\delta)$. This proves (1).

If $gL\le1$ then $B\ll K$ by (3), and (1) gives (2). If $gL>1$, then $B\ll KgL\le C K L$, so $\ln(1/(2v))\gg L$. Now (4) gives (2) directly.

## An extra contribution to the Abel deficit

Write

~~~math
       D=\frac1{V_K}\sum_{j=1}^K (V_j-V_{j-1})(1-e^{-j/K}).
~~~

Along any sequence with $D\to0$,

~~~math
       \boxed{\displaystyle
         D\ln(en/K)\ge \tfrac12\ln2+c\frac{R}{K}\ln(en/K)-o(1)}
                                                                    \tag{9}
~~~

for an absolute $c>0$. In particular equality in the leading [counting bound (9)](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#a-single-abel-value-with-no-extra-term) requires $R=o(K/\ln(en/K))$. For the proof take $a=\lfloor K\ln2/L\rfloor$. In the sum-by-parts formula

~~~math
      D=(1-e^{-1/K})\sum_{j=0}^{K-1}e^{-j/K}(1-V_j/V_K),
~~~

the terms up to $a$ contribute at least $((\ln2)/2-o(1))/L$ by the unordered count argument there. In fact $L\to\infty$, $K/L\to\infty$ and at $j=\lfloor uK/L\rfloor$ the ratio $`V_j/V_K`$ is at most $u/\ln2+o(1)$ for fixed $`0<u\le\ln2`$. Integrate the step functions and use Fatou. At $K/3\le j\le K/2$ the deficit $`1-V_j/V_K`$ is at least $`(K-j)g/V_K\ge g/2`$. These disjoint terms contribute at least a constant times $g$. Apply (2).

## Accumulating the rank over arbitrarily long walks

At later times a fixed sample size removes a constant coordinate. Incorporate this exactly by working in $E=\mathbf1^\perp$ with $`\Lambda^0=\Lambda_n\cap E`$. For $t\ge2$ write

~~~math
   C(t)=\min_{M\subseteq\Lambda^0}
       \{\ln\det M+t(n-1-\mathop{\mathrm{rank}}M)\},
   \qquad r(t)=C'_+(t),\qquad t_j=2+\tfrac12\ln(j/n).
~~~

For **every** $n\le j\le l$, even when $l$ is arbitrarily large compared to $p$, we have

~~~math
   \boxed{\displaystyle
       (V_l-V_j)\ln2\ge C(t_l)-C(t_j)-O(r(t_j)).
   }                                                               \tag{10}
~~~

The cost difference is the integral of $r(t)$ from $`t_j`$ to $`t_l`$. In particular the total error starting at $n$ is $O(R)=O(Kg)$, independently of how long each rank persists. To see $r(2)\le R$, map the minimizer at $n-1,v$ into $\Lambda^0$ by multiplying coefficient words by $T-1$. The operator is injective and has norm at most two. Its image lies in the minimizing span at $t=2$ because $`2e^v<e^2`$. Indeed any nonzero orthogonal projection off that span would have determinant strictly above $e^{2a}$ in its rank $a$, while factoring the map through the orthogonal quotient by its kernel gives at most $(2e^v)^a$. At $n-1$ the codimension is at most $R$ by monotonicity from the tie.

Combining (8) through $l=n$ with (10) from $j=n$ gives, for every $m\ge n$,

~~~math
   V_m\ln2\ge K\ln2+\frac{R-1}{2}\ln\frac{n}{K+B}
                  +C(t_m)-C(2)-O(R).                               \tag{11}
~~~

In (8) keep only terms from $\lceil K+B\rceil$ onwards and use $\psi(a)\ge1/2-a/6$ from its integral formula. Also $`V_K>K-1`$.

### Paying only when a dimension disappears

Let $`M_t`$ be the greatest-rank minimizer for $C(t)$ and $`P_t`$ projection in $E$ off its span, extended by zero on the constant vector. The minimizers are nested in $t$ by the variational argument already used. There are finitely many changes because for each rank one takes the least determinant. At a jump $s$ write $`d_s=r(s-)-r(s)`$. Eventually $r=0$ since $\Lambda^0$ has full rank in $E$. Put

~~~math
                        A(t)=\sum_{s>t} d_s e^{-(s-t)}.
~~~

For $`t=t_j`$ and $j\le l\le2j$, let $`N_l`$ be the full count vector of $l$ draws. We claim in nats

~~~math
                   \mathsf H(P_t N_l\mid Z_l)\ll A(t).             \tag{12}
~~~

Take a conditionally independent copy $`N'_l`$ given $`Z_l`$. The difference $`Y=N_l-N'_l`$ belongs to $\Lambda^0$, including the zero-sum condition. As in (7), it suffices to bound the unconditional entropy of $`P_tY`$. For each jump $s>t$ let $`Q_s=P_{s-}-P_s`$, an orthogonal projection of rank $`d_s`$. Reveal $`Q_sY`$ in decreasing order of $s$. The conditional values at each stage lie in a translate of the lattice $`Q_s M_s`$. Indeed the already known projections determine $`P_s Y`$. Two possible differences agreeing there differ by an element of $\Lambda^0$ in the span of $`M_s`$, hence by an element of $`M_s`$ by primitivity in $\Lambda^0$.

The lattice $`e^{-s}Q_s M_s`$ is weakly stable. At the jump, the preceding minimizer also minimizes at $s$ by continuity. Any sublattice of $`Q_s M_s`$ can be lifted and adjoined to that preceding minimizer, which proves the claim. Moreover

~~~math
     \mathbb E\|e^{-s}Q_sY\|^2
        \le 2d_s(l/n)e^{-2s}\ll d_s e^{-2(s-t)} .
~~~

On the conditional translates use Gaussian weights $`\exp(-e^{s-t}\|y\|^2)`$ in these scaled coordinates. The Gaussian sum on any translate is at most the centered one by Poisson summation. The weakly stable bound gives a log normalizer at most $`-d_s\ln(1-\exp(-e^{s-t}/(2\pi e)))\ll d_s e^{-(s-t)}`$. After averaging, the moment term costs the same order. The chain rule now gives (12), since the projections sum to $`P_t`$.

Use (6) with $`Q=P_t`$, $h=1$ and then (12). For $j\le l\le2j$,

~~~math
 \begin{aligned}
     (V_l-V_j)\ln2
       &\ge \tfrac12 r(t_j)\ln(l/j)
                   -O\big(r(t_j)n/j+A(t_j)\big)
       \\ &\ge C(t_l)-C(t_j)-O\big(r(t_j)n/j+A(t_j)\big).
 \end{aligned}
~~~

Indeed $\psi(n/m)\ge 1/2-n/(6m)$ and $r$ is nonincreasing. To reach any $l\ge j$ use successive doublings followed by one possibly shorter interval. The terms $`r(t_j)n/j`$ sum geometrically. In the sum of the $A$ terms each jump contributes at most an absolute constant times $`d_s`$, because successive starting thresholds differ by $(\ln2)/2$. The sum of all remaining $`d_s`$ is $`r(t_j)`$, proving (10).

### Consequences for the full walk and the cost at the crossing

Since two of the weights are distinct, every nontrivial Fourier coefficient of one uniform step has modulus strictly below one. Thus $`V_l\ln2\to\ln p`$ at each fixed input. The lattice $\mathbb Z^n\cap E$ has covolume $\sqrt n$, by the basis of differences from the last coordinate vector. Its reduction is onto since $p$ is prime and two weights differ. Hence $C(+\infty)=\ln p+\frac12\ln n$. Letting $l$ tend to infinity in (10) gives

~~~math
           V_j\ln2\le C(t_j)-\tfrac12\ln n+O(r(t_j))
                         \qquad(j\ge n).                           \tag{13}
~~~

The same cost at $t=2$ bounds the discrepancy across all later scales. For example,

~~~math
  -O(r(t_j))\le C(t_j)-\tfrac12\ln n-V_j\ln2
     \le B-K\ln2-\frac{R-1}{2}\ln\frac n{K+B}+O(R).                  \tag{14}
~~~

For the right side use (11) and $C(2)\le B+\tfrac12\ln n+2R$. Indeed intersect the minimizer for $B$ with $E$. If the rank drops, the omitted orthogonal quotient has length at least $1/\sqrt n$ by the integer coordinate sum. In both cases the remaining codimension in $E$ is bounded by the codimension of the initial minimizer in $\mathbb R^n$, at most $R$.

For completeness the following bounds place $B$ relative to $K$,

~~~math
    K\ln2+\frac R2\ln(n/K)-O(R)
               \le B\le K\ln2+O\big(Kg\ln(en/(Kg))\big).             \tag{15}
~~~

For the lower bound, as in (7) disclose the suffix counts at time $K$, at cost $O(R)$ in nats. The remaining sum is determined by the projection $PN$, since the minimizing lattice at $w$ is saturated in $\mathbb Z^w$ by $`B<\ln p`$. The projected integer lattice has covolume equal to the reciprocal of that minimizer's determinant. The [small cell argument (10)](the-rank-in-the-late-tail-of-the-ordinary-transition.md#a-direct-upper-bound-at-every-sample-size) gives squared covering radius $O(R^2/n)$ because every consecutive $R$ columns are independent at the tie. Add independent uniform noise in the centered Voronoi cell to $PN$. The trace of covariance is at most $KR/n+O(R^2/n)=O(KR/n)$ by (2). Comparing differential entropy with a Gaussian and subtracting log cell volume bounds the entropy of $PN$ by $B+(R/2)\ln(K/n)+O(R)$ in nats. Use $`V_K>K-1`$.

For the upper bound put $A=1+Kg\asymp Kg$ by (2). It suffices to treat small $g$, since otherwise (3) suffices. Use the [Poisson entropy bounds (4), (6)](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#doubling-the-count) starting at intensity $16K$ and doubling up to the first intensity $\lambda\ge C n\ln(en/A)$, for a sufficiently large absolute $C$. This costs at most $O(A\ln(en/A))$ bits beyond $K$, since $A\le1+K$ and $\ln(2K)\ll A\ln(en/A)$. The entropy in nats at this intensity is at least $B-O(A)$. Indeed it dominates the negative log collision probability, which by Fourier inversion is the scalar cost at parameter $2\lambda/n$ in the [large parameter bound (4)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#large-parameters). That bound gives $(1-O(e^{-c\lambda/n}))B$, and $B\le un$. This proves (15).

Thus whenever $g\ln(n/K)\to0$, both the binary count in bits and the lattice cost in nats divided by $\ln2$ equal $(1+o(1))K$. In this regime (14) recovers the entropy to within $o(K)$ bits simultaneously at **every** time $j\ge n$. The estimates still permit both $K/n$ and $R/K$ to tend to zero. A fixed positive lower bound on $K/n+g$ remains open.
