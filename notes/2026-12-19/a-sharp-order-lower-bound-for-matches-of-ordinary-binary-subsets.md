# A sharp order lower bound for matches of ordinary binary subsets

Take an odd prime $p$ of bit length $n$, and a multiplier $y$ of order at least $n$. Use the [integer match counts](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question). Write $N=n+1$ and $D=D(1)$. We prove that for some absolute constants $c,C>0$,

~~~math
 \boxed{\begin{aligned}
            J(m)&\ge c\exp(-C m D^2) &&(1\le m\le N/8),
            \\ J(m)+D&\ge c\sqrt{\frac{\ln m}{m}} &&(m\ge2).
 \end{aligned}}                                                      \tag{1}
~~~

Both bounds use only the loss under translation by one. Since $D(m)\ge D$, the second also holds with the maximum over individual powers in each cut. It reaches the order of the [square root test](a-square-root-test-for-matches-at-every-large-block-length.md). If uniform exponential growth fails, then for **every** sufficiently large $m$ there are arbitrarily large primes and eligible multipliers giving the reverse inequality up to an absolute factor. This leaves a question about the constant. We do not prove that the lower constant can exceed $2/\sqrt\pi$.

## What has to be estimated

Read the powers $y^{N-1},\ldots,1$ in order with independent differences of binary digits. Let $R$ be the probability of a zero sum. On conditioning on this return write $h_i^+,h_i^-$ for the mean relative entropies of the conditional law of digit $i$ to its independent law, given the earlier or later digits respectively. We prove

~~~math
            \boxed{\displaystyle
            \sum_{N/4\le i\le3N/4}(h_i^++h_i^-)\ll ND^2.}            \tag{2}
~~~

The [projection argument for ordinary cuts](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#the-endpoint-norm-and-the-determinant-increase) gives the requisite control of endpoint projections. Its use of repeated equal blocks in estimating the entropy would cost another factor $\ln(2/D)$. Instead we use overlapping translates of a single list of unequal exponents. Only near the beginning of the list do we need large exponents.

Here are the inputs from that argument. At a sufficiently large fixed absolute threshold $\tau$ take the largest-rank minimizing sublattice $M_i$ of the integer kernel $\Lambda_i$ for the first $i$ positions, with cost

~~~math
            B(i)=\ln\det M_i+\tau k_i,\qquad
                        k_i=i-\mathop{\mathrm{rank}} M_i .
~~~

Use the Euclidean determinant on the real span, and $M_0=0$. Every rank-$`j`$ orthogonal quotient of $M_i$ by a primitive sublattice has determinant at most $e^{\tau j}$. Every rank-$`j`$ sublattice of the projection of $\Lambda_i$ perpendicular to $M_i$ has determinant at least $e^{\tau j}$. These follow by optimality. The lattices $M_{i-1}$ pad into $M_i$ and are primitive there, since they are primitive in their own kernels. For the distance $\alpha_i$ from $e_i$ to the real span of $M_i$, the [endpoint estimates (10)–(11)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#the-endpoint-norm-and-the-determinant-increase) give

~~~math
 \begin{gathered}
       \alpha_i\ll ND/i,\qquad k_i\ll (ND)^2/i,\qquad ND^2\gg1,
        \\ B(N)-B(i)\ll (ND)^2/i\qquad(i\ge C_1ND).
 \end{gathered}                                                       \tag{3}
~~~

Also $-\ln R\le B(N)+O(k_N)$ by the [projected entropy bound](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#entropy-of-the-transitions-at-interior-cuts). For $i>C_1 ND$, increasing $C_1$ if necessary, the last coordinate on $M_i$ takes every integer value, $k_i\le k_{i-1}$, and $\alpha_i^2\le1/2$. These properties follow from the [projection construction](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#projecting-the-prefixes) and (3). All these inputs precede the use of Hölder's inequality there. We may assume $D$ sufficiently small and $N$ sufficiently large, since the relative entropy of a single digit is at most $\ln4$ and the first cut gives $D\ge1/(2N)$.

## Unequal exponents on overlapping blocks

Let $A$ be a large absolute constant depending only on $\tau$, and set

~~~math
       r=\lfloor N/(100 A)\rfloor,\qquad
       \sigma_i^2=A(1+\ln(r/i)),\quad q_i=2\sigma_i^2
                            \qquad (1\le i\le r).
~~~

Then $\sum_i q_i\le4Ar$ by the integral of $-\ln u$ on $(0,1]$. In any interval of length $l\ge N/8$ use all $l-r+1$ translates of these exponents. At each site their sum divided by $l-r+1$ is at most one. Write $z$ for a uniform frequency modulo $p$ and $v_i=y^{N-i}$. The probability of any given value of the signed reading on the interval is at most

~~~math
               \mathbb E_z\prod_{i=1}^r|\cos(\pi z v_i/p)|^{2q_i}.    \tag{4}
~~~

Indeed Fourier inversion bounds each atom by the average of the product of the squared cosines on the interval. This product is at most the geometric mean of the translated products in (4), by the bound on the average exponent. Apply Hölder and use that a shift of the exponents of $y$ permutes frequencies. There is no need for integer $q_i$.

Use $`\Theta_L(s)=\sum_{v\in L}e^{-\|v\|^2/(2s^2)}`$ and put $`S=\mathop{\mathrm{diag}}(\sigma_i)`$. The [cosine comparison (5)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#choosing-a-sublattice-of-the-kernel) bounds (4) by

~~~math
                  \frac{\Theta_{S^{-1}\Lambda_r}(1)}
                          {\prod_i\Theta_{\mathbb Z}(\sigma_i)}.       \tag{5}
~~~

Indeed at a phase of distance $a$ from the integers the factor is at most $e^{-2\pi^2\sigma_i^2a^2}$, which is at most the characteristic function of the integer Gaussian of width $\sigma_i$ by Poisson summation. Average the product to enforce the modular kernel.

## The change of metric in the lattice estimate

Write $M=M_r$, $`W=(\mathop{\mathrm{span}}M)^\perp`$, $P$ for projection onto $W$, $\Gamma=P\Lambda_r$, $k=k_r$, and $L=S^{-1}M$. We claim that (5) is at most

~~~math
          \frac{C^k}{\det M}
               \frac{\Theta_{L^\vee}(1/(2\pi))}
                    {\prod_i\Theta_{\mathbb Z}(1/(2\pi\sigma_i))}.     \tag{6}
~~~

Dual lattices are taken in their spans. Let $`T:W\to(\mathop{\mathrm{span}}L)^\perp`$ be $S^{-1}$ followed by orthogonal projection. This is an isomorphism, since a vector in its kernel belongs also to $`\mathop{\mathrm{span}} M`$. It is a contraction as $\sigma_i\ge1$. The projected lattice of $S^{-1}\Lambda_r$ is $T\Gamma$. Its kernel before projection is $L$ by primitivity. Center the Gaussian on each fiber to get

~~~math
             \Theta_{S^{-1}\Lambda_r}(1)\le
                           \Theta_L(1)\Theta_{T\Gamma}(1).
~~~

By Poisson summation, $\Theta_{T\Gamma}(1)\le|\det T|^{-1}\Theta_\Gamma(1)$, since the inverse adjoint expands dual vectors. Also $\Theta_\Gamma(1)\le C^k$ by the [stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) and the sublattice lower bounds above. Explicitly, [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19) gives $\Theta_\Gamma(s)\le(1-e^{-1/(4\pi e s^2)})^{-k}$ whenever all sublattices have determinant at least one. In orthonormal bases adapted to the two spans, $S^{-1}$ is block triangular, with second diagonal block $T$. Therefore

~~~math
                \det L\,|\det T|=(\det M)\prod_i\sigma_i^{-1}.
~~~

Apply Poisson summation also to $\Theta_L(1)$ and to each denominator in (5). The determinant identity cancels the change of metric exactly, giving (6).

## Estimating the dual Gaussian one prefix at a time

Let $L_i=S^{-1}M_i$ by padding up to $r$. Denote the orthogonal quotient of $L_i$ by $L_{i-1}$ by $Q_i$, of rank $d_i=1+k_{i-1}-k_i$. Projection of $L_i^\vee$ onto the span of $L_{i-1}$ has image in $L_{i-1}^\vee$ and kernel $Q_i^\vee$. Center the Gaussian in each fiber and iterate, obtaining

~~~math
       \Theta_{L^\vee}(1/(2\pi))
               \le\prod_{i=1}^r\Theta_{Q_i^\vee}(1/(2\pi)).
~~~

Two estimates for a single factor suffice.

* At every step the logarithm of the factor is at most $C_\tau d_i e^{-c_\tau\sigma_i^2}$. Indeed every rank-$`j`$ orthogonal quotient of $L_i$ has determinant at most $(e^\tau/\sigma_i)^j$. Pull the quotient back to $M_i$. The induced map between quotient spaces has norm at most $1/\sigma_i$ by minimizing distance to the corresponding subspaces, since $\sigma_j\ge\sigma_i$ for $j\le i$. Every orthogonal quotient of $Q_i$ is such a quotient. Duality now gives the sublattice lower bounds $(\sigma_i e^{-\tau})^j$ for $Q_i^\vee$. Apply the stable Gaussian estimate.
* If $i>C_1 ND$ and $k_i=k_{i-1}$, the log of the ratio of the factor to its corresponding denominator in (6) is at most $C e^{-c\sigma_i^2}\alpha_i^2$. Indeed the unscaled quotient of $M_i$ by $M_{i-1}$ has rank one and length $1/\sqrt{1-\alpha_i^2}$. The kernel of the last coordinate on $M_i$ is $M_{i-1}$ by equal ranks and primitivity, and the coordinate maps onto $\mathbb Z$. Its functional on the span has norm $\sqrt{1-\alpha_i^2}$, giving the length. Hence the scaled quotient has length at most $1/(\sigma_i\sqrt{1-\alpha_i^2})$, and its dual length is at least $\sigma_i\sqrt{1-\alpha_i^2}$. Apply the mean value theorem to

~~~math
                 u\mapsto\ln\sum_{j\in\mathbb Z}
                                    e^{-2\pi^2\sigma_i^2 u j^2}
                         \qquad(1/2\le u\le1).
~~~

Its derivative is $O(e^{-c\sigma_i^2})$ by summing the differentiated series.

Choose $A$ large enough that both exponential factors are at most $(i/r)^2$. Put $i_0=\lceil C_1ND\rceil$, which is below $r$ for $D$ sufficiently small. For the early steps discard the denominators. Since $\sum_{i\le i_0} d_i\le i_0$, their total charge is $O_\tau(i_0^3/r^2)=O(ND^2)$. For the later steps with $k_i=k_{i-1}$ sum the second estimate to get

~~~math
           \sum_{i>i_0}(i/r)^2\alpha_i^2\ll (ND)^2/r\ll ND^2.
~~~

At the other later steps $d_i\le 2(k_{i-1}-k_i)$. Discarding their denominators and summing by parts costs at most a constant times

~~~math
 \begin{aligned}
    \sum_{i=i_0+1}^r(i/r)^2(k_{i-1}-k_i)
     &\le r^{-2}\left((i_0+1)^2 k_{i_0}
                       +\sum_{i=i_0+1}^{r-1}(2i+1) k_i\right)
     \\ &\ll (ND)^2/r
 \end{aligned}
~~~

by (3). Thus the logarithm of the ratio of theta sums in (6) is at most $O(ND^2)$.

Finally $k_r\ll ND^2$ and $\ln\det M_r=B(r)-\tau k_r\ge B(N)-O(ND^2)$ by (3). We have proved for every independent signed reading on an interval of at least $N/8$ positions,

~~~math
                \max_z\Pr(\text{reading}=z)
                         \le \exp(-B(N)+O(ND^2)).                    \tag{7}
~~~

## From the atom bound to the matches

In the forward relative entropy chain rule, the last quarter of the word must realize a specified reading given all previous digits. Its conditional law therefore costs at least $B(N)-O(ND^2)$ by (7), using the sites strictly after $3N/4$. Subtracting from $-\ln R\le B(N)+O(ND^2)$ gives the forward part of (2). The same argument at the other end proves the reverse part.

Apply [resampling at the interior cuts](resampling-one-leg-of-an-ordinary-return-to-count-matches.md#resampling-at-interior-cuts) with (2). In detail, use the cuts $N/2\le i\le3N/4$ and the last $m$ pairs ending at each such $i$. If $m\le N/8$ all their sites belong to the middle half. Before forcing the incoming zero the two entropy deficits of that block, given the initial or the final state, sum to

~~~math
                  E_i=\sum_{j=i-m+1}^i(h_j^++h_j^-) .
~~~

After forcing the zero, those deficits sum to at most $2E_i+4\ln2$, by splitting each relative entropy according to that event, whose probability is at least half. The [one-leg resampling estimate (6)](resampling-one-leg-of-an-ordinary-return-to-count-matches.md#matching-two-copies-of-one-leg) thus gives at least $c e^{-C E_i}$ for the match fraction at the cut. Indeed the cost in that estimate is at most the sum of the two deficits and $e^{-u}/(1+u)\ge e^{-2u}$ for $u\ge0$. The weights of the chosen cuts sum to at least a positive absolute constant and each weight is at most $2/N$. Each charge occurs at most $m$ times, so the normalized weighted mean of $E_i$ over these cuts is $O(mD^2)$ by (2). Jensen's inequality proves the first line of (1).

For the second line, if $D<\delta\sqrt{\ln m/m}$ with $\delta$ small enough and $m\le N/8$, the first line gives $J(m)\gg m^{-1/4}$. If $m>N/8$ the [individual loss bound (3)](resampling-one-leg-of-an-ordinary-return-to-count-matches.md#an-estimate-independent-of-the-lift) already gives $D\gg\sqrt{(\ln N)/N}$ for large $N$, sufficient since $\ln m/m$ is decreasing for $m\ge3$. Bounded $N$ use the first cut. This proves (1).
