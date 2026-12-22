# The entropy loss of a real geometric sample

For a real geometric progression we bound how much information a binary sum can lose on a uniform sample near the critical size. The estimates depend only on the real ratio. We also give a stronger bound for the mean number of distinct sums by selecting samples whose counts stay on one side of a line in each block.

## Bounds at fixed sample size

Let $H>0$ tend to zero and take $W$ positions with $M=WH\to\infty$. Put

~~~math
   a=\ln2,\qquad N=\lceil 1/H\rceil,\qquad L=\ln N,\qquad
   T=\left\lfloor c_0\frac{L^{3/2}}{\sqrt{\ln L}}\right\rfloor ,
                   \qquad S=\min(M,T)
~~~

for a sufficiently small absolute $`c_0>0`$. Let $A$ be a uniform $k$-subset of $[0,W)$ with $k\asymp M$. Given the positions, form the sum of independently chosen fair bits times $e^{Hi}$ at $i\in A$. Let $`Y_A`$ count the distinct sums and $`C_A`$ be the probability that two independent such sums agree at the given positions. Use natural logarithms. The constants in the bounds may depend on the two comparison constants in $k\asymp M$.

**Theorem.** Write $`h_A`$ for the Shannon entropy of the sum with the sample fixed. Then

~~~math
  \boxed{\displaystyle
    \mathbb E\ln Y_A\ge\mathbb E h_A\ge\mathbb E[-\ln C_A]
                  \ge\min(ak,M)-O(M/\sqrt S).}                     \tag{1}
~~~

In addition,

~~~math
  \boxed{\displaystyle
      \ln\mathbb E Y_A\ge\min(ak,M)
                                    -O\left(\frac{M\ln S}{S}\right).} \tag{2}
~~~

All these statements hold at any algebraic number with a real conjugate of modulus $e^H$, and after any reduction preserving the binary equality partition. Indeed embeddings preserve equality and one can complement the odd bits for a negative real conjugate. The estimates at real ratios do not assume algebraicity.

For a Salem number tending to one, $H$ is the log Mahler measure. In particular at $ak=M+O(1)$ and $M\ge T$, the loss in (1) per unit of $M$ is $O((\ln L)^{1/4}/L^{3/4})$ and the loss in (2) per unit of $M$ is $O((\ln L)^{3/2}/L^{3/2})$. The [lower bounds on the loss at the critical sample size](a-lower-bound-for-the-loss-at-the-critical-sample-size.md#the-two-bounds) still leave a gap involving the degree. These bounds do not exclude Salem numbers tending to one.

## Cancellation on one cell

Use cells of $N$ consecutive positions and write $\lambda=NH\in[1,1+H]$. For $2\le s\le T$ we have

~~~math
   \left|\frac1N\sum_{i=0}^{N-1}\exp(\mathrm i u e^{Hi})\right|
                    \ll s^{-1},\qquad s^2\le u\le e^{2T}.            \tag{3}
~~~

For $u\le N/4$ the consecutive phase differences $`\vartheta_i=u(e^H-1)e^{Hi}`$ increase from at least $u/N$ to less than $\pi$. Write each exponential as the difference between it and the next one divided by $`1-e^{\mathrm i\vartheta_i}`$. Summing by parts costs $O(N/u)$ since the reciprocals have constant real part and monotone imaginary part.

For larger $u$ use the [Vinogradov estimate, Tao, Theorem 2(ii), (3) and (6)](https://terrytao.wordpress.com/2015/02/07/254a-notes-5-bounding-exponential-sums-and-the-zeta-function/), as in the [uniform cancellation estimate for the full Salem sum](../2026-12-18/the-full-salem-posterior-and-a-superexponential-entropy-bound.md#uniform-cancellation-on-many-frequency-intervals). With $j=\lceil2T/L\rceil$ we have $N\ll u\le N^j$. For $f(t)=u e^{Ht}/(2\pi)$ the ratio of its derivative of order $b\ge1$ to $u N^{-b}$ lies between $1/(2\pi)$ and $e^2 2^b$ on the cell. Thus the normalized sum is $O(N^{-c/j^2})$ for an absolute $c>0$. Here $j^2=o(\ln N)$ and choosing $`c_0`$ sufficiently small makes this at most $T^{-1}$ for large $N$. This proves (3).

## A block conditional on all its cell counts

Use the first $F=\lfloor W/N\rfloor$ full cells. Divide them into $r=\lceil F/T\rceil$ consecutive blocks with numbers of cells differing by at most one. Then $F\sim M$, $r\asymp M/S$, and the number $s$ of cells in each block satisfies $s\asymp S$, $s\le T$. Leave the final incomplete cell separate.

For one block starting at position $b$, put

~~~math
  K_j=|A\cap[b,b+jN)|,\qquad K=K_s,\qquad
  J=\max_{0\le j\le s}(a K_j-\lambda j).
~~~

Normalize the sum in the block by dividing by $e^{Hb}$. The characteristic function of the difference between two independent normalized sums and its integral are

~~~math
   P(t)=\prod_{i\in A\cap[b,b+sN)}
          \frac{1+\cos(t e^{H(i-b)})}{2},
                  \qquad Z=\int_0^1 P(t)\,dt .
~~~

Conditional on the counts of sampled positions in all the cells, denoted by $\mathcal C$, the position sets in the cells are independent uniform subsets of the specified sizes. We claim

~~~math
                  \mathbb E[Z\mid\mathcal C]
                             \le \exp(-aK+J+O(\ln s+K/s)).          \tag{4}
~~~

In a cell of size $N$ from which $l$ sites are selected, the mean product of $l$ nonnegative factors sampled without replacement is at most the $`l`$th power of their mean. Indeed averaging any two population values preserves the contribution linear in the pair and increases or preserves the product term. Iterating with the largest and smallest values converges to the constant population, since each averaging decreases the sum of squared deviations by half the squared range.

Number the cells of the block from zero. For fixed $`0<t\le1`$ let $j$ be the number with $`t e^{\lambda i}<s^2`$ at cell index $i$. The first $j$ cells cost at most one. In the remaining cells (3) bounds the mean factor by $(1+O(1/s))/2$. The expected product is therefore at most $`\exp(-a(K-K_j)+O(K/s))`$. The set of real arguments $t$ giving this $j$ has length at most $s^2 e^{-\lambda(j-1)}$, using the last of the first $j$ cells or the trivial estimate for $j=0$. Sum these integral bounds over $j$ to get (4).

## Multiplying the block estimates

For any fixed sample the probability that the normalized difference in a block lies in an arbitrary interval of radius $R$ is at most $C(1+R) Z$ with an absolute constant $C$. Indeed

~~~math
      \int_{-1}^1 (1-|t|)e^{\mathrm i ty}\,dt
                      =\left(\frac{\sin(y/2)}{y/2}\right)^2
~~~

is positive and bounded below on $[-1,1]$ and nonnegative everywhere. Use it after translating a unit interval to zero, take absolute values on the Fourier side using $P(t)\ge0$, and cover the given interval.

Reveal both words in descending order of blocks, starting with the final incomplete cell. Given all higher blocks, equality of the full sums requires the normalized difference on the current block to lie in a specified interval of radius

~~~math
                         R_b=\sum_{i\in A,\ i\lt b}e^{H(i-b)}.
~~~

Indeed the lower sites cannot contribute more in absolute value. With the sample fixed the block digits are independent. Success at each such interval test depends only on the current and higher digits. Iterating the conditional upper bounds gives

~~~math
                          C_A\le\prod_{\rm blocks} C(1+R_b) Z.        \tag{5}
~~~

No restriction on the digits in the final incomplete cell is needed. For each block $`\mathbb E R_b\le(k/W)/(e^H-1)=O(1)`$. Taking logs, using Jensen conditionally in (4) and noting that $\mathbb E K=O(s)$ gives

~~~math
            \mathbb E[-\ln C_A]\ge
                \sum_{\rm blocks}\big(a\mathbb E K-\mathbb E J
                                                       -O(\ln s)\big).
                                                                        \tag{6}
~~~

## Typical counts

Conditional on $K$, the $s$ cell counts in the block are exchangeable. With $`D_j=K_j-jK/s`$ the process $`D_j/(s-j)`$ is a martingale through $j=s-1$, since the conditional mean of the next cell count is $`(K-K_j)/(s-j)`$. At $j=\lfloor s/2\rfloor$ the conditional variance of $`K_j`$ is at most $K$ by sampling without replacement. The squared maximal inequality for martingales therefore bounds the conditional mean of $`\max_{j\le s/2}|D_j|^2`$ by $16 K$. Reverse the order for the remaining cells. Since $`\mathop{\mathrm{Var}}K\le\mathbb E K=O(s)`$, we obtain

~~~math
                    \mathbb E J\le(a\mathbb E K-\lambda s)_+
                                                     +O(\sqrt s).
~~~

Indeed the maximum of the line $j(aK/s-\lambda)$ is $`(aK-\lambda s)_+`$, and the deviations just estimated perturb the maximum by at most $`a\max_j |D_j|`$. In (6) the main terms add up to

~~~math
        \sum_{\rm blocks}\min(a\mathbb E K,\lambda s)
                     =\frac{NF}{W}\min(ak,M)=\min(ak,M)-O(1).
~~~

The total error is $O(r\sqrt S)=O(M/\sqrt S)$. This proves (1) by the usual ordering of log support, Shannon entropy and negative log collision probability.

## A less frequent choice of counts

For (2) we pay for selecting a set of samples on which the maxima in (4) have a smaller excess. First require no positions in the final incomplete cell. Prescribe each block count $K$ by rounding $ks/F$ up or down so the counts sum to $k$. These requirements have probability at least $\exp(-O(r\ln S))$. Indeed retain sites independently with probability $k/(NF)$ before conditioning the total to equal $k$. The probability of zero in the incomplete cell is bounded below by a positive constant. In each block the mean count is $ks/F\asymp s$, and Stirling's bounds give probability at least a constant times $s^{-1/2}$ for the designated integer within one of the mean. The requirements already imply the total, so conditioning only increases their probability.

In each block require also $`K_j\le jK/s`$ at all $j$. This costs a factor of at most $s$ in reciprocal probability. Among the cyclic rotations of the cell counts, a rotation starting after a maximum of the centered partial sums has all centered partial sums nonpositive. Conditional on the block counts, the cell counts have rotation-invariant laws independent between blocks. The complete event therefore still has probability at least $\exp(-O(r\ln S))$.

Now $`J=(aK-\lambda s)_+`$ in every block. Also $`R_b=O(S)`$ deterministically on this event, since each earlier block has $O(S)$ sites selected and successive blocks have log widths at least one. Given all cell counts the $Z$ variables in (5) are independent. Applying (4) yields

~~~math
     \mathbb E[C_A\mid\mathcal C]
         \le \exp\left(-\sum_{\rm blocks}\min(aK,\lambda s)
                                              +O(r\ln S)\right)
         \le \exp(-\min(ak,M)+O(r\ln S)).
~~~

The last inequality uses the rounding of $ks/F$ and $\lambda F=M+O(1)$. Since $`Y_A\ge1/C_A`$, conditional Jensen and the probability of the event prove (2). By Markov's inequality at least half the samples in the event have collision probability at most twice the final bound.
