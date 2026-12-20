# Poisson counts and recovering an earlier sum after skipping digits

Let $A$ be the binary sums of any list of $n$ elements modulo an $n$-bit prime $p$. Choose the representative of every sum at every cap by maximizing the same generic linear functional on its digit vectors. Denote by $R_m$ the representatives with digits in $0,\ldots,m$. In the experiment below $U$ is uniform on $R_m$. We are sampling distinct sums with equal probability.

Write

~~~math
   g_m=\ln\frac{|(m+1)A|}{|mA|},\qquad
   m\to\infty,\quad \ln m=o(n),\quad
   \frac{\ln p}{m\ln m}\longrightarrow\beta\in(0,\infty).
~~~

Set $a=\lfloor m/\ln m\rfloor$, $`I=\{a,\ldots,m-a\}`$, $s=|I|$ and $K=\lfloor\ln p/\ln(a+1)\rfloor$. We have $K/s\to\beta$ and every representative contains at most $K$ digits in $I$ by [the injective box bound (4)](an-individual-upper-bound-by-deleting-one-bit-vector.md#representatives-that-survive-deletion).

## A Poisson law for occurrences of digits

**Theorem.** Suppose $g_m\to\beta$. For each fixed $k\ge1$, choose an ordered list of $k$ distinct labels $j_1,\ldots,j_k$ uniformly without replacement from $I$. For a fixed choice of labels put

~~~math
                 N_l=\#\{i: U_i=j_l\}.
~~~

Then, with total variation distance between probability laws,

~~~math
 \boxed{\displaystyle
   \underset{j_1,\ldots,j_k}{\mathbb E}
      \ d_{\rm TV}\left(\mathcal L_U(N_1,\ldots,N_k),
                   \mathop{\mathrm{Pois}}(\beta)^{\otimes k}\right)
                             \longrightarrow 0 .}                     \tag{1}
~~~

In particular the conclusion concerns the law over sums for a typical **fixed** tuple of labels.

One may read the positions in any adaptive order and apply any permutation of $I$ at each step before counting the labels, leaving the digits outside $I$ unchanged. Both the choice of position and the permutation may depend on the entire history of original digits and positions. In (1) fix the policy before choosing the labels. For a prescribed tuple, even if the policy knows it, there is a one-sided assertion. One can couple the counts to $k$ independent Poisson variables $Z_l$ of mean $\beta$ with

~~~math
                    \Pr(N_l\ge Z_l\text{ for all }l)\to1 .            \tag{2}
~~~

All errors are uniform over objectives and policies. The averaged assertion in (1) allows exceptional labels with extra occurrences.

### Sampling the digits

Use the [conditional uniform components (1)–(6)](one-step-growth-forces-uniform-digits-after-adaptive-revelations.md#the-finite-inequality). Sample the output digit at each step by first choosing whether to use the uniform component of its conditional law on $I$. Given the previous outputs, the probability of using it is $s$ times the smallest individual conditional probability on $I$. Use the residual distribution otherwise.

Write $T$ for the number of uniform choices. The cited bounds show

~~~math
                     T\le K,\qquad \mathbb E(K-T)=o(K).               \tag{3}
~~~

Supply the uniform choices from an independent stream of $K$ uniform labels in $I$. When a permutation is prescribed, supply the **permuted** value from this stream and invert the permutation to obtain the actual digit. The decision to use the next stream entry is made before seeing it. Thus all $K$ stream entries have their original independent law, though the number used may depend on the previously used entries.

For any fixed $k$ labels, the probability of even one occurrence among the unused entries is at most $k\mathbb E(K-T)/s=o(1)$, since each event that an entry is unused is independent of that entry. The vector of counts among the $K$ entries converges in total variation to $k$ independent Poisson variables of mean $\beta$. Indeed its probability at a fixed vector of nonnegative counts $h_l$ summing to $h$ equals, for $K\ge h$,

~~~math
            \frac{K!}{(K-h)!\prod_l h_l!}\,s^{-h}(1-k/s)^{K-h}
                \longrightarrow e^{-k\beta}\prod_l\frac{\beta^{h_l}}{h_l!}.
~~~

The limits sum to one. Coupling by the common mass of the two laws gives (2), since the residual digits can only increase the counts.

At most $K-T$ residual digits lie in $I$. With the policy fixed independently of the labels, the probability that the randomly chosen tuple contains any of those digits after the prescribed permutations is at most $k\mathbb E(K-T)/s$. This proves (1) by the same coupling.

## An injection after omitting a prescribed list

At each step forbid any $k$ distinct digits in $0,\ldots,m$, possibly chosen using the previous original values. There is a deterministic injection

~~~math
      \{u\in R_m:\text{every forbidden digit is avoided}\}
                            \longrightarrow R_{m-k}.                  \tag{4}
~~~

Here $1\le k<m$. Replace each allowed digit by its rank starting at zero among the allowed digits at that step. It decreases by an integer between zero and $k$. Every output is a chosen representative by [survival under deletion](an-individual-upper-bound-by-deleting-one-bit-vector.md#representatives-that-survive-deletion). Decode successively by replaying the policy, since the previously decoded digits determine both the next position and its list of allowed values. This proves injectivity. The sums represented by the two words can differ.

If the forbidden digits are the preimages of the $k$ labels in (1) and the policy is fixed independently of those labels, then on average the fraction of $R_m$ in the domain of (4) tends to $e^{-k\beta}$. If in addition $g_{m-i}\to\beta$ for $1\le i\le k$, the fraction of $R_{m-k}$ reached by (4) tends to one in mean over the labels. Indeed

~~~math
             \frac{|R_{m-k}|}{|R_m|}
                  =\exp\left(-\sum_{i=1}^k g_{m-i}\right)\to e^{-k\beta}.
~~~

There is also an elementary estimate before taking any limits. For labels chosen uniformly in $I$ and a policy fixed independently of them, every representative uses at most $K$ interior entries. To guarantee a lower bound even when those entries are all different, one can instead draw independent uniform forbidden $k$-subsets of $I$ at every position. Then (4) gives

~~~math
              (1-k/s)^K\le \frac{|(m-k)A|}{|mA|}
                                  \qquad (1\le k\le s,\ k\lt m).          \tag{5}
~~~

Indeed the probability of avoiding all the forbidden sets for any fixed representative is at least the left side. The independent choices can be fixed before decoding. The common labels in (1) are more restrictive than these independent choices.

## The half-probability test in one prime field

Take the first $n$ powers of a multiplier of order at least $n$ and $m=\lfloor n/\ln n\rfloor$. If uniform exponential binary growth fails, the [maximal Abel construction and the pointwise comparison](one-step-growth-forces-uniform-digits-after-adaptive-revelations.md#consequence-of-a-maximal-abel-average) give inputs at every sufficiently large bit length with $g_{m-i}\to\ln2$ for each fixed $i\ge0$. On those same inputs, for every choice of objective, for all but $o(m)$ of the digits in $I$ the proportion of distinct sums whose representative avoids that digit tends to

~~~math
                          e^{-\ln2}=\frac12 .
~~~

Skipping one such digit and subtracting one from each larger digit recovers a proportion tending to one of the earlier sums, with a unique preimage for every recovered sum. For $k$ typical fixed labels the avoidance proportion is $2^{-k}+o(1)$, and the same recovery holds at cap $m-k$.

Thus a positive answer would follow if for some fixed $\epsilon>0$ at infinitely many bit lengths, at every eligible input there were an objective with at least $\epsilon m$ interior labels whose avoidance proportions differ from $1/2$ by at least $\epsilon$. One may use a common adaptive permutation policy for all those labels as well. Forcing this deviation remains open.

## The histogram of a single representative

In (1) take the identity permutation at every step. Let $N(j)$ be the number of occurrences of the digit $j$ in $U$. The random probability measure

~~~math
             \nu_U(t)=\frac1{m+1}\#\{0\le j\le m:N(j)=t\},
                         \qquad t=0,1,\ldots
~~~

satisfies

~~~math
      \mathbb E_U\,d_{\rm TV}(\nu_U,\mathop{\mathrm{Pois}}(\beta))
                                   \longrightarrow0.                  \tag{6}
~~~

Indeed for each fixed $t$ the first moment of $\nu_U(t)$ tends to the Poisson probability by (1) at $k=1$. The second moment tends to its square by (1) at $k=2$, since drawing the same label twice or drawing outside $I$ has probability $o(1)$. This proves convergence in mean square at each $t$. Summing over a finite initial segment and bounding the expected tail by one minus the expected mass of that segment proves (6).

In particular in the half-probability test a **single uniform sum** must have, with probability tending to one, a representative using $(1/2+o(1))m$ distinct digit values. A sufficient condition for uniform exponential growth is therefore the following. There is a fixed $\epsilon>0$ such that at infinitely many bit lengths every eligible multiplier admits a linear objective for which at least an $\epsilon$ fraction of sums have representatives whose number of distinct digit values differs from $m/2$ by at least $\epsilon m$. The objective is fixed before the sum is sampled. This condition is open.
