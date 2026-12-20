# Reading binary sums in both orders is insufficient

There is a limitation to replacing the arithmetic of a Salem number by comparisons of binary words at its two real embeddings. We give an explicit partition of **all pairs** of binary words obeying both order rules with as few classes as the leading exponential rate permits.

## Why both orders occur

Suppose $\beta>1$ is Salem with $H=\ln\beta\to0$. Choose $g=\lceil(\ln2)/H\rceil$ and write $q=\beta^g>2$. Strict inequality follows because $\beta$ is a unit. For binary words $A,B$ of length $k$ let

~~~math
              D(A,B)=\sum_{j=0}^{k-1}(A_j-B_j)q^{k-1-j}.
~~~

Inside any one level set of $D$, the map from $A$ to $B$ is single valued and strictly increasing in lexicographic order. Indeed the first unequal digit decides the comparison of two sums. Evaluating the same identity at the reciprocal conjugate gives the same conclusion in reverse lexicographic order, reading the digits starting at $k-1$.

If $d\ln(6k)=o(k)$ with $d=\deg\beta$, the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) bounds the number of levels by

~~~math
                   \exp(kgH+O(d\ln(6k)))=2^{k+o(k)} .
~~~

Hence a lower bound $2^{(1+c)k}$ from the two order constraints would rule out this Salem sequence. The following construction shows that these constraints alone allow $2^{k+o(k)}$ levels. It also preserves the fact that unchanged digits can be varied freely at all coordinates with $A_i=B_i$.

## A partition by adjacent blocks

Cut each word into consecutive blocks of length $r=\lceil\sqrt{k}\rceil$, with the final block possibly shorter. Let $m=\lceil k/r\rceil$. In block $i$, let $U_i$ be the integer read in binary from the block of $A$ minus that from the block of $B$. Let $V_i$ be the corresponding difference reading both blocks backwards. Group the pairs by the following list,

~~~math
               U_1,\quad V_1+U_2,\quad V_2+U_3,\quad
                       \ldots,\quad V_{m-1}+U_m,\quad V_m .
~~~

Each entry takes at most $2^{r+2}$ values, so the class count is at most $2^{(m+1)(r+2)}=2^{k+O(\sqrt{k})}$. Every entry depends only on the digitwise difference.

Compare two distinct pairs in a class. In the earliest block where the pairs differ, the forward integer differences $U_i$ agree because the preceding blocks agree. Thus the forward integers of the two $A$ blocks undergo the same nonzero change as those of the two $B$ blocks. This proves injectivity and preservation of lexicographic order. At the last differing block the reverse differences $V_i$ agree by the following block or the last entry of the list. The same reasoning proves preservation of the reverse order.

One can even refine by the numbers of ones in the two words at a cost of at most $(k+1)^2$ in the class count if preservation of the two orders alone is desired.

## Large classes with little agreement

For independent uniform words $A,B$ the probability of a common subsequence of length $a=\lceil0.95k\rceil$ is at most $\binom ka^2 2^{-a}=e^{-\Omega(k)}$, by choosing the positions of the two subsequences. The probability of landing in a class of size below $2^{k-k^{2/3}}$ tends to zero by the class count. Thus there are classes of size $2^{k-o(k)}$ in which all but an exponentially small fraction of the paired words have no common subsequence of that length. This follows by Markov applied to the fraction within the class containing a random pair.

The construction does not enforce equality of an algebraic sum. It isolates the information lost by retaining just the two order comparisons.
