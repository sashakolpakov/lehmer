# The sums on overlaps of two selected parts of a return

## Closing the family of small sets of sums under intersections

At an $n$-bit prime $p$ use $x$ of order at least $n$. Put

~~~math
    S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad
    Z_G=\sum_{j\in G}\sigma_j x^{i_j}\bmod p .
~~~

Take $m$ even, half the signs $`\sigma_j`$ positive and half negative. Draw the $m$ positions independently uniformly with replacement, conditional on $`Z_{[m]}=0`$. The subsets $G$ select **slots**, so repetitions at one position remain separate. A zero subrelation is a set of slots with $`Z_G=0`$.

Suppose uniform exponential growth fails. Take any minimizing pair on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#statement-at-the-original-bit-length), and $m/S\to t$ with $`0<t\le1`$ and $m\le S$.

**Theorem.** For any two selections $G,B$ made after seeing the entire return, possibly randomized and dependent,

~~~math
       \mathsf H(Z_G)+\mathsf H(Z_B)=o(S)
             \quad\Longrightarrow\quad
       \boxed{\mathsf H(Z_{G\cap B})=o(S).}                           \tag{1}
~~~

Here $\mathsf H$ denotes Shannon entropy in nats. Complementation negates the sum, so (1) applies to every fixed Boolean expression in any fixed number of such selections.

There is a simultaneous form. Fix a set $T$ of $\exp(o(S))$ targets before the experiment. For every fixed $\epsilon>0$ there is a set $D$ of at most $\exp(\epsilon S)$ residues such that

~~~math
    \Pr\{\exists G,B:\ Z_G,Z_B\in T,\ Z_{G\cap B}\notin D\}
                         \le \exp(-c_\epsilon S)                     \tag{2}
~~~

for some $`c_\epsilon>0`$ and all sufficiently large inputs. In particular with $`T=\{0\}`$ the same small set covers the sums on **all intersections of zero subrelations** on a typical list. It need not consist just of zero. Diagonalization gives a set of size $\exp(o(S))$ with failure probability $o(1)$, and iteration gives this conclusion for all Boolean combinations of bounded complexity.

## A finite inequality

Use any alphabet of size $N$, each letter carrying a value in a finite abelian group. Let $`q_j`$ be the sum law of $j$ independent uniform letters. For $16\le m\le S$ and $0\le v\le1$ define

~~~math
 \begin{aligned}
   \Phi(j,v)&=\min_{0\lt w\le1}\{v S w+j\ln(1/w)\},
   \\ E&=\sup_{0\le j\le m,\ 0\le v\le1}
         \big(\Phi(j,v)+\ln\|q_j\|_{1/(1-v)}\big)_+ .
 \end{aligned}
~~~

Use the infimum if $j=0$ and the maximum mass norm at $v=1$. In particular $\Phi(j,1)=j(1+\ln(S/j))$ with value zero at $j=0$.

Let $X$ be **any** random word of length $m$ with sum zero, and let $`Z_G,Z_B`$ denote the sums on two selected subsets of its slots. Put

~~~math
 \begin{aligned}
   L={}&\ln(m+1)+E+
       \big(m\ln N-\mathsf H(X)-\Phi(m,1)\big)_+
       \\ &\quad+\mathsf H(Z_G)+\mathsf H(Z_B),\qquad
   R=L+\sqrt{SL}.
 \end{aligned}
~~~

We claim with an absolute implied constant

~~~math
                   \boxed{\mathsf H(Z_{G\cap B})\ll R.}              \tag{3}
~~~

The bound uses a single deficit for ordinary independent sums. In the proof, the deficit of a word $W$ of specified length $k$ is $\mathcal D(W)=k\ln N-\mathsf H(W)$, its relative entropy from the uniform word. For conditional laws we average over the conditioning data unless they have been fixed.

### The cost of a partial word

If $W$ has length $j$ and sum of entropy $h$, data processing and Hölder give

~~~math
                  \mathcal D(W)\ge\Phi(j,v)-v h-E .                  \tag{4}
~~~

Indeed if $\pi$ is the sum law and $`0\le v<1`$, nonnegative relative entropy from the normalized powers $`q_j^{1/(1-v)}`$ gives $`D(\pi\Vert q_j)\ge-\ln\|q_j\|_{1/(1-v)}-v h`$. Use the limit at one.

Consider a length-$`k`$ word with **specified total**, and put $e=\mathcal D(W)-\Phi(k,1)+E\ge0$. For any $j\le k/2$ prescribed coordinates $V$ of this word we claim

~~~math
         \big|\mathcal D(V)-j\ln(S/k)\big|
                     \ll e+E+\sqrt{S(e+E)}.                          \tag{5}
~~~

Use zero for an empty subword. For $j>0$ put $\theta=j/k$ and call the remaining word $V'$. Their sums determine each other and have the same entropy $h$, so

~~~math
          \mathcal D(W)\ge\mathcal D(V)+\mathcal D(V')+h.
~~~

Use (4) with $\theta$ and $1-\theta$. Since $\Phi(j,\theta)=\theta\Phi(k,1)$ and similarly for the complement, we obtain

~~~math
   -E\le\mathcal D(V)-\theta(\Phi(k,1)-h)\le e .
~~~

Now keep the complement bound and use $v=\theta(1+\delta)$ for $V$, where $`|\delta|\le1/2`$. The elementary minimum formula gives

~~~math
       \Phi(j,v)\ge\theta\Phi(k,1)+j\delta-2j\delta^2 .
~~~

Indeed when $vS\ge j$ use $\ln(1+\delta)\ge\delta-2\delta^2$, and when $`vS<j`$ the value $vS$ dominates $j(1+\ln(vS/j))$. Thus $\delta\theta(k-h)\le e+E+2j\delta^2$. Taking both signs and optimizing the magnitude up to $1/2$ proves (5), including the zero-error case by a limit.

### Separating one selected set from the rest

Shuffle the letters and both membership bits by the same independent uniform permutation. This changes none of the selected sums and can only increase word entropy. Continue to denote the resulting word by $X$. For either selection $G$ or $B$, here called $G$, let $`K=|G|`$ and denote the two ordered subwords by $`W_1,W_2`$ with lengths $`k_1=K,k_2=m-K`$. Given $K$, the interleaving pattern $G$ is uniform and independent of the two ordered subwords with their other labels. Each subword is separately exchangeable.

Recording $K$, the interleaving and the two words suffices to recover $X$. Since $\ln\binom mK\le\Phi(K,1)+\Phi(m-K,1)-\Phi(m,1)$, it follows that

~~~math
 \sum_{a=1}^2\mathcal D(W_a\mid K)+I(W_1;W_2\mid K)
          \le \mathbb E\sum_{a=1}^2\Phi(k_a,1)+O(L).
~~~

Here $I$ is mutual information. Conditioning each side on $`Z_G`$ increases each deficit by at most $`\mathsf H(Z_G)`$. The two totals are then fixed. By (4) at $v=1$ each conditional deficit is at least its corresponding $`\Phi(k_a,1)-E`$. Consequently

~~~math
      I(W_1;W_2\mid K)\ll L,\qquad
      \mathbb E e_a\ll L\quad(a=1,2),                               \tag{6}
~~~

where $`e_a`$ is the error of (5) at the realized $`K,Z_G`$.

We use (5) also for coordinates of a side picked by the interleaving pattern. For any such choice $`V_a`$ of $`j_a`$ coordinates, with $`j_a\le k_a/2`$,

~~~math
       \mathcal D(V_a\mid G)=
           \mathbb E\big[j_a\ln(S/k_a)\big]+O(R).                    \tag{7}
~~~

Apply (5) at fixed interleaving and total, average using (6) and concavity of the square root, then remove the total at cost at most $L$. Terms on empty sides are zero.

The same estimate holds when selecting the indices in any fixed block of at most $m/4$ global slots. The number on a given side may then exceed half its length. Conditional on length $k$, that exception has probability $O(1/k)$ by the hypergeometric variance bound and a mean at most $k/4$. On the exception bound the subword deficit by the whole conditional deficit, at most $`\Phi(k,1)+e_a`$, and the proposed main term by $\Phi(k,1)$. This costs $O(L+\ln(2S))=O(R)$ in expectation. The same argument works for the union of two disjoint blocks of combined length at most $m/4$.

### Predicting labels without paying for all positions

For a set of slots $P$ let $`X_P`$ be the ordered letters and $`B_P`$ their membership bits for $B$. For a fixed block $P$ of $b=\lfloor m/8\rfloor$ slots,

~~~math
 \begin{aligned}
       \mathsf H(X_P,B_P)&\le b\ln(Nm/S)+O(R),
       \\ \mathsf H(X_P)&= b\ln(Nm/S)+O(R).
 \end{aligned}                                                      \tag{8}
~~~

The second estimate also holds with $2b$ in place of $b$. It follows from (5) for the whole zero-sum word. For the first use (7) with the selection $B$. Given the two side lengths and their interleaving on $P$, each extracted subword has the same law as when given the entire interleaving, by independence and separate exchangeability. Its expected length on side $a$ given the lengths is $`bk_a/m`$. The bits on $P$ cost at most $b$ times binary entropy at $`k_1/m`$ given the lengths, by subadditivity. This cancels the terms involving $`\ln(k_a/m)`$ from the two subword entropies. Recording the lengths costs at most $\ln(m+1)$, proving (8).

Write $`D_P=(X_P,B_P)`$. At every slot $i$ outside $P$ we have

~~~math
             \mathsf H(B_i\mid X_i,D_P)\ll R/b.                     \tag{9}
~~~

Indeed exchangeability and the chain rule bound $`\mathsf H(X_i,B_i\mid D_P)`$ above by $`\mathsf H(D_P)/b`$. For a disjoint block $Q$ of $b$ slots, subadditivity bounds $`\mathsf H(X_i\mid D_P)`$ below by $`(\mathsf H(X_{P\cup Q})-\mathsf H(D_P))/b`$. Subtract and apply (8).

We now show that the labels of $B$ on $`W_1`$ cost $O(R)$ nats given **only** $`W_1`$ and the interleaving $G$. Denote this vector of labels by $J$. Given also $`D_P`$ the cost is $O(R)$ by (9). Indeed the bits in $P$ are supplied. For any other index the conditional entropy contribution on $i\in G$, weighted by its probability, is at most $`\mathsf H(B_i\mid X_i,D_P)`$, by first revealing membership in $G$ and then using that $`X_i`$ is available on this event. Sum over the indices, noting $m/b=O(1)$. The same bound holds using $`D_Q`$ instead.

The two observations satisfy

~~~math
                       I(D_P;D_Q\mid W_1,G)\ll R .                  \tag{10}
~~~

First remove the label bits at cost $O(R)$ by (8). The unknown letters are the two disjoint subwords $`V_P,V_Q`$ of $`W_2`$ at the slots of $P,Q$. Given $G$, their mutual information is $O(R)$ by (7) applied to the two blocks and their union, since the main terms cancel. Conditioning further on $`W_1`$ increases it by at most $`I(W_1;W_2\mid G)=I(W_1;W_2\mid K)`$, bounded by (6). This proves (10).

For arbitrary variables, the entropy of $J$ is at most $`I(D_P;D_Q)+\mathsf H(J\mid D_P)+\mathsf H(J\mid D_Q)`$ by the chain rule. Apply this conditionally on $`W_1,G`$. By (9)–(10), $`\mathsf H(J\mid W_1,G)\ll R`$. The same holds for the labels on $`W_2`$ given $`W_2,G`$.

The sum $`Z_{G\cap B}`$ is determined by $`W_1,J`$. It is also $`Z_B`$ minus the sum on the labeled slots of $`W_2`$. Hence it costs $O(R)$ given either side and the interleaving. Apply the same chain rule inequality to the two sides given $G$, and use (6). Finally the interleaving is independent of this sum given $K$, which costs at most $\ln(m+1)$. This proves (3).

## Returning to the prime cycle

Take the alphabet of $N=2n$ signed positions with values $\pm x^i$. The quantity $E$ is $o(S)$ on the retained bands. To see this, first fix $`0<v\le1`$. For each choice of signs use the [independent list estimate (10)](what-a-partial-word-reveals-about-a-return.md#costs-on-a-single-interval) with $c=1/v$. It gives
$`-\ln\|q_j\|_{1/(1-v)}\ge\Phi(j,v)-o(S)`$
for the fixed signs, uniformly by passage to convergent subsequences of $j/S$. When $j=o(S)$ the bound is trivial to this precision. Averaging the signs preserves the bound by the triangle inequality for norms. Since the negative log norm is nondecreasing in $v$ and $\Phi(j,v)$ is $S$-Lipschitz, a finite mesh gives the result, using equality at zero.

For independent uniform signed letters, the event of balance and return has negative log probability $\Phi(m,1)+o(S)$ by the [return exponent](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers) and the central binomial coefficient. Thus a return with the two original lists uniformly interleaved satisfies the word deficit bound required for $L=o(S)$. This proves (1). The same argument works under any change of the original return law of relative entropy $o(S)$, by keeping the interleaving uniform. The original lists are recovered by reading each sign in order.

### One dictionary before sampling

For (2) let a word admit all the outputs $`Z_{G\cap B}`$ with $`Z_G,Z_B\in T`$. Work with the original return probabilities. Go through the possible output values once. For each value take as much still unassigned probability as possible from words admitting it, up to $e^{-\epsilon S}$, and assign this mass to that value and witnessing selections. Splitting a word's mass is allowed. Put all values reaching the cap into $D$. There are at most $e^{\epsilon S}$. Every word admitting an output outside $D$ has used all its mass by the end.

If the total assigned mass were $e^{-o(S)}$ along a subsequence, normalize this assignment to a joint law of a word and two selections. Its word marginal has relative entropy $o(S)$ from the original return, by the density bound. The two selected sums have entropy at most $`\ln|T|=o(S)`$. Yet every output atom has mass at most $e^{-\epsilon S+o(S)}$, contradicting (1) for this changed law. This proves (2).

### A sufficient positive estimate

For example, take $m=2\lfloor S/4\rfloor$ and $`T=\{0\}`$. If for some $\epsilon,\eta>0$ **every** dictionary of at most $\exp(\epsilon S)$ residues misses an intersection on at least an $\eta$ fraction of returns, the pair violates (2) for large $n$. It would suffice to obtain this at one minimizing pair for one width in each of a set of dyadic bands with divergent reciprocal sum of the band indices, since the [exceptional indices](linear-masks-throughout-almost-every-dyadic-band.md#statement-at-the-original-bit-length) have convergent reciprocal sum. The estimate (3) constrains intersections but does not produce this many distinct outputs.
