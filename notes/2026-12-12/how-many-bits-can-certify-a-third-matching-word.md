# How many bits can certify a third matching word

Consider three independent fair binary words and any fixed endpoint map on words of width $m$. The first two words have actually matched. A verifier holding those two words can exchange at most $b$ bits with someone holding the fresh third word. It must accept every genuine third match and may accept other inputs. Both parties know the endpoint map and any sampled primes and multipliers. Local computation has no cost. This includes interactive congruence tests in which the next requested reading depends on earlier answers.

Let $\mu(v)$ be the original endpoint probabilities on their finite support, set $C_j=\sum_v\mu(v)^j$, and let $p=C_3/C_2$ be the true conditional chance of a third match. Define
```math
           A=\sum_v\sqrt{\nu(v)\mu(v)},\qquad
           \nu(v)=\mu(v)^2/C_2 .
```
For $b\ge\lceil\log_2(m+1)\rceil$ the best possible acceptance probability $a_b$ obeys
```math
    \max\{p,2^{-b}A^2\}\le a_b\le
                     p+2\sqrt2(m+1)2^{-b}A^2 .                              \tag{1}
```
The lower bound holds at every budget. The numerator defining $A$ involves the endpoint sizes after the pair has genuinely matched. If the common value has been revealed to the first party, the same bounds apply. The fresh-word party has access to its own word and the transcript.

## Exact finite counting argument

Any deterministic interactive $b$-bit protocol partitions its inputs into at most $2^b$ full-transcript sets. Each transcript set is a rectangle in the pair-party and third-party inputs: fixing a transcript puts only individual restrictions on what each party had to send. One can more generally allow acceptance to be any union of $R$ rectangles and obtain the lower bound $A^2/R$. To check this even for overlapping rectangles, independently select a representative pair from its conditional word law at each endpoint $v$, and a representative third word from its conditional law there. For each $v$ assign the joint selection at that diagonal endpoint to one accepting rectangle, which exists by soundness. The sets $I_1,\ldots,I_R$ of assigned endpoints partition the support. For the representative table, every input pair indexed by $I_j\times I_j$ is accepted. Its acceptance probability under the independent label laws $\nu,\mu$ is therefore at least
```math
  \sum_j\nu(I_j)\mu(I_j)
      \ge\sum_j\left(\sum_{v\in I_j}\sqrt{\nu(v)\mu(v)}\right)^2
      \ge A^2/R .
```
Averaging over the representatives recovers exactly the word model in the question, also when the two selected endpoints coincide, since the representatives for the two parties were sampled independently. Soundness also gives $a_b\ge p$. The same lower bound applies to public randomness when the protocol is always sound.

For the upper bound partition the endpoints by the integer $\lfloor-\log_2\mu(v)\rfloor$. There are at most $m+1$ bands since a positive endpoint has mass at least $2^{-m}$. Compare the bands using $\lceil\log_2(m+1)\rceil$ bits sent from one party to the other. Within each band $I$ the likelihood ratio $\nu(v)/\mu(v)=\mu(v)/C_2$ varies by a factor at most two. Thus
```math
       \nu(I)\mu(I)\le\sqrt2\left(\sum_{v\in I}\sqrt{\nu(v)\mu(v)}\right)^2.
```
This follows from bounding $\nu(I)$ by the square root of the maximum likelihood ratio times the displayed sum and $\mu(I)$ by the reciprocal square root of its minimum times that sum. The probability the bands agree is at most $\sqrt2 A^2$. Use the remaining $r=b-\lceil\log_2(m+1)\rceil$ bits to compare hash values of the endpoints, accepting only if the bands and hashes match. A random uniform $r$-bit hash gives probability $2^{-r}$ of a hash match for unequal endpoints, so some deterministic hash has acceptance at most $`p+\sqrt2\,2^{-r}A^2`$. This proves (1). The output belongs to the receiving party; requiring an answer bit to be sent back changes the budget by one.

The prefactor in the upper bound can also be made absolute. Let $J\le m+1$ be the number of occupied bands and let $a_I=\sum_{v\in I}\sqrt{\nu(v)\mu(v)}$. If $R=2^b>J$, assign $s_I=\lceil(R-J)a_I/A\rceil$ disjoint symbols to each band. There are at most $R$ symbols in total. Hash independently and uniformly into the available symbols within each band. Sending one symbol now identifies both the band and its hash. The false acceptance probability averaged over hashes is at most
```math
         \sum_I\frac{\nu(I)\mu(I)}{s_I}
             \le\frac{\sqrt2 A^2}{R-J}.
```
Thus for $R\ge2(m+1)$ the factor $2\sqrt2(m+1)$ in (1) can be replaced by $2\sqrt2$. All the constructions preserve soundness for every choice of the hashes.

For smaller budgets one can coarsen the bands. When $R\ge2$, divide the interval $[0,m\log2]$ for $-\log\mu(v)$ into $J=\min(m+1,\lfloor R/2\rfloor)$ equal intervals, including the right endpoint in the last. The within-band likelihood-ratio factor is now at most $\exp(m\log2/J)$, so the allocation proof gives
```math
                   a_b\le p+2\exp(m\log2/(2J))A^2/R .
```
For every $b=b_m\to\infty$, however slowly, the extra exponential factor is $\exp(o(m))$.

## The critical rate at a fixed algebraic unit

Let $F$ be the minimal polynomial of a nontorsion algebraic unit, and take the native endpoint in $\mathbb Z[T]/(F)$. Write $h_s(F)$ for the limiting per-digit Rényi entropy of order $s>1$, in nats. It exists because the power sum of the distribution of two concatenated blocks is at least the product of the individual power sums: expand the convolution, using $(\sum a_i)^s\ge\sum a_i^s$ and invertibility of the shift multiplier. Thus the finite Rényi entropy is subadditive in width. From $A^2=(\sum_v\mu(v)^{3/2})^2/C_2$, equation (1) identifies the optimal decay rate when $b_m\log2/m\to c$ and $b_m\to\infty$:
```math
        \lim_{m\to\infty}\frac{-\log a_{b_m}}m
          =\min\{2h_3(F)-h_2(F),\ c+h_{3/2}(F)-h_2(F)\}.                   \tag{2}
```
In particular any diverging sublinear bit budget attains the entire exponent available to sublinear communication, $h_{3/2}(F)-h_2(F)$. The critical communication rate in nats per digit for preserving the actual native third-match exponent is precisely
```math
                       c_*(F)=2h_3(F)-h_{3/2}(F).                             \tag{3}
```

Let $H=\log M(F)$ and $I(H)=v\mathop{\rm arctanh}(v)-H$, where $v=\sqrt{1-e^{-2H}}$. The lattice support bound gives $h_{3/2}(F)\le\min(H,\log2)$, and the maximum native atom is at most $e^{-m I(H)}$. In particular $h_2(F),h_3(F)\ge I(H)$. The monotonicity of Rényi entropy gives $h_{3/2}\ge h_3$. Hence
```math
   2I(H)-\min(H,\log2)\le c_*(F)\le\min(H,\log2),\qquad
   0\le h_{3/2}(F)-h_2(F)\le\min(H,\log2)-I(H).                            \tag{4}
```
For $0<H\le\log2$, one has $I(H)>H/2$ by the power series and concavity estimate for $I$ up to $\log3$. For $H\ge\log2$ its monotonicity gives $2I(H)>\log2$. Therefore $`\inf_F c_*(F)>0`$ if and only if Lehmer's conjecture holds. Near zero, $I(H)=H-2H^2/3+O(H^3)$, so $`c_*(F)=H+O(H^2)`$ and sublinear communication can achieve at most $O(H^2)$ in the exponent, uniformly in the field degree. The linear-in-$`H`$ loss cannot be supplied by a bounded number of modular comparisons. [Maximum-atom bound and properties of its exponent](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Finite-packet transfer and archimedean support](what-bounded-congruences-and-prime-root-counts-miss-about-the-third-word.md)

For the actual degree-ten Lehmer unit, $H=0.1623576\ldots$ and $I(H)=0.1458784\ldots$. The true conditional third-match rate is at least $I(H)$ and every sublinear-bit verifier has rate at most $H-I(H)=0.0164792\ldots$. Attaining the full true rate requires at least $(2I(H)-H)/\log2=0.18668\ldots$ bits per digit. The decimals are numerical evaluations of the preceding explicit formulas.

The same limiting rates hold for $H<(\log2)/2$ if all three input words are required to be literally distinct and the verifier is only required to be sound on such matches. In the representative proof using the original pair-conditioned law, omit an endpoint whenever any two of its three sampled representative words coincide. At a value with $L_v=2^m\mu(v)$ words the omission probability is at most $3/L_v$. The expected discarded amount of the sum $A$ is at most $3\cdot2^{-m}\sum_v\sqrt{\mu(v)}/\sqrt{C_2}\le3\cdot2^{-m}|\mathop{\rm supp}\mu|$. Jensen on the remaining sum gives the lower bound $(A-3\cdot2^{-m}|\mathop{\rm supp}\mu|)_+^2/R$. In passing to the distribution conditional on all input words being distinct, the original conditional probability of literal repetitions is at most $2^{-m}/C_2+2^{1-m}=\exp[-(\log2-H)m+O_F(\log m)]$. This is negligible relative to the true match probability, which is at least $C_2\ge\exp[-Hm-O_F(\log m)]$. The discarded amount in $A$ is also negligible relative to $A\ge\exp[-(H-I(H))m/2-O_F(\log m)]$. The upper protocols are always sound even with repeats. This proves the extension, including the degree-ten example and the bounded-measure pairs near the gap.

## Sampled cubic primes and separate word computations

At any fixed source with $H<3/4$, sample $k\sim m/(4\log m)$ distinct primes from $[m^3,2m^3)$ at scalar roots of $F$. For all sufficiently large $m$ the observed partition is exactly its native partition. Otherwise the norm of a nonzero signed difference would be divisible by the product of the sampled primes, of logarithm $(3/4+o(1))m$, whereas its log absolute norm is at most $mH+(\deg F)\log m$. Thus (1)–(4) directly apply to the third-match experiment in such packets, including when the prime list and the entire scalar-root counts are given freely to the verifier. The model charges for information exchanged between separate word holders. An evaluator already holding all three words can compute the endpoint test directly.

There is also a three-party lower bound before any pair match has been imposed. The degree-ten polynomial has a planted triple of distinct binary words of length $l=12$ with the same native endpoint. In increasing exponent order one can use $000111111000$, $110000001110$, $011100000011$. Their differences from the first word are $F$ and $TF$. With any common length-$`m-l`$ prefix $u$, appending these respective suffixes gives another genuine distinct triple. Let a sound test cover the genuine triples by a union of $R$ wordwise rectangles, with any additional public data fixed independently of the sampled words. Assign the $2^{m-l}$ prefixes to covering rectangles. A rectangle assigned $s$ prefixes contains all $s^3$ independent prefix choices with those respective suffixes; these sets of triples are disjoint between assigned prefix classes. Jensen gives acceptance probability at least $2^{-3l}R^{-2}$ under three independent words, entirely on triples of distinct words.

Consequently an interactive protocol exchanging $o(m)$ bits cannot give positive width-exponential decay in the adaptive cubic test using only that transcript. With probability $\exp[-O(k)]$ all sampled prime fields admit eligible roots of the fixed polynomial, and the rectangle bound applies conditional on each such packet. In the experiment with independently selected marked multipliers there is an extra factor $P^{-k}\exp[-O(k)]$, where $P=m^3$. This proves a linear information requirement for an additional width-exponential saving above that root selection cost. The residue vector for each word in a cubic packet at this sampling order has $\Theta(m)$ bits of representation capacity. The bound concerns sound compression of the readings and does not establish the conjectured saving for the full experiment. [Explicit native triple and eligible cubic roots](how-much-common-agreement-three-words-can-collect-over-all-small-primes.md#counting-distinct-prime-fields-with-a-common-return)
