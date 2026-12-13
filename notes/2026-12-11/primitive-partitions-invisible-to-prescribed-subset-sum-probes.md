# Primitive partitions invisible to prescribed subset-sum probes

Fix a list of nonzero elements of an abelian group. A signed word assigns a sign to each occupied site. A primitive part has signed sum zero and every proper nonempty subset has nonzero sum. A probe is a subset of the sites. Given a signed word and a partition of its occupied sites, a probe reports the signed sum it sees in **each** part. Fix any collection of probes in advance. Two sites have the same signature if they belong to exactly the same probes.

There is a signed word with many complete primitive zero partitions on which **every reading of every prescribed probe is zero**. The loss in the logarithm of the partition count per input site is bounded by the entropy of the signature of a uniform site, up to a term tending to zero under the conditions below. The partitions can all have the same number of parts, so the complete lists of readings agree even when their lengths are reported. The word is chosen after the probes.

## A finite estimate

Write $`n`$ for the list length, $`K`$ for its number of ordinary binary subset sums, $`h=(\ln K)/n`$ and $`\ell=\ln(1/h)`$. Assume every nonempty signed return uses at least $`g\ge2`$ sites. Write $`p_c`$ for the fraction of sites in each nonempty signature class, $`r`$ for the number of these classes and $`H=-\sum_c p_c\ln p_c`$. Use natural logarithms. For $`0<h<\eta<1`$, put

```math
 t=\sum_{p_c\lt h/\eta}p_c,\qquad s=\ln(1/\eta).
```

There is a word with $`Z`$ complete primitive partitions as above satisfying

```math
 \frac{\ln Z}{n}\ge
   (1-1/g)(\ell-H)+\ln C_*-\omega(\eta)-ts
        -\frac{\ln(n+1)}n,
 \qquad C_*=0.0465025\ldots>1/22 .
```

Here $`\omega(\eta)\to0`$ as $`\eta\downarrow0`$, uniformly over the lists, probes and $`g`$. The fraction of unoccupied sites is at most

```math
       \min\{rh/\ln2,\;t+\eta/\ln2\}.
```

The input for the proof is the finite counting inequality for a list with binary rate $`x`$ and minimum signed-return size $`g`$. It supplies a word occupying at least a fraction $`1-x/\ln2`$ of the list. Its logarithmic partition count per input site is at least $`(1-1/g)\ln(1/x)+\ln C_*-\omega(\eta)`$ whenever $`x\le\eta`$. To check the uniform constant, set $`q=1/5`$ and $`\theta=2q(1-q)`$ in that inequality. At each fixed $`0<\gamma<\gamma_*=\ln2-H_2(q)`$, with $`H_2`$ the binary entropy, the error tends to zero as $`x\to0`$ uniformly in $`g`$. The constant inside the factor $`1-1/g`$ is $`\ln\gamma+(1-\theta)\ln(1-\theta)/\theta<0`$. Its contribution is at least that same constant. Including $`-\gamma/\theta`$ gives a constant tending to $`\ln C_*`$ as $`\gamma\uparrow\gamma_*`$. First fixing $`\gamma`$ and then taking the supremum of the error over $`x\le\eta`$ proves the asserted uniform modulus. [Finite counting inequality and exact constant](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md#a-finite-counting-inequality)

Apply this inequality separately on each class with $`p_c\ge h/\eta`$. Its binary support is at most $`K`$, so its own binary rate satisfies $`x_c\le h/p_c\le\eta`$. The minimum size of any signed return is still at least $`g`$. On each smaller class, repeatedly choose a signed return on unused sites and fix a primitive refinement until the remaining list has distinct binary sums. Such a class also leaves at most $`\ln K/\ln2`$ sites unused, including when it contributes the empty word. Combine the words on disjoint classes. Every chosen part is entirely inside or entirely outside each probe, so its reading is zero. Partition choices multiply.

Summing $`p_c\ln(p_c/h)`$ over all classes gives $`\ell-H`$. Each omitted class contributes at most $`p_c s`$. The heavy classes have total mass at most one, and $`\ln C_*-\omega(\eta)<0`$, so they contribute at least that constant altogether. This gives the counting estimate before the last term. Pigeonholing the number of parts costs a factor at most $`n+1`$. For occupancy, each class omits at most $`nh/\ln2`$ sites. Alternatively the heavy classes omit at most a fraction $`\eta/\ln2`$ of their sites, and the smaller classes have total mass $`t`$.

For a fixed signed word $`W`$ the same cell decomposition is necessary. A zero probe reading on a primitive part forces the selected portion to be empty or the entire part. Thus the exact count of invisible complete partitions, before fixing their number of parts, is $`\prod_c Z(W|_c)`$, where $`Z`$ counts ordinary complete primitive partitions and the empty word has count one. In particular such a partition exists exactly when every signature class has total signed reading zero, since a zero word always has a primitive refinement.

## How many probes can be prescribed

Suppose $`h\to0`$ and $`\ell/g\to0`$. If $`H=o(\ell)`$, take $`s=\sqrt{\ell/(1+H)}`$ and $`\eta=e^{-s}`$. Then $`s\to\infty`$ and $`t\le H/(\ell-s)`$, because each site in a small class contributes at least $`\ell-s`$ to its signature information. Consequently $`ts=o(1)`$. If instead $`rh\to0`$, take $`\eta=\sqrt{rh}`$. Now $`t\le rh/\eta`$ and again $`ts=o(1)`$. In either regime the word occupies $`(1-o(1))n`$ sites and

```math
             Z^{1/n}\ge\frac{(C_*-o(1))e^{-H}}{h}.
```

For $`k`$ probes, $`r\le2^k`$ and $`H\le k\ln2`$. At fixed $`k`$ the lower bound is eventually at least $`1/(22\cdot 2^k h)`$ per input site and the missing fraction is at most $`2^k h/\ln2`$. The condition $`rh\to0`$ also permits growing $`k`$ with $`2^kh\to0`$. A collection of any cardinality with small realized signature entropy is covered by the first regime. In particular, if $`H=o(1)`$, the strict margin $`C_*>1/22`$ preserves the full $`(1/(22h))^n`$ lower bound with identical zero transcripts.

## Consecutive powers at the original prime width

Assume Lehmer fails. Prescribe stage scales $`a_j\downarrow0`$, any diverging minimum signed-return sizes $`g_j`$ with $`\ln(1/a_j)/g_j\to0`$, and any diverging span cap $`f(n)`$. At stage $`j`$ the prime realization gives a native unit $`\alpha_j`$ with limiting binary rate $`b_j\in[a_j,2a_j)`$ and the required signed girth. For a positive-relative-density set of primes it supplies a multiplier $`y`$ of order greater than $`p^{1/3}`$ with the same signed girth at $`n=\lfloor\log_2p\rfloor`$, and with binary rate $`h_p\to b_j`$ as the prime increases at fixed stage. Choose a finite native width $`N=N_j`$ with native rate $`h_N/b_j=1+o_j(1)`$. Here and below the prime threshold at a fixed stage may be increased. [Construction and prime transfer](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md#realizing-the-two-size-restrictions-at-primes)

After the prime and multiplier have been chosen, prescribe arbitrary probes on the actual prime sites. Let $`H_p`$ and $`r_p`$ be their global signature entropy and number of realized signatures. If $`H_p=o(\ln(1/h_p))`$ or $`r_ph_p=o(1)`$ along the stages, there is a word on $`(1-o(1))n`$ sites, with every counted part of span at most $`f(n)`$, and a common number of parts, for which all probe readings vanish and

```math
             Z^{1/n}\ge\frac{(C_*-o(1))e^{-H_p}}{h_p}.
```

For a uniform statement one may prescribe bounds $`A_j=o(\ln(1/a_j))`$ and allow all probes with $`H_p\le A_j`$. Alternatively prescribe $`R_j a_j\to0`$ and allow all probes with $`r_p\le R_j`$. The prime sets and multipliers are chosen independently of the probes.

To prove this, divide the prime list into consecutive intervals of length $`N`$ and one possibly incomplete tail of fraction $`d<N/n`$. Omit the tail. Every full interval has binary support at most $`e^{Nh_N}`$, by reduction from the native interval and multiplication by a power of $`y`$. Within each full interval use its own signature frequencies $`p_{I,c}`$ and keep the classes with $`p_{I,c}\ge h_N/\eta`$ in the finite counting inequality. Fill the smaller classes by the same fixed refinements. These independent constructions fix one word on the prime list and enforce the span bound once $`f(n)\ge N`$.

Write $`\ell_N=\ln(1/h_N)`$. Let $`t'`$ be the fraction of the original width in the small classes of the full intervals. If $`I`$ indicates the interval containing a uniform original site, including the tail as one interval, conditioning reduces signature entropy. Hence the sum of the local entropies weighted by their full-interval fractions is at most $`H_p`$. The argument for the finite estimate now gives

```math
 \frac{\ln Z}{n}\ge
 (1-1/g_j)\big((1-d)\ell_N-H_p\big)
 +\ln C_*-\omega(\eta)-t's-\frac{\ln(n+1)}n .
```

Only one pigeonhole for the total number of parts is needed after multiplying the counts. We have $`t'\le H_p/(\ell_N-s)`$ by conditional entropy and also $`t'\le r_p h_N/\eta`$ by counting classes in each interval. The missing fraction is at most $`d+\min\{r_p h_N/\ln2,\;t'+\eta/\ln2\}`$. Increase the prime threshold so that $`d=o_j(a_j)`$, $`h_p/b_j=1+o_j(1)`$, and $`\ln(n+1)/n=o_j(1)`$. Then $`|\ell_N-\ln(1/h_p)|=o_j(1)`$ and $`d\ell_N=o_j(1)`$. The two preceding choices of $`\eta`$, now with $`h_N`$ as reference rate, show that all losses beyond $`H_p`$ and $`\ln C_*`$ tend to zero in the logarithm per original site. In particular at fixed $`k`$ the resulting occupancy is $`1-O(2^k h_p)`$.

The interval estimate also holds with $`H_p`$ replaced throughout by $`\bar H=\sum_I(N/n)H(p_{I,\cdot})`$, summing only over full intervals. This can preserve the full rate for many distinct physical cuts. If the joint signature changes between adjacent sites at $`B`$ boundaries, at most $`B`$ full intervals contain an internal change. Thus $`\bar H\le (BN/n)\ln N`$, even when the global signature entropy is large. For each fixed stage, any prescribed $`B=o(n)`$ makes this upper bound tend to zero as the prime increases. Along the stages one can take the prime large enough for $`\bar H=o_j(1)`$. The bound $`(1/(22h_p))^n`$ then holds with every prescribed reading zero. Equivalently one can omit the intervals meeting a boundary, at a cost of at most $`BN`$ sites, and apply the unchanged finite construction on the others.

This construction applies when the masks are prescribed before the word. Choosing a probe after seeing the signs changes the conclusion. At a positive real radix, the probe consisting of all positive sites reads a strictly positive sum on every primitive zero part, since each such part contains both signs. This reading remains nonzero at a reduction preserving binary endpoint equalities. A matching upper bound on the number of primitive partitions of the consecutive powers remains open.
