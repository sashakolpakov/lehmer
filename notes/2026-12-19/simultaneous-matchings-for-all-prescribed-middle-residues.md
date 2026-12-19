# Simultaneous matchings for all prescribed middle residues

We give a version of the [interval theorem](almost-linear-contraction-of-binary-projection-deficits.md#prescribing-actual-coefficients-with-fewer-colors) with control of the probability law at **both ends** of every change. The price is a smaller modulus. We can sample one table of pairs of outside words, use any two entries as the start and end of a change, and add changes as integer vectors along any path through the table.

## A common law for every change

Fix a nonzero multiplier $x$ at a prime $p$. Let $b$ be the entropy in nats of the fair binary sum on the first $N$ powers, divided by $N$. Let $\Omega$ be the pairs of binary words on $[-N-d,-d)$ and $[2d,2d+N)$ with uniform probability $U$. For $\omega\in\Omega$ write $A(\omega),B(\omega)$ for their readings at $x$. Take $d\to\infty$, $N/d\to\infty$, a positive integer $L$ and $m=2^r$, $r\ge1$. Suppose

~~~math
     Lm^2 b=o(1),\qquad s=\max(1,\lceil C Lm^2 b d\rceil),\qquad
     I=[s,d-s),\qquad G=(\mathbb Z/m\mathbb Z)^I
~~~

with a sufficiently large absolute $C$.

**Theorem.** There is a subprobability measure $\pi\le U$ of mass $\tau\ge1-Crd\exp(-cL)$. When $\tau>0$ we can draw a random table

~~~math
                    (\omega_g,Z_g)_{g\in G},
        \qquad \omega_g\in\Omega,\qquad
             Z_g\in[0,2L(m-1)]^d\cap\mathbb Z^d
~~~

such that $Z_g|_I\equiv g\bmod m$ and both

~~~math
        A(\omega_g)+Z_g(x),\qquad B(\omega_g)+Z_g(x)
~~~

are constant throughout the table. Here a vector denotes the polynomial of its coefficients in increasing order. For $g$ sampled uniformly and independently of the table, $\omega_g$ has law $\pi/\tau$.

Thus $\omega_g\mapsto\omega_{g-y}$ gives a coupling with the **same two marginals** $\pi/\tau$ for each request $y$. The common increase is $z(x)$ with $z=Z_g-Z_{g-y}$, so $`\|z\|_\infty\le2L(m-1)`$ and $z|_I\equiv y\bmod m$. The group acts on the table with its marked index. On forgetting the table one obtains couplings. The exterior pair alone need not determine an action.

There are also deterministic replacements. There is a single $\Omega_0\subseteq\Omega$ of uniform probability at least $1-2(1-\tau)$ on which **for every** $y$ a replacement map exists having at most two preimages per output, with the same height bound. Indeed take the points where $\pi(\omega)\ge U(\omega)/2$. For a fixed $y$ every subset $S$ of these starts sends at least $|S|/(2|\Omega|)$ mass through the coupling multiplied by $\tau$, and each output receives at most $1/|\Omega|$. Duplicating each output gives Hall's condition. Project a matching back to $\Omega$ and choose one witnessed displacement for each edge.

## Rows sharing one binary word

Use two independent groups of rows. Each group has $2L$ candidate rows for every digit $0\le l\lt r$. A row at digit $l$ uses $2^l$ distinct colors, hence there are $K=4L(m-1)$ colors in total. Assign each chunk

~~~math
           [2di,2di+d),\qquad
           2\le |i|\le\lfloor N/(2d)\rfloor-1
~~~

independently and uniformly to one color. Give the chunks independent fair bits. In each row take a fresh independent fair binary word $V$ of width $w=d-s$. For every color of that row record the two readings on its exterior chunks with the **same** $V(x)$ added to each. The rows use disjoint colors.

At fixed coloring let $D$ for a row be $w$ minus its conditional entropy in bits of $V$ given those records. By the [chunk thinning calculation](prescribing-chosen-residues-with-disjoint-binary-replacements.md#independent-rows-with-room-for-translations) the expected information per color is at most $16Kdb/\ln2$ bits. The observations are independent given $V$ and the coloring, so information in all the records of this row is at most the sum. Thus $\mathbb E D\ll 2^l Kdb$ over colorings.

Sum the mean of $D$ over each batch of $2L$ candidates, adding over both groups and all digits. Its expectation is $O(m Kdb)$. Fix a coloring attaining this bound. In each batch separately retain $L$ rows with smallest $D$. Each retained row has

~~~math
                         D\ll Lm^2 d b .
~~~

This choice uses only the coloring. The retained rows are independent.

Independently translate each retained row, including all its chunks and $V$, by a uniform integer $t$ from zero through $s$. The shifted chunks stay disjoint and inside the required intervals. Fill all unused outside sites with fresh independent fair bits. The resulting exterior pair has law $U$. Reveal the records of the retained rows, their shifts and the unused bits. Call these data $J$. Conditional on $J$ the rows are still independent.

## Near uniformity followed by a pointwise bound

In each group separately form the integer vector

~~~math
           S=\sum_{l=0}^{r-1}2^l\sum_{a=1}^L X^{t_{l,a}} V_{l,a}(X).
~~~

It is supported on $[0,d)$. Write $\mu$ for the conditional law of $S|_I\bmod m$ given $J$. We claim

~~~math
      \mathbb E\big[\log_2 |G|-\mathsf H(\mu)\big]\ll rd\exp(-cL).      \tag{1}
~~~

For each row the [translation estimate](prescribing-the-actual-middle-coefficients-on-a-full-interval.md#translation-on-an-ordinary-interval) gives projection bound $D/(s+1)$ on $I$, below the required small constant by choice of $C$. The [exponential convolution estimate (10)](almost-linear-contraction-of-binary-projection-deficits.md#exponential-decay-in-the-number-of-rows) gives expected entropy deficit $O(d\exp(-cL))$ for the parity sum in each digit batch. For digit $l$ of the group sum, condition further on the full rows of all earlier digits. This fixes all carries and leaves the digit equal to that batch parity sum up to translation. The conditional entropy can only decrease on revealing the full earlier rows instead of their output digits. The chain rule proves (1).

Write $\mu_1,\mu_2$ for the two group laws and $\delta_i$ for their total variation distances from uniform on $G$. By Pinsker's inequality and (1),

~~~math
                  \mathbb E(\delta_1+\delta_2)\ll rd\exp(-c'L).
~~~

Let $Z=S_1+S_2$. Its conditional residue law is $`\nu=\mu_1*\mu_2`$. For **every** $g$ we have

~~~math
             \nu(g)\ge\frac{\lambda(J)}{|G|},\qquad
             \lambda(J)=(1-\delta_1-\delta_2)_+ .                     \tag{2}
~~~

Indeed replace each mass by its minimum with $1/|G|$. Each resulting function is the uniform density minus a nonnegative function of total mass $\delta_i$. Expand their convolution and drop the nonnegative cross term.

## Sampling the tables

Give $J$ weight $\lambda(J)$ times its original probability. This has total mass $\tau=\mathbb E\lambda(J)$ as claimed. Normalize when positive. For each $g$ draw one realization of the retained rows and exterior bits from the original conditional law given $J$ and $Z|_I\equiv g\bmod m$. These conditional laws exist by (2) for all records of positive new mass. They give $(\omega_g,Z_g)$. Summing the observations after translation shows that $A+Z(x)$ and $B+Z(x)$ depend only on $J$, since the word in each row appeared in exactly $2^l$ colors. The height follows by summing $2^l$ over the rows.

Before normalization, the mass given to any pair of data and residue is the original probability of those data times $\lambda(J)/|G|$, bounded by the original joint probability by (2). The remaining conditional law is unchanged. Thus the resulting exterior marginal before normalization is dominated by $U$. This is $\pi$ and proves the theorem.

## At the entropy minimizers

Use the [minimizing pairs and lift](prescribing-the-actual-middle-coefficients-on-a-full-interval.md#the-binary-replacement-theorem) with $n=2^j$, $N=2n$ and degree $d$ of the unit. Suppose $b=O((\ln j/j)^3)$. For any fixed $\epsilon>0$ choose $L=\lceil C_1 j\rceil$ and the largest power of two $m\le j/(\ln j)^{3/2+\epsilon}$. Then $s/d\ll d^{-1}+(\ln j)^{-2\epsilon}$ and $1-\tau\le\exp(-c_1j)$ for $C_1$ large since $\ln d=O(j)$. The [norm bound](a-power-bound-for-entropy-deficits-and-full-parity-ideals.md#returning-to-the-two-outside-words) lifts all the differences to the unit. They are the actual coefficient vectors in its power basis.

Consequently under $\pi/\tau$, **conditional on the difference of the two lifted readings**, the residues on $I$ of either reading are exactly uniform. Indeed the difference is constant on a table while the first reading modulo $m$ on $I$ is a fixed translate of $-g$. This also gives total variation distance at most $1-\tau$ between the original joint law of the difference and the first residue and the product of the original difference law with uniform. The two laws share a submeasure of mass $\tau$ by the conditional uniformity.

The integer multiples of $m$ in the displacements can depend on the marked index. Controlling these corrections remains necessary for an exact prescribed integer change.

## One translated integer box for almost all entries

We strengthen the table theorem when $L^2m^2 b$ tends to zero. Keep the same $s$ and take $L\ge10\ln(2rd)$. Put

~~~math
                  \eta=L^2m^2 b,\qquad
                  e=\eta^{1/4}+rd\,2^{-L}.
~~~

There is a table law as in the theorem with $\tau\ge1-O(e)$ and an integer vector $B$ depending on the table. Write $[a]_m$ for the representative in $[0,m)$ and set

~~~math
         T_i(g)=
             \begin{cases}
                 B_i+[g_i-B_i]_m & i\in I,
                 \\ B_i & i\notin I .
             \end{cases}
~~~

Then

~~~math
             \Pr\big(\|Z_g-T(g)\|_1>md\,\eta^{1/4}\big)\ll e           \tag{3}
~~~

for a uniform marked entry. Thus on average a fraction $1-O(e)$ of the table is within that error of **one** translated integer box. The offset is shared across the requests. This version uses the [comparison of sums of bits and the fair component construction](a-sparse-integer-correction-for-every-residue-request.md#a-comparison-for-sums-of-independent-bits) with the actual posterior laws of the shared rows.

For every fixed request $y$, the vector $T(g)-T(g-y)$ is zero outside $I$ and on $I$ has independent entries $y_i,y_i-m$ with respective probabilities $1-y_i/m,y_i/m$, using $0\le y_i<m$. This statement holds conditionally on the entire table and offset. The common coupling gives the correct residues everywhere on $I$ and has total absolute error at most $`2md\,\eta^{1/4}`$ from this random vector with probability $1-O(e)$.

One may also choose deterministic replacements for every request on the same $\Omega_0$ of uniform probability $1-O(e)$, with at most **three** preimages. For each request all but $O(e)$ of the starting probability has error at most $`2md\,\eta^{1/4}`$ from some such neighboring lift. The exceptional starts may vary with the request. To see this, restrict the coupling multiplied by $\tau$ to good edges as in (3) at both ends and starts in $\Omega_0$. After multiplying by $|\Omega|$ its row and column sums are at most one and its total is $(1-O(e))|\Omega|$. This yields a matching of at least that size. Indeed every subset of starts has at least its fractional mass in neighbors, so adjoining dummy outputs numbering the floor of the total unmatched mass (every Hall deficiency is integral) gives Hall's condition. On the remaining starts use the earlier map with two preimages per output.

### Coupling one group to an integer box

Use the two groups of $L$ retained rows per digit as before, with independent records and shifts. In each group we construct a random table indexed by $g\in G$, now allowing bad entries. The marginal at uniform $g$, including the bad entries, is the original law. Good entries have the desired residue and lie within $`md\,\eta^{1/4}`$ of a box with common offset $C$. The expected bad fraction is $O(e)$.

Given the records and shifts, expose the rows column by column. Use a common random seed for all $g$. At any site $i$ and level $l$ the active bits have conditional probabilities $p_a$ given their respective records and pasts. Write $\Delta_a=p_a-1/2$, $V_{i,l}=\sum_a\Delta_a^2$, and $D_{i,l}=\mathbb E V_{i,l}$ in a single ordinary posterior sample. The chain rule as in the [conditional bias estimate](a-sparse-integer-correction-for-every-residue-request.md#conditional-biases) gives

~~~math
        \sum_i D_{i,l}\ll L D,\qquad D\ll Lm^2db,
        \qquad \mathbb E\Delta_a^2\ll D/(s+1)\quad(i\in I).
~~~

The individual bound uses uniform translation. In particular $2\mathbb E|\Delta_a|\le1/2$ on $I$ for the chosen large constant in $s$. At any site, given the shifts alone, the active probabilities are independent across rows and have mean $1/2$. Hence the expected absolute value of $\sum_a\Delta_a$ is at most $\sqrt{D_{i,l}}$.

At $i\in I$ try the $L$ bits at each level in order, writing each as a fixed more likely value with probability $2|\Delta_a|$ and a fair bit otherwise. Stop at the first fair component, reserving it undrawn. If any level fails, mark this entry bad and finish the column according to the separate trials, giving every reserved bit an independent fair value. Continue the procedure at later columns. In a single level the unconditional failure probability is at most $2^{-L}$ by row independence. The expected number $k$ of initial fixed bits, including $L$ on failure, is at most $4\mathbb E|\Delta_1|$ by summing the probabilities of successive fixed prefixes.

When there is a reserved bit, let $A_{i,l}$ be the sum of the other $L-1$ bits. Couple this sum by a common uniform quantile to $C_{i,l}$ of law $\mathrm{Bin}(L-1,1/2)$, using a fresh independent uniform variable for each site and level shared across **all** table entries. Then sample the individual remaining bits conditionally on their sum. The reference $C_{i,l}$ depends only on the shared uniform variable. Define it also on failures. At a site outside $I$ omit the trials and couple the whole active sum in the same fashion to a fair binomial of its active length, which is determined by the shifts.

On a successful trial the sum of squared biases of the remaining bits, including fixed values, is at most $V_{i,l}+k/4$. The difference between their mean and $(L-1)/2$ is at most $|\sum_a\Delta_a|+k+\sqrt{V_{i,l}}$. The [bit sum comparison (3)](a-sparse-integer-correction-for-every-residue-request.md#a-comparison-for-sums-of-independent-bits) therefore gives

~~~math
    \sum_i \mathbb E\big[1_{\text{column succeeds}}|A_{i,l}-C_{i,l}|\big]
        \ll LD+\sqrt{dLD}.
~~~

Indeed the quantile coupling minimizes expected absolute difference by nesting the two threshold events at each integer. Outside $I$ the same estimate needs no fixed or reserved terms. The sum of the expected initial fixed lengths is $O(\sqrt{dD})$ by the one-row chain rule.

On a successful interior column put $A_i=\sum_l2^l A_{i,l}$, $C_i=\sum_l2^l C_{i,l}$. Choose the reserved bits to be the digits of $[g_i-A_i]_m$. At uniform $g$, the coordinate $g_i$ is fresh uniform independently of the past, the trials and the coupled sums. Hence the reserved bits are independent fair bits and the entire column has the original product law conditional on the past and records. This proves inductively the marginal assertion used above. At the end sample the outside bits from their actual conditional laws given the rows and records, with common seeds across the table. The two outside readings plus the group vector are constant in each group, even on failures.

The actual sum on the successful column is $A_i+[g_i-A_i]_m$. Its expected absolute difference from $C_i+[g_i-C_i]_m$, averaged over $g_i$, is exactly $|A_i-C_i|$. Indeed rounding upwards to a specified residue is monotone in the starting value and the two rounding errors have the same mean. Off $I$ use the unrounded weighted sums. Summing the last bound over levels with weights $2^l$ gives expected total error on entries without failures at most $O(md\sqrt\eta)$. Mark any entry with larger than $`md\,\eta^{1/4}`$ error bad. Markov's inequality and the failure bound yield the claimed mean bad fraction.

### Filling all missing entries while keeping the common offset

Fix the two group tables. Let $G_1,G_2$ be their good indices, with bad fractions $\delta_1,\delta_2$. Give the tables weight $\lambda=(1-\delta_1-\delta_2)_+$ times their original joint probability. Its mean is $1-O(e)$. When $\lambda>0$ choose $h_0$ uniformly in $G_2$, once for the whole new table. For entry $g$ use indices $g-h,h$ in the two groups. Set $h=h_0$ if $g-h_0\in G_1$. Otherwise choose $h$ uniformly among those with $h\in G_2$ and $g-h\in G_1$. There are at least $\lambda|G|$ such choices.

At fixed $g$ the chance of any specific $h$ is at most

~~~math
       \frac{1}{(1-\delta_2)|G|}
        +\frac{\delta_1}{1-\delta_2}\frac{1}{\lambda|G|}
             =\frac1{\lambda|G|}.
~~~

Thus for uniform $g$ the weighted pair of indices is dominated by two independent uniform indices. The exterior law before normalization is again dominated by $U$. Normalize and add the two vectors for each entry, filling unused sites as before. The resulting table has every required residue, height and constant-reading property.

Writing $S^2_{h_0}$ for the vector in group two, choose $B=C^1+S^2_{h_0}$ with $C^1$ the reference offset in group one. Wherever $h=h_0$, the desired estimate follows from the group one estimate since $S^2_{h_0}|_I\equiv h_0\bmod m$. The fraction of exceptions is at most $\delta_1$, whose expectation under the normalized weighting is $O(e)$. This proves (3).
