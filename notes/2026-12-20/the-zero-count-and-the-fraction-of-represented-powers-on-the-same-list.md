# The zero count and the fraction of represented powers on the same list

## One numerical prediction

Use the [fixed-length experiment](a-fixed-list-and-the-subsets-that-represent-a-single-power.md#integer-counts-on-a-single-list). At an odd $n$-bit prime and a multiplier of order at least $n$, let $q$ be the first disjoint factorial crossing. Fix $1<\lambda\le2$ and $k=2\lfloor\lambda q\rfloor$. Give an ordered list $w$ of $k$ positions probability proportional to the square of its number $B$ of balanced zero signings, allowing repeated positions. Choose any such signing. Among subsets of its slots let $A_i$ count those with signed sum $(x^i,1)$ in $\mathbb F_p\times\mathbb Z$. The count for zero is $B$. Define

~~~math
               \alpha(w)=\frac1n\#\{i:2A_i>B\}.
~~~

**Theorem.** On the sequence forced by failure of uniform exponential growth, with $q\to\infty$ and $q/n\to0$,

~~~math
    \boxed{\displaystyle
       \mathbb E\left|
        \frac{\ln B}{2q}-(2\ln2-1)\alpha(w)
                    \right|\longrightarrow0.}                         \tag{1}
~~~

The same conclusion holds with $\alpha(w)$ replaced by $\sum_i A_i/(nB)$, by the single-target case of the fixed-length theorem. The absolute value in (1) is taken **before** averaging over lists. At $\lambda=3/2$ the fraction is between $1/2-o(1)$ and $3/4+o(1)$ with high probability. Formula (1) specifies the log count throughout that interval without assuming concentration of the fraction around a particular value.

In particular a positive absolute lower bound on the expectation in (1), just at $\lambda=3/2$ for all sufficiently large $q$ and sufficiently small $q/n$, would imply uniform exponential growth. That separation is open.

## Entropy after conditioning on an event of lists

Use the units and widths of the [coefficient calculation (3)](a-fixed-list-and-the-subsets-that-represent-a-single-power.md#extracting-a-single-coefficient). Keep $H$ for the log Mahler measure and $M=nH\sim2q$. Put $L=k/M\to\lambda$. Every modular equality of the lengths used here lifts by the [norm bound](recovering-the-end-gaps-at-a-moving-integer-crossing.md#varying-the-width).

Condition the list on any event depending only on its multiset of positions with probability bounded away from zero. All expectations in the proof until the last paragraph use this conditioning. Given the list sample **three** independent uniform balanced zero signings. Let $W_j$ record the positions and the first $j$ signs in order. For $j=2$ we can equally use any pair of the three. Write $\mathsf H$ for entropy in nats. The pair is uniform on the allowed signed words. Thus

~~~math
 \begin{aligned}
       \mathsf H(W_2)&=k\ln(2nL)-k+o(M),
    \\ \mathsf H(W_1)&=\mathsf H(W_2)-\mathbb E\ln B,
    \\ \mathsf H(W_3)&=\mathsf H(W_2)+\mathbb E\ln B .
 \end{aligned}                                                       \tag{2}
~~~

Indeed before conditioning there are $(4n)^k Z_k$ words with two signings and $\ln Z_k=k\ln(L/2)-k+o(M)$. The event costs $O(1)$ in log count.

Use a common short prefix $A$ of the full word and the law $P$ of the next letter given $A$. Write $P_j$ for its projection to $j$ signs and the position. A direction at a position is a sign vector up to simultaneous negation. Count a direction as active if its two orientations together have conditional probability at least $a/n$, where $a>0$ is small. Denote the number of active directions at $i$ for the projection by $s_{ji}$. We will use

~~~math
 \begin{aligned}
       \mathsf H(W_j)&\le k\mathbb E\mathsf H(P_j)
                         -M\mathbb E d_j+o(M),
      \\ d_j&=\frac1n\sum_i c_j(s_{ji}),\qquad
          c_1(s)=c_2(s)=s,\quad c_3(s)=s-\binom{s}{2}/6 .
 \end{aligned}                                                       \tag{3}
~~~

Here errors are understood by taking limits at fixed parameters first, then making the entropy error and $a$ arbitrarily small. The prefix length is a small **positive fraction** of $k$ at fixed parameters.

We detail the application of the [exchangeable block bounds (6)–(7)](the-real-moments-between-one-and-three-signings.md#entropy-of-the-ordered-signings). The full word is exchangeable and has entropy at least $k\ln n-O(M)$ by (2). Thus its one-letter conditional entropies have bounded variation through $k/2$. For any small $\kappa>0$ take adjacent prefix and block lengths $r,t$ with $r/t\le\kappa$, $r+t\le k/2$, both bounded below by a positive multiple of $k$ at fixed $\kappa$, and conditional entropy drop at most $\kappa$ across the block. Use sufficiently many disjoint intervals with endpoints in geometric progression. Keep all three signs in the prefix even when projecting. The projected sum of the block is known from the prefix and projected suffix by the zero total. Hence we can subtract its conditional entropy when bounding the entropy of block and suffix by subadditivity given the prefix. Recording the full prefix instead of charging it the projected one-letter entropy costs $O(r)$.

For the block sum the [independent probe estimate](the-real-moments-between-one-and-three-signings.md#what-each-active-direction-contributes) uses exchangeability, the entropy drop and an embedding bound depending only on the number of letters, so repeated positions are allowed. For each active projected direction choose a full letter of mass at least $a/(8n)$ above it. For one or two signs the projected directions are linearly independent. For three signs choose two of the four directions to span a plane, retain those two where active and one outside where available. Averaging over the six planes loses $\binom{s}{2}/6$ at a site with $s$ active directions. This gives (3) simultaneously for the finitely many projections by choosing $\kappa$ small enough after $a$ and the desired error. As in the probe estimate we may pass to a further subsequence of any subsequence.

## Equality forces a conditional distribution

For any pair form a finite measure $Q$ on its oriented letters. Give each orientation in an active direction mass $1/(2nL)$ and each other orientation mass $a/(2nL)$. For the pair projection put

~~~math
      \mathcal D(P_2,Q)=
            \sum_z\big(P_2(z)\ln(P_2(z)/Q(z))-P_2(z)+Q(z)\big).
~~~

The mass of $P_2$ on inactive directions is at most $2a$. The total mass of $Q$ is $d_2/L+O(a)$. Expanding the divergence gives

~~~math
     \mathsf H(P_2)=\ln(2nL)+d_2/L-1
                   -\mathcal D(P_2,Q)+O(a\ln(1/a)).
~~~

In (3) the $d_2$ term cancels exactly since $k=LM$. Comparing with (2) forces $\mathbb E\mathcal D(P_2,Q)=o(1)$ in the indicated limits. The scalar inequality $u\ln(u/v)-u+v\ge(\sqrt u-\sqrt v)^2$ and Cauchy–Schwarz give $\mathbb E\sum_z|P_2(z)-Q(z)|=o(1)$ since both masses are bounded. Dropping the inactive part of $Q$ costs $O(a)$. In particular

~~~math
     \mathbb E|d_2-L|=o(1),\qquad
             \mathbb E\mathsf H(P_2)\le\ln(2nL)+o(1).                \tag{4}
~~~

Write $s_i=s_{2i}$ for the first pair. The scaled conditional position mass $`nL\,P(\text{position }i)`$ differs from $s_i$ by $o(1)$ on average over the prefix and a uniform position. Hence the active counts of the other two pairs agree with $s_i$ except on a fraction tending to zero in mean.

## Reading the fraction of double positions

For the first pair call an agreement of signs color $+$ and a disagreement color $-$. Denote the active direction indicators by $e_{i,+},e_{i,-}$, so $s_i=e_{i,+}+e_{i,-}$. We show

~~~math
          \mathbb E\left|\frac1n\#\{i:s_i=2\}-\alpha(w)\right|=o(1).
                                                                        \tag{5}
~~~

Take the offsets $D$ from the [two aligned sets](a-fixed-list-and-the-subsets-that-represent-a-single-power.md#two-sets-of-aligned-phases) and $b=H|D|\to\infty$. For uniform $i$ let $Y_{i,c}$ count all visits of color $c$ to $i+D$, divided by $b$. Then each $Y_{i,c}$ tends in mean distance to $`\{0,1\}`$. Indeed before conditioning on the list event, repeat the [marked-slot calculation (8)](a-fixed-list-and-the-subsets-that-represent-a-single-power.md#marking-visits-without-changing-the-length) with no target insertion. For a marked visit of color $c$ restrict the sum to $C_1$ or $C_2$ on the translate according to its color. The corresponding average is close in mean to $I_{1i}$ or $I_{2i}$ by the individual phase estimates there. Thus the expectation of $Y_{i,c}^2(1-Y_{i,c})^2$ tends to zero. Also $Y_{i,+}+Y_{i,-}=X_i$ in the notation of that proof, so its nearest integer in $`\{0,1,2\}`$ equals two precisely when $2A_i>B$ up to an event of probability $o(1)$. Both estimates persist on conditioning.

The prefix alone predicts both bits at a uniform position. Write $\rho=r/k$. Divide its color count in $i+D$ by $\rho b$ and round to the nearest bit $U_{i,c}$. Conditional on the full multiset of signed letters this count is hypergeometric. The mean squared difference before rounding from $Y_{i,c}$ is at most $\mathbb E Y_{i,c}/(\rho b)=o(1)$, since $\rho$ stays positive at fixed parameters and the average of the two counts together is $L$. The remaining count divided by $(1-\rho)b$ has the same approximation. Taking its conditional expectation given the prefix and $i$ yields

~~~math
        \mathbb E\left| \frac{k}{b}\sum_{h\in D}P_2(i+h,c)
                                           -U_{i,c}\right|=o(1).
~~~

Here $P_2(j,c)$ sums both orientations. By the approximation to $Q$ and $k/b=nL/|D|$, we can replace the term before $U_{i,c}$ by $|D|^{-1}\sum_{h\in D}e_{i+h,c}$. For a bit $U$ the distance to $U$ of an average of bits equals the average of their distances to $U$. Thus for a common uniform $h\in D$, both indicators at $i+h$ agree with the respective prefix bits at $i$ with probability tending to one. Their product therefore agrees with the indicator of $2A_i>B$ in mean. Averaging over $i,h$ proves (5), since translating all the positions permutes them.

## Two opposite bounds for the log count

Write $\bar\alpha=\mathbb E\alpha(w)$. The expected fractions of positions with one and two active pair directions are $L-2\bar\alpha+o(1)$ and $\bar\alpha+o(1)$ by (4)–(5). Every such position contributes one to the count of active single directions. At a position with one active pair direction, the triple has at least one active direction outside a negligible exceptional set, since the scaled position mass is close to one.

At positions with two active pair directions, all three pairs have asymptotically uniform sign law on the four oriented choices, in mean over those positions with normalization $1/n$. This follows from the approximation to $Q$ for each pair and the scaled position mass being close to two. The four triple directions are indexed by $(\sigma_1\sigma_2,\sigma_1\sigma_3)$. The expectations of these two bits in sign notation and of their product are exactly the three pair correlations. All vanish in mean absolute value on these positions, so the four probabilities are close to $1/4$ by Fourier inversion on two bits. In particular all four directions are active except on a fraction tending to zero, since $a$ is arbitrarily small. Using $c_3(4)=3$ gives

~~~math
       \mathbb E d_1\ge L-\bar\alpha-o(1),\qquad
       \mathbb E d_3\ge L+\bar\alpha-o(1).                            \tag{6}
~~~

The conditional probability of drawing a double position, averaged over the prefix, is $2\bar\alpha/L+o(1)$. There the second sign costs $\ln2+o(1)$ in entropy given the position and first sign, by uniformity of the pair. The third sign costs at most $\ln2$. At single positions the third sign is determined by the first up to a vanishing error by the active direction of their pair. Positions of type zero have vanishing total mass. These estimates use continuity of entropy only on fixed sign alphabets, with the position given. Thus

~~~math
 \begin{aligned}
    \mathbb E\mathsf H(P_1)&\le \mathbb E\mathsf H(P_2)
                               -(2\bar\alpha/L)\ln2+o(1),
   \\ \mathbb E\mathsf H(P_3)&\le \mathbb E\mathsf H(P_2)
                               +(2\bar\alpha/L)\ln2+o(1).
 \end{aligned}                                                       \tag{7}
~~~

Insert (4), (6) and (7) into (3). The first-sign inequality and (2) give $\mathbb E\ln B\ge M(2\ln2-1)\bar\alpha-o(M)$. The third-sign inequality and (2) give $\mathbb E\ln B\le M(2\ln2-1)\bar\alpha+o(M)$. The bounds hold for every conditioning event as above.

Return to the original law. If the signed discrepancy in (1) stays above any fixed positive tolerance with probability bounded away from zero on a subsequence, condition on this multiset event. The two bounds contradict the resulting positive discrepancy since $M\sim2q$. The same argument excludes a negative discrepancy. Since $0\le\ln B\le k\ln2$, convergence in probability gives (1).
