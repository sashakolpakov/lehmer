# How many positions carry a large binary fiber?

Let $M(S)$ be the largest number of binary words on $S$ with a common sum. Take $I$ uniform on the $b$-subsets of the first $n$ powers and use the setting of the [largest-fiber theorem](the-largest-binary-fiber-at-a-prescribed-loss-of-bits.md), allowing $v$ to approach one. In particular the binary equalities agree with those for a nontorsion algebraic unit of degree $f$ and log measure $H\to0$. Write $D$ for the log count per site in bits, $\rho=b/n$, $\Lambda=\ln(D/\rho)$ and $v=j/b$. We assume

~~~math
 D\ln2\sim H,\quad \Lambda\to\infty,\quad \Lambda=o(\ln(1/H)),\quad
 \frac{\Lambda(b-j)}{j}\to\tau\in(0,\infty],\quad \ln(1/v)=O(\ln\Lambda),\quad f\ln(4n)=o(j/\Lambda)
~~~

Put

~~~math
 \delta=\sqrt{\frac{1+\ln(1/v)+\ln\Lambda}{\Lambda}},\qquad
 j'=j-\delta j/\Lambda,\qquad
 L(I)=\min\{|S|: S\subseteq I,\ M(S)\ge 2^{j'}\}.
~~~

Condition on $`\mathcal B=\{M(I)\ge 2^j\}`$, so the minimum exists. For fixed $t>0$ write $`l_t=\lfloor j+t j/\Lambda\rfloor`$ and $J(t)=t-1-\ln t$.

**Theorem.** Write $w=\min(1,\tau)$. Both tails have the same rate function,

~~~math
 \begin{aligned}
  \ln\Pr(L(I)\le l_t\mid\mathcal B)&=-j(J(t)-J(w))+o(j) &&(0\lt t\lt w),
  \\ \ln\Pr(L(I)>l_t\mid\mathcal B)&=-j(J(t)-J(w))+o(j) &&(1\lt t<\tau).
 \end{aligned}                                                     \tag{1}
~~~

In particular, conditional on $\mathcal B$, the minimum is $j+(w+o(1))j/\Lambda$ in probability. The upper bound on the probability of the second tail even applies when **some subfamily of size at least** $2^j$ **in a single fiber** has no fixing of all but $`l_t`$ positions retaining a fraction $2^{j'-j}$ of its words. A fixing chooses the outside bits and retains all words of the subfamily agreeing with those choices. The free positions and the fixing can depend on the subfamily. If $t>\tau$ then eventually $`l_t\ge b`$ and this failure is impossible.

Set $F(x)=x+(1-x)\ln(1-x)$ with $F(1)=1$ and $B=j(\Lambda+\ln\Lambda)+bF(v)$. We prove $\Pr(\mathcal B)=\exp(-B-jJ(w)+o(j))$ along with the estimates before conditioning.

## Varying the number of words

Use $`G_*(z,K)`$ and $`N_l`$ of [the disagreement count](the-largest-binary-fiber-at-a-prescribed-loss-of-bits.md#keeping-only-the-sites-of-disagreement). Thus $`G_*`$ sums the common-sum probabilities for $q=K+1$ uniform words over subsets, weighted by $z$ to the subset size. The count $`N_l(I)`$ sums ordered common-sum tuples varying everywhere on an $l$-subset of $I$, over all such subsets.

We need the following strengthening of [the moment bound (2)](the-largest-binary-fiber-at-a-prescribed-loss-of-bits.md#a-moment-for-several-words-giving-one-sum) for **any** fixed $R>0$, as $K\to\infty$, $K=o(\ln(1/H))$, $`0<z\le(1-\epsilon)KH`$ with fixed $\epsilon>0$,

~~~math
 \ln G_*(z,K)\le nz2^{-K}(1+O_{\epsilon,R}(e^{-RK})).
~~~

Indeed, with $a$ as in that proof and $m=\lfloor(1-a)K\rfloor$, replace $e^{-3m}$ in its (3) by $e^{-Cm}$ for any fixed $C$. In the [large product estimate](a-relative-error-for-growing-collision-moments-on-one-set.md#sites-with-large-product) choose $2\lambda^a\le e^{-C}$ and then the correspondingly smaller thresholds. This preserves the entropy coefficient and still gives a fixed positive cutoff exponent. The error after its use in the largest-fiber proof, from (4) there, is $`O_{a,C}(n(\exp(-e^{cK})+H))`$ before multiplying by $z$, with $c>0$. Both terms are $o(n2^{-K}e^{-RK})$. Taking $C(1-a)>R+\ln2$ suffices.

Fix $s>0$ and $`0<\epsilon<1/4`$. Take

~~~math
 K=\left\lfloor\frac{\Lambda}{s\ln2}\right\rfloor,\quad
 z=(1-\epsilon)KH,\quad u=\frac{z2^{-K}}{1+z2^{-K}},\quad
 A=\ln\frac{u}{2\rho}.
~~~

Since $`nz2^{-K}/j\le\exp(O_s(\Lambda))`$, taking $R$ sufficiently large and using $z=e^{-\omega(K)}$ gives

~~~math
 \sum_l(u/2)^l N_l([0,n))=\frac{G_*(z,K)}{(1+z2^{-K})^n}
       \le\exp(o(j)),\qquad
 A+q\ln2=\Lambda+\ln\Lambda-\ln s+\ln(1-\epsilon)+o(1).              \tag{2}
~~~

In particular $A/\Lambda\to1-1/s$.

## Counting exceptional samples

Fix a constant $`0<h<\tau`$. Use the range $`E=\{l\le l_h\}`$ if $`s<1`$ and $`E=\{l\ge l_h\}`$ if $s>1$. Consider the event that some fiber of size at least $2^{j'}$ has probability at least $1/3$ of giving a number of varying sites in $E$ for $q$ independent uniform words from the fiber.

By the [common completion argument](the-largest-binary-fiber-at-a-prescribed-loss-of-bits.md#common-completions-in-one-fiber), on this event

~~~math
 \sum_{l\in E} e^{\delta l}N_l(I)\ge 2^{qj'}/4.
~~~

Indeed, the probability of fewer than $j/2$ varying sites is $o(1)$ by fixing one word and summing over $\binom b{\lfloor j/2\rfloor}$ sets. For $l\ge j/2$ the probability of more than $e^{\delta l}$ common completions is bounded in sum by $`\sum_l\binom bl e^{-K\delta l}=o(1)`$, since $K\delta/(1+\ln(1/v))\to\infty$.

Averaging over $I$ multiplies $`N_l([0,n))`$ by the inclusion probability of an $l$-set. The inclusion probability of an $l$-set is at most $\rho^l\exp(-bF(l/b)+o(j))$ uniformly by Stirling, since $\ln b+b^2/n=o(j)$. On $E$ the minimum of $(A-\delta)l+bF(l/b)$ occurs at $`l_h`$. For $s>1$ this follows by monotonicity and for $`s<1`$ by the derivative bound $`F'(l/b)=-\ln(1-l/b)=O_h(\ln\Lambda)`$ throughout the range. Indeed $`b-l_h`$ is at least a fixed positive multiple of $j/\Lambda$ since $`h<\tau`$, and $b/j$ grows at most polynomially in $\Lambda$. In either case $`bF(l_h/b)=bF(v)+o(j)`$. Hence (2) bounds the log probability of this event by

~~~math
 \begin{aligned}
 -qj'\ln2-(A-\delta)l_h-bF(l_h/b)+o(j)
   &=-B-j\left(h(1-1/s)-\ln s+\ln(1-\epsilon)\right)+o(j).
 \end{aligned}                                                     \tag{3}
~~~

We can let $\epsilon$ decrease to zero after taking the limit, since the event is independent of $\epsilon$.

For the first tail take $h=s=t$. Apply the completion argument on the witnessing subset $S$ and then use $`N_l(S)\le N_l(I)`$. This gives the desired upper bound.

For the denominator if $`\tau<1`$, take $s=\tau$ and use the whole range $l\le b$ in (3), replacing $`l_h`$ by $b$. The same estimate with $h=\tau$ follows up to an $o(j)$ error since $(b-j)\Lambda/j\to\tau$. Indeed on $l\le j$ the objective decreases and on $j\le l\le b$ the term $bF(l/b)$ varies by at most $O((b-j)(1+\ln(b/(b-j))))=o(j)$.

For all $\tau$ we also have the upper bound, for fixed $C\ge0$,

~~~math
   \ln\Pr(M(I)\ge 2^{j+Cj/\Lambda})\le -B-Cj+o(j).                   \tag{4}
~~~

Use $s=1$ in (2), giving $A=\ln\Lambda+O(1)$. Restrict to $`l\ge j-C_1 j\ln\Lambda/\Lambda`$ for sufficiently large fixed $`C_1`$. The first-word union bound discards probability $o(1)$ since there are $\exp(O(j\ln\Lambda))$ candidate sets and agreement outside one costs at least $`K C_1 j\ln\Lambda/\Lambda`$ bits. At this lower endpoint $(A-\delta)l+bF(l/b)=Aj+bF(v)+o(j)$. Repeat (3) with the new threshold and let $\epsilon$ tend to zero. This gives the required upper bound for the denominator for $\tau\ge1$.

## A fixing in every large subfamily

Fix $`1<t<\tau`$, take $s=t$ and let $C>J(t)$. By (4) we can restrict to $M(I)\le 2^{j+Cj/\Lambda}$. Suppose a family $\mathcal A$ of size at least $2^j$ in one fiber fails the fixing conclusion. Draw $q$ words independently uniformly in $\mathcal A$.

The common completion bound still works. For a fixed set of $l\ge j/2$ varying sites and its complement, a tuple with more than $e^{\delta l}$ completions in the full fiber has at most $M(I)e^{-\delta l}$ choices for each subsequent word once its first word is given. The outside bits are then fixed and each allowed inside word pairs with every completion in the full fiber. The exceptional probability summed over choices of the varying set is at most

~~~math
       \sum_{l\ge j/2}\binom bl
         \left(2^{Cj/\Lambda} e^{-\delta l}\right)^K=o(1).
~~~

Expose the first $\lfloor q/2\rfloor$ words. With probability $1-o(1)$ their varying set has size at least $`j-C_2j\ln\Lambda/\Lambda`$, by the first-word union bound with a sufficiently large constant $`C_2`$ depending on $t$ and the bound on $\ln(1/v)$. There are then at most $`\exp(O_t(j(\ln\Lambda)^2/\Lambda))`$ ways to enlarge it to $`l_t`$ sites. For each, the remaining words must agree with the first word on the complement if this enlargement contains all varying sites. By the failure of the fixing conclusion, the probability is at most

~~~math
         2^{-(q-\lfloor q/2\rfloor)\delta j/\Lambda}.
~~~

This beats the number of enlargements since $\delta\gg (\ln\Lambda)^2/\Lambda$ with ratio tending to infinity. Thus with probability $1-o(1)$ more than $`l_t`$ sites vary. The proof of (3) now gives the desired upper bound with $h=s=t$.

## Planting a segment and ruling out smaller witnesses

Fix $`0<r<\tau`$. Require exactly $`l_r`$ positions of $I$ in the initial segment of length

~~~math
       m=\left\lfloor\frac{(l_r-j)\ln2-f\ln(4n)}H\right\rfloor
           \sim\frac{r j\ln2}{\Lambda H}.
~~~

Its full binary sumset has size at most $`2^{l_r-j}`$ by the [segment bound](real-collision-moments-and-partial-binary-loss.md#upper-bound-by-filling-a-segment), so the selected positions there witness $\mathcal B$. The same hypergeometric calculation gives log probability

~~~math
     -l_r\bigg(\ln\frac{l_r}{m\rho}-1\bigg)-bF(v)+o(j)
      =-B-jJ(r)+o(j).
~~~

Indeed $`l_r/m=o(1)`$, $m\rho=o(j)$, $m/n=o(1)$ and $`\ln(l_r/(m\rho))=\Lambda+\ln\Lambda-\ln r+o(1)`$. Stirling costs $O(\ln b)=o(j)$ even near $v=1$, and $`bF(l_r/b)=bF(v)+o(j)`$. Taking $r$ tending to $w$ after the limit gives the denominator. Taking $r=t$ gives the first tail lower bound.

For the second tail choose $`t<r<\tau`$. Conditional on planting, the inside and outside samples are independent and uniform of their respective sizes. The outside sample has multiplicity at most $2^{o(j)}$ with probability tending to one. To see this, from a uniform permutation of all positions take first the initial $b$ positions of the permutation, and then retain the first $`b-l_r`$ among these outside the segment. This succeeds with probability $1-o(1)$ by $m\rho=o(j)$, and conditional on success gives the required outside law. Use monotonicity and apply (4) with $C=0$ and threshold parameter $\lceil j/\sqrt\Lambda\rceil$ in place of $j$. Its proof uses only the moment bound, $\ln(b/j)=O(\ln\Lambda)$ and $\ln b=o(j)$ at that new parameter.

If $`L(I)\le l_t`$, take a witness of size $`l_t`$, enlarging it if needed. Write $a$ for its inside size. Fixing the inside bits shows $a\ge j'-o(j)$ by the outside bound. Fixing the outside bits shows that the inside subset $S$ of size $a$ must satisfy

~~~math
                  M(S)\ge 2^{a-(l_t-j')}.
~~~

For each such $a=j+o(j)$ there are $`\binom{l_r}a=\exp(o(j))`$ choices among the sampled inside positions, each a uniform $a$-set in the segment. Take $s=t$ in (2), using the unnormalized moment bound on the first $m$ positions. We have $mz2^{-K}=o(j)$, so the probability for each choice is at most

~~~math
 2^{q(l_t-j')}\mathbb E T_q(S)
     \le \frac{2^{q(l_t-j')}\exp(o(j))}{\binom ma z^a}.
~~~

Indeed the largest fiber alone contributes at least $`2^{-q(l_t-j')}`$ to the common-sum probability $`T_q(S)`$. The log of the displayed bound divided by $j$ is

~~~math
      1-\left(1+\ln\frac{(1-\epsilon)r}{t}\right)+o(1).
~~~

Choose $\epsilon$ small enough that $(1-\epsilon)r>t$. Summing gives $o(1)$, so planting at $r$ forces $`L(I)>l_t`$ with probability tending to one. Letting $r$ decrease to $t$ completes (1).

## One set working for all large fibers

Suppose $\tau>1$. For any fixed $\eta>0$, conditional on $\mathcal B$, except with probability at most $\exp(-c j)$ for some $c>0$, there is **one** set $S\subseteq I$ with

~~~math
       |S|\le j+(1+\eta)j/\Lambda
~~~

such that every family of at least $2^j$ words in any one fiber admits a fixing outside $S$ retaining a fraction at least $2^{-\eta j/\Lambda}$ of that family. The fixing may depend on the family.

Here is the extension of the moment estimate that allows simultaneous control. Split the words into two blocks with $`K_1+1`$ and $`K_2+1`$ words where $`K_1=\lfloor K/2\rfloor`$ and $`K_2=K-K_1`$. Require the sums to agree within each block, allowing two different targets. Count a position as varying if at least one block varies there. Write $\widetilde G$ and $`\widetilde N_l`$ for the corresponding quantities with $q=K+2$. Then

~~~math
 \ln\widetilde G(z,K)\le nz2^{-K}(1+O_{\epsilon,R}(e^{-RK})),\qquad
 \frac{\widetilde G(z,K)}{(1+z2^{-K})^n}
              =\sum_l(u/4)^l\widetilde N_l([0,n)).
~~~

Indeed, the character expression at a site replaces $\Re\Phi$ by $`\Re\Phi_1\Re\Phi_2`$, where $`\Phi_i`$ is the product of the $(1+\chi(y))/2$ factors in block $i$. This is the average of $`\Re(\Phi_1\Phi_2)`$ and $`\Re(\Phi_1\overline{\Phi_2})`$. In the entropy proof tilt by the new product of site factors $`1+z\Re\Phi_1\Re\Phi_2`$. The estimate of the expected sum of real parts before subtracting the entropy holds for each orientation under this same law. For the second orientation conjugate the characters of block two, which preserves the reference Haar law and the relative entropy. Averaging preserves both the entropy coefficient and the error estimate. The counting identity has four choices for the two common bits at an unused site. Thus (2) holds with $A=\ln(u/(4\rho))$ and $q=K+2$.

Choose $`0<h<\min(1/8,\eta/4)`$ with $`1+2h<\tau`$. Discard the following events, each of conditional probability $\exp(-\Omega(j))$ or smaller.

- $M(I)>2^{j+j/\Lambda}$, by (4).
- No $S$ of size $`l_{1+h}`$ has a fiber of size $2^{j'}$ or larger, by (1).
- Some set of size at most $`l_{1-h}`$ has a fiber of size at least $2^{j-2\delta j/\Lambda}$. The first tail upper bound works with $2\delta$ in the threshold since $q\delta j/\Lambda=o(j)$.

Choose such an $S$ and extend its witnessing fiber by zeros. Suppose some family violates the asserted fixing property for this $S$. Use $s=1+h$ and sample the first block from the extended fiber and the second from the violating family. With probability $1-o(1)$ the first block varies on more than $`l_{1-h}`$ positions in $S$. In fact for any specified $`l_{1-h}`$ positions of $S$ the chance of agreeing off them is at most $`2^{-K_1\delta j/\Lambda}`$. There are $`\exp(O_h(j\ln\Lambda/\Lambda))`$ choices since $`|S|-l_{1-h}=O_h(j/\Lambda)`$.

Similarly the second block varies outside $S$ on more than $d=\lfloor 3h j/\Lambda\rfloor$ sites with probability $1-o(1)$. For any specified $d$ sites outside $S$, fixing the second block's first word leaves at most $2^d$ possible outside patterns compatible with agreement off these sites. Each has probability at most $2^{-\eta j/\Lambda}$ by hypothesis. Thus agreement costs probability at most $`2^{-K_2(\eta-3h)j/\Lambda}`$, and the number of choices is at most $`\exp(O_h(j\ln\Lambda/\Lambda))`$. The union of the two varying sets therefore exceeds $`l_{1+h}`$ with high probability.

For each prescribed union of size $`l\ge l_{1+h}`$, apply the common completion argument separately to each block, using this union as the set of allowed changes. The ratio of the full fiber size to the sampled family size in either block is at most $2^{(1+\delta)j/\Lambda}$. Consequently the probability of more than $e^{\delta l}$ completions in either block, summed over the candidate sets, is $o(1)$ as before. This gives

~~~math
   \frac14 2^{qj'}\le
      \sum_{l\ge l_{1+h}} e^{2\delta l}\widetilde N_l(I).
~~~

Averaging as in (3), now with the two-block version of (2), bounds the unconditional probability by $\exp(-B-jJ(1+h)+o(j))$. This proves the common-set assertion.

In particular, in each fiber one can cover all but fewer than $2^j$ words by at most $`\lceil (1+j/\Lambda)\,2^{\eta j/\Lambda}\rceil`$ outside patterns, using this same $S$. Indeed remove a largest fixing repeatedly and use $M(I)\le 2^{j+j/\Lambda}$. This controls all large fibers of the sample at once. It leaves open how to force an excess of such samples or of exceptions in the finite growth problem.
