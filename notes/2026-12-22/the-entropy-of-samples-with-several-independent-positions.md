# The entropy of samples with several independent positions

One letter can put dependent integer coefficients at several independent positions. The entropy of their sum has a common threshold for every fixed finite coefficient law. The colors specifying these laws are revealed along with the positions.

## The sampling law

Let $\beta$ run through nontorsion algebraic units of degree $d$ and positive log Mahler measure $H\to0$. Suppose

~~~math
       M=nH,\qquad d\ln(6n)=o(M),\qquad k/M\longrightarrow\lambda\in(0,\infty).
~~~

Use $x=\beta$ or any reduction of $\beta$ at an $n$-bit prime. Fix an integer $s\ge1$, a probability law $\pi$ on finitely many colors and, for each color $a$, a fixed finitely supported probability law $`\mu_a`$ on $\mathbb Z^s$. Use natural logarithms throughout and put

~~~math
                       H_0=\sum_a\pi_a\mathsf H(\mu_a).
~~~

The sample $K$ consists of $k$ independent slots. Each slot contains an ordered tuple $`I=(i_1,\ldots,i_s)`$ of independent uniform indices in $[0,n)$ and an independent color $a$ of law $\pi$. Repetitions are allowed. Given $K$, draw independent vectors $F$ of the specified laws in the slots. Let $h(K)$ be the entropy at this fixed sample of the reading

~~~math
                  Y=\sum_{\text{slots}}\sum_{r=1}^s F_r x^{i_r}.
~~~

Then

~~~math
 \boxed{\displaystyle
                   \mathbb E h(K)=\min(kH_0,M)+o(M).}                 \tag{1}
~~~

For each fixed $\epsilon>0$ the probability of deviation from the minimum by at least $\epsilon M$ is $`e^{-\Omega_\epsilon(M)}`$.

For example take $s=2$ and the uniform law on $`0,e_1,e_2`$. Each slot chooses from $`0,x^{i_1},x^{i_2}`$ and $`H_0=\ln3`$. Instead choose a known random edge of this triangle and a fair endpoint. Then $`H_0=\ln2`$. In either experiment an additional color with deterministic vector zero permits any fixed retention probability, multiplying $`H_0`$ by that probability.

The [paired polynomial theorem](the-rank-of-translated-polynomial-spaces-and-entropy-of-paired-bits.md#the-sampling-theorem) uses two powers separated by a prescribed stride. Here independent positions let us vary one coordinate while holding all others fixed. This removes the need for a bound on the number of letters in each affine subspace.

## Reductions, upper bound and concentration

Omit zero-probability colors and put $`b=\max_a|\mathop{\mathrm{supp}}\mu_a|`$. When $b=1$ the claim is immediate. The entropy at fixed $K$ is at most the sum of the entropies of its letters, of mean $`kH_0`$. It is also at most $M+o(M)$ uniformly. Indeed every sum at the unit has modulus at most $`Cn\max(1,|z|)^n`$ under each embedding $\beta\mapsto z$, since $k=O(n)$. Using one embedding per complex pair, partition the real and imaginary coordinates into intervals of length $1/3$. No box can contain two distinct readings, since the difference would be a nonzero algebraic integer of absolute norm below one. The log number of boxes is at most $M+O(d\ln(6n))$. Also every nonzero difference has absolute norm at most $\exp(M+O(d\ln(6n)))$, smaller than any $n$-bit prime eventually. Thus the equality partition of readings is unchanged on reduction.

Changing one slot of $K$ changes $h(K)$ by at most $\ln b$. With all other slots fixed, adding that slot increases entropy by between zero and $\ln b$ by independence. The bounded differences inequality gives

~~~math
  \Pr(|h(K)-\mathbb E h(K)|\ge t)
             \le 2\exp\left(-\frac{2t^2}{k\ln^2 b}\right).
~~~

It remains to prove the mean lower bound at the unit.

## Two words with the same reading

Draw $K$ and the reading with their original law. Given both, draw two independent words from the conditional law of the vectors. Write $W$ for the word of full letters $z=(I,a,F,F')$ and give such a letter the value

~~~math
                    g_z=\sum_{r=1}^s(F_r-F'_r)\beta^{i_r}.
~~~

The total value is zero. Each of the two words separately, together with the sample, has its original product law. In particular $W$ is exchangeable and

~~~math
  \mathsf H(W)= k\big(s\ln n+\mathsf H(\pi)+2H_0\big)-\mathbb E h(K). \tag{2}
~~~

This follows by the chain rule, since the reading is determined by either word given $K$.

Use the [short exchangeable block argument](the-rank-of-translated-polynomial-spaces-and-entropy-of-paired-bits.md#entropy-charged-to-one-color). For small fixed $\kappa>0$ take a prefix $A$ of length $j$ and the next block of length $t$ with

~~~math
 j\le\kappa t,\qquad j+t\le k/2,\qquad
 \theta=t/M\gg_\kappa 1,\qquad b_j-b_{j+t}\le\kappa ,
~~~

where $`b_i`$ is the entropy of the next full letter given the first $i$. Indeed the $`b_i`$ are nonincreasing by exchangeability, at most $s\ln n+O(1)$ and at least $s\ln n-O(1)$ through half the word by (2). Use more successive blocks than this variation divided by $\kappa$, with each length at least the preceding total divided by $\kappa$, starting at a sufficiently small fixed fraction of $k$.

Write $`P_A`$ for the next-letter law given the prefix and $Z$ for the sum of the block values. Both block and suffix determine $Z$ given $A$, so their conditional mutual information is at least $\mathsf H(Z\mid A)$. Bounding each of their one-letter entropies by $`b_j`$ on average gives

~~~math
        \mathsf H(W)\le k\,\mathbb E\mathsf H(P_A)
                              -\mathsf H(Z\mid A)+O(j).              \tag{3}
~~~

Here the prefix contributes at most $j(s\ln n+O(1))$. In particular $\mathsf H(Z\mid A)=O(M)$.

## Which coordinates can change

Fix a small constant $\alpha>0$. Mark the full letters of $`P_A`$-mass at least $\alpha/n^s$. For each tuple $i$ let $`C_A(i)`$ contain the coordinates where $F$ and $F'$ differ in at least one marked letter with that tuple, taking the union over colors. Define

~~~math
    u_A=\max_{1\le r\le s}\frac1{n^s}
                 |\{i:r\in C_A(i)\}|,\qquad u=\mathbb E u_A .
~~~

We claim

~~~math
 \mathbb E\mathsf H(P_A)
   \le s\ln n+\mathsf H(\pi)+(1+u)H_0
           +O\big(\sqrt\kappa+\alpha\ln(1/\alpha)\big).               \tag{4}
~~~

The first-word part $(I,a,F)$ costs at most $`s\ln n+\mathsf H(\pi)+H_0`$ by dropping the conditioning. Given this part and $A$, first specify $F'$ outside $`C=C_A(I)`$. There is agreement there unless the letter is unmarked, an event of probability $O(\alpha)$ by counting the available letters. The flag and the outside vector on failure cost $O(\alpha\ln(1/\alpha))$ in mean.

For the remaining uncertainty of $F'$ use the cross entropy against $`\mu_a`$ conditional on its coordinates outside $C$. This costs at most the mean of the bounded function

~~~math
        -\ln\frac{\mu_a(F')}
            {\mu_a\{f:f_{C^c}=F'_{C^c}\}} .
~~~

For fixed $A$ compare the law of $(I,a,F')$ with the original one-slot law. Their expected total variation distance is $O(\sqrt\kappa)$. In fact the remaining second-word triples have product law before revealing $A$ and are independent of their own prefix. The extra first-word vectors in $A$ supply at most $j\ln b$ information about them. Thus the expected divergence of the conditional remaining list from product is at most $j\ln b$. Subadditivity and conditional exchangeability bound the corresponding one-slot divergence in mean by $j\ln b/(k-j)$. Apply Pinsker. The comparison therefore costs $O(\sqrt\kappa)$ even though $`C_A(i)`$ depends on the prefix.

Under the reference law the cross entropy at fixed tuple and color equals $`\mathsf H_{\mu_a}(F\mid F_{C^c})`$. Write $`c_{a,r}=\mathsf H_{\mu_a}(F_r\mid F_1,\ldots,F_{r-1})`$. Revealing $`F_{C^c}`$ first and then reading $C$ in order gives

~~~math
            \mathsf H_{\mu_a}(F\mid F_{C^c})
                    \le \sum_{r\in C} c_{a,r}.
~~~

Averaging over uniform tuples costs at most $`u_A\sum_r c_{a,r}`$, and the color average of the sum is $`H_0`$. This proves (4).

## Varying one position

We now show that the same $u$ can be charged to the block sum. Given $A$ take a coordinate $r$ attaining $`u_A`$ and choose the other $s-1$ indices $J$ independently and uniformly, independently of the block given $A$. Let $`I_*(A,J)`$ be the set of indices $`i_r`$ for which $`r\in C_A(i)`$ with those other indices. For each such index keep one marked full letter with $`F_r-F'_r\ne0`$, by a fixed tie rule. Denote the list of representatives by $\mathcal J(A,J)$. Then

~~~math
            \mathbb E_J|\mathcal J(A,J)|=nu_A .
~~~

At fixed $A$ any particular full letter has probability at most $n^{1-s}$ of selection since the other indices must agree with $J$.

Given $A,J$, independently of the word, take independent Poisson counts $`N_z`$ of mean $`\delta H/p_0`$ for the representatives, with $`p_0=e^{-L/\delta}`$. Accept each offered copy independently with probability $`p_0`$ and sum their values $`g_z`$ to obtain $`Y_*`$. For any $\xi>0$, on a further subsequence of every subsequence there is a fixed $L>0$ such that for all sufficiently small fixed $\delta>0$,

~~~math
             \mathsf H(Y_*\mid A,J,N)\ge Mu-\xi M-o(M).              \tag{5}
~~~

Indeed retain first only the contribution of coordinate $r$. The formal list consists of distinct monomials $`T^{i_r}`$ with nonzero coefficients from a fixed finite integer list. Its rank is $`|\mathcal J(A,J)|`$. Apply the [local polynomial probe estimate (1)](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#the-rank-bound) to the constant polynomials in this list. Its uniformity in all sublists allows these choices after $A,J$ are given. Restoring the other coordinates can reduce the conditional entropy by at most their joint conditional entropy. They use at most $s-1$ fixed powers and integer coefficients of size at most $`C\sum_z N_z`$. Thus the loss is $`O_s(\mathbb E\ln(2+C\sum_z N_z))=O_{\delta,L}(\ln(2+n))=o(M)`$ by Jensen. This argument allows coincidences among the sampled positions.

## Averaging the insertion cost

Use the [dummy-slot comparison (4)–(9)](../2026-12-20/transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available). We record the inputs and the change in multiplicities. Given $A$, the block has mean divergence from $`P_A^{\otimes t}`$ at most $\kappa t$ by the chain rule. One letter has mutual information at most $\kappa$ with the rest conditional on $A$, by the same entropy drop. These are the hypotheses of that comparison, whose proof allows arbitrary letter values.

Take an independent $`\mathop{\mathrm{Bin}}(t,1/2)`$ number of initial letters of the block. Let $X$ sum their values, let $\mu$ be its law given $A$, and let $`\nu_z`$ be the law of the remaining sum in the dummy-slot construction given that the first slot carries $z$. In that construction the initial letters occupy a uniform subset of slots of the chosen size in order and the empty slots contribute zero. By (5)–(7) of the comparison,

~~~math
 \begin{aligned}
  \mathsf H(X\mid A)&\le\mathsf H(Z\mid A)+\kappa t+\ln(t+1),
  \\ \mathbb E\sum_zP_A(z)\|\mu-\nu_z\|_{\rm TV}
            &\le\sqrt\kappa+O(t^{-1/2}),
  \\ \mathbb E\sum_zP_A(z)\mathop{\mathrm{KL}}(\tau_{g_z}\nu_z\Vert\mu)
            &\le (2/t)(\mathsf H(X\mid A)+\kappa t)\ll 1/\theta .
 \end{aligned}
~~~

Here $`\tau_g`$ translates a law by $g$, and the sums use positive-mass ordinary letters. The last bound uses $\mathsf H(Z\mid A)=O(M)$ and $\theta=O(1)$.

Let $`\Delta_z`$ be the gain in entropy from adding an independent Bernoulli step of value $`g_z`$ and probability $`p_0`$ to $\mu$. For $`p_0\le1/2`$ the [one-step bound (8)](../2026-12-20/transferring-independent-probes-to-two-coloured-signings.md#the-cost-of-one-bernoulli-step) gives

~~~math
 \Delta_z\le p_0\left(4+\mathop{\mathrm{KL}}(\tau_{g_z}\nu_z\Vert\mu)
                   +\ln(1/p_0)\|\mu-\nu_z\|_{\rm TV}\right).
~~~

At each prefix, averaging over $J$ gives

~~~math
   \mathbb E_J\sum_{z\in\mathcal J(A,J)}\Delta_z
      \le n^{1-s}\sum_{z\ \mathrm{marked}}\Delta_z
      \le\frac n\alpha\sum_z P_A(z)\Delta_z .
~~~

In particular only one power of $n$ is paid, independent of the tuple size. Given $A,J,N$, the probe sum is independent of $X$. Adding $X$ can only increase its entropy. Starting instead with $X$, each probe costs at most its initial entropy gain by data processing under independent addition. Averaging the counts gives

~~~math
 \begin{aligned}
 \mathsf H(Y_*\mid A,J,N)
    &\le \mathsf H(X\mid A)+\frac{\delta H}{p_0}
                     \mathbb E\sum_{z\in\mathcal J(A,J)}\Delta_z
    \\ &\le \mathsf H(Z\mid A)+M\left[
        \kappa\theta+O\left(\frac{\delta/\theta+L\sqrt\kappa}{\alpha}\right)
                          +o(1)\right].
 \end{aligned}                                                       \tag{6}
~~~

We used $`\delta\ln(1/p_0)=L`$. All constants can depend on the fixed input laws, $s$ and $\lambda$.

Combining (2)–(6) and $j\le\kappa t$ yields

~~~math
 \mathbb E h(K)\ge (1-u)kH_0+uM
   - M\left[\xi+O\left(\alpha\ln(1/\alpha)+\sqrt\kappa+
                    \frac{\delta/\theta+L\sqrt\kappa}{\alpha}\right)
                     +o(1)\right].
~~~

Fix the target error. First choose $\alpha,\xi$ small and extract the subsequence furnishing $L$. Then take $\kappa$ sufficiently small. This fixes a positive lower bound for $\theta$, so we can choose $\delta$ sufficiently small both for (5) and for the error in (6). The convex combination is at least $`\min(kH_0,M)`$ regardless of the selected block or the realized directions. Any subsequence violating (1) by a fixed multiple of $M$ would contradict this estimate on its further subsequence. This proves (1).
