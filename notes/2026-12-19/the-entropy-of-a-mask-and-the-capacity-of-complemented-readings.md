# The entropy of a mask and the capacity of complemented readings

Take a list $`(z_i)_{i\in E}`$ in any abelian group, with $N=|E|$. For each mask $J\subseteq E$ let $A(J)$ be the negative log largest atom of the sum of independent fair bits against the entries on $J$. Suppose every rank-$`r`$ sublattice of the lattice of integer relations on the list has covolume at least $\exp(hr)$, where $h>0$ is sufficiently small. Set

~~~math
                    L=\ln(1/h),\qquad \omega(h)=\frac{(\ln L)^2}{L}.
~~~

**Theorem 1.** For every random mask, allowing arbitrary dependencies between sites, its Shannon entropy in nats satisfies

~~~math
           \boxed{\displaystyle
              \mathcal H(J)
                  \le \frac{\ln2}{h}\mathbb E A(J)+O(N\omega(h)).}      \tag{1}
~~~

In particular for every $0\le r\le1$ the number of masks with $A(J)\le rNh$ is at most $\exp(rN\ln2+O(N\omega(h)))$. This follows by taking the uniform law on them. The deterministic inequality $A(J)\ge(1-o(1))h|J|$ alone would allow all $\binom{N}{\lfloor rN\rfloor}$ masks of that size up to its relative error.

## Consequences for many readings

Take $t\ge1$ lists $z_{v,i}$ on these same sites. Each has the same lower bound $h$ on log covolume per rank, but the groups and lists may differ. Assume for now that each group has injective doubling. For a fixed $J$ write

~~~math
       p_v(J)=\Pr\left(\sum_{i\in J}\epsilon_i z_{v,i}=0\right),
          \qquad
       p_*(J)=\Pr\left(\sum_{i\in J}\epsilon_i z_{v,i}=0
                                                 \ \text{for all }v\right),
~~~

using independent fair signs $\epsilon_i$ and in $`p_*`$ using the **same signs** across the rows. Then

~~~math
               \boxed{\displaystyle
             \ln\sum_{J\subseteq E}\prod_{v=1}^t p_v(J)
                      \le N(\ln2-th)_++O(N\omega(h)),}                 \tag{2}
~~~

where $x_+=\max(x,0)$. In fact the same estimate holds with $p_v(J)$ replaced by the largest fair binary atom on $J$, even without the doubling assumption.

To see this let $A_v$ be the corresponding negative log peaks. Injective doubling gives $p_v(J)\le e^{-A_v(J)}$ by expressing a sign as twice a bit minus one. For the sum with the latter weights take the law $\mu(J)$ proportional to $\exp(-\sum_v A_v(J))$. Its log normalizer is

~~~math
               \mathcal H(\mu)-\sum_v \mathbb E_\mu A_v(J).
~~~

By (1) this is at most $(1-th/\ln2)\mathcal H(\mu)+O(N\omega(h))$ when $th\le\ln2$. For $th>\ln2$ use just the fraction $(\ln2)/(th)$ of the nonnegative sum of costs, giving $O(N\omega(h))$. Now $\mathcal H(\mu)\le N\ln2$, proving (2).

Read the same uniform word in all rows, but in each row independently complement each input bit with probability $1/2$. The choices are made in advance, are known, and are held fixed when comparing words. For two independent words the support $J$ of the difference is uniform among all subsets. Conditional on the words, random complements give independent fair signs on that support in each row separately. Thus the collision probability of the tuple, averaged over choices of the complements, is $2^{-N}\sum_J\prod_v p_v(J)$. Consequently there are fixed complements giving collision entropy at least

~~~math
                         N\min(\ln2,th)-O(N\omega(h)).
~~~

In fact losing an additional $\eta N$ for any $\eta>0$ bounds the failure probability by $e^{-\eta N}$ by Markov's inequality. For arbitrary groups one may instead independently erase each site with probability $1/2$ in each reading. Conditional on the words the signed binary coefficients on their difference support then give a translate of the ordinary binary law in each row.

### What a loss without complements requires

Without any complements, the collision probability is $`2^{-N}\sum_J p_*(J)`$. If the collision entropy is at most $N(\min(\ln2,th)-\delta)$ for fixed $\delta>0$ and sufficiently small $h$, then

~~~math
       p_*(J)\ \ge\ \exp(\delta N/2)\prod_v p_v(J)                    \tag{3}
~~~

on at least $`\tfrac12\exp(N((\ln2-th)_++\delta))`$ different masks with $`p_*(J)>0`$, for sufficiently large $N$. Indeed the total $`p_*`$ weight on the masks failing (3) is at most $\exp(N((\ln2-th)_++\delta/2+O(\omega(h))))$ by (2), and every mask weighs at most one.

For example, let $\beta$ be a nontorsion algebraic unit of small log Mahler measure $H$. For any permutations of its first $N$ powers take $h=H$. Every integer relation polynomial is divisible by the monic minimal polynomial. Taking a lattice basis in echelon form by degree, the residual at each row after orthogonalization is still divisible over the reals by this polynomial and has nonzero integer leading coefficient. Jensen's inequality and Parseval give residual length at least $e^H$, proving the hypothesis by multiplication. This argument applies as well to the native readings when the binary partitions in a prime field agree with them, as at the [selected slopes](many-readings-on-the-same-mask-at-a-near-minimum.md#a-cyclic-quotient-with-a-controlled-size). Thus (3) is necessary for any fixed positive loss of joint entropy per site against the minimum of $tH$ and $\ln2$. It quantifies the extra probability from using common signs. For results keeping all bits uncomplemented, see the [entropy and recovery bounds under small changes of order](reading-the-same-bits-at-capacity-by-changing-few-positions-in-each-permutation.md#entropy-and-recovery).

## Proof of the entropy estimate

Write $\Lambda_I$ for the lattice of integer relations on $I$, equivalently relations on the full list supported there. Use the cost

~~~math
     C_v(I)=\min_{M\subseteq\Lambda_I}
               \big((|I|-\mathop{\mathrm{rank}} M)v+\ln\det M\big),
              \qquad \det0=1 ,
~~~

where $\det M$ denotes covolume. This is increasing in $v$, and increasing and submodular in $I$ by the [sum and intersection argument](the-probability-of-completing-a-binary-tail-to-a-prescribed-residue.md#the-contribution-of-the-earlier-bits), which works at every positive threshold. Our hypothesis gives $C_v(I)\ge h|I|$ whenever $v\ge h$.

We prove (1) first with $C_{\sqrt h}$ in place of $A$. The [sharp peak bound (4)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) applied at $\sqrt h$ gives

~~~math
                    A(I)\ge(1-O(\omega(h))) C_{\sqrt h}(I).
~~~

Thus it suffices to treat $\mathbb E C_{\sqrt h}(J)\le2Nh$, since otherwise (1) follows from $\mathcal H(J)\le N\ln2$.

### A deletion estimate averaged over thresholds

Let $v$ be independent and uniform among the values $4^{-j}\sqrt h\ge h$ for integers $j\ge0$. There are $\asymp L$ choices. Write

~~~math
           d_i^v(I)=C_v(I)-C_v(I\setminus\{i\}) .
~~~

The [one-deletion estimate (8)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#one-deletion-and-its-cost) gives for every fixed $I$

~~~math
          \sum_{i\in I} d_i^v(I)
              \le \frac{C}{L} C_v(I)+2(C_v(I)-C_{v/4}(I)).
~~~

Averaging telescopes the differences. Hence

~~~math
               \mathbb E_v\sum_{i\in I}d_i^v(I)
                         \ll C_{\sqrt h}(I)/L .                      \tag{4}
~~~

For a set $B$ not containing $i$ put

~~~math
            w_i^v(B)=\left(1-\frac{C_v(B\cup\{i\})-C_v(B)}h\right)_+ .
~~~

These numbers lie in $[0,1]$. For any $A\subseteq E$,

~~~math
                    \sum_{i\in E} w_i^v(A\setminus\{i\})
                            \le C_v(A)/h.                             \tag{5}
~~~

Indeed charge at most one for each $i\in A$. Let $D$ consist of those remaining $i$ with $w_i^v(A)>0$. By submodularity,

~~~math
        h(|A|+|D|)\le C_v(A\cup D)
           \le C_v(A)+h\sum_{i\in D}(1-w_i^v(A)).
~~~

This is (5).

### Revealing the mask in random order

Assign independent uniform times in $[0,1]$ to the sites independently of $J,v$. Reveal their membership in $J$ in order of these times. Conditional on the time of site $i$ being $p$, the earlier revealed sites have the law of independent retention with probability $p$ off $i$. To compute all terms in the averaged entropy chain rule, take one set $R$ of sites retained independently at this probability, and set $A=J\cap R$. For the summand of $i$ use only $`R\setminus\{i\}`$ and its revealed memberships. Let $p_i$ be the conditional probability of $i\in J$ given these data, and write $`w_i=w_i^v(A\setminus\{i\})`$. In particular the indicator that $i$ belongs to $R$ does not enter $p_i$ or $w_i$. With natural binary entropy $h_2$,

~~~math
         \mathcal H(J)=\int_0^1\sum_i\mathbb E h_2(p_i)\,dp.
~~~

The portion weighted by $w_i$ is at most $(\ln2)\mathbb E C_{\sqrt h}(J)/h$ by (5), since $A\subseteq J$.

For the other portion consider $U(p)=\sum_i\mathbb E (1-w_i)p_i$. Replacing the conditional probabilities by the membership indicators preserves this expectation. For $p>0$, independence of the retention at $i$ gives

~~~math
 \begin{aligned}
     U(p)
      &= \frac1p\mathbb E\sum_{i\in A}(1-w_i)
       \le \frac1{ph}\mathbb E\sum_{i\in A}d_i^v(A)
       \ll \frac{\mathbb E C_{\sqrt h}(J)}{phL}
       \ll \frac N{pL},
 \end{aligned}
~~~

using (4). Also $U(p)\le N$, so $`\int_0^1 U(p)\,dp\ll N(\ln L)/L`$. Concavity gives $(1-w_i)h_2(p_i)\le h_2((1-w_i)p_i)$. A second use of concavity over the sites, randomness and time gives for the remaining entropy

~~~math
         \int_0^1\sum_i\mathbb E(1-w_i)h_2(p_i)\,dp
               \le N h_2\left(\frac1N\int_0^1 U(p)\,dp\right)
               \ll N\,\frac{(\ln L)^2}{L}.
~~~

Combining the two portions proves (1). The argument does not decide whether the correlation in (3) can arise for the unmodified affine slope families.
