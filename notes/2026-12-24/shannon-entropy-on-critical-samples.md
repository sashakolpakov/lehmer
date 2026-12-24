# Shannon entropy on critical samples

## The exact rate at every order

Use the [critical sample and vector polynomial inputs](critical-samples-with-several-simultaneous-linear-images.md#the-cost-of-a-vector-on-one-row). Thus under failure of uniform exponential growth we take minimizing pairs $(p,x)$ on retained bands, $p$ of bit length $n$, log binary count $S=ns$, $`s\to0`$, stride $`1\le q\le n`$ and a uniform $m$-set $A$ of labels modulo $q$ with $`qs\to\infty`$ and $`qs/m\to\rho\in(0,\infty)`$. The independent inputs $`V_i`$ on a mask $J$ are polynomial vectors of fixed length $r$, bounded degree and bounded integer coefficients. The formal row and the actual sum are

~~~math
        Z_a(T)=\sum_{a+qt\in J}T^t V_{a+qt}(T),\qquad
        Y=\sum_{i\in J}x^i V_i(x^q).
~~~

Write $`\mathsf H`$ for Shannon entropy in nats. For a finite law $`\mu`$ let $`H_\tau(\mu)=\ln(\sum_z\mu(z)^\tau)/(1-\tau)`$ at $`0<\tau<\infty`$ other than one. Use log support size at zero, $`\mathsf H`$ at one and negative log largest atom at infinity. For a law on a rational vector space define

~~~math
 \boxed{\begin{aligned}
   C_\tau(\mu)
     &=\min_W\{\rho\dim W+H_\tau(\mu\bmod W)\}
                                        &&(1\le\tau\le\infty),
   \\ C_\tau(\mu)
     &=\max_{\nu\ll\mu}\left\{C_1(\nu)
                       -\frac{\tau}{1-\tau}D(\nu\Vert\mu)\right\}
                                        &&(0\le\tau<1).
 \end{aligned}}                                                     \tag{1}
~~~

Here $W$ ranges over rational linear subspaces, and $D$ denotes relative entropy. Only the induced partition into cosets matters for the quotient entropy. Replacing $W$ by the span of differences within its cosets on the alphabet reduces the minimum to finitely many candidates. We use the same notation for a random vector and its law.

**Theorem.** For each fixed order $`0\le\tau\le\infty`$ the conclusions of the [critical sample theorem (2)–(3)](critical-samples-with-several-simultaneous-linear-images.md#the-cost-of-a-vector-on-one-row) hold with $E$ replaced by $`H_\tau`$ and the row cost replaced by $`C_\tau`$. In particular, with probability tending to one, after deleting $o(m)$ labels once and writing $A'$ for the remainder,

~~~math
                 H_\tau(Y)\ge\sum_{a\in A'}C_\tau(Z_a)-o(|J|)        \tag{2}
~~~

uniformly for every permitted mask on those rows and all input laws. The range is any fixed number of consecutive periods, or all masks in any interval of the [specified length](critical-samples-with-several-simultaneous-linear-images.md#transfer-and-the-matching-upper-bound) asymptotic to $`(\ln p)/s`$ if the two-block loss $`Q=2S-S_{2n}`$ is $O(qs)$. No deletion is needed when $`\sum_a |J\cap(a+q\mathbb Z)|^2\le C_0|J|^2/m`$ for any fixed $`C_0`$.

At $q=n$ take $`J=A+qD_0`$ in the stated range, with the same law at all starts in a given period. For the common formal row $Z$ we get

~~~math
                     H_\tau(Y)=m C_\tau(Z)+o(|J|).                  \tag{3}
~~~

This uses the entire sample. The corresponding equality holds on the retained labels $A'$ with $`|A'|`$ in place of $m$. The lower bound follows from (2), and the upper bound from independent convolution after restoring the deleted labels with the same laws, using $`m-|A'|=o(m)`$ and the log alphabet bound per input. For one period of scalar digits of law $`\mu`$ at every label, the Shannon answer per label is exactly $`\min(\rho,\mathsf H(\mu))+o(1)`$. The sample still has vanishing density.

## Variational identities

At $`\tau>1`$ finite, put $`c=\tau/(\tau-1)`$. For any map $`\Phi`$ on the alphabet, denoting a pushforward by $`\Phi\mu`$,

~~~math
   H_\tau(\Phi\mu)=\min_{\pi\ll\mu}
                 \{\mathsf H(\Phi\pi)+cD(\pi\Vert\mu)\},\qquad
   C_\tau(\mu)=\min_{\nu\ll\mu}
                 \{C_1(\nu)+cD(\nu\Vert\mu)\}.                       \tag{4}
~~~

For the identity map the first objective is $`H_\tau(\mu)`$ plus $(c-1)$ times divergence from the normalized weights $`\mu^\tau`$. For a map, fix the output law and minimize divergence by keeping the original conditional laws on each fiber. Applying this to quotients and interchanging the two minima gives the second identity. At $`0\le\tau<1`$ the first identity becomes a maximum with coefficient $`-\tau/(1-\tau)`$ by the same calculation, using a uniform output on its support at zero.

Each $`C_\tau`$ is additive on independent direct sums, invariant under injective affine maps and satisfies

~~~math
             C_\tau(X)\le C_\tau(X+X')\le C_\tau(X)+C_\tau(X')       \tag{5}
~~~

for independent inputs in one space. For $`\tau\ge1`$ the bounds in (5) follow from independent convolution and quotienting by the sum of minimizing subspaces. For direct sums, product subspaces give one direction. In the other, take any quotient of the direct sum by $W$. Its output determines the first input modulo the projection of $W$ to the first space. Conditional on this value, the remaining law is a mixture of translates of the second input modulo the intersection of $W$ with the second space. Its entropy is at least that of this latter law by convexity of the power sum, or concavity of Shannon entropy. Summing the conditional power sums gives the sum of the two quotient entropies as a lower bound, also valid by the chain rule at one and by maxima at infinity. The two dimensions add to $`\dim W`$.

For $`\tau<1`$ use (1). Independent trial laws give the direct sum lower bound and, leaving $X'$ unchanged, the first inequality of (5) by contraction of divergence under addition. For the upper bounds lift any trial law of a sum to a joint law by keeping the original conditional laws given the sum. For this joint law $`C_1`$ of either the sum or the pair is at most the sum of the marginal costs, by the quotient constructions and Shannon subadditivity. Divergence from a product is at least the sum of marginal divergences. This proves both upper bounds. In all cases $`C_\tau`$ is at most the log alphabet size.

## The fixed packet estimate above order one

Use the [packet notation](critical-samples-with-several-simultaneous-linear-images.md#arbitrary-vectors-on-fixed-packets-of-periods) at the lifted unit $`\alpha`$. Fix packet length $L$ and number of packets $b$. Each packet letter belongs to the fixed alphabet $`\mathcal P\subset\mathbb Q^R`$ with $R=rL$. On $`I_b=A\times[0,b)`$ the sum map is

~~~math
           \Phi(z)=\sum_{(a,j)\in I_b}
                      \alpha^{a+qLj} z_{a,j}(\alpha^q).
~~~

Write $`H=\ln M(\alpha)\sim s`$. For finite $`\tau>1`$ we claim that for each fixed $`\epsilon>0`$, except with probability $`e^{-\Omega_\epsilon(m)}`$, simultaneously for every product law $`\mu=\bigotimes_{a,j}\mu_{a,j}`$ on this array,

~~~math
         H_\tau(\Phi\mu)\ge
               \sum_{a,j} C_\tau(\mu_{a,j})-\epsilon m.              \tag{6}
~~~

It suffices to prove this for packet laws from a fixed finite list $`\mathcal G`$ of strictly positive laws. Indeed round each mass upward on a fine grid, add one grid unit and normalize. For any prescribed $`\delta>0`$ the rounded law $`\mu'`$ on a packet satisfies $`\mu\le(1+\delta)\mu'`$ pointwise on that packet. Thus the original output entropy is at least the rounded one minus $`cbm\ln(1+\delta)`$. The costs converge uniformly as the grid is refined, by finite dimensional continuity including zero masses and the finite minimum in (1). Fix this approximation before all replica counts.

Assume (6) fails on an event of probability $e^{-o(m)}$ along a subsequence for a fixed list. Condition the sample on this event, choose a violating list assignment deterministically given $A$, and let $`\pi=\pi_A`$ attain (4) on the whole array. Write

~~~math
           P_A=\mathsf H(\pi),\quad D_A=D(\pi\Vert\mu),\quad
           L_A=\mathsf H(\Phi\pi),\quad H_\tau(\Phi\mu)=L_A+cD_A.
~~~

Draw one output with law $`\Phi\pi`$, then $`h\ge2`$ independent words given this output, each from the conditional law of $`\pi`$. Order the labels uniformly. A letter consists of its label $a$, the $b$ assigned laws and the $h$ words' packets at this label. For the sequence $`\mathcal Y`$ of letters,

~~~math
       \mathsf H(\mathcal Y)
        \ge m\ln q-o(m)+h\mathbb E P_A-(h-1)\mathbb E L_A.           \tag{7}
~~~

Indeed the ordered positions have entropy $`m\ln q-o(m)`$, and the words determine their common output. The letter values are the concatenated polynomial differences of the other words from the first, evaluated and multiplied by $`\alpha^a`$. These sum to zero.

Use the [prefix and probe bound (7)](critical-samples-with-several-simultaneous-linear-images.md#arbitrary-vectors-on-fixed-packets-of-periods) with these letters. The added law labels are from a fixed finite list and the hypotheses are unchanged. For a prefix $P$ of length $v$ let $`\Gamma`$ be the next-letter law given $P$. Mark letters of mass at least $`\eta/q`$, and write $`d_a`$ for the formal rank of marked difference vectors there. For arbitrarily small fixed $`\xi>0`$ this gives

~~~math
       \mathsf H(\mathcal Y)
          \le m\mathbb E\mathsf H(\Gamma)
                    -H\mathbb E\sum_a d_a+\xi m+O(v).              \tag{8}
~~~

As there, after choosing the probe constant and fixing $`\eta`$ we can make $v/m$ as small as required. The expected distance in one-norm of the next label law given the prefix from uniform is $`O(\sqrt{v/m})+o(1)`$ by the ordered-position entropy bound. These estimates hold in expectation and impose no lower bound on the probability of any individual prefix.

### Conditional packet laws

Let $`\nu_{\ell j}`$ be the marginal law of the next packet in word $`\ell`$ at packet index $j$, conditional on the prefix, the next label $a$, its assigned laws and the flag indicating whether the letter is marked. Define $`D_{\ell j}=D(\nu_{\ell j}\Vert\mu_{a,j})`$. All sums over $`\ell,j`$ below are over the $hb$ slots of one letter. We have the following identities and bounds under this conditioning.

~~~math
 \begin{aligned}
    m\mathbb E\sum_{\ell,j}
          \big(\mathsf H(\nu_{\ell j})+D_{\ell j}\big)
                         &=h\mathbb E(P_A+D_A),
    \\ m\mathbb E\sum_{\ell,j}D_{\ell j}
                         &\le h\mathbb E D_A+o_*(m).
 \end{aligned} \tag{9}
~~~

Here $`o_*(m)/m`$ can be made arbitrarily small at fixed $`h,b,L,\mathcal G,\tau`$, by choosing the comparison tolerance and $`\eta`$ small, then $v/m$ small as above and taking the sequence limit. The first line is just expected negative log input weight, using exchangeability.

For the second line first ignore the flag and reveal also the entire ordered sample. Each word has law $`\pi`$ before revealing the digit prefix. On its remaining slots the expected divergence from the product input is at most $`D_A+vhb\ln|\mathcal P|`$. Indeed marginalizing to those slots decreases divergence, and revealing all words' prefix digits adds mutual information at most their entropy. The sum of marginal divergences is at most this joint divergence by product structure. Average over the uniformly ordered suffix. This divides the bound by $m-v$ for its first label since the ordering is independent of the words and only prefix digits were exposed. Forgetting the rest of the sample while keeping the next assigned laws can only lower expected marginal divergence by convexity. Summing over words and multiplying by $m$ costs an additional $O(v)$ since $`D_A=O(m)`$ on the positive finite list. Finally revealing the flag adds at most its entropy per slot. Its unmarked probability is at most $`|\mathcal G|^b|\mathcal P|^{hb}\eta`$, so this costs $`o_*(m)`$ in total. In particular rare prefix or unmarked outcomes require no pointwise approximation of their conditional laws.

### Counting dimensions by the chain rule

On a marked letter the array lies in a linear space of dimension $`d_a+bR`$, the inverse image of the difference span. Reveal the slots successively. Given earlier slots the current packet is in a determined coset of a subspace $`W_{\ell j}`$, obtained by projecting the kernel of the earlier slot projections. Its conditional entropy, averaged over those earlier slots with the original conditioning of $`\nu_{\ell j}`$ fixed, is at most

~~~math
    \mathsf H(\nu_{\ell j})-\mathsf H(\nu_{\ell j}\bmod W_{\ell j})
       \le \mathsf H(\nu_{\ell j})-C_1(\nu_{\ell j})
                                     +\rho\dim W_{\ell j}.
~~~

The dimensions sum to $`d_a+bR`$. For unmarked letters use the whole packet space in every slot, costing at most $`\rho hbR`$ extra on their small mass. The label, assigned laws and flag cost at most $`\ln q+b\ln|\mathcal G|+\ln2`$. Replace the expected $`d_a`$ of the next label by its uniform average using the one-norm estimate after (8), since $`d_a\le hbR`$. The resulting rank term cancels that of (8) up to $o(m)$ since $`qH/m\to\rho`$. Combining (7)–(9), with $`C_*=b\ln|\mathcal G|+\ln2+\rho bR`$ independent of $h$, gives

~~~math
  (h-1)\mathbb E L_A+h\mathbb E D_A
       \ge m\mathbb E\sum_{\ell,j}
                   \big(C_1(\nu_{\ell j})+D_{\ell j}\big)
                      -m C_*-o_*(m).
~~~

Add $`h(c-1)\mathbb E D_A`$ on both sides and use the second line of (9). By (4) each new summand is at least $`C_\tau(\mu_{a,j})`$. Exchangeability now gives

~~~math
       h\mathbb E H_\tau(\Phi\mu)
         \ge h\mathbb E\sum_{a,j} C_\tau(\mu_{a,j})
                         -m C_*-o_*(m).
~~~

Choose $h$ at the outset so that $`h\epsilon>C_*`$, then take the errors sufficiently small. This contradicts the choice of event, proving (6).

## Shannon entropy and the lower orders

On each fixed packet alphabet $`H_\tau`$ tends uniformly to $`\mathsf H`$ as $`\tau\downarrow1`$. Indeed along any decreasing sequence the convergence is monotone by the power mean inequality, the functions are continuous on the compact probability simplex and the limit is continuous, with $`0\ln0=0`$. The same holds for $`C_\tau`$ by the finitely many quotient partitions. Thus (6) holds for Shannon entropy, by using a fixed order sufficiently close to one on the right and $`\mathsf H\ge H_\tau`$ on the left. This step uses no uniform continuity claim for the growing output alphabet.

For $`0\le\tau<1`$ take independent trial laws attaining the maxima of (1) on the packets. Apply the Shannon version of (6) to them and subtract $`\tau/(1-\tau)`$ times their total divergence from the original packets. By the maximizing version of (4) the result bounds $`H_\tau`$ of the original output from below. This proves (6) also at every lower order, including zero.

## Through all periods and back to the prime

For each fixed $`\tau`$ use the [packet joining and deletion argument](critical-samples-with-several-simultaneous-linear-images.md#one-deletion-through-all-packet-indices), taking as $F(I)$ the supremum of

~~~math
                 \sum_{i\in I}C_\tau(\mu_i)-H_\tau(\Phi\mu)
~~~

over independent packet laws on the pairs of $I$. Here are the properties needed for that argument.

* This deficit supremum is nonnegative by constant inputs and invariant under packet translation. It is superadditive on disjoint sets since combining two independent outputs into their sum cannot raise their joint entropy. Adding a packet increases it by at most $`\rho R`$, by independent convolution and $`C_\tau\le\rho R`$.
* A deterministic map with fibers of size at most $M$ loses at most $`\ln M`$ of entropy at any order. For Shannon entropy use the chain rule, for orders zero and infinity count points, and otherwise compare the power sum in each fiber with that of the same mass divided equally over $M$ points. Therefore the same $rD(v)$ upper bound for the cost of each join applies, with $D(v)$ the scalar log fiber size in the cited proof.
* Equation (6) is the fixed packet input. At infinity this is already the [weighted fiber estimate (6)](critical-samples-with-several-simultaneous-linear-images.md#arbitrary-vectors-on-fixed-packets-of-periods), since the best translate of $W$ in the affine slice cost has mass equal to the peak of the quotient law. Changing $qH/m$ to $`\rho`$ costs $o(1)$ per fixed packet.

Consequently the limiting deficit per packet period is $o(m)$ with high probability if $Q=O(qs)$. The deletion estimate there gives $`F(I)\le o(1)|I|`$ on all remaining finite sets of pairs. A single fixed packet uses (6) alone. The [trimming argument](critical-samples-with-several-simultaneous-linear-images.md#from-packets-to-arbitrary-overlapping-inputs) uses only (5), direct sum additivity, the log alphabet bound and monotonicity under independent convolution. In particular the fraction of crossing inputs is at most the fixed polynomial degree divided by $L$ for a suitable offset. Take $L$ large at each fixed tolerance before applying (6). The [norm and full sample argument](critical-samples-with-several-simultaneous-linear-images.md#transfer-and-the-matching-upper-bound) transfers every fiber exactly and restores omitted rows at cost $`o(|J|)`$ under the stated second moment bound. This proves (2).

## The upper bound for repeated laws

At $q=n$ consider first one packet index with common input law $`\mu`$ at every label. For any fixed $W$ and fixed list of input cosets modulo $W$, the output has at most

~~~math
            \exp\big((\dim W)(S+O(Q))\big)
                      =\exp\big(m\rho\dim W+o_L(m)\big)
~~~

possible values by [affine reconstruction (9)](critical-samples-with-several-simultaneous-linear-images.md#transfer-and-the-matching-upper-bound). Indeed choose $`\dim W`$ coefficient coordinates injective on each coset. Their weighted sums determine all coordinates at the unit since the offsets are fixed. The bounded alphabet estimate applies separately to each selected sum.

For $`\tau\ge1`$ this gives an upper bound $`m C_\tau(\mu)+o_L(m)`$ for the output entropy. Include the coset list in the output, whose entropy can only increase. The new entropy is at most the entropy of the list, $`mH_\tau(\mu\bmod W)`$, plus the log conditional support bound by the fiber inequality above. Minimize over $W$.

For $`0\le\tau<1`$ fix the empirical law $`\nu`$ of the $m$ packets. Its probability is at most $`\exp(-mD(\nu\Vert\mu))`$, since each such sequence has this likelihood ratio relative to the product law of $`\nu`$. There are at most $`\exp(m\mathsf H(\nu\bmod W))`$ possible coset lists by the same elementary type count. Thus this empirical law produces at most $`\exp(m C_1(\nu)+o_L(m))`$ outputs by minimizing over $W$. For $`0<\tau<1`$ its contribution to the output power sum is at most

~~~math
       \exp\left(m(1-\tau)C_1(\nu)
                      -m\tau D(\nu\Vert\mu)+o_L(m)\right)
~~~

by concavity. Sum this bound over the polynomially many empirical laws using subadditivity of the power $`\tau`$. This gives the upper bound $`m C_\tau(\mu)+o_L(m)`$ by (1). At zero just sum the support bounds over empirical laws supported by $`\mu`$.

Finally use disjoint packets with a common offset on all labels, trimming at most a fraction $K/L$ of the period indices when the input degree bound is $K$. Use subadditivity on independent sums and charge each omitted input its log alphabet size. Direct sum additivity and (5) bound the sum of the remaining costs per row by $`C_\tau(Z)`$. The total error is $`o_L(|J|)+O(K|J|/L)`$, with the sequence limit first. Letting $L$ grow proves (3).
