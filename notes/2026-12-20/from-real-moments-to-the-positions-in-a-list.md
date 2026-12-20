# From real moments to the positions in a list

A sharp bound for the mass of a set of targets determines the exponential rates of all real moments above one. In the reverse direction the moments on a small open interval determine the ranks and sizes of the individual masses that contribute. There is more information in the equality case. The **sum alone** then predicts a set on which any fixed number of positions are asymptotically independent uniform samples. This applies to ordinary subsets, including a family selected by an arbitrary set of target sums.

## All real orders above one

Use the [hypotheses of the target bound](the-largest-mass-of-a-set-of-targets-for-a-sum-of-powers.md#the-bound-at-every-prime) with either sampling rule. Let $Q(y)$ be the probability of sum $y$ and $M=m\sigma$, $j/M\to\lambda>0$. For each fixed real $r>1$ set

~~~math
  Z_r=\sum_y Q(y)^r,\qquad t=\frac{r\lambda}{r-1},\qquad s=\min(1,t).
~~~

Then

~~~math
      \boxed{\displaystyle
      \limsup M^{-1}\ln Z_r\le L(r)
             =r\lambda\ln s-(r-1)s .}                                \tag{1}
~~~

There is equality in the limit on the long unit intervals of that theorem, where $\sigma=H$ and $d\ln(6m)=o(M)$.

Indeed, order the positive masses decreasingly, breaking ties arbitrarily. For ranks between $\exp(aM)$ and $\exp(bM)$, with $0\le a<b\le1$, each mass is at most $K_j(\lceil e^{bM}\rceil)e^{-aM}$ and their total is at most $K_j(\lceil e^{bM}\rceil)$. Thus their contribution to the upper exponent is at most

~~~math
                       r F(\lambda,b)-(r-1)a .
~~~

Beyond rank $\exp(M)$ the exponent is at most $-(r-1)$. Take a fixed partition and then let its mesh tend to zero. The maximum of $r F(\lambda,z)-(r-1)z$ on $[0,1]$ is attained uniquely at $s$, with value $L(r)$. For the reverse bound apply Hölder to the top $\lceil e^{sM}\rceil$ targets and use sharpness there.

## Extracting individual masses

Suppose equality holds in the limit in (1) at $r$. Give the targets the probabilities $\pi_r(y)=Q(y)^r/Z_r$ and write $Y$ for the random target. Then

~~~math
 \frac{\ln\mathop{\mathrm{rank}}(Y)}M\longrightarrow s,\qquad
 \frac{-\ln Q(Y)}M\longrightarrow s-\lambda\ln s,\qquad
 \frac{-\ln\pi_r(Y)}M\longrightarrow s .                            \tag{2}
~~~

Each fixed positive error has exponentially small probability in $M$. The rank assertion follows from the unique maximum and the bound $e^{-(r-1)bM}$ beyond rank $e^{bM}$ for $b>1$. For the second assertion use the identity

~~~math
           \mathbb E_{\pi_r}\exp(h\ln Q(Y))=Z_{r+h}/Z_r .
~~~

Apply (1) for small fixed $h$ of either sign. Since $L'(r)=\lambda\ln s-s$ even at $t=1$, the exponential Markov inequality proves the result. The last assertion follows by substitution. The same moment bounds give convergence in mean by integrating the exponential tails. The normalized log rank is bounded by $-\ln Q(Y)/M$.

Choose the list $W$ uniformly given this target among lists with that sum under the specified sampling rule. Counting its possible values given $Y$ and using (2) gives

~~~math
              \mathsf H(Y)=sM+o(M),\qquad
              \mathsf H(W)=j\ln(sm)+o(M).                            \tag{3}
~~~

Thus the real moment calculation places the list at equality in the entropy estimate. For example $r=3/2$ and $\lambda=1/6$ give $s=1/2$. There is no need to sample an integer number of copies to define this law.

## An inverse theorem for one sum

Use the same label assumptions. Let $W$ be any exchangeable list, $Y=S(W)$, and assume

~~~math
       0<\lambda\le s\le1,\qquad
       \mathsf H(Y)\le sM+o(M),\qquad
       \mathsf H(W)\ge j\ln(sm)-o(M).                                \tag{4}
~~~

The same argument works when $s=1$ and $\lambda>1$. Then (3) holds and there is a set $T_Y$ of $\lfloor sm\rfloor$ sites determined by $Y$ such that for every fixed $h$,

~~~math
 \boxed{\displaystyle
   \mathbb E\left\|
        \mathcal L(W_1,\ldots,W_h\mid Y)-U_{T_Y}^{\otimes h}
                   \right\|_{\rm TV}\longrightarrow0 .}              \tag{5}
~~~

Here $U_T$ is uniform on $T$. One can take the sites with largest one-slot probabilities given $Y$, using a fixed tie rule. The result for a [pair of lists with equal sums](the-conditional-law-of-a-fixed-number-of-slots-at-a-return.md#the-posterior-at-the-common-sum) also controls rare large posterior probabilities in that particular case.

### Prediction from a prefix

Use the [block proof of the target bound](the-largest-mass-of-a-set-of-targets-for-a-sum-of-powers.md#how-much-information-a-short-block-carries) with $\tau=s$. The unique optimizer is $s$. The input entropy in (4) attains the upper bound, so decreasing the output bound by any fixed positive multiple of $M$ is impossible. This gives (3).

Here and below the subsequence arguments prove convergence on the full sequence by applying them to any putative violating subsequence. Let the errors in that proof go slowly to zero by diagonal selection. The prefix $A_0$ then has length $b=o(j)$. In the notation of that proof $z\to s$ by uniqueness. The Jensen gap for $\ln(z_{A_0}+a)$ tends to zero and $\mathbb E D(P_{A_0}\Vert Q_{A_0})\to0$ since both enter with strictly negative limiting coefficients in the upper estimate. The logarithm has second derivative at most $-1/4$ on $(0,2]$, so $z_{A_0}\to s$ in mean square. Pinsker's inequality now gives

~~~math
       h_b=\ln(sm)+o(1),\qquad
       \mathbb E\|P_{A_0}-U_{T_{A_0}}\|_{\rm TV}=o(1)
~~~

after resizing the set to $\lfloor sm\rfloor$ sites. The entropy assertion follows from the single-letter upper bound and (3) by subadditivity.

For every prefix $A$ of length $a_j$ with $a_j/j\to c\in(0,1)$ we consequently have

~~~math
        h_{a_j}=\ln(sm)+o(1),\qquad
        \mathbb E\|P_A-U_{T_A}\|_{\rm TV}=o(1),                       \tag{6}
~~~

where $P_A$ is the next-slot law and $T_A$ consists of its $\lfloor sm\rfloor$ largest entries. Indeed monotonicity forces the entropy assertion, since the first $b$ slots can save only $O(b)=o(j)$ relative to $\ln(sm)$ and a fixed entropy loss would persist to the end. The averaged divergence of $P_A$ from $P_{A_0}$ equals $h_b-h_{a_j}$ by exchangeability. Finally choosing the largest entries minimizes total variation to a uniform law on a set of the specified size.

If $V$ is a further block with length a positive limiting fraction of $j$ and a positive fraction still unused, then

~~~math
           \mathsf H(S(V)\mid A)=sM+o(M),\qquad I(Y;A)=o(M).          \tag{7}
~~~

For the lower bound apply the same independent probe comparison to $V$ given $A$. The proof of (3) of the target bound needs only a small drop of one-letter entropy across the block, a positive length fraction and the $O(M)$ upper estimate, all available here. At threshold $1/(2m)$ all but $o(m)$ sites of $T_A$ in expectation qualify by (6). The comparison gives the lower bound. For the other direction the entire suffix has averaged divergence $o(M)$ from the product with one-letter law $P_A$, by (3), (6) and the chain rule. Hence $V$ has conditional information $o(M)$ about the remainder given $A$. Revealing that remainder gives $\mathsf H(S(V)\mid A)\le\mathsf H(Y\mid A)+o(M)$. This proves (7). All these estimates hold uniformly for fractions in compact subintervals of the indicated ranges, by subsequence selection.

### Two independent lists given their sum

Draw two copies independently given $Y$. From each take a prefix $A_i$ of length $\lfloor j/6\rfloor$ and following block $V_i$ of length $l_i$ between $L=\lfloor j/8\rfloor$ and $2L$. Write $A=(A_1,A_2)$, $T_i=T_{A_i}$, $P_i=P_{A_i}$, and

~~~math
                 D_{l_1,l_2}=S(V_1)-S(V_2).
~~~

The information between the two extended prefixes is $o(M)$ by (7) and conditional independence, even if we enlarge each block up to $3L$. The information between the two **full** lists equals $\mathsf H(Y)$. We claim that uniformly in these lengths

~~~math
               \mathsf H(D_{l_1,l_2}\mid A)=sM+o(M).                 \tag{8}
~~~

For the lower estimate condition also on $V_2$. By (7) this leaves $sM+o(M)$ entropy in $S(V_1)$, since the information cost beyond $A_1$ is $o(M)$. For the upper estimate let $C$ consist of the two remaining suffixes. Given $A,C$ the difference is known. Consequently its entropy given $A$ is at most $I(V_1,V_2;C\mid A)$. This information is at most $\mathsf H(Y)+o(M)$. Indeed the joint entropy of both lists is twice the entropy of one minus $\mathsf H(Y)$, and splitting either individual list into its three parts costs only $o(M)$ in total entropy by (3), (6) and the chain rule. Subadditivity on each part across the two lists gives the bound.

We need a law almost invariant under adding a single label from **either** predicted set. Mix the conditional laws of $D_{l_1,l_2}$ given $A$ with independent uniform lengths in $[L,2L]$, and call this law $\mu_A$. Then

~~~math
            \mathsf H(\mu_A)\ \text{has mean }sM+o(M),\qquad
       \mathbb E\sum_i P_b(i)\|\mu_A-\tau_{g_i}\mu_A\|_{\rm TV}=o(1)
                        \quad(b=1,2),                                \tag{9}
~~~

where $\tau_g$ denotes translation. Mixing costs at most $2\ln(L+1)$ in entropy.

To prove the variation assertion, add one slot $J$ to block one. We claim $I(J;V_1,A_2,V_2\mid A_1)=o(1)$. In fact its information about the old part of its own list given $A_1$ is $o(1)$ by (6). Its additional information about the extended second prefix is also $o(1)$. To see this, sum those additional informations over the successive letters of the first block up to $3L$. The sum is $o(M)$ by (7). Each summand is the difference between two nonincreasing conditional one-letter entropies. The first is $\ln(sm)+o(1)$ uniformly by (6), and the second conditions also on the extended second prefix. A fixed positive difference by $2L$ would therefore persist up to $3L$, which is impossible.

Write $D$ for the old difference and $D'=D+g_J$. We have

~~~math
       I(J;D'\mid A)=\mathsf H(D'\mid A)-\mathsf H(D\mid A)
                                          +I(J;D\mid A).
~~~

The last term is $o(1)$. The entropy differences telescope to $o(1)$ on averaging over the first length by (8). Thus, in mean total variation, the joint law given $A$ of $(J,D)$ can be replaced by $P_1$ times the old conditional law, and that of $(J,D')$ by $P_1$ times the new one. This follows from Pinsker and the information estimates including the cost of $A_2$. Since $D'=D+g_J$, mixing over lengths proves (9) for $b=1$, the new mixture differing by at most $1/(L+1)$ in variation from the old one. For block two use $-g_J$ and translation invariance of the distance.

### Why the predicted sets agree

Let $T=T_1\cup T_2$. Equations (6) and (9) give

~~~math
         \mathbb E\sum_{i\in T}\|\mu_A-\tau_{g_i}\mu_A\|_{\rm TV}=o(m).
~~~

Given $A$, offer each site of $T$ with probability $q=O(\sigma)$ and add each offered label with a fixed probability $v$. Use independent coins and let $G$ be the offers and $Z$ the added sum. Then

~~~math
                     \mathsf H(Z\mid A,G)\le sM+o(M).                \tag{10}
~~~

Indeed add $Z$ to an independent draw from $\mu_A$ given $A$. Each coin increases the entropy by at most $\ln 2$ times the translation distance, since the two possible laws have a common part of mass one minus that distance. Revealing a flag for the common part costs no information about the coin and the remaining information is at most the coin entropy. Independent additions only decrease this bound.

Use the [available signs lower bound](a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md#entropy-of-the-available-signs) with fixed accuracy $\eta$, auxiliary size $4\lceil M/4\rceil$ and then fixed sufficiently small offer parameter $\delta$ as in the target proof. For those choices $q=O(\sigma)$ and

~~~math
                   (1-\eta)\sigma\mathbb E |T|\le sM+o(M).
~~~

Letting $\eta$ go to zero gives $\mathbb E|T_1\triangle T_2|=o(m)$. Thus conditional on $Y$ the two independent prefix estimates agree up to a vanishing fraction of sites. A deterministic set of size $\lfloor sm\rfloor$ minimizing the conditional expected symmetric difference from $T_1$ works at least as well as the random choice $T_2$.

Finally the information of the next $h$ slots of list one about $Y$ given $A_1$ is $o(1)$. Apply the same monotone entropy comparison used for (9), now summing up to a prefix of length $\lfloor j/2\rfloor$ with $Y$ itself as the extra variable. The total is $o(M)$ by (7). Given $A_1$ alone, the law of these $h$ slots differs from $P_1^{\otimes h}$ by $o(1)$ in mean total variation by (6) and the chain rule. Replacing $P_1$ by the uniform law on $T_1$ and then using the deterministic estimate from $Y$ proves (5) by averaging and exchangeability. Taking the largest one-slot probabilities can only improve the one-slot error, so the product law changes by $o(1)$ for fixed $h$.

### Conditional entropy up to a fixed fraction of the list

For each fixed $\delta>0$, uniformly for $1\le h\le(1-\delta)j$,

~~~math
 \begin{aligned}
  \mathsf H(W_1,\ldots,W_h\mid Y)&=h\ln(sm)+o(h),
  \\ \mathbb E D\big(\mathcal L(W_1,\ldots,W_h\mid Y)\Vert
                     \mathcal L(W_1\mid Y)^{\otimes h}\big)&=o(h).
 \end{aligned}
~~~

Indeed encoding membership in $T_Y$ gives $\mathsf H(W_1\mid Y)\le\ln(sm)+o(1)$ by (5). Conditional one-letter entropies decrease by exchangeability. A fixed deficit before $(1-\delta)j$ would persist to $(1-\delta/2)j$. On the intervening interval (6) gives unconditional one-letter entropies given the previous letters of $\ln(sm)+o(1)$, contradicting (7) by the information chain rule. Summing proves the first assertion, and subtraction gives the second.

The [neighboring moment estimates](adjacent-real-moments-and-the-rare-large-conditional-probabilities.md) use the one-slot conclusion to detect the contribution of rare events.

## Translation estimates for the predicted set

Now work on the long reductions with $m=n$, $M=nH$, $d\ln(6n)=o(M)$, using the first $n$ powers. For any stride $r$ with $rH\le C$ and $\mathbb Q(\beta^r)=\mathbb Q(\beta)$, use the contracting projection coefficients $b_l$ of $\beta^r$ and the integer shifts in the [missing translate estimate (5)](the-shifts-of-the-aligned-phases-at-the-factorial-crossing.md#an-explicit-cost-for-missing-translates). Then

~~~math
        \boxed{\displaystyle
        \mathbb E\sum_{l\ge1} b_l^2
                  |T_Y\triangle(T_Y+rl)|=o(rM)}                     \tag{11}
~~~

uniformly for these strides at fixed $C$.

To see this, apply (10) on $T_1$ alone with fair coins and offer probability $2cH$ for arbitrarily large fixed $c$. The collision probability of $Z$ averaged over the flags for a fixed pair of prefixes is

~~~math
     \mathbb E_\xi\prod_{i\in T_1}
                      (1-cH(1-\cos(2\pi \xi x^i/p)))
       \le\mathbb E_\xi\exp\left(-cH\sum_{i\in T_1}
                                       (1-\cos(2\pi \xi x^i/p))\right)
~~~

by Fourier inversion with uniform frequency $\xi$. Fixed sign changes leave the expression unchanged. Entropy dominates negative log collision probability, and Jensen allows us to average the flags first at each prefix. The cited estimate gives, writing $\Delta_r$ for the sum in (11),

~~~math
      sM+o(M)\ge H|T_1|+\frac{\mathbb E\Delta_r(T_1)}{4r}
                               -\epsilon_C(c)M-o(M),
           \qquad \epsilon_C(c)\to0 .
~~~

Send $c$ to infinity. Since $\sum b_l^2\le2rH$, modifying $T_1$ on $o(m)$ sites in expectation to recover $T_Y$ preserves the bound.

## One list at the first crossing

Use the [first crossing (6)](the-largest-mass-of-a-set-of-targets-for-a-sum-of-powers.md#a-first-crossing-using-only-ordinary-subsets) for ordinary subsets at the [selected long reductions](an-abel-walk-on-the-positions-of-two-lists-with-the-same-sum.md#a-single-sequence-for-all-fixed-parameters) that exist if uniform growth fails. Choose **any** family of at least $2^{-k}\binom nk$ subsets of size $k$ with at most $8^k$ sums. Choose a uniform member and order it randomly. By the crossing formula,

~~~math
       \lambda=\frac1{2\ln 8},\qquad
       \mathsf H(Y)\le k\ln 8=M/2+o(M),\qquad
       \mathsf H(W)\ge k\ln(n/2)-o(M).
~~~

Thus (5) holds with $s=1/2$. The sum predicts a half of the positions by sorting the conditional inclusion probabilities. Any fixed number of randomly ordered entries approach independent uniform draws on this half in mean total variation.

Use the [walk on positions](an-abel-walk-on-the-positions-of-two-lists-with-the-same-sum.md#a-finite-question), with the same binary step law $\nu$ and geometric stopping law $\mu_t$, starting from a uniform position of this one subset. For each fixed $0\le t<1$, the expected mass of the least likely $\lfloor n/2\rfloor$ positions tends to zero. Indeed (11) at stride one and the [comparison of the binary and projection weights](an-abel-walk-on-the-positions-of-two-lists-with-the-same-sum.md#a-single-sequence-for-all-fixed-parameters) give

~~~math
           \mathbb E\sum_l\nu(l)|T_Y\triangle(T_Y+l)|=o(n)
~~~

on the cycle. This persists for each fixed convolution power by the triangle inequality, hence for $\mu_t$ by truncation. By (5) with $h=1$ the walk lands in $T_Y$ with probability $1-o(1)$. The smallest half of the masses after seeing the subset have sum at most the probability of missing $T_Y$ for that subset.

In fact for each fixed $t<1$ and $c>0$, **exponentially few** members can have bottom mass at least $c$. Otherwise on a subsequence a proportion $\exp(-o(k))$ of members would have that property. Conditioning on them preserves (4), since it costs $o(M)$ in input entropy and cannot enlarge the set of sums. This contradicts the conclusion for the conditioned family. For the list crossing with replacement randomly permute the slots first. This preserves the sum and bottom mass and can only increase input entropy, so the same proof applies.

It would therefore suffice to find at the subset crossing, for one fixed walk parameter, $2^{-k}\binom nk\exp(-o(k))$ subsets with bottom mass bounded below by a fixed positive constant and with at most $8^k$ different sums. It suffices to do this along every sequence of eligible inputs with $k/n\to0$ at any unbounded sequence of bit lengths. This existence statement remains open.
