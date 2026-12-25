# Common subset sums of independent returns

## An intersection in the prime cycle

Let $p$ be an odd prime of bit length $n$, and let $x$ have order at least $n$ modulo $p$. For even $m$, choose uniformly a list $`I=(i_1,\ldots,i_m)`$ in $[0,n)$ and signs $\sigma$ subject to

~~~math
        \sum_h\sigma_h=0,\qquad \sum_h\sigma_h x^{i_h}=0\bmod p.
~~~

Repetitions are allowed. Take the ordinary subset sums of this signed list,

~~~math
 D(I)=\sum_{h=1}^m\{0,\sigma_h x^{i_h}\}
     =\left\{\frac12\sum_{h=1}^m\epsilon_h x^{i_h}:
                                     \epsilon_h\in\{\pm1\}\right\}.
~~~

The equality uses the return, and shows that $D(I)$ depends only on the positions. There is no balance restriction on $\epsilon$. For $k$ independent samples define

~~~math
       C_k=\left|\bigcap_{j=1}^k D(I_j)\right|,
       \qquad \pi(v)=\Pr\{v\in D(I)\},\qquad
       \mathbb E C_k=\sum_{v\bmod p}\pi(v)^k .
~~~

All multiplicities of representations have been discarded. The empty sum always contributes one.

Write $L=\ln2$, $J(t)=t-1-\ln t$ for $t>0$ and $`c_*=J(L)=0.0596601\ldots`$. Put $`S=\ln|\sum_{i=0}^{n-1}\{0,x^i\}|`$.

**Theorem.** Suppose uniform exponential growth fails. On any minimizing sequence on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands), take $m$ even with $S/m\to a$ for any fixed $`1\le a<\infty`$. Then for every fixed integer $k\ge2$,

~~~math
       \boxed{\displaystyle
         \lim \frac1m\ln\mathbb E C_k=(L-kc_*)_+ .}                   \tag{1}
~~~

Here $`u_+=\max(u,0)`$. In particular the expected intersection grows exponentially through eleven samples, and has zero exponential rate starting at twelve. For $k\ge7$ we also get, for every $`0<b<1`$,

~~~math
       \boxed{\displaystyle
         \lim -\frac1m\ln\Pr\{C_k\ge2^{bm}\}=bk c_* .}              \tag{2}
~~~

Under uniform exponential growth $`\ln\mathbb E C_2=o(m)`$ on **every** sequence with $m\to\infty$, $m/n\to0$. In fact every fixed positive exponential rate for the intersection has superexponentially small probability on these sequences.

Thus a sufficient and necessary estimate is the following finite inequality for some $`m_0,\eta>0`$, all eligible $p,x$ and all even $`m_0\le m\le\eta n`$,

~~~math
                     \boxed{\mathbb E C_2\le e^{m/2}.}              \tag{3}
~~~

Indeed $`L-2c_*=0.5738269\ldots>1/2`$ and one can take $m$ nearest even to $S$ under failure. The sequential assertion in the other direction gives the cutoffs by contradiction. Another sufficient test is $`\mathbb E C_{11}\le e^{m/32}`$, since $`L-11c_*>1/32`$. Proving either estimate without a growth assumption remains open.

## The cost of the individual lists

Work under the failure hypothesis. We have $S\to\infty$ and $s=S/n\to0$. Write $M$ for the number of returning signed lists. By the [return exponent](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers) and the central binomial coefficient,

~~~math
                 m^{-1}\ln M=\ln(2n)-1-\ln a+o(1).
~~~

Condition the $k$ samples on an event $E$ of the form $`C_k\ge e^{ym}`$, with $0\le y\le L$. In upper bounds on the probability we can restrict to subsequences on which $`d_m=-m^{-1}\ln\Pr(E)`$ is bounded. Shuffle the $km$ slots together uniformly with a label $j$ for the originating list, preserving the relative order in each list. Thus the label word is independent and uniform among words with $m$ copies of each label. Denote by $U$ this shuffled word of labels, positions and original signs. With $\mathsf H$ denoting Shannon entropy,

~~~math
    \mathsf H(U)/m=k(\ln(2kn)-1-\ln a)-d_m+o(1).                     \tag{4}
~~~

Given the lists, draw $r$ independent uniform common values. At each draw choose in every list a representation by signs $\epsilon$ as above, uniformly among ties. Add these $r$ signs per slot to make the full word $W$. It is exchangeable since $E$ and the sampling rule respect all permutations within the lists. A single list of added signs at any layer, together with its positions, recovers that layer's value. Consequently

~~~math
       \mathsf H(W)\ge \mathsf H(U)+rmy,\qquad
       \mathsf H(\text{all added signs on label }j\mid U)\ge rmy .
                                                                         \tag{5}
~~~

Here $r$ is fixed before taking limits.

We use the [short block estimate (3)](the-threshold-for-intersections-of-zero-subrelation-sums.md#what-a-short-block-costs) in the [common prefix form (7)](high-girth-contractions-for-all-returning-signings.md#charging-the-rank-under-a-common-list-law). It applies since (4) gives entropy at least $`km\ln n-O_k(m)`$ even upon removing the signs and labels. The zero totals for $U$ come from the vector $`\sigma e_j`$, where the $`e_j`$ are the standard basis vectors of $\mathbb Q^k$. For $W$ we will use differences of the $k$ representations in each layer. All the value functions have fixed finite integer coordinates.

Given the chosen prefix of $o(m)$ full letters, let $`\nu_{ij}/k`$ be the conditional next-letter probability of site $i$ and label $j$. Thus $`\sum_{i,j}\nu_{ij}=k`$. Declare a full pattern at $i$ active if its joint probability with $i$ reaches $\eta'/n$ for the threshold $\eta'\to0$ in that estimate. Write $T$ for the active pairs $(i,j)$, those having at least one such pattern. Put $`t_{ij}=a/(n\nu_{ij})`$ on $T$. The original-sign rank at site $i$ counts its active labels. Hence

~~~math
 \begin{aligned}
   \mathsf H(U)/m &\le k\mathbb E\mathsf H(\nu/k)+kL
                                 -(a/n)\mathbb E|T|+o(1),
   \\ d_m &\ge\mathbb E\sum_{(i,j)\in T}\nu_{ij}J(t_{ij})-o(1).
 \end{aligned}                                                        \tag{6}
~~~

For the second line substitute (4). The omitted terms from $T^c$ are bounded below by $\epsilon\ln(\epsilon/k)-\epsilon(1+\ln a)$ with $`\epsilon=\sum_{T^c}\nu_{ij}=o(1)`$ uniformly, by the log sum inequality. All expectations in the profile estimates include the random prefix.

## Charging the same value in several lists

At $(i,j)\in T$ mark layer $l$ if there are two active patterns with this label, the same original sign and the same first $l-1$ added signs but opposite signs at layer $l$. Write $`u_{ij}`$ for the fraction of marked layers. Put

~~~math
     A=\mathbb E\sum_T \nu_{ij}u_{ij},\qquad
     B=\mathbb E\sum_T \nu_{ij}u_{ij}(L-t_{ij}),\qquad
     c=1-1/k,\quad \delta=1/L-1.
~~~

Thus $0\le A\le k$. We claim the following three inequalities with errors tending to zero first as $m\to\infty$ and then $r\to\infty$,

~~~math
       d_m\ge c_* A+\delta B-o(1),\qquad
       y\le (L/k)A+o(1),\qquad
       y\le (L/k)A+c B+o(1).                                       \tag{7}
~~~

First use $J\ge0$ and then the tangent $`J(t)\ge c_*+\delta(L-t)`$ in (6).

For the second inequality, condition on $U$. Revealing the missing prefix signs costs $o(m)$ at fixed $r$. For the rest use subadditivity and condition at each slot only on the full prefix and the slot's position, label and original sign. Introduce the flag of activity at a cost of at most $L$ per slot. On active patterns the successive added signs have at most $`ru_{ij}L`$ entropy altogether, since an unmarked layer is determined by the earlier signs. Inactive patterns cost $o(1)$ per slot at fixed $r$. The sum of the $k$ individual conditional entropies in (5) is therefore at most $`rmLA+O_k(m)+o_r(m)`$, where $`o_r(m)/m\to0`$ for fixed $r$. This proves the second inequality.

For the third take the linear map

~~~math
       D(v_1,\ldots,v_k)=(v_1-v_k,\ldots,v_{k-1}-v_k).
~~~

Use the full word estimate with the $r$ successive vectors $`\epsilon_l D e_j`$. The total of each vector against the powers is zero by equality of the chosen readings. At site $i$ project the span of active vectors successively onto the first $l$ layers. At every label marked for layer $l$, subtracting its two witnessing vectors gives zero on the earlier layers and $`\pm2D e_j`$ on the new layer. Any $k-1$ of the $`D e_j`$ are independent. Consequently the increase in rank is at least $c$ times the number of marked labels, including when all $k$ are marked. This is the only loss due to sharing a value.

The entropy upper bound is now

~~~math
 \frac{\mathsf H(W)}m\le
       k\ln(kn)+O_k(1)+rLA
        -rc\,\mathbb E\sum_T \nu_{ij}u_{ij}t_{ij}+o_r(1).
~~~

Here the one-letter sign bound is the same as above. By (4) and (5), subtracting $\mathsf H(U)/m$ and dividing by $r$ proves the last inequality of (7). This use of the short block estimate needs the full prefix even for the first projection in (6). Its rank is computed from the projection of the same active full patterns.

Since $`0<\delta<c`$ for $k\ge2$, average the two bounds for $y$ with weight $\delta/c$ on the last. This gives

~~~math
            y-d_m\le (L/k-c_*)A+o(1)\le (L-kc_*)_++o(1).            \tag{8}
~~~

Partition $[0,L]$ into a fixed fine mesh for $`m^{-1}\ln C_k`$. Apply (8) to the upper tail at the left endpoint in each interval and then send the mesh to zero. This proves the upper bound in (1). For $k\ge7$ one has $`(k-1)c_*\ge1-L`$. Use weight $`(1-L)/((k-1)c_*)`$ instead. This gives $`d_m\ge k c_* y/L-o(1)`$, the upper bound on probability in (2).

## A common interval attains both bounds

We first justify a local fact. On a fixed positive fraction of the positions of length $n'$ take a returning list of even length $m'$ with $n's/m'\to L$. The positions form an interval. Under the local returning law,

~~~math
                          \ln|D(I)|/m'\to L                          \tag{9}
~~~

in probability. The [interval return formula (3)–(4)](what-a-partial-word-reveals-about-a-return.md#words-at-successive-widths) gives $\ln M'=m'(\ln(2n')-L)+o(m')$ for the local total. The same short block estimate applies at this width because the length is a fixed fraction of $n$, and translation multiplies the reading by a unit.

Here are details allowing an arbitrary value of maximum multiplicity. For each list take a largest fiber of the unrestricted sign reading, choosing uniformly among tied values. Draw $r$ independent uniform signings in it and attach them to the original return. Let $V$ be the fiber size. The resulting entropy is at least $\ln M'+r\mathbb E\ln V$. Use the common prefix estimate on this one list, with next-position probabilities $`\nu_i`$, active sites $T$ and $`t_i=L/(n'\nu_i)`$. The original-sign projection gives

~~~math
            \mathbb E[\ln n'-\mathsf H(\nu)+L|T|/n']\le L+o(1).
~~~

This forces $\mathbb E(\ln n'-\mathsf H(\nu))=o(1)$. Indeed, for $`0<\xi<1`$ compare $\nu$ by relative entropy with the distribution proportional to one on $T$ and $\xi$ off $T$. With $`x=|T|/n'`$ this gives $\ln n'-\mathsf H(\nu)\ge-\ln(x+\xi(1-x))-o(1)$. Use $-\ln w\ge1-w$ and choose $`\xi<1-L`$. Then $\mathbb E(1-x)=o(1)$, giving the claim.

Mark the free layers as in (7). Use the differences of each of the last $r-1$ readings from the first as zero totals. The rank at a site is at least the number of marked layers minus one, since passing from all readings to differences loses at most one dimension. The entropy bound on the added layers gives

~~~math
 \frac{\mathbb E\ln V}{m'}
      \le \mathbb E\sum_{i\in T}\nu_i(L-t_i)_++O(1/r)+o_r(1)
      \le L\,\mathbb E\sum_i|\nu_i-1/n'|+O(1/r)+o_r(1).
~~~

The last expectation tends to zero by Pinsker's inequality. Let $r$ grow. Since $`|D(I)|\ge 2^{m'}/V`$, this proves (9).

Now fix $`0<u\le1`$. In each of the independent lists take an even number $m'=um+O(1)$ of slots on the **same** interval of fraction $uL/a$ of the positions. Use a disjoint interval of fraction $(1-u)/a$ for all remaining slots, omitting it when $u=1$. Allow all interleavings and require separate balanced returns. The [two-interval count (8)](the-cost-of-choosing-the-free-slots-after-seeing-the-list.md#two-intervals-attain-the-rate) gives joint probability

~~~math
                          \exp(-k u c_* m+o(m)).                     \tag{10}
~~~

Under this condition the first intervals have independent local returning laws. Their sets of sums are contained in the full sets by using no slots from the other interval. They all lie in a single deterministic set of at most $\exp(Lm'+o(m))$ residues, by [boxing the embeddings (9)](what-a-partial-word-reveals-about-a-return.md#costs-on-a-single-interval) on that interval. Indeed the coefficients have absolute value at most $m$ and the error $O(d\ln(6n))$ for the lifting degree $d$ is $o(m)$.

By (9) the expected local size is $\exp(Lm'+o(m))$. Summing the $`k`$th powers of local inclusion probabilities and using the power mean inequality on the common ambient set gives the same lower exponent for the expected local intersection. Since its size is at most $2^{m'}$, it has size at least $\exp((L-\epsilon)m')$ with probability $\exp(-o(m))$ for every fixed $\epsilon>0$.

Taking $u=1$ now proves the lower bound in (1), also using $`C_k\ge1`$. For (2) take $u>b$, choose $\epsilon$ small enough and then let $u\downarrow b$.

## When growth is uniform

We include the tail detail since convergence in probability of the paired fraction alone would not control the expectation. Group slots by powers up to sign, adjusting signs to a fixed representative. In a signed word let $R$ count all slots in groups other than canceling pairs. Let $`M_l^{\rm bad}`$ count length $l$ words whose signed power sum vanishes, with no restriction on sign balance and with $R\ge\gamma l$. For $l=m,2m$, every fixed $\gamma>0$ and every fixed $B>0$,

~~~math
                   M_l^{\rm bad}/M_l\le e^{-Bl}                      \tag{11}
~~~

eventually on any sparse sequence under uniform growth. Here $`M_l`$ includes the usual balance requirement.

Indeed use the [pair generating functions (4), (6) and (7)](a-test-using-four-signings-of-the-same-list.md#the-contribution-of-pairs), marking these $R$ slots by a fixed factor $A>1$ each as in the [marked argument](a-test-using-four-signings-of-the-same-list.md#typical-lists-under-uniform-growth). In detail, let $`b_i\le2`$ be the numbers of original positions for the representatives, $`V=\sum b_i^2`$, $z=\sqrt{l/(2V)}=o(1)$. At net sign zero the series at a group is at most $`\exp(b_i^2z^2+O_A(z^4))`$, since the paired term is unmarked. At nonzero net sign $`h_i`$ it is at most $`\exp(b_i^2 z^2)(C_A z)^{|h_i|}`$ by evaluating the unmarked series at $Az$ and absorbing the extra factor in the base. Sum over returning integer vectors using (4) there with $`C_A z`$. Uniform growth bounds the dissociated fraction away from zero, so the error in the log is $o(l)$ for fixed $A$. Thus the marked count divided by $l!$ is at most $z^{-l}\exp(Vz^2+o(l))$. The balanced paired lower bound there matches this exponent for $`M_l/l!`$. Taking $A$ sufficiently large proves (11). The same formulas give $`M_{2m}/M_m^2=\exp(O(m))`$.

Now take the two independent signed lists. Outside a set of superexponentially small probability, $`R<\gamma m`$ on each. Also every signing of the concatenated positions with power sum zero has fewer than $2\gamma m$ exceptions. Indeed the probability of a counterexample is at most $`2^{2m}M_{2m}^{\rm bad}/M_m^2`$ by counting a witnessing signing and allowing all original signs. Use (11) at $2m$.

For any common value join its first representation by unrestricted signs to the negative of its second. This gives just such a signing of the concatenation. A slot in a good pair in the first original list that is also in a good pair in the concatenation must be paired with the very same slot as before, since the group has only two slots in the concatenation. The corresponding readings cancel. Thus twice the common value can be written using at most $3\gamma m$ slots from the first list, so

~~~math
                      C_2\le\sum_{j\le3\gamma m}\binom mj2^j .
~~~

The upper exponential rate tends to zero with $\gamma$. On the exceptional event use $`C_2\le 2^m`$. This proves the remaining assertions.
