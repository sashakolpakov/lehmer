# The increase of the log inverse peak at two sample sizes

On any list $`y_1,\ldots,y_n`$ in a finite abelian group, let $`Y_I`$ denote the set of subset sums on $I$. Let $`Z_I`$ be the sum using independent fair bits. For a uniform $j$-set $I$ put

~~~math
  P(I)=-\ln \max_z\Pr(Z_I=z),\qquad P_j=\mathbb E P(I).
~~~

Take $2\le h\le n/2$ and set

~~~math
    D=P_{2h}-P_h,\qquad v=D/h,\qquad
    w=v+h^{-2},\qquad L=\ln(2/w).
~~~

We impose no assumption on the size of $`h\ln2-P_h`$. In particular the samples can already have many representations at the smaller size.

For uniform $h$-sets $`U_1,\ldots,U_r`$ with **any joint law**, and arbitrary positive integers $`q_j`$, we have

~~~math
 \boxed{\quad
 0\le\mathbb E\ln |q_1Y_{U_1}+\cdots+q_rY_{U_r}|-P_h
     \ll r h\sqrt w\,L+D\sum_{j=1}^r\ln(q_j+1).
 \quad}                                                             \tag{1}
~~~

The notation $qY$ means the sum of $q$ copies. Also, writing $`A_j`$ for the mean negative log collision probability on a uniform $j$-set,

~~~math
          0\le A_{2h}-P_h\ll h\sqrt{w L}+\ln(2h).                     \tag{2}
~~~

For the first $n$ powers at an $n$-bit prime, with multiplier of order at least $n$, put $`S=\ln|Y_{[n]}|`$. For sufficiently large primes, sufficiently small $S/n$ and $2\le h\le 2S$, we obtain

~~~math
 \boxed{\qquad
     0\le S-P_h
         \ll S\left(v\ln(n/S)+\sqrt v\,\ln^2(2/v)\right).
 \qquad}                                                            \tag{3}
~~~

In particular at any fixed $`0<\eta<1`$,

~~~math
      P_h\le(1-\eta)S
        \quad\Longrightarrow\quad
     P_{2h}-P_h\gg_\eta h/\ln(n/S).
~~~

The [previous comparison for the peak](how-much-a-small-increase-in-collision-entropy-leaves-unseen.md#consequence-for-the-original-subset-count) used sizes $h$ and $4h$. The new estimate uses only $h$ and $2h$. In particular its hypothesis involves the observed peak and can hold past $h\ln2=S$. It still allows a very small increase when the smaller sample already sees nearly the full log count.

## The entropy of the final state reading

Fix a $2h$-set $V$. Let $X$ be a word sampled uniformly in any largest fiber on $V$. Write $`X_C`$ for its restriction to $C$ and $`[X_C]`$ for the reading there. For uniform $U$ of size $h$ inside $V$ put

~~~math
       D(V)=P(V)-\mathbb E_{U\mid V} P(U).
~~~

It is nonnegative by independent addition and has mean $D$. The two bounds we need are

~~~math
 \begin{aligned}
       \mathbb E_{U\mid V}\big(h\ln2-\mathsf H(X_U)\big)&\le D(V),

       \\ \mathsf H([X_C])&\le P(V)\qquad (C\subseteq V).
 \end{aligned}                                                       \tag{4}
~~~

For the first use the maximum number of completions on $V\setminus U$, namely $2^h\exp(-P(V\setminus U))$. For the second the inside and outside readings determine each other. Given the inside reading, the two words are independent because the fiber then factors. Consequently

~~~math
       \mathsf H([X_C])
          =\mathsf H(X_C)+\mathsf H(X_{V\setminus C})-\mathsf H(X)
          \le 2h\ln2-\mathsf H(X)=P(V).
~~~

This charges the terminal reading in the [two-draw construction](two-conditional-draws-from-one-peak-fiber.md#canceling-the-intermediate-state) even if using the entire terminal bit vector would overestimate the required entropy by a term of order $h$.

## A repeated collision estimate

Write $I(qV)$ for the collision probability of the sum of $q$ independent copies of $`Z_V`$. For all integers $q\ge1$ and $1\le t\le h$, put $\ell=\lceil h/t\rceil$. We claim

~~~math
     -\ln I(qV)\le P(V)+\ell\ln((4qt+2)(q+1))
                               +2(4qt+2)D(V).                        \tag{5}
~~~

Here are the details. Partition $V$ as $A,T,R$ of sizes $h-\ell,\ell,h$. Cover $R$ by $t$ sets $`J_i`$ of size $\ell$, allowing overlaps, and put $`B_i=R\setminus J_i`$. Start with a state of law $`X_A`$. For each $i$ draw a fresh copy of $X$ given the current state on $A$, recording an input on $`J_i`$, an output on $T$ and a new state on $`B_i`$. Then draw from the conditional law given this new state, again recording an input on $`J_i`$ and an output on $T$, returning to a state on $A$. Each whole word has law $X$ by induction on the draws.

Repeat the $t$ pairs $q$ times. Make one further draw from a state on $A$ to one on $`B_1`$ using $`J_1`$. Run $q$ more rounds of $t$ pairs with $`B_1`$ as the starting state set and $`A\cup J_1`$ as the reservoir in place of $R$, using a cover of this reservoir by $t$ sets of size $\ell$. All sets are chosen on a template before a uniform relabeling onto $V$. There are $b=4qt+1$ draws, and each position outside $T$ occurs at least $q$ times among the inputs.

Include the initial state in the input vector. Its total entropy deficiency from independent fair bits, averaged over the relabeling, is at most $(b+1)D(V)$. Indeed, conditioning the next input also on the current state gives entropy at least $\ell\ln2$ minus the deficiency on the union of state and input sites. Each such union is a uniform $h$-set and the smaller initial state has the same deficiency bound in mean by extension. Use (4) and the chain rule. Fix a relabeling attaining at most this mean bound.

In the reading equation on each draw, add the readings of the old state, input, output and new state to get the same fixed total. Summing with alternating signs cancels each intermediate state. Thus the reading of the initial state plus the alternating input readings is determined by the last state reading and $\ell$ integer coefficients each with at most $b+1$ possibilities. By (4) its law $\nu$ has entropy at most $P(V)+\ell\ln(b+1)$. For the corresponding law $\mu$ using independent fair input bits, data processing gives $`\mathop{\mathrm{KL}}(\nu\Vert\mu)\le(b+1)D(V)`$. Jensen gives

~~~math
  -\ln\sum_z\mu(z)^2
      \le -\ln\sum_{\nu(z)>0}\nu(z)\frac{\mu(z)^2}{\nu(z)}
      \le\mathsf H(\nu)+2\mathop{\mathrm{KL}}(\nu\Vert\mu).
~~~

Signs only translate the fair laws. Discard the excess fair summands outside $T$, which cannot decrease collision probability. Finally the $q$ copies on $T$ have collision probability at least $(q+1)^{-\ell}$, and requiring simultaneous collisions on both parts proves (5).

Take $q=1$ and $t=\min(h,\lceil\sqrt{L/w}\rceil)$. The deficiency term after averaging is $O(h\sqrt{wL})$. If the cap is inactive the coefficient term has the same bound. At the cap $\ell=1$ and the coefficient term is $O(\ln(2h))$. This gives (2), using $`P_{2h}=P_h+D`$ and the elementary comparison of collision probability with peak probability.

## Repeated supports

In (5) choose $q=\lceil C L\rceil$ with $C$ a sufficiently large absolute constant and $t=\lceil w^{-1/2}\rceil\le h$. We have $`w\le\ln2+1/4<1`$. Both error terms in mean are $`O(h\sqrt w\,L)`$. Use on $V$ the integer relation lattice $`\Lambda_V`$ and a largest-rank minimizer $P$ of

~~~math
       \ln\det P+k\ln\tau,\qquad k=2h-\mathop{\mathrm{rank}}P,
                        \quad P\subseteq\Lambda_V ,
~~~

with $\tau$ sufficiently large and absolute. The [separate rank estimate (5)–(7)](the-real-linear-constraints-on-a-largest-binary-fiber.md#a-rank-bound-without-exact-labels) gives $\mathbb E k\ll D$. Indeed it bounds the rank on each $V$ by the mean entropy deficiency on its halves, before bounding that deficiency by a split deficit. Use (4) instead.

The [Gaussian comparison (9) and projected cube estimate](two-conditional-draws-from-one-peak-fiber.md#the-support-and-shannon-estimates) give

~~~math
 \begin{aligned}
  (1-C_1 e^{-c_1 q})\ln\det P&\le -\ln I(qV),
  \\ \ln|aY_V|&\le \ln\det P+k\ln(a+1)+\tfrac12\ln\binom{2h}k
                                     \qquad(a\ge1\text{ integral}).
 \end{aligned}
~~~

Choose $C$ after fixing $\tau$ to make $`C_1e^{-c_1 q}\le w/2`$. Since $`P_h\le h\ln2`$, the first inequality bounds $\mathbb E\ln\det P$ by $`P_h+O(h\sqrt w\,L)`$. By concavity $\mathbb E\ln\binom{2h}k\ll hw L$. Thus

~~~math
          \mathbb E\ln|aY_V|
                \le P_h+O(h\sqrt w\,L+D\ln(a+1)).                    \tag{6}
~~~

For (1) take a further uniform $h$-set $U$ independent of all $`U_j`$. Set $`B'=Y_U`$, $`A_j'=q_jY_{U_j}`$. As in the [shared-mask argument (11)](two-conditional-draws-from-one-peak-fiber.md#sharing-an-independent-mask),

~~~math
             |A_1'+\cdots+A_r'|\,|B'|^r
                   \le |rB'|\prod_j|A_j'+B'|.
~~~

Each $`U_j\cup U`$ separately is contained in a uniform $2h$-set by random extension. The same holds for $U$. Use (6) with $`a=q_j+1`$ or $a=r$, and $`\mathbb E\ln |B'|\ge P_h`$. The lower bound in (1) uses $`U_1`$ alone.

## The full prime cycle word

Let $`B_t(J)`$ be the minimum of log covolume plus $t$ times codimension over sublattices of integer relations on $J$. Put $u=\ln\sqrt2$, $`B=B_u([n])`$, $b=B/n$ and $`\ell_0=\ln(1/b)`$. The [binary lattice comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $S\le2B\le96S$. In particular $h\le4B$, and $b$ is sufficiently small.

First $D\gg1$. In fact the [degree argument (8)–(9)](the-real-linear-constraints-on-a-largest-binary-fiber.md#powers-and-their-reductions) gives $D\gg\min(d,h)$ for a nontorsion unit of degree $d$ reducing to the multiplier. In that argument the bound on projected rank uses only (4) on the uniform $2h$-set, with the minimizing lattice now taken on the full list. Its threshold $\ln\tau$ is fixed before the smallness cutoff for $b$. Thus $w\asymp v$.

Assume $v$ sufficiently small since otherwise (3) is immediate. For a mask $`J_\rho`$ retaining each site independently with probability $\rho$, the [unequal density estimate through (7)](how-much-a-small-increase-in-collision-entropy-leaves-unseen.md#repeating-the-estimate-at-unequal-densities) gives, for a choice of $`0<\rho\le1`$ with $n\rho\ll B L$,

~~~math
            B-\mathbb E B_u(J_\rho)\ll Bv\ell_0,\qquad k_0\ll Bv,     \tag{7}
~~~

where $`k_0`$ is the codimension at $4b$ on the full list. Here use the [single-word version of that argument](how-much-a-small-increase-in-collision-entropy-leaves-unseen.md#location-from-one-split). Its only probabilistic input on the projection side is the mean entropy deficiency of the restricted word on a uniform half, at most $D=hv$ by (4). Thus both the full-list rank bound and the entire thinning estimate apply with $v$ as defined here. Explicitly the parameter called $g$ there can be taken to be $2v$, giving $\rho=\min(1,C'\ln(1/v)b)$ for a sufficiently large absolute $C'$.

We compare $`B_u(J_\rho)`$ directly with the repeated supports. For any fixed $J$, the [Gaussian estimate (5)](the-frequency-band-at-a-nearly-sharp-collision-split.md#from-this-band-to-rank-and-support) and Fourier comparison at width $\sqrt{q/2}$ give

~~~math
        (1-C_2 e^{-c_2 q})B_u(J)\le -\ln I(qJ)\le \ln|qY_J| .
~~~

Indeed, just as in (9) of the two-draw proof, each factor $\cos^{2q}(\pi t)$ is bounded by the Gaussian characteristic function. Keep also the codimension term with coefficient $\ln\tau-1\ge u$ in the Gaussian estimate. Increase the constant in $q=\lceil CL\rceil$ to make $`C_2e^{-c_2 q}\le w/2`$.

Condition on $`|J_\rho|=j`$ and take a random ordering. Partition into $r=\max(1,\lceil j/h\rceil)$ groups, extending the last group uniformly to size $h$ if necessary. All groups separately are uniform $h$-sets. Their $q$-fold sumsets together contain $`qY_{J_\rho}`$. Apply (1) with all $`q_i=q`$ and then average $r\le1+j/h$. This proves

~~~math
     \mathbb E B_u(J_\rho)
        \le P_h+O\big((h+n\rho)\sqrt v\,L\big)
        \le P_h+O(B\sqrt v\, L^2).
~~~

Lastly the projected cube bound at $4b$ gives
$`S\le B+k_0\ln2+\tfrac12\ln\binom n{k_0}\le B+O(Bv(\ell_0+L))`$ by (7). Together the two comparisons prove (3).
