# Recovering the signed positions from a growing number of residue sums

## Recovery for every selection from one return

Suppose uniform exponential growth fails and take any minimizing pair on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). Let $p$ be the prime of bit length $n$, $x$ the multiplier of order at least $n$, and

~~~math
       S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad s=S/n\to0.
~~~

Take $m$ even, $m/S\to t\in(0,\infty)$. Draw $m$ independent uniform positions in $[0,n)$ with replacement, with $m/2$ plus and $m/2$ minus signs assigned to the slots. Write $P$ for the law conditional on a zero signed sum of the powers of $x$.

For any selection $G$ of slots write $N^+(G),N^-(G)$ for its two position count vectors, and $c(G)=N^+(G)-N^-(G)$. The reading at period $q$ is

~~~math
   R_q(c)=\left(\sum_{\substack{0\le i\lt n\\i\equiv j\bmod q}}
                     c_i x^i\right)_{0\le j\lt q}\quad\text{in }\mathbb F_p^q .
~~~

For the minimizing lift $\alpha$ put $`b_q=\ln M(\alpha^q)`$. Use the periods

~~~math
              1\le q\le n,\qquad b_q\ge C_t\sqrt{s}.                 \tag{1}
~~~

Here and below the positive constants can depend on $t$. This includes **every prime** $q$ between $`C'_t/\sqrt{s}`$ and $n$. Indeed $H=\ln M(\alpha)\sim s$, and for primes $`b_q=qH`$ by the [degree ratio and strict rank](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#the-rank-of-a-set-of-rows) under the [hypotheses at the minimizing inputs](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#local-equidistribution-at-minimizing-inputs).

**Theorem.** Define the list size

~~~math
    B_q(c)=\#\{c'\in\mathbb Z^n:\ \|c'\|_1\le\|c\|_1,
                                      \ R_q(c')=R_q(c)\}.
~~~

For all sufficiently late inputs and every $u\ge0$,

~~~math
     \boxed{\displaystyle
       P\left\{\max_{q\text{ in (1)},\ G}\ln B_q(c(G))\ge u\right\}
                        \le n\exp(O_t(S\sqrt{s})-u).}                \tag{2}
~~~

In particular the same exceptional event works for all $2^m$ selections, even though their total sums need not vanish. There is also a bound on the information lost about both signs. Allow any law $Q$ of the lists with $D(Q\Vert P)=o(S)$, and choose $q$ in (1) and $G$ by any rule, including randomization, after seeing the lists. In nats,

~~~math
   \boxed{\displaystyle
    \mathsf H_Q(N^+(G),N^-(G)\mid q,R_q(c(G)))
                 \ll_t S\sqrt{s}+\ln(2n)+D(Q\Vert P)=o(S).}          \tag{3}
~~~

For the full return $G=[m]$ we therefore have

~~~math
 \begin{aligned}
  \mathsf H_Q(R_q(c([m]))\mid q)
       &= m\left(\ln(2n/m)+1\right)-S\phi(m/S)+o(S),
  \\ \phi(v)&=\min(1,v)+v\ln(1/\min(1,v)).
 \end{aligned}                                                       \tag{4}
~~~

For $`0<t\le1`$ this becomes $m\ln(2/s)+o(S)$. The [fixed prime period law](how-much-a-periodic-reading-reveals-about-a-zero-subrelation.md#the-rank-for-an-arbitrary-fixed-period) gives $(q-1)m+o(S)$ for fixed prime $q$ in this range of $t$. The available information in the position counts prevents that law from extending past $q-1=\ln(2/s)$ by a fixed positive additive margin with the same $o(S)$ error. The location of the transition to (4) remains open.

## The cost of prescribing occurrences

Let $\rho$ be the original return probability before conditioning. Write

~~~math
        X(y)=\frac1n\sum_{i=0}^{n-1}\exp(2\pi\mathrm i y x^i/p).
~~~

By Fourier inversion $`\rho=\mathbb E_y|X(y)|^m`$ for $y$ uniform modulo $p$. After fixing any $r$ slots, the largest mass of the remaining signed sum is at most $`\mathbb E_y|X(y)|^{m-r}\le \rho^{1-r/m}`$ by Hölder, including $r=m$ by the empty product convention. Thus prescribing their positions costs at most $n^{-r}\rho^{-r/m}$ in probability under $P$.

Let $`A_i`$ be the total number of occurrences at $i$ in the full lists, ignoring signs. For prescribed nonnegative integer counts $`a_i`$ with sum $r$, union over the choices of slots. With $w=m\rho^{-1/m}/n$ we obtain

~~~math
        P\{A_i\ge a_i\text{ for all }i\}\le
                 \frac{w^r}{\prod_i a_i!},\qquad w\ll_t s.           \tag{5}
~~~

The last bound follows from the [return probability](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers), which gives $-\ln\rho=S\phi(m/S)+o(S)$. Throughout, the positions in the two lists are ordered and no pairing is assumed among the remaining signs.

## Integer relations of small total weight

We need a bound for arbitrary integer digits. For a nontorsion algebraic unit $\beta$ of log measure $b>0$ and $N\ge1$ put

~~~math
      Z_N(z)=
        \sum_{\substack{v\in\mathbb Z^N\\\sum_i v_i\beta^i=0}}
                       z^{\|v\|_1}.
~~~

For absolute $c,C>0$,

~~~math
            \ln Z_N(z)\le C N z^3
                       \qquad(0\lt z\le c\min(1,b)).                   \tag{6}
~~~

Indeed let $`y_i`$ be the angle of a Haar character at $\beta^i$ on the additive group of $\mathbb Z[\beta]$. Write $`F_N(u)`$ for the mean of $`\exp(u\sum_{i<N}\cos y_i)`$, starting at zero. We first use

~~~math
       \ln F_N(u)\le N\left(u^2/4+O(u^3)\right)
                      \qquad (0\lt u\le c_0\min(1,b)).                 \tag{7}
~~~

For $b\le 1/10$ this is the [leading coefficient estimate (11)](quadratic-exponential-moments-by-reinserting-pairs.md#the-leading-coefficient-on-a-fixed-fraction-of-the-interval).

For completeness consider $b>1/10$. Put $`\mathcal P(u)=\lim_N N^{-1}\ln F_N(u)`$ and $`M=\mathcal P'_+(u)`$. By the [character bound (2) and convexity (3)](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character), under the normalized exponential on sites $1,\ldots,N-1$ each nonzero label has cosine mean at most $M\le1$. The mean $A$ at the omitted site zero satisfies

~~~math
       A\le\frac{2uM}{1-e^{-2b}}.
~~~

This is the [projection inequality (6)](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#projection-identities-at-arbitrary-multiplicity) at label one in the initial unit direction. All labels $\beta^i,1\pm\beta^i$ there are nonzero for $i\ge1$. These two cited arguments work for arbitrary $b>0$ since the normalized projection weights sum to one and its squared initial diagonal is $1-e^{-2b}$. In particular $A=O(u)$, so $\mathcal P(u)=O(u^2)$ by inserting site zero and expanding the exponential to first order. Convexity now gives $M\le\mathcal P(2u)/u=O(u)$ and hence $A=O(u^2)$. Inserting site zero again, using $`\cos^2 y_0=(1+\cos(2y_0))/2`$ and the same mean bound $M$ at label two, gives $`F_N(u)/F_{N-1}(u)\le 1+u^2/4+O(u^3)`$. Here multiplication by the unit preserves Haar law and $`F_0=1`$. This proves (7).

To prove (6), integrate the product over sites of

~~~math
               1+2\sum_{k\ge1}z^k\cos(k y_i).
~~~

The product integral is $`Z_N(z)`$ by absolute convergence. For small $z$ truncation at $k=2$ costs an upper factor $\exp(O(z^3))$ per site since the truncated polynomial is at least $1/2$. Let $`I_0(u)`$ be the constant Fourier coefficient of $\exp(u\cos y)$. At $u=4z$ all Fourier coefficients of $`\exp(u\cos y)/I_0(u)`$ dominate those of the truncation. Indeed $`I_0(u)\le2`$, and before normalization the first two positive coefficients are at least $u/2$ and $u^2/8$. Since all coefficients are nonnegative, integration preserves this comparison after multiplying over the sites. Thus

~~~math
    \ln Z_N(z)\le O(Nz^3)+\ln F_N(4z)-N\ln I_0(4z).
~~~

Use $`\ln I_0(u)=u^2/4+O(u^4)`$ and (7), reducing the absolute constant in (6) if necessary.

## A single list of differences for all selections

For fixed $q$ count the vectors $v=c(G)-c'$ that occur for at least one $G$ and one candidate in $`B_q(c(G))`$. Call this count $`U_q`$. Each vector has $`\|v\|_1\le2m`$ and vanishes in each residue reading. These vanishings lift exactly to $\alpha$ since a nonzero row difference has absolute norm at most

~~~math
             (2m)^{\deg\alpha}\exp(nH)\lt p
~~~

by the [degree and height estimates](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). Dividing out the first power on a row gives an integer relation on consecutive powers of $\beta=\alpha^q$.

For fixed $v$ of weight $`l=\|v\|_1`$, the inequality $`\|c(G)-v\|_1\le\|c(G)\|_1`$ implies

~~~math
             \sum_i\min(A_i,|v_i|)\ge l/2.
~~~

Indeed the decrease from $`\|c(G)\|_1+\|v\|_1`$ to $`\|c(G)-v\|_1`$ at site $i$ is at most twice that minimum. Thus some $`a_i\le |v_i|`$ with sum $\lceil l/2\rceil$ are present in the original lists. There are at most $`\prod_i(1+|v_i|)\le2^l`$ choices. By (5) the probability that $v$ occurs is at most $(2\sqrt w)^l$ for sufficiently late inputs.

Take $z=2\sqrt w$. Choose $`C_t`$ in (1) sufficiently large for (6) to apply. With $`N_j`$ the length of row $j$, summing over all integer differences gives

~~~math
       \mathbb E_P\max_G B_q(c(G))\le\mathbb E_P U_q
            \le \prod_{j\bmod q} Z_{N_j}(z)
            \le \exp(O_t(S\sqrt{s})).
~~~

This proves (2) by summing over $q$ and using Markov's inequality.

## Recovering both signs

For any function $f$ of the original lists, Jensen's inequality gives $`\mathbb E_Q f\le D(Q\Vert P)+\ln\mathbb E_P e^f`$. Applying this with $`f=\ln\max_q U_q`$ shows that the entropy needed to specify $c(G)$ given the reading and the period is at most

~~~math
        \ln(m+1)+D(Q\Vert P)+\ln n+O_t(S\sqrt{s}).
~~~

Indeed first disclose $`\|c(G)\|_1`$, then use the index in the list of candidates for that length and reading.

Let $`D_i=A_i{\bf1}_{A_i\ge2}`$ and $L=\ln(1/s)$. From (5), summing over vectors with entries zero or at least two,

~~~math
  \mathbb E_P\left[\exp\left(\tfrac L4\sum_i D_i\right)
                        \prod_i A_i!\right]
       \le\left(1+\sum_{a\ge2}(we^{L/4})^a\right)^n
       \le\exp(O_t(S\sqrt{s})).
~~~

Consequently $`L\mathbb E_Q\sum_i D_i`$ and $`\mathbb E_Q\sum_i\ln A_i!`$ are both $`O_t(S\sqrt s+D(Q\Vert P))`$. Given $c(G)$ it suffices to send the vector of minima of the positive and negative counts at each position. Its entries sum to at most $`\sum_i D_i`$. Using independent geometric reference laws with mass $(1-s^2)s^{2a}$ at $a\ge0$ bounds its entropy by $`-n\ln(1-s^2)+2L\mathbb E_Q\sum_i D_i`$ by nonnegativity of divergence. This proves (3).

Finally the full lists have entropy $m\ln n+\ln\rho-D(Q\Vert P)$ since $P$ is uniform on returns. At given positive and negative counts there are at most $((m/2)!)^2$ orderings. Conversely the mass under $P$ of each pair of full count vectors on a return is

~~~math
       \frac{((m/2)!)^2}{n^m\rho\prod_i N_i^+! N_i^-!}.
~~~

The expected negative log of this mass under $Q$ bounds the count entropy from above, and the expected log factorial correction is at most $`\mathbb E_Q\sum_i\ln A_i!=o(S)`$. The two bounds agree up to $o(S)$. Use Stirling's formula, (3) and $`\mathsf H_Q(q)\le\ln n=o(S)`$ to obtain (4).
