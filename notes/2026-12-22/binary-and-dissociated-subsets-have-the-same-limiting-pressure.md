# Binary and dissociated subsets have the same limiting pressure

A sample of order $M$ may contain many relations. We prove that if a subset of the sample has a binary matroid of dissociated sets, then only $o(M)$ deletions suffice to make that subset dissociated. The exceptional probability decays faster than $\exp(-CM)$ for every fixed $C$. This identifies the first departure from linearity of the [generating function for binary restrictions](a-sharp-entropy-bound-for-all-subsets-of-a-sparse-random-sample.md#a-generating-polynomial-at-a-single-argument) with the first positive proportion of necessary deletions for ordinary dissociation.

## The theorem at the critical scale

Use $m$ nonzero weights $`y_i`$ in an abelian group with injective doubling. Assume $\sigma\to0$, $M=m\sigma\to\infty$ and the following entropy bound in nats. For every fixed $\lambda>0$, independent Bernoulli digits $`B_i`$ of mean $\lambda\sigma$ and every subset $I$ of the positions,

~~~math
             \mathsf H\left(\sum_{i\in I} B_i y_i\right)
                       \ge (1-o(1))\sigma |I| .                     \tag{1}
~~~

The [sparse Shannon entropy theorem](../2026-12-19/sparse-shannon-entropy-in-every-set-of-prime-cycle-powers.md#statement) gives this for any $m$ positions in the first $n$ powers of $x$ at an odd $n$-bit prime with $`\mathop{\mathrm{ord}}(x)\ge n`$ and $\sigma$ at most the local cutoff there. It also holds on any $m$ powers with distinct exponents at a nontorsion unit of log measure $H\to0$, taking $\sigma=H$, and at odd prime reductions preserving the binary equality partition on the list.

Call a set **dissociated** if its binary subset sums are all distinct. Let $r(A)$ be the largest dissociated size in $A$. Call $A$ **binary** if the dissociated subsets of $A$ are exactly the independent sets of a matroid representable over $`\mathbb F_2`$. This includes every dissociated $A$. Let $V$ be a uniform $k$-subset. For each fixed $C,\eta>0$ and $k\le CM$,

~~~math
 \boxed{\displaystyle
    \Pr\{\exists A\subseteq V:\ A\text{ binary},
                  \ |A|-r(A)\ge\eta M\}^{1/M}\longrightarrow0 .}      \tag{2}
~~~

Thus (2) applies simultaneously to all subsets of a sample, even when conditioning on an event of probability $\exp(-O(M))$. In contrast with the [bound for much larger samples](a-sharp-entropy-bound-for-all-subsets-of-a-sparse-random-sample.md#rare-representations-on-a-random-sample), we test the number of positions **in excess of rank**.

## Few powers lie in each of the required ellipsoids

Take any group elements $`g_1,\ldots,g_h`$ and any totally unimodular integer matrix $U$ with $h$ rows and $l\le CM$ columns including the identity. Set $Q=UU^{\mathsf T}$. For fixed $R>0$, the following bound holds uniformly in the matrix and the group elements.

~~~math
   \#\{i:\ y_i=\textstyle\sum_{a=1}^h v_a g_a,\quad
             v\in\mathbb Z^h,\quad v^{\mathsf T}Q^{-1}v\le R\}
                             =o(m).                                  \tag{3}
~~~

For the proof take all positions $I$ counted here, fix one expression for each and form the matrix $X$ of their coefficient columns. Take the digits in (1) with mean $q=\lambda\sigma$. The group sum is determined by the integer vector $W=XB$. For independent centered Gaussian noise $G$ of covariance $`u^2 I_h`$ we have

~~~math
 \mathsf H(W)
      \le \frac12\ln\det(I_h+q u^{-2}XX^{\mathsf T})+h e(u),
              \qquad e(u)\longrightarrow0\quad (u\downarrow0).       \tag{4}
~~~

Indeed the mutual information between $W$ and $W+G$ is bounded by the log determinant term by Gaussian maximal entropy at fixed covariance, using $q(1-q)\le q$. Given the observation, recovery of $W$ needs only the rounded noise vector. Its entropy is at most $h e(u)$ with $e(u)$ the entropy of a rounded one-dimensional Gaussian. The mean absolute rounded value tends to zero since rounding has absolute value at most twice the absolute input. The entropy of its magnitude is bounded by that of a geometric law with the same mean, and the sign costs at most $\ln2$ times the probability of a nonzero value.

For $L>1$, add $Q/L$ to the matrix inside the determinant. Factoring out $`I_h+Q/L`$, using $\ln(1+t)\le t$ and $`(I_h+Q/L)^{-1}\preceq LQ^{-1}`$, gives

~~~math
 \begin{aligned}
   \ln\det(I_h+qu^{-2}XX^{\mathsf T})
     &\le \ln\det(I_h+Q/L)+qu^{-2}L\,\mathrm{tr}(X^{\mathsf T}Q^{-1}X)
     \\ &\le 2CM/\sqrt L + \lambda u^{-2} L R M .
 \end{aligned}
~~~

The trace bound uses the definition of $I$ and $`|I|\le m`$. For the first term, Cauchy–Binet and total unimodularity give

~~~math
     \det(I_h+Q/L)
       \le\sum_{j\ge0}\binom hj\binom lj L^{-j}
       \le (1+1/\sqrt L)^{h+l}.
~~~

The upper bound for $\mathsf H(W)/M$ is therefore arbitrarily small by choosing $u$ small, then $L$ large and finally $\lambda>0$ small. Each choice precedes the limit. Now (1) proves (3). This argument also covers $h=0$ directly since the weights are nonzero.

## Predicting the unrevealed positions

Suppose $A$ is a witness in (2). Choose any largest dissociated subset $B$ of $A$ and use its weights as $`g_1,\ldots,g_h`$ in increasing index order. By the [pivot argument](two-minimal-relations-whose-symmetric-difference-is-dissociated.md#from-the-local-condition-to-a-totally-unimodular-matrix), each weight in $A$ has an integer coefficient column in this basis and the resulting matrix is totally unimodular. Crucially, for each $i\in A\setminus B$ the column is determined by $B$ and the weight at $i$ alone. Use the unique minimal dependent subset of $`B\cup\{i\}`$ and solve its signed equation for this weight. The signs are unique up to reversal by minimality and injective doubling.

Start with the positions of $B$ revealed and their identity matrix as $U$. As long as a remaining column $v$ in $A$ satisfies $v^{\mathsf T}Q^{-1}v>R$ for $Q=UU^{\mathsf T}$, reveal that position and append its column to $U$. The determinant of $Q$ increases by the factor

~~~math
                    1+v^{\mathsf T}Q^{-1}v>1+R .
~~~

It starts at one and can never exceed $\binom{l}{h}\le 2^{CM}$ when $l$ columns have been revealed, by Cauchy–Binet. Choose the fixed $R$ with $\ln(1+R)>2C\ln2/\eta$. The procedure thus reveals fewer than $\eta M/2$ extra sites. At termination at least $\eta M/2$ sites of $A$ are still hidden. All their weights belong to the set in (3).

Present $V$ in uniform random order. Mark each slot as a basis site, an extra reveal, or neither. There are at most $3^k$ markings. For each **fixed** marking, reveal the first two types of slots and compute $U$ from those values. The ordering of extra reveals does not affect $Q$. Discard markings with invalid data, including any failure of total unimodularity of $U$. By (3), of the remaining population only a fraction $`p_m=o(1)`$ can be in the prescribed ellipsoid image, uniformly in the reveals since $k=o(m)$. For any specified $j$ hidden slots the conditional chance all belong is at most $`p_m^j`$ by sampling without replacement.

There are at most $2^k$ choices for the slots still needed. Thus the probability in (2) before taking the root is bounded by $`6^k p_m^{\lceil\eta M/2\rceil}`$, proving (2). In particular no factor counting arbitrary choices of integer columns or their order of revelation occurs.

## Prescribed expression rules

The same estimate (2) holds for any of the following families in place of binary sets. At each input fix at most $\exp(O(M))$ rules before drawing $V$. Given an ordered dissociated basis $B$ and one position $i$, a rule returns an integer column expressing $`y_i`$ on the weights of $B$, or declares failure. It may use the original input but sees no other sampled positions. Use the identity on $B$ and always order it by index. One example chooses the lexicographically first signed expression for the weight, when available.

Count a set $A$ if on some maximum dissociated $B\subseteq A$ one rule succeeds on all of $A$ and all minors of order $j$ in the resulting matrix have magnitude at most $`C_0^j`$ for a fixed $`C_0\ge1`$. Every dissociated set is included if at least one rule is present. The binary sets are included if we supply the rule choosing the unique minimal circuit expression when it exists.

Indeed (3) still holds with the new minor bound. The Cauchy–Binet upper bound becomes $`(1+C_0/\sqrt L)^{h+l}`$, and the log determinant budget during revelation becomes at most $`CM(\ln2+2\ln C_0)`$. Increase $R$ accordingly and union bound over the rules as well as the markings. The extra factor $\exp(O(M))$ leaves (2) unchanged. This version also gives the pressure comparison below without requiring the counted family to be closed under deletion.

## Equality of pressures

Put

~~~math
             Z(z)=\sum_{A\text{ binary}} z^{|A|},
                 \qquad D(z)=\sum_{A\text{ dissociated}}z^{|A|} .
~~~

For every fixed $S>0$, uniformly on $0\le s\le S$,

~~~math
             \boxed{0\le \ln Z(s\sigma)-\ln D(s\sigma)=o(M).}          \tag{5}
~~~

Fix $`0<\eta<S`$ and put $z=s\sigma$. All terms with $`|A|>CM`$ contribute at most $2^{-CM}(1+2z)^m=o(1)$ for $C$ sufficiently large in terms of $S$. At smaller sizes the sets in $Z$ with $`|A|-r(A)\ge\eta M`$ contribute $o(1)$ by (2) applied to a uniform sample of $\lfloor CM\rfloor$ positions. Indeed a random prefix of that sample is uniform at the desired size, so the probability in (2) bounds the fraction of exceptions at each size. Multiply by $(1+z)^m\le e^{SM}$.

The remaining sets are obtained by adjoining fewer than $\eta M$ positions to a dissociated set. Consequently

~~~math
 Z(z)\le D(z)\sum_{j\le\eta M}\binom mj z^j+o(1)
      \le D(z)\exp\big(\eta M(1+\ln(S/\eta))\big)+o(1).
~~~

The second inequality follows by inserting the factor $(\eta/S)^j$ and charging back $(S/\eta)^{\eta M}$. Since $D(z)\ge1$, sending $\eta$ to zero proves (5).

## The first loss of rank

For fixed $s>0$ let $k=\lfloor sM\rfloor$ and take a uniform $k$-set $V$. Then

~~~math
 \boxed{\displaystyle
       \frac{\ln Z(s\sigma)}M\longrightarrow s
               \quad\Longleftrightarrow\quad
       \frac{\mathbb E[k-r(V)]}{M}\longrightarrow0 .}                 \tag{6}
~~~

For the reverse implication, a uniform $k$-set with probability tending to one contains a dissociated $j$-set with $j=k-o(M)$ deterministic. Thus a uniform $j$-set is dissociated with probability at least $(1-o(1))/\binom kj=e^{-o(M)}$ by sampling it inside the $k$-set. Then $D(s\sigma)\ge \binom mj(s\sigma)^j e^{-o(M)}=\exp((s-o(1))M)$ by Stirling. The upper bound is $(1+s\sigma)^m$.

Conversely, suppose the mean loss is at least $\epsilon M$ on a subsequence. With probability at least $`1-\exp(-\Omega_{s,\epsilon}(M))`$ the loss at size $k$ is at least $\epsilon M/2$. Indeed the rank changes by at most one on replacing a site, so the martingale exposing the ordered sample has increments bounded by one, by coupling possible next choices with a transposition. Apply Azuma's inequality. In the same random ordering use the independent length $J$ of binomial law with $m$ trials and success probability $s\sigma/(1+s\sigma)$. Its mean is $sM+o(M)$. By the binomial lower tail, $J\ge k-\epsilon M/4$ except with exponentially small probability. Loss is nondecreasing in the length and changes by at most one per step. Therefore the probability $D(s\sigma)/(1+s\sigma)^m$ that the prefix of length $J$ is dissociated is exponentially small. Equation (5) proves the forward implication.

Finally take the [long prime reductions](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#proof-of-the-equivalence) under failure of uniform exponential growth, with $m=n$ and $\sigma=H$. Write $r$ for the full dissociated size. On a subsequence where $r/M\to\tau$ and $\ln Z(sH)/M\to f(s)$ locally uniformly, define $`s_0=\max\{s:f(s)=s\}`$. Then

~~~math
            \boxed{\displaystyle
               \frac1{\ln3}\le s_0\le\tau\le\frac1{\ln2}.}            \tag{7}
~~~

The first inequality follows by [random deletion at the critical size](../2026-12-21/distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime) and (6). The last follows from the embedding count. For the middle inequality (5) gives, for $s>\tau$,

~~~math
                 f(s)\le \tau(1+\ln(s/\tau))\lt s
~~~

by multiplying each term of $D(sH)$ by $`(\tau/s)^{|A|}`$ and charging back $(s/\tau)^r$. In particular the positive real point $`t=s_0/\tau`$ in the [zero concentration theorem (10)](a-sharp-entropy-bound-for-all-subsets-of-a-sparse-random-sample.md#zeros-near-a-positive-real-point) lies in the fixed interval $[\ln2/\ln3,1]$. Exclusion of concentrated zeros there remains open.
