# The local Abel defect in a logarithmic prime interval

## A test on the full late part of the sum

Let $p$ be prime, $P=\ln p$, $`N=\lceil\log_2p\rceil`$ and take $`x\in\mathbb F_p^\times`$ of order at least $N$. For independent fair bits put

~~~math
    Z_j=\sum_{i=0}^{j-1}\epsilon_i x^i,\qquad L_j=\mathrm H(Z_j),
    \qquad c_j=2L_j-L_{j-1}-L_{j+1},\qquad a=L_N/N.
~~~

Use nats and $`L_0=0`$. The [information identity](a-strict-abel-inequality-for-the-information-between-two-bits.md#the-information-identity-and-the-elementary-bounds) gives $`c_j\ge0`$ and $`\sum_{j\ge1}j c_j=P`$. Put

~~~math
   f(y)=(2^{-y}-1/2)^2,\qquad
   \boxed{\displaystyle
   \Delta^{\rm late}_a=\frac1P\sum_{j>P/(2a)}j c_j f(aj/P).}            \tag{1}
~~~

Only the early terms of the [defect at a measured rate](exponential-precision-at-the-abel-maximum.md#a-test-at-a-measured-rate) are removed. Every later term keeps its original weight, including terms arbitrarily far past the transition.

**Theorem.** If there is no absolute $c>0$ with $`|\mathrm{supp}\, Z_N|\ge e^{cN}`$ at every sufficiently large eligible input, then for each sufficiently small fixed $b>0$ a set of primes of positive lower logarithmic density admits eligible multipliers with

~~~math
            b\le a\le 2b,\qquad \Delta^{\rm late}_a\ll_b 1/N.          \tag{2}
~~~

Here positive lower logarithmic density means

~~~math
      \liminf_{X\to\infty}
        \frac{1}{\ln\ln X}\sum_{\substack{p\le X\\ p\ \text{in the set}}}
                              \frac1p>0 .
~~~

Consequently it suffices to prove $`N\Delta^{\rm late}_a\to\infty`$ uniformly in the band on a density-one set of primes, for arbitrarily small fixed bands. Natural density one among primes suffices by partial summation. Conversely, uniform exponential growth makes the bands empty at sufficiently small rates by [representative counting](a-strict-abel-inequality-for-the-information-between-two-bits.md#how-positive-growth-would-improve-the-bounds). The divergence assertion remains open.

## A bound for a fixed algebraic reading

Fix a nontorsion algebraic unit $\alpha$ with sufficiently small positive log Mahler measure $H$. Write $F$ for its minimal polynomial, $d$ for its degree and $`d_0`$ for the number of conjugates of modulus one, counting both members of a complex pair.

For $Q=2^k$, use the interval $`e^Q<p\le e^{2Q}`$. Give each pair $(p,x)$ with $F(x)=0$ modulo $p$ weight $1/p$. We prove that on a set of positive lower density of indices $k$,

~~~math
       P\Delta^{\rm late}_a\ll 1+d_0                                \tag{3}
~~~

holds on a set of pairs of total weight bounded below by an absolute positive constant. The implied constant is absolute. The starting index may depend on $\alpha$. In case $`d_0=0`$ this works at every sufficiently large $k$. Counting distinct underlying primes costs at most a factor $d$.

By the [unit criterion and powering argument](exponential-precision-at-the-abel-maximum.md#obtaining-every-small-band), failure of uniform growth supplies such a fixed unit with $`4b/3\le H\le 3b/2`$ for any small fixed $b$. At all sufficiently large reducing primes the roots are eligible and $a\in[b,2b]$. Thus (3) proves (2), by summing over disjoint intervals, since the number of completed intervals up to $X$ is $`(\ln\ln X)/\ln2+O(1)`$.

The proof has two parts. We first bound the cost of passing to the prime by a constant on average. We then bound the late contribution already present before passing to the prime, using variation of the excess entropy between two comparable lengths.

## Comparing with the entropy clipped at the log prime

Let $`\widetilde Z_j,\widetilde L_j`$ be the reading and entropy at $\alpha$. Write $`h=\lim_j\widetilde L_j/j`$ and $`E_j=\widetilde L_j-jh`$. From [the native estimates (5) through (7)](exponential-precision-at-the-abel-maximum.md#the-rate-before-reduction),

~~~math
   0.9H\le h\le H,\quad
   0\le E_j\le d\ln(12j),\quad
   h\le a\le h+d\ln(12N)/N .                                         \tag{4}
~~~

The last assertion uses sufficiently large $Q$. The sequence $`E_j`$ is nondecreasing and concave because the increments of $`\widetilde L_j`$ decrease to $h$.

For each $p$ define

~~~math
      \widehat L_j=\min(\widetilde L_j,P),\qquad
      \widehat c_j=2\widehat L_j-\widehat L_{j-1}-\widehat L_{j+1}.
~~~

The clipped profile is increasing in the weak sense and concave, and eventually equals $P$. Thus $`\widehat c_j\ge0`$, $`\sum j\widehat c_j=P`$, and the same interpolation identity as for $`L_j`$ applies. Write $`\Delta_a`$ and $`\widehat\Delta_a`$ for the **full** defects from $`c_j`$ and $`\widehat c_j`$ respectively, both using the same rate $a$. Put

~~~math
        T=Q/h,\quad r=aQ/(hP),\quad f_r(u)=f(ru),\quad
        K_r(u)=2 f_r'(u)+u f_r''(u).
~~~

By (4), $1/2\le r\le2$ for large $Q$, so $`|K_r(u)|\le W(u)`$ for an absolute integrable envelope $`W(u)=C(1+u)e^{-cu}`$. Denote linear interpolation of the entropies at real lengths by $L(v),\widehat L(v)$. Subtracting the [two integral identities (8)](exponential-precision-at-the-abel-maximum.md#integrating-the-entropy-profile) gives

~~~math
  P(\Delta_a-\widehat\Delta_a)
     =\int_0^\infty K_r(u)\big(\widehat L(uT)-L(uT)\big)\,du .           \tag{5}
~~~

In fact (5) holds unchanged for the two late defects. Indeed through length $`\lfloor P/(2a)\rfloor+1`$ we have $`jH+d\ln(2j)<P`$ by (4), and $`\widetilde L_j<P`$. The binary partition survives reduction by the norm bound. Thus $`L_j=\widehat L_j`$ through that length and the omitted second differences cancel exactly.

Let a bar denote the average over the pairs with weights $1/p$, normalized to total mass one. We claim

~~~math
       \overline{P\,|\Delta^{\rm late}_a-\widehat\Delta^{\rm late}_a|}
                     \ll 1                                             \tag{6}
~~~

with an absolute constant at all sufficiently large $Q$.

### The cost of merging different native readings

The total weight of pairs satisfies

~~~math
             S_Q=\sum_{e^Q\lt p\le e^{2Q}}\frac{\#\{x:F(x)=0\bmod p\}}p
                         =\ln2+o_\alpha(1).                            \tag{7}
~~~

Indeed outside the finite set of primes dividing the index of $\mathbb Z[\alpha]$ in the ring of integers, the roots correspond to the degree-one prime ideals in the field. This follows by reducing the two rings modulo $p$, which gives isomorphic rings at these primes, and counting homomorphisms to $`\mathbb F_p`$. The [fixed-field prime ideal estimate](the-original-prime-size-and-the-same-minimizing-partitions.md#when-the-minimizing-partitions-coincide) gives $`(1+o_\alpha(1))X/\ln X`$ prime ideals of norm at most $X$. Those of higher residue degree contribute at most $d\sqrt X$. Partial summation gives (7).

For distinct native readings $y,y'$ of $j$ bits, the number of pairs in the interval at which they merge is at most

~~~math
                       \frac{jH+d\ln(2j)}Q .                            \tag{8}
~~~

In fact multiplying by $y-y'$ on $\mathbb Z[\alpha]$ has nonzero integer determinant, with log absolute value at most $jH+d\ln(2j)$ by the embedding bound. At any prime $p$ the number of distinct merging roots is at most the nullity of this matrix modulo $p$. Indeed evaluation at those roots gives independent linear forms killing its image, by interpolation. A nullity of $l$ makes the determinant divisible by $p^l$, for instance by lifting a basis adapted to the kernel to an integer matrix of determinant prime to $p$. This proves (8), including multiplicities from counting different roots.

Let $`\mu_j`$ be the law of $`\widetilde Z_j`$, $`I_j=-\ln\mu_j(\widetilde Z_j)`$, and let $`A_{p,x,j}(y)`$ be the total probability of **other** native readings merging with $y$. It follows from (8) that

~~~math
            \overline{p A_{p,x,j}(y)}\le\frac{jH+d\ln(2j)}{Q S_Q}.
~~~

At a realized native reading $y$,

~~~math
       \mu_j(y)+A_{p,x,j}(y)
          \le \max(\mu_j(y),1/p)\big(1+p A_{p,x,j}(y)\big).
~~~

Taking negative logarithms, averaging over the reading and pairs, and using concavity of log gives

~~~math
   0\le\overline{\widehat L_j-L_j}
       \le\overline{\widehat L_j-\mathbb E\min(I_j,P)}
             +\ln\left(1+\frac{jH+d\ln(2j)}{Q S_Q}\right).              \tag{9}
~~~

The left inequality follows from reduction being deterministic and the size of the prime field. For $`j=\max(1,\lfloor uT\rfloor)`$ the log term is $O(1+\ln(1+u))$ by (4) and (7), with an absolute constant for all sufficiently large $Q$.

### The cost of clipping random information

We bound the first term on the right of (9) after integration against $W$. This step is uniform in $P\in[Q,2Q]$. Write $`m_j=\widetilde L_j`$ and $`X_j=I_j-m_j`$. Then

~~~math
    0\le \widehat L_j-\mathbb E\min(I_j,P)
        \le\mathbb E\big(|X_j|-|m_j-P|\big)_+ .                       \tag{10}
~~~

This follows by considering which side of $P$ contains $`m_j`$, using $`\mathbb E X_j=0`$. The [exponential moment bounds for fair binary sums](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md) give

~~~math
          \mathbb E e^{s|X_j|}\le2 e^{2m_j s^2}
                    \qquad(0\lt s\le1/2).
~~~

For $0\le u\le4$ and $`j=\max(1,\lfloor uT\rfloor)`$, (4) gives $`|m_j-uQ|\le\sqrt Q`$ for sufficiently large $Q$ depending on the unit. In (10) use $`z_+\le e^{sz}/s`$ with $s=1/\sqrt Q$. The resulting bound

~~~math
            \ll\sqrt Q\,\exp(-|uQ-P|/\sqrt Q)
~~~

has integral $O(1)$ in $u$. For $u>4$ we have $`m_j\ge uQ-h`$, so $`m_j-P\ge m_j/3`$. Taking $s=1/12$ gives $O(e^{-c uQ})$ for an absolute $c>0$. Thus (10) contributes $O(1)$ after integration against $W$, also after averaging. Replacing the interpolated quantities in (5) by their values at $j$ costs $O(1)$ in the integral since each increment is bounded by $\ln 2$. This proves (6).

## Bounding the late part before reduction

Write $`l=\min\{j:\widetilde L_j\ge P\}`$. By (4),

~~~math
       l\le\lceil P/h\rceil,\qquad
       |lh-P|=O_\alpha(\ln Q),\qquad
       |al/P-1|=O_\alpha((\ln Q)/Q).
~~~

The last estimate holds also at $l-1$. Since $f$ has a double zero at one and the total mass of $`j\widehat c_j`$ is $P$, the indices $l-1,l$ contribute $`o_\alpha(1)`$ to $`P\widehat\Delta^{\rm late}_a`$. All later second differences vanish. For $j\le l-2$ the second differences are the native ones $`\widetilde c_j=2E_j-E_{j-1}-E_{j+1}`$. Put

~~~math
           n_k=\lfloor Q/(8h)\rfloor,\qquad m_k=\lceil2Q/h\rceil .
~~~

Every remaining index in the late sum has $`2n_k<j\le m_k`$, by (4). The increments of $`E_j`$ tend to zero. Thus telescoping gives

~~~math
   E_{m_k}-E_{n_k}
       =\sum_{j\ge1}\big(\min(j,m_k)-\min(j,n_k)\big)\widetilde c_j.
~~~

The coefficient is at least $j/2$ in the required range. Using $f\le1/4$ gives

~~~math
       P\widehat\Delta^{\rm late}_a
                  \le (E_{m_k}-E_{n_k})/2+o_\alpha(1).                \tag{11}
~~~

### Only the conjugates of modulus one contribute a logarithm

We claim

~~~math
                    E_j\le (d_0/2)\ln j+O_\alpha(1)
                              \qquad (j\ge1).                         \tag{12}
~~~

Let $A,B$ be independent native readings of length $j$ and let $D=A+\alpha^j B$. Then $`2\widetilde L_j-\widetilde L_{2j}=\mathrm H(B\mid D)`$. For each conjugate pair of modulus one take the real and imaginary coordinates of the corresponding embedding of $B$, quantized by taking their integer parts. These $`d_0`$ discrete coordinates have joint entropy at most $`(d_0/2)\ln j+O_\alpha(1)`$. Indeed before quantization each has variance at most $j/4$ by independence. The integer part $X$ has variance $O(j)$, and comparison with the discrete probability proportional to $`\exp(-(l-\mathbb E X)^2/j)`$ on the integers gives $`\mathrm H(X)\le(\ln j)/2+O(1)`$ by nonnegativity of relative entropy and the $O(\sqrt j)$ normalizing sum.

Once $D$ and those integer parts are given, only $`O_\alpha(1)`$ possible values of $B$ remain. At a conjugate $z$ with $`|z|<1`$ the difference between two values has modulus at most $`1/(1-|z|)`$. At $`|z|>1`$ use the difference of the readings $A$ divided by $z^j$ to obtain the bound $`1/(|z|-1)`$. The unit-circle coordinates are in intervals of length one. Cover this box by cells of side $1/2$ in the real coordinates and in both coordinates of each complex pair. Distinct algebraic integers cannot lie in one cell by the norm of their difference. This proves the conditional entropy bound

~~~math
        2\widetilde L_j-\widetilde L_{2j}
                           \le(d_0/2)\ln j+O_\alpha(1).
~~~

Iterate at lengths $2^i j$ with weights $2^{-i-1}$, using $`\widetilde L_m/m\to h`$, to prove (12).

### Summing over logarithmic intervals

For large $k$ we have $`n_{k+5}\ge m_k`$. Split the sum into five progressions and telescope, using monotonicity and (12). For sufficiently large fixed $`k_0`$,

~~~math
       \sum_{k=k_0}^K(E_{m_k}-E_{n_k})
           \le 5E_{m_K}\le (5d_0/2)K\ln2+O_\alpha(1).
~~~

In particular $`E_{m_k}-E_{n_k}\le 10(1+d_0)`$ on a set of positive lower density. For $`d_0=0`$ the differences even tend to zero, by bounded monotonicity. Now (11) bounds the late native contribution throughout each selected interval. By (6) and Markov's inequality at least half the total weight in (7) has absolute error at most an absolute constant. This proves (3).

The dependence on $`d_0`$ remains in (3). In particular this argument gives a constant depending on the chosen band in (2), with no uniform bound claimed as $b$ tends to zero.
