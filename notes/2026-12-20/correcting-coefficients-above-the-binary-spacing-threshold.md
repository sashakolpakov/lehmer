# Correcting coefficients above the binary spacing threshold

For any fixed $q>2$ a return with signs alone is impossible when consecutive magnitudes increase by at least $q$. Under failure of uniform growth, almost all sign words at this spacing can nevertheless be corrected on the **same sample**. We may perturb each coefficient by a bounded integer and omit the main coefficient at a vanishing fraction of sites. The size of the allowed perturbation is independent of the main coefficients. The latter can grow and can be chosen after seeing the sample.

## A simultaneous conclusion at a unit

Take nontorsion algebraic units $\beta$ of degree $d$ with

~~~math
        H=\ln M(\beta)\to0,\qquad M=nH,\qquad
        d\ln(6n)=o(M),\qquad M/k\to\rho>0.
~~~

Fix an integer $R>e^\rho$ and take any integer bounds $C\ge1$ with $d\ln C=o(M)$. Uniformly sample a $k$-set $K$ of positions in $[0,n)$ with gaps greater than $h$, where $hk/n\le1-\delta$ for fixed $\delta>0$. Either line or circular spacing is allowed. For a list of integers $|C_i|\le C$ at the sampled sites consider the two equations

~~~math
            \sum_{i\in K}(C_i s_i+u_i)\beta^i=0,\qquad
            \sum_{i\in K}(C_i s_i+u_i)=0,                             \tag{1}
~~~

where $s_i$ is a sign or zero and $u_i$ is an integer with $|u_i|\le R-1$.

**Theorem.** For every fixed $\eta>0$, outside a set of samples of probability at most $e^{-ck}$, the following statements hold **simultaneously for all lists** $(C_i)$.

* At least $2^k e^{-\eta k}$ different full sign words have an extension to (1) by setting at most $\eta k$ signs to zero and choosing the $u_i$.
* For independent fair signs on $K$, except with probability at most $e^{-ck}$ one can solve (1) by changing at most $\eta k$ signs, including changes to zero, and choosing the $u_i$.

The constant $c>0$ may depend on the fixed parameters. The second probability is for each list, with the exceptional signs allowed to depend on it. The set $K$ never changes. By comparison, the [binary repair result](correcting-a-random-signed-set-with-all-gaps-protected.md#a-distance-test) uses unchanged absolute coefficients but allows the sites to move.

The result applies to units and [long prime reductions under failure of uniform growth](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#taking-the-final-primes). For the finite statement use (1) modulo the prime in the first equation and over the integers in the second. Reduction of a true identity suffices. One may take $k$ asymptotic to any fixed positive multiple of the log number of binary sums along those reductions.

## A finite estimate in any additive group

Let $G$ be an abelian group and fix two lists $x_i,y_i\in G$ for $i\in K$. Write $V=\sum_i v_i x_i$ with independent uniform integers $0\le v_i\lt R$. Use the numbers

~~~math
    Z=\Pr(V=V'),\qquad
    T=\#\left\{\sum_i b_i y_i+w:
          b_i\in\{0,1\},\ w\in\mathop{\mathrm{supp}}V\right\},
       \qquad D=\ln(TZ),
~~~

where $V'$ is an independent copy. There is a value $a\in G$ for which the set

~~~math
         S=\{b\in\{0,1\}^k:a-\sum_i b_i y_i
                   \in\mathop{\mathrm{supp}} V\}
~~~

has at least $2^k e^{-D}$ members. Indeed $|\mathop{\mathrm{supp}} V|\ge1/Z$ by Cauchy–Schwarz. Each binary word contributes that many possible readings among $T$ choices. Average over the readings. In particular $D\ge0$.

Write $\bar b=1-b$ coordinatewise and let $F(b)$ be Hamming distance to $S$. The bounded differences inequality gives

~~~math
          \mathbb E F\le\sqrt{kD/2},\qquad
       \Pr\{F>\sqrt{kD/2}+u\}\le e^{-2u^2/k} \quad(u>0)
~~~

under the uniform cube law. The mean bound uses the lower tail at zero and $\Pr(F=0)\ge e^{-D}$.

Choose $b',b''\in S$ closest to $b,\bar b$ respectively. Subtract their two representations of $a$. This gives

~~~math
             \sum_i s_i y_i+\sum_i u_i x_i=0,
               \qquad s_i=b'_i-b''_i,\quad |u_i|\le R-1 .            \tag{2}
~~~

Thus the fair sign word $2b-1$ needs at most $F(b)+F(\bar b)$ changes. Except with probability $2e^{-2u^2/k}$ this is at most $\sqrt{2kD}+2u$.

For $b\in S$ take $b'=b$. Then $s_i$ either agrees with $2b_i-1$ or is zero. The probability of $F(\bar b)>\sqrt{kD/2}+\sqrt{k(D+\ln2)/2}$ under uniform $b$ is at most $e^{-D}/2$. Hence at least $2^{k-1}e^{-D}$ full sign words require only omissions, numbering at most

~~~math
                   \sqrt{kD/2}+\sqrt{k(D+\ln2)/2}.                    \tag{3}
~~~

## One bound for all lists

Use $G=\mathbb Z[\beta]\oplus\mathbb Z$, $x_i=(\beta^i,1)$ and $y_i=C_i x_i$. The differences $`v_i-v'_i`$ have zero mass $1/R<e^{-\rho}$. Thus by the [bounded integer digit estimate (5)](continuing-the-return-probability-through-a-complex-neighborhood.md#a-return-estimate-for-bounded-digits), for each fixed $\xi>0$ except with probability at most $e^{-c_\xi k}$,

~~~math
                           Z\le e^{-M+\xi k}.                          \tag{4}
~~~

The [embedding bound](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) gives

~~~math
                   T\le\exp\big(M+O_R(d\ln(6nC))\big)=e^{M+o(k)} .
~~~

Indeed each power sum is bounded by $n(C+R)\max(1,|\sigma\beta|^n)$ at an embedding $\sigma$, and the digit sum takes at most $2n(C+R)+1$ values. Consequently $D\le \xi k+o(k)$ simultaneously for every list. Choose $\xi$ small enough in terms of $\eta$ in (3), the count preceding it and the repair estimate for (2) with $u=\eta k/4$. This proves the theorem.

## A single grid correcting all integer matrices

In fact the same event (4) works simultaneously for any $n$ by $k$ integer matrix $(a_{ji})$ and any list of integers $b_i$, all entries of absolute value at most $C$. Index the columns by $i\in K$. Both conclusions continue to hold with (1) replaced by

~~~math
          \sum_{i\in K}s_i\sum_{j=0}^{n-1}a_{ji}\beta^j
                              +\sum_{i\in K}u_i\beta^i=0,
              \qquad
          \sum_{i\in K}(b_i s_i+u_i)=0 .
~~~

Indeed take $y_i$ to be the pair consisting of the column reading and $b_i$. The maximum absolute coefficient at any power in a reading counted by $T$ is at most $kC+R$. Replacing $C$ by $kC$ in the embedding count still costs $o(k)$ in the log. For example the main signs can act on any other prescribed list of powers, with repetitions allowed. All corrections still use the same set

~~~math
          \left\{\sum_{i\in K}u_i(\beta^i,1):
                              u_i\in\mathbb Z,\ |u_i|\lt R\right\}.
~~~

## The compulsory omissions at a Salem root

Suppose $\beta=e^H$ is Salem. For any fixed $2<q<e^\rho$ take $h=\lfloor(\ln q)/H\rfloor$. Thus every consecutive ratio on $K$ exceeds $q$. Use $C_i=C$ and write $i_-,i_+$ for the extreme positions with $s_i\ne0$ in a solution of (1). Suppose there is at least one such position. The expanding and reciprocal embeddings give

~~~math
       \boxed{\displaystyle
          \min(i_--\min K,\max K-i_+)
               \ \ge\ \frac1H\ln\left(\frac{C(q-2)}{(R-1)q}\right).} \tag{5}
~~~

For the expanding root the sum of the main terms has modulus at least $C\beta^{i_+}(1-1/(q-1))$, by subtracting the geometric tail from the largest magnitude. The perturbation sum has modulus at most $(R-1)\beta^{\max K}q/(q-1)$. The other embedding gives the other end.

In particular for sufficiently large $C$ a solution must omit both extreme main coefficients, and the required width of the two omitted ends in units of $1/H$ can diverge with $C$. The theorem still permits the required omissions. Even when $\ln C$ grows, it must be $o(M/d)$ here. A lower bound forcing a positive fraction of omissions on typical samples for some allowed list would contradict the theorem. The two end conditions alone do not give such a bound.
