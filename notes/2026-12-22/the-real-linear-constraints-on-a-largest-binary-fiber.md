# The real linear constraints on a largest binary fiber

On a list of length $n$ in an abelian group write $N(I)$ for the largest number of subsets of $I$ giving one common sum. Use natural logarithms. Take $U,W$ uniformly random disjoint $m$-sets, $V=U\cup W$ and $2\le m\le n/2$. The [peak split deficit](the-sharp-abel-bound-for-splitting-ordinary-binary-sums.md#two-statistics-using-the-same-subsets) is

~~~math
       \Gamma=m\ln2-\mathbb E\ln\frac{N(V)}{N(U)N(W)} .
~~~

**Prime cycles.** For the first $n$ powers of an element of order at least $n$ modulo an $n$-bit prime, with $n$ sufficiently large, there are absolute constants such that

~~~math
      \boxed{\quad 2\le m\le c n\quad\Longrightarrow\quad
                     \Gamma\gg\frac{\sqrt m}{\ln(2m)} .\quad}        \tag{1}
~~~

If the log size $S$ of the full binary support is at most $`c_0 n`$ for a sufficiently small absolute $`c_0`$, the conclusion holds for every $2\le m\le n/2$. In particular there is no restriction on the separation of $m\ln2$ from $S$ in that regime. A bound of order $m$ at the critical size remains open.

The argument gives a rank estimate directly on any list. The real linear constraints can hold exactly, or their labels can vary along a sufficiently sparse lattice inside the class. This second version permits the use of a lift preserving only minimizing lattices, even when it has not been shown to preserve the entire binary partition.

## Quadratic tests on random halves

Fix $V$ and let $X$ have any law on $`\{-1,1\}^V`$. Use $\mathsf H$ for entropy. Take an independent uniform $m$-set $U\subset V$ and put

~~~math
   D_U=m\ln2-\mathsf H(X_U),\qquad D=\mathbb E_U D_U .
~~~

Here the subscript on $X$ restricts the word and the entropy uses a fixed mask. Let $P$ be a real orthogonal projection of rank $r$ in $\mathbb R^V$. We have

~~~math
 \mathbb E\|PX\|^2\ll r+D,\qquad
             r\ll D+\mathsf H(PX).                                  \tag{2}
~~~

For the proof, first let $\eta$ have independent fair signs on $U$. Write

~~~math
             Z_U(\eta)=\sum_{i\ne j\in U}P_{ij}\eta_i\eta_j.
~~~

For $`|t|\le1/8`$ the following bound holds uniformly in $U$,

~~~math
                \ln\mathbb E e^{tZ_U(\eta)}\le16t^2r .                \tag{3}
~~~

Indeed take a random subset $J$ of $U$ by independent fair choices. Then $`Z_U`$ is the mean over $J$ of $`4\eta_{U\setminus J}^{\mathsf T}B\eta_J`$ with $`B=P_{U\setminus J,J}`$. Use Jensen, then average over the signs outside $J$ using $\cosh u\le e^{u^2/2}$. For each $J$ it suffices to bound

~~~math
 \mathbb E e^{8t^2\|B\eta_J\|^2}
    =\mathbb E_{\eta_J,G} e^{4t G^{\mathsf T}B\eta_J}
    \le\mathbb E_G e^{8t^2\|B^{\mathsf T}G\|^2}
    =\det(I-16t^2BB^{\mathsf T})^{-1/2},
~~~

where $G$ is an independent standard Gaussian vector. Since $`\|B\|_{\rm op}\le1`$ and $`\mathop{\mathrm{tr}}(BB^{\mathsf T})\le r`$, this proves (3).

The entropy inequality against the exponentially tilted fair law gives $`t\mathbb E Z_U(X_U)\le D_U+16t^2r`$. Averaging yields

~~~math
        t a\big(\mathbb E\|PX\|^2-r\big)\le D+16t^2r,
         \qquad a=\frac{m(m-1)}{2m(2m-1)}\ge\frac16.                  \tag{4}
~~~

Indeed each ordered distinct pair occurs with probability $a$ and the diagonal contribution to the full quadratic form is $r$. Taking $t=1/8$ gives the first assertion in (2).

If $PX$ is constant, it equals $P\mathbb E X$. Subadditivity of entropy and Pinsker on each bit imply $`D\ge\|\mathbb E X\|^2/4`$, since each coordinate is observed with probability $1/2$. Taking $t=-1/192$ in (4) gives $r\ll D$. For general $X$ condition on $PX$ before applying this last bound. The increase in mean deficiency is $`\mathbb E_U\mathsf I(X_U;PX)\le\mathsf H(PX)`$, proving (2).

## A rank bound without exact labels

Let $\Lambda$ denote the lattice of integer relations on the whole list. For any $t$ above a sufficiently large absolute constant, take a minimizer $M\subseteq\Lambda$ of

~~~math
       \ln\det M+t(n-\mathop{\mathrm{rank}}M)
~~~

and let $\pi$ be orthogonal projection off its real span. Here determinants are covolumes in the real spans and $\det0=1$. Write $`\iota_V`$ for extension by zero. Then

~~~math
          \boxed{\quad \Gamma\gg
                \mathbb E_V\mathop{\mathrm{rank}}(\pi\iota_V).\quad}     \tag{5}
~~~

The same conclusion holds if the minimizer is taken separately on each $V$ after seeing $V$, with the identity replacing $`\iota_V`$.

To prove this, fix $V$ and take $X$ uniform on one largest fiber of the binary sum there, recoding each bit $b$ as $2b-1$. The fibers themselves are always defined using the original bits. Each restriction to $U$ has at most $N(W)$ completions, so

~~~math
       D_U\le m\ln2-\ln N(V)+\ln N(W),\qquad
                      \mathbb E_V D\le\Gamma .                       \tag{6}
~~~

Put $`A=\pi\iota_V`$ and $`r=\mathop{\mathrm{rank}}A`$, and take $P$ to project onto the row space of $A$. The variable $AX$ determines $PX$ and conversely. Since $A$ is a contraction with $A=AP$, (2) gives

~~~math
                \mathbb E\|AX\|^2\ll r+D,\qquad
                           r\ll D+\mathsf H(AX).                     \tag{7}
~~~

The differences of possible $AX$ lie in the lattice $`L=(\pi\Lambda)\cap\mathop{\mathrm{im}} A`$, since the original bit differences are relations, and their doubles are too. The projection of the relation lattice is discrete by rationality of the projecting subspace. Each rank-$`j`$ sublattice of $\pi\Lambda$ has determinant at least $e^{jt}$, by lifting a basis and adjoining $M$ in the minimizing objective. In particular $e^{-t}L$ is weakly stable, and $L$ has rank at most $r$.

Use the entropy bound from comparison to the law proportional to $`\exp(-e^{-t}\|z\|^2)`$ on the translate of $L$ containing $AX$. By the [weakly stable Gaussian estimate (2) and maximality at the centered translate](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice), the result is

~~~math
           \mathsf H(AX)\le e^{-t}\mathbb E\|AX\|^2
                           -r\ln(1-e^{-c e^t}) .
~~~

In fact after scaling by $e^{-t}$ the Gaussian width in the cited normalization is $e^{-t/2}/\sqrt2$. Combining with (7) and choosing the absolute lower cutoff for $t$ large enough gives $r\ll D$. Now (6) proves (5). The proof on $V$ alone uses precisely the same projection and entropy argument.

## Powers and their reductions

For powers of a nonzero algebraic number $\alpha$ of degree $d$, use the $d\times n$ real matrix $J$ of coordinates of the powers in a rational basis of $\mathbb Q(\alpha)$. We have

~~~math
              \mathbb E_V\mathop{\mathrm{rank}}(J\iota_V)
                            \gg \min(d,m).                           \tag{8}
~~~

If $d>n$ this follows from independence. Otherwise each consecutive block of $d$ or fewer columns is independent. Thus a subspace of dimension $j$ contains at most $\lceil n/d\rceil j\le 2nj/d$ columns. Expose the first $\min(m,\lceil d/8\rceil)$ random columns in an ordering of $V$. At each step the dimension already obtained is less than $d/8$, so at least $3n/4$ of the original columns are outside that span, and all of those remain unexposed. This proves (8). On the native powers the projection onto the row space of $`J\iota_V`$ is constant on any sum fiber. Thus (2) and (6) give $\Gamma\gg\min(d,m)$ there.

For the prime cycle put $b=B/n$, where $B$ is the above lattice minimum at $t=\ln\sqrt2$. We have $S\le2 B\le96S$ by the [binary lattice comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Take $S/n$ sufficiently small. By the [exact lattice profiles (2) and (4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md), there is a nontorsion unit $\alpha$ of degree $d$ reducing to the multiplier and with log Mahler measure $H\le b\le1/1000$. The minimizing lattices at the fixed large threshold $t$ of (5) are identical for the native and prime readings. Indeed $t\le\ln(1/b)/(256b)$ and $n\le\lfloor n/(256b)\rfloor$ for small enough $b$.

Consequently $`\mathop{\mathrm{span}}M\subseteq\ker J`$, so $J=J\pi$. Applying (5) and (8) proves

~~~math
                     \Gamma\gg\min(d,m)                              \tag{9}
~~~

also on the prime cycle. This step does not require all equalities of binary readings to lift.

If $`d\ge c_1\sqrt m/\ln(2m)`$ this gives (1). Otherwise choose the absolute $`c_1`$ small enough that $m\ge C(d\ln(2d))^2$ with the constant of the [block fluctuation bound (1)](block-count-fluctuations-at-the-critical-peak-split.md). That bound, including its exact reduction to the prime cycle in this range, gives $\Gamma\gg m/(d\ln(2d))\gg\sqrt m$. This covers all $m$ when $`S/n\le c_0`$ for a suitable absolute $`c_0>0`$.

Finally if $`S/n>c_0`$ and $m\le cn$ with $c$ sufficiently small, apply the [entropy bound (2)](an-entropy-bound-for-one-peak-split-of-consecutive-powers.md#a-bound-for-the-full-log-count) to obtain $\Gamma\gg m$. This finishes (1).

Using also the second line of the block bound gives the slight sharpening
$\Gamma\gg\sqrt{m\ln\ln(4m)}/\ln(2m)$ in (1). Indeed for large $m$ use (9) above the degree cutoff $`c_2\sqrt{m\ln\ln(4m)}/\ln(2m)`$. Below it, $`d\ln(2d)\le 2c_2\sqrt{m\ln\ln(4m)}`$ and the norm condition (7) in the block proof holds since $n\ge2m$ and $H\le 1/1000$. Thus either line of that bound gives at least a constant times $\sqrt m/\sqrt{\ln(4m)}$ on choosing $`c_2`$ sufficiently small. Bounded $m$ are covered by (1).

## The rank term at the original small threshold

For the first $n$ terms of an orbit under an automorphism of a finite abelian group take $B,b$ as above, $`0<b`$ sufficiently small. Let $k$ be the codimension of the largest-rank minimizer at $t=4b$ on all $n$ sites. Then

~~~math
       \boxed{\quad \Gamma\gg k\frac{m}{m+B}.\quad}                   \tag{10}
~~~

In particular for $m\asymp B$ this charges a constant per dimension even if the terms in the [entropy estimate (12)](the-active-codimension-during-thinning-of-ordinary-powers.md#the-rank-term-at-the-remaining-scale) cancel.

For the proof take any minimizer at $t\ge0$ and again set $`A=\pi\iota_V`$. Put $Q=A^{\mathsf T}A$, $`r=\mathop{\mathrm{rank}}A`$ and $`h=\mathop{\mathrm{tr}}Q`$. Then (4) holds with $`\mathbb E\|PX\|^2`$ replaced by $`\mathbb E\|AX\|^2`$ and $r$ by $h$. Indeed the quadratic form now uses $Q$ and its diagonal contributes $h$, and (3) only needs an operator norm at most one and squared Frobenius norm at most $h$, both valid for $0\le Q\le I$. Hence $`\mathbb E\|AX\|^2\ll h+D`$. In the bound for $\mathsf H(AX)$ use $`\exp(-K\|z\|^2)`$ with a large absolute constant $K$ in place of $e^{-t}$. Since $L$ itself is weakly stable, this gives

~~~math
          \mathsf H(AX)\ll K(h+D)+r e^{-cK}.
~~~

The second inequality of (7) is unchanged. Absorbing the last term by fixing $K$ sufficiently large, and averaging, gives

~~~math
                \mathbb E_V r\ll\Gamma+\mathbb E_V h .                \tag{11}
~~~

Now take the indicated minimizer at $4b$. Every site is active by the [full activity argument (7)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#integrating-the-deletion-estimate), so $`\pi_{ii}\le1-e^{-8b}\le8b`$ by the rank-one quotient bound. For $q=2m/n$,

~~~math
        \mathbb E h=qk,\qquad
        \mathbb E\mathop{\mathrm{tr}}(Q^2)
         \le q\sum_i\pi_{ii}^2+q^2\sum_{i\ne j}\pi_{ij}^2
         \le q(8b+q)k .
~~~

This uses the pair inclusion probability at most $q^2$. Since $`h\le\sqrt{r\mathop{\mathrm{tr}}(Q^2)}`$, Cauchy gives $\mathbb E r\ge qk/(8b+q)$. For sufficiently small $q+b$ we can absorb the trace term in (11), proving (10). If $q$ exceeds a small absolute constant and $b$ is sufficiently small, $\Gamma\ge\mathbb E\ln N(U)\ge m\ln2-S\gg m$ by $S\le2B$. Since $k\le n$, this also implies (10).

## Two coordinates at a time

For comparison, on an arbitrary list one has $\Gamma\ge(\ln2)/9$. In fact fix $V$ and write $F$ for a largest class. If $`|F|\le (4/5)2^m`$, discarding both nonnegative log multiplicities on the individual sides already gives a conditional deficit at least $\ln(5/4)$. Otherwise choose $m-2$ coordinates uniformly. Four distinct elements of $F$ agree on these coordinates by pigeonhole. Choose such a quadruple before exposing the two coordinates completing $U$.

These two new coordinates distinguish all four elements only if both coordinates split the quadruple into equal pairs and the two partitions differ. There are three possible equal partitions. With $m+2$ coordinates remaining, the probability of success is at most

~~~math
                     \frac23\frac{m+2}{m+1}\le\frac89,
~~~

by summing products of the three class sizes or by sampling with replacement first. On failure $N(W)\ge2$ since some two elements agree on $U$. The pointwise bound $N(V)\le2^mN(U)$ therefore gives the asserted conditional deficit.

Even an arbitrary number of such conditioning steps cannot give a divergent deficit for all finite abelian group orbits. Consider the powers of a primitive element of $`\mathbb F_{2^m}`$ through one full period, read additively. For any mask $I$ the log multiplicity is $`(|I|-r_I)\ln2`$, where $`r_I`$ is its binary rank. After $`j<m`$ sites of $U$ the probability of no rank increase is at most $2^j/(2^m-1-j)$. Summing yields $`\mathbb E(m-r_U)=O(1)`$. Thus

~~~math
        \Gamma=(m-2\mathbb E r_U+\mathbb E r_V)\ln2=O(1),
~~~

since $`r_V\le m`$. The prime-cycle and real-rank restrictions carry additional information in (1).
