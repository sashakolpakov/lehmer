# Signed digit rounding for cyclic contractions in logarithmic dimension

Let $T$ be a real $d$ by $d$ matrix of spectral radius less than one with nonzero determinant. Set $H=-\ln|\det T|$. Let $b$ be a cyclic vector, meaning that $b,Tb,\ldots,T^{d-1}b$ span the space. Consider
~~~math
 \mathcal A=\left\{\sum_{i\ge0}s_i T^i b:s_i\in\{-1,1\}\right\},\qquad
 Z=\left\{\sum_{i\ge0}v_i T^i b: |v_i|\le1\right\}.
~~~

**Theorem.** For every fixed $0<c<1/4$ there are $H_c>0$ and $\eta_c>0$ such that
~~~math
       0\lt H\le H_c,\qquad H\ln d\le c
           \quad\Longrightarrow\quad \eta_c Z\subseteq\mathcal A.         \tag{1}
~~~
In particular the attractor contains an open neighborhood of zero. This gives an absolute sufficient condition $H\ln(2d)\le c_0$ with some $c_0>0$. The theorem of [Hare and Sidorov, Theorem 1.1 and Remark 1.2](https://arxiv.org/pdf/1506.08714#page=1) supplies interior for $dH\le\ln2$ and asks about a dimension-independent determinant criterion. The logarithm in (1) still depends on the dimension.

The proof uses two quantities of a sequence annihilating $T$. The first is its total squared error after the constant term. The second, a weighted squared error, controls the influence of distant digits. We first prove a rounding statement with no matrices.

## Restoring zero means after discarding bad paths

Say a random vector $U$ has bounds $(v,K)$ if for each real vector $w$ of the same dimension,
~~~math
 \mathbb E U=0,\qquad
 \mathbb E\langle w,U\rangle^2\ge v\|w\|_2^2,\qquad
 \mathbb E e^{\langle w,U\rangle}\le e^{K\|w\|_2^2/2}.
~~~
All laws used to build a finite path have finite support. If $U$ has these bounds and, conditional on each $U$, the next vector $V$ has the same bounds, the concatenation has them too. For the second moment the cross term vanishes. For the exponential moment condition on $U$ first. The same conclusion holds when conditioning on the full path realizing $U$.

Fix $v_0>0$. Suppose $v\ge v_0$ and $K\le2$. After discarding any event of probability at most $\delta$ with $\delta$ sufficiently small in terms of $v_0$, we can put a probability law on the remaining paths with bounds
~~~math
               (v-C\sqrt\delta,\ K(1+C\sqrt\delta)),                     \tag{2}
~~~
where $C$ depends only on $v_0$.

To prove this, denote the discarded event by $B$. For $X=t+\langle w,U\rangle$ with $`t^2+\|w\|_2^2=1`$, we have $\mathbb E X^2\ge\min(1,v_0)$ and $\mathbb E X^4\le C_1$. The fourth moment follows by integrating the two subgaussian tails. Interpolation gives $\mathbb E|X|\ge(\mathbb E X^2)^{3/2}/(\mathbb E X^4)^{1/2}$. Also $\mathbb E[|X|\mathbf1_B]\le C_2\sqrt\delta$. By homogeneity, for every affine functional $X$ we obtain
~~~math
     |\mathbb E[X\mathbf1_B]|\le C_3\sqrt\delta\,
                           \mathbb E[|X|\mathbf1_{B^c}].
~~~
Consequently there is a scalar function $g$ on the retained paths with $|g|\le C_3\sqrt\delta$ and
~~~math
       \mathbb E[\mathbf1_{B^c}\,g\cdot(1,U)]=\mathbb E[\mathbf1_B(1,U)].
~~~
Indeed the right hand side belongs to the compact convex set of all left hand sides by separation. The preceding affine inequality bounds every linear functional by the support function of that set. The new density $\mathbf1_{B^c}(1+g)$ restores total mass one and every coordinate mean zero. The fourth moment bound controls loss of second moment by $O_{v_0}(\sqrt\delta)$. For $L=\langle w,U\rangle$, use $e^L-1-L\ge0$ and the restored mean. The new exponential moment is at most
~~~math
    1+(1+C_3\sqrt\delta)(e^{K\|w\|^2/2}-1)
        \le \exp((1+C_3\sqrt\delta)K\|w\|^2/2).
~~~
This proves (2). The exponential-moment constant approaches its old value as the discarded mass tends to zero, independently of the number of coordinates.

## Rounding with a causal sequence

Let $a_0=1$ and $a_1,a_2,\ldots$ be real. Write
~~~math
           E=\sum_{j\ge1}a_j^2,\qquad L=\sum_{j\ge1}j a_j^2 .
~~~
Fix $0<\beta<1$ and $\epsilon>0$. For every sufficiently large integer $m$ in terms of $\beta,\epsilon$, a real input sequence $v_i$, $i\ge0$, can be rounded to signs $s_i$ satisfying
~~~math
       s_i-v_i=\sum_{k=0}^i a_{i-k}u_k,\qquad |u_i|\le1+\beta,           \tag{3}
~~~
provided
~~~math
  \sup_i|v_i|+\sqrt{2(1+\epsilon)E\ln m}
                   +C_4\sqrt{\frac{L\ln m}{m}}\le\beta .                \tag{4}
~~~
Here $C_4$ is absolute.

The same conclusion holds for a bounded input rule that chooses $v_i$ as a deterministic function of the signs at earlier sites, provided (4) holds on every possible history. Start with any deterministic history up to the beginning of a block. For each next site put
~~~math
 z_i=\mathop{\rm clip}_{[-\beta,\beta]}
       \left(v_i+\sum_{k\lt i} a_{i-k}u_k\right).
~~~
Choose $`s_i\in\{-1,1\}`$ with conditional mean $z_i$ and set $u_i=s_i-z_i$. At first this rule need not give (3), since clipping can change the argument. Our aim is a path on which it never changes the argument. For any initial history this construction gives a block of errors with bounds $(1-\beta^2,1)$. The conditional variance is $1-z_i^2$, and each conditional exponential moment satisfies Hoeffding's lemma for a centered variable on an interval of length two.

Use aligned blocks $I=[b-B,b)$ of lengths $B=2^l m$ for $l\ge0$, starting at nonnegative multiples of $B$. For a row $i$ let
~~~math
          X_I(i)=\sum_{k\in I,\ k\lt i}a_{i-k}u_k,\qquad
          V_I(i)=\sum_{k\in I,\ k\lt i}a_{i-k}^2 .
~~~
For each base block $I=[b-m,b)$ write $I^-$ for its preceding base block, empty for the first block. We require for $b-m\le i<b$
~~~math
            |X_I(i)+X_{I^-}(i)|\le\sqrt{2(1+\epsilon)E\ln m}.             \tag{5}
~~~
At every length $B$, including $m$, require for $B\le i-b<3B$
~~~math
                |X_I(i)|\le 8\sqrt{L\ln B/B}.                            \tag{6}
~~~

Call the initial clipped rule before any deletions the raw law. A history entering a base block is good if (5) fails with probability at most $\delta=(2m^{-\epsilon})^{1/2}$ under the raw law for this block, with the preceding block fixed. The empty history is good, by a union bound on the $m$ rows and the exponential-moment bound with $K=1$.

Crucially, starting with **any** incoming history, the raw law for a base block produces a bad outgoing history with probability at most $\delta$. To see this, run the raw law on two consecutive blocks. Their joint error vector has $K=1$. For a row in the second block, the two coefficient vectors in (5) have disjoint supports and total squared norm at most $E$. Thus the probability of any failure of (5) in the second block is at most $2m^{-\epsilon}=\delta^2$. Markov's inequality applied to its conditional failure probability after the first block proves the claim. This argument bounds the combined contribution without paying for two separate deviations.

For (6) the row has $V_I(i)\le L/B$, so under any block law with $K\le2$ the failure probability is at most $4B^{-15}$. Rows of zero variance satisfy their inequalities identically.

At the base start from any good history, discard failures of (5) and (6) and bad outgoing histories at total cost at most $2\delta+4m^{-15}$, then apply (2). Every retained path exits with a good history. At the next level generate the first half from its already constructed law and the second half from the corresponding law for the resulting history. Before deletion the concatenation has the bounds of its halves and satisfies all their constraints. Impose (6) for this larger block by (2). Iterate, always for any good incoming history. This works at every level. In detail, take $v_0=(1-\beta^2)/2$. The sum of the square roots of the discarded probability bounds over the levels is at most
~~~math
    \sqrt{2\delta}+2\sum_{l\ge0}(2^l m)^{-15/2}=o(1).
~~~
For large $m$ the total decrement in $v$ in (2) is less than $v_0$ and the product of the inflation factors for $K$ is less than two. Induction therefore justifies using those same constants throughout. The deletions may change the individual conditional laws of the signs. Every retained path still obeys the deterministic recursion $u_i=s_i-z_i$ and the clipping rule.

Now work on a retained path starting at zero with no preceding history and of length $2^l m$. For any row $i$ in it, the current base block up to $i$ and the preceding base block if present contribute at most $\sqrt{2(1+\epsilon)E\ln m}$ together by (5).

Cover the older base blocks by maximal aligned blocks of length $B$ ending at $b$ with $i-b\ge B$. Each older base block meets this requirement at length $m$. The maximal blocks are disjoint by nesting. A parent ends at $b$ or $b+B$, so failure of the parent gives $i-b<3B$. A parent crossing the current row also fails the requirement. Thus (6) applies, and at most two blocks of any length occur since their endpoints are multiples of $B$ in $(i-3B,i-B]$. Their total contribution in absolute value is bounded by
~~~math
    16\sum_{l\ge0}\sqrt{\frac{L\ln(2^l m)}{2^l m}}
                     \le C_4\sqrt{\frac{L\ln m}{m}} .
~~~
This proves by (4) that clipping changes nothing on these paths. We have paths satisfying (3) for arbitrarily large lengths. Taking a subsequence constant on each fixed prefix gives an infinite path, since each error is determined by that prefix. No consistency of the probability laws across lengths is needed.

## Applying a finite Blaschke product

Take the eigenvalues $\lambda$ of $T$ with algebraic multiplicities. The real rational function
~~~math
         A(z)=\prod_\lambda\frac{1-z/\lambda}{1-\overline\lambda z}
                  =1+\sum_{j\ge1}a_j z^j
~~~
has no pole on the closed disk, has modulus $e^H$ on the unit circle and satisfies $A(T)=0$ by Cayley–Hamilton. Thus
~~~math
              E=e^{2H}-1,\qquad L=d e^{2H}.                              \tag{7}
~~~
The first identity is Parseval. For the second, the circular mean of $zA'(z)\overline{A(z)}$ is $L$. Dividing by $e^{2H}$ gives the mean of $zA'/A$, which is the number of zeros in the disk by the argument principle.

Set $m=\lceil d/H^2\rceil$. As $H\downarrow0$ with $H\ln d\le c$, we have
~~~math
        E\ln m\le2c+o(1),\qquad (L/m)\ln m=o(1).
~~~
The errors are uniform since $H\ln m\le c+2H\ln(1/H)+O(H)$. Choose $\epsilon>0$ small enough that $\sqrt{4(1+\epsilon)c}<1$, choose $\beta$ strictly between these numbers, and then choose $\eta_c>0$ smaller than the resulting margin. This proves (4) whenever $|v_i|\le\eta_c$ and $H$ is sufficiently small. Equation (3) gives
~~~math
      \sum_{i\ge0}(s_i-v_i)T^i b=A(T)\sum_{k\ge0}u_k T^k b=0.
~~~
Both series converge absolutely since the spectral radius is below one and the coefficients of $A$ are absolutely summable. This proves (1), including matrices with nontrivial Jordan blocks.

## Controlling the number of positive signs

In (1) we can also require, after decreasing $H_c,\eta_c$ if necessary, that for all $n\ge1$ the signs representing a prescribed input with $|v_i|\le\eta_c$ satisfy
~~~math
         \left|\sum_{i\lt n}(s_i-v_i)\right|\le C_c d/H.                    \tag{8}
~~~
This is useful for exact cardinalities. Change the annihilating function to
~~~math
      \widetilde A(z)=A(z)\frac{1-z}{1-rz},\qquad r=1-\kappa H ,
~~~
with $\kappa>0$ sufficiently small in terms of $c$. On the unit circle the additional factor has modulus at most $2/(1+r)$. Therefore $\widetilde E\le(2+\kappa)H+O_c(H^2)$. Also $\widetilde L=O(d+1)$. Indeed the area integral of the squared derivative over the disk divided by $\pi$ equals the weighted squared coefficient sum by orthogonality. Use the product rule, the maximum modulus bound on the two factors and the identity
~~~math
       (1-r)^2\sum_{j\ge1} j r^{2j-2}=(1+r)^{-2}
~~~
for the additional factor. Choosing $\kappa,\epsilon$ with $2(1+\epsilon)(2+\kappa)c<1$ gives (4) as before.

To control partial sums we use $\sum_{j\ge0}|a_j|\le1+2d e^H$. For a proof, the Hankel matrix $(a_{i+j+1})_{i,j\ge0}$ has rank at most $d$ by the coefficient recurrence from the denominator of $A$, valid for indices greater than $d$. Its norm is at most $e^H$, by integrating $A$ times $z^{-1}$ and two polynomials in $z^{-1}$ around the unit circle and applying Cauchy–Schwarz. Every finite square section thus has trace norm at most $de^H$, also with its columns shifted by one. The sum of absolute diagonal entries is bounded by trace norm, by testing against a diagonal matrix of signs. The two choices of columns give the odd and the positive even coefficients respectively.

In (3) with the modified coefficients the partial sums are the coefficients of $A(z)\sum_{k\ge0}u_k z^k/(1-rz)$. They are bounded by $(1+\beta)(1+2d e^H)/(1-r)$, proving (8).

## Consequence for the count of ordinary binary sums

Let $\alpha$ be a nontorsion algebraic unit. Write $H=\ln M(\alpha)$ and now let $d$ count only the conjugates of modulus greater than one, counting both members of a nonreal pair. On their real embedding space take $T$ to be multiplication by the inverse conjugates and $b$ the vector of ones. The determinant gives the same $H$ and the Vandermonde determinant gives cyclicity. Let $Y_n$ count the distinct sums of subsets of $1,\alpha,\ldots,\alpha^{n-1}$. Whenever the hypotheses of (1) hold,
~~~math
      Y_n\ge e^{nH}\quad(n\ge1),\qquad
                \lim_{n\to\infty}\frac{\ln Y_n}n=H .                     \tag{9}
~~~
Indeed the finite sign sums on powers of $T$ number $Y_n$, by reversing the positions, multiplying by the appropriate power and changing between signs and bits. Equality at any one conjugate is equivalent to equality at $\alpha$. The attractor has positive finite volume and is covered by these $Y_n$ translates of $T^n\mathcal A$. Volume comparison gives the first bound with no prefactor. The usual [algebraic norm packing bound](the-exact-rate-of-small-doubling-targets-for-ordinary-prime-field-words.md#matching-upper-bound-at-every-sufficiently-large-width) gives the other direction in the limit.

The interior argument is needed to obtain the coefficient one in (9) for arbitrarily long words. The determinant itself can be arbitrarily close to one for general real matrices. Showing a uniform lower bound on $H$ for the algebraic units remains open.

## Prescribing the cardinality

Under the same hypotheses, there is a constant $\rho_c>0$ such that the number $Y_{n,k}$ of sums with exactly $k$ selected sites satisfies
~~~math
       \ln Y_{n,k}\ge nH-O_c(d+\ln(2n))
                     \qquad (|2k/n-1|\le\rho_c).                        \tag{10}
~~~
In particular at each fixed source all these layers have the full exponential rate, uniformly over their cardinalities. Here $d$ can be much smaller than the full degree.

Take $\eta_c<1$, $w=2k/n-1$ and $\rho_c=\eta_c/2$. Reserve $r=\lceil C'_c d/H\rceil$ sites at the end, with $C'_c$ large enough in terms of (8). When $n\le r$ the trivial bound suffices, so put $l=n-r>0$. There is a set of points of volume at least
~~~math
          \frac{(\eta_c/4)^d}{2l+2}\mathop{\rm vol}(Z)
~~~
having expansions with $|v_i|\le\eta_c$ and $|\sum_{i<l}v_i-lw|\le1$. To see this, partition the interval $[-l,l]$ into at most $2l+2$ closed intervals of length at most one, allowing shared endpoints. The images of the input cube with prefix sum in each interval are compact and cover $Z$. From an image of largest volume subtract one fixed point in it. Scale by $\eta_c/4$ and translate by $w\sum_{i<l}T^i b$. These operations have the stated effect on the coefficients and volume.

For every such point apply (8). Its first $l$ signs have sum within $1+C_cd/H$ of $lw$, and all later signs contribute a point of $T^l Z$. Each distinct sign prefix value thus covers at most $e^{-lH}\mathop{\rm vol}(Z)$ of the above volume. Each of these prefixes can be completed to exactly $k$ positive signs on $n$ sites. Indeed the required final sign sum differs from $rw$ by at most $1+C_cd/H$. It lies between $-r$ and $r$ by the choice of $C'_c$ and has the correct parity. Keep a most frequent prefix cardinality among one representative per prefix value, at cost at most $l+1$. One fixed completion then preserves all their distinctions. This proves (10) since $rH=O_c(d)$. As in (9), reversing the positions preserves cardinality.
