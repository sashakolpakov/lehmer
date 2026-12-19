# The price of multiplying into a longer word

We improve the upper bound on the probability of fitting a product of two binary sums into a word of twice the length. The earlier use of Cauchy–Schwarz lost half the exponent. We recover the full exponent and an additional discriminant term. The result even allows the translate of the target to be chosen **separately for every value of the second factor**.

## The estimate

Use the widths and every choice of minimizing pair from the [irreducible selection theorem](selecting-an-irreducible-polynomial-at-the-original-prime-width.md). Such widths exist if uniform exponential growth fails. Recall that $n=2^j$ is the bit length of $p$, the multiplier $x$ has order at least $n$, and

~~~math
 B=\left\{\sum_{i=0}^{n-1}e_i x^i:e_i\in\{0,1\}\right\},
 \quad C=B+x^n\cdot B,\qquad S=\ln|B|,\qquad Q=2S-\ln|C|.
~~~

Use $LC$ for the additive sum of $L$ copies. Take a minimizing lift $\alpha$ as there, let $P$ be its minimal polynomial, and put

~~~math
 K=\mathbb Q(\alpha),\qquad O=\mathbb Z[\alpha],\qquad
 d=[K:\mathbb Q],\quad H=\ln M(P),\quad
 g_K=\tfrac12\ln|\Delta_K|,\qquad g_P=\tfrac12\ln|\mathop{\mathrm{disc}} P|.
~~~

Here $\Delta_K$ is the field discriminant. Thus $g_P=g_K+\ln[\mathcal O_K:O]$. Define

~~~math
 \begin{aligned}
   N_L(y)&=\max_z\#\{a\in B:y a\in z+LC\},
   \\ P_*(L)&=|B|^{-2}\max_{r\ne0,t}\sum_{b\in B} N_L(rb+t),
   \\ P_1(L)&=|B|^{-2}\max_t\sum_{b\in B} N_L(b+t).
 \end{aligned}
~~~

All these variables range over the prime field. In particular the [product probability](how-often-a-product-fits-in-a-longer-word-at-the-original-prime-width.md#the-test-in-the-prime-field) satisfies $`\Pi(L)\le P_*(L)`$ by taking $r=1/\lambda$ and $t=-v/\lambda$ and absorbing the first shift in the translate. For $\lambda=1$ it is bounded by $P_1(L)$.

**Theorem.** Put $h_g=(Q+g-d\ln L)_+$. For $1\le L\le n$ the bounds are uniform,

~~~math
 \boxed{\begin{aligned}
      \ln P_*(L)&\le -h_{g_K}+o(Q+h_{g_K}),
      \\ \ln P_1(L)&\le -h_{g_P}+o(Q+h_{g_P}).
 \end{aligned}}                                                       \tag{1}
~~~

Consequently, for any fixed $0<\epsilon<1$, a fraction at least $\exp(-\epsilon Q)$ in the first experiment requires

~~~math
             d\ln L\ge g_K+(1-\epsilon-o(1))Q .                       \tag{2}
~~~

The second experiment requires (2) with $g_P$. The error in (2) is $o(Q)$ even when $g_K$ or $g_P$ is much larger than $Q$, since the probability hypothesis first forces $h_g=O(Q)$. The bound $d\ll Q\rho^{1/3}/T$ at the selection, with $\rho=S/n$ and $T=\ln(1/\rho)$, permits $\ln L=o(T/\rho^{1/3})$ while retaining at least $Q-o(Q)$ in the upper exponent.

## The height when input and output have different lengths

Write $A$ and $C_0$ for the binary sets at $\alpha$ of widths $n$ and $2n$. We have

~~~math
 \begin{gathered}
     nH=S-Q+o(Q),\qquad d=o(Q),\qquad
     d\ln n=o(S),\qquad Q=o(S),\qquad \ln S=o(Q),
     \\ 0\le g_K\le g_P\le (d/2)\ln d+(d-1)H=o(S).
 \end{gathered}                                                       \tag{3}
~~~

The last estimate follows by applying Hadamard to the Vandermonde matrix. For $y\in K$ set

~~~math
 \begin{aligned}
   \mathfrak a_y&=\{c\in\mathcal O_K:cy\in\mathcal O_K\},
      &\ell(y)&=\ln N\mathfrak a_y,
   \\ R_\sigma&=L\max(1,|\sigma\alpha|)^n,
      &u(y)&=\sum_{\sigma:K\hookrightarrow\mathbb C}
                              \ln^+(|\sigma y|/R_\sigma).
 \end{aligned}
~~~

Take $\ln^+0=0$ and count both members of each complex pair. If $N$ distinct $a\in A$ have $ya$ in a single translate of $LC_0$, we claim

~~~math
        \ln N>C_1d\quad\Longrightarrow\quad
                   \ln N+\ell(y)+u(y)\le S+o(Q).                     \tag{4}
~~~

Here $C_1$ is an absolute constant. The zero slope is immediate.

### A lattice of full rank

Use the [Lewis norms and volume formula (5)](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#volumes-at-both-widths) on the real space of $O$. At integer step $0\le k\le d$, equip the graph lattice

~~~math
          J_y=\{(v,yv):v\in O,\ yv\in O\}
~~~

with the orthogonal sum of the width-$`(n+k)`$ norm on the first coordinate and $1/L$ times the width-$`(2n+k)`$ norm on the second. Let $\mathcal F_k$ denote the largest minus log covolume of a sublattice in its span, allowing rank zero. At each step the $N$ differences from a fixed successful input, paired with their output differences, are distinct lattice points of squared norm at most $2d$. By the [Gaussian estimate at threshold zero](guessing-the-block-readings-from-their-total.md#a-gaussian-bound-controlled-by-a-single-threshold) at a sufficiently small fixed scale $x_0$ with $C+\ln x_0\le0$,

~~~math
                        \ln N\le\mathcal F_k(J_y)+O(d).
~~~

The identity and simultaneous multiplication by $\alpha$ contract from one step to the next. They carry a greatest-rank maximizing lattice into the next maximizer by the [contraction argument](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#two-copies-of-the-same-metric). Indeed any orthogonal quotient of a maximizer by a primitive sublattice has determinant at most one, whereas after projecting off the next maximizer every nonzero sublattice has determinant greater than one. Thus the rational span grows strictly unless invariant. The graph is a single copy of $K$ over the rationals and multiplication by $\alpha$ has no proper nonzero rational invariant subspace. Since the first maximizer is nonzero for the chosen $C_1$, the maximizer at $k=d$ is the whole graph.

The first projection of the graph has index at least $\exp(\ell(y))$ in $O$. Indeed, at each rational prime $q$ write multiplication by $y$ in the power basis and take Smith form over $\mathbb Z_q$, allowing negative exponents. The $q$-part of the index of $`\{v\in O:yv\in O\}`$ is the product of the maxima of one and the $q$-adic moduli of the diagonal entries. This equals the largest modulus of any minor of any size, including the empty minor, by invariance under unimodular row and column operations. The maximum dominates the spectral radius of every exterior power over $\overline{\mathbb Q}_q$. Taking all eigenvalues of modulus above one gives at least the product of their moduli. This product is the $q$-part of $N\mathfrak a_y$ since the embeddings above each place occur with its local degree. Multiply over $q$.

### Comparing the two metrics on the graph

Write $D_w$ for minus log covolume of $O$ in the width-$`w`$ norm. From the selection,

~~~math
         D_{n+d}=S+o(Q),\qquad D_{2n+d}-D_{n+d}=nH+o(Q).
~~~

In the real embedding space, identify each complex pair with one real plane. Let $W$ be the sum of the embedding directions where $|\sigma y|>R_\sigma$. Write $c(W)$ for minus the log volume ratio of the identity on $W$ from width $n+d$ to width $2n+d$, without the digit scaling. Then

~~~math
          c(W)\le \sum_{\sigma\in W} n\ln^+|\sigma\alpha|+o(Q).
~~~

Indeed, the total contraction is $nH+o(Q)$. Both the identity and multiplication by $\alpha^n$ contract on the quotient by $W$, with its two induced quotient metrics. On the part of that quotient corresponding to expanding embeddings, the latter contraction forces the identity to shrink volume by at least the product of $|\sigma\alpha|^n$ over those embeddings. On the remaining quotient use the identity. Volume ratios multiply along the flag with induced metrics, proving the inequality.

For multiplication by $y$ from the first metric to the digit-scaled second, the log volume ratio on $W$ is therefore at least

~~~math
       \sum_{\sigma\in W}\ln(|\sigma y|/L)-c(W)\ge u(y)-o(Q).
~~~

The graph volume over the first projection has multiplier $\prod_i\sqrt{1+s_i^2}$ for the singular values $s_i$ of this map. It dominates the volume ratio on every subspace. Together with the index bound this gives
$\mathcal F_d(J_y)\le D_{n+d}-\ell(y)-u(y)+o(Q)$, proving (4).

## Lifting all the slopes in one affine family

Fix the affine family $rb+t$ in the prime field, with $r\ne0$. On any list of $b$ having at least two successful inputs each, every modular slope lifts to a quotient of a difference of two elements of $LC_0$ by a nonzero difference of elements of $A$. Use any two distinct successful inputs, fixing the maximizing translate for that slope. All successful input and output differences for that slope satisfy the same proportionality in $K$. Indeed after clearing the denominator the equality involves polynomials of degree $O(n)$ and coefficient one-norm at most a fixed power of $n$, so the [lifting assertion](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime) applies. The unknown translate cancels.

On a list of at least two such $b$ these lifted slopes have the form

~~~math
                         y_b=\beta b+\gamma,\qquad
                    \beta\in K^\times,\quad\gamma\in K,               \tag{5}
~~~

where $b$ now denotes the corresponding element of $A$. Interpolate at two points. For each third point clear the denominators in the collinearity relation and use exactly the same norm bound. Nonzero modular differences remain nonzero. For $r=1$ we have $\beta=1$ by lifting the differences directly. This argument never requires a size bound on a representative of $r$ or $t$ in the prime field.

## Counting the possible fractional parts

Let $R$ be any quantity with $Q\le R=o(S)$. Consider a subset $A'\subseteq A$ of size at least $\exp(S-2R)$ on which (5) holds and $\ell(y_b)\le3R$. For $0\le h\le 3R$ we claim that

~~~math
     \#\{y_b\bmod\mathcal O_K:b\in A',\ \ell(y_b)\le h\}
                               \le\exp(h+o(R)).                      \tag{6}
~~~

Counting ideals of bounded norm first and then all their residues can cost twice this exponent. Instead we use the large number of inputs, and only count coordinates that can distinguish their residues.

Choose a nonzero integral ideal $\mathfrak D$ clearing the denominators of $\beta$ and $\gamma$. In the finite additive group $\mathfrak D^{-1}/\mathcal O_K$ take the image $\Gamma$ of $\beta O$. Each $y_b$ lies in one translate of $\Gamma$. At each prime ideal $\mathfrak p$ dividing $\mathfrak D$ use the finite local coordinate of this quotient. It records principal parts, starting with the most negative power of a local uniformizer, through exponent $-1$. This is the direct sum decomposition by the Chinese remainder theorem.

Reveal these coordinates one prime ideal at a time, and within each prime ideal one digit at a time, most negative first. At every prefix we are taking a group quotient, since unrevealed tails form subgroups. A step is active if the log size of the image of $\Gamma$ increases. In that case the increase is at least $\ln q$ for the rational prime $q$ below $\mathfrak p$, since the successive group is a subgroup of the additive residue field. At an inactive step, knowing the preceding prefix uniquely determines the next digit within the given translate. The kernel in $O$ at every prefix is an ideal, since the projection is reduction modulo a fractional ideal after multiplying by $\beta$.

Stop at the first prefix for which the log size $m$ of the image is at least $10R$, or at the end if this never occurs. For the distinct prime ideals having an active step through this stop, the sum of $\ln q$ is at most $10R$ after omitting at most the final prime ideal. For the omitted one, even if its norm is huge, we may count its exponent separately in at most $1+3R/\ln2$ ways.

The possible denominator profiles at these active prime ideals for $\ell(y_b)\le3R$ number only $\exp(o(R))$. In detail, put $Y=\sqrt{R/d}$, tending to infinity by (3). There are at most $dY=o(R)$ prime ideals over rational primes $q\le Y$. The number of other active prime ideals apart from the possible last one is at most $10R/\ln Y=o(R)$. The nonnegative denominator exponents sum to at most $3R/\ln2$. Distributing this sum over $o(R)$ coordinates gives $\exp(o(R))$ possibilities by the binomial bound.

For a fixed such profile and $\ell(y_b)\le h$, the **complete** local coordinates at its active prime ideals have at most $\exp h$ possibilities, since the local coordinate of denominator exponent at most $e$ has at most $(N\mathfrak p)^e$ choices. These coordinates determine the stopped prefix by induction through all inactive steps. Thus the number of stopped prefixes is at most $\exp(h+o(R))$.

If we had reached $m\ge10R$, each prefix could come from at most $\exp((S-m)_++o(Q))$ inputs in $A$, by the [ideal fiber bound (1)](lifting-masks-at-the-actual-log-support.md#result) for the kernel ideal of index $e^m$ in $O$. It applies because the entire nontorsion part is $P$ and the next rate ratio tends to one. Taking $h=3R$ gives $|A'|\le\exp(S-7R+o(R))$, impossible. Hence the stop was at the end with $m<10R$, proving (6).


## The archimedean count and the sum over inputs

In the real embedding space use one real coordinate or one complex plane for each real embedding or nonreal pair respectively. For either lattice $\mathcal L=\mathcal O_K,O$ write $g=g_K,g_P$ respectively. In a translate of $\mathcal L$, the number of points with
$|\sigma y|\le R_\sigma e^{v_\sigma}$ for nonnegative $v_\sigma$ equal on conjugate pairs is at most

~~~math
           \exp\left(nH+d\ln L+\sum_\sigma v_\sigma-g+O(d)\right).
                                                                         \tag{7}
~~~

To check the discriminant term even for narrow boxes, use the Euclidean norm after dividing by the specified radii. At step $k$ enlarge each radius by $\max(1,|\sigma\alpha|)^k$, for $0\le k\le d$. Differences from a fixed point have norm at most $2\sqrt d$. As in the graph proof, if the log count exceeds a sufficiently large multiple of $d$, the maximizing lattice at step $d$ has full rank by the contractions of the identity and of multiplication by $\alpha$. The unscaled covolume of $\mathcal L$ is $2^{-r_2}e^g$, with $r_2$ the number of complex pairs. The Gaussian bound at step $d$ gives (7) since the extra expansion costs $dH=O(d)$. For smaller counts (7) follows directly from $nH\sim S$ and $g=o(S)$.

For the first line of (1), take $g=g_K$ and $R=Q+h_g$. Fix the maximizing family, and retain the inputs $b$ for which $\ln N_L(rb+t)\ge S-2R$. The discarded contribution after normalization is at most $e^{-2R}$. If fewer than $e^{S-2R}$ survive, the same bound applies to the retained part. Otherwise (4) and (5) apply on this set $A'$ and give $\ell(y_b)+u(y_b)\le2R+o(Q)\le3R$.

Round $\ell(y_b)$ and the $d$ individual nonnegative logarithms defining $u(y_b)$ up to integers $l$ and $v_\sigma$. Their sum is at most $3R$ eventually. There are $\exp(o(R))$ profiles since $d=o(R)$. For each, (6) gives at most $\exp(l+o(R))$ translates of $\mathcal O_K$. The slopes are distinct. Thus (7) bounds their number by

~~~math
             \exp\left(nH+d\ln L-g+l+\sum_\sigma v_\sigma+o(R)\right).
~~~

On this profile (4) bounds the number of successful first inputs per slope by $\exp(S-l-\sum_\sigma v_\sigma+o(Q))$. The rounding cost is $O(d)$. Multiplying, summing and dividing by $\exp(2S)$ gives at most $\exp(-Q-g+d\ln L+o(R))$ for the retained part. This proves the first line of (1) using the trivial bound one when $h_g=0$.

For $r=1$, (5) puts all the slopes in one translate of $O$. Use $g=g_P$, $R=Q+h_g$ and the same proof, omitting (6) and the nonnegative denominator cost in (4). This proves the second line.

## Locating the digit threshold

Let $P(L)$ be the probability with unshifted factors and only a common target translate optimized, as in the [combinatorial covering bound (8)](combinatorial-coverings-for-products-of-binary-sums.md#the-consequence-at-the-original-prime-width). Thus $P(L)\le P_1(L)$ and $`P(L)\le\Pi(L)\le P_*(L)`$. Put $W=d\ln(n/\sqrt d)$. For either of the first two probabilities $P(L),P_1(L)$ use $g=g_P$, and for either of $`\Pi(L),P_*(L)`$ use $g=g_K$. Write $L_\epsilon$ for the least positive $L$ where the chosen probability reaches $\exp(-\epsilon Q)$. Then for fixed $0<\epsilon<1$,

~~~math
  \boxed{\displaystyle
       Q+g-\epsilon Q-o(Q)\le d\ln L_\epsilon
                            \le W-\epsilon Q+o(Q) .}                  \tag{8}
~~~

Indeed the lower bound is (2). The covering gives $\ln P(L)\ge-(W-d\ln L)_+-o(Q)$, with $W\ge Q-o(Q)$. For the upper bound choose $L$ by rounding up $\exp((W-(\epsilon-\delta)Q)/d)$ for fixed $0<\delta<\epsilon$ and then let $\delta$ decrease to zero. Rounding costs $O(d)=o(Q)$.

In particular $Q+g_P\le W+o(Q)$. On any subsequence with $W=Q+g+o(Q)$ the threshold is determined up to $o(Q)$ in (8), for every fixed $\epsilon$ in the stated interval. For $g_P$ the remaining slack can be written

~~~math
  W-Q-g_P
        =d\ln(n/d)+\tfrac12\ln(d^d/|\mathop{\mathrm{disc}}P|)-Q .
~~~

It is not known that this slack is $o(Q)$ in general. The covering bound does not prove that the probability at a smaller alphabet exceeds the upper bounds that would follow from failure of uniform growth.
