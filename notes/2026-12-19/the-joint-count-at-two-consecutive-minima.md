# The joint count at two consecutive minima

The ordinary two-block test asks about a series of nonnegative terms. Here we discard the small terms outside indices where two consecutive minimizers give **almost the product of their counts on the same input word**. There is a gap between the two possible sizes of that joint count. In the smaller case the entire excess over the common measure contracts by a factor at most $1/2+o(1)$ after normalization.

## A test using only finite counts

Use the [ordinary minimum](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#the-finite-experiment). At $n=2^j$ choose a pair $(p_j,x_j)$ minimizing the number of distinct subset sums of the first $n$ powers, among primes of bit length $n^2$ and multipliers of order at least $n^2$. Keep any choices at ties. Let $Y_m(x)$ count the distinct sums at $x$ in width $m$, starting with exponent zero and using the prime attached to $x$. Put

~~~math
 S_j=\ln Y_n(x_j),\qquad s_j=S_j/n,\qquad
 b_j=1-\frac{\ln Y_{2n}(x_j)}{2S_j}.
~~~

At width $m=n/2$ read **the same bits** at $x_{j-1}$ and $x_j$, using their respective primes. Define

~~~math
 \begin{aligned}
 U_j&=\ln Y_m(x_j),
 \\ J_j&=\ln\#\{(W(x_{j-1}),W(x_j)):
           W(T)=\textstyle\sum_{i=0}^{m-1}v_iT^i,\quad v_i\in\{0,1\}\},
 \\ \mathcal I&=\{j: U_j+S_{j-1}-J_j\le\sqrt{b_j}\,S_{j-1}\}.
 \end{aligned}
~~~

Only $j$ large enough to have both choices are used. The logarithms compare sizes of finite sets. No compatibility between the primes or tie rules is required.

**Theorem.** Uniform exponential growth of the ordinary binary support at all sufficiently large primes, at their own bit lengths and for every multiplier of order at least the bit length, is equivalent to

~~~math
             \boxed{\displaystyle
                b_j\longrightarrow0
                 \quad\text{and}\quad
                \sum_{j\in\mathcal I} b_j<\infty .}                    \tag{1}
~~~

If $s_j\to0$ and $b_j\to0$, then at every sufficiently large index exactly one of the following holds with absolute implied constants,

~~~math
 \begin{array}{ll}
 j\notin\mathcal I: & S_{j-1}\le J_j\le S_{j-1}+O(b_j S_{j-1}),
 \\ j\in\mathcal I:    & U_j+S_{j-1}-O(b_j S_{j-1})\le J_j\le U_j+S_{j-1} .
 \end{array}                                                         \tag{2}
~~~

In this case $U_j=S_{j-1}+O(b_j S_{j-1})$, so there are no intermediate asymptotic ratios. Moreover for all sufficiently large starting indices $M$ and every $N\ge M$,

~~~math
 \sum_{j=M}^N b_j
      \ll b_{M-1}+\sum_{\substack{M\le j\le N\\j\in\mathcal I}}b_j
                    + b_{N+1}.                                       \tag{3}
~~~

Thus testing just the large joint counts retains a positive proportion of any divergent mass after boundary terms. The convergence in (1) is still open.

## Quantities at one minimum

By the [lifting argument](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) for each $j$ there is a nontorsion algebraic unit $\alpha_j$ minimizing native support at width $n$ with exactly the modular binary partition through width $2n$. This also identifies the joint count, since its partition is the intersection of two equivalence relations on the labeled words. Write $S_v(\alpha)=\ln Y_v(\alpha)$ for a native count. Eventually $s_j$ is nonincreasing, $s_{j-1}\le2s_j$ by monotonicity of unnormalized native counts, and

~~~math
        0\le b_j\le (s_j-s_{j+1})/s_j,\qquad S_{j-1}\le U_j\le S_j.
                                                                         \tag{4}
~~~

If the uniform bound holds, $\lim s_j>0$ by the same lifting and minimum comparison, hence $\sum b_j<\infty$ by (4). Suppose for the rest of the proof that $s_j\to0$.

For $\alpha_j$ at width $n$ take $F_j$ to be the primitive gcd of the rows of the greatest-rank minimizing relation lattice at threshold $u=\ln\sqrt2$. Use the notation of the [two-block theorem (1)–(4)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md). Put

~~~math
 H_j=\ln M(F_j),\qquad X_j=S_j-nH_j,\qquad a_j=X_j/S_j .
~~~

Let $P_j$ be the product of all nontorsion irreducible factors of $F_j$ with multiplicity. In particular $\ln M(P_j)=H_j$. The [sharper estimate (21)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) and the [shorter comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#how-one-multiplier-pays-for-the-preceding-drop) give

~~~math
   a_j\le(2+o(1))b_j,\qquad (s_{j-1}-s_j)/s_j\ll a_j,\qquad
              \deg F_j+ E_{F_j}(n)\ll X_j .                            \tag{5}
~~~

Here $E_F(w)$ denotes log volume of the first $w$ coefficient shifts of $F$ minus $w\ln M(F)$. In particular $a_{j-1}\ll b_j$ by (4)–(5).

## When two nontorsion parts meet

Take $b_j$ sufficiently small. Write $m=n/2$ as above. For both $F=F_{j-1},F_j$ we have

~~~math
       \deg F+E_F(m)\ll b_j S_{j-1},\qquad
         m\ln M(F)= S_{j-1}+O(b_j S_{j-1}).                           \tag{6}
~~~

Indeed use (4), (5) and monotonicity of the shift excess. Remainders modulo $F_j$ determine the reading at $\alpha_j$, so the [recurrence upper bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) gives $U_j\le m H_j+O(b_j S_{j-1})$. This proves the claimed estimate on $U_j$.

Suppose $P_j$ and $P_{j-1}$ have a common root. Then

~~~math
                           P_j=P_{j-1}.                               \tag{7}
~~~

Indeed let $G=\gcd(F_{j-1},F_j)$. The [quotient estimate (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) at width $m$ bounds the degrees plus excesses of $G$ and both quotients by $O(b_j S_{j-1})$. The hypotheses on degrees and measures follow from (6). For each of these three polynomials $R$ with any nontorsion root, minimality at $m$ and the same recurrence bound give

~~~math
                  S_{j-1}\le m\ln M(R)+O(b_j S_{j-1}).
~~~

This applies to $G$. If either quotient had a nontorsion root, adding its inequality to the one for $G$ would contradict (6). This proves (7), including multiplicities.

In this case both units are roots of $F_{j-1}$, so the pair of readings is determined by one remainder modulo $F_{j-1}$. This bounds $J_j$ by the first line of (2). More importantly $H_j=H_{j-1}$, so the [later-width estimate (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) applied to the older minimizer gives

~~~math
 \begin{aligned}
 X_j&\le S_{2m}(\alpha_{j-1})-2mH_{j-1}
               \le(1+o(1))X_{j-1},
 \\ a_j&\le (1+o(1))\frac{s_{j-1}}{2s_j}a_{j-1}.
 \end{aligned}                                                        \tag{8}
~~~

Thus if $b_j\to0$ this factor is at most $1/2+o(1)$.

## When the nontorsion parts are disjoint

We prove the lower bound

~~~math
                    J_j\ge m(H_{j-1}+H_j).                            \tag{9}
~~~

Work in width $m$ with the intersection of the two native relation kernels. The target group is the product of two torsion-free additive groups, and shifting all positions by one acts invertibly on the product of the two unit rings. Put $\tau=10^6 J_j/m$, which tends to zero since $J_j\le U_j+S_{j-1}$. Take the greatest-rank minimizing lattice at $\tau$ in the intersection. Every row is divisible by **both** $F_{j-1}$ and $F_j$. Indeed variational inclusion places it in each individual minimizer at $u$, padding to width $n$ for the newer one. In particular every row is divisible by $P_{j-1}P_j$, since these polynomials are coprime.

Here are the details justifying the use of the [projection and rounding argument](disjoint-binary-masks-retaining-the-entire-common-measure.md#two-systems-of-vectors) for this joint reading. The [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) works in every abelian group. Thus the cost at half width is at most $48J_j$, below $\tau\lfloor m/2\rfloor$. Since all shifts of the half-width minimizer fit in the full minimizer and both endpoints are active at half width, the orthogonal projection off the full minimizing span has squared column norms at most $2\tau$. The projected kernel has all sublattice determinants at least one by optimality. These are precisely (3) of the cited argument.

Use the contracting roots of $P_{j-1}P_j$ there. Their log determinant cost is $H_{j-1}+H_j\le 2J_j/m$ by (4) and $S_{j-1}\le J_j$. Thus the inclusive leverages in that proof are at most $4J_j/m$. The factorization through the projection follows from the row divisibility just proved. Taking one color, the rounding through (7) of that proof yields, for projection rank $D$,

~~~math
 J_j\ge m(H_{j-1}+H_j)+\tfrac D2\ln(1/\tau)-CD .
~~~

The proof only needs a common divisor and a sufficiently small upper bound on its log measure. Equality of readings still implies equality of projected classes, and doubling is injective. This proves (9).

By (6), (9) is within $O(b_j S_{j-1})$ of $U_j+S_{j-1}$. When $b_j\to0$ this error is eventually at most $\sqrt{b_j} S_{j-1}$, whereas in the common-root case the deficit is at least $(1-O(b_j))S_{j-1}$. This proves (2) and identifies $\mathcal I$ exactly with the disjoint case eventually.

## Summing the losses

Under $s_j\to0$, $b_j\to0$, (5) and (8) give eventually

~~~math
            a_j\le \tfrac23 a_{j-1}+3 b_j\,\mathbf 1_{j\in\mathcal I}.
~~~

Summing from $M$ to $N$ and moving the common terms to the left bounds the sum of $a_j$ by $2a_{M-1}+9\sum_{j\in\mathcal I\cap[M,N]} b_j$. Also $b_j\le (s_j-s_{j+1})/s_j\ll a_{j+1}$ by (4)–(5). This proves (3).

If (1) held while $s_j\to0$, (3) would imply $\sum b_j<\infty$. But (5) gives

~~~math
             \ln(s_{j-1}/s_j)\le (s_{j-1}-s_j)/s_j\ll b_j ,
~~~

a contradiction after summing. This finishes the equivalence.

An alternative single series uses only the two-block count and the joint count deficit. Put $d_j=(U_j+S_{j-1}-J_j)/S_{j-1}$. For any sufficiently small **fixed** $\eta>0$ one can sum just the terms $b_j$ with $b_j\ge\eta$ or $d_j\le\sqrt{b_j}$. Convergence forces $b_j<\eta$ eventually. In the proof under $s_j\to0$, all dichotomy estimates then hold for $\eta$ small enough, and (8) still has factor at most $2/3$ by (5). This gives (3) again. The version (1) avoids choosing any constant.

## How much of a divergent Abel sum must come from the large joint counts

We can give a numerical lower bound for the fraction in (3). The input is an inequality on overlapping words, with an error given by the doubling of just one set. At the multiplier $x_j$ let $A_v$ be the ordinary set of readings through width $v$. For arbitrary $0<h<n$ and $\ell\ge n$ one has

~~~math
               |A_{\ell+h}|\, |A_{n-h}|
                         \le |A_\ell|\, |A_n-A_{n-h}| .               \tag{10}
~~~

Indeed choose one representation of each longer reading as $a+c$ from the first $\ell$ and last $h$ positions, respectively. For a reading $v$ on the last $n-h$ positions of the first interval, use the output pair $(a_0+v,a_1+c-v)$ where $a=a_0+a_1$ splits the chosen first word just before those positions. This pair determines the longer total, hence the chosen representation, and then $v$. The second coordinate belongs to a fixed multiplicative translate of $A_n-A_{n-h}$. This proves (10).

Put $\kappa_j=\ln|A_n+A_n|-S_j$. By symmetry up to translation, the last factor in (10) is at most $\exp(S_j+\kappa_j)$. By the [sumset estimate (25)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps), $\kappa_j=o(X_j)$ if $s_j\to0$. Apply (10) twice with $h=m=n/2$, first at $\ell=n$ and then at $\ell=n+m$. Thus

~~~math
 \begin{aligned}
 \ln Y_{2n}(x_j)+2U_j &\le 3S_j+2\kappa_j,
 \\ n(s_{j-1}-s_j)&\le 2U_j-S_j\le 2S_j b_j+2\kappa_j .
 \end{aligned}
~~~

Consequently as $s_j\to0$, even without $b_j\to0$,

~~~math
          \boxed{\displaystyle
        (1/2-o(1))\frac{s_{j-1}-s_j}{s_j}
                  \le b_j\le\frac{s_j-s_{j+1}}{s_j}.}                 \tag{11}
~~~

The doubling errors are controlled by the loss at the same multiplier because $X_j\le(2+o(1))S_jb_j$.

Now assume $s_j\to0$ and $b_j\to0$. For a sufficiently large fixed $j_0$ let $t_j=\ln(s_{j_0-1}/s_j)$ for $j\ge j_0$ and put

~~~math
 \begin{aligned}
 T(r)&=(1-r)\sum_{j\ge j_0}t_j r^j
           =\sum_{j\ge j_0}\ln(s_{j-1}/s_j)r^j,
 \\ B(r)&=\sum_{j\ge j_0}b_j r^j,\qquad
 B_{\mathcal I}(r)=\sum_{j\ge j_0,\ j\in\mathcal I}b_j r^j
                    \qquad(0\lt r<1).
 \end{aligned}
~~~

All these sums converge inside the disk since $0\le t_j\le j\ln 2$ and $0\le b_j\le1$. Then as $r\uparrow1$,

~~~math
 \boxed{\begin{aligned}
    (1/2-o(1))T(r)&\le B(r)\le (1+o(1))T(r),
    \\ (1/4-o(1))T(r)&\le B_{\mathcal I}(r)\le B(r).
 \end{aligned}}                                                       \tag{12}
~~~

The same inequalities hold for ordinary partial sums through $N\to\infty$, using $t_N$ in place of $T(r)$.

Indeed the first line follows by summing (11), using $1-1/x\le\ln x\le x-1$ for $x\ge1$. The change of index in the upper estimate costs at most a factor $r^{-1}$ for Abel sums and one bounded extra term for partial sums. Initial terms are negligible since $T(r)\to\infty$ by positivity and $t_N\to\infty$.

For the second line note that $H_j=(1-a_j)s_j$ with $a_j\to0$. By (7) and the dichotomy the signed log change of $H_j$ vanishes outside $\mathcal I$ eventually. At a change we have by (5) and (11)

~~~math
      \ln(H_{j-1}/H_j)
          \le\ln(s_{j-1}/s_j)-\ln(1-a_j)
          \le(4+o(1))b_j .
~~~

This is an upper bound, so no monotonicity of $H_j$ is required. Summing the signed changes through $N$ gives $t_N+O(1)$ since $-\ln(1-a_N)\to0$. Abel summation gives $T(r)+O(1)$ as well. The error in the upper bound sums to $o(T(r))$ by the first line and by discarding a fixed initial segment before making the coefficient small. This proves (12).

In particular, if the individual losses vanish, an upper bound strictly below one quarter of the accumulated log decrease for the large joint counts along any sequence of radii tending to one would exclude a zero limiting rate. We have no such upper bound yet.


## A single series with no assumption on individual losses

There is a way to retain the quarter bound even if $b_j$ fails to tend to zero. Choose any positive function $\eta(s)$ tending to zero as $s\downarrow0$. For instance take $\eta(s)=1/\ln(e/s)$, so the cutoff decreases slowly. Define

~~~math
          \mathcal K=\mathcal I\cup\{j:b_j\ge\eta(s_j)\}.
~~~

**Theorem.** Uniform exponential growth is equivalent to convergence of the single series $\sum_{j\in\mathcal K} b_j$. More precisely, whenever $s_j\to0$ we have

~~~math
 \boxed{\begin{aligned}
  \sum_{\substack{j_0\le j\le N\\j\in\mathcal K}} b_j
                       &\ge(1/4-o(1))t_N,
  \\ \sum_{\substack{j\ge j_0\\j\in\mathcal K}} b_j r^j
                       &\ge(1/4-o(1))T(r).
 \end{aligned}}                                                       \tag{13}
~~~

There is no regularity requirement on $\eta$ beyond the stated limit. The same bounds hold with any larger set of retained indices.

To prove this, call the indices in $\mathcal K$ marked. At unmarked indices tending to infinity, $b_j\to0$ along those indices. The proof of (6)–(9) uses smallness of $b_j$ only at the index under consideration. Thus eventually **every unmarked index** has $H_j=H_{j-1}$. There must be infinitely many marks, since otherwise $0<H_j\le s_j$ would eventually be constant on the left while $s_j\to0$.

Take a marked $j$ followed by unmarked indices through $k$, stopping before the next mark or at the end of a partial sum. If $k=j$ then (11) gives

~~~math
                 \ln(s_{j-1}/s_k)\le(2+o(1)) b_j.
~~~

If $k>j$ there is an additional fact. By (4) and (11),

~~~math
          b_j\le(s_j-s_{j+1})/s_j\le (2+o(1)) b_{j+1}=o(1)
~~~

along such starting indices. Hence $a_j\le(2+o(1))b_j=o(1)$. Since $H_j=H_k\le s_k$, the entire interval satisfies

~~~math
       \ln(s_{j-1}/s_k)
          \le \ln(s_{j-1}/s_j)-\ln(1-a_j)
          \le (4+o(1))b_j .
~~~

The error is uniform in the end of the interval. Summing gives the first bound of (13), allowing a fixed initial constant and using $t_N\to\infty$. Multiply the partial-sum bound by $(1-r)r^N$ and sum. For any fixed tolerance the finitely many early partial sums are negligible compared to $T(r)$ as $r\uparrow1$, giving the second bound. Conversely, if the limiting rate is positive then even the entire series converges by (4).

In particular a proof that the marked Abel sum stays bounded along any sequence approaching one would suffice. The proof so far controls it above by $r^{-1}T(r)$, which allows the divergence required by (13).
