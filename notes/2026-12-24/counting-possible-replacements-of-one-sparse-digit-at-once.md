# Counting possible replacements of one sparse digit at once

## Recovery from the sum

Let $\alpha$ be a nontorsion algebraic unit with $H=\ln M(\alpha)$ sufficiently small. Write $L=\ln(1/H)$ and put

~~~math
                 T=\frac{H^{15/8}}{L^4}.
~~~

Draw $j$ independent uniform positions from $[0,n)\cap\mathbb Z$, with replacement. Let $N$ count the occurrences at each site and $`Z=\sum_i N_i\alpha^i`$. Given $Z$, resample $N'$ independently with the same conditional law.

**Theorem.** Uniformly in $n$ and $1\le j\le nT/8$,

~~~math
       \boxed{\begin{aligned}
          \mathsf H(N\mid Z)&\ll j/L^2,
       \\ \max_{i\lt n}\ \frac n{2j}\mathbb E(N_i-N'_i)^2&\ll 1/L^2,
       \\ R_j=\frac1{2j}\mathbb E\|N-N'\|_1&\ll 1/L^2 .
       \end{aligned}}                                                 \tag{1}
~~~

Entropy is in nats. Thus even with no positions disclosed the sum determines almost all occurrences in mean, and the squared error estimate holds at every specified position. For independent Poisson counts of mean $`0<t\le T`$ we prove

~~~math
                     \mathsf H(N\mid Z)\ll nt/L^2.                   \tag{2}
~~~

The same conclusions hold up to any fixed multiple of the displayed cutoffs with corresponding implied constants.

The sample size in (1) exceeds the [earlier range](../2026-12-22/detecting-one-sparse-digit-by-a-low-rank-projection.md) by a factor of order $H^{-5/48}/L^4$. The main change is to use correlations with a whole group of candidate sites to measure the noise. For a fixed realization of the residual noise we can count all the possible locations of one additional occurrence. The [prime cycle consequence](#the-test-in-the-prime-cycle) still leaves uniform exponential growth open.

## A deterministic bound for a group of sites

Use [the contracting projection identities (3)](../2026-12-22/detecting-one-sparse-digit-by-a-low-rank-projection.md#a-projection-separating-large-coefficients). In a real Hilbert space let $`u_i=U(\alpha^i)`$ for the indicated additive map, $`v_i=\langle u_i,u_0\rangle`$, and $A$ the contraction there. With $a=1-e^{-2H}$,

~~~math
 \begin{gathered}
      \|u_0\|=1,\quad u_i=A^i u_0,\quad
                a\sum_{i\ge0}u_i u_i^*=I,
   \\ \|w\|^2-\|Aw\|^2=(e^{2H}-1)|\langle u_0,Aw\rangle|^2 .
 \end{gathered}                                                       \tag{3}
~~~

In particular $`\sum_i v_i^2=1/a`$. Fix $b=1/100$. For $`0<z\le1`$ let

~~~math
      J_z=\{i\ge1:v_i\ge b,\ z\le 1-v_i<2z\},\qquad
      D_z(w)^2=\frac{H}{z^2}\sum_{i\in J_z}
                       |\langle w,u_i-u_0\rangle|^2 .
~~~

We have $`H|J_z|\ll z`$ and $`\|u_i-u_0\|^2\le4z`$ on $`J_z`$. Indeed $`1-\|u_i\|^2\le1-v_i^2\le4z`$, and each of the indicated indices costs at least $(e^{2H}-1)b^2$ in the telescoping norm drop. The same argument gives $O(y/H)$ indices with $`v_i>1-y`$ for small $y$.

**Lemma.** Let $`S\subseteq J_z`$. Suppose for every $i,k\in S$ we have

~~~math
           |v_i-v_k|\le 2\tau,\qquad D_z(u_i-u_k)\le 2\tau .
~~~

Then

~~~math
             \boxed{\displaystyle H|S|\ll H+\tau+(z\tau)^{2/3}.}     \tag{4}
~~~

Write $`\Delta=H|S|`$ and assume $`|S|`$ exceeds a sufficiently large absolute constant. The kernel $`v_{|i-k|}`$ on the indices is a Gram matrix of unit vectors whose inner products with a fixed unit vector are $`v_i`$. Indeed use the iterates of $`(u_0,0,\ldots)`$ under the isometry

~~~math
        (w_0,w_1,\ldots)\mapsto
          (Aw_0,(I-A^*A)^{1/2}w_0,w_1,\ldots).
~~~

Consequently $`\sum_{i,k\in S} v_{|i-k|}\ge b^2|S|^2`$. There are $`\gg |S|^2`$ pairs $`i<k`$ with $`v_{k-i}\ge b^2/2`$.

For positive differences $h$ with $`v_h\ge b^2/2`$ order the nonzero quantities $`H|S\cap(S-h)|`$ in decreasing order $`r_1,r_2,\ldots`$. Denote the corresponding shifts by $`h_j`$. Then

~~~math
     r_j\le \Delta,\qquad \sum_j r_j\gg\Delta^2/H,\qquad
                     \max_j (Hj)^2 r_j\gg\Delta^3 .                  \tag{5}
~~~

For the last inequality call the maximum $M$. Summing $\min(\Delta,M/(Hj)^2)$ gives at most $2\sqrt{M\Delta}/H$ by integrating from zero.

Choose $j$ maximizing (5), and put $`r=r_j`$. Then $Hj\gg\Delta$ and $Hj\ll1$, the latter by $`\sum v_h^2=1/a`$. For nonempty $R\subseteq S$ let $`w_R`$ be the mean of its $`u_i`$ and $`w=w_S`$. Whenever $`H|R|,H|R'|\ge r`$,

~~~math
     |\langle w_R,w_{R'}\rangle-\|w\|^2|
                         \le 4\tau+4z\tau/\sqrt r.                  \tag{6}
~~~

In fact the scalar product of $`w_R-w`$ with $`u_0`$ is at most $2\tau$ in absolute value. Its scalar product with $`w_{R'}-u_0`$ is at most $2z\tau/\sqrt r$ by Cauchy–Schwarz and the seminorm hypothesis, which extends to differences of averages. Replace the second average by $w$ in the same way.

Suppose $\Delta$ exceeds a sufficiently large constant times $\tau+(z\tau)^{2/3}$. The right side of (6) is at most $\epsilon Hj$ for an arbitrarily small fixed $\epsilon>0$, by (5). In particular $`\|w_R-w\|^2\le3\epsilon Hj`$ for all these sets. For every one of the first $j$ shifts, $`A^{h_l}`$ takes the average on $`S\cap(S-h_l)`$ to the corresponding average on its translate. Both sets have scaled size at least $r$. Thus $`\langle u_0,A^{h_l} w\rangle\ge b-O(\sqrt\epsilon)`$.

Take the **largest numerical shift** $h$ among these $j$ and $R=S\cap(S-h)$. By contraction the same lower bound with a possibly larger error holds for $`\langle u_0,A^{h_l} w_R\rangle`$. Choose $\epsilon$ small so these values exceed $b/2$. Telescoping (3) up to $h$ gives

~~~math
       \|w_R\|^2-\|w_{R+h}\|^2
          \ge (e^{2H}-1)j b^2/4\gg Hj.
~~~

But (6) bounds the difference by $2\epsilon Hj$, a contradiction. This proves (4).

## One test on the observed sum

Take independent Poisson digits of mean $t\le C T$ for fixed $C$. In a suffix experiment put

~~~math
 \begin{gathered}
     Y=\sum_{i=1}^l N_i\alpha^i,\qquad
     W=U(Y)-\mathbb E U(Y),\qquad
     \lambda=t/H,\quad \eta=t/T,
              \\ y=H^{1/8},\qquad \tau=H^{7/16}.
 \end{gathered}
~~~

Write $\mu$ for the law of $Y$ and $`\mu_i`$ for its translate by $\alpha^i$, so $`\mu_0`$ is translation by one. We estimate the overlap of the two unnormalized laws $\mu$ and $`t\mu_0`$.

Given an observed value $q$, let $G$ be the test requiring that

~~~math
  V=U(q)-\mathbb E U(Y)-u_0,\qquad
     |\langle V,u_0\rangle|\le\tau,\qquad D_z(V)\le\tau
~~~

for all $z=2^k y\le1$, $k=0,1,\ldots$. Under $`\mu_0`$, $V=W$ has covariance bounded by $(t/a)I$ by (3). Thus

~~~math
       \mathbb E D_z(W)^2\ll\lambda,\qquad
       \mu_0(G^c)\ll L\lambda/\tau^2=\eta/L^3                     \tag{7}
~~~

by the two size bounds preceding (4), Chebyshev and the union bound, with an absolute implied constant also on the last expression.

For the other law first treat a word having an occurrence at any $i\ge1$ with $`v_i>1-y`$. Its subprobability is dominated by $`t\sum_i\mu_i`$ over those sites, since $`k\Pr(N_i=k)=t\Pr(N_i=k-1)`$. For each $i$ use [the bound (5) for overlap with any prescribed shift](../2026-12-22/detecting-one-sparse-digit-by-a-low-rank-projection.md#overlap-with-a-prescribed-shift), with nonzero shift $\alpha^i-1$. The proof of that estimate applies to every $`0<t\le1`$. It uses the entropy upper bound $O(nt\ln(\mathrm e/t))$ for Poisson counts on a double interval and a dissociated set of size $\gg nH$ independent of $t$. Thus it does not require the earlier cutoff for recovering a digit. Subadditivity of the minimum bounds the overlap of this part with $`t\mu_0`$, divided by $t$, by

~~~math
         O\left(\frac yH\lambda\ln(\mathrm e/t)\right)
                     \ll_C \sqrt\eta/L^3 .                          \tag{8}
~~~

Indeed $yT/H^2=L^{-4}$ and $`\sqrt\eta\,|\ln\eta|`$ is bounded for $\eta\le C$.

It remains to bound the mass under $\mu$ passing $G$ with no such occurrence. We may require at least one occurrence with $`v_i\ge b`$ at the cost of $O(t^3)$. Otherwise, to pass $G$ the centered sum of the terms with $`v_i<b`$ must exceed $1/2$. With $s=\ln(1/t)/(4b)$ its log exponential moment at $s$ is at most

~~~math
         \frac t{a b^2}(e^{sb}-1-sb)\ll t^{3/4}/H=o(1)
~~~

by (3) and monotonicity of $(e^v-1-v)/v^2$ on the real line. The exponential tail bound now suffices.

The remaining occurrence lies in some $`J_z`$. Weight by the number of such occurrences and remove one, using the Poisson identity again. The contribution for this $z$ is at most

~~~math
                 t\,\mathbb E\#\{i\in J_z:\ 1\le i\le l,
                                      \ Y+\alpha^i\text{ passes }G\}.
~~~

**Use the same residual sample $Y$ for every candidate.** For fixed $Y$, two passing indices satisfy both hypotheses of (4), by subtracting their tests. Moreover a nonempty set of passing indices requires $`\langle W,u_0\rangle\ge z-\tau\ge z/2`$. This has probability $O(\lambda/z^2)$. The contribution divided by $t$ is therefore at most

~~~math
           O\left(\frac{\lambda}{H z^2}
                        (H+\tau+(z\tau)^{2/3})\right).
~~~

Sum the decreasing geometric series over $z=2^k y$. Since $(y\tau)^{2/3}=H^{3/8}$, the result is $O(\eta/L^4)$. Together with (7) and (8) this proves

~~~math
                   \sum_q\min(\mu(q),t\mu_0(q))
                           \ll_C t\sqrt\eta/L^3.                     \tag{9}
~~~

Compare the two masses to estimate whether the first digit is positive, charging $O(t^2)$ for counts above one. The binary entropy of the error is $`O_C(t/L^2)`$ by (9). The remaining entropy of the first digit given positivity, weighted by the probability of positivity, is $O(t^2\ln(\mathrm e/t))$ by the geometric entropy bound on the excess above one. Thus $`\mathsf H(N_0\mid N_0+Y)\ll_C t/L^2`$. Condition successively on earlier digits and divide by the current power. The chain rule proves (2).

## Every position at fixed sample size

For the Poisson experiment write $`V_i(t)=\mathbb E\mathop{\mathrm{Var}}(N_i\mid Z)`$. The [two-layer inequality (2)](../2026-12-22/how-much-of-one-coordinate-can-zero-relations-capture.md#two-independent-poisson-layers) and (2) above give

~~~math
                 \sum_{i\lt n} V_i(t)\ll_C nt/L^2 .
~~~

On a list of length $3n$ each of the middle $n$ sites can play the role of any given site of the original list by translation. Given the larger sum, disclosing the extra digits can only decrease expected conditional variance. Summing over these translations gives

~~~math
                          \max_{i\lt n} V_i(t)\ll_C t/L^2.              \tag{10}
~~~

For $k$ fixed draws write $`V_{i,k}`$ for the corresponding expected conditional variance and $`E_k`$ for the conditional count vector entropy. Both are nondecreasing in $k$. Indeed given the longer sum, disclose the extra draws, subtract their contributions, and use translation invariance of variance and entropy in the count coordinates. Now put $t=4j/n$ and let $K$ be the total of the Poisson counts. Then $\Pr(K\ge j)$ is bounded below by an absolute constant. Further conditioning on $K$ in (2) and (10) gives

~~~math
       E_j\Pr(K\ge j)\le\mathbb E E_K\ll_C j/L^2,\qquad
       V_{i,j}\Pr(K\ge j)\le\mathbb E V_{i,K}\ll_C j/(nL^2) .
~~~

The expected squared difference of two independent conditional copies of the digit is $`2V_{i,j}`$. An integer difference has magnitude at most its square. This proves (1).

## The test in the prime cycle

For an $n$-bit prime $p$ and $x$ of order at least $n$, use the same fixed-count experiment on the first $n$ powers in the prime field. Write $`s=n^{-1}\ln|\Sigma|`$ for the log count per site of ordinary binary sums. Put

~~~math
       B=\ln(\mathrm e/s),\qquad
       j=\min\{n,\lceil Cn s^{15/8}/B^4\rceil\}.
~~~

Uniform exponential growth is equivalent to the existence of absolute constants $c,C>0$ with

~~~math
                            \boxed{R_j\ge c/B}                       \tag{11}
~~~

at every sufficiently large eligible input. Even the maximum over sites of the normalized squared difference in (1) can replace $`R_j`$ here.

Indeed if $s$ is bounded below choose $C$ making $j=n$. At $n$ draws, the entropy of the count vector given the sum is at least $n\ln n-\ln(n!)-\ln p\ge(1-\ln2-o(1))n$. Since the second count vector is conditionally independent, this entropy is at most $\mathsf H(N-N')$. If $`m=2R_n`$, the latter is at most

~~~math
       n\big((1+m)\ln(1+m)-m\ln m+m\ln2\big)
~~~

by applying the geometric entropy bound to the magnitudes and charging a sign bit for each nonzero difference. This forces $`R_n`$ bounded away from zero.

If growth fails, take [the long reductions](../2026-12-22/what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs) with $s\sim H$, $H\to0$, $nH^2\to\infty$ and $d\ln(6n)=o(nH)$ for degree $d$. All equalities between the count vectors agree at the unit and its reduction. Indeed a nonzero difference evaluated at the unit has nonzero integral norm of magnitude at most $`e^{nH}(2n)^d<p`$, so cannot vanish after reduction. Here $`j\ll_C nT`$ since $nT\to\infty$. Estimate (1) gives $`O_C(B^{-2})`$ for both tests, contradicting (11).

We have not proved (11). The counting argument for $j=n$ does not give the required loss at the smaller sample size.
