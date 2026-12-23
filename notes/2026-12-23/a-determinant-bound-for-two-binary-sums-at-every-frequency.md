# A determinant bound for two binary sums at every frequency

## An inequality at every prime

Let $`a_1,\ldots,a_r`$ and $`b_1,\ldots,b_s`$ be any two lists in $`\mathbb F_p`$ for a prime $p$. Use independent fair bits in

~~~math
                   U=\sum_i a_i\epsilon_i,\qquad
                   V=\sum_j b_j\epsilon_j' .
~~~

For any random variable $Y$ of finite support write $D(Y)=-\ln\Pr(Y=\widetilde Y)$ with $\widetilde Y$ an independent copy. Fix any nonzero $`\xi\in\mathbb F_p`$. Let $M$ be **any real matrix** with

~~~math
                     M_{ij}\equiv\xi a_i b_j/p\pmod1 .
~~~

The right side uses arbitrary integer representatives. Write $`\sigma_i`$ for the singular values of $M$.

**Theorem.** There is an absolute constant $C$ such that

~~~math
 \boxed{\begin{aligned}
       D(U)+D(V)-\ln p
           &\le \tfrac12\ln\det(I+CMM^{\mathsf T})
           \\ &=\tfrac12\sum_i\ln(1+C\sigma_i^2)
                       \le (C/2)\sum_{i,j} M_{ij}^2 .
 \end{aligned}}                                                         \tag{1}
~~~

For example if all entries have modulus at most $1/2$ and the real rank is $d>0$, then

~~~math
              D(U)+D(V)-\ln p\le \tfrac d2\ln(1+Crs/(4d)).
~~~

This follows by concavity. More generally, a large left side forces a lower bound on the contribution of the singular values remaining after subtracting any specified initial terms. The inequality keeps the leading coefficient $1/2$ on the log determinant. The constant inside the determinant is absolute.

For finite sets $J,K$ of nonnegative positions with $J+K\subseteq I$, use the powers of $`x\in\mathbb F_p^\times`$ on $J,K$ as the respective lists. Let $`d_*`$ be the largest number of pairs representing a position in $J+K$. Using the least absolute representatives gives, at **every** nonzero frequency,

~~~math
        \boxed{\displaystyle
         \sum_{i\in I}\|\xi x^i/p\|^2
              \ge \frac{2}{C d_*}\big(D(U)+D(V)-\ln p\big).}          \tag{2}
~~~

No order, lifting or growth hypothesis enters (1)–(2). Here $`\|\cdot\|`$ denotes distance to the nearest integer.

## Fourier reduction

For the law of $U$ write $`\phi_U(t)=\mathbb E\exp(2\pi\mathrm i tU/p)`$. The law of $V-\widetilde V$ has largest atom $e^{-D(V)}$ by Cauchy–Schwarz. Orthogonality and invertibility of $\xi$ give

~~~math
   \mathbb E|\phi_U(\xi(V-\widetilde V))|^2
       \le e^{-D(V)}\sum_{t\in\mathbb F_p}|\phi_U(t)|^2
       = p\exp(-D(U)-D(V)).
~~~

On the other hand let $B$ be the vector of the $s$ bits for $V$ and put $X=M(B-\tfrac12\mathbf 1)$. By independence of the bits for $U$ the left side is exactly

~~~math
                  \mathbb E\prod_{i=1}^r
                           \cos^2(\pi(X_i-\widetilde X_i)).            \tag{3}
~~~

We lower bound (3) for every real matrix, regardless of its residues.

## Recording a vector at two resolutions

Split $X=Y+Z$ into its orthogonal projections onto the left singular directions with singular values at least one, and the remaining directions. Let $W$ be the space of the former, $d=\dim W$, and $`v=\sum_{\sigma_i<1}\sigma_i^2`$. We construct a discrete label $L$ for $X$ with

~~~math
 \begin{gathered}
       \mathrm H(L)\le \sum_{\sigma_i\ge1}\ln\sigma_i+O(d+v),
       \\ L=\widetilde L\quad\Longrightarrow\quad
       \|X-\widetilde X\|_\infty\le1/4,\qquad
       \|Y-\widetilde Y\|_2^2\le d .
 \end{gathered}                                                        \tag{4}
~~~

First record $Y$ rounded to the nearest integer in each of the $d$ orthonormal singular directions. A coordinate has variance $`\sigma_i^2/4`$. The entropy after rounding is at most $`\ln\sigma_i+O(1)`$ for $`\sigma_i\ge1`$. Indeed compare the rounded law to integer probabilities proportional to $`\exp(-j^2/\sigma_i^2)`$ using nonnegativity of relative entropy. Their normalizing sum is $`O(\sigma_i)`$ and the rounded second moment is $`O(\sigma_i^2)`$.

Within any one rounded cell we can subdivide into at most $\exp(O(d))$ pieces of ambient maximum-norm diameter at most $1/8$. Here are details to avoid a factor depending on the number $r$ of original coordinates. The cell lies in a translate in $W$ of the Euclidean ball of radius $\sqrt d$. In $W$ the set

~~~math
        Q=\{y:\|y\|_\infty\le 1/32,\quad \|y\|_2\le\sqrt d\}
~~~

has volume at least $\exp(-O(d))$. For $d=0$ use one piece. Otherwise take an isotropic standard Gaussian on $W$ and constrain the ambient coordinates to $[-1/32,1/32]$ and the $d$ orthonormal coordinates to $[-1,1]$. The [Gaussian strip inequality](../2026-12-22/a-support-lower-bound-at-the-minimum.md#two-scales-of-random-means) bounds the probability below by the product of the individual probabilities. An ambient coordinate has variance $`w_i\in[0,1]`$ with $`\sum w_i=d`$. The negative log of its strip probability is $`O(w_i)`$, by the Gaussian tail at small $`w_i`$ and continuity elsewhere. The Gaussian density bound gives the volume claim. A maximal disjoint packing by translates of $Q$ centered in the cell has size at most $\exp(O(d))$, since the doubled radius ball has volume $\exp(O(d))$ by the Euclidean ball formula. Use disjoint interiors and assign each point to a covering translate of $2Q$. This proves the subdivision claim, and the initial rounded cell gives the Euclidean bound in (4).

For $Z$ record each ambient coordinate rounded to the nearest multiple of $1/8$. Write $`w_i'`$ for the squared length of row $i$ of the matrix giving $Z$ from the centered bits. These lengths sum to $v$, and $`w_i'\le1`$. The coordinate has tail at most $`2\exp(-2t^2/w_i')`$ beyond absolute value $t$, by the product bound $\cosh u\le e^{u^2/2}$ for the moment generating function. For $`w_i'>0`$ the entropy of $`J_i=\mathrm{round}(8Z_i)`$ is $`O(w_i')`$. Indeed $`\Pr(|J_i|\ge j)\le2\exp(-c j^2/w_i')`$ for integers $j\ge1$. Comparing to the discrete probabilities proportional to $`\exp(-c j^2/(2w_i'))`$ bounds the entropy by

~~~math
            O\left(e^{-c' /w_i'}+
                      (w_i')^{-1}e^{-c'/w_i'}\right)=O(w_i')
~~~

for some absolute $c'>0$. A zero row costs nothing. Summing coordinate entropies and combining with the two labels for $Y$ proves (4).

## Returning to the determinant

For $`|t|\le1/4`$ one has $`\cos^2(\pi t)\ge\exp(-C_1 t^2)`$ with an absolute $`C_1`$. Keep only equal labels in (3). For a label $a$ of positive probability $`p_a`$ put $`v_a=\mathbb E(\|Z\|_2^2\mid L=a)`$. Conditional on both labels being $a$, the expected squared distance of the two vectors is at most $`d+4v_a`$ by orthogonality and (4). Jensen's inequality twice gives

~~~math
 \begin{aligned}
       \mathbb E\prod_i\cos^2(\pi(X_i-\widetilde X_i))
           &\ge \sum_a p_a^2\exp(-C_1(d+4v_a))
           \\ &\ge \exp\left(-\mathrm H(L)-C_1(d+v)\right),
 \end{aligned}
~~~

since $`\sum p_a v_a=v/4`$. Thus the negative log of (3) is at most

~~~math
                    \sum_{\sigma_i\ge1}\ln\sigma_i+C_2(d+v).
~~~

For sufficiently large absolute $C$ this is bounded by $`\frac12\sum_i\ln(1+C\sigma_i^2)`$. On $[0,1]$ use $\ln(1+Ct)\ge t\ln(1+C)$ at $`t=\sigma_i^2`$, and for $`\sigma_i\ge1`$ use $`\ln(1+C\sigma_i^2)\ge\ln C+2\ln\sigma_i`$. The Fourier upper bound proves (1).

## A consequence for binary coverage

In the [periodic covering theorem](covering-the-prime-cycle-on-a-periodic-set-of-positions.md#exact-coverage-after-the-entropy-transition) take $k=\lceil(1+\epsilon)T\rceil$ for fixed $`0<\epsilon<1`$. Let $`I_k`$ consist of $k$ blocks of $l$ positions spaced by $h$, and let $P=\ln p$. Under the failure hypothesis there, (2) gives

~~~math
          \boxed{\displaystyle
             \min_{\xi\ne0}\sum_{i\in I_k}\|\xi x^i/p\|^2
                        \gg_\epsilon P/(kl).}                        \tag{5}
~~~

Indeed use the [two smaller sets of positions](covering-the-prime-cycle-on-a-periodic-set-of-positions.md#splitting-both-the-number-and-the-length-of-the-blocks) with $\delta=\epsilon/16$. The [transition estimate (1)](abel-means-and-one-step-gains-of-periodic-subset-sums.md#a-transition-at-the-size-of-the-prime-cycle) gives the same bounds for collision counts as for log support there. Hence $`D(U)+D(V)-P\gg_\epsilon P`$ and $`d_*\le kl`$.

For binary coverage take $s$ successive translates of this mask by $0,kh,\ldots,(s-1)kh$, with fresh fair bits. These are exactly the positions $`I_{sk}`$. At every nonzero frequency the characteristic function of the sum has modulus at most $`\exp(-c_\epsilon s P/(kl))`$ by (5) applied at the successive nonzero frequencies, since $`|\cos(\pi t)|\le\exp(-2\|t\|^2)`$. Thus $`s\gg_\epsilon kl`$ with sufficiently large implied constant suffices for coverage by Fourier inversion.

In fact $s=o(kl)$ windows suffice. The squared Fourier moduli for one window sum to $`p\exp(-D(Z_k))=\exp(o(P))`$ by the transition estimate. The product of the first two windows therefore has sum of absolute Fourier coefficients at most $\exp(o(P))$ by Cauchy–Schwarz, since shifting permutes the frequencies. Taking

~~~math
       s=3+\left\lceil\frac{kl}{c_\epsilon P}(P-D(Z_k)+1)\right\rceil
~~~

makes the sum of the nonzero moduli strictly smaller than one. Fourier inversion gives positive probability at every residue, proving exact coverage with binary digits on this longer mask. The same argument with no shifts gives coverage on the original mask with $s$ copies. A sharper bound on the number of copies follows from [concentration for the product construction](covering-the-prime-cycle-on-a-periodic-set-of-positions.md#smaller-digits-from-fair-bits).
