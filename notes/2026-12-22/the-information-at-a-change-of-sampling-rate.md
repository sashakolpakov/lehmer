# The information at a change of sampling rate

Fix a bit at a boundary between two consecutive lists of powers. On each side take a uniformly random set of a prescribed size, independently on the two sides. Give every selected position a fair independent binary digit. The fixed bit, also fair and independent, is always included. Observe the two sets and the total sum.

The uncertainty of the fixed bit can be evaluated from counts alone. For a fixed mask write $c(z)$ for the number of binary sums $z$ **excluding** the fixed bit, whose label is $y$. For each $z$ weight the binary entropy of $c(z)/(c(z)+c(z-y))$ by $`(c(z)+c(z-y))/\sum_w2c(w)`$. Ignore zero weights and sum. Denote the mean over masks by $U$. All entropies are in bits.

## An experiment with one fixed total number of sites

If uniform exponential growth fails, there are $n$-bit primes $p$, multipliers $x$ of order greater than $p^{1/3}$, and integers $M\to\infty$ with $M=o(n)$ for which the following happens. Take two adjacent lists of length $N=\lfloor(n-1)/2\rfloor$ on either side of the fixed bit in the first $2N+1$ powers. Choose exactly $2M$ other positions, prescribing $k$ of them to be on the left. Write $`U_k`$ for the uncertainty above.

For every fixed $`0<\eta<1`$ we have

~~~math
      \boxed{\displaystyle
        \max_{\substack{0\le k\le 2M\\ |k-M|\ge\eta M}}
                   |U_k-1/2|\longrightarrow0.}                     \tag{1}
~~~

In particular the same limit holds with all the sites on one side and with a three-to-one split. At exact balance the argument does not prescribe the answer. Under uniform growth $`U_k=o(1)`$ uniformly over all splits whenever $M=o(n)$.

Here is a second experiment on the **same** inputs. First take $M$ random sites on the right. Then add one random unused site on each side at every step. Write $`H_i`$ for the uncertainty at step $i$, computed with the actual mask held fixed. With $v$ uniform in $(0,1)$ independently, let $T$ be the first step $0\le i\le M$ with $`H_i\ge v`$, setting $T=M+1$ if none. Under failure we have

~~~math
            \boxed{\displaystyle
                T/M\ \Longrightarrow\ \mathrm{Unif}[0,1].}           \tag{2}
~~~

This law concerns a random level on the uncertainty, not the first exact collision of any two subsets.

## Recovering the two sides from uniform sampling

Let $`G_s(r)`$ be the mean entropy of the sum on $s$ consecutive sites, conditional on the independent mask with retention probability $r$ throughout. For any orbit under an automorphism, let $`I_{l,b}(u,w)`$ be the information in bits about a forced bit with $l$ noise sites on the left at rate $u$ and $b$ on the right at rate $w$. It is one minus its conditional entropy. Moving the change of rate across an entire list gives, for $u\ne w$,

~~~math
        A_s=\frac{G_s(w)-G_s(u)}{s(w-u)}
              =\frac1s\sum_{i=0}^{s-1} I_{i,s-1-i}(u,w).             \tag{3}
~~~

Indeed switch sites from $u$ to $w$ starting at the right. Each change costs $w-u$ times the forced information at that site by the chain rule. This complements the [endpoint identity (2)](the-exact-count-on-one-side-of-a-forced-bit.md#sliding-the-point-where-the-rate-changes).

Adding noise on either side decreases information. Translation of the list is invertible. Consequently for $s\le1+\min(l,b)$ and $L>l+b$,

~~~math
      \frac{L A_L-l-b}{L-l-b}
                      \le I_{l,b}(u,w)\le A_s .                     \tag{4}
~~~

Every term of the short average bounds the target from above. In the long average all but $l+b$ terms are bounded above by the target, and the rest by one. These finite inequalities recover a point value from two averages.

## The limit for two prescribed counts

Use a nontorsion unit $\beta$ with degree $d$, natural log measure $H\to0$ and $d\ln(6n)=o(nH)$. Write $h=H/\ln2$. Take $l,b$ both comparable to $n$, with $l+b+1\le n$. The [sharp entropy estimate on a random mask](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) gives for each fixed $z\ge0$ and $s$ comparable to $n$,

~~~math
                 G_s(zh)=sh\min(z,1)+o(sh).                         \tag{5}
~~~

Indeed condition on the mask size, which for $z>0$ is $(z+o(1))sh$ in probability. Entropy is at least minus the log largest mass. For the upper bounds use the number of selected sites and the log full support, at most $sh+O(d\ln(6s))$ bits by [packing the conjugate coordinates](two-adjacent-powers-at-the-critical-sample-size.md#how-the-finite-experiment-recovers-the-limit). At rate zero both sides vanish.

Take $u=\alpha h,\ w=\gamma h$ with fixed $\alpha,\gamma\ge0$, $\alpha\ne\gamma$. In (4) take $s=1+\min(l,b)$ and $L=\lceil C n\rceil$. By (5) both averages have the same limit for every fixed $C>1$. Send $C$ to infinity. For independent uniform masks with **fixed** counts $`k_L,k_R`$ satisfying

~~~math
                 k_L/(lh)\to\alpha,\qquad k_R/(bh)\to\gamma,
~~~

we obtain the uncertainty

~~~math
   \boxed{\displaystyle U\longrightarrow
         1-\frac{\min(\gamma,1)-\min(\alpha,1)}{\gamma-\alpha}.}      \tag{6}
~~~

To pass from independent retention to fixed counts, use a random ordering on each side and sandwich the two counts between binomial counts at rates obtained by increasing and decreasing the parameters by a small fixed amount, clipping below at zero. The comparison holds with probability tending to one because $lh,bh\to\infty$. Conditional entropy increases as either list grows. Let the perturbations decrease to zero. The same proof sandwiches equal parameters strictly below or above one by unequal nearby pairs. Thus the extended limit is zero below one on the diagonal and one above it. This proves convergence uniformly over compact sets of normalized counts avoiding $(1,1)$, by subsequences and continuity.

Under failure of uniform growth the [choice of units and reducing primes](a-two-radius-test-at-an-arbitrarily-slowly-growing-position.md#moving-the-test-towards-the-start) gives these hypotheses, with order greater than $p^{1/3}$. All binary equalities on the first $n$ sites transfer exactly to the prime. Indeed a nonzero binary difference at the unit has log absolute norm at most $nH+d\ln(2n)=o(n)$. The longer lists in (4) are needed only at the unit.

Put $M$ equal to the nearest integer to $Nh$. In (1) the limiting parameters satisfy $\alpha+\gamma=2$ and are separated. Equation (6) gives $1/2$. In (2) at $i=\lfloor zM\rfloor$, $0\le z\le1$, the two parameters are $z,1+z$. Thus $`\mathbb E H_i\to z`$. Monotonicity gives $`\Pr(T\le i)=\mathbb E H_i`$, proving (2).

For comparison, under uniform growth the [early overlap bound](decoding-the-first-error-at-a-fixed-position.md#why-the-uniform-version-would-suffice) gives $O(q)$ mean overlap for any prescribed nonzero translation when all $n$ sites are included at rate $q$. Choose $q\to0$ with $nq\gg M+1$ and $nq/(M+1)\to\infty$. The random mask then dominates both prescribed counts in the two experiments with probability tending to one by the ordering coupling. The mean overlap tends to zero, so the conditional entropy does too by concavity of binary entropy applied to the posterior error. This proves the claimed contrast and gives $\Pr(T=M+1)\to1$ in that case.

## A sharpness consequence

Fix $\gamma>1$. On the same sequences put the right rate at $\gamma h$ and take $`0\le\alpha<1`$ on the left in units of $h$. The endpoint uncertainty at homogeneous rate $\gamma h$ tends to $1-1/\gamma$ by (6) with the opposite side at rate zero. The interior uncertainty tends to $(\gamma-1)/(\gamma-\alpha)$. Thus the upper bound $e/(1-\alpha/\gamma)$ from the moving boundary identity would be asymptotically attained for **every** such pair simultaneously on compact subranges.

In particular it would suffice to rule out (1) at one split chosen from the separated range on each input, or to prove a uniform discrepancy from the distribution function in (2) for all sufficiently sparse inputs. The fixed-count formulas leave both of these strict bounds open.
