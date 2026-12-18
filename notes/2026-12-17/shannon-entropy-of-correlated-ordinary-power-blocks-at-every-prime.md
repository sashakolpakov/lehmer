# Shannon entropy of correlated ordinary power blocks at every prime

Let $`p`$ be prime, $`m\le\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`m`$. Write $`S`$ for the subset sums of $`1,x,\ldots,x^{m-1}`$, $`Y=|S|`$, and $`g=(\ln Y)/m`$. Fix $`0<\theta<(9/4)^{1/3}/3`$ and set

~~~math
                 a=\frac{\exp(\theta g^{-1/3}\ln(1/g))}{\ln Y}.
~~~

Suppose $`m\to\infty`$ and $`g\to0`$. At every sufficiently late term let $`U,V`$ have **any joint law** supported on the product of two affine copies of $`S`$ with nonzero scales. With $`\bar H=(H(U)+H(V))/2`$, Shannon entropy in nats and $`I(U;V)`$ the mutual information, for every $`\lambda\ne0`$,

~~~math
 H(U+\lambda V)+2I(U;V)
       \ \ge\ \bar H+a\bar H-O(\ln(2+a\bar H)).                         \tag{1}
~~~

The absolute implicit constant is uniform over all laws, scales and offsets. For example, if $`\bar H\ge\eta\ln Y`$, bounded mutual information and bounded entropy gain over $`\bar H`$ imply a positive local growth rate for each fixed $`\eta>0`$. Marginal probabilities can vary arbitrarily across endpoints. Two adjacent blocks use $`\lambda=x^m`$. Interlaced residue classes of positions use this result with local multiplier $`x^k`$ when that multiplier has order at least the local width. At the original width $`n=\lceil\log_2 p\rceil`$ and order at least $`n`$, this holds for length $`\lfloor n/k\rfloor`$ since $`\mathop{\mathrm{ord}}(x^k)\ge n/k`$.

## From set energies to a strong norm inequality

Use normalized counting on the dual group for Fourier norms, counting measure on the original group, and the unnormalized Fourier transform. The known all-prime hereditary energy estimate gives, for every nonempty $`E\subseteq S`$, including a singleton directly,

~~~math
                    \|\widehat{\mathbf1_E}\|_4^4
                      \le e |E|^{3-a}.                                   \tag{2}
~~~

Using the same estimate with slightly larger $`\theta`$ at $`E=S`$ gives $`a=o(1)`$. Equation (2) survives every invertible affine map. [Hereditary estimate at all shorter widths, equation (1)](weighted-fourier-flattening-at-every-shorter-width-in-a-prime-cycle.md#the-hereditary-estimate-at-moving-widths)

For $`0<\delta\le1/2`$ put $`1/q=(3-(1-\delta)a)/4`$. We prove a strong bound, uniform at small $`a`$, for every function supported on one of these affine copies:

~~~math
                      \|\widehat f\|_4\le C\delta^{-1}\|f\|_q .         \tag{3}
~~~

For four sets of sizes $`N_i`$ the number of additive quadruples $`z_1+z_2=z_3+z_4`$ is at most $`e\prod_i N_i^{(3-a)/4}`$ by (2) and Fourier Hölder. It is also at most $`\prod_i N_i/\max_i N_i`$, since fixing any three variables determines the fourth. Taking the geometric average with respective weights $`1-\delta,\delta`$ gives the bound

~~~math
        e\prod_i N_i^{1/q}
             \prod_i(N_i/\max_j N_j)^{\delta/4}.                        \tag{4}
~~~

For clarity, decompose $`|f|`$ in decreasing order of its values. Put the first rank into a singleton and use successive rank blocks $`[2^j,2^{j+1})`$, $`j\ge1`$, through the last nonzero rank. Majorize the block of index $`j`$ by its largest value times the indicator of a set of size $`2^j`$ containing the block. Such a set exists in the affine copy, since the block starts at that rank. Denote its coefficient by $`c_j`$ (and use $`j=0`$ for the first rank). Then

~~~math
                \sum_j (2^{j/q}c_j)^q\le 3\|f\|_q^q
~~~

by charging $`2^jc_j^q`$ to the preceding full block, with a factor of two. In counting quadruples we may use these positive majorants even for complex $`f`$ by the triangle inequality. Put $`b_j=2^{j/q}c_j`$. Applying (4) to four blocks gives the product of their four $`b_j`$ times $`e\,2^{-\delta\sum_i (J-j_i)/4}`$ with $`J=\max_i j_i`$. For fixed offsets $`J-j_i`$ the sum of the products over $`J`$ is at most $`\|b\|_4^4`$ by Hölder, hence at most $`\|b\|_q^4`$ since $`q\le4`$. At least one offset is zero, so the sum over offsets is $`O(\delta^{-3})`$. Taking fourth roots proves (3).

## Charging dependence in the two blocks

Fourier Hölder and (3) give $`\|f_1*f_2\|_2\le C^2\delta^{-2}\|f_1\|_q\|f_2\|_q`$ for supported functions. Write $`W=U+\lambda V`$, absorbing the scale in $`V`$. Use the functions $`f_1(u)=\Pr(U=u)^{1/q}`$, $`f_2(v)=\Pr(V=v)^{1/q}`$ and $`h(w)=\Pr(W=w)^{1/2}`$. They have respective norms one in $`\ell^q,\ell^q,\ell^2`$. The previous convolution inequality bounds $`\sum_{u,v}f_1(u)f_2(v)h(u+v)`$ by $`C^2\delta^{-2}`$. Jensen's inequality for the log of the summand divided by the joint probability, averaged on its positive support, yields

~~~math
       H(U,V)-q^{-1}(H(U)+H(V))-\tfrac12 H(W)
                          \le 2\ln(C/\delta).
~~~

Since $`H(U,V)=H(U)+H(V)-I(U;V)`$, this gives (1) with surplus $`(1-\delta)a\bar H-4\ln(C/\delta)`$. Take $`\delta=\min(1/2,(1+a\bar H)^{-1})`$.

For independent fair words on the two consecutive blocks let $`h_j`$ denote their unconditioned endpoint entropy at width $`j`$. This gives $`h_{2m}-h_m\ge a h_m-O(\ln(2+a h_m))`$ at every eligible local width. In particular, for every fixed $`\theta'<\theta`$, $`\theta'>0`$, the increment is at least $`\exp(\theta' g^{-1/3}\ln(1/g))`$ eventually. Indeed the binary-plane estimate gives $`h_m\gg\ln Y/\ln(2/g)`$ by comparing with the largest atom. [Fair-word atom bound](weighted-fourier-flattening-at-every-shorter-width-in-a-prime-cycle.md#fair-consecutive-blocks-and-near-maximal-phases)

Equation (1) gives an obstruction to small ordinary growth that uses the two marginal entropies and the actual dependence of a chosen pair of blocks. A uniform positive growth rate for all multipliers remains open.
