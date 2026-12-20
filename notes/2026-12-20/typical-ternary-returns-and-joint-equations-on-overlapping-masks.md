# Typical ternary returns and joint equations on overlapping masks

For a set $A$ of positions, write $D(A)$ for the probability of reading zero with independent uniform digits in $`\{-1,0,1\}`$ at the powers on $A$. Thus $3^{|A|}D(A)$ counts signed returns including the empty word. The [fixed-size Tauberian estimate](tauberian-inversion-for-ternary-returns-at-one-fixed-sampling-fraction.md#the-deficit-beyond-the-transition) concerns the average over $A$. Here is a bound for individual masks and all their enlargements.

Use either of the [two long-width settings](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement).

* Take nontorsion algebraic units $\beta$ with $H=\ln M(\beta)\to0$, degree $d$, widths $n$ with $d\ln(3n)=o(nH)$, and $M=nH$. Use $g_i=\beta^i$.
* Take the selected prime inputs under failure of uniform growth. Use $g_i=x^i$ at the selected multiplier and $M$ the natural log of the full binary support. The lifting unit there has $nH\sim M$ and $d\ln(3n)=o(M)$.

In both cases $M\to\infty$ and $M=o(n)$.

**Theorem.** Let $J$ be a uniform subset of $[0,n)$ of size $\lfloor M/\ln(3/2)\rfloor$. In probability,

~~~math
       \boxed{\displaystyle
        \max_{J\subseteq A\subseteq[0,n)}
                      |\ln D(A)+M|=o(M).}                            \tag{1}
~~~

In particular this holds for a typical half of the positions. It holds simultaneously for all prefixes of one random ordering of length at least $M/\ln(3/2)$, even for all sizes much larger than $M$. One may choose after seeing $J$ an arbitrary integer multiplier of absolute value between one and a fixed $B$ separately at each retained position. One may also replace each digit law by any symmetric law on $`\{-1,0,1\}`$ with probability of zero in $[1/3,2/3]$, independently over sites. The estimate remains uniform over all choices.

We prove a joint version below. The key inequality applies to arbitrary partitions of the binary cube. It compares a collision at negative correlation with one at positive correlation.

## A finite comparison for any partition

Let $f$ take $S$ distinct values on $`\{-1,1\}^N`$. For a vector $\rho\in[-1,1]^N$ let $X,Y$ be two fair sign vectors with independent coordinate pairs and $\mathbb E X_iY_i=\rho_i$. Write

~~~math
                 A_f(\rho)=\Pr(f(X)=f(Y)).
~~~

For $0\le t_i\le1$ and $|\rho_i|\le r t_i$ with $0\le r<1$,

~~~math
    \boxed{\displaystyle
       (S A_f(t))^{-2r/(1-r)}
                      \le S A_f(\rho)\le S A_f(t) .}                 \tag{2}
~~~

For instance take every $t_i=t$ and $\rho_i=-s$ with $0<s<t\le1$. The exponent on the left is then $-2s/(t-s)$. At $s=1/3$, differences of the associated binary bits are uniform ternary digits. At $t_i=t$, the same differences have probability $(1+t)/2$ of zero, giving the ordinary collision experiment for two independent bits with common bias $(1-\sqrt t)/2$.

Here is a proof including the needed form of reverse hypercontractivity. Write $T_\rho h(X)=\mathbb E[h(Y)\mid X]$ and take norms with fair cube probability. For $p=1-r$ and nonnegative functions $h,g$,

~~~math
   \mathbb E h(X)g(Y)\ge\|h\|_p\|g\|_p
                               \qquad(|\rho_i|\le r).                 \tag{3}
~~~

For a single coordinate normalize the two means to one, with the zero case immediate. The functions then have values $1\pm x$ and $1\pm y$. The left hand side is at least $1-r|xy|\ge\sqrt{(1-rx^2)(1-ry^2)}$. To bound the right hand side it suffices to show

~~~math
          \frac{(1+x)^p+(1-x)^p}{2}\le (1-(1-p)x^2)^{p/2}.
~~~

This is immediate for $p=1$. For $0<p<1$ expand in $x^2$. The coefficients after the constant are negative on both sides, with equal first coefficient. At degree $j\ge1$ the ratios of the next absolute coefficient to the current one are respectively

~~~math
     \frac{2j-p}{2j+2}\frac{2j+1-p}{2j+1},
                      \qquad \frac{2j-p}{2j+2}(1-p).
~~~

The former is larger. This proves the inequality for $|x|<1$ and continuity includes the endpoints. Apply the one-coordinate bound conditionally and iterate on the remaining coordinates with the conditional $p$-norms as functions, proving (3).

Let $h_y$ be the indicator of a fiber of $f$ and put $g_y=T_{\sqrt t}h_y$, with coordinatewise square roots. Noise operators are self-adjoint and compose by multiplying their correlation parameters. Indeed each product of coordinate signs is an eigenfunction with eigenvalue the product of the corresponding parameters. Thus for $\eta_i=\rho_i/t_i$ when $t_i>0$ and zero otherwise,

~~~math
     A_f(\rho)=\sum_y\langle g_y,T_\eta g_y\rangle
           \ge\sum_y\|g_y\|_p^2,\qquad
     A_f(t)=\sum_y\|g_y\|_2^2 .
~~~

Contraction in the two-norm gives the upper bound in (2). Hölder interpolation at $\theta=p/(2-p)$ and then Hölder over the fibers give

~~~math
   S^{-1}\le\sum_y\|g_y\|_1^2
     \le\left(\sum_y\|g_y\|_p^2\right)^\theta
             \left(\sum_y\|g_y\|_2^2\right)^{1-\theta}.
~~~

The first inequality uses $\sum_y g_y=1$. Rearranging proves (2).

## A finite bound for a uniform fraction

Take any $m$ elements of an abelian group. Let $S$ count all their binary sums and $S_A$ count the binary sums on $A$. The following estimates have no asymptotic hypotheses. For every $A$ and every uniform $k$-set $A_k$,

~~~math
       S_A^{-2}\le D(A)\le S_A^{-1/192},\qquad
       S^{-2}\le\mathbb E D(A_k)\le S^{-c k/m},
              \quad c=\frac{1-2^{-1/192}}{\ln 2}.
~~~

For the first lower bound use (2) at $t=1$, $\rho=-1/3$, so $A_f(t)=1$ for the map to the binary readings on $A$. For the upper bound, at $|\rho_i|\le1/3$ we have $`\mathbb E h(X)g(Y)\le\|h\|_{4/3}\|g\|_{4/3}`$ for nonnegative functions. Indeed the single-coordinate calculation now uses $1+|xy|/3\le\sqrt{(1+x^2/3)(1+y^2/3)}$. For $p=4/3$ the mean of $(1\pm x)^p$ is at least $1+p(p-1)x^2/2\ge(1+x^2/3)^{p/2}$ by the nonnegative even coefficients and concavity. Iterate conditionally as in (3). Applying the upper bound to the fiber indicators gives $D(A)\le\sum_y w_y^{3/2}\le\sqrt{\max_y w_y}$ for their masses $w_y$. Use the [largest binary atom bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) to obtain $\max_y w_y\le S_A^{-1/96}$.

For the average choose one binary representative per full reading and draw uniformly from these representatives. Let $u_i$ be the entropy of bit $i$ conditional on all preceding bits in a fixed order. Thus $0\le u_i\le\ln2$ and $\sum u_i=\ln S$. To ensure $\ln S_A\ge\sum_{i\in A}u_i$, choose the lexicographically first representatives. Each restriction is then lexicographically first for its partial reading, by replacement. Its entropy is at most $\ln S_A$ and at least the indicated sum by conditioning. The elementary symmetric mean inequality therefore gives

~~~math
     \mathbb E D(A_k)\le
       \left(\frac1m\sum_i e^{-u_i/192}\right)^k
                 \le(1-c\ln S/m)^k\le S^{-c k/m},
~~~

using the chord of the exponential on $[0,\ln2]$. The lower bound follows from $S_A\le S$. Thus the half-mask log probability is always comparable to the full log support, even when the latter is small.

## Several equations with shared digits

Fix $0<s<1$, let $L_s=\ln(2/(1+s))$, and put $k_0=\lfloor M/L_s\rfloor$. Let $h\ge1$ be an integer, possibly growing, with $h k_0\le n$. Sample disjoint sets $J_1,\ldots,J_h$ of size $k_0$ uniformly, for instance by splitting the first $hk_0$ terms of a uniform ordering. Use all positions $0\le i<n$ and any integer matrix $(a_{ji})$ with $|a_{ji}|\le B$ satisfying just

~~~math
            i\in J_j\quad\Longrightarrow\quad
           a_{ji}\ne0,\qquad a_{\ell i}=0\quad(1\le\ell\lt j).
~~~

Thus equation $j$ has $k_0$ designated positions unused in all earlier equations. Its other positions can overlap earlier ones. The same digit $\varepsilon_i$ is used in every equation at position $i$. Take independent symmetric ternary digits, with probability of zero in $[(1-s)/2,(1+s)/2]$ at each site. Then in probability over the sets, uniformly over the matrices and digit laws,

~~~math
     \boxed{\displaystyle
       \ln\Pr\left(\sum_i a_{ji} g_i\varepsilon_i=0
                       \quad(1\le j\le h)\right)=-hM+o(hM).}         \tag{4}
~~~

Taking $h=1$ and $s=1/3$ proves (1) by setting the coefficients outside $A$ equal to zero. Even for several equations the observation in (4) is one ternary word.

### Positive correlations on the designated positions

At one uniform $k_0$-set $J$, use only that set and choose any $1\le|b_i|\le B$ there. Give the digits the symmetric law with probability $(1+s)/2$ at zero. Uniformly in the choices, its return probability at the labels $b_i g_i$ is at most $\exp(-M+o(M))$ in probability. For ordinary labels this is the [biased binary collision theorem](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement). For the simultaneous assertion apply the [positive polynomial bound (5)](fractional-fourier-moments-on-arbitrary-sparse-selections.md#a-small-enlargement-of-the-fourier-weights) with

~~~math
        P(\theta)=1+\frac{1-s}{1+s}\cos\theta,\qquad
                P(0)=e^{L_s}.
~~~

Indeed the characteristic factor is $e^{-L_s}P(b_i\theta_i)$. Use the long-interval unit step of that proof with $\sigma=H$ and width $n$, through size $\lfloor nH/L_s\rfloor$. At the selected primes the lifting unit can be used for all bounded coefficients. A nonzero reading at the unit has log absolute norm at most $nH+d\ln(2Bn)=o(n)$, strictly below $\ln p$, so cannot reduce to zero. The two choices of prefix length differ by $o(M)$. One may truncate to the smaller size, losing $o(M)$ in the exponent, since adding independent digits of these positive correlations cannot increase the return probability. Indeed their characteristic factors are in $[0,1]$. This also shows that every individual atom is bounded by the return probability.

For each $J_j$ let $C_j$ be the largest of these return probabilities and put $E_j=(M+\ln C_j)_+$. Then $0\le E_j\le M$ and $\mathbb E E_j=o(M)$ by the one-set estimate. Therefore $\sum_j E_j=o(hM)$ in probability, without requiring independence of the $J_j$.

### Comparison at the endpoint

Use the map $f$ from sign vectors to the $h$ binary readings, whose $`j`$th coordinate is $\sum_i a_{ji}g_i(1+X_i)/2$. Its number of values satisfies

~~~math
                         \ln S\le hM+o(hM).
~~~

Indeed each reading lies in a box at the embeddings of the unit with radius $Bn\max(1,|z|)^n$ at the conjugate $z$. Small boxes of side $1/3$ separate distinct readings by the nonzero integer norm of their difference. This gives at most $\exp(nH+O_B(d\ln(3n)))$ values per equation, also after reduction.

In (2) take $t_i=s$ on the union of the designated sets and $t_i=1$ elsewhere. Then the differences off the union vanish identically. Expose the digits on $J_1,\ldots,J_h$ in that order. The $`j`$th equation now asks for one target from $J_j$ given all earlier digits. The one-set atom bounds give

~~~math
                    S^{-1}\le A_f(t)\le \exp(-hM+\sum_j E_j).
~~~

The lower bound follows by the nonnegative spectrum of $T_t$ or from the squared two-norm expression above. Thus $\ln S=hM+o(hM)$ and $\ln(S A_f(t))=o(hM)$ simultaneously for every allowed matrix.

The desired digit laws have correlation parameters $\rho_i=2\Pr(\varepsilon_i=0)-1$ with $|\rho_i|\le s$. Fix $0<\delta<1-s$. Replace $\rho_i$ by $(1-\delta)\rho_i$ on the designated sets only, leaving all other parameters unchanged. Call the result $\rho'$. Now $|\rho_i'|\le(1-\delta)t_i$ everywhere, so (2) gives $\ln A_f(\rho')=-hM+o(hM)$ at fixed $\delta$. Returning to $\rho$ changes the probability of any digit string by a factor between $\exp(-C_s\delta h k_0)$ and $\exp(C_s\delta h k_0)$, by the bounded logarithmic derivatives of the three masses on $[-s,s]$. Take the width limit and then $\delta\downarrow0$ to get (4). This comparison charges only the designated sets, even when $n/M\to\infty$.

For instance any fixed number of independent uniform half-masks have the joint rate (4) for ordinary ternary digits. With probability tending to one each mask has at least $k_0$ positions belonging to none of the others. Indeed the expected number per mask is asymptotic to $n/2^h$, and the variance is $O_h(n)$ by the two-site sampling probabilities. Choose $k_0$ of those positions uniformly in each mask. By permutation symmetry conditional on sufficient positions the resulting tuple is uniform among disjoint sets of the required sizes. Equation (4) applies.

## Independent half-masks without private positions

Here is another version for growing $h$. Choose $h=o(n/M)$ independent uniform subsets $A_j$ of size $\lfloor n/2\rfloor$. Fix integers $b_{ji}$ with $1\le|b_{ji}|\le B$ before sampling and take $a_{ji}=b_{ji}\mathbf1_{i\in A_j}$. Then (4) holds in probability over the masks, uniformly in the specified digit laws. There is no requirement on the number of private positions of any equation.

### A rare failure estimate for a dense random support

Fix $0<\epsilon<1$ and $0<\alpha<1$. Include each position independently in $U$ with probability $\alpha$. Except with probability $\exp(-\Omega_{\epsilon,\alpha,B}(n))$, the following holds simultaneously for all integer choices $1\le|c_i|\le B$. For independent fair bits $X_i$,

~~~math
     \max_y\Pr\left(\sum_{i\in U} X_i c_i g_i=y\ \middle|\ U\right)
                                \le e^{-(1-\epsilon)M}.               \tag{5}
~~~

First consider any prescribed subset of $m$ available positions with $(1-\eta)n\le m\le n$, for small fixed $\eta>0$. A uniform subset of size $\lfloor mH/\ln2\rfloor$ has fair-bit collision probability at most $e^{-(1-\eta)mH}$ simultaneously for all these coefficients, except with probability $e^{-\Omega_{\eta,B}(M)}$. This is the exponential failure estimate of the [alphabet theorem](choosing-the-integer-alphabets-after-seeing-the-random-positions.md#the-threshold), at the unit with $\sigma=H$ in the [translation to arbitrary sets](choosing-the-integer-alphabets-after-seeing-the-random-positions.md#passing-to-every-prescribed-set-at-a-prime). More explicitly the translated moment bound there is
$\ln\mathbb E_q C^r=m\ln(1-q(1-2^{-r}))+o(mq)$ for the maximum binary collision probability and $q\le rH/(1-2^{-r})$. Take $q=\lfloor mH/\ln2\rfloor/m$, condition on the given size at logarithmic cost $O(\ln(2+M))$, and apply Markov with $r>0$ sufficiently small. Negative coefficients are absorbed by reflecting bits. The same conclusion holds for size $l=\lfloor nH/\ln2\rfloor$ by inclusion and monotonicity of collision probabilities.

Choose $\eta<\min(\alpha/2,\epsilon/4)$. Except with probability exponentially small in $n$, $|U|\ge\eta n$. Given this size, order $U$ randomly and take $\lfloor\eta n/(2l)\rfloor$ successive pairs of blocks of length $l$. Each next block is uniform in the remaining positions of the original width, of which at least $(1-\eta)n$ remain. Therefore conditional on the past each pair fails to supply two good blocks with probability at most $2e^{-\Omega_{\eta,B}(M)}$. The probability that every pair fails is $e^{-\Omega_{\eta,\alpha,B}(n)}$ since $l\asymp M=o(n)$. For a good pair, Cauchy–Schwarz in the convolution of its two reading distributions bounds each atom by the geometric mean of their collision probabilities. This is at most $e^{-(1-\eta)^2 nH}\le e^{-(1-\epsilon)M}$ eventually. The other bits cannot increase the maximum atom. This proves (5).

### Averaging over equations

Fix $s<t<1$ and evaluate $A_f(t)$ with this same positive correlation in all coordinates. The difference digits now have independent support of density $(1-t)/2$. On every support satisfying (5), conditional on any signs of those digits, a new row of independent fair inclusion bits has probability at most $e^{-(1-\epsilon)M}$ of reading zero. Indeed fold those signs and the fixed $b_{ji}$ into the coefficients $c_i$. Conditioning the row on having size $\lfloor n/2\rfloor$ increases the bound by a factor $O(\sqrt n)$, which costs $o(M)$ in logarithm. Independence of the masks gives

~~~math
    \mathbb E_{A_1,\ldots,A_h} A_f(t)
         \le \exp(-(1-\epsilon)hM+o(hM))+\exp(-\Omega_{\epsilon,t,B}(n)).
~~~

The second term is negligible since $hM=o(n)$. Markov and then $\epsilon\downarrow0$ give the desired upper estimate for $A_f(t)$ in probability. The box bound $\ln S\le hM+o(hM)$ and (2) with $r=s/t$ give (4), simultaneously over all the digit laws.

## Fixing the word first

There is also a result with the conditioning reversed. Draw one word of independent symmetric ternary digits, each nonzero with probability $\alpha\in(0,1)$, for example $\alpha=2/3$ for the uniform word. For a new independent uniform $\lfloor n/2\rfloor$-set $A$ put

~~~math
           W(\varepsilon)=
              \Pr_A\left(\sum_{i\in A}\varepsilon_i g_i=0\right).
~~~

Then $\ln W(\varepsilon)=-M+o(M)$ in probability over the word. In fact for integers $h\ge1$ with $hM=o(n)$,

~~~math
                  \ln\mathbb E_\varepsilon W(\varepsilon)^h
                                  =-hM+o(hM).                        \tag{6}
~~~

For the upper bound use (5) on the support $U$ of the word and condition the independent fair mask on its size. The exceptional probability $e^{-\Omega(n)}$ gives the upper bound in (6) as well.

For the lower bound write the active signs as $1-2X_i$ with fair bits $X_i$ on $U$ and let $f(X)=\sum_{i\in U}X_i g_i$. First take an independent fair mask, without conditioning on its size. Flip the indicated bits of $X$ to obtain $Y$. Then $Y$ is independently uniform, the return is $f(Y)=f(X)$, and the number of sampled active sites is the Hamming distance $d(X,Y)$. For a typical $X$ the conditional probability of agreement is at least $e^{-M-o(M)}$ since $f$ takes at most $e^{M+o(M)}$ values. Indeed the total mass on values of mass below $e^{-(1+\epsilon)M}$ is exponentially small for every fixed $\epsilon>0$.

We must retain this lower bound for agreements close to the mean distance. For typical $U$ the positive correlation $1/2$ satisfies $A_f(1/2)\le e^{-M+o(M)}$. To see this, retain each position of $U$ independently with probability $1/2$. Use independent pairs of bits on the retained sites and identical bits elsewhere. Agreement averaged over this thinning gives $A_f(1/2)$, and the retained support has unconditional density $\alpha/2$ with independent sites. Its collision probability is at most its maximum atom. Now apply (5) and Markov.

For independent $X,Y$ on a fixed such $U$ with $w=|U|$, exponential tilting gives the exact formula

~~~math
      \mathbb E\left[e^{z(d(X,Y)-w/2)}
                         \mathbf1_{f(X)=f(Y)}\right]
        =(\cosh(z/2))^w A_f(-\tanh(z/2)).
~~~

Use $z=\pm4\delta\sqrt{M/n}$ for fixed $\delta>0$. The agreement factor is at most $A_f(1/2)$ eventually by the upper bound of (2), and $\ln\cosh(z/2)\le z^2/8$. Thus the probability of agreement with $|d(X,Y)-w/2|>\delta\sqrt{nM}$ is at most $e^{-(1+2\delta^2)M+o(M)}$. By Markov for typical $X$ this tail contributes at most $e^{-(1+\delta^2)M}$ conditionally. The central range retains at least $e^{-M-o(M)}$ conditional probability of agreement.

Finally $n-w\sim(1-\alpha)n$ in probability. For each central distance $d$ the unused positions must supply exactly $\lfloor n/2\rfloor-d$ fair mask bits equal to one. By Stirling their probability is at least $\exp(-C_\alpha\delta^2 M-o(M))$, since the deviation from their mean is at most $\delta\sqrt{nM}+1=o(n)$ and $\ln n=o(M)$. Dividing by the probability of the prescribed total size can only improve the lower bound. Send $\delta$ to zero to obtain the typical lower estimate, which also implies the lower bound in (6).

These results compute the cost of several simultaneous observations of the same word. They allow a cost $M=o(n)$ per equation. The uniform exponential bound in the original width for one half-mask remains open.
