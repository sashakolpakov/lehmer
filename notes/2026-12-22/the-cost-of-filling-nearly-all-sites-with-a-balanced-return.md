# The cost of filling nearly all sites with a balanced return

Let $`F=\{0,\ldots,n-1\}`$. Take $x\ne0$ modulo an odd prime $p$, at **any** width $n$, or let $x$ be an algebraic unit. Read a binary subset by both its sum and its size, using the columns

~~~math
              v_i=(x^i,1),\qquad i\in F .
~~~

Write $A$ for minus the log probability that two independent fair binary subsets have the same reading. All logarithms are natural. A signed word with coefficients $0,\pm1$ is a balanced return if $`\sum_i \sigma_i v_i=0`$.

## No logarithmic loss in the number of stages

Let $P(\rho)$ be the probability of a balanced return when each site independently gets zero with probability $\rho$, and either sign with probability $(1-\rho)/2$ each. Let $`P_r`$ use a uniform set of exactly $r$ zeros followed by independent fair signs.

**Theorem.** There are absolute $`c,C,C_0>0`$ with the following bounds.

~~~math
 \begin{aligned}
   e^{-CA}\le P(\rho)&\le e^{-cA}
                       &&(A/n\le\rho\le1/2),
   \\ e^{-CA}\le P_r&\le e^{-cA}
                       &&(C_0 A\le r\le n/2,\quad n-r\text{ even}).
 \end{aligned}                                                       \tag{1}
~~~

In particular one may prescribe the number of omitted positions down to a constant multiple of the collision entropy. The [previous general estimate](../2026-12-16/balanced-signed-returns-with-a-prescribed-number-of-holes.md#filling-the-unused-sites-down-to-the-collision-entropy) for the lower bound paid a factor of order $\ln(n/r)$ in the exponent. Conditioning the signs also to be balanced only increases the return probability, so the new lower bound holds under that convention too.

The lower bound follows from a stronger conclusion. We construct a law supported on balanced returns whose relative entropy with respect to the independent ternary law is at most $CA$. This law makes disjoint groups of sites return separately. Counting how much information about the grouping is lost when only the signed word is retained removes the factor $\ln(n/r)$.

## A cost for the original powers

Use Haar probability on the character group of the columns, with $`\chi(v_i)=e^{\mathrm i\theta_i}`$. Put

~~~math
      V_i=1-\cos\theta_i,\qquad
      f(s;J)=-\ln\mathbb E_\chi\exp(-s\sum_{i\in J}V_i),
       \qquad f(s)=f(s;F).
~~~

These are increasing concave functions of $s\ge0$ vanishing at zero. Since $`1-V_i/2\le e^{-V_i/2}`$ and the product of the left sides integrates to $e^{-A}$, we have $f(1/2)\le A$.

Write $`\nu_s`$ for Haar probability tilted by $`\exp(-s\sum_F V_i)`$ and normalized. The single-site costs $`w_i(s)=\mathbb E_{\nu_s}V_i`$ satisfy

~~~math
    \sum_i w_i(s)=f'(s),\qquad
    \max_i w_i(s)\le\frac{2 f(s)}{ns}
                        \quad(s>0).                                 \tag{2}
~~~

Here the order of the columns matters. We include the details.

Under any nonnegative tilts by the cosines, the covariance of two cosines is nonnegative. For a direct proof use the integral for twice the covariance before normalization on two independent characters. Substitute the sum and difference of two fresh Haar characters for the original pair. This preserves Haar measure on the pair since multiplication by two on the dual is onto here. Each difference of cosines becomes $`-2\sin\theta_i\sin\theta_i'`$ and each sum in the exponent becomes $`2\cos\theta_j\cos\theta_j'`$. Expansion of the exponential thus gives a sum of squares with nonnegative weights. Absolute convergence permits this expansion.

Consequently each mean of $`V_i`$ decreases weakly as any coupling increases. For intervals of length $l$, the integral defining $f$ depends only on $l$, since a shift multiplies the first component by an invertible scalar. The cost increments from adding a new endpoint decrease with $l$ by the monotonicity just proved, integrating the new coupling from zero to $s$. For any $i$ take a subinterval of length $l\ge n/2$ having $i$ as endpoint. Its last increment is at least $`s w_i(s)`$ and at most $f(s)/l$. This proves (2).

## The cost before forgetting the stages

Fix $1/8\le q\le1/4$, put $b=1-q$ and $`p_j=b^j`$. Start with all sites unused. At stage $j+1$, on the remaining set $`I_j`$ independently occupy each position with probability $q$ and give it a fair sign if occupied. Keep all earlier signs. We compare two laws.

* Under the reference law make these choices without conditioning.
* Under the new law condition this stage to be a balanced return on $`I_j`$. This can always be done since the empty choice works.

Let $`D_j`$ be relative entropy of the new law with respect to the reference law on the word after $j$ stages, **forgetting the labels of the stages**. This includes the remaining set as the zero positions. Under the reference law each site is then independently unused with probability $`p_j`$. Initially $`D_0=0`$. Use $`\mathbb E_*`$ for the new law.

By the chain rule the relative entropy of the entire history up to step $k$ is

~~~math
            H_k=\sum_{j=0}^{k-1}\mathbb E_*[-\ln R_q(I_j)],
           \qquad R_q(I)=\mathbb E_\chi\prod_{i\in I}(1-q V_i).
~~~

Indeed $`R_q(I)`$ is the reference success probability at one step. Put $`s_j=q^2p_j`$. Since $`1-q V_i\ge e^{-V_i/2}`$ for this range of $q$, Jensen applied after changing to $`\nu_{s_j}`$ gives

~~~math
           -\ln R_q(I)\le f(1/2;I)
             \le f(s_j)+\tfrac12\sum_{i\in I} w_i(s_j).
~~~

In the second inequality we dropped the nonpositive term $`-s_j f'(s_j)`$.

For any nonnegative weights $`w_i\le M`$ on the sites, the entropy inequality gives

~~~math
       \mathbb E_*\sum_{i\in I_j}w_i
          \le M D_j+(e-1)p_j\sum_i w_i .
~~~

Indeed apply $`\mathbb E_*Y\le D_j+\ln\mathbb E_{\rm ref}e^Y`$ with $`Y=M^{-1}\sum_{i\in I_j}w_i`$, and use independence and $e^v-1\le(e-1)v$ on $[0,1]$. The entropy inequality follows by comparison with the measure tilted by $e^Y$. Use (2) with $`M=2A/(ns_j)`$, and note that

~~~math
        \sum_{j=0}^{k-1}p_j f'(s_j)
               \le q^{-3}\sum_{j=0}^{k-1}\big(f(s_j)-f(s_{j+1})\big)
               \ll A
~~~

by concavity. Therefore, with absolute constants,

~~~math
         H_k\le\sum_{j=0}^{k-1}f(s_j)+
                    C A+C\sum_{j=0}^{k-1}\frac{A}{n p_j}D_j .        \tag{3}
~~~

The first sum could cost order $kA$. It will cancel except for its first term.

## How much the labels cost given the final word

Consider a possible output of the new law with nonzero positions $`J=F\setminus I_k`$ and signs $`\sigma_i`$. Under the reference law conditioned on this output, each $i\in J$ independently has stage label $j+1$ with probability

~~~math
                      u_j=\frac{q p_j}{1-p_k},\qquad 0\le j\lt k .
~~~

Under the new law **every stage must separately sum to zero**. To bound the reference probability of that event use independent Haar characters for labels $2,\ldots,k$, imposing those equations only. Use the constant character for the first label. The factor at position $i$ is

~~~math
               u_0+\sum_{j=1}^{k-1}u_j e^{\mathrm i\sigma_i\theta_{ij}} .
~~~

Here $`\theta_{ij}`$ is the phase at $`v_i`$ for character $j$. The squared modulus equals one minus the sum over all unordered pairs of labels of twice the product of their weights times one minus the cosine of their phase difference. Retain just pairs involving label one. Since $`u_0u_j\ge s_j`$, the modulus is bounded by

~~~math
                 \exp\left(-\sum_{j=1}^{k-1}s_j(1-\cos\theta_{ij})\right).
~~~

Multiply and integrate. The reference probability is at most $`\exp(-\sum_{j=1}^{k-1}f(s_j;J))`$, uniformly in the signs. Relative entropy of a law supported on an event is at least minus the log reference probability of that event. By the chain rule with the output first,

~~~math
      H_k-D_k\ge\mathbb E_*\sum_{j=1}^{k-1}f(s_j;F\setminus I_k).
                                                                    \tag{4}
~~~

## Charging the missing sites only once

Put $`\Delta(I)=\sum_{j=1}^{k-1}(f(s_j)-f(s_j;F\setminus I))`$. We claim

~~~math
               \ln\mathbb E_{\rm ref}\exp(2\Delta(I_k))\ll A.        \tag{5}
~~~

In the numerator of this exponential there are two copies of each character integral on $`F\setminus I_k`$. Take all these characters independently and average over $`I_k`$ first. At a site the factor becomes

~~~math
         p_k+(1-p_k)e^{-B_i},\qquad
         B_i=\sum_{j=1}^{k-1}s_j(V_{ij}^{(1)}+V_{ij}^{(2)}),
                 \qquad 0\le B_i\le4\sum_{j\ge1}s_j\le1 ,
~~~

where $`V_{ij}^{(l)}`$ denotes one minus the cosine for that copy. This is at most $`e^{-\alpha B_i}`$ with $`\alpha=(1-2p_k)_+`$, since $e^B-1\le2B$ on $[0,1]$. After integration and normalization the log moment is at most

~~~math
             2\sum_{j=1}^{k-1}\big(f(s_j)-f(\alpha s_j)\big)
                  \le 4p_k(k-1)A\ll A .
~~~

This uses concavity at zero and boundedness of $`kp_k`$. By the entropy inequality, $`\mathbb E_*\Delta(I_k)\le D_k/2+O(A)`$.

Combine (3), (4) and (5). All the costs $`f(s_j)`$ for $`1\le j<k`$ cancel. Hence for an absolute $C$,

~~~math
       D_k\le C A+C\sum_{j=0}^{k-1}\frac{A}{np_j}D_j,\qquad
       D_k\le C A\prod_{j=0}^{k-1}\left(1+\frac{CA}{np_j}\right)
             \le C A\exp\left(\frac{C'A}{np_k}\right).               \tag{6}
~~~

The product bound follows by induction. Thus $`D_k\ll A`$ whenever $`np_k\ge A`$. Since the new law is supported on balanced returns, $`-\ln P(p_k)\le D_k`$.

Every $`0<\rho\le2/3`$ can be written $`p_k`$ with the indicated bounds on $q$. Take $k=\lceil\ln(1/\rho)/\ln(4/3)\rceil$ and $q=1-\rho^{1/k}$. This proves the independent lower bound, even through $2/3$.

At smaller expected numbers of holes there is still the bound

~~~math
        -\ln P(\rho)\ll A\big(1+\ln^+(A/(n\rho))\big)
                              \qquad (0<\rho\le2/3).                 \tag{7}
~~~

Indeed take the last $j\le k$ with $`np_j\ge A`$, which exists since $A\le n\ln2$. If $`j<k`$, the entropy inequality gives $`\mathbb E_*|I_j|\le D_j+(e-1)np_j\ll A`$. All later pools are smaller. Each further step increases output relative entropy by at most its expected conditioning cost, by the chain rule and forgetting the previous output. The empty choice costs at most $-\ln(b)$ per remaining site. This proves (7) since $`k-j\ll1+\ln(A/(np_k))`$ in this case.

## Prescribing the exact number of holes

For $`C_0 A\le r\le n/2`$ first sample the independent ternary word with $\rho=4r/(3n)$. The probability of a balanced return is at least $e^{-CA}$. By the binomial tail estimate the number $m$ of holes lies in $[5r/4,7r/5]$ except with probability at most $2e^{-c r}$. Choose $`C_0`$ large enough to make this at most half the preceding lower bound, using $A\ge\ln2$ from even one column.

On this range of sizes, choose $m-r$ of the remaining positions uniformly and fill them with fair signs. Outside the range produce an independent word with exactly $r$ zeros and otherwise fair signs. Without conditioning on success, the output law is exactly the law defining $`P_r`$ by permutation invariance and independence of the signs.

Whenever the first step succeeded and $n-r$ is even, $m-r$ is even. Its ratio to $m$ lies between $1/5$ and $2/7$. The [fixed-distance estimate (2)](../2026-12-12/a-fixed-distance-cube-bound-for-balanced-subset-sums-at-each-prime.md#the-graph-on-binary-words-at-fixed-distance) on the remaining pool bounds the chance of a balanced return in the second step below by

~~~math
                    e^{-A}-C e^{-c m}\ge \tfrac12 e^{-A}.
~~~

Indeed color its binary words by the reading, and flip exactly $m-r$ random positions. The signed difference has the desired law. The collision probability on a sublist is at least that on the full list since convolution by the complementary sum contracts the squared two-norm. Increasing $`C_0`$ once more proves the lower bound for $`P_r`$.

## The upper bounds

In fact the upper estimate holds for any $r\le n/2$. For the independent model, by Fourier inversion and Cauchy–Schwarz,

~~~math
    P(\rho)^2\le\mathbb E_\chi\prod_{i\in F}
         (\rho+(1-\rho)\cos\theta_i)^2
       \le\mathbb E_\chi\prod_{i\in F}
                      (1-\tfrac12\sin^2\theta_i) \quad(\rho\le1/2).
~~~

For the fixed size model, condition on the random support $J$ and use Cauchy–Schwarz in the support and character jointly. This gives $`P_r^2\le\mathbb E_{J,\chi}\prod_{i\in J}\cos^2\theta_i`$. The character integral averaged over $J$ decreases with its size. For a fair independent mask the size is at most $n-r$ with probability at least $1/2$. Thus $`P_r^2`$ is bounded by twice the last product integral in the display above.

By doubling the angle vector, that integral equals the agreement probability of the reading for a fair binary word and the word obtained by independently flipping each bit with probability $1/4$. Here is an elementary exponential upper bound. For bit correlation $u\in[0,1]$, the agreement probability $K(u)$ is a polynomial in $u$ with nonnegative coefficients, the sums of the squared Walsh coefficients of the fiber indicators at each level. In particular $K(1)=1$ and $K(0)=e^{-A}$.

For the operator $T$ multiplying level $j$ by $3^{-j/2}$, one has $`\|Tf\|_4\le\|f\|_2`$ under uniform measure. On a bit the fourth moment after applying $T$ to $a\pm b$ is $a^4+2a^2b^2+b^4/9$. Induct on bits, writing the function as $a\pm b$ on the last bit and applying Cauchy–Schwarz to the mixed term of the two transformed functions. By duality $`\|Tf\|_2\le\|f\|_{4/3}`$. Therefore with fiber masses $`m_y`$,

~~~math
             K(1/3)=\sum_y\|T\mathbf1_{\text{fiber }y}\|_2^2
                 \le\sum_y m_y^{3/2}\le e^{-A/2}.
~~~

Hölder on the nonnegative coefficients yields $K(1/2)\le K(1/3)^{\ln2/\ln3}$. Absorb the fixed factor two for large $A$. For bounded $A$ the probability of balance alone is at most $1/2$ on every nonempty support, and at most $3/4$ in the independent experiment since the support is empty with probability at most $1/2$. This proves (1).
