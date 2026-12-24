# Block sampling at the critical rank of colliding subsets

## Attaining the common tangent

Suppose a sequence of nontorsion units of degree $D$ has log measure $H\to0$ and a real expanding conjugate of modulus $e^H$. This includes a hypothetical sequence of Salem numbers tending to one. We give a sparse mask on which the [finite transition for ordered pairs of subsets](a-finite-transition-for-colliding-subsets-on-every-dense-mask.md) is sharp, including the change in the fraction of positions the two subsets share.

Put $L=\ln(1/H)$. Take positive integers $B,M$ and use $n$ sites in complete consecutive blocks of length $B$. Independently in each block choose a uniform $M$-subset of the sites. Write $J$ for the mask, $m=nM/B$ and

~~~math
       h=HB/M,\qquad H^{1/20}\le h\le 1/3,\qquad
                 L/256\le M h^2\le L/64 .
~~~

For example one may start with an interior choice of $h$, take $M$ close to $L/(128h^2)$ and round $Mh/H$ to obtain $B$, using the actual $h=HB/M$ thereafter. Set

~~~math
        u=(e^h-1)/2,\qquad
        \rho=\frac{1-\sqrt{1-4u^2}}2 .
~~~

Take $\delta>0$ tending to zero with $1/M=o(\delta)$ and $D\ln(20n)=o(mh^2\delta^2)$. The widths can be chosen arbitrarily large at each unit. For a fixed real $c$ take $r/m=\rho(1+c\delta+o(\delta))$.

**Theorem.** On the mask rank the classes of equal-sum $r$-subsets by size $`b_i`$. With probability tending to one over masks,

~~~math
       \boxed{\displaystyle
       \frac1{r\delta^2}\ln\frac{\sum_i b_i^2}{\binom mr}
                         =\frac{(c_+)^2}{2(1-\rho)}+o(1).}           \tag{1}
~~~

For a uniform ordered colliding pair $(A,A')$ on such a mask, for each fixed $\epsilon>0$,

~~~math
       \boxed{\displaystyle
        \Pr\left(\left|\frac{|A\setminus A'|}{r\delta}
                        -\frac{c_+}{1-2\rho}\right|>\epsilon\right)
                 \le \exp(-\Omega_\epsilon(r\delta^2)).}              \tag{2}
~~~

Here $`c_+=\max(c,0)`$. In particular when $h\to0$ the constant in (1) tends to $`(c_+)^2/2`$ and the center in (2) tends to $`c_+`$. We may take $\delta=h$ in that case. This rules out improving the lower collision estimate by any fixed factor on the logarithmic scale uniformly over these sparse masks, conditional on the indicated sequence. The result does not show such a sequence exists.

We prove this by charging the number of blocks hit by each primitive return to the gaps in its replacement tree. The exponential moment for those gaps will give exactly the factor needed to compensate for the mask sampling law.

## A weighted count of primitive signed returns

Evaluate at the real conjugate, absorbing any alternating sign into the signs of the return. Use the [decreasing-magnitude replacement tree](../2026-12-19/primitive-returns-counted-at-one-expanding-conjugate.md#replacing-small-partial-sums) for a primitive return on distinct sites. At each step replace the shortest nonempty prefix of blocks of terms in decreasing magnitude whose sum has modulus at most $\eta=H^{1/2}$ times the last magnitude. Only the root sum can vanish. Use $l$ for the number of internal vertices and $S$ for the total of all log gaps between magnitudes of consecutive children, summed over all vertices. Fix one tree per translation class, breaking ties consistently.

For $0\le a\le1/4$, $1\le X\le H^{-1/16}$ and $k\ge2$, we claim

~~~math
    \sum_{\text{primitive classes of size }k} X^l e^{a S}
       \le C H^{-1/8}X
          \left(\frac{2(1+C H^{1/8})}{(1-a)H}\right)^{k-2}.         \tag{3}
~~~

Here we count both orientations and use absolute constants. The dependence on $1-a$ is important.

Set $\kappa=H^{1/8}$, $\gamma=1-a-\kappa$ and $\beta=1-\kappa$. Let $`U_i`$ have density $\gamma u^{\gamma-1}$ on $(0,1)$, and $`\sigma_i`$ be independent fair signs, all variables independent. Put

~~~math
           Y=\sum_{i\ge1}\sigma_i\prod_{j=1}^i U_j,\qquad
           f(x)=\kappa\,\mathbb E |x-Y|^{-\beta}.
~~~

The sum converges absolutely with expected absolute sum $\gamma$. The self-similarity $`Y=U_1(\sigma_1+Y')`$ in law with independent copy $Y'$ gives, for $x>0$,

~~~math
          f(x)=\frac{\gamma}{2}\int_0^\infty e^{as}
                          [f(e^s x+1)+f(|e^s x-1|)]\,ds .            \tag{4}
~~~

Here $`U_1=e^{-s}`$ and $\beta-\gamma=a$. As in the [unweighted calculation](../2026-12-19/primitive-returns-counted-at-one-expanding-conjugate.md#an-integral-for-signed-additions), $f$ is even and locally integrable since its integral on an interval of length $v$ is at most $2v^\kappa$. Substituting $t=e^s x$ in (4) shows $x^a f(x)$ decreases weakly, so $f$ is finite and decreasing weakly on $(0,\infty)$. Consequently

~~~math
             f(x)\le2x^{-\beta},\qquad
             f(x)\gg
               \begin{cases}
                   \kappa x^{-a}& x\le2,
                   \\ \kappa x^{-\beta}&x>2 .
               \end{cases}                                          \tag{5}
~~~

For the second lower bound use $`\Pr(|Y|\le2)\ge1/2`$, which also gives $f(2)\gg\kappa$ for the first.

At a continuing gap $s$ the residual divided by the last magnitude updates from $x>\eta$ to $y=e^s x+1$ or $`|e^s x-1|`$. For $s\ge0$ on any translate of $H\mathbb Z$,

~~~math
      \sum_{s,\ \text{branches}:\ y>\eta}e^{as} f(y)
         \le \frac{2}{\gamma H}
                 \left(1+O\left(\frac H{\kappa\eta}\right)\right) f(x).
                                                                         \tag{6}
~~~

Indeed clip each $f(y)$ to $f(\max(y,\eta))$. The integral is bounded by (4) and the error of the grid sum relative to the integral divided by $H$ is bounded by the total variation plus the supremum. On $e^s x\le 2$ each clipped factor has at most two monotonic pieces and supremum $O(1/\eta)$, while $e^{as}\ll x^{-a}$. This costs $O(x^{-a}/\eta)$ in variation and supremum. On $e^s x\ge2$ split $e^s x$ into dyadic ranges starting at $\max(2,x)$. The clipped factors decrease and the cost on a range $[R,2R]$ is $O(x^{-a} R^{a-\beta})$ by (5). Summing and using the lower bounds in (5) proves (6).

At a finishing gap the times with $y\le\eta$ have total length $O(\eta)$ and require $x\le2$. Thus the sum of $e^{as}$ for them is at most $C(1+\eta/H) f(x)/\kappa$ by (5), improved to $C f(x)/\kappa$ for exact zero at the root. The first residual at every vertex is one. Iterating (6) and these finishing estimates on a tree with $k$ leaves and $l$ internal vertices bounds its weighted count by

~~~math
          \frac{CX}{\kappa}
           \left(\frac{2(1+C H/(\kappa\eta))}{\gamma H}\right)^{k-2}
                    \left(\frac{CX(H+\eta)}{\kappa}\right)^{l-1}.
~~~

Relative signs and translations determine the entire shape. There are at most $\binom{k+l-1}{l-1}\binom{k-2}{l-1}$ such trees by preorder and arities. The sum over $l$ thus costs a factor at most $(1+\sqrt{CX(H+\eta)/\kappa})^{3k}$ by the binomial theorem. The square root is $O(H^{5/32})$ and $H/(\kappa\eta)=H^{3/8}$. This proves (3).

## Sampling whole blocks at fixed cardinality

For any specified $k$-set hitting $b$ blocks, with $j$ sites in a particular hit block, the probability factor there is $`(M)_j/(B)_j`$ using falling factorials. It is zero if $j>M$. For $j\le M$,

~~~math
     \ln\frac{(M)_j}{(B)_j}
       \le j\ln(M/B)-hj+O(jM/B)+ M(h-1+e^{-h})+h .                  \tag{7}
~~~

Indeed $`\sum_{i=0}^{j-1} [\ln(1-i/M)+h]`$ is at most the sum of the positive parts over the entire range. The latter is at most $h$ plus the integral up to $M(1-e^{-h})$, giving the last two terms. The denominator costs $O(jM/B)$ beyond its leading part.

At one vertex the sites of its immediate leaf children have span at most the total gaps at that vertex divided by $H$. Hence the number of hit blocks satisfies

~~~math
                   b\le 2l+\frac{S}{BH}.
~~~

Set

~~~math
       A=M(h-1+e^{-h})+h,\qquad X=e^{2A},\qquad
       a=\frac{A}{BH}=1-\frac{1-e^{-h}}h+\frac1M .
~~~

Since $h-1+e^{-h}\le h^2/2$, we have $X\le H^{-1/16}$ and $0\le a\le1/4$ for sufficiently small $H$. Multiply (7) over blocks. For a primitive shape each of its at most $n$ translates is retained with probability at most

~~~math
              \left(\frac Hh e^{-h+O(H/h)}\right)^k X^l e^{a S}.
~~~

Let $`Z_J(v)`$ be the sum over signed returns on distinct sites in the mask, weighting each by $v$ per site and including the empty word. Choose $`u'=u(1-C_1/M)`$ for a sufficiently large absolute $`C_1`$. The critical cancellation is

~~~math
           \frac{2u e^{-h}}h=\frac{1-e^{-h}}h=1-a+\frac1M .
~~~

Consequently after multiplication by $(u')^k$ and (3), the geometric ratio in $k$ is at most $1-1/M$. Here $H^{1/8}+H/h=o(1/M)$ because $h\ge H^{1/20}$ and $M h^2\le L/64$. The two leading factors of $u'H/h$ are $O(H)$ each. The expected sum over all nonempty primitive returns at this activity is therefore at most

~~~math
                           C n M H^{2-3/16}.
~~~

A return decomposes into disjoint primitive pieces. For disjoint site sets the probability of simultaneous retention is at most the product of their retention probabilities. This follows in each block because the successive factors $(M-i)/(B-i)$ decrease. Choose one decomposition per return, then sum over all subsets of placed primitive pieces with the separate probability factors, allowing even incompatible collections. We obtain

~~~math
        \ln\mathbb E Z_J(u')\le C n M H^{2-3/16}
                               =o(mh^2\delta^2).                       \tag{8}
~~~

For the last equality $mh^2=nHh$ and $M^3 H^{13/16}/h\ll L^3 H^{13/16}h^{-7}=o(1)$. In particular $`\ln Z_J(u')=o(r\delta^2)`$ with probability tending to one, by Markov. The convergence here is on a diverging scale by the hypothesis involving $D$.

## Reading the overlap

Fix such a mask. Let $`W_j`$ count signed returns having exactly $j$ sites of each sign on that mask. The contribution of pairs differing by $j$ changes to the ratio in (1) before taking logs is

~~~math
          W_j w_j,\qquad w_j=\frac{(r)_j(m-r)_j}{(m)_{2j}} .
~~~

This is the [common-site identity (6)](a-finite-transition-for-colliding-subsets-on-every-dense-mask.md#an-entropy-inequality-for-signed-returns). By (8) each contribution is bounded by $`w_j(u')^{-2j}\exp(o(r\delta^2))`$. Write $v=r/m$. For bounded $z=j/(r\delta)$, expanding the falling factorials gives

~~~math
 \begin{aligned}
     \ln(w_j(u')^{-2j})
       &= j\ln\frac{v(1-v)}{(u')^2}
             -\frac{j(j-1)}{2r}
                      \left(1+\frac v{1-v}-4v\right)
             + O(j/m+j^3/r^2)
       \\ &= r\delta^2\left[
           \frac{1-2\rho}{1-\rho}cz
          -\frac{(1-2\rho)^2}{2(1-\rho)}z^2+o(1)\right].
 \end{aligned}
~~~

Here $u^2=\rho(1-\rho)$ and $1/M=o(\delta)$. Large $z$ cannot maximize. In fact the successive ratio for $`w_j`$ is $(r-j)(m-r-j)/((m-2j)(m-2j-1))$. Since eventually $`v<1/16`$, its logarithm after division by $(u')^2$ is at most $`O_c(\delta)-j/(2r)`$ for $`j<r`$, by $\ln(1-x)\le-x$ on the numerator and $-\ln(1-x)\le x/(1-x)$ on the denominator. This gives a uniform negative quadratic bound beyond a sufficiently large constant times $r\delta$. The number $r+1$ of terms has log $o(r\delta^2)$. Thus the maximum of the displayed quadratic proves the upper bound in (1). It occurs at $`z=c_+/(1-2\rho)`$, with a uniform loss for $z$ outside any fixed neighborhood.

For the matching lower bound use the [two cuts and common tangent](a-finite-transition-for-colliding-subsets-on-every-dense-mask.md#two-cuts-give-concavity-to-finite-accuracy) directly on this mask at the unit. Each prefix reading of a signed return, shifted back by the exponent at the cut, has modulus at most $n$ at every conjugate by using either the prefix or the negative suffix. The norm box count bounds the number of such readings by $(20n)^D$. The full binary sums have at most $e^{nH}(20n)^D$ readings. Thus the finite concavity error and the extra logarithm in the high-density bound are both $O(D\ln(20n))=o(r\delta^2)$. With $nH=mh$, the common tangent touches the binary entropy at $\rho$. For $c>0$ the density $v$ is between the two contacts eventually. Its gap above binary entropy is

~~~math
            \frac{(v-\rho)^2}{2\rho(1-\rho)}(1+o(1))
                    =\frac{r\delta^2}m
                       \left(\frac{c^2}{2(1-\rho)}+o(1)\right)
~~~

by Taylor's theorem. This calculation allows $h$ bounded away from zero, since $h\le1/3$ keeps the two contacts separated relative to $\rho$. For $c\le0$ use the diagonal. This proves (1). Dividing the estimates outside the maximizing neighborhood by this lower bound proves (2).

All mask conclusions persist under reductions preserving subset equalities. On the arbitrarily long reductions one can truncate the last incomplete block, choosing $n$ to be a multiple of $B$. The estimates concern a real conjugate carrying the entire log measure. They leave open both the unrestricted case and a contradiction to the hypothesized small measures.

## One mask for every bit bias

On the same masks let $`Y_p`$ be the sum of the selected powers with independent Bernoulli bits of common parameter $p$, and let $`H_2(Y_p)`$ be minus the logarithm of the probability that two independent readings agree. Put

~~~math
                    F(p)=-m\ln\big(p^2+(1-p)^2\big).
~~~

With probability tending to one over the choice of mask, simultaneously for **all** $0\le p\le1$,

~~~math
      \min(F(p),nH)-O(mh/M)
         \le H_2(Y_p)
         \le \min\big(F(p),nH+D\ln(20n)\big).                         \tag{9}
~~~

In particular, at arbitrarily long widths with $D\ln(20n)\le mh/M$ the two-sided error relative to $\min(F(p),nH)$ is $O(mh/M)$.

Indeed, the upper bound follows by allowing the input bit vectors to agree exactly and by Cauchy–Schwarz on the box count for the full reading. For the lower bound set $v=p(1-p)/(p^2+(1-p)^2)$. Subtracting two independent words gives

~~~math
          H_2(Y_p)=F(p)-\ln Z_J(v),\qquad F(p)=m\ln(1+2v).
~~~

With probability tending to one we have $`\ln Z_J(u')\le mh/M`$. This follows from the first inequality in (8), since $n M H^{2-3/16}=o(mh/M)$, by applying Markov's inequality to $`Z_J(u')-1`$. For $v\le u'$ the result now follows by monotonicity of the signed series. For larger $v$ the collision entropy itself is increasing weakly in $v$. In fact by character orthogonality the collision probability is the integral over Haar characters $\chi$ of the product over mask sites $i$ of

~~~math
                  1-2p(1-p)\big(1-\Re\chi(\beta^i)\big),
~~~

where $\beta$ denotes the unit. Each factor is nonnegative and decreases weakly in $v$ since $p(1-p)=v/(1+2v)$. At $v=u'$ the input collision entropy is $m\ln(1+2u')=mh-O(mh/M)$, since $`u'=u(1-C_1/M)`$ and $u=O(h)$. This proves (9) without any union bound over the biases.
