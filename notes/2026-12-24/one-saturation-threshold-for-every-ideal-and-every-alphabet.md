# One saturation threshold for every ideal and every alphabet

## Counting every residue, including the largest fiber

Take $p,x,n,s,L,\alpha,P,d,H,X,R$ as in the [ordinary comparison (1)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate). In particular

~~~math
           R=d+\sqrt{d XsL}+Xs\ll Xs^{1/3}/L .
~~~

For any integer $v\ge C X/s$ with $C$ sufficiently large, put $`A_v=\sum_{i=0}^{v-1}\{0,\alpha^i\}`$ in $O=\mathbb Z[\alpha]$. Write $`S_v=\ln|A_v|`$. Take any integer $q\ge1$, the sum $`B=q A_v`$ of $q$ copies, and **any** ideal $I$ of finite index $N=[O:I]$. Count distinct algebraic readings in each class. Then simultaneously

~~~math
 \boxed{\begin{aligned}
       \ln|B\bmod I|&=\min\{\ln N,\ S_v+d\ln q\}+O(R),
       \\ \ln\max_{z\in O}|B\cap(z+I)|
                    &=(S_v+d\ln q-\ln N)_++O(R).
 \end{aligned}}                                                        \tag{1}
~~~

The notation $`u_+`$ means $\max(0,u)$. The error is independent of $q,v,N$ and the ideal. Taking $I$ to be the kernel of evaluation at $x$ gives $N=p$. At $v=n$ one can use the original count $`S=\ln|A_n(x)|`$ instead of $`S_n`$, by exact lifting. In particular, directly at the given prime,

~~~math
 \boxed{\displaystyle
      \ln|q A_n(x)|=\min\{\ln p,\ S+d\ln q\}+O(R)
                                \qquad (q\ge1).}                       \tag{2}
~~~

This includes the transition where the two entries coincide. It controls the size in logarithms. It leaves open whether every class occurs at that transition. The input can be taken at any [retained minimum](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds) with rate tending to zero, with the allowed relative tolerance there. There is no requirement of equality in the leading degree bound.

The proof uses the fact that the rational space $\mathbb Q(\alpha)$ has no proper nonzero subspace invariant under multiplication by $\alpha$. We make the cost of a possible intermediate rank last for at most $d$ shifts.

## A volume statement for any irreducible unit

Let $P$ now be the minimal polynomial of any algebraic unit of degree $d$. Write $K(v)$ for the image of $[-1/2,1/2]^v$ under remaindering modulo $P$ in the power basis, $Z(v)$ for its volume and $`V_I`$ for volume of the image modulo $I$ in the same coordinates. A fundamental cell of $I$ has volume $N$. For all $v\ge2d$ and all real $q\ge1$,

~~~math
 \boxed{\displaystyle
   \ln V_I(qK(v))
       =\min\{\ln N,\ \ln Z(v)+d\ln q\}
                +O\left(d+\frac{d}{v}\ln Z(v)\right).}               \tag{3}
~~~

There are no growth or small-measure assumptions in this geometric statement. The upper bound with no error is immediate.

At width $t\ge d$ put $`\mathcal T_t`$ equal to the lattice of integer multiples of $P$ fitting in $t$ coefficient places and $`\Lambda_t`$ equal to the inverse image of $I$. For a lattice $M$ in these places take a matrix of basis rows, put $`r=t-\mathop{\mathrm{rank}} M`$ and write

~~~math
 \begin{aligned}
 \mathcal H_t(M)&=\tfrac12\inf_{0\lt w_i\le1}
   \left\{\ln\det\left(M\mathop{\mathrm{diag}}(w_i)M^{\mathsf T}\right)
                         +\sum_i(w_i-\ln w_i)\right\},
         \\ D_t(M)&=\mathcal H_t(M)+r\ln q .
 \end{aligned}
~~~

A rank zero Gram determinant is one. We use

~~~math
    \ln V_I(qK(t))
        =\min_{\mathcal T_t\subseteq M\subseteq\Lambda_t}D_t(M)
                         +O(d).                                      \tag{4}
~~~

Here are details of the change of coordinates in (4). Write $E$ for projection in orthonormal coordinates off $`\mathcal T_t`$. The kernel on integer vectors is exactly $`\mathcal T_t`$ by monic division. Remaindering factors as $W E$ with $W$ invertible and $`|\det W|=\det\mathcal T_t`$, since $E\mathbb Z^t$ has covolume $`1/\det\mathcal T_t`$ and remaindering maps onto $\mathbb Z^d$. Use the [lattice volume formula (4)](../2026-12-23/one-metric-for-all-alphabets-and-all-images.md#the-lattice-minimum-in-this-metric) for the Lewis normalization of the projected cube with lattice given by the normalized $`E\Lambda_t`$. The volume argument there works for real dilation $q\ge1$. It uses only the projected body and its lattice. Pulling back by [identity (7)](../2026-12-23/one-metric-for-all-alphabets-and-all-images.md#pulling-the-metric-back-to-integer-rows) gives the minimum of $\ln\mathcal Z(M)+r\ln q$ to error $O(d)$, where $\mathcal Z(M)$ is the sum of absolute maximal minors. Every projected sublattice has a unique inverse image containing $`\mathcal T_t`$. Finally the [weighted determinant comparison (3)](../2026-12-23/the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#weighted-cost-on-the-modular-kernel) gives $`\ln\mathcal Z(M)\le\mathcal H_t(M)\le\ln\mathcal Z(M)+r/2`$ with $r\le d$, proving (4).

## The shortest interval of ranks needed

Choose a greatest-rank minimizer $`M_t`$ in (4). The minimum is attained since a bound on the absolute minors gives finitely many possible exterior products, hence finitely many lattices at each rank by the finite index in the primitive closure.

Both translates of $`M_t`$ into width $t+1$ lie in $`M_{t+1}`$. Indeed for either translate $U$, the intersection $`U\cap M_{t+1}`$ shortens to an admissible trial at $t$, since it contains the corresponding translate of $`\mathcal T_t`$. The sum is admissible at $t+1$ since $I$ is an ideal. By [exact submodularity (5)](../2026-12-23/a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion) and the fixed padding cost $\ln q+1/2$, adjoining $U$ cannot increase the minimum. The greatest-rank choice forces inclusion. A proper enlargement at unchanged rank would strictly lower the cost by the log index.

Let $`W_t`$ be the rational span of the remainders of $`M_t`$ in $\mathbb Q(\alpha)$. We have $`W_{t+1}\supseteq W_t+\alpha W_t`$. If $`W_t`$ is nonzero and proper this increases dimension, since any nonzero element times $1,\alpha,\ldots,\alpha^{d-1}$ is a rational basis. Consequently we have two possibilities.

* If $`W_{v-d}\ne0`$, then $`W_v=\mathbb Q(\alpha)`$, so $`M_v`$ has full rank. The minimum is $\ln N$ since the full lattice $`\Lambda_v`$ has index $N$ and the weighted cost at full rank is log covolume.
* If $`W_{v-d}=0`$, then $`M_{v-d}=\mathcal T_{v-d}`$. The remainder cube at $v$ contains that at $v-d$. Thus (4) gives the lower bound $\ln Z(v-d)+d\ln q-O(d)$ at $v$ by complementary minors.

To compare the two widths, $`f(t)=\mathcal H_t(\mathcal T_t)`$ is nonnegative and concave for integers $t\ge d$. Indeed the sum of the two translates in width $t+1$ is the full shift lattice and their intersection is the shift lattice at $t-1$ with two zero places. Apply submodularity, canceling the padding costs. Also $\ln Z(t)\le f(t)\le\ln Z(t)+d/2$. Concavity from $t=d$ gives

~~~math
        f(v)-f(v-d)\le \frac{d}{v-d}f(v).
~~~

This proves (3) in both cases.

## Applying the volume bound to ordinary words

Return to the hypotheses of (1). We have $\ln Z(v)\ll v$ for $v\ge C X/s$. In fact $d=o(X/s)$, and the [excess bound (8)](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#excluding-the-other-nontorsion-factors) gives $`E_P(n)\ll X`$. By concavity $`E_P(v)\ll(1+v/n)X`$. Complementary minors and Cauchy–Binet now give

~~~math
           \ln Z(v)\le vH+E_P(v)+\tfrac12\ln\binom vd\ll v .
~~~

Thus the error in (3) is $O(d)$. Apply the [uniform image formula (3)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) to the identity and to reduction modulo $I$. This gives the first line of (1), as well as $`\ln |B|=S_v+d\ln q+O(R)`$.

For the second line, if $M$ points in $B$ have the same residue, they lie in a translate of $qK(v)$. Add $qK(v)$ at each point. Every point of $qK(v)$ modulo $I$ gives at least $M$ distinct lifts in a common translate of $2qK(v)$ after applying the common residue shift. Integrating these multiplicities gives

~~~math
                         M\,V_I(qK(v))\le 2^d q^d Z(v).
~~~

Use (3) for the upper bound and $`M_{\max}\ge\max(1,|B|/N)`$ for the reverse inequality. This proves (1).
