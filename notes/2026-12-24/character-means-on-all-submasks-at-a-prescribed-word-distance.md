# Character means on all submasks at a prescribed word distance

## Uniform moments with a local distance condition

Take an odd prime $p$, a nonzero $x$ modulo $p$, and let $d$ be the largest number of positions with distinct binary subset sums among $1,x,\ldots,x^{n-1}$. Put $\delta=d/n$. Allow **any** probability distribution $\mu$ on $`\mathbb F_p^\times`$. The sites and their weights are

~~~math
   j=(i,b),\qquad 0\le i\lt n,\quad b\in\mathop{\mathrm{supp}}\mu,\qquad
     a_j=b x^i,\quad w_j=\mu(b).
~~~

In particular $\mu$ concentrated at one gives the ordinary list of powers. The rank parameter $d$ always uses that ordinary list. For a fixed integer $K\ge1$ write

~~~math
 \theta_v=2\pi yv/p,\qquad
 W_j=4u\sum_{k=1}^K\cos\theta_{k a_j},\qquad
 Q_I(c)=\frac{\mathbb E_y\cos\theta_c\exp(\sum_{j\in I}W_j)}
                   {\mathbb E_y\exp(\sum_{j\in I}W_j)}
~~~

with $y$ uniform modulo $p$ and $`0<u\le1`$. For each set $I$ let $`\rho_I(c)`$ be the least number of terms needed to write $c$ as a sum of $`k a_j`$ with $j\in I$ and $`1\le |k|\le K`$. Repetitions are allowed, $`\rho_I(0)=0`$ and the distance is infinite if there is no expression.

Let $J$ be a random mask with independent inclusion probabilities at most $`s w_j`$ at site $j$, where $s\ge0$. We call this a mask of density at most $s$. A mask of density $s$ uses probabilities $`p_j(s)=\min(1,s w_j)`$. Put $\lambda=su/\delta$. For every fixed integer $D\ge1$, every fixed real $q\ge1$ and every $c\ne0$ we have

~~~math
    \boxed{\displaystyle
    \left\|\max_{\substack{I\subseteq J\\ \rho_I(c)\ge D}} Q_I(c)
                       \right\|_{L^q}
                \ll_{D,K,q} \lambda+u^D .}                           \tag{1}
~~~

The maximum over an empty family is zero. No exclusion of short relations on the original list is required. For instance, if $\lambda\le u^D$, for every fixed $A>0$ and $\epsilon>0$ the probability that even one such $I$ has $`Q_I(c)>u^{D-\epsilon}`$ is $`O_{D,K,A,\epsilon}(u^A)`$. This follows by choosing $q\ge A/\epsilon$.

Here is the simultaneous version. Let $B$ be a second independent mask with the same probability bound. Use $`0\le l<D`$ labels $`v_i=k_i a_{j_i}`$, $`j_i\in J\cup B`$, $`1\le |k_i|\le K`$, allowing repetitions. For $I\subseteq J$ require

~~~math
       \rho_I\left(c+\sum_{i\in E}v_i\right)\ge D-l
                                \quad\text{for every }E\subseteq[1,l].
                                                                         \tag{2}
~~~

Let $`H_l(J,B)`$ be the maximum of $`Q_I(c+\sum_{i=1}^l v_i)`$ over these tests, varying both $I$ and the labels. Then

~~~math
        \boxed{\displaystyle
        \|H_l(J,B)\|_{L^q}\ll_{D,K,q} \lambda/u^l+u^{D-l}.}            \tag{3}
~~~

An absolute $C$ suffices for the following explicit bound on the implied constants in both (1) and (3),

~~~math
                     (C K D (q+D))^{C D}.
~~~

When all labels come from $I$ and $`\rho_I(c)\ge D`$, (2) holds automatically by moving the selected labels to the other side. At $l=0$ this proves (1). The estimates are independent of the size of the support of $\mu$. They also allow several **distinct sites with the same multiplier** at each exponent. Take any finite index set $\Omega$ with weights $\mu(\omega)$ summing to one and a map $`\omega\mapsto b(\omega)\in\mathbb F_p^\times`$. Use $`a_{(i,\omega)}=b(\omega)x^i`$, $`w_{(i,\omega)}=\mu(\omega)`$. The proof counts equalities of site indices, and only uses the multipliers through their nonvanishing and the common weighted list at every exponent.

The proof extends the [one-step random tests](near-cubic-pressure-for-every-fixed-digit-alphabet.md#high-moments-on-an-independent-mask). The two extra ingredients are an increasing random bound on the change at one site, and a coloring of maximizing labels shared across several independent samples.

## The first moment

The means $`Q_I(c)`$ are nonnegative by Fourier expansion. They increase under adjoining cosine terms with nonnegative couplings. Indeed the change rate is the covariance of two cosines. For two independent copies of the frequency variable write them as $`y_1=v+w`$, $`y_2=v-w`$, a bijection since $p$ is odd. Twice the covariance times the square of the normalizer is the uniform average of the product of the two cosine differences times the two weights. Each difference is $`-2\sin\theta_c(v)\sin\theta_c(w)`$ for its corresponding label, and each exponential pair in the weight has the form $`\exp(2a\cos\theta_b(v)\cos\theta_b(w))`$, $a\ge0$. Expanding the exponentials gives a sum of squares with nonnegative coefficients.

Write $`Q_{J_1+\cdots+J_k}`$ for the mean with the sum of mask multiplicities. For boundedly many independent masks of densities at most $s$, with any bounded positive integer multiplicities (so a mask can be repeated), uniformly for $c\ne0$,

~~~math
                   \mathbb E Q_{J_1+\cdots+J_k}(c)\ll_K su/\delta .    \tag{4}
~~~

Here the constant also depends on the number of masks and multiplicities. We recall the proof to account for repetitions.

First, for any $b\ne0$ put $`U_b=\sum_{j<n}\cos\theta_{b x^j}`$. Then for any real $v$,

~~~math
                    \ln\mathbb E_y e^{vU_b}\ll nv^2/\delta .
~~~

Indeed on a set of $d$ positions with distinct subset sums, or any multiplicative translate of that list, the integral of the product of $`1+v\cos\theta_{b x^j}`$ equals one by Fourier expansion. For $`|v|\le1/2`$ use $e^{v\cos\theta}\le e^{C v^2}(1+v\cos\theta)$, and for larger $v$ use the trivial bound. Thus the log moment on any such sublist is $O(d v^2)$. Translate the maximizing set of exponents by all shifts from $1-n$ to $n-1$, intersecting each translate with $[0,n)$. Each site is covered $d$ times. Hölder's inequality with equal exponents applied to these $2n-1$ sums proves the estimate.

At every site with $`s w_j\le1/2`$, dominate each independent mask by independent Poisson counts of mean $`2s w_j`$, retaining its multiplicity $m$ by adding $m$ copies for each Poisson arrival. At sites with $`s w_j>1/2`$ take the full multiplicity deterministically. Tilt the joint law by the normalizing integral of the exponential. Both the mean and this integral are increasing in the counts, the latter by Fourier positivity. Thus the tilt can only increase the expectation by positive association, which follows by successive conditioning on independent variables. Averaging the unnormalized density gives an exponential with exponent the sum over sites and masks of

~~~math
                 \begin{cases}
                    2s w_j(\exp(m W_j)-1),&s w_j\le1/2,
                    \\ m W_j,&s w_j>1/2.
                 \end{cases}
~~~

After discarding constant terms, at site $j=(i,b)$ the coefficients are nonnegative and sum to $`O_K(s w_j u)`$ by the exponential series, with constants also depending on multiplicities. Summing over $b$ costs $`O_K(su)`$ at each exponent $i$. This gives a common list of coefficients at frequencies $b' x^i$, $b'\ne0$, since the weight distribution is the same at each exponent.

Shift this list by each $`0\le l<n`$ while replacing the target by $c x^l$, which preserves the mean by a frequency permutation. By monotonicity enlarge the exponent to a common one $V$ with these same coefficients on $[0,2n)$. Thus $n$ times the expectation on the left of (4) is bounded by the mean of $`U_c`$ under $e^V$. For $s>0$ this mean is bounded by $`(su)^{-1}\ln\mathbb E_y\exp(V+su U_c)`$, by convexity and $`\ln\mathbb E_y e^V\ge0`$. Split the double interval into two halves and use Hölder with weights proportional to the nonnegative couplings. Their total is $`O_K(su)`$, so the preceding log moment bound proves (4). At $s=0$ it is immediate.

For the explicit bounds it suffices throughout to take $KDu\le1$. Otherwise (3) follows from $`H_l\le1`$ with factor $(KD)^D$. With this restriction, for at most two independent masks of multiplicities at most $D$ the constant in (4) is $O((KD)^2)$ with an absolute implied constant. Indeed $e^{4mKu}-1\le C m K u$ for $m\le D$, so the total coupling in the Hölder bound is $O(KDsu)$ and enters quadratically.

## A variance estimate with varying increments

For a nonnegative increasing function $F$ of a mask of density $s$ as defined above, suppose $A$ is another nonnegative increasing function and

~~~math
           F(J)-F(J\setminus\{j\})\le A(J)\qquad(j\in J).
~~~

For a power of two $q\ge1$ and any $s\ge0$,

~~~math
     \|F\|_{q,s}\le C q^3\left(\mathbb E_{qs}F+\|A\|_{q,qs}\right).  \tag{5}
~~~

Write $`\Delta_j`$ for the difference between the values with $j$ present and absent. For $q\ge2$ Cauchy–Schwarz by integration between the two values gives

~~~math
     (\Delta_j F^{q/2})^2
       \le\frac{q^2}{4(q-1)}(\Delta_j F)(\Delta_j F^{q-1})
       \le q\Delta_j(A F^{q-1}).
~~~

The last inequality uses the upper-endpoint bound on $`\Delta_j F`$ and monotonicity of $A$. Successive conditioning bounds the variance of $F^{q/2}$ by $`\sum_j p_j(v)(1-p_j(v))\mathbb E_v(\Delta_j F^{q/2})^2`$. We have $`p_j(v)(1-p_j(v))\le v p_j'(v)`$ almost everywhere, including where a probability has saturated. Differentiation of a product expectation sums the expected coordinate differences with weights $`p_j'(v)`$. These expectations are continuous and piecewise polynomial. Hence with $`G(v)=\mathbb E_v(A F^{q-1})`$, almost everywhere

~~~math
      \mathbb E_v F^q\le (\mathbb E_v F^{q/2})^2+ q v G'(v).
~~~

Put $`a=\|A\|_{q,2s}`$ and $`b=\|F\|_{q/2,2s}`$. We can assume $s,a>0$ since the zero cases are immediate. On $[s,2s]$ we have $`G(v)\le a(\mathbb E_v F^q)^{1-1/q}`$ by Hölder. If $G(3s/2)>2a b^{q-1}$, monotonicity implies on $[3s/2,2s]$ that

~~~math
            vG'(v)\ge\frac1{2q}(G(v)/a)^{q/(q-1)}.
~~~

Dividing by $G^{q/(q-1)}$ and integrating gives
$(q-1)G(3s/2)^{-1/(q-1)}\ge a^{-q/(q-1)}\ln(4/3)/(2q)$.
Thus in all cases $G(3s/2)\le a(2b+Cq^2 a)^{q-1}$. Integrating the variance bound against $dv/v$ on $[s,3s/2]$ yields

~~~math
           \|F\|_{q,s}^q\le b^q+C q a(2b+Cq^2 a)^{q-1},
               \qquad \|F\|_{q,s}\le 4b+C' q^2a .
~~~

Iteration halves $q$ and doubles $s$. The total cost on the last mean is at most $q^2$, and each of the $`\log_2 q`$ increment terms costs at most $`C' q^2\|A\|_{q,qs}`$ by monotonicity. This proves (5).

## Averaging after maximizing over independent labels

Take $B$ independent of $J$, each mask of density at most $s$, and use only labels from $B$. Let $F(J,B)$ be the maximum of $`Q_J(c+\sum_i v_i)`$ over $l$ such labels, subject only to $`c+\sum_{i\in E}v_i\ne0`$ for every subtuple $E$. Then

~~~math
        \left\|\mathbb E_J F(J,B)\right\|_{L^q(B)}
       \le C(KD)^2(2Kq^2D)^l\lambda/u^l                      \tag{6}
~~~

Here $q$ is a positive integer and $KDu\le1$. For $l=0$ this is (4). We first prove the first moment for arbitrary $l$. For every feasible tuple, add a copy of each selected site to $J$. The Fourier coefficient at each requested signed frequency from the corresponding factor is at least $2u$ by expansion. Keeping these terms in the numerator and bounding the increase of the denominator gives

~~~math
       Q_{J+lB}(c)\ge (2u e^{-4Ku})^l F(J,B).
~~~

Here $lB$ uses multiplicity $l$ on each of the sites of $B$. We used monotonicity to add any remaining copies. Now apply (4), using $e^{4K u l}\le e^4$. This gives a first moment bound $C(KD)^2\lambda/u^l$ which also holds with any fixed nonzero starting target.

Use $q$ independent copies $`J_1,\ldots,J_q`$ of $J$ with **one shared** $B$. The desired $`q`$th moment is the expectation of $`\prod_{a=1}^q F(J_a,B)`$. We can assume $s\le1/2$ and $l\ge1$, since otherwise (6) follows from (4) or the trivial bound $F\le1$.

For each sample choose the first maximizing tuple in a fixed ordering. Only outcomes with positive product need be considered. Record the signed integer coefficients and the partition of the $ql$ slots according to equality of their site indices, without recording the indices themselves. There are at most $(2Kql)^{ql}$ records. Independently color each site of $B$ uniformly in $[1,q]$. With conditional probability at least $q^{-ql}$ every selected site has color the number of the first sample in which it occurs.

For a fixed record process the samples in order. At sample $a$, slots whose indices have appeared earlier use the indices already chosen. All blocks of the partition first appearing here use sites of color $a$, respecting the recorded equalities and distinctions. Use the recorded coefficients and maximize under the same subtuple conditions, with the same tie rule. If infeasible, assign product zero. On the event just described for this record all original tuples are recovered by induction, since each original maximizer remains among the allowed candidates. Consequently the original product expectation is bounded by $q^{ql}$ times the sum over records of the expected products from this successive rule, with no further restrictions on the outcomes.

Condition on all earlier colors and earlier sample masks. The current color occupies independent sites with probabilities at most $`2s w_j`$ since the unconditional probability of the union of earlier colors at a site is at most $`s w_j\le1/2`$. The current $`J_a`$ is fresh and independent of these sites. The labels already fixed in this sample shift $c$ to another nonzero target, or the sample is infeasible. The remaining $l'\le l$ slots are subject to the nonzero subtuple conditions for that shifted target. Dropping extra restrictions and using the first moment just proved shows that the conditional expected maximum is at most $C(KD)^2\lambda/u^{l'}\le C(KD)^2\lambda/u^l$, also when $l'=0$. Iterating expectations proves (6).

## Moving labels off the tested mask

Write $`H_{l,k}(J,B)`$ for the same maximum as $`H_l`$ but requiring at most $k$ distinct sites among the labels outside $B$. Thus $`H_{l,l}=H_l`$ and $`H_{l,0}\le F(J,B)`$. All these maxima are increasing in both masks because the witness $I$ is allowed to stay unchanged. Set $`H_D=1`$ as an upper bound at the last step.

An insertion into $J$ changes $`H_{l,0}`$ by at most

~~~math
                              4Ku H_{l+1}(J,B)                         \tag{7}
~~~

evaluated with the site present. Indeed take a maximizing witness and remove the site $j$ from $I$ if present. Its distance conditions survive deletion. Along insertion of $j$ the derivative in any one cosine coupling is a covariance. By positivity it is at most the maximum of the two means obtained by appending the label $`\pm k a_j`$, by the cosine product identity and monotonicity. These new tests on the full witness $I$ satisfy (2) at level $l+1$ since $j\in I$ and moving back one label costs at most one in distance. This proves (7).

We now track all constants. Increase $q$ by monotonicity of probability norms to the least power of two at least $\max(q,D)$ and continue to denote it by $q$. For independent masks $J,B$ of densities $s,z$ write $`T_{l,k}(s,z)=\|H_{l,k}\|_q`$ and put $`T_l(s)=T_{l,l}(s,s)`$, $`T_D(s)=1`$. It suffices to use the full probabilities $`p_j(s),p_j(z)`$ by monotonicity. Suppose first $2qs\le1$.

Apply (5) in $J$ conditionally on $B$ with increment bound (7), then take the $L^q(B)$ norm. The first term of (5) is bounded by (6), enlarging the density bound to $2qs$ for $z\le(D+1)s$. The second term uses the joint $`q`$th moment at that enlarged density. Thus

~~~math
    T_{l,0}(s,z)\le C q^3\left[
        (KD)^2(2Kq^2D)^l\frac{2q\lambda}{u^l}
                   +Ku T_{l+1}(2qs)\right].                            \tag{8}
~~~

To pass to $k\ge1$, put $\alpha=D/(D+1)$, fix $v>0$ and let

~~~math
   N(J,B)=\sum_j w_j\mathbf 1_{\{H_{l,k-1}(J,B\cup\{j\})>\alpha v\}}.
~~~

Use another independent mask $B'$ of density $s$. The probability that it misses the indicated sites is at most $e^{-sN}$ conditionally on $J,B$. Thus by monotonicity

~~~math
 \mathbb E\min(1,sN)\le
                   2\Pr(H_{l,k-1}(J,B\cup B')>\alpha v).               \tag{9}
~~~

If $`H_{l,k}>v`$ while $`H_{l,k-1}\le v`$, a maximizing tuple has a label at some $j\in J$ outside $B$. Move that site, including all its repeated occurrences, to the tested mask $`B\cup\{j\}`$. On deleting $j$ from $J$ the witness loses at most $`4Ku H_{l+1}(J,B)`$ by the proof of (7). All its labels remain available and there are now at most $k-1$ distinct sites outside the tested mask. Thus unless $`4Ku H_{l+1}>(1-\alpha)v`$, this $j$ is counted in $`N(J\setminus\{j\},B)`$.

If $`sN(J,B)<1`$, the smaller mask still satisfies this inequality since $N$ is increasing. The ratio of the mask probability with $j$ present to that with $j$ absent is $`s w_j/(1-s w_j)\le s w_j/(1-s)`$. Summing the deletion probabilities over $j$ therefore costs at most

~~~math
            \frac{s}{1-s}\mathbb E[N\mathbf1_{sN<1}]
                            \le 2\mathbb E\min(1,sN).
~~~

The omitted event $sN\ge1$ costs at most $\mathbb E\min(1,sN)$. By (9) and monotonicity we obtain

~~~math
   \Pr(H_{l,k}>v)\le
      7\Pr(H_{l,k-1}(J,B\cup B')>\alpha v)
                          +\Pr(4Ku H_{l+1}>(1-\alpha)v).
~~~

Integrating against $`qv^{q-1}\,dv`$ and taking the $`q`$th root gives for $z\le Ds$,

~~~math
    T_{l,k}(s,z)\le
       7^{1/q}(1+1/D)T_{l,k-1}(s,z+s)+4Ku(D+1)T_{l+1}(2qs).
~~~

Only the density of the second mask increases at each repetition. Since $(7^{1/q}(1+1/D))^D\le7\mathrm e$, iterating at most $D$ times from $z=s$ gives

~~~math
     T_l(s)\le C T_{l,0}(s,(D+1)s)+ C K D^2 u T_{l+1}(2qs).
~~~

## Dependence on distance and moment order

Take $M=C K D q$ for a sufficiently large absolute constant $C$. Combining with (8), for $`l<D`$ and $2qs\le1$ we have

~~~math
          T_l(s)\le M^{12D}\lambda/u^l + M^6 u T_{l+1}(2qs).
~~~

For $2qs>1$ the first term alone suffices. Indeed at $l\ge1$ use $`T_l\le1`$ and $\lambda/u^l\ge s$. At $l=0$ apply (5) with increment bound $4Ku$ by (7), and use $`H_0(J,B)\le Q_J(c)`$ and (4) at density $qs$. The resulting bound is $C' q^3((KD)^2 q\lambda+Ku)$, and $u\le2q\lambda$ in this case. Each step multiplies $\lambda$ by $2q$ and increases $l$ by one. After at most $D-l$ steps we reach this large-density case or $`T_D=1`$. Summing gives

~~~math
                T_l(s)\le M^{21D}(\lambda/u^l+u^{D-l}).
~~~

This proves (3) with the claimed dependence, since the adjusted $q$ is at most twice the sum of its original value and $D$. The result controls the means at one prescribed external frequency and many shifts of it. It does not eliminate short representations of that frequency on the sampled mask.
