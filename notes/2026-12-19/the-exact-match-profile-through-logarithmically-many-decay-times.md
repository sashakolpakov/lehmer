# The exact match profile through logarithmically many decay times

Suppose small positive log measures occur. For the actual integer matches in a prime cycle we obtain a relative asymptotic formula throughout $mH\le c\ln(1/H)$ for a fixed absolute $c>0$. It applies to any number of expanding roots. The formula gives the exponent $\pi/8$ on a range of spectra and quantifies when the exponent doubles. It includes the [selected near-minima at their original bit length](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#binary-counts-and-the-theorem).

The main step is a comparison of two paths with a prescribed difference. Their midpoint can be kept under control by changing the probabilities of one shared binary word. This permits taking relative errors even on events whose probability tends to zero as a power of $H$.

## Statement for the finite counts

Use the [integer counts](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question) $J(m), D=D(1)$ at an odd prime $p$ of bit length $n$, with $\ell=n+1$. Suppose a reciprocal algebraic unit $\beta$ of degree $d$ and positive log Mahler measure $H\to0$ reduces to $y$ and

~~~math
    \ell H+d\ln(10\ell)<\ln p,\qquad
    h_0=-\ell^{-1}\ln(N_\ell(0)/4^\ell)\le H+H^{5/4}.                \tag{1}
~~~

Here $N_\ell(0)$ counts returning pairs. These conditions hold at all sufficiently large admitting primes for each unit by [counting in the embeddings](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length). They also hold along the selected near-minima. Indeed [their estimates (5)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) at $n=2^j$ give $d\ln n=o(n)$ and $h_0\le H+O(H/j+1/n)$ with $H\gg(\ln j/j)^3$. The norm test in (1) gives order at least $n$ and identifies all signed returns and all matches with signed displacements of width at most $n$ on the order $\mathbb Z[\beta]$.

Take the real [embedding coordinates](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time) $X(x)=(Z(x),W(x))$ and contraction $A$, with columns $b,c$ and $\gamma=e^{-H}$ as there. In particular, with star denoting transpose,

~~~math
 \begin{gathered}
    AA^*=I-bb^*,\qquad A^*A=I-\gamma^2cc^*,\qquad
    A^*b=\gamma^2 c,\qquad A^{-1}=A^*+cb^*,
    \\ \|b\|^2=1-\gamma^2,\qquad c=A^{-1}b,\qquad
    X(\beta^i)=(A^{-i}c,-A^i b)=d_i .
 \end{gathered}
~~~

For $u=mH$ define the two matrices with $m$ columns and their combined Gram matrix

~~~math
         F=(A^{-i}c)_{0\le i\lt m},\qquad G=(A^i b)_{0\le i\lt m},
                  \qquad K=F^*F+G^*G .
~~~

**Theorem.** For some absolute $c_0>0$, uniformly in $1\le m\le n$ with $u\le c_0\ln(1/H)$,

~~~math
  \boxed{\begin{aligned}
      D&=2\sqrt{H/\pi}+O(H^{5/8}),
      \\ J(m)&=(1+o(1))\frac2\pi\int_0^{\pi/2}
         \det\left(I+\frac{K}{4\sin^2\theta}\right)^{-1/2}d\theta .
  \end{aligned}}                                                       \tag{2}
~~~

Let $r_i$ be the negative logs of the singular values of $A^m$. They are nonnegative with sum $u$. In this range the following consequences hold.

* Always $J(m)\ge(1/2-o(1))e^{-u}$. For $u\to\infty$, the condition $-\ln J(m)\sim u$ holds exactly when $\sum_i(1-e^{-2r_i})=o(u)$.
* If $\max_i r_i\le1/4$, then

~~~math
   \boxed{\displaystyle
      J(m)\gg\frac{1}{\sqrt{1+u}}
              \exp\left(-\frac{\pi}{8}mD^2+
                                 \frac1{40}\sum_i r_i^2\right).}       \tag{3}
~~~

Thus the [critical exponential lower bound](a-square-root-test-for-matches-at-every-large-block-length.md#a-single-coefficient-in-the-exponential-bound) holds with a fixed positive prefactor when also $\sum_i r_i^2\ge20\ln(1+u)$. At the other extreme, if $u\to\infty$ and $\sum_i r_i^2=o(1)$, then

~~~math
         \sqrt{mD^2}\,\exp\left(\frac{\pi}{8}mD^2\right)J(m)
                        \longrightarrow \frac{2\sqrt2}{\pi}.         \tag{4}
~~~

No decomposition into independent residue classes is required for (4). The [final section](#the-exact-threshold-when-each-singular-value-stays-near-one) gives the exact condition $\sum_i r_i^2\ge2\ln u-O(1)$ for a fixed prefactor at $\pi/8$ if $u\to\infty$ with $(\max r_i)\ln u=O(1)$. In the range of (2) we can take $`c_0<1/4`$, so $D=o(J(m))$ throughout.

## The state law and the two path comparisons

Use the [stationary clock](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words) with uniform phase $s$ modulo $\ell$ and lifted reading $x$. Let $\mu(s,x)$ be the joint law and $\nu(s,x)$ the joint law conditioned on the incoming digit being zero. By the [omitted-site count (4)](exact-matching-asymptotics-at-salem-cuts.md#one-probability-on-the-clock-and-the-lifts), for a list $\xi$ of independent signed digits of law $p_a=(1/4,1/2,1/4)$ on $-1,0,1$, indexed by the exponents contributed, we have

~~~math
 \begin{gathered}
     [\xi]=\sum_{i\lt m}\beta^i\xi_i,\qquad t=X([\xi]),
     \\ J(m)=\mathbb E_\xi\sum_{s,x}\min(\nu(s,x),\nu(s,x+[\xi])).
 \end{gathered}                                                       \tag{5}
~~~

In the forward or reverse orientation the active coordinate $Y$ is respectively $Z$ or $W$. It follows $Y'=A^{-1}Y+ca$ under the corresponding step with label $a$. For the true conditional probabilities $q_a$ write $v=q_1-q_{-1}$, $r=q_1+q_{-1}$. The [entropy remainder (2)](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words) gives, with $\varepsilon=H^{5/4}$,

~~~math
      \mathbb E_\mu\left((v+b^*Y)^2+(r-1/2)^2+v^4\right)
                 \ll\varepsilon,\qquad \|\mu-\nu\|_1\ll\sqrt\varepsilon .
                                                                         \tag{6}
~~~

The last bound uses the reverse zero probability divided by its mean, which is at least half. Replacing $\nu$ by $\mu$ in (5) costs $O(\sqrt\varepsilon)$.

Set $`w=b^*Y`$ and use the [auxiliary kernel](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#independent-digit-paths-and-the-conditional-path) on the entire order, with probabilities proportional to

~~~math
       p_a\exp(-2a\gamma^{-2}\bar w-a^2\|c\|^2),
                  \qquad \bar w=\max(-1/4,\min(w,1/4)).
~~~

The mean one-step relative entropy from the true to the auxiliary law is $O(\varepsilon)$ by (6) and the calculation at the link. For $`|w|\le1/4`$ the log ratio of an auxiliary probability to $p_a$ is

~~~math
       H+\|Y\|^2-\|Y'\|^2+O(H^2+Hw^2+w^4),                           \tag{7}
~~~

by the Taylor expansion of the normalizer there and the squared norm identity for $A^{-1}$.

For a path from $z$ at phase $s-m$ to $x$ at phase $s$ with list $a$, write $R_f,R_b$ for its forward and backward auxiliary label probabilities relative to $p(a)=\prod_i p_{a_i}$. We have

~~~math
      \sum_{s,x,a}p(a)
       \left|\mu(s-m,z)R_f-\mu(s,x)R_b\right|
                  \ll\sqrt{m\varepsilon},\quad
                    z=\beta^{-m}(x-[a]).                             \tag{8}
~~~

In fact both terms with $p(a)$ included are within $O(\sqrt{m\varepsilon})$ in total variation of the same true path law by the chain rule and Pinsker. For fixed $a$ the endpoint change of variables is a bijection on the order.

## Estimates for the stable recursions

We record some dimension-independent bounds for use below. A random vector $V$ will be called subgaussian here if $`\mathbb E\exp(h^*V)\le\exp(C\|h\|^2)`$ for all real $h$, with an absolute $C$. The following vectors are subgaussian.

* The two components of $X(x)$ under $\mu$, also at fixed phase. Indeed the zero total gives $Z$ as minus a sum of future digits with columns $A^i b$ starting at $i=0$. The past gives $W$ as minus such a sum over the preceding digits including the incoming digit. In either case the coefficient map has norm at most one by telescoping $`AA^*=I-bb^*`$. Apply the [return moment estimate (4)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#the-entropy-of-a-return-and-its-linear-forms). The joint vector is subgaussian by Cauchy–Schwarz.
* The independent signed list $\xi$ and any list of uniformly bounded martingale differences, by successive conditional exponential bounds.

For a fixed linear map $B$ of bounded operator norm and squared Hilbert–Schmidt norm $O(u)$, and for $L\ge1+u$,

~~~math
        \Pr(\|BV\|>C_1\sqrt L)\ll e^{-b_1 L}                           \tag{9}
~~~

with suitable absolute constants. Indeed average the defining inequality with $`h=\delta B^*g`$ for a standard normal $g$ and small fixed $\delta$. The Gaussian integral yields $`\mathbb E\exp(\delta^2\|BV\|^2/2)\le\exp(O(u))`$ by diagonalization. If each row has norm $O(\sqrt H)$, the maximum entry is $O(\sqrt{HL})$ except with probability $O(m e^{-b_1 L})$ for $m$ rows. We will use instead the threshold $H^{1/3}$ for this maximum, at cost $O(m\exp(-b_2 H^{-1/3}))$.

Here are the maps to which we apply these facts. The rows $`b^* A^j`$ or $`b^*(A^*)^j`$ on any length-$`m`$ interval of nonnegative $j$ give matrices of bounded operator norm and squared Hilbert–Schmidt norm $O(mH)$. Indeed telescope $`AA^*=I-bb^*`$ for the second list. For the first use $`b^*A^j=\gamma^2 c^*A^{j-1}`$ for $j\ge1$ and telescope $`A^*A=I-\gamma^2cc^*`$. Each row has norm $O(\sqrt H)$.

Also put $`\omega_j=b^*A^j b`$ for $j\ge0$. Convolution on $m$ sites with the one-sided sequence $\omega_j$ or its reversal has bounded operator norm and squared Hilbert–Schmidt norm $O(mH)$, with row norms $O(\sqrt H)$. In fact $`\sum \omega_j^2\le\|b\|^2`$ by the same telescoping and the [Blaschke identity](transport-of-the-perron-law-through-an-inverse-decay-time.md#the-approximation-at-one-edge) gives $\sum_{j\ge0} \omega_j z^j=1-\gamma B(z)$ with $`|B|=1`$ on the circle. The same bounds hold after deleting the first term and shifting indices, in particular for the sequence $`b^*(A^*)^j c=\gamma^{-2}\omega_{j+1}`$.

## Driving the midpoint of two paths

Fix $L=\delta_0\ln(1/H)$ for a small absolute $\delta_0>0$, with $1+u\le L$. The constants in the estimates below are independent of $\delta_0$. We sample $(s,x)$ from $\mu$ and $\xi$ independently. Only the range $`\|t\|\le\sqrt L`$ will require a comparison of paths.

The reference law for the two lists at each site uses three independent fair bits $B_j,C_j,D_j$ with

~~~math
       a_j^-=B_j-C_j,\qquad a_j^+=D_j-C_j,\qquad
                  \xi_j=D_j-B_j .
~~~

Use the conditional law of these triples given $\xi$. Both endpoints $x^-=x$ and $x^+=x+[\xi]$ lead backwards to the same $z$ at distance $m$ under their respective lists. In reverse order the digits are used starting with exponent zero. Denote the midpoint of the two coordinate vectors at reverse time $j$ by $(Z_j,W_j)$ and their difference by $(\Delta Z_j,\Delta W_j)$. Put $e_j=(B_j+D_j)/2-C_j$. The midpoint starts at $X(x)+t/2$ and evolves by

~~~math
       W_{j+1}=A^{-1}W_j+c e_j,\qquad Z_{j+1}=A Z_j-b e_j .           \tag{10}
~~~

The difference follows the same equations with digit $\xi_j$ instead of $e_j$. It starts at $t=(t_+,t_-)$ and ends at zero. Thus

~~~math
    b^*\Delta W_j=-\sum_{i\ge j}\omega_{i-j}\xi_i,\qquad
    b^*\Delta Z_{j+1}=b^* A^{j+1}t_+
                              -\sum_{i\le j}\omega_{j-i}\xi_i .             \tag{11}
~~~

We now change the conditional law of the triples. At step $j$ let $`w_j=b^*W_j`$ and use probability $1/2+\bar w_j$ for $C_j=1$, leaving $(B_j,D_j)$ at its original conditional law independently of that bit. Here $\bar w_j$ uses the clipping in (7). Since the conditional mean of $(B_j+D_j)/2$ given $\xi_j$ is $1/2$, the variables $\eta_j=e_j+\bar w_j$ are bounded martingale differences given $(s,x,\xi)$ and the past of the construction. While clipping has not occurred,

~~~math
   W_{j+1}=A^*W_j+c\eta_j,\qquad
   Z_{j+1}=A Z_j+b(w_j-\eta_j).
~~~

Under this changed law, outside an event of probability $O(e^{-b_3 L})$ on $`\|t\|\le\sqrt L`$, all the following properties hold with absolute constants.

1. There is no clipping. The active scalars of both paths in both directions have sums of squares $O(L)$ and maxima $O(H^{1/3})$.
2. For each component $Y=Z,W$, the difference of squared norms of its initial and terminal values on either path has magnitude $O(L)$.
3. The density of the changed triple law relative to the reference conditional law is at most $e^{C_2 L}$.

To prove the first assertion, solve the displayed stable recursions using the bounded innovations even if a later clipping would occur. The computed reverse scalars before the first clipping are

~~~math
             w_j=b^*(A^*)^j W_0+
                     \sum_{i\lt j} b^*(A^*)^{j-1-i} c\,\eta_i .
~~~

The rows and convolutions estimated above give the asserted bounds on these scalars by (9), including the potential first clipping index. The deterministic initial shift $t_-/2$ contributes $O(\sqrt L)$ in Euclidean norm and $O(\sqrt{HL})$ in maximum norm by the row bounds. This excludes clipping. The scalars $`v_j=b^*A Z_j`$ are

~~~math
             v_j=b^* A^{j+1} Z_0+
                             \sum_{i\lt j} \omega_{j-i}(w_i-\eta_i).
~~~

Use (9) for the innovation terms and the unshifted state, and the operator and row bounds for the contribution of the list $w_i$ of norm $O(\sqrt L)$. Thus $v_j$ has the same estimates. The midpoint forward scalar is $`b^*Z_{j+1}=v_j-\|b\|^2 e_j`$. Apply (11) and the same bounds to the difference to finish the first assertion. Here and below the exceptional probability means the probability of failure intersected with $`\|t\|\le\sqrt L`$, with no division by the probability of that event.

For the second assertion, first work with the midpoint. From (10) its squared norm increments are

~~~math
 \begin{aligned}
     \|W_{j+1}\|^2-\|W_j\|^2
         &=\gamma^{-2}(w_j^2+2w_j e_j)+\|c\|^2 e_j^2,
     \\ \|Z_{j+1}\|^2-\|Z_j\|^2
         &=-\gamma^{-2}v_j^2-2v_j e_j+\|b\|^2 e_j^2 .
 \end{aligned}
~~~

Insert $e_j=\eta_j-w_j$. All terms sum to $O(L)$ by the first assertion and $mH\le L$, except the martingale terms. For either predictable list $a_j=w_j,v_j$, the probability of $`|\sum a_j\eta_j|>C L`$ while $\sum a_j^2\le C' L$ is $O(e^{-b_4 L})$ by the conditional exponential inequality for bounded martingale differences. The endpoints of the two paths agree at time $m$. At time zero the differences of squared norms from those of the midpoint are $O(L)$ except with probability $O(e^{-b_5 L})$ by applying the subgaussian bound to the inner products of $Z(x),W(x)$ with the fixed displacement components at each fixed $\xi$. This proves the second assertion.

Finally the log density of the changed law is

~~~math
       \sum_j\ln(1+2\bar w_j(2C_j-1))
         \le 4\sum_j\bar w_j^2+
                       2\sum_j\bar w_j(2C_j-1-2\bar w_j).
~~~

The last term is another martingale sum of the same type. This proves the third assertion.

## Matching after changing the path law

Write $x^\pm$ for the endpoints at phase $s$ as above and let $M_z=\mu(s-m,z)$, $M_\pm=\mu(s,x^\pm)$. On the good event just proved, (7) summed along either path gives

~~~math
 \begin{aligned}
       |\ln R_f^\pm|+|\ln R_b^\pm|&\ll L,
       \\ \ln(R_f^\pm/R_b^\pm)&=
            \|X(z)\|^2-\|X(x^\pm)\|^2+O(H^{1/2}).
 \end{aligned}                                                       \tag{12}
~~~

Indeed the sum of fourth powers is $O(H^{2/3}L)$, and the forward and backward $mH$ terms cancel. Let $`\Delta=2t^*X(x)+\|t\|^2`$ and $a_\pm=R_f^\pm/R_b^\pm$. Thus $a_+/a_-=\exp(-\Delta+O(H^{1/2}))$ and this ratio is at most $e^{C L}$. By the triangle inequality,

~~~math
   \left|\min(M_-,M_+)-M_-\min(1,e^{-\Delta})\right|
        \ll e^{C L}\sum_{\pm}|M_z R_f^\pm-M_\pm R_b^\pm|
                     +H^{1/2} M_- .                                  \tag{13}
~~~

In fact first replace $M_+$ by $(a_+/a_-)M_-$, estimating each endpoint relative to $M_z$. Then use the Lipschitz bound for $\min(1,e^v)$.

Sum over $s,x$ and average over the lists with the changed law, on the good event with $`\|t\|\le\sqrt L`$. For the first term of (13) dominate the changed law by $e^{C_2 L}$ times the reference law. In that law each list separately has distribution $p(a)$. For the plus term change $x$ to $x^+$ at fixed lists. Equation (8) now bounds the total contribution by $O(e^{C_3 L}\sqrt{m\varepsilon})$. On the exceptional event with $`\|t\|\le\sqrt L`$ bound the left side by $M_-$, giving cost $O(e^{-b_3L})$. The changed law can be used because the left side depends only on $s,x,\xi$ and the marginal law of $\xi$ is unchanged.

For $`\|t\|>\sqrt L`$ the true match is $O(e^{-b_6 L})$ uniformly in the displacement. Indeed at one endpoint the projection onto the unit direction of $t$ has absolute value at least $`\|t\|/2`$, so use the subgaussian bound for $\mu$ on both tails. The proposed match has the same bound by splitting at $`t^*X(x)=-\|t\|^2/4`$. It follows from (5) that

~~~math
          J(m)=\mathbb E_{\mu,\xi}\min(1,e^{-\Delta})
                     +O(e^{C_3 L}\sqrt{m\varepsilon}+e^{-b_7L}) .     \tag{14}
~~~

In particular choosing $\delta_0$ small enough gives error $O(H^{b_8})$ for a fixed $b_8>0$, since $m\varepsilon\le L H^{1/4}$.

## Two Gaussian replacements

For clarity we give the precision needed for the stationary linear terms. The [joint innovation representation](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#normal-approximation-conditional-on-the-cut) uses

~~~math
   \mathcal X=\sum_{j\ge1}K_0^{j-1}d_0\,\zeta_{-j},\qquad
   K_0=\begin{pmatrix}A^*&0\\bb^*&A\end{pmatrix},
                     \qquad I-K_0K_0^*=\gamma^2 d_0d_0^* ,
~~~

where $\zeta$ are the forward digit innovations. They are bounded martingale differences with conditional variance differing from $1/2$ in first norm by $O(\sqrt\varepsilon)$ by (6). The [scalar projection estimate (6)](a-power-saving-test-using-only-matches-between-binary-subsets.md#a-quantitative-comparison-for-the-scalar-projection) gives

~~~math
        \|d_i^*(X-\mathcal X)\|_2\ll \sqrt\varepsilon\, e^{iH}
                         \qquad (i\ge0).
~~~

Indeed the two initial projection errors there are now $O(\sqrt\varepsilon)$ by (6), and the identical iteration costs $O(e^{iH})$. Thus the mean square error after multiplication by $`t^*`$ is $O(m\varepsilon e^{2u})$ by centering the independent digits.

For any fixed vector $l$, the coefficients of $`l^*\mathcal X`$ have squared sum $`\gamma^{-2}\|l\|^2`$ by telescoping, and maximum $`O(\sqrt H\|l\|)`$. For a one-Lipschitz function of this scalar, replacing it by a normal of variance $`\|l\|^2/2`$ costs at most

~~~math
 C\left(\rho+\rho^{-1}\sqrt\varepsilon\,\|l\|^2
            +\rho^{-2}\sqrt H\,\|l\|^3+H\|l\|\right)                 \tag{15}
~~~

for $`0<\rho<1`$. Smooth the function on scale $\rho$, giving second and third derivative bounds $O(\rho^{-1})$ and $O(\rho^{-2})$. Replace innovations from latest to earliest by independent normals of variance $1/2$. Conditional centering cancels the linear terms, and the variance and third moment errors give the two middle terms. Finite truncations suffice by convergence in second norm. The last term adjusts $\gamma^{-1}$ to one in the standard deviation.

We can now check the formula for $D$. At an omitted site the [unit displacement identity](the-individual-and-averaged-drops-on-the-same-ordinary-cuts.md#resolving-the-unit-displacement) expresses $\nu(s,x+1)/\nu(s,x)$ as $(r+v)(r'-v')/((1-r)(1-r'))$ with forward probabilities at the departure and reverse probabilities at the destination. Under $\nu$ the two endpoints each have density at most two relative to the stationary law at that endpoint. Off a set of $\nu$-mass $O(\varepsilon)$ the four deviations from $v=v'=0$, $r=r'=1/2$ are at most $1/10$ by (6). Taylor expansion there gives the ratio $1+2(v-v')$ up to first norm error $O(\sqrt\varepsilon)$, and by (6)

~~~math
           v-v'=-\gamma^2 c^* Z(x)+b^*W(x)+O_{L^2}(\sqrt\varepsilon).
~~~

Thus $`D=2\mathbb E_\mu(d_0^*X)_++O(\sqrt\varepsilon)`$. Here one uses the positive part of one minus the ratio, bounded by one. The linear term on the exceptional set and the replacement of $\nu$ by $\mu$ cost $O(\sqrt\varepsilon)$ by Cauchy–Schwarz, the subgaussian bound and $`\|d\nu/d\mu-1\|_2\ll\sqrt\varepsilon`$ from (6). The projection estimate and (15) with $l=d_0/\sqrt H$ and $\rho=H^{1/6}$ give the first line of (2), since $`\|d_0\|^2=4H+O(H^2)`$.

Apply (15) at fixed $\xi$ on $`\|t\|\le\sqrt L`$, using $l=t$ and $\rho=H^{1/8}$ for the two-Lipschitz function in (14). The replacing normal gives expectation $`2\Phi(-\|t\|/\sqrt2)`$ by completing the square, with $\Phi$ the standard normal distribution function. The same tail bound as in (14) permits extending this answer over all $t$. With $\delta_0$ small the absolute error is bounded by a fixed positive power of $H$.

Finally replace each $\xi_i$ in $t=\sum_i d_i\xi_i$ by an independent normal of variance $1/2$. The function

~~~math
               z\mapsto2\Phi\left(-\sqrt{\|z\|^2+\rho^2}/\sqrt2\right)
~~~

approximates the needed test within $O(\rho)$ and has third directional derivatives in unit directions bounded by $O(\rho^{-2})$, by differentiation along a line. Matching the first two moments therefore gives total error

~~~math
     O\left(\rho+\rho^{-2}\sum_{i\lt m}\|d_i\|^3\right)
               \ll \rho+\rho^{-2}\sqrt H\,u e^{3u}.
~~~

Take $\rho=H^{1/8}$ again. For $u\le L$ and $\delta_0$ small this costs another positive power of $H$.

For $a\ge0$, the identity

~~~math
              2\Phi(-a)=\frac2\pi\int_0^{\pi/2}
                                  e^{-a^2/(2\sin^2\theta)}d\theta
~~~

follows in polar coordinates for two independent standard normals by testing the absolute first coordinate. Integrating the normal displacement gives exactly the determinant integral in (2). We have obtained an additive error $O(H^{b_9})$ for some fixed $b_9>0$ when $1+u\le L$.

## Relative errors and the exponents

Write $\mathcal J$ for the integral with its factor $2/\pi$. The [two complementary matrices](an-abel-variance-bounded-below-for-ordinary-subset-sums.md#the-determinant-and-two-complementary-matrices) $`F^*F,G^*G`$ have eigenvalue lists $e^{2r_i}-1,1-e^{-2r_i}$, respectively, suppressing zero padding. For positive semidefinite matrices $P,Q$, one has $\det(I+P+Q)\le\det(I+P)\det(I+Q)$ by factoring out the first determinant. Thus for $\sin^2\theta\ge1/2$ the determinant in (2) is at most $e^{2u}$ because, for $a=e^{2r_i}\ge1$,

~~~math
                         (1+a)(3-1/a)/4\le a .
~~~

Consequently $\mathcal J\ge e^{-u}/2$. Choose $`c_0<\min(\delta_0/2,b_9/2,1/4)`$. The additive error is now $o(\mathcal J)$, proving (2) and its first lower bound.

For more precision let $\lambda_j$ be the eigenvalues of $K$, and put

~~~math
       \Psi=\tfrac12\ln\det(I+K/4),\qquad
       a_j=\lambda_j/(4+\lambda_j),\qquad
       M=\sum_j a_j,\qquad B=\sum_i(1-e^{-2r_i}).
~~~

The substitution $v=\cot\theta$ gives

~~~math
 \begin{aligned}
       e^\Psi\mathcal J&=\frac2\pi\int_0^\infty
                 \frac{\prod_j(1+a_j v^2)^{-1/2}}{1+v^2}\,dv
             \\ &\asymp (1+M)^{-1/2}.
 \end{aligned}                                                       \tag{16}
~~~

For the lower bound use $0\le v\le1/\sqrt{1+M}$. For the upper bound use $\ln(1+a_jv^2)\ge a_j\ln(1+v^2)$ by concavity. When $M\to\infty$, the right hand integral with its prefactor is asymptotic to $\sqrt{2/(\pi M)}$. Indeed substitute $v=w/\sqrt M$, giving the pointwise product limit $e^{-w^2/2}$ since $\sum a_j^2\le M$. The preceding upper bound gives the integrable majorant $(1+w^2/4)^{-2}$ for $M\ge4$.

Moreover $B/4\le M\le 5B/4$. The lower bound uses $`K\ge F^*F`$ in the trace and the eigenvalues of $`F^*F`$. Their own contribution to this trace is between $B/4$ and $B$. Adding $`G^*G`$ increases it by at most $`\mathop{\mathrm{tr}}(G^*G)/4=B/4`$ by eigenvalue monotonicity and the derivative bound for $x/(4+x)$. Also

~~~math
                        u-CB\le\Psi\le u-B/4 .
~~~

For the lower bound use $`F^*F`$ alone and $\ln(1-3z/4)\ge-Cz$ on $[0,1]$. For the upper bound use the determinant product inequality with

~~~math
       \frac{(3+a)(5-1/a)}{16a}=1-z/2-3z^2/16,\qquad
                   a=e^{2r_i},\quad z=1-1/a .
~~~

Together with (16) this proves the criterion for $-\ln J(m)\sim u$.

If every $r_i\le1/4$, write $x=e^{r_i}\le4/3$. Then

~~~math
       x-\frac{(3+x^2)(5-1/x^2)}{16}
          =\frac{(x-1)^2(-5x^2+6x+3)}{16x^2}
                    \ge x r_i^2/20.
~~~

Thus $\Psi\le u/2-\sum_i r_i^2/40$ by the determinant product bound. Since $M\le5B/4\le 5u/2$ and $\pi mD^2/8=u/2+o(1)$ by (2), this proves (3).

In the same spectral range $`\mathop{\mathrm{tr}}K=4u+O(\sum_i r_i^2)`$ and $`\mathop{\mathrm{tr}}K^2\ll\sum_i r_i^2`$ by the two eigenvalue lists and the triangle inequality in Hilbert–Schmidt norm. Hence $\Psi=u/2+O(\sum_i r_i^2)$ and $M=u+O(\sum_i r_i^2)$. Equation (16) gives (4) with its exact constant. More generally if $u\to\infty$ and $\max r_i\le1/4$, the expression in (4) stays bounded exactly when $\sum_i r_i^2$ does, by (3) and these trace estimates.

## The exact threshold when each singular value stays near one

Write $q=\max_i r_i$ and $E=\sum_i r_i^2$. For $q\to0$ and $u\to\infty$ in the range of (2), we have the sharper estimate

~~~math
   \boxed{\displaystyle
     \ln\left(\frac{\pi}{2\sqrt2}\sqrt{mD^2}\,
                  e^{\pi mD^2/8}J(m)\right)
                     =\frac E4+O(qE)+o(1).}                          \tag{17}
~~~

In particular, if $q\ln u=O(1)$, a fixed positive lower bound on
$e^{\pi mD^2/8}(J(m)+D)$ along such a sequence holds **if and only if**

~~~math
                           E\ge2\ln u-O(1).
~~~

Indeed $mD^2\sim4u/\pi$, and for $E\le4\ln u$ the error $O(qE)$ is bounded. For larger $E$ the bound holds directly from (17). If $q\to0$ and $`E\to E_0<\infty`$, the limit in (4) is multiplied by $e^{E_0/4}$.

To prove (17), put $`P=F^*F`$, $`Q=G^*G`$. There is an upper triangular $T$ with diagonal $\gamma^{-1}$ such that

~~~math
                P=T^*T-I,\qquad Q=I-(T^{-1})^*T^{-1}
                                      =(T^{-1})^*P T^{-1}.            \tag{18}
~~~

In fact take the triangular matrix constant on diagonals with $`j`$th superdiagonal $`\gamma^{-1} b^*A^{-j} b`$ for $j\ge1$. Its inverse has diagonal $\gamma$ and $`j`$th superdiagonal $-\gamma^{-1}\omega_j$. This follows from the [reciprocal series (7)](the-first-translation-drop-measures-the-largest-root.md#two-bounds-on-the-growth-of-a-single-direction) and $\sum_{j\ge0}\omega_jz^j=1-\gamma B(z)$, since $\gamma^{-1}(1-\omega_0)=\gamma$ with $`\omega_0=b^*b`$.

For any real list $a$ run the forward recursions from zero in descending order of the indices. On the first component the squared norm increment under $Z\mapsto A^{-1}Z+c a_i$ is

~~~math
                     \gamma^{-2}(a_i+b^*Z)^2-a_i^2
                                   =((Ta)_i)^2-a_i^2 .
~~~

On the second component the squared norm increment under $W\mapsto A W-b a_i$ is

~~~math
                       a_i^2-\gamma^2(a_i+c^* W)^2
                                   =a_i^2-((T^{-1}a)_i)^2 .
~~~

The two final vectors are $Fa,-Ga$, giving (18). In particular,

~~~math
  \begin{aligned}
       \|T^{-1}-I\|_{\rm HS}^2
         &=2m(1-\gamma)-\mathop{\mathrm{tr}}Q
           =2E+O(qE+mH^2),
       \\ \gamma^{-2}\sum_{j=1}^{m-1}(m-j)\omega_j^2
         &= m(1-\gamma^2)-\mathop{\mathrm{tr}}Q
           =2E+O(qE+mH^2).
  \end{aligned}                                                       \tag{19}
~~~

Here $`\mathop{\mathrm{tr}}Q=\sum_i(1-e^{-2r_i})=2u-2E+O(qE)`$. The second identity gives a scalar way to test the threshold. In the condition above with $q\ln u=O(1)$ one can equivalently require the left side of the second line to be at least $4\ln u-O(1)$, by the same split at $4\ln u$.

Since $P\ge0$, (18) gives $`\|T^{-1}\|\le1`$. Also $`\|P\|=O(q)`$ and $`\|T^{-1}-I\|_{\rm HS}\ll\sqrt E`$ by (19) and $1-\gamma\le H$. Thus

~~~math
            \|Q-P\|_{\rm HS}\ll q\sqrt E .
~~~

The identity $K=2P+(Q-P)$ now gives $`\mathop{\mathrm{tr}}K^2=16E+O(qE)`$, using $`\mathop{\mathrm{tr}}P^2=4E+O(qE)`$. Also $`\mathop{\mathrm{tr}}K=4u+O(qE)`$ by cancellation of the quadratic terms, and $`\|K\|=O(q)`$. Taylor expansion yields

~~~math
        \Psi=\frac18\mathop{\mathrm{tr}}K-\frac1{64}\mathop{\mathrm{tr}}K^2
                         +O(qE)=\frac u2-\frac E4+O(qE).
~~~

Finally $M=u+O(E)\sim u$ since $E\le qu$. Insert this expansion in (16) and use (2) to obtain (17).

This identifies a condition on the entire spectrum for a critical lower bound in a class of sequences. It leaves open their existence at arbitrarily small $H$, and does not establish the critical lower bound in general.
