# A sparse return test for the ordinary mask threshold

The question here is whether a uniform sample of $M/\ln2$ positions retains the whole log count $M$ up to $o(M)$. We give a sufficient bound on a matrix of cosine covariances when the contracting projection has small fourth moment. We also remove the covariance bound at the cost of testing the effect of a small number of extra observations.

The proof charges the relative entropy of a return twice on disjoint groups of digits. Ordinary digits whose two bit values almost always agree give the first contribution. A second set of sparse digits is used to predict a return on all the sites with appreciable cosine mean. Their rates can be chosen **after** evaluating those means.

## The hypotheses and the covariance test

Use the [selected inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth, with $M$ the log number of binary sums on all $n$ positions. The [lift](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) gives a nontorsion unit $\beta$ with $H=\ln M(\beta)\sim M/n\to0$. Every binary collision lifts, by the norm test there. Work on the character torus of the additive group $\mathbb Z[\beta]$ with Haar probability. Write $c_i=\cos y_i$ for the real part of the character at $\beta^i$, with indices from zero to $n-1$.

Let $\Pi$ be the orthogonal projection in real $\ell^2(\mathbb N_0)$ on the span of real and imaginary parts of $`(z^j)_{j\ge0}`$ for the contracting conjugates $z$. Put

~~~math
   b_k=(\Pi e_0)_k,\qquad
   a=b_0=\sum_{k\ge0}b_k^2=1-e^{-2H},\qquad
   \rho=\frac{\sum_{k\ge0}b_k^4}{a^3}.
~~~

We assume $\rho\to0$. The same argument works with expanding conjugates by reversing the positions and using $\beta^{-1}$. For the projection identity and the norm bound $`\|B\|\le2`$ on the upper triangular matrix $B_{ij}=b_{j-i}\mathbf1_{j\ge i}$ see the [Blaschke calculation](../2026-12-18/the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#a-uniform-fourth-moment-for-weighted-projections). In fact the power series with coefficients $b$ is one minus a scalar of modulus at most one times an inner function. Also $|b_k|\le a$ by contractivity of the left shift on the projection space.

Let $L=\ln2$ and choose a mask $J$ by independent retention with probability $H/L$. Its fair collision probability is $C(J)=\mathbb E\prod_{i\in J}\frac{1+c_i}{2}$. Fix $\delta>0$ small. Write $\mu_J$ for the probability with density proportional to

~~~math
          \exp\left(\delta H\sum_i(c_i-1)\right)
                             \prod_{i\in J}\frac{1+c_i}{2} .
~~~

Let $\Sigma$ be the covariance matrix of the $n$ cosines under this probability and use the Frobenius norm.

**Theorem.** If for arbitrarily small fixed $\delta>0$

~~~math
       \boxed{\displaystyle
           \frac{H\rho}{n}\,\mathbb E_J\|\Sigma\|_F^2\to0,}            \tag{1}
~~~

then for the initial sets $J_k$ of a uniform random permutation, simultaneously for all $0\le k\le n$ in probability,

~~~math
              -\ln C(J_k)=\min(kL,M)+o(M).                           \tag{2}
~~~

It suffices to have $`\mathbb E_J\|\Sigma\|_F^2=O_\delta(n/H)`$ in (1). Below we prove this last bound after a small random observation and state exactly the possible loss in passing back. The fourth moment and covariance hypotheses are additional conditions.


## A return with two groups of auxiliary digits

Allow also a list of additional nonnegative integer counts $K_i$, fixed for now. Give the torus the probability $\mu$ with density proportional to

~~~math
      \exp\left(wH\sum_i(c_i-1)\right)
                       \prod_i ((1+c_i)/2)^{\mathbf1_{i\in J}+K_i},
                       \qquad \delta/2\le w\le\delta .
~~~

Let $D$ be minus the log normalizer and $\Sigma$ the covariance for this law. Write $m_i=\mathbb E_\mu c_i\in[0,1]$, using nonnegative Fourier coefficients. Let $m_i^-$ be the mean after omitting the ordinary factor at $i$ if present, leaving the $K_i$ extra factors unchanged. Fix $0<\eta<1/4$. Put

~~~math
     A=\{i:m_i\ge\eta\},\qquad p=\delta\eta H/2,\qquad
     p_i=\begin{cases}p/m_i&i\in A,\\0&i\notin A.\end{cases}
~~~

At each site use one ordinary independent bit difference for membership in $J$, then $K_i$ extra independent copies. In addition use a difference of two independent Poisson variables of mean $(wH-p_i)/2$ each. Finally use the probe $X_i=N_i^+-N_i^-$ with $N_i^\pm$ independent Poisson variables of mean $p_i/2$. All underlying variables are independent. This is possible because $p_i\le\delta H/2$.

Condition on the sum of all these digits against $\beta^i$ being zero. Denote expectation given this event by $\mathbb E_0$. The probability of this event equals $e^{-D}$ by Fourier inversion. In particular **both the normalizer and $\mu$ are independent of the splitting** into the two Poisson groups.

Take the chain rule for the relative entropy of the conditioned law against the independent law, which is exactly $D$. First expose all ordinary digits and the other variables except the probes. For $i\in J$ the conditional probability of a nonzero ordinary digit is $m_i^-/(1+m_i^-)$ by Fourier insertion. Under the independent law this probability was $1/2$. Thus the contribution from the first group is at least

~~~math
         (L-\mathcal H(\eta))\#\{i\in J:m_i^-<\eta\},                 \tag{3}
~~~

where $\mathcal H$ is binary entropy in nats. This uses the sum of the one-site relative entropies against the product reference, followed by data processing to the nonzero indicators.

## Predicting the probe digits

Expose the probes in increasing order, both counts together. Under the conditioning the score

~~~math
                 T_i=p^{-1}\sum_{j\ge i}b_{j-i}X_j
~~~

is known before exposing site $i$. Indeed the reading of the remaining probes is prescribed. Divide by $\beta^i$, evaluate at the contracting conjugates and take the real linear functional giving the sequence $b$. This is the same prediction as in the [tight mask estimate](a-common-space-of-dimension-below-the-log-count-for-tight-masks.md#a-prediction-from-the-previous-digits-of-a-return).

Test the conditional relative entropy at this step with the linear function $(T_i-d_0)N_i^++(-T_i-d_0)N_i^-$, where $d_0=a/(2p)$. The reference log moment is $p_i(e^{-d_0}\cosh T_i-1)$. Consequently the probe contribution is at least

~~~math
   \sum_i \mathbb E_0
       \left[X_iT_i-d_0(N_i^++N_i^-)
                          -p_i(e^{-d_0}\cosh T_i-1)\right].          \tag{4}
~~~

By inserting the Poisson variables in Fourier inversion, with $z_i=p_i\sin y_i$,

~~~math
       \mathbb E_0(N_i^++N_i^-)=p_i m_i,\qquad
       \mathbb E_0 XX^{\mathsf T}
            =\mathrm{diag}(p_i m_i)-\mathbb E_\mu zz^{\mathsf T}.
~~~

In fact insertion of $X_i$ gives the multiplier $\mathrm i p_i\sin y_i$ and insertion of $X_i^2$ adds $p_i c_i$ to its square. Thus the first two terms of (4) together give at least

~~~math
     a|A|-2p^{-1}\sum_i p_i^2-d_0 p|A|
                   \ge \tfrac a2 |A|-O(\delta nH/\eta),              \tag{5}
~~~

using $`\|B\|\le2`$. The two entropy contributions are on disjoint parts of the chain rule, including when there is a probe at a site carrying an ordinary digit.


### The only covariance error

Set $s_{ij}=B_{ij}/p$ and $V_{ij}=p_j(\cosh s_{ij}-1)$. Fourier insertion of $e^{\pm T_i}$ and the triangle inequality give

~~~math
           \mathbb E_0\cosh T_i
                     \le\mathbb E_\mu\exp\left(\sum_j V_{ij}c_j\right).
~~~

Indeed the extra imaginary part in the exponent is $\pm\sum_j p_j\sin y_j\sinh s_{ij}$. At fixed $\delta,\eta$ we have $|s_{ij}|=O_{\delta,\eta}(1)$ and hence

~~~math
 \begin{aligned}
    V_{ij}&\ll_{\delta,\eta}B_{ij}^2/H,
    \\ \sum_j V_{ij}m_j&\le \frac{a}{2p}
                   +O_{\delta,\eta}\left(H^{-3}\sum_k b_k^4\right)
                                =d_0+O_{\delta,\eta}(\rho).
 \end{aligned}
~~~

The second estimate uses $p_j m_j=p$ on $A$ and zero off it. Row and column sums of $V$ are bounded in terms of $\delta,\eta$. Also $`\|V\|_F^2\ll_{\delta,\eta}nH\rho`$. Taylor's formula on a bounded interval gives

~~~math
   \sum_i(\mathbb E_0[e^{-d_0}\cosh T_i]-1)_+
       \ll_{\delta,\eta} n\rho+\mathrm{tr}(V\Sigma V^{\mathsf T}).
~~~

Indeed the bound holds row by row with a nonnegative variance error. By the row and column sum bounds the operator norm of $V$ is bounded, whence

~~~math
    \mathrm{tr}(V\Sigma V^{\mathsf T})
        \le\|V\|\,\|V\|_F\,\|\Sigma\|_F
           \ll_{\delta,\eta}\sqrt{nH\rho}\,\|\Sigma\|_F.
~~~

Combining (3)–(5) with $a/2=H+O(H^2)$ and $p_i\le\delta H/2$ proves

~~~math
 \boxed{\begin{aligned}
    D\ \ge\ &H|A|+(L-\mathcal H(\eta))\#\{i\in J:m_i^-<\eta\}
            \\ &-O(nH(\delta/\eta+H))
            \\ &-O_{\delta,\eta}\left(nH\left(\rho+
                          \sqrt{H\rho/n}\,\|\Sigma\|_F\right)\right).
 \end{aligned}}                                                       \tag{6}
~~~

Only the last line has constants depending on the fixed parameters.

## The unobserved law

Set $w=\delta$ and $K=0$. Let $q=H/L$ be the inclusion probability. With $i$ uniform and independent define $u=\Pr(m_i^-\ge\eta)$. Removing site $i$ makes $m_i^-$ independent of its inclusion. Hence

~~~math
    \mathbb E |A|\ge n(1-q)u,\qquad
    \mathbb E\#\{i\in J:m_i^-<\eta\}=nq(1-u).
~~~

Since $D\le-\ln C(J)+2\delta nH$, averaging (6) and using (1) gives

~~~math
     \frac{\mathbb E[-\ln C(J)]}{nH}
            \ge 1-O(\mathcal H(\eta)+\delta/\eta)-o_{\delta,\eta}(1).
~~~

Send the width to infinity, then $\delta$ to zero through the allowed parameters and then $\eta$ to zero. The matching upper bound follows from the full support. Couple $J$ to the first $|J|$ sites in a uniform permutation. The expected difference of this size from $\lfloor M/L\rfloor$ is $o(M)$, and inserting a bit costs between zero and $L$. At size $\lfloor M/L\rfloor$ the nonnegative deficit from $M$ is therefore $o(M)$ in probability. The same one-site bounds and the full support cap give (2) simultaneously at every size.


## What a covariance obstruction would have to reveal

We still assume $\rho\to0$ but now drop (1). Draw $J$ as above, draw a character under $\mu_J$, and observe independent Poisson counts conditional on the character, with respective rates $H(1+c_i)$ per unit time. Write $K(s)$ for the vector observed by time $s$. For $0\le s\le\delta/2$ the posterior is exactly the law in (6) with $K=K(s)$ and $w=\delta-s$, by multiplication by the Poisson likelihood. Denote its cosine means by $m_i(s)$.

Take $s$ uniform on $[0,\delta/2]$ independently and $i$ a uniform site. Define $`J^-=J\setminus\{i\}`$. In the next formula use the experiment starting at $J^-$, including for the law of the observations. Write $\bar m$ for the initial cosine mean at $i$ in this experiment and $m$ for its value after the observation. Thus $\mathbb E[m\mid J^-,i,s]=\bar m$. Set

~~~math
       \mathcal B_{\delta,\eta}
          =\mathbb E\frac{(\bar m-m)\mathbf1_{\{m<\eta\}}}{1+\bar m}.
~~~

This quantity is nonnegative by the conditional mean identity. With no covariance bound,

~~~math
 \boxed{\displaystyle
     1-\frac{\mathbb E[-\ln C(J)]}{nH}
           \le \mathcal B_{\delta,\eta}
                    +O(\mathcal H(\eta)+\delta/\eta)+o_{\delta,\eta}(1).
 }                                                                    \tag{7}
~~~

In particular a fixed positive deficit forces a fixed positive mean squared change of the posterior cosine under observations with expected total count at most $\delta nH$, for every sufficiently small fixed $\delta$. More precisely, if the left side stays above $\epsilon>0$, choose $\eta$ small in terms of $\epsilon$ and then $\delta$ small in terms of both. Eventually $\mathcal B_{\delta,\eta}\ge\epsilon/2$. Thus $\mathbb E(m-\bar m)^2\ge\epsilon^2/4$ by Cauchy–Schwarz. Also $\Pr(\bar m\ge\epsilon/4,\ m<\eta)\ge\epsilon/4$. One can take $\eta$ arbitrarily close to zero before decreasing the observation time.

### Covariance after the extra observations

Given $J$ let $\Sigma(s)$ denote the posterior covariance. The posterior means are bounded martingales in observation time. On a count at site $j$ the vector of means jumps by the $j$-th column of $\Sigma(s-)$ divided by $1+m_j(s-)$. The conditional rate is $H(1+m_j(s-))$. The evolution between jumps is differentiable and has no quadratic variation. Consequently

~~~math
   \mathbb E\sum_i (m_i(\delta/2)-m_i(0))^2
       =H\int_0^{\delta/2}\mathbb E\sum_{i,j}
                           \frac{\Sigma_{ij}(s)^2}{1+m_j(s)}\,ds
       \le n .
~~~

One can also obtain the equality by summing the conditional second moments of increments on a mesh and passing to the limit at fixed input. Two or more counts on one mesh interval have probability quadratic in its length, the no-count change is linear in the length and the single-count changes have the stated limits. The rates and derivatives are bounded at that input. Since $0\le m_j(s)\le1$, we get

~~~math
                   \mathbb E\|\Sigma(s)\|_F^2\le 4n/(\delta H)
~~~

at the uniform time. Thus the last line of (6) is $o_{\delta,\eta}(M)$ in mean. Also $D\le -\ln C(J)+2\delta nH+L\sum K_i$ because every extra factor costs at most $L$ by Fourier positivity. We have $\mathbb E\sum K_i\le\delta nH$.

### The change of observation law on inserting a site

For fixed $i,J^-,s$ the likelihood ratio of the observations when the site is included rather than absent is exactly

~~~math
                            \frac{1+m}{1+\bar m}.
~~~

Indeed the prior is reweighted by $(1+c_i)/(1+\bar m)$, and taking its conditional expectation gives the ratio. The posterior with that ordinary factor omitted at fixed observations is the original posterior in the experiment at $J^-$. Therefore the two count terms in (6), divided by $nH$ and averaged, contribute at least

~~~math
   (1-q)\Pr(m\ge\eta)+
       \left(1-\frac{\mathcal H(\eta)}L\right)
                \mathbb E\frac{(1+m)\mathbf1_{\{m<\eta\}}}{1+\bar m}
         \ge 1-\mathcal B_{\delta,\eta}-O(q+\mathcal H(\eta)).
~~~

This proves (7). The likelihood ratio is needed even though adding the observations changes the normalized log return probability by only $O(\delta)$ in mean.
