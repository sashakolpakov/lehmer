# The ordinary random mask threshold from a spread projection

We prove the sharp random mask threshold under the fourth moment condition on the contracting conjugates. No bound on the covariances of the original tilted measure is required. The key is to choose the intensities of the auxiliary digits by a quadratic optimization. We only need a smoothed function of this choice to be stable when one site is inserted.

## Statement

Use the [selected inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth. Write $M$ for the log number of ordinary sums on all $n$ powers and $\beta$ for the lifting unit with $H=\ln M(\beta)\sim M/n\to0$. Let $L=\ln2$ and let $C(J)$ be the collision probability of independent fair binary words on $J$. Use the [projection notation](a-sparse-return-test-for-the-ordinary-mask-threshold.md#the-hypotheses-and-the-covariance-test). In particular $b=\Pi e_0$ where $\Pi$ projects onto the real span of the real and imaginary parts of the sequences of powers of the contracting conjugates. Put

~~~math
       a=b_0=\sum_{k\ge0}b_k^2=1-e^{-2H},\qquad
       \rho=a^{-3}\sum_{k\ge0} b_k^4.
~~~

**Theorem.** Suppose $\rho\to0$ for $\beta$ or $\beta^{-1}$. Take a uniform random permutation of the $n$ positions and write $J_k$ for its first $k$ sites. Then in probability

~~~math
   \boxed{\displaystyle
       \max_{0\le k\le n}
       \big|-\ln C(J_k)-\min(kL,M)\big|=o(M).}                        \tag{1}
~~~

The same holds for Shannon entropy and log support, by the elementary comparisons. One may use the inverse lift by reversing the order of the positions. All digit experiments below use the native lift, where the ordinary collision tests are identical to those in the prime by the norm bound.

## The random observation

Use the following experiment from the [sparse return test](a-sparse-return-test-for-the-ordinary-mask-threshold.md#what-a-covariance-obstruction-would-have-to-reveal). Fix small $0<\delta,\eta<1/4$. Retain each site in $J$ independently with probability $q=H/L$. Write $c_i$ for the cosine at $\beta^i$ on the character torus. Choose a character with density proportional to

~~~math
     \exp\left(\delta H\sum_i(c_i-1)\right)\prod_{i\in J}\frac{1+c_i}{2} .
~~~

Choose time $s$ uniformly on $[0,\delta/2]$, independently. Given the character and time, draw independent Poisson counts $K_i$ of means $sH(1+c_i)$. Let $w=\delta-s$. The posterior law $\mu$ of the character has density proportional to

~~~math
    \exp\left(wH\sum_i(c_i-1)\right)
                  \prod_i ((1+c_i)/2)^{\mathbf1_{i\in J}+K_i}.
~~~

Write $D$ for minus the log of the Haar integral of this expression, $m_i=\mathbb E_\mu c_i$ and $\Sigma$ for the posterior covariance matrix of the cosines. Use $m_i^-$ for the cosine mean with the ordinary factor at $i$ omitted if present, keeping the observations fixed. All these means are in $[0,1]$ by Fourier positivity. The [observation estimates](a-sparse-return-test-for-the-ordinary-mask-threshold.md#covariance-after-the-extra-observations) give

~~~math
       \mathbb E\|\Sigma\|_F^2\le\frac{4n}{\delta H},\qquad
       \mathbb E D\le\mathbb E[-\ln C(J)]+O(\delta nH).               \tag{2}
~~~

At fixed other sites and time, the observation law on inserting site $i$ has density $(1+m_i^-)/(1+\bar m_i)$ relative to the law without it, where $\bar m_i$ is the mean without the site before observing. This density is at most two. At fixed observations the insertion changes the vector of means by exactly $\Sigma_{\cdot i}/(1+m_i)$, with the right side computed before insertion.

## An entropy inequality for arbitrary probe rates

Define the matrices

~~~math
   P_{ij}=a^{-1}b_{j-i}^2\mathbf1_{j\ge i},\qquad
   S=(P+P^{\mathsf T})/2 .
~~~

The entries are nonnegative. Row and column sums are at most one, so $`\|S\|\le1`$. Importantly,

~~~math
                   \|S\|_F^2\le\|P\|_F^2\le na\rho .                 \tag{3}
~~~

For any choice of a vector $x$ based on $J,K,s$, with $0\le x_i\le2$ and $x_i=0$ if $m_i\le\eta$, we claim

~~~math
 \begin{aligned}
   \mathbb E D\ge {}&
        H\mathbb E\left(2\sum_i x_i-\langle x,Sx\rangle\right)
       +(L-\mathcal H(2\eta))\mathbb E\#\{i\in J:m_i^-<2\eta\}
      \\ &-O(\delta nH/\eta)-o_{\delta,\eta}(nH),
 \end{aligned}                                                       \tag{4}
~~~

where $\mathcal H$ is binary entropy in nats.


Indeed repeat the [two groups of digits and probe prediction](a-sparse-return-test-for-the-ordinary-mask-threshold.md#a-return-with-two-groups-of-auxiliary-digits) at each fixed $J,K,s$. Set $p=\delta\eta H/4$ and give the probe at $i$ total Poisson rate $p_i=p x_i/m_i$ if $x_i>0$, otherwise zero. Thus $p_i\le\delta H/2\le wH$ and the rest of the Poisson digits can still be exposed before the probes. The ordinary part of the chain rule gives the second term of (4). The normalizer and the posterior stay fixed under the splitting of rates.

Use the same probe scores $T_i=p^{-1}\sum_{j\ge i} b_{j-i}X_j$ but replace $d_0$ in the entropy test by the individual constants

~~~math
                  d_i=\frac{1}{2p^2}\sum_{j\ge i}p_jm_j b_{j-i}^2
                                =\frac a{2p}(Px)_i .
~~~

The linear term is at least $a\sum_i x_i-2p^{-1}\sum_i p_i^2$ by the signed Poisson covariance formula and the norm at most two of the upper triangular matrix of $b$. The expected charge from the counts is $\sum_i d_i p_i m_i=(a/2)\langle x,Sx\rangle$. For clarity, in the [exponential moment error](a-sparse-return-test-for-the-ordinary-mask-threshold.md#the-only-covariance-error) use

~~~math
        V_{ij}=p_j(\cosh(b_{j-i}/p)-1)\mathbf1_{j\ge i}.
~~~

We still have $\sum_j V_{ij}m_j=d_i+O_{\delta,\eta}(\rho)$ by the fourth order remainder, $`\|V\|\ll_{\delta,\eta}1`$ and $`\|V\|_F^2\ll_{\delta,\eta}nH\rho`$. The very same Taylor estimate thus bounds the sum of positive log-moment costs by

~~~math
   \sum_i p_i\big(e^{-d_i}\mathbb E_0\cosh T_i-1\big)_+
      \ll_{\delta,\eta} H(n\rho+\sqrt{nH\rho}\,\|\Sigma\|_F).
~~~

Here $\mathbb E_0$ conditions the digit experiment on a zero sum, after fixing $J,K,s$. In mean this error is $o_{\delta,\eta}(nH)$ by (2). Since $a=2H+O(H^2)$ this proves (4).

## A finite optimization

Set $`u_i=2\min(1,(m_i/\eta-1)_+)`$ and choose $x$ in the box $0\le x_i\le u_i$. In particular $u_i=2$ on $`B=\{i:m_i\ge2\eta\}`$. Starting at $x^0=0$, iterate

~~~math
              x^{j+1}_i=\min(u_i,\max(0,x^j_i+1-(Sx^j)_i)).
~~~

Choose a uniform independent iteration $j$ in $0,\ldots,N-1$ for some fixed integer $N$, and put $x=x^j$, $f=Sx$. The auxiliary index is included in all subsequent expectations. We claim

~~~math
  \mathbb E\left(2\sum_i x_i-\langle x,Sx\rangle\right)
      \ge \mathbb E\left(\sum_i f_i+
                           2\sum_{i\in B}(1-f_i)_+\right)
                                       -O(n/\sqrt N).                \tag{5}
~~~

To see this write $g=\mathbf1-Sx$ and $d=x^{j+1}-x$. Projection onto the box gives $\langle g-d,y-x-d\rangle\le0$ for every $y$ in the box. Taking $y=x$ gives $`\langle g,d\rangle\ge\|d\|^2`$. Therefore the quadratic objective on the left of (5) increases by at least $`\|d\|^2`$ at each step, since $`\|S\|\le1`$. It starts at zero and never exceeds $4n$, so $`\mathbb E\|d\|^2\le4n/N`$. For any feasible $y$,

~~~math
       \langle g,y-x\rangle\le
         \langle d,y-x-d\rangle+\langle g,d\rangle
                                      \le 3\sqrt n\|d\|.
~~~

Take $y_i=2$ if $i\in B$ and $g_i>0$, and zero otherwise. Use $\sum_i x_i\ge\sum_i f_i$ by the column sums. This gives (5). The argument requires no definiteness of the quadratic form of $S$.


## Stability at the inserted position

There are two uses of smoothing. First, even though $x$ depends on $J$,

~~~math
       \mathbb E\left|q^{-1}\sum_{i\in J} f_i-\sum_i f_i\right|
               \le 2\sqrt n\left(\frac{1-q}{q}\|S\|_F^2\right)^{1/2}
               =o(n).                                                \tag{6}
~~~

Move $S$ to the other factor in the scalar product with $q^{-1}\mathbf1_J-\mathbf1$, apply Cauchy–Schwarz and use independence of the original mask coordinates. This uses only their marginal law before looking at the extra observations.

Second, suppose $i\notin J$. At the same observations, time and iteration index write $f^+$ for the vector recomputed with $i$ included. There is a deterministic matrix $R$ with nonnegative entries satisfying

~~~math
      |f_i^+-f_i|\le \sum_l R_{il}|\Sigma_{li}|,\qquad
                     \|R\|_F\ll_{\eta,N}\|S\|_F .                   \tag{7}
~~~

In fact the absolute difference vector of the iterates starts at zero. Each step bounds it entrywise by $I+S$ applied to the previous difference vector plus $(2/\eta)|\Sigma_{\cdot i}|$, by the insertion identity following (2) and the Lipschitz bounds for the clipping functions. Thus take $R=(2/\eta)S\sum_{j=0}^{N-1}(I+S)^j$. Multiplication by the initial $S$ is important in the norm estimate.

Use $\mathbb E_{-i}$ for expectation in the experiment with $i$ absent, with the other mask coordinates still independent and the observations sampled under that law. Since $1-q\to1$, summing (7) gives

~~~math
 \begin{aligned}
       \sum_i\mathbb E_{-i}|f_i^+-f_i|
         &\le (1-q)^{-1}\|R\|_F
                                (\mathbb E\|\Sigma\|_F^2)^{1/2}
         \\ &\ll_{\delta,\eta,N} n\sqrt{\rho}=o(n).
 \end{aligned}                                                       \tag{8}
~~~

This comparison is over **all** candidate insertions on one background. Indeed one obtains the first line by summing over absent indices in the original experiment and then dropping that restriction on a nonnegative sum.


## Recovering the count on the sampled sites

Let $`B^-_J=\{i\in J:m_i^-\ge2\eta\}`$. We have the deterministic inequality

~~~math
         |B^-_J|\le \sum_{i\in J} f_i
                               +\sum_{i\in B^-_J}(1-f_i)_+ .
~~~

Take expectations and divide by $q$. The first term gives $\mathbb E\sum_i f_i+o(n)$ by (6). In the second fix $i$ and change the observation law from inclusion to absence. Its likelihood ratio is at most two, the event becomes $i\in B$ in the experiment without $i$, and the inserted value of $f$ is $f_i^+$. Hence (8) gives

~~~math
 \begin{aligned}
    q^{-1}\mathbb E\sum_{i\in B^-_J}(1-f_i)_+
        &\le 2\sum_i\mathbb E_{-i}\mathbf1_{\{i\in B\}}(1-f_i^+)_+
        \\ &\le \frac{2}{1-q}\mathbb E\sum_{i\in B}(1-f_i)_+ +o(n).
 \end{aligned}
~~~

The factor $1/(1-q)$ can be removed at cost $o(n)$. This is why the box in (5) has height two. We conclude

~~~math
    H\mathbb E\left(2\sum_i x_i-\langle x,Sx\rangle\right)
                \ge L\,\mathbb E|B^-_J|-O(nH/\sqrt N)-o(nH).
~~~

Substitute in (4). The other ordinary sites have the complementary cost there. By (2), $qL=H$ and $\mathbb E|J|=nq$,

~~~math
    \frac{\mathbb E[-\ln C(J)]}{nH}
        \ge 1-O\left(\mathcal H(2\eta)+\delta/\eta+N^{-1/2}\right)
                                    -o_{\delta,\eta,N}(1).
~~~

Take the input limit first, then $N\to\infty$, $\delta\downarrow0$ and finally $\eta\downarrow0$. Coupling to the random ordering as in the [unobserved law argument](a-sparse-return-test-for-the-ordinary-mask-threshold.md#the-unobserved-law) proves (1).

The fourth moment hypothesis enters both the probe error and the two smoothing estimates. The proof leaves open projections with nonvanishing normalized fourth moment in both directions. Even a sharp threshold at all selected inputs would concern the scale $M$, which may still be sublinear under the hypothesis of this theorem.
