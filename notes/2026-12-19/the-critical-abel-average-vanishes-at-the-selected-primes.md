# The critical Abel average vanishes at the selected primes

Suppose uniform exponential growth of ordinary binary sums fails. Use the [selected near-minima in their original primes](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion), naming the new multiplier $x$ (called $y$ there). The assertions below hold along this selection. They do not assert that such a sequence exists.

The [full limiting pressure](the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) determines the Abel average, the spectral counts and the adjacent even return ratios. We also prove a separate bound on the **unscaled** ratio of probabilities without and with replacement. Its limit is zero even at and above the critical weight, where its normalized logarithm vanishes.

## The Abel average and the spectrum

Write $n=2^j$ for the bit length of $p$, $Y_w$ for the number of subset sums of $1,x,\ldots,x^{w-1}$ in $\mathbb F_p$, and

~~~math
 M=\ln Y_n,\qquad h=M/n,\qquad Q=2M-\ln Y_{2n},\qquad
 Z_w(z)=\sum_{\substack{v\in\{0,\pm1\}^w\\ \sum_i v_i x^i=0}}
                          z^{|\mathrm{supp}\,v|}.
~~~

For uniform $\xi\in\mathbb F_p$ set $X=n^{-1}\sum_{i<n}\cos(2\pi\xi x^i/p)$. Then

~~~math
 \boxed{\displaystyle
   \mathcal A=\frac{(1-r)^2}{h}\sum_{w\ge1}r^{w-1}\ln Z_w(h/2)
          \longrightarrow0,\qquad r=e^{-1/n}.}                      \tag{1}
~~~

Locally uniformly for $\lambda\ge0$,

~~~math
    \frac{\ln Z_n(\lambda h/2)}M,\quad
    \frac{\ln\mathbb E e^{\lambda M X}}M
                        \longrightarrow (\lambda-1)_+ .             \tag{2}
~~~

In particular for each fixed $0<u<1$ the normalized signed walk has $p\exp(-(u+o(1))M)$ eigenvalues at least $u$, counted with multiplicity. This is the [positive spectral count](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#counting-the-positive-eigenvalues-at-each-level) with rate $`\sup_{\lambda\ge0}\{\lambda u-(\lambda-1)_+\}=u`$.

For the proof use the [lift and its scale estimates (5)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction). There is a nontorsion unit $\beta$ of degree $d$, reducing to $x$ at $p$, with log Mahler measure $H\sim h\to0$. We have

~~~math
    Q=o(M),\quad d\ln n=o(M),\quad
    h^{-1}+n/d\le j^{O(1)}.
~~~

Indeed $Q\gg M/(j(\ln j)^2)$, $Q\ll d\ln n$ and $h\gg(\ln j/j)^3$ give the last bound. In particular $M^2/n\to\infty$. For $m=\lfloor n/(4h)\rfloor$ a nonzero native signed sum of width at most $m$ has log absolute norm at most

~~~math
              mH+d\ln m\le(1/4+o(1))n<\ln p.
~~~

It cannot reduce to zero. Thus through width $m$ every signed count agrees exactly with the count at $\beta$. Apply the full limiting pressure with parameter $\lambda h/H$. It gives $0\le\ln Z_w(h/2)=o(wh)$ uniformly through $m$, and gives the first limit of (2) since $d\ln(6n)=o(nH)$. At all larger widths $\ln Z_w(h/2)\le w\ln(1+h)\le wh$. Their total contribution to (1) is bounded by

~~~math
          (1-r)^2\sum_{w>m} w r^{w-1}=r^m(1+m(1-r))=o(1).
~~~

The corresponding weights over all positive widths sum to one. This proves (1) directly. In the prime, integrating $\prod_{i<n}(1+\lambda h\cos(2\pi\xi x^i/p))$ gives $Z_n(\lambda h/2)$. Replacing the factors by exponentials costs $O_\lambda(nh^2)=o(M)$ in logarithms, proving the second limit in (2).

The [central frequency bound (2)](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-prime-calculation) now applies at every radius $w\le n$ with $Q=o(wh)$. For fixed $0<\delta\le2$ and $|1-e^{2\pi\mathrm i\xi/p}|\ge\delta$,

~~~math
    h\sum_{i=1-w}^{w-1}(1-\cos(2\pi\xi x^i/p))
       \ge \ln(1/E_w)-\ln\ln(1/E_w)-O_\delta(1)\longrightarrow\infty,
          \qquad E_w=\mathcal A+h+Q/(wh).
~~~

## Return probabilities

Take $k$ independent uniform choices among the first $n$ positions with fresh fair signs. Write $a_k$ for the probability of a zero sum and $b_k$ for that probability conditional on all positions being distinct. For every fixed $c>0$ and **even** $k$ with $k/M\to c$,

~~~math
 \boxed{\begin{aligned}
     \frac{\ln a_k}M,\ \frac{\ln b_k}M
        &\longrightarrow
         \begin{cases}
             c\ln c-c&0\lt c\le1,
             \\ -1&c\ge1,
         \end{cases}
     \\ \frac{a_{k+2}}{a_k},\ \frac{b_{k+2}}{b_k}
        &\longrightarrow \min(c,1)^2 .
 \end{aligned}}                                                       \tag{3}
~~~

Indeed the minimizer of $`(\lambda-1)_+-c+c\ln(c/\lambda)`$ is $\lambda_c=\max(1,c)$. Substitute it in the [with-replacement moment and ratio formulas](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#taking-an-individual-even-moment) and the [distinct-position theorem](individual-even-coefficients-of-the-signed-return-polynomial.md#counts-at-the-original-prime). Their limiting pressure exists on the full selection by (2). These results give eventual positivity of $b_k$.

Set $L_k=n\ln(a_k/b_k)/(k(k-1))$ and $s=\min(c,1)$. The [cost of avoiding repetitions, (2)](the-cost-of-avoiding-repetitions-at-the-critical-weight.md#a-test-using-the-number-of-distinct-positions) gives

~~~math
       \frac{(1-s)^2}{4s^2}\le\liminf L_k\le\limsup L_k
                     \le\frac{(1-s)(1+2s)}{4s^2}.                   \tag{4}
~~~

Thus $L_k\to0$ for $c\ge1$, including every even $k\sim M$. Below one these bounds do not identify an exact constant. For $c\ge1$ the probability of distinct positions conditioned on return is $\exp(-(1/2+o(1))k^2/n)$ by multiplying $b_k/a_k$ by $`(n)_k/n^k`$.

## The unscaled ratio

For every fixed $c_0>0$ and $0<\theta<1/2$, uniformly over **all even** $c_0M\le k\le\theta n$ at sufficiently late selected primes,

~~~math
     \boxed{\displaystyle
          \frac{b_k}{a_k}\le
              \exp\left(-C_{c_0,\theta}\frac{d^2}{n}\right)
                    \longrightarrow0 }                              \tag{5}
~~~

with $C_{c_0,\theta}>0$. In particular $\ln(a_k/b_k)\to\infty$ and $\ln(a_k/b_k)=o(k^2/n)$ coexist at $k\sim cM$ for $c\ge1$. The exponent in (5) is at least $n/j^{O(1)}$ by the scale estimates. Its ratio to $k$ can vanish. The [uniform growth criterion](when-all-the-positions-of-a-return-are-distinct.md#one-length-in-the-prime-cycle) would require an absolute positive rate in $k$ at a fixed linear length on all eligible inputs.

We prove (5) using the dimension of the native character torus. This part does not need the value of the Abel average. All sums of $k$ signed powers, allowing repetitions, lift exactly since $nH+d\ln k=o(n)$. On the Haar character torus of $\mathbb Z[\beta]$, use radians $y_i$ at $\beta^i$. In the rest of the proof define

~~~math
       c_i=\cos y_i,\qquad X=\frac1n\sum_i c_i,\qquad
       V=\frac1n\sum_i(c_i-X)^2,\qquad
       f_k=\binom nk^{-1}[z^k]\prod_i(1+z c_i).
~~~

Orthogonality and lifting give $a_k=\mathbb E|X|^k$ and $b_k=\mathbb E f_k$. We first bound the probability of extremely small $V$ under the law weighted by $|X|^k$.

### A small variance estimate by translation

The space of real additive functionals on $\mathbb Z[\beta]$, evaluated on the first $n$ powers, is a $d$-dimensional subspace of $\mathbb R^n$ since $n\ge d$. Write $A$ for an $n\times d$ matrix whose columns are an orthonormal basis of this subspace. Each row has positive squared norm $r_i$ and $\sum_i r_i=d$. We need the upper bound $r_i\ll h$.

To prove it, let $B_w$ consist of the first $w$ powers as rows in the integral power basis, and put $`D_w=\det(B_w^*B_w)`$ for $w\ge d$. Then $D_d=1$. Every maximal minor has absolute value at most $d^{d/2}e^{wH}$. Indeed pass to all embeddings, which multiplies the determinant in absolute value by the square root of the absolute discriminant of the power basis, at least one. At embedding $z$ the column norm is at most $\sqrt d\max(1,|z|^w)$. Thus $\ln D_n\le 2nH+2d\ln n=O(nh)$ by Cauchy–Binet.

The squared norm of evaluation at either endpoint on the column space of $B_w$ is $1-D_{w-1}/D_w$ for $w>d$, by the determinant lemma on deleting that row. Deleting the first row gives the same determinant as deleting the last since shifting by one power is unimodular. The endpoint norm decreases weakly with $w$ by restricting to a shorter prefix. Hence at $w=\lfloor n/2\rfloor$ its square is at most $\ln D_n/(w-d)=O(h)$, by summing the previous log increments. Each site is the endpoint of some subinterval of this length. Restricting to it can only increase the squared evaluation norm, proving $r_i\ll h$.

Set $T=n/k$ and take $W=\sqrt T AG$ for a standard real Gaussian $G$ in $d$ dimensions. Translation by $W$ preserves Haar measure for each realization. In particular $Tr_i\ll_{c_0}1$ and $Td/n=d/k=o(1)$.

For any fixed $B>0$ we claim that for sufficiently small fixed $\eta>0$ depending only on $B$, uniformly in the initial angles $y$,

~~~math
       \Pr_G\{V(y+W)\le\eta(d/k)^2\}\le e^{-Bd}.                    \tag{6}
~~~

Choose a net of mesh at most $`\sqrt\eta\,d/k`$ in $[-1,1]$, of size $`O(k/(\sqrt\eta\,d))`$. The event in (6) implies $\sum_i(\cos(y_i+W_i)-t)^2\le2\eta T^2 d^2/n$ for some net point $t$. Independently choose a $d$-subset $I$ of row indices with probability $\det(A_I)^2$. These sum to one by Cauchy–Binet and each inclusion probability equals $r_i$, by differentiating $`\det(A^*\mathop{\mathrm{diag}}(z)A)`$ at the all-ones vector. Thus for that $t$ with conditional probability at least $1/2$ over $I$,

~~~math
           \sum_{i\in I}\frac{(\cos(y_i+W_i)-t)^2}{r_i}
                                 \le 4\eta T^2 d^2/n .              \tag{7}
~~~

For fixed $I$ of positive probability the density of $W_I$ modulo $2\pi$ is at most $C_{c_0}^d T^{-d/2}/|\det A_I|$. Indeed factor the joint density into successive conditional Gaussian densities with standard deviations $\sigma_i$. Each $\sigma_i^2\le Tr_i\ll_{c_0}1$, and their product is $T^{d/2}|\det A_I|$. Sum the translates by $2\pi\mathbb Z$ starting with the last coordinate. Each conditional density contributes at most $C_{c_0}/\sigma_i$ uniformly in its mean, by summing the one-dimensional Gaussian tails. Also for $u>0$ uniformly in $t$,

~~~math
                \int_0^{2\pi} e^{-u(\cos y-t)^2}\,dy\le C u^{-1/4}.
~~~

The preimage of any interval of length $v$ under cosine has length $O(\sqrt v)$ on a period by the arcsine density. Integrating the level sets gives the displayed bound. Use the exponential majorant of (7) with coefficient $\lambda=n/(\eta T^2 d)$, paying $e^{4d}$. The probability for fixed $I,t$ is at most

~~~math
              \frac{C_{c_0}^d T^{-d/2}\lambda^{-d/4}}{|\det A_I|}
                                      \prod_{i\in I}r_i^{1/4}.
~~~

Averaging over $I$ costs the factor

~~~math
  \sum_I |\det A_I|\prod_{i\in I}r_i^{1/4}
      \le\left(\sum_I\prod_{i\in I}\sqrt{r_i}\right)^{1/2}
      \le\left(\frac{(\sqrt{nd})^d}{d!}\right)^{1/2}
      \le C^d(n/d)^{d/4}.
~~~

The resulting bound is $(C_{c_0}\eta^{1/4})^d$. Multiply by two and the net size, whose logarithm is $o(d)$, and choose $\eta$ small to obtain (6).

Fix $0<u<1$. On $|X(y)|\ge u$, with probability at least $1/2$ we have $`\|W\|^2\le4Td`$ and $|\sum_i W_i\sin y_i|\le2\sqrt{Tn}$, by the first and second moments respectively. Taylor expansion gives $|X(y+W)-X(y)|\le4d/k$ since $d\ge\sqrt n$ eventually. Thus $|X(y+W)|^k\ge e^{-C_u d}|X(y)|^k$ there since $d/k\to0$. Integrate over $y$ in the set $|X|\ge u$, $V\le\eta(d/k)^2$, and change variables by this translation. Using (6) at the translated point with $-W$ bounds the translated integral by $e^{-Bd}a_k$. Taking $B>C_u+2$ gives

~~~math
   \mathbb E\left[|X|^k\mathbf1_{\{|X|\ge u,\ V\le\eta(d/k)^2\}}\right]
                                      \le e^{-d}a_k.                \tag{8}
~~~

### Bounding the distinct coefficient

We can check (5) on sequences with $k/n\to\tau\in[0,\theta]$. On $|X|\ge u$, take $X>0$ by changing all signs if needed. Set $r=k/((n-k)X)$. When $\tau=0$ fix any sufficiently small constant $u>0$. When $\tau>0$ take $u<1$ sufficiently close to one in terms of $\theta$. In both cases $r$ is bounded away from one on the lower side and

~~~math
           \max_{|z|=r}\prod_i |1+z c_i|=\prod_i(1+r c_i).
~~~

Indeed the derivative of the log modulus with respect to $v=\cos(\arg z)$ is $r\sum_i c_i/(1+2rv c_i+r^2 c_i^2)$. For $\tau=0$ this is $rn(X+O(r))>0$. Otherwise first arrange $`r\le r_*<1`$ depending only on $\theta$. Uniformly for $v\in[-1,1]$ the summand without $r$ is Lipschitz in $c_i$ on $[-1,1]$ and positive bounded away from zero at one. Its average differs from that value by $O_\theta(1-X)$.

The second derivative of $\ln(1+r x)$ on $[-1,1]$ is at most $-r^2/4$. Therefore Cauchy's coefficient estimate and Stirling's formula give

~~~math
       |f_k|\le\frac{r^{-k}(1+rX)^n}{\binom nk}e^{-nr^2 V/8}
              \le C\sqrt k\, |X|^k e^{-k^2 V/(8n)}.                \tag{9}
~~~

The region $|X|<u$ contributes $O(e^{-c'k}a_k)$ for some $c'>0$. If $\tau=0$, we have $a_k\ge e^{-C_{c_0}k}$ by requiring every choice to lie in a fixed shorter prefix with log binary count below $k/4$, then applying the [cube comparison](one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#one-more-step-and-the-size-of-the-cube) there. Such a prefix of length $\lfloor\min(1,c_0/8)n\rfloor$ works by the embedding bound $wH+d\ln(6w)$ at length $w$. On $|X|<u$, take the coefficient circle $r=k/(nu)=o(1)$. There $\sum_i\ln|1+z c_i|\le n(ru+O(r^2))$, giving $|f_k|\le u^k e^{o(k)}$ by Stirling. Choose $u$ small enough.

For $\tau>0$, the cube comparison gives $a_k=e^{-o(k)}$ since $M=o(k)$. Sample a uniform $k$-subset by making $k$ disjoint random pairs and independently choosing one member of each. The conditional mean product is the product of the pair averages. While forming the first $\gamma k$ pairs for sufficiently small fixed $\gamma>0$ in terms of $u$, the remaining population mean stays in absolute value below $(1+u)/2$. Thus the conditional expected absolute pair average is bounded away from one. Indeed its second moment is at most half the sum of one and the squared remaining mean by sampling without replacement. The other factors are at most one in absolute value. This gives $|f_k|\le e^{-c_u k}$.

Combine (8) and (9) with these discarded-region estimates. On $V>\eta(d/k)^2$ the exponential in (9) is at most $e^{-\eta d^2/(8n)}$. Since $d^2/n$ dominates $\ln n$ and is $o(\min(d,k))$, all prefactors and discarded terms are absorbed into (5). The constants can be chosen uniformly since the two choices of $u$ depend only on $c_0,\theta$ and every sequence has a subsequence in one of the two ranges. This completes the proof.
