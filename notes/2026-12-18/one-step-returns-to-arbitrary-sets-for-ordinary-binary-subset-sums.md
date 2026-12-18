# One-step returns to arbitrary sets for ordinary binary subset sums

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Write $W=\sum_{i=0}^{n-1}B_ix^i$ for the sum of ordinary independent fair bits. Let $S$ be its support, $h_D$ the least log Mahler measure of a nontorsion algebraic unit of degree at most $D=\lfloor n/2\rfloor$, and $h$ the unrestricted infimum. For any nonempty $A\subseteq\mathbb F_p$ define its return probability by
~~~math
              q(A)=\frac{\mathbb E |A\cap(A+W-W')|}{|A|},
~~~
where $W'$ is an independent copy. Thus a uniformly random starting point in $A$ makes two independent ordinary walks, in opposite directions, and $q(A)$ is its chance of ending in $A$.

For each fixed $0<\eta<1/2$, at every sufficiently large prime and every order at least $n$, one ordinary fair binary word of width
~~~math
          O_\eta\!\left(\ln p\,\frac{(\ln\ln p)^4}{(\ln\ln\ln p)^3}\right)
~~~
has endpoint probabilities within relative error $\eta$ of $1/p$. At width $n$ a different estimate applies to a single step from an arbitrary set. With $u=\ln(1/q(A))/n\le 1/2$, the entropy cost of a return obeys
~~~math
                      \ln|A|/n\ge h_D-C u\ln(2/u),
~~~
using the continuous value at $u=0$. The proof of the sharp bounds uses a Gaussian lattice estimate on the absolute Fourier moment. We also give a direct argument with binomial fibers for the limiting threshold. [All-width Fourier inequality](#an-exponential-error-for-the-fourier-moment-at-every-width) · [Pointwise mixing, including small eligible orders](#a-pointwise-bound-for-one-longer-ordinary-binary-walk)

There is an absolute constant $C$ such that at every sufficiently large eligible prime, for every $R\ge2$ integral,
~~~math
       \frac{\ln |A|}{n}\ \ge\ h_D-C\frac{\ln(2R)}{\sqrt R}
                               -\frac Rn\ln\frac1{q(A)}.                 \tag{1}
~~~
In particular a return probability $\exp(-o(n))$ forces $\ln|A|\ge nh_D-o(n)$. There is no doubling assumption on $A$. For $u=\ln(1/q(A))/n$ in $(0,1/2]$, (1) gives
~~~math
              h_D-\frac{\ln|A|}{n}
                       \le C' u^{1/3}\ln^{2/3}(2/u).                     \tag{2}
~~~
Take $R$ to be the ceiling of $(\ln(2/u)/u)^{2/3}$. Equivalently, if $\ln|A|\le(h_D-\epsilon)n$ for $0<\epsilon<1/5$, the return probability is at most $\exp[-c n\epsilon^3/\ln^2(2/\epsilon)]$, for an absolute $c>0$. The latter follows by taking $R$ of order $\epsilon^{-2}\ln^2(2/\epsilon)$ in (1).

## Peak probabilities from translates of the largest fiber

Write $\mu_R$ for the law of the sum of $R$ independent copies of $W$, and $b_R(k)=2^{-R}\binom Rk$ on $0\le k\le R$, zero elsewhere. For every nonnegative integer $B$,
~~~math
          -\ln\|\mu_R\|_\infty
               \ge \ln|BS|-n\ln(1+B\|b_R\|_\infty).                    \tag{3}
~~~
Here $BS$ is the sum of $B$ copies of $S$, the image of all digit vectors in $[0,B]^n$. Fix one representative of each endpoint in $BS$, and take the heaviest residue fiber of the product law $b_R^{\otimes n}$. Translating this entire fiber by the representatives gives pairwise disjoint sets because their residues are distinct. On each translate the transported measure is dominated by the product of the one-coordinate envelopes $v(k)=\max_{0\le l\le B}b_R(k-l)$. By unimodality, $`\sum_k v(k)=1+B\|b_R\|_\infty`$: the interval of maximal values lengthens by $B$ and the two tails keep their masses. Summing proves (3). In particular the argument applies to any unimodal integer digit law with a finite alphabet.

The full-width digit-box estimate with $\rho=1/5$ supplies
~~~math
                        \ln|BS|\ge nh_D-8n e^{-c_0 B}
~~~
for all sufficiently large $n,B$, with absolute $c_0>0$. Indeed the order is at least $n$ and the degree-ten benchmark gives $h_D<1/5$. As $`\|b_R\|_\infty\ll 1/\sqrt R`$, choose $B$ of order $\ln(2R)$ to obtain
~~~math
                -\ln\|\mu_R\|_\infty
                            \ge nh_D-Cn\ln(2R)/\sqrt R.                  \tag{4}
~~~
Increasing $C$ covers bounded $R$. The same argument works if any of the $R$ words is translated, and the difference law of two independent sums has peak no larger than that of either sum. [All-prime digit-box estimate (2)](../2026-12-17/the-exact-subset-sum-exponent-as-the-order-cutoff-varies.md#a-lower-bound-at-each-individual-prime)

Let $T$ be convolution by the law of $W-W'$ on complex functions on $\mathbb F_p$. It is positive semidefinite by Fourier transform, with eigenvalues $|\widehat\mu_1|^2$. For any nonzero $f$ write $`q_f=\langle f,Tf\rangle/\|f\|_2^2`$, using counting measure. Jensen's inequality for the spectral weights of $f$, followed by the kernel bound, gives
~~~math
        q_f^R\le \frac{\langle f,T^R f\rangle}{\|f\|_2^2}
          \le \frac{\|f\|_1^2}{\|f\|_2^2}\,\|\mu_R\|_\infty .
~~~
Indeed $T^R$ has convolution kernel $`\mu_R*\widetilde\mu_R`$, bounded pointwise by $`\|\mu_R\|_\infty`$. Taking the indicator of $A$ proves (1). The same bound applies to the largest eigenvalue of the restriction $1_A T1_A$ for functions supported on $A$, by Cauchy–Schwarz. In particular for some absolute $c_1,c_2>0$, if
~~~math
                \ln|A|\le c_1 n(\ln\ln n/\ln n)^3 ,
~~~
then this eigenvalue is at most $\exp[-c_2 n(\ln\ln n)^7/(\ln n)^9]$ at all sufficiently large eligible primes. Use Dobrowolski's bound $h_D\gg(\ln\ln n/\ln n)^3$ in (2) and decrease $c_1$. [Explicit degree-dependent measure bound, Voutier](https://arxiv.org/abs/1211.3110)

## An exponential error for the Fourier moment at every width

Let $j$ be any sufficiently large width, $`r=\mathop{\mathrm{ord}}_p(x)`$, and
~~~math
        m_j=\min\{\ln p,\ jh_{\lfloor j/2\rfloor},
                                      \ \tfrac15\min(j,r)\}.
~~~
For the law $\mu$ of one fair word of width $j$, with $\widehat\mu(a)=\mathbb E \exp(2\pi i aW_j/p)$, there are absolute $c,C>0$ such that, for all real $R\ge2$,
~~~math
                 \frac1p\sum_{a\in\mathbb F_p}|\widehat\mu(a)|^R
                          \le \exp(-m_j+Cj e^{-cR}).                    \tag{7}
~~~
For a prefix $t\le j$ let $\Lambda$ be its lattice of integer zero sums modulo $p$. Its dual consists of the $p$ translates of the integer lattice marked by the frequency readings of $(1,x,\ldots,x^{t-1})/p$. The inequality $`|\cos(\pi u)|\le\exp(-\pi^2\|u\|_{\mathbb R/\mathbb Z}^2/2)`$ bounds the contribution of each frequency by the Gaussian mass of its centered reading. Summing over the entire dual lattice bounds the prefix moment by
~~~math
             \frac{\rho_{1/g}(\Lambda^*)}{p}
                   =\frac{\rho_g(\Lambda)}{g^t},\qquad
        g^2=\pi R/2,\qquad \rho_g(L)=\sum_{v\in L}e^{-\pi|v|^2/g^2}.
~~~
The equality is Poisson summation. Every additional Fourier factor has magnitude at most one, so the full moment is at most the prefix moment.

At a fixed sufficiently large slope $w$, write $V_t$ for the low subspace in the stable filtration of $\Lambda$, $k_t$ for its codimension and $d_t$ for the covolume of $\Lambda\cap V_t$ in its span. The Gaussian mass estimate gives
~~~math
       -\ln\bigl(\rho_g(\Lambda)/g^t\bigr)\ge
           \ln d_t+(w-\ln K_0)k_t-C_w t e^{-c_w R},
           \qquad K_0=(1-e^{-1/(2e)})^{-1}.
~~~
Indeed the low dual mass costs at most $\exp(2t\exp[-g^2/(2e^{1+2w})])$, and the projected high lattice costs $(K_0 e^{-w})^{k_t}$ after division by $g^{k_t}$. This requires $g$ sufficiently large in terms of fixed $w$. A larger absolute $C$ in (7) covers bounded $R$. [Gaussian mass on the two lattice factors](../../research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#bounding-the-maximum-mass-of-a-modular-fiber) · [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

Here is why some prefix pays $m_j$ even when $\ln p/j$ is arbitrarily large or small. At any $k_t=0$ we have $d_t=p$. At any $k_t\ge j/2$, integrality gives $d_t\ge1$, and $w-\ln K_0\ge2$ suffices. Otherwise $1\le k_t\le b=\lfloor(j-1)/2\rfloor$ at every prefix. For $t>b$ the low subspace is nonzero. Both its isometric paddings are contained in $V_{t+1}$, and their combined dimension exceeds $\dim V_t$. Thus $k_t$ is nonincreasing from $b+1$ onward. There are $j-b>b$ such ranks. At the last equal pair $k_t=k_{t+1}=k$ we have $j-t\le k$. The low space consists of the consecutive shifts of one primitive integral polynomial $P$ of degree at most $k$, its low lattice is saturated, $P(x)=0\bmod p$, and $d_t\ge M(P)^{t-k}$. These conclusions use the equal pair and positivity of the high rank. In particular a failure of saturation would contribute index $p$ to the low lattice while the high quotient has determinant greater than one. [Padding, equal consecutive ranks and determinant](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

Choose an irreducible factor of $P$ marked at $x$. For a noncyclotomic factor its log measure is at least $h_{\lfloor j/2\rfloor}$, since its degree is at most $k$ and a nonunit factor with nonzero constant term has measure at least two. The factor $T$ cannot be marked. Now $t-k\ge j-2k$, so $w-\ln K_0\ge2$ pays $jh_{\lfloor j/2\rfloor}$. For a cyclotomic factor fair binary words evaluated at a complex root have entropy at least $\min(t,r)/5$, by conditioning off a set of distinct roots. The projected word on $V_t^\perp$ determines that evaluation, and adding uniform noise in a projected fundamental Voronoi cell bounds its entropy by $\ln d_t+c_1 k$ for an absolute $c_1$. Take $w-\ln K_0\ge c_1+1$ to pay the remaining $\min(j,r)-\min(t,r)\le k$ sites. This proves (7). [Cyclotomic projection entropy and its upper bound](../2026-12-17/the-exact-subset-sum-exponent-as-the-order-cutoff-varies.md#a-lower-bound-at-each-individual-prime)

Fourier inversion bounds the peak for $R$ independent words by (7) at integral $R$. Consequently the errors per site in (1), (4) and (6) may be replaced by $Ce^{-cR}$. The right side of (2) improves to $C'u\ln(2/u)$ on choosing $R$ of order $\ln(2/u)$. The price of a fixed loss $\epsilon$ from $h_D$ in the return exponent is now at least $c\epsilon/\ln(2/\epsilon)$. In the unconditional eigenvalue estimate, the exponent $n(\ln\ln n)^7/(\ln n)^9$ improves to $n(\ln\ln n)^2/(\ln n)^3$. More generally one can replace $n$ by $j$ and the total main term $nh_D$ by $m_j$.

## A pointwise bound for one longer ordinary binary walk

Partition a length-$`Rj`$ fair word into $R$ ordinary blocks of length $j$ for integral $R\ge2$. Its Fourier transform is the product of $\widehat\mu(ax^{vj})$ over $0\le v<R$. Hölder's inequality on nonzero frequencies bounds the sum of the absolute values of these products by $\sum_{a\ne0}|\widehat\mu(a)|^R$, since multiplication by each nonzero scalar permutes the frequencies. Removing the trivial term exactly in Fourier inversion gives
~~~math
              \max_y |p\,\Pr(W_{Rj}=y)-1|
                      \le \exp(\ln p-m_j+Cj e^{-cR})-1.                 \tag{8}
~~~
If $r\ge5\ln p$, $jh_{\lfloor j/2\rfloor}\ge\ln p$, and $j\ge5\ln p$, then $m_j=\ln p$. For $0<\eta\le1/2$ the relative error is at most $\eta$ for $R\ge C'(\ln(2j)+\ln(1/\eta))$. In particular for fixed $\eta$ one ordinary fair word reaches this precision at every sufficiently large prime and every such order by length
~~~math
                  O_\eta\!\left(\ln p\,
                      \frac{(\ln\ln p)^4}{(\ln\ln\ln p)^3}\right).
~~~
Indeed Dobrowolski's degree bound allows $j=\lceil C\ln p(\ln\ln p/\ln\ln\ln p)^3\rceil$ with sufficiently large absolute $C$. This order condition allows $r<j$. The final walk uses each position once.

The same final length suffices throughout the remaining eligible orders $\lceil\log_2p\rceil\le r<5\ln p$. In this range take $j=\lceil30\ln p\rceil$ and repeat the proof of (7) with the varying slope
~~~math
                    w=C_2+\tfrac54\ln\ln r .
~~~
The prefix estimate before the choice of the equal pair has error at most $2j\exp(-c_2 R e^{-2w})$ with absolute $c_2>0$, provided $R e^{-2w}$ exceeds a sufficiently large absolute constant. This follows directly from the displayed low dual bound and $g\ge e^w$. Its other term remains exactly $\ln d_t+(w-\ln K_0)k_t$.

A prefix with $k_t=0$ pays $\ln p$. So does $k_t\ge j/2$ for large $p$. At the last equal pair a cyclotomic marked factor has degree at least $\varphi(r)$, because its conductor is a multiple of $r$ and the totient is nondecreasing under divisibility. Therefore $k\ge\varphi(r)\ge(e^{-\gamma}-o(1))r/\ln\ln r$. Since $5 e^{-\gamma}/4>\ln2$ and $r\ln2\ge\ln p$, $(w-\ln K_0)k$ already pays $\ln p$. [Classical totient bound, Rosser and Schoenfeld, Theorem 15](https://doi.org/10.1215/ijm/1255631807)

For a noncyclotomic marked factor $Q$, if $k\ln2\ge(\ln p)/2$, the same high-rank term pays $\ln p$ for large $p$. Otherwise $t-k\ge j-2k>(30-1/\ln2)\ln p$. The nonzero integer resultant of $Q$ with $T^r-1$ is divisible by $p$ and has absolute value at most $2^{\deg Q} M(Q)^r$, by its product over the complex roots of $Q$. Thus $\ln M(Q)\ge(\ln p-k\ln2)/r>1/10$. The low determinant bound $(t-k)\ln M(Q)$ exceeds $\ln p$. This proves that at these orders the principal term of the moment bound can be taken to be $\ln p$ with the varying-slope error just given. Use Hölder and remove the trivial frequency as before. Choosing $R\ge C_3 e^{2w}(\ln(2j)+\ln(1/\eta))$ gives relative pointwise error at most $\eta$. For fixed $\eta$ the width is $O_\eta(\ln p(\ln\ln p)^{7/2})$ in this range, which is within the preceding bound at high order. The resulting all-order bound still exceeds a constant multiple of $\ln p$. [Affine walks and the role of a logarithmic mixing bound, Breuillard and Varjú, Section 7](https://arxiv.org/abs/1909.09053)

## The exact threshold at a prime chosen before the walk

Use the predetermined $n$-bit prime $p_n$ chosen by maximizing the splitting prefix of signed monic hosts. For any sequence $0<\eta_n\le1/2$ with $\ln(1/\eta_n)=o(n)$, minimize $\ln|A|/n$ there over multipliers of order at least $n^2$ and sets $A$ satisfying
~~~math
                    |A\cap(A+v)|\ge(1-\eta_n)|A|
                           \qquad\text{for every }v\in S-S.              \tag{5}
~~~
This minimum tends to $h$. The same limit holds for the weaker average condition $q(A)\ge1-\eta_n$, or for $q(A)\ge\rho_n$ with $0<\rho_n\le1/2$ and $\ln(1/\rho_n)=o(n)$. Equation (1) gives all lower bounds by taking $R\to\infty$ sufficiently slowly.

For the upper bounds fix any nontorsion unit $\alpha$ with $H=\ln M(\alpha)<\ln2$. At all sufficiently late $p_n$ it has a reduction $x$ of order at least $n^2$. Each point of $A_i=i(S-S)$ lifts to an integral combination of the native powers with digit magnitudes at most $i$, so the lattice packing bound gives $\ln |A_i|\le nH+O_\alpha(\ln(2in))$ for $i\ge1$. Take $`A_0=\{0\}`$ and $L=\lceil n^2/\eta_n\rceil$. The nested sets satisfy $\sum_{i<L}\ln(|A_{i+1}|/|A_i|)=O_\alpha(n)$. Hence some $i<L$ has $|A_{i+1}|/|A_i|\le1+\eta_n$ for large $n$. For every $v\in S-S$ both $A_i$ and $A_i+v$ are contained in $A_{i+1}$, giving (5) by inclusion-exclusion. Also $\ln|A_i|\le nH+o_\alpha(n)$. Infimizing over $\alpha$ proves the upper limits. The same packing shows that for every $R_n\to\infty$ with $\ln R_n=o(n)$ the corresponding minimum of $`-\ln\|\mu_{R_n}\|_\infty/n`$ is exactly $h$ in the limit, by (4). This uses ordinary binomial multiplicities at the natural width. [Prime selection and lattice packing](the-exact-rate-of-small-doubling-targets-for-ordinary-prime-field-words.md#one-prime-chosen-before-the-target-or-multiplier)

## The sharp width for pointwise mixing of the parallel words

Keep the predetermined primes $p_n$ and put $R_n=\lceil(\ln(2n))^2\rceil$. At each multiplier of order at least $n^2$ let $j_{\rm mix}(x)$ be the least width $j$ for which the sum of $R_n$ independent width-$`j`$ ordinary words has relative pointwise error at most $1/2$ from uniform. Longer widths convolve with independent additional noise and preserve the bound. The width exists since infinitely many positions have weight one by periodicity, and convolutions of fair bits of weight one tend to uniform. With $1/0=+\infty$,
~~~math
          \lim_{n\to\infty}\frac{\max_x j_{\rm mix}(x)}{\ln p_n}=\frac1h.
~~~
When $h>0$, at any fixed $a>1/h$ take $j=\lceil a\ln p_n\rceil$. Then $jh_{\lfloor j/2\rfloor}\ge\ln p_n$ and $\min(r,j)/5\ge\ln p_n$ for large $n$, since $r\ge n^2$ and $1/h>5$. In (7) the main term is $\ln p_n$ and the error $Cj e^{-cR_n}$ tends to zero. Removing the trivial term in Fourier inversion gives a relative pointwise error tending to zero uniformly at these multipliers.

For the reverse inequality fix a nontorsion unit of log measure $H<\ln2$ and use its reduction of order at least $n^2$ at every sufficiently late $p_n$. For $0<a<1/H$, all endpoints at $j=\lfloor a\ln p_n\rfloor$ lift to words on this fixed unit with coefficient magnitudes at most $R_n$. The lattice box above gives at most $p_n^{aH+o(1)}$ residues. There are missing residues, so the relative error exceeds $1/2$. Letting $a$ increase to $1/H$ and $H$ decrease to $h$ proves the lower limit, including divergence for $h=0$.

## The cost in entropy of adding one ordinary word

For any noise $Y$ independent of $W$, put $\ell=H(Y+W)-H(Y)\ge0$, with Shannon entropy in nats. For every $R\ge2$ one has
~~~math
              H(Y)\ge nh_D-Cn\ln(2R)/\sqrt R-R\ell .                    \tag{6}
~~~
Indeed, if $V$ is the sum of $R$ independent words, $`H(Y+V)\ge H(V)\ge-\ln\|\mu_R\|_\infty`$. Adding successive independent words increases entropy by at most $\ell$ per addition, by data processing for the mutual information between the added word and its noisy sum. This proves (6). Thus *any* noise absorbing one ordinary word with entropy gain $o(n)$ must have entropy at least $nh_D-o(n)$. No regularity or independence among coordinates of the noise is required.

For $p_n$ as above and any $0<\eta_n\le1/2$ with $\ln(1/\eta_n)=o(n)$, the minimum of $H(Y)/n$ under $\ell\le\eta_n$ over eligible $x$ of order at least $n^2$ and independent $Y$ tends to $h$. For the upper bound use the sets $A_i$ constructed above and $Y$ uniform on $A_i$. Since $0\in S$ we have $S\subseteq S-S$, so $Y+W$ is supported on $A_{i+1}$. Then $\ell\le\ln(|A_{i+1}|/|A_i|)\le\eta_n$. The unrestricted positivity of $h$ remains open.
