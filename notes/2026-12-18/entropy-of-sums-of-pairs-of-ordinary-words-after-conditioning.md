# Entropy of sums of pairs of ordinary words after conditioning

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. For a fair binary word put $W_j=\sum_{i=0}^{j-1}B_i x^i$ in $\mathbb F_p$. Write $Y_j(x)$ for the number of distinct endpoints. All entropies are Shannon entropies in nats. The following gives a positive rate from an entropy inequality on pairs of words.

**Theorem.** Fix $K,b\ge0$. Give $X$ any law whose relative entropy against the fair endpoint law $\mu=\mathcal L(W_j(x))$ satisfies $`D_{\rm KL}(\mathcal L(X)\|\mu)\le b\ln(2j)`$. Let $Y$ be any $\mathbb F_p$-valued random variable on the same probability space. If

~~~math
 I(X;Y)\le K,\qquad H(X+Y)\le\tfrac12(H(X)+H(Y))+K ,
 \tag{1}
~~~

then $H(X)\ge c_{K,b}j$ for all sufficiently large $j\le n$. In particular $Y_j(x)\ge e^{c_{K,b} j}$. The result applies after retaining any event of probability at least $j^{-b}$ among the original words. It also allows an invertible affine change of the endpoint, with the same conclusion for its entropy.

As a consequence, choose two independent fair binary words of widths $j,k$ and condition their pair on any event of fixed probability at least $\delta>0$. The words may be evaluated at different eligible multipliers in the same prime cycle; nonzero scalar coefficients and translations on the endpoints are allowed. Let $X,Y$ be the two resulting endpoints. Uniformly over these events and readings, if $j\to\infty$ and $\ln Y_j(x)=o(j)$ for the first multiplier, then

~~~math
                     H(X+Y)-\tfrac12(H(X)+H(Y))\ \longrightarrow\ +\infty.
                     \tag{2}
~~~

The conditioning concerns the binary words, including their multiplicities at an endpoint. To verify (2), the relative entropy of the conditioned pair of words against the original independent pair is at most $\ln(1/\delta)$. It equals the sum of the marginal relative entropies against the fair words and the mutual information of the conditioned words. Data processing therefore gives $I(X;Y)\le\ln(1/\delta)$. The first marginal is dominated by $1/\delta$ times its fair law, while $H(X)\le\ln Y_j(x)$. Any bounded-above subsequence of the left side of (2) contradicts the theorem. This includes independent adjacent blocks as well as joint restrictions depending on both bit strings.

## A concentration consequence of the entropy inverse sumset theorem

For any finite abelian group, suppose $X,Y$ satisfy (1). There is a set $Q$ and constants depending only on $K$ with

~~~math
  \Pr(X\in Q)\ge c_K,\qquad |Q+Q|\le C_K |Q|,\qquad
                 \ln|Q|\le 5(H(X)+1)+C_K .                            \tag{3}
~~~

We include the conditional-law argument since independence of the two original variables is unnecessary. Apply Tao's entropy Balog–Szemerédi–Gowers theorem with parameter $e^K$. In the notation of that theorem take $\omega=(X_1,Y)$ and the conditionally independent laws $A_\omega=X_2\mid\omega$ and $D_\omega=Y'\mid\omega$. Their unconditional marginals are the laws of $X$ and $Y$. The estimates in that theorem give

~~~math
 \begin{aligned}
 \mathbb E\,H(A_\omega+D_\omega)
   -\tfrac12\mathbb E(H(A_\omega)+H(D_\omega))&\le8K,
 \\ \mathbb E\,D_{\rm KL}(A_\omega\|\mathcal L(X))&\le K,\qquad
 \mathbb E\,H(A_\omega)\le H(X).
 \end{aligned}
~~~

The sum on the first line uses independent samples from the two conditional laws. Its entropy excess is nonnegative at each $\omega$ and is their entropic Ruzsa distance after reflecting $D_\omega$. By Markov's inequality there is a single $\omega$ where these three nonnegative quantities are at most $40(K+1)$, $5(K+1)$ and $5(H(X)+1)$ respectively. [Tao, Theorem 3.1](https://arxiv.org/pdf/0906.4387#page=10)

By the Ruzsa triangle and sum-difference inequalities, the bounded distance from the reflected law implies a bounded entropy doubling constant for $A_\omega$. Indeed $d_R(A,A)\le2d_R(A,-D)$ and $d_R(A,-A)\le3d_R(A,A)$. The inverse sumset theorem now couples some variable of law $A_\omega$ to a uniform $U$ on a coset progression of bounded rank so that the difference $Z=A_\omega-U$ has entropy $O_K(1)$. Consequently $H(U)\le H(A_\omega)+H(Z)$ and some value of $Z$ has probability at least $e^{-H(Z)}$. The corresponding translate $Q$ of the coset progression has $A_\omega(Q)\ge c'_K>0$. A rank-$`r`$ coset progression satisfies $|Q+Q|\le 2^r |Q|$ by covering the doubled parameter box by translates of the original one. Finally, writing $a=A_\omega(Q)$ and $q=\Pr(X\in Q)$, data processing for relative entropy gives $`D_{\rm KL}(A_\omega\|\mathcal L(X))\ge a\ln(1/q)-\ln2`$. The KL bound for the chosen $\omega$ proves (3). [Tao, Theorems 1.10 and 1.11](https://arxiv.org/pdf/0906.4387#page=5)

## Occupation with noise and path selection

At each $j\le n$, let $\mu_j$ be the law of $a_jW_j+D_j$ for $a_j\ne0$ and any random noise $D_j$ independent of $W_j$. Let $\nu$ be any nonzero submeasure of $\sum_{j=1}^n\mu_j$, meaning domination at each residue, and let $T$ be its total mass. This allows contributions from selected words and arbitrary dependence in choosing which of them contribute. If $X$ has law $\nu/T$ and admits a partner $Y$ satisfying (1), then

~~~math
                             T\le C_K(1+H(X)).                          \tag{4}
~~~

Indeed (3) gives $c_K T\le\nu(Q)\le\sum_j\mu_j(Q)$. The bounded-doubling occupation theorem bounds the last sum by $O_K(\ln(2|Q|))$, even after the time-dependent affine changes and independent noise. To see the latter, at each time condition on the noise and use the uniform supremum over translates and dilates of $Q$. [Bounded-doubling occupation at every prefix width](logarithmic-occupation-of-bounded-doubling-targets-at-every-binary-width.md)

There is a stronger late-time estimate. For fixed $B>0$, if only terms with $j\ge J\ge C_{K,B}(1+H(X))$ are used, then $T\ll_{K,B} J^{-B}$. Indeed the same theorem and Green–Ruzsa give $\mu_j(Q)\le j^{-B-2}$ once $j\ge C_{K,B}\ln(2|Q|)$. In the case where the containing coset progression is the full group, $\ln p\le\ln|Q|+O_K(1)$ makes the stipulated large $J\le n$ impossible on increasing the constant. Summing the bounds proves the assertion.

For the single-width theorem take $Q$ from (3). The relative entropy bound gives $\Pr(X\in Q)\ln(1/\mu(Q))\le b\ln(2j)+\ln2$. Thus the fair word hits $Q$ with probability at least $j^{-a}$ for some fixed $a=a(K,b)$ and all sufficiently large $j$. The individual-width bound with exponent $a+1$ rules this out when $j\ge C_{K,b}(1+H(X))$. Conditioning the fair word on an event of probability at least $j^{-b}$ costs at most $b\ln j$ in relative entropy, also after projecting to its endpoint. This proves the stated positive rate. The unrestricted positive rate for the original subset sums remains open.
