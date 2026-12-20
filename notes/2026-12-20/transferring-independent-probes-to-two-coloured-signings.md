# Transferring independent probes to two-coloured signings

The [counting argument for signable sets](counting-signable-sets-between-the-first-two-moment-thresholds.md#the-entropy-of-a-short-sample-with-two-colours) uses a lower bound (8) for the entropy of a dependent sample. Here we prove it for **all** contracting root configurations, using the [sparse entropy theorem with revealed positions](sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound). A short exchangeable block supplies the reference law for the cost of inserting one new signed power.

## Statement

Let $\beta$ run through nontorsion algebraic units of degree $d$ with $H=\ln M(\beta)\to0$. Take $M=nH$ with $d\ln(6n)=o(M)$ and even $k$ with $k/M\to\lambda>1$ finite. For a uniform $k$-set $K$ of positions in $[0,n)$ let $T(K)$ count the signings on all of $K$ satisfying

~~~math
           \sum_{i\in K}\sigma_i\beta^i=\sum_{i\in K}\sigma_i=0.
~~~

**Theorem.** With no additional restriction on the units,

~~~math
 \begin{aligned}
   -M^{-1}\ln\Pr_k(T(K)>0)&\longrightarrow (1-\lambda\ln2)_+,
   \\ M^{-1}\ln \mathbb E_k\big[(2^{-k}T(K))^s\big]
       &\longrightarrow -s-(1-s)(1-\lambda\ln2)_+,\qquad 0\lt s\le1 .
 \end{aligned}                                                       \tag{1}
~~~

Also $M^{-1}\ln T(K)$ converges in mean absolute deviation to $(\lambda\ln2-1)_+$ under the law of $K$ weighted proportionally to $T(K)$.

## The block and its labels

Use the experiment and estimates (3)–(7) of the [counting argument](counting-signable-sets-between-the-first-two-moment-thresholds.md#the-entropy-of-a-short-sample-with-two-colours), which hold for all the units considered here. Sample a uniform successful signing, then a second independent successful signing conditionally on the same support. Order the positions uniformly. The letter $Z_j=(i,\sigma,c)$ gives its position, first sign and colour $c=1,2$ according as the signs agree or disagree. Its value is $g_{Z_j}=\sigma\beta^i e_c$ in two coordinates. Denote the entropy of a discrete law in nats by $\mathsf H$.

Write $b_j=\mathsf H(Z_{j+1}\mid Z_1,\ldots,Z_j)$. For fixed small $\kappa>0$ and $0<\theta_0<\min(1,\lambda-1)$ take the prefix $A$ of length $r$ and the next block $B$ of length $t$ chosen in the proof of (6) there. We have $r/t\le\kappa$, $(r+t)/M\le\theta_0$, and $\theta=t/M$ is bounded below by a positive constant at fixed parameters. The block is exchangeable given $A$, with one-letter law $P_A$, and

~~~math
 \begin{aligned}
      b_r-b_{r+t}&\le\kappa,
      \\ \mathbb E D(\mathcal L(B\mid A)\Vert P_A^{\otimes t})&\le\kappa t .
 \end{aligned}                                                       \tag{2}
~~~

In particular any one letter has conditional mutual information at most $\kappa$ with all other letters of the block given $A$. This uses the first bound since that information is $b_r-b_{r+t-1}$.

For a fixed $a>0$ let $I_c$ consist of the positions with conditional probability at least $a/n$ in colour $c$ under $P_A$. At each such position choose a sign of maximal conditional mass, breaking ties deterministically. Write $\mathcal J_A$ for the resulting set of letters. Each $l\in\mathcal J_A$ has $P_A(l)\ge a/(2n)$. Our goal for every $\epsilon>0$ is

~~~math
          \mathsf H(S(B)\mid A)\ge
             H\,\mathbb E(|I_1|+|I_2|)-\epsilon M,                   \tag{3}
~~~

where $S(B)$ is the sum of the letter values. This is precisely (8) of the counting argument. We will be able to fix $a,\theta_0$ arbitrarily small and then choose $\kappa$ sufficiently small.

## Leaving a slot available

Toss $t$ independent fair bits independent of $A,B$, and write $R$ for their sum. Place the first $R$ letters of $B$ in order in the marked slots, leaving the others filled with a dummy symbol of value zero. Call the resulting sequence $W_1,\ldots,W_t$, and let $X$ be the sum of its values.

Given $A$, the sequence $W$ is exchangeable with one-slot law $\bar P_A$ giving mass $1/2$ to the dummy and $P_A(l)/2$ to each ordinary letter. Conditional on the flags of the other slots, their ordered list of ordinary letters has the same distribution whether the first slot is marked or left empty. If marked, the first letter has mutual information with that list given $A$ of at most $\kappa$ by (2). Hence

~~~math
 \begin{aligned}
 I(W_1;W_2,\ldots,W_t\mid A)&\le\kappa,
 \\ \mathbb E D(\mathcal L(W\mid A)\Vert\bar P_A^{\otimes t})&\le\kappa t ,
 \end{aligned}                                                       \tag{4}
~~~

by exchangeability and the chain rule.

For each fixed value of $R$, the two parts of $B$ before and after the cut have mutual information given $A$ at most $\kappa t$, by the second bound in (2) and the decomposition of divergence against a product. After conditioning on the second part, $X$ and $S(B)$ differ by a known translation. Consequently

~~~math
      \mathsf H(X\mid A)
         \le \mathsf H(S(B)\mid A)+\kappa t+\ln(t+1).                \tag{5}
~~~

We also have $\mathsf H(X\mid A)\le 2M+o(M)$. Indeed, in each coordinate the absolute value under the embedding $\beta\mapsto z$ is at most $n\max(1,|z|)^n$. Use one embedding per complex pair, splitting real and imaginary parts. Partition these real boxes into cubes of side $1/3$. Two distinct sums in the same cube would have a nonzero algebraic integer difference of absolute norm below one. Thus the logarithm of the number of possible sums in each coordinate is at most $M+O(d\ln(6n))$.

Write $\mu$ for the conditional law of $X$ given $A$, and $\nu$ for that of the sum excluding slot one. Write $\nu_l$ for the latter law conditional also on $W_1=l$. These are random laws depending on $A$. We use total variation distance and write $\tau_g$ for translation by $g$.

The laws $\mu,\nu$ mix the same prefix-sum laws with weights given by $\mathrm{Bin}(t,1/2)$ and $\mathrm{Bin}(t-1,1/2)$ respectively. Thus their distance is $O(t^{-1/2})$ by unimodality, since translating the second binomial by one costs its maximal atom in total variation. By (4) and data processing,

~~~math
     \mathbb E\sum_l P_A(l)D(\nu_l\Vert\nu)\le2\kappa.
~~~

Here and below sums over letters omit dummy and zero-probability symbols. Pinsker's inequality and the triangle inequality give

~~~math
   \mathbb E\sum_l P_A(l)\|\mu-\nu_l\|_{\rm TV}
                           \le \sqrt\kappa+O(t^{-1/2}).                \tag{6}
~~~

For the translated laws we have the complementary bound

~~~math
 \begin{aligned}
    \mathbb E\sum_l P_A(l)D(\tau_{g_l}\nu_l\Vert\mu)
       &\le 2I(W_1;X\mid A)
       \\ &\le \frac{2}{t}\big(\mathsf H(X\mid A)+\kappa t\big)
           \ll 1/\theta .
 \end{aligned}                                                       \tag{7}
~~~

Indeed the translated law is the conditional law of $X$ for the given letter. The sum over all slots of their individual mutual informations with $X$ given $A$ is bounded by $\sum_j\mathsf H(W_j\mid A)-\mathsf H(W\mid X,A)$ by subadditivity. Apply (4) and use that $X$ is a function of $W$.

## The cost of one Bernoulli step

For a finite law $\mu$ on an abelian group let $\Delta_p(\mu,g)$ be the increase in its entropy upon adding an independent step equal to $g$ with probability $p$ and zero otherwise. For $0<p\le1/2$ and any comparison law $\rho$ of finite support,

~~~math
 \Delta_p(\mu,g)
    \le p\left(4+D(\tau_g\rho\Vert\mu)
                     +\ln(1/p)\|\mu-\rho\|_{\rm TV}\right).          \tag{8}
~~~

To prove this set $m=(1-p)\mu+p\tau_g\mu$. The increase is the mutual information of the Bernoulli coin with the output. Therefore, with $\ln_+ u=\max(0,\ln u)$ for $u>0$,

~~~math
 \begin{aligned}
 \Delta_p(\mu,g)
     &=(1-p)D(\mu\Vert m)+pD(\tau_g\mu\Vert m)
     \\ &\le p+p\,\mathbb E_\mu f,\qquad
       f(x)=\ln_+\frac{\mu(x)}{(1-p)\mu(x+g)+p\mu(x)}
 \end{aligned}
~~~

where $f$ is set to zero off the support of $\mu$. Its range is contained in $[0,\ln(1/p)]$, so replacing $\mu$ by $\rho$ in this expectation costs at most the last term in parentheses in (8). Assume the divergence in (8) is finite. Wherever both $\rho(x)$ and $\mu(x)$ are positive,

~~~math
       f(x)\le\ln2+\ln_+\frac{\mu(x)}{\rho(x)}
                        +\ln_+\frac{\rho(x)}{\mu(x+g)}.
~~~

The first positive logarithm has $\rho$-expectation at most one, using $\ln_+ u\le u$ and assigning zero when $\mu(x)=0$. The second has expectation at most $D(\tau_g\rho\Vert\mu)+1$, since the negative part of the logarithm before truncation has expectation at most one by the same argument. This proves (8).

Apply (8) with $\rho=\nu_l$ and use (6), (7) and the mass lower bound on $\mathcal J_A$. This gives

~~~math
   \mathbb E\sum_{l\in\mathcal J_A}\Delta_p(\mu,g_l)
      \ll \frac{np}{a}\left(
           \frac1\theta+\ln(1/p)\big(\sqrt\kappa+O(t^{-1/2})\big)
                        \right).                                     \tag{9}
~~~

## Adding the independent probes

Fix $\eta>0$. On a further subsequence of any subsequence use the [sparse entropy theorem](sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound) with error $\eta$ and constant $L$. For a sufficiently small fixed $\delta>0$ put $p=\exp(-L/\delta)$. Given $A$ generate independent Poisson counts of mean $\delta H/p$ for all letters in $\mathcal J_A$, and write $F$ for their list. For each copy of a letter $l$ add an independent Bernoulli step of parameter $p$ and value $g_l$. Generate this entire experiment independently of $X$ given $A$. Denote the sum of these probes by $Y$.

The theorem applies separately in each colour since the selected signs are fixed given $A$ and the bound is uniform in the positions and signs. By independence between the colours given $A,F$,

~~~math
        \mathsf H(Y\mid A,F)
           \ge (1-\eta)H\,\mathbb E(|I_1|+|I_2|).
~~~

On the other hand,

~~~math
 \begin{aligned}
      \mathsf H(Y\mid A,F)
        &\le \mathsf H(X+Y\mid A,F)
        \\ &\le \mathsf H(X\mid A)
             +\frac{\delta H}{p}\,
                    \mathbb E\sum_{l\in\mathcal J_A}\Delta_p(\mu,g_l).
 \end{aligned}
~~~

For the first inequality condition further on $X$. For the second, fix $A,F$ and telescope the entropy gains as the probes are added. Each gain is bounded by the gain with just $X$ present, since the earlier independent steps can only reduce the mutual information of the new coin with the output. Average the counts to obtain the stated factor.

By (5) and (9), with an absolute $C$,

~~~math
 \begin{aligned}
   H\,\mathbb E(|I_1|+|I_2|)-\mathsf H(S(B)\mid A)
       \le M\left(2\eta+\kappa\theta+
          \frac C a\left(\frac\delta\theta+L\sqrt\kappa\right)
                           +o(1)\right).
 \end{aligned}                                                       \tag{10}
~~~

For fixed $a,\theta_0$ first take $\eta$ small compared with $\epsilon$, obtaining $L$ on the extracted subsequence. Now choose $\kappa$ sufficiently small in terms of $a,L,\epsilon$. This fixes a positive lower bound on $\theta$. Finally take $\delta$ sufficiently small in terms of that lower bound, $a,\epsilon$ and the sparse entropy theorem. Crucially $\delta\ln(1/p)=L$ stays fixed as $\delta$ decreases. This proves (3) on the extracted subsequence.

The deduction following (8) in the [counting argument](counting-signable-sets-between-the-first-two-moment-thresholds.md#the-entropy-of-a-short-sample-with-two-colours) now bounds the normalized mean of $\ln T(K)$ under the successful signing law by $`(\lambda\ln2-1)_+ + O_\lambda(\epsilon)+o(1)`$, taking $a,\theta_0,\kappa$ sufficiently small. This upper bound for the limit superior holds on the original sequence, since any violating subsequence would admit the same extraction. Let $\epsilon$ decrease to zero. The size-weighting and interpolation steps there give (1) and the stated mean absolute convergence.
