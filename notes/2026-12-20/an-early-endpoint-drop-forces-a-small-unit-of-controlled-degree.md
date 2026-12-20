# An early endpoint drop forces a small unit of controlled degree

## A bound at the original prime

Use an odd $n$-bit prime $p$ and a residue $x$ of order $r\ge n$. Let $E_k$ be the total variation distance between the sum of $k$ independent uniform samples from $1,x,\ldots,x^{n-1}$ and the same sum with the first sample forced to be $1$. Write $R$ for the first $k$ with $E_k\le1/2$, capped at $n$. The [endpoint comparison](one-forced-endpoint-and-the-entropy-of-all-the-powers.md#a-test-using-only-the-original-list) bounds the ordinary log support by $O(R\ln(en/R))$. We remove the logarithm for the measure of a lifting unit.

For a polynomial $P$ of degree $d$ let $\Delta_j(P)$ be the Gram determinant of the coefficient vectors of its first $j$ consecutive shifts, with $\Delta_0=1$. At width $m>d$ put

~~~math
                 q_m(P)=\frac{\Delta_{m-d}(P)}{\Delta_{m-d-1}(P)}.
~~~

**Theorem.** Fix $0<\eta<1$. Suppose $E_k\le1-\eta$ and $\rho=k/n$ tends to zero. There exists a nontorsion algebraic unit $\beta$ whose minimal polynomial $P$ vanishes at $x$ modulo $p$, with

~~~math
 \begin{aligned}
   d&\ll_\eta k\,\rho^{1/4}\sqrt{\ln(e/\rho)}=o(k),
    \\ M(P)^2&\le q_{n+k}(P)
       \le 1+12\rho\left(\frac{E_k^2}{1-E_k^2}+o_\eta(1)\right).
 \end{aligned}                                                        \tag{1}
~~~

For every fixed $0<s<2\pi$ we also have

~~~math
       E_k+o_\eta(1)\ge
         \sin(s/2)\exp\left(-\frac{\rho s^2}{2(q_{n+k}(P)-1)}\right).  \tag{2}
~~~

In particular at a half-distance crossing with $R/n\to0$, taking $s=\pi/2$ gives

~~~math
          \boxed{\displaystyle
             \ln M(P)\le \tfrac12\ln q_{n+R}(P)
                      \le\left(\frac{\pi^2}{8\ln2}+o(1)\right)
                                               \frac Rn.}             \tag{3}
~~~

All little-oh statements are uniform along the indicated inputs. In the proof we compare the distances at the two readings by bounding the total amount of information lost on reduction. The comparison uses only $k$ extra positions, even though the individual sums need not lift uniquely.

## How much information reduction can lose

Let $Y$ count the ordinary binary sums on the first $n$ powers. For a width $w$ let $\Lambda_w$ be the lattice of integer relations on the first $w$ powers modulo $p$. Use covolume in the real span and write

~~~math
    B_w(t)=\min_{L\subseteq\Lambda_w}
                   \big((w-\mathop{\rm rank}L)t+\ln\det L\big),
          \qquad b=B_n(\ln\sqrt2)/n ,
~~~

where the minimum is over sublattices. By the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and the endpoint comparison,

~~~math
                  0\lt b\le48(\ln Y)/n\ll_\eta \rho\ln(e/\rho).
~~~

Apply the [exact lattice profile theorem (2)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). It gives a nontorsion unit $\beta$ reducing to $x$, of degree

~~~math
             d\ll n b^{5/4}(\ln(1/b))^{-3/4}
                 \ll_\eta k \rho^{1/4}\sqrt{\ln(e/\rho)} .
~~~

In particular $k\to\infty$. At $w=n+k$ the theorem applies with threshold

~~~math
                 T=\ln(1/b)/(256b)\gg_\eta 1/\rho ,
~~~

since $w\le2n\le\lfloor n/(256b)\rfloor$ eventually. Every vector of a minimizing lattice $L$ for $B_w(T)$ vanishes at $\beta$. Let $\Pi$ project orthogonally off its real span, and put $\Gamma=\Pi\Lambda_w$. Every rank-$`j`$ sublattice of $\Gamma$ has determinant at least $e^{jT}$, by lifting a basis and adjoining it to $L$ in the minimum.

Give each site an independent Poisson digit of mean $a=(1+k^{-1/4})\rho$. For any length $l$ denote the sum at $\beta$ by $X_l$ and its reduction at $x$ by $Z_l$. Set

~~~math
               D_l=\mathsf H(X_l\mid Z_l)=\mathsf H(X_l)-\mathsf H(Z_l).
~~~

These entropies are finite since the whole digit vector has finite entropy. We claim

~~~math
                 D_w\ll w T e^{-2T}.                                 \tag{4}
~~~

Indeed let $U$ be the digit vector of length $w$ and $U'$ an independent copy conditional on $Z_w$. Then $V=\Pi(U-U')$ belongs to $\Gamma$. Given $U'$ and $V$ the sum $X_w$ is determined since differences in the span of $L$ vanish at $\beta$. The copy determines $Z_w$ and is conditionally independent of $X_w$ given $Z_w$. Thus

~~~math
        D_w=\mathsf H(X_w\mid U')\le \mathsf H(V),\qquad
        \mathbb E\|V\|^2\le2aw .
~~~

The second estimate uses twice the conditional variance averaged over $Z_w$, bounded by twice the unconditional variance of the projected digits. The lattice $e^{-T}\Gamma$ has all sublattice determinants at least one. By the [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at scale $(8\pi\mathrm e T)^{-1/2}$,

~~~math
       \ln\sum_{v\in\Gamma}\exp(-4\pi\mathrm e T e^{-2T}\|v\|^2)
                      \le -w\ln(1-e^{-2T}).
~~~

Comparing the law of $V$ to these normalized weights by nonnegativity of relative entropy proves (4).

## Transferring the test one endpoint at a time

Let $d_\beta(l)$ be the distance between the law of the sum at $\beta$ on sites $1,\ldots,l-1$ and that law translated by one. Use the same definition for $d_x(l)$. Both distances decrease weakly with $l$ by independent addition.

First,

~~~math
                            d_x(n)\le E_k+o(1).                        \tag{5}
~~~

Indeed the Poisson sum on all $n$ sites, conditional on count $i$, has the original $i$-sample law. Its translate by one, conditional on this same count, has the forced $(i+1)$-sample law. Adjusting the weights of the first mixture to the law of count plus one costs at most the largest mass of a Poisson variable $N$ of mean $na$, by unimodality. This is $O(k^{-1/2})$ by Stirling. The remaining cost is at most $\mathbb E E_{N+1}\le E_k+\Pr(N<k)$ by monotonicity, extending $E_j$ to all $j\ge1$. The probability tends to zero by Chebyshev since $na=k+k^{3/4}$. Deleting the count at site zero changes the two laws by total distance at most $2a$.

Now for the digit $U_0$ at site zero, the chain rule and rescaling the remaining powers give the exact identity

~~~math
        D_l-D_{l-1}=I(U_0;X_l\mid Z_l)\ge0 .                          \tag{6}
~~~

For $i=0,1$ take the conditional law of $X_l$ given $U_0=i$, and let $b_i$ be its distance from the following reconstruction. Draw $Z_l$ conditional on $U_0=i$, then draw $X_l$ from its usual conditional law given that residue, ignoring $i$. By conditional Pinsker and convexity,

~~~math
       D_l-D_{l-1}\ge 2e^{-a}(b_0^2+a b_1^2).
~~~

Indeed the conditional information is the average divergence between the true and reconstructed conditional laws given the residue and digit. The distance between the two reconstructions is at most $d_x(l)$, since the same conditional sampling rule acts on both residue laws. Thus

~~~math
        0\le d_\beta(l)-d_x(l)\le b_0+b_1
                      \ll\sqrt{(D_l-D_{l-1})/a}.
~~~

Average over $n<l\le w=n+k$, use monotonicity at the two ends and apply (4)–(6). We get

~~~math
       d_\beta(w)\le d_x(n)+O\left(\sqrt{\frac{D_w}{ka}}\right)
                    \le E_k+o_\eta(1),                                \tag{7}
~~~

since $w/(ka)=O(\rho^{-2})$ and $T\gg_\eta1/\rho$. This step controls the loss relevant to a single forced digit even when the total loss in (4) grows.

## The real statistic determined by a sum

Let $P$ be the minimal polynomial of $\beta$, and $W$ the real span of the first $w-d$ shifts of $P$ in the coefficient space of length $w$. Write $q=q_w(P)$. The squared norm of the shortest vector of $W$ with constant coefficient one is $q$. Indeed $P(0)=\pm1$, so minimize by subtracting the projection of $\pm P$ onto the later shifts. The Gram quotient is $q$ because shifting all rows preserves scalar products. Every such polynomial is $P$ times a real polynomial with constant coefficient of magnitude one. Parseval, Jensen and multiplicativity give $q\ge M(P)^2>1$.

Project the first coordinate vector $e_0$ onto $W^\perp$ to get $v$. The squared norm of the projection onto $W$ is $1/q$ by the preceding minimum and Cauchy–Schwarz. Thus $`\lambda=v/\|v\|^2`$ satisfies

~~~math
             \lambda_0=1,\qquad
             \sum_{j=1}^{w-1}\lambda_j^2=\frac1{q-1}.
~~~

The scalar product with $\lambda$ is determined by the algebraic sum because every integer relation belongs to $W$. Translating the sum by one increases the statistic by one. On the sites excluding zero this gives a countably supported real random variable

~~~math
      A=\sum_{j=1}^{w-1}\lambda_j U_j,\qquad
       \sigma^2=\mathop{\rm Var} A=\frac{a}{q-1},\qquad
       \delta=\|\mathcal L(A)-\mathcal L(A+1)\|_{\rm TV}\le d_\beta(w).
~~~

For any such real law $\sigma^2\ge(\delta^{-2}-1)/12$. To see it, write its point masses as integrals of their superlevel indicators. At each positive level split the finite superlevel set into maximal runs of consecutive points with step one. Each run of length $j$ contributes one to the size of the set minus its overlap with its translate, and contributes $j$ to the size. Weighting runs by $j$ times the level differential gives a probability mixture of discrete uniforms with

~~~math
                \delta=\mathbb E(1/j),\qquad
                \sigma^2\ge\mathbb E[(j^2-1)/12].
~~~

Apply Jensen to $u\mapsto u^{-2}$. This and (7) prove (1).

For (2) the test function $z\mapsto e^{isz}$ gives

~~~math
 \begin{aligned}
       \delta &\ge \sin(s/2)|\mathbb E e^{isA}|
         =\sin(s/2)\exp\left(a\sum_{j=1}^{w-1}
                                    (\cos(s\lambda_j)-1)\right)
          \\ &\ge \sin(s/2)\exp(-s^2\sigma^2/2).
 \end{aligned}
~~~

The substitution of $\rho$ for $a$ in the exponential costs $o(1)$ uniformly, since $\sup_{z\ge0}ze^{-z}=1/e$. At the half-distance crossing this yields $q-1\le(\pi^2/(4\ln2)+o(1))\rho$, proving (3).

## A lower bound at every prime

Let $\gamma$ be the minimum of $1/100$ and the positive log measures of units of degree at most $n/20$ reducing to $x$. The cap also handles an empty list. Formula (3) gives

~~~math
           R\gg n\gamma\gg n\max\left\{\frac{\ln p}{r},
                        \left(\frac{\ln\ln n}{\ln n}\right)^3\right\}. \tag{8}
~~~

Indeed along any sequence with $R/n\to0$ the degree in (1) is eventually below $n/20$. Elsewhere the first bound follows by the cap, or equivalently by contradiction along a sequence with $R/(n\gamma)\to0$. The second bound is the [local estimate following (2)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle). In particular every candidate of degree $d$ satisfies $\ln p\le d\ln 2+r\ln M(P)$ by taking the norm of $\beta^r-1$. The degree contribution uses [Voutier's bound](https://arxiv.org/abs/1211.3110). A uniform positive lower bound for $R/n$ remains open.
