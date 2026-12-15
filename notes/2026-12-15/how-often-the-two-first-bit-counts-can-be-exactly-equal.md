# How often the two first-bit counts can be exactly equal

Take independent fair signs $\xi_0,\ldots,\xi_{n-1}$. At a multiplier $x$ observe $Y=\sum_{j<n}\xi_j x^j$. For every occupied endpoint $y$ let $a_y,b_y$ be the numbers of words ending there whose first signs are respectively $+1,-1$. Put

~~~math
       m(y)=\frac{a_y-b_y}{a_y+b_y},\qquad
       v=\mathbb E m(Y)^2,\qquad \tau=\mathbb E|m(Y)|.
~~~

Expectations weight $y$ by $(a_y+b_y)/2^n$. Thus $\tau$ is the smallest fraction of words left unmatched in a pairing of opposite first signs with the same endpoint.

For each $n$ select a prime $2^{n-1}<p<2^n$ and a multiplier of order greater than $p^{1/3}$, by minimizing the number of distinct ordinary subset sums at the shorter width $k=\lfloor\log_2 n\rfloor$. Break ties by least prime, then least positive multiplier. The following conclusions also hold if the selection minimizes the unmatched fraction at width $k$. The uniform growth question asks for an absolute positive lower bound on the logarithm of the ordinary binary support per site in the eligible short-width problem. If that bound fails, the actual fair word at the selected pair satisfies

~~~math
        \frac{m(Y)}{\sqrt v}\ \Longrightarrow\ N(0,1),\qquad
        \frac{\tau}{\sqrt v}\longrightarrow\sqrt{2/\pi},\qquad
        \sup_{t\in\mathbb R}\Pr(m(Y)=t)\ll\tau\longrightarrow0.          \tag{1}
~~~

In particular a positive lower bound along a subsequence for the fraction of fair words with **exactly equal** first-sign counts would prove the uniform growth conjecture. The same holds for the mass of any bounded number of rational ratios, even if those ratios change with the prime. The Gaussian limit concerns the finite integer fiber counts at one prime of each bit length. Earlier work determined their limiting mean absolute bias at each fixed native unit before sending its measure to one. [Short-width selection and full-width transfer](selecting-one-prime-multiplier-from-a-short-ordinary-subset-count.md) · [Prediction from one endpoint at a fixed unit](../../research/lehmer-mahler-measure/reading-the-first-bit-of-a-geometric-subset-sum.md)

## A finite-width comparison at an algebraic unit

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and write $H=\log M(\alpha)$, $b^2=1-e^{-2H}$, and $\epsilon=d\log(8n)/n$. For $0<H\le1/4$ there is a real linear function $L$ of the contracting conjugates of $Y$ such that, with absolute constants,

~~~math
       \mathbb E(m(Y)-L)^2\le C(b^6+\epsilon),\qquad
       b^2\le v\le 2(H+\epsilon).                                      \tag{2}
~~~

When $\epsilon\le b^2$ the Kolmogorov distance between the law of $m(Y)/\sqrt v$ and a standard Gaussian is at most $C(b+(\epsilon/b^2)^{1/3})$. An atom has mass at most twice this bound.

Write $F_j$ for the discrete entropy of a length-$`j`$ endpoint in natural units. Its first-sign mutual information is $I_j=F_j-F_{j-1}$ because conditioning on the first sign leaves a translated and rescaled length-$`(j-1)`$ observation. Adding an independent suffix sign decreases $I_j$ by data processing. Hence $I_n\le F_n/n$. At each conjugate $z$, signed endpoints have modulus at most $n\max(1,|z|)^{n-1}$. Cover the real coordinates and each complex real and imaginary coordinate by intervals of length $1/2$. Distinct endpoints in the same product cell would have a nonzero integral difference of absolute norm less than one. At most $(8n)^d e^{(n-1)H}$ cells are needed, giving $I_n\le H+\epsilon$ with the stated degree dependence.

On the real vector space of strictly contracting conjugates, let $B$ act by multiplication by $\alpha$ and let $u$ represent one. The powers of $u$ span this space by Vandermonde. Consequently $G=\sum_{j\ge0}B^juu^{\mathsf T}(B^j)^{\mathsf T}$ is positive definite. Put $u_j=G^{-1/2}B^ju$, $D=G^{-1/2}BG^{1/2}$. Then $\sum_j u_ju_j^{\mathsf T}=I$ and $DD^{\mathsf T}=I-u_0u_0^{\mathsf T}$. Since $|\det B|=e^{-H}$, one has $`\|u_0\|=b`$ and $`\|u_j\|\le b`$. Set $c_j=u_0^{\mathsf T}u_j$ and $L=\sum_{j<n}c_j\xi_j$. This is determined by $Y$ and satisfies

~~~math
     c_0=b^2,\qquad \max_j |c_j|\le b^2,\qquad
     \sum_{j\ge0}c_j^2=b^2,\qquad \mathbb E[m(Y)L]=b^2 .
~~~

Write $\sigma^2=\mathbb E L^2$. The fair-sign relative entropy at conditional mean $m$ is at least $m^2/2+m^4/12$. Thus $v\le 2I_n$ and $b^4/v\le\sigma^2\le b^2$, which also gives $v\ge b^2$. It follows that $b^2-\sigma^2\le 2(H+\epsilon)-b^2=O(b^4+\epsilon)$. By the fourth-moment identity for Rademacher sums,

~~~math
     \mathbb E L^4=3\sigma^4-2\sum_{j\lt n}c_j^4
                    \ge 3b^4-O(b^6+\epsilon),\qquad
     \mathbb E L^6\le15b^6 .
~~~

The sixth-moment bound follows from Gaussian pairings. With $e=\mathbb E(m-L)^2$, the tangent inequality for the fourth power gives $\mathbb E m^4\ge\mathbb E L^4-4\sqrt{e\mathbb E L^6}$. Therefore

~~~math
  e=v-2b^2+\sigma^2\le 2(H+\epsilon)-b^2-\mathbb E m^4/6
            \le C(b^6+\epsilon)+Cb^3\sqrt e .
~~~

Here $2H=-\log(1-b^2)=b^2+b^4/2+O(b^6)$. Absorbing the last term proves (2). [Infinite-width comparison with the stable predictor](../../research/lehmer-mahler-measure/reading-the-first-bit-of-a-geometric-subset-sum.md#the-first-sign-and-its-linear-predictor) · [Finite-width estimate for predicting successive signs](../2026-12-09/the-sharp-cubic-cost-of-predicting-ordinary-prefix-bits.md)

For $\epsilon\le b^2$ we have $\sigma\gg b$ and $0\le v-\sigma^2=O(b^4+\epsilon)$. The Berry–Esseen bound for $L/\sigma$ costs at most $C\sum|c_j|^3/\sigma^3\le Cb^2/\sigma$. Replacing the Gaussian scale $\sigma$ by $\sqrt v$ costs $O(b^2+\epsilon/b^2)$ in Kolmogorov distance, by the boundedness of $t e^{-t^2/2}$. Finally compare $m/\sqrt v$ and $L/\sqrt v$ at thresholds separated by $h>0$. Chebyshev costs $e/(vh^2)$ and a Gaussian interval costs $O(h)$. Taking $h=(b^4+\epsilon/b^2)^{1/3}$ proves the stated distance bound. [Berry–Esseen for independent summands, Theorem 0.1](https://www.math.uci.edu/~rvershyn/papers/berry-esseen.pdf#page=1)

## At the selected prime

For the support selection, the short-width theorem supplies a native unit with $d\le k$, preserving every binary equality through width $n$. If the uniform gap fails, its short log support is $o(k)$. The native binary atom bound forces $H\to0$. The signed and binary equality partitions agree under the affine change of coordinates. [Selection and lifting argument](selecting-one-prime-multiplier-from-a-short-ordinary-subset-count.md#why-the-same-pair-works-up-to-the-full-width)

For selection by the unmatched fraction, every fixed native unit has a high-order scalar reduction in each sufficiently large prime dyad. Reducing the native observation can only decrease $\tau_k$, and adding further independent digits decreases it as well. At a fixed unit, $\limsup_k\tau_k^2\le 2H$ by $v\le2I_k$ and the entropy bound above. The degree-ten example has $M<6/5$, so the selected short fraction is eventually below $0.65$. Hence a signed collision supplies a marked noncyclotomic irreducible factor $P$ of degree at most $k$, and all short equalities lift by the short resultant bound. The inequality $\tau_k\ge v_k\ge1-e^{-2H}$, valid in every degree and at every $H$, now gives $H\le-\log(0.35)/2<\log2$. The full signed resultant bound $n^k e^{nH}<p$ preserves every equality up to $n$. If the uniform gap fails, the fixed-source upper bound using arbitrarily small $H$ first gives $\tau_k\to0$, then the native lower bound gives $H\to0$ for the selected source. [Split reductions in every dyad and short resultant bound](selecting-one-prime-multiplier-from-a-short-ordinary-subset-count.md)

At both selections, Dimitrov's house bound gives $H\ge\log(2)/(4d)$. With $d\le\log_2 n$ this makes $\epsilon=o(H^A)$ for every fixed $A>0$. Under vanishing gap the Kolmogorov error is therefore $O(b)$. The normalized variables have second moment one, which gives uniform integrability of their absolute values. Their mean absolute values converge to $\sqrt{2/\pi}$ and $v/b^2\to1$ by (2). This proves (1), including its atom bound. In particular the normalized posterior laws also converge in Wasserstein distance of order one, so their means $\mathbb E[(m/\sqrt v-t)_+]$ converge uniformly in the threshold $t$ to the corresponding Gaussian values. [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545)

## One finite moment test

Fix any diverging integer sequence $J_n$ and use either selection. From the two integer fiber counts form the rational number

~~~math
             T_n=\sum_{j=0}^{J_n}
                   \frac{\mathbb E[m(Y)^{2j}]}{(2v)^j j!}.
~~~

A bounded lower limit for $T_n$ is equivalent to a uniform positive binary growth rate. Indeed a positive gap gives $v\ge1-e^{-2H}$ bounded below at both selections, so $T_n\le\exp(1/(2v))$ uniformly. Under failure of the gap, hold $J$ fixed and use (1). Truncating each nonnegative power at a finite height before taking limits gives

~~~math
             \liminf_n T_n\ge\sum_{j=0}^{J}\binom{2j}{j}4^{-j}.
~~~

The right side diverges as $J\to\infty$. This gives a finite statistic at each selected prime. A bounded lower limit, or a positive mass of exact first-sign ties, remains unproved for the unrestricted problem.
