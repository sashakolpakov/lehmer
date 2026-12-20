# The forced power distance at any fixed positive density

In a sum of random powers replace one term by $1$. At a fixed positive number of terms per position, the total variation distance has a universal leading constant on long reductions of units of small log Mahler measure. The same constant applies when the number of terms per position tends to zero more slowly than the log measure.

## The finite experiment

Let $\beta$ run through nontorsion algebraic units of degree $d$ and log Mahler measure $H$. At an odd $n$-bit prime $p$ take any root $x$ of the minimal polynomial of $\beta$ modulo $p$. Write $C_k(v)$ for the number of ordered lists of $k$ exponents in $[0,n)$ whose powers of $x$ sum to $v$ modulo $p$. Repetitions are allowed and the empty list contributes at zero. As in the [endpoint test](one-forced-endpoint-and-the-entropy-of-all-the-powers.md#a-test-using-only-the-original-list), put

~~~math
             E_k=\frac1{2n^k}\sum_{v\bmod p}
                         |C_k(v)-n C_{k-1}(v-1)| .
~~~

Thus $E_k$ compares the law of $k$ independent uniform choices with the law with one choice forced to exponent zero.

**Theorem.** Suppose $H\to0$ and $d\ln(6n)=o(nH)$. For every fixed $c>0$,

~~~math
          \boxed{\displaystyle
                   E_{\lfloor cn\rfloor}\sim\sqrt{\frac{H}{\pi c}} .}    \tag{1}
~~~

More generally, for integer $k$ with $k/(nH)\to\infty$ and $d\ln(6(n+k))=o(nH)$,

~~~math
          \boxed{\displaystyle E_k\sim\sqrt{\frac{nH}{\pi k}} .}         \tag{2}
~~~

There is no condition on the distribution of the contracting conjugates. The [two limiting profiles](two-limiting-profiles-for-the-forced-first-power.md#the-finite-count-and-the-limits) at lengths comparable to $nH$ concern a scale on which individual large coefficients may still matter. Here the distance itself tends to zero, so the proof must preserve its leading term.

## An entropy bound for translating the full law

First work in $\mathbb Z[\beta]\times\mathbb Z$ with $g_j=(\beta^j,1)$. Use independent Poisson counts $N_j$ of mean $a>0$. Let $F_m$ be the entropy in nats of $\sum_{j=0}^{m-1}N_jg_j$, using the same $a$ at all widths. Put

~~~math
              Y=\sum_{j=0}^{n-1}N_jg_j,\qquad
              M=\mathcal L(Y),\qquad Q=\mathcal L(Y+g_0).
~~~

In particular the count at position zero is random in **both** laws. We claim the relative entropy satisfies

~~~math
          \boxed{\displaystyle
             aD(Q\Vert M)\le F_n-F_{n-1}\le F_n/n .}                 \tag{3}
~~~

The increment is the mutual information of $N_0$ with $Y$. Indeed, conditioning on $N_0$ leaves a translate of the shorter sum with first coordinate multiplied by $\beta$. This information decreases weakly with width since the next independent summand adds noise. This gives the second inequality.

For the first inequality, split $N_0$ into $r$ independent counts $U_i$ of mean $a/r$. Their vector supplies exactly the information of $N_0$ about $Y$ since $Y$ depends on them only through their sum. By independence and conditional subadditivity,

~~~math
           F_n-F_{n-1}
             =\mathsf I((U_i)_{i=1}^r;Y)
             \ge\sum_{i=1}^r\mathsf I(U_i;Y)
             \ge a e^{-a/r}D(Q_r\Vert M).
~~~

In the last step keep only the term $U_i=1$ in the average of the conditional relative entropies. Its conditional law $Q_r$ is the translate by $g_0$ of the sum with the mean at zero reduced to $a-a/r$. Coupling by adding back an independent Poisson count gives $`\|Q_r-Q\|_{\rm TV}\le1-e^{-a/r}`$. Let $r$ tend to infinity at each fixed input. Lower semicontinuity of relative entropy gives (3), also directly by Fatou applied to $u\ln u-u+1$ with reference law $M$. All these translates are supported on the support of $M$.

In the rest of the proof use any sequence of means with

~~~math
             a/H\to\infty,\qquad d\ln(6(n+na))=o(nH).
~~~

These hypotheses imply $nH\to\infty$. The [embedding bound for the sum with its count](two-limiting-profiles-for-the-forced-first-power.md#information-at-the-first-position) gives

~~~math
          F_n\le nH+d\ln(8(1+na))+1+\ln(1+na)=nH+o(nH).
~~~

In fact at count $l$ the reading at a conjugate $z$ has modulus at most $l\max(1,|z|)^n$. Boxes of side $1/2$ at the real embeddings and at one embedding per complex pair separate distinct readings by the integral norm of their difference. There are at most $(8(1+l))^d e^{nH}$ occupied boxes. Average the log bound by Jensen and add the entropy of the count, at most $1+\ln(1+na)$ by comparison with the geometric law of the same mean. Thus

~~~math
                    D(Q\Vert M)\le(1+o(1))H/a.                        \tag{4}
~~~

## A bounded linear statistic

Use the [contracting projection and its identities (6)](two-limiting-profiles-for-the-forced-first-power.md#the-contracting-projection). Explicitly, in real $\ell^2(\mathbb N_0)$ let $\Pi$ project onto the span of the real and imaginary parts of $(z^j)_{j\ge0}$ at conjugates $z$ with $|z|<1$. For $b=\Pi e_0$ and $a_0=1-e^{-2H}$ we have

~~~math
       b_0=\sum_{j\ge0}b_j^2=a_0,\qquad
       \sum_{j\ge1} j b_j^2\le d,\qquad |b_j|\le a_0 .              \tag{5}
~~~

For the last bound the left shift $L$ preserves the indicated span and has norm at most one. Hence $b_j=\langle L^j b,e_0\rangle=\langle L^j b,b\rangle$ has magnitude at most $`\|b\|_2^2`$.

Put $v_j=b_j/a_0$, so $v_0=1$ and $|v_j|\le1$. A real linear combination of the embeddings sends $\beta^j$ to $v_j$ for every $j$, by the definition of the span. Center and normalize this functional of the observed sum by putting

~~~math
       X=\lambda\sum_{j=0}^{n-1}v_j(N_j-a),\qquad
                    \lambda=\left(a\sum_{j=0}^{n-1}v_j^2\right)^{-1/2}.
~~~

Under $M$ it has mean zero and variance one. Under $Q$ it has the same law shifted by $\lambda$. By (5) the omitted part of $\sum_{j\ge0} b_j^2$ is at most $d/n=o(H)$, so

~~~math
                \lambda^2\sim a_0/a\sim 2H/a,\qquad\lambda\to0 .       \tag{6}
~~~

For real or purely imaginary $u$ use the Poisson exponent

~~~math
       \psi(u)=a\sum_{j=0}^{n-1}
              \big(\exp(u\lambda v_j)-1-u\lambda v_j\big),
            \qquad \mathbb E_M e^{uX}=e^{\psi(u)} .
~~~

Uniformly on bounded sets of such $u$,

~~~math
                 \psi(u)=u^2/2+O(|u|^3\lambda).
~~~

Indeed $a\lambda^3\sum_j|v_j|^3\le a\lambda^3\sum_j v_j^2=\lambda$. Taking imaginary arguments gives convergence of $X$ under $M$ to a standard normal. The unit second moment gives uniform integrability of $|X|$, hence $\mathbb E_M|X|\to\sqrt{2/\pi}$.

## The full translated law is close to an exponential tilt

Define $T$ on the same output space by $dT/dM=\exp(\lambda X-\psi(\lambda))$. Since $\mathbb E_Q X=\lambda$,

~~~math
    0\le D(Q\Vert T)
       =D(Q\Vert M)-\lambda^2+\psi(\lambda)
       =D(Q\Vert M)-\lambda^2/2+O(\lambda^4).
~~~

By (4) and (6) this is $o(\lambda^2)$. Pinsker gives $`\|Q-T\|_{\rm TV}=o(\lambda)`$. To compute the other distance let $U=\lambda X-\psi(\lambda)$. The error in linearizing the exponential is nonnegative and has expectation

~~~math
                \mathbb E_M|e^U-1-U|=\psi(\lambda)=O(\lambda^2).
~~~

Consequently

~~~math
  \|M-T\|_{\rm TV}
       =\tfrac12\lambda\,\mathbb E_M|X|+O(\lambda^2)
       \sim\lambda/\sqrt{2\pi}.
~~~

The triangle inequality now gives

~~~math
          \boxed{\displaystyle
              \|M-Q\|_{\rm TV}\sim\sqrt{\frac{H}{\pi a}} .}           \tag{7}
~~~

The estimate on $D(Q\Vert T)$ transfers the leading term from the single statistic to the full output laws.

## Recovering a single integer length

Write $E_l^\beta$ for the forced distance at fixed length $l$ over $\mathbb Z[\beta]$ and $\mu_l$ for the unforced law there. Let $p_l$ denote the Poisson masses of mean $na$, with $p_{-1}=0$. At total count $l$ the laws $M,Q$ have slices $p_l\mu_l$ and $p_{l-1}\tau_1\mu_{l-1}$ respectively, the latter zero for $l=0$. Here $\tau_1$ translates by one. Replacing $p_l$ in the first slice by $p_{l-1}$ shows

~~~math
      \left|\|M-Q\|_{\rm TV}-\mathbb E E^\beta_{1+\mathrm{Pois}(na)}
          \right|
           \le \tfrac12\sum_{l\ge0}|p_l-p_{l-1}|
           =\max_l p_l=O((na)^{-1/2}).
~~~

The last two steps use unimodality and Stirling. This is $o(\sqrt{H/a})$ since $nH\to\infty$.

For $k$ as in (2) fix $0<\varepsilon<1$ and use $a_\pm=(1\pm\varepsilon)k/n$. Both choices meet the hypotheses of (7). The random lengths $L_\pm=1+\mathrm{Pois}(na_\pm)$ satisfy

~~~math
     \Pr(L_- > k)+\Pr(L_+ < k)=O_\varepsilon(1/k)
                                     =o(\sqrt{nH/k})
~~~

by Chebyshev. Since $E_l^\beta$ is nonincreasing by convolution and takes values in $[0,1]$,

~~~math
      \mathbb E E^\beta_{L_+}-\Pr(L_+ < k)
                     \le E^\beta_k
                     \le \mathbb E E^\beta_{L_-}+\Pr(L_- > k).
~~~

After division by $\sqrt{nH/(\pi k)}$ the lower and upper limits are thus bounded below by $(1+\varepsilon)^{-1/2}$ and above by $(1-\varepsilon)^{-1/2}$ respectively. Let $\varepsilon$ decrease to zero.

Finally the union of readings through length $k$ reduces injectively to the prime field. Every nonzero difference has absolute norm at most $(2k)^d e^{nH}=\exp(o(n))<p$ eventually, while reduction to zero would force divisibility of that norm by $p$. This also proves distinctness of the first $n$ powers after reduction since $\beta$ is nontorsion. Hence $E_k=E_k^\beta$, proving (2) and then (1) with $k=\lfloor cn\rfloor$. No reduction of unbounded Poisson counts is required.

The formulas describe sequences with $H\to0$ under the stated width conditions. Whether there is a uniform positive lower bound on $H$ remains open.
