# How a single prime cube controls two edit neighborhoods

Fix an odd prime $p$, a width $m$, and a set $X$ of eligible multipliers in $\mathbb F_p^\times$. All estimates below hold at the individual prime, uniformly in the width and the set $X$. At $x\in X$ let $\mu_x$ be the law of $\sum_{i=0}^{m-1}U_i x^i$ for independent fair bits $U_i$. Write $a_x$ for its largest atom, $C_x=\sum_z\mu_x(z)^2$ for its collision probability, and $D_x(E)$ for the fewest coefficients of a full fair sign word $E$ that must change to get a ternary word vanishing at $x$. An edit erases or flips a sign. Put $d_x=\mathbb E D_x/m$. All logarithms are natural; $h(s)=-s\log s-(1-s)\log(1-s)$ with the usual endpoint convention. [Two-word prime experiment](how-many-coefficients-of-two-random-sign-words-must-change-at-one-prime.md) · [A different distance operator for constrained subsets](a-fixed-distance-cube-bound-for-balanced-subset-sums-at-each-prime.md)

## An entropy bound in both directions

At every individual multiplier,

```math
 \log 2-h\!\left(\frac{1-d_x}{2}\right)
 \ \le\ \frac{-\log a_x}{m}
 \ \le\ \frac{-\log C_x}{m}
 \ \le\ \frac{H_1(\mu_x)}{m}
 \ \le\ h(d_x)+d_x\log 4,                                      \qquad (1)
```

where $H_1$ is Shannon entropy. In particular, along any sequence of primes and marks the normalized mean number of edits tends to zero exactly when the collision exponent $-m^{-1}\log C_x$ tends to zero. This is a pointwise statement, including when a different prime and multiplier are chosen at every width.

For the first bound choose a binary fiber $A$ of mass $a_x$. Couple a word $V$ uniform on $A$ to a fair word $U$ one bit at a time. Given the prefix of $V$, let $s_i$ be the conditional probability that $V_i=1$. Couple a fresh fair bit $U_i$ to $V_i$ so that the conditional mismatch probability is $|s_i-1/2|$; the joint binary law with this property exists at every prefix. The $U_i$ remain independent and fair. The entropy chain rule for the word $V$ gives

```math
 \sum_i\mathbb E[\log 2-h(s_i)]=-\log a_x .
```

The map $v\mapsto\log 2-h(1/2-v)$ is increasing and convex for $0\le v\le1/2$. Jensen's inequality therefore gives
$\log 2-h(1/2-\mathbb E d_H(U,A)/m)\le-m^{-1}\log a_x$, since the expected distance to the fiber is at most $\sum_i\mathbb E|s_i-1/2|$. Let $\bar U=1-U$ and $E=U-\bar U$. For each realization take nearest words in $A$ to $U$ and $\bar U$. Their difference vanishes at $x$, and differs from $E$ only on the union of the two sets of changed coordinates. Consequently $\mathbb E D_x\le2\mathbb E d_H(U,A)$, proving the first inequality.

The middle bounds follow from $C_x\le a_x$ and Jensen's inequality applied to $-\log\mu_x(Z)$ with $Z$ of law $\mu_x$. For the last bound choose a minimum repair deterministically and let $\Delta$ be the original sign word minus that repair. Its endpoint agrees with the original sign endpoint, whose distribution is a translate of the pushforward of $\mu_x$ by doubling. As $p$ is odd this has the same entropy as $\mu_x$. Write $d_i=\Pr(\Delta_i\ne0)$. The symbol $\Delta_i$ has at most four possible nonzero values, so entropy subadditivity followed by the concavity of $h$ gives

```math
 H_1(\mu_x)\le H_1(\Delta)\le\sum_i[h(d_i)+d_i\log4]
                    \le m[h(d_x)+d_x\log4].
```

These arguments also work for any sequence of coefficients in a finite abelian group of odd order.

## A bound for two words at an adaptively chosen mark

Let $t$ be an integer with $0\le t<m$, let $r_t(x)=\Pr(D_x\le t)$, and let $B_{m,p}(t)$ denote the probability that two independent fair sign words both admit such a repair at some common $x\in X$. Define $V_t(b)=\sum_{j=0}^t\binom mj b^j$. Suppose $X$ is nonempty and write $M=\max_{x\in X}C_x$. Then

```math
 B_{m,p}(t)\ \le\ (m-1)V_t(2)\min\{1,\sqrt{V_t(4)M}\}.            \qquad (2)
```

In fact each accepted sign endpoint is an endpoint of an error word in $`\{0,\pm1,\pm2\}^m`$ with at most $t$ nonzeros. There are at most $V_t(4)$ such endpoints. Applying Cauchy–Schwarz to their sign probabilities gives $r_t(x)\le\sqrt{V_t(4)C_x}$. If the actual error endpoints are known, their cardinality replaces $V_t(4)$ here. For any single realized sign word, exactly $V_t(2)$ distinct ternary words are within distance $t$. Each is a nonzero polynomial modulo $p$ because $t<m$, so it vanishes at at most $m-1$ scalar marks. Averaging this count gives $\sum_{x\in X}r_t(x)\le(m-1)V_t(2)$. Independence of the two inputs at each fixed mark and the union bound give $B_{m,p}(t)\le\sum_x r_t(x)^2$, proving (2).

Conversely, let $h^{-1}$ denote the inverse on $[0,1/2]$, set $\gamma=-m^{-1}\log M$, and put $b=1-2h^{-1}(\log2-\gamma)$. The domain is valid because $M\ge2^{-m}$ from identical binary words. Equation (1) and the bounded differences inequality give

```math
 B_{m,p}(t)\ \ge
 \ \left[1-\exp\{-2m(t/m-b)_+^2\}\right]^2.                        \qquad (3)
```

Indeed one can choose a maximizing mark for $M$ before drawing either word. There $d_x\le b$ by (1), and changing one input sign changes $D_x$ by at most one. If $M=e^{-o(m)}$, every fixed positive edit fraction therefore suffices at this prime with probability $1-e^{-\Omega(m)}$. In the other direction, if $M\le e^{-\gamma_0m}$ with fixed $\gamma_0>0$, (2) gives exponential decay for $t=\lfloor\eta m\rfloor$ whenever $0<\eta<1/2$ and $3h(\eta)+\eta\log16<\gamma_0$. Both inequalities avoid a factor proportional to the number of eligible marks. The missing estimate for the prime test concerns how often the maximum $M$ can have a small exponent.

In particular, take a uniform $m$-bit prime, all marks of order greater than $m^{4/3}$, and use $M=0$ if there are none. The fixed-tolerance criterion for Lehmer's conjecture in the linked note is equivalent to the existence of a constant $\gamma_0>0$ and an infinite sequence of widths along which

```math
 \Pr_p\!\left(\exists x\in X:\ \sum_z \mu_x(z)^2\ge e^{-\gamma_0m}\right)
         \longrightarrow 0.                                           \qquad (4)
```

Indeed, if (4) holds, choose $\eta$ sufficiently small in (2). Conversely, if the prime-averaged $B_{m,p}(\lfloor\eta m\rfloor)$ tends to zero, choose $\gamma_0>0$ small enough that $1-2h^{-1}(\log2-\gamma_0)<\eta$. On the event in (4) the lower bound (3) tends to one uniformly. Thus (4) tests the prime through one ordinary subset-sum distribution and uses neither sign samples nor repair searches. The pointwise inequalities above establish this equivalence without an integral lifting assumption.

For the original question about distinct sums, let $S_x$ be the support of $\mu_x$. Cauchy–Schwarz gives $C_x\ge 1/|S_x|$. The cube estimate of Jain, Sah and Sawhney gives $\log|S_x|\le O(1+\sqrt{m\log(1/C_x)})$ in the reverse direction. Their proof uses the endpoint homomorphism only to certify injectivity of adding a system of fiber representatives to an iterated sumset of a single fiber; this works in $\mathbb F_p$ as well. Hence (4) equivalently excludes an eligible mark with $|S_x|\le e^{\delta m}$, for some fixed $\delta>0$, along a sequence of widths. Pointwise, $d_x\to0$ is equivalent to $m^{-1}\log|S_x|\to0$ at moving marks. [Jain, Sah and Sawhney, Theorem 1.2 and Lemma 2.2](https://arxiv.org/pdf/2101.07726#page=5) · [Proof of the abelian-group version](../../solved-conjectures/research/lehmer-mahler-measure/which-prime-field-cayley-graphs-have-polynomially-small-gaps.md#from-a-spectral-estimate-to-the-number-of-distinct-subset-sums)

The endpoint condition used for (2) can strictly overestimate acceptance even at an eligible mark of an $m$-bit prime. At $m=4$, $p=11$, $x=2$ has order ten. The word $(-1,-1,-1,1)$ has endpoint one. This is the endpoint of a one-site error with coefficient $+1$ in position zero, but at that position the input can only contribute $-1$ or $-2$ as an actual error. Checking the four possible erased or flipped coefficients gives no one-edit repair. Two edits suffice, by changing the second coefficient to zero and the third to $+1$. Thus an error-syndrome count alone cannot give a lower bound for the probability of an actual repair.
