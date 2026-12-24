# Dyadic signing losses and the parity of two relations

Take any weights $`z_1,\ldots,z_v`$ in a finite abelian group $G$ of odd order. Write

~~~math
       \Gamma=\{a\in\mathbb Z^v:\ \sum_i a_i z_i=0\},\qquad
       S=\ln\left|\sum_{i=1}^v\{0,z_i\}\right|.
~~~

When two elements of $\Gamma$ have the same coordinate parities, their half-sum and half-difference are again in $\Gamma$. We use this first for signings of a random mask, then for representatives of a uniformly random parity with larger coefficients. All probabilities below are finite sums except in the last section on Gaussian weights.

## Zero signings at all sparse scales

Keep site $i$ independently with probability $`0\le t_i\le1/2`$, obtaining a mask $I$. Let $P(t)$ be the probability that **some** assignment of signs to the retained sites sums to zero. Let $C(t)$ be the probability that **independent fair** signs on those sites sum to zero. The empty mask is successful in both tests. A scalar argument uses the same probability everywhere.

**Theorem.** For arbitrary such $t$,

~~~math
      P(t)\ge\left(\frac{C(t)}{C(t/2)}\right)^2,\qquad
      \sum_{j\ge0}\ln\frac1{P(2^{-j}t)}\le2\ln\frac1{C(t)}.            \tag{1}
~~~

In particular

~~~math
          \boxed{\displaystyle
                 \sum_{j\ge1}\ln\frac1{P(2^{-j})}\le2S.}             \tag{2}
~~~

For powers $`z_i=x^{i-1}`$ in the prime cycle with $v=n$, any linear lower bound on this sum of losses forces exponential binary growth. Conversely, if $s=S/n\to0$ and $s>0$, at least half the dyadic scales $`\sqrt s\le 2^{-j}\le1/2`$ satisfy

~~~math
                     P(2^{-j})\ge \exp(-O(S/\ln(1/s))).
~~~

Indeed there are order $\ln(1/s)$ such scales. Each success uses only coefficients in $`\{-1,0,1\}`$ with precisely the prescribed support.

For the proof use the [earlier splitting identity (4)](../2026-12-20/the-number-of-splits-of-a-union-at-the-rarest-even-size.md#a-finite-identity-and-the-upper-bounds), here without a balance condition. Let $`m_I`$ count the successful signings on $I$, and $`r_I=m_I/2^{|I|}`$. Given a pair of successful signings, the half-sum retains the coordinates where the signs agree and the half-difference retains the others. This is a bijection, with inverse given by sum and difference. Thus

~~~math
             m_I^2=\sum_{J\subseteq I}m_J m_{I\setminus J},\qquad
             r_I^2=2^{-|I|}\sum_{J\subseteq I}r_J r_{I\setminus J}.
~~~

For a character $\chi$ write $`\chi(z_i)=e^{\mathrm i\theta_i(\chi)}`$. Averaging the last formula and using character orthogonality with independent uniform $\chi,\psi$ gives

~~~math
 \begin{aligned}
  C(t)&=\mathbb E r_I
      =\mathbb E_\chi\prod_i(1-t_i+t_i\cos\theta_i(\chi)),
  \\ \mathbb E r_I^2
      &=\mathbb E_{\chi,\psi}\prod_i
        \left(1-t_i+\tfrac{t_i}2
                   (\cos\theta_i(\chi)+\cos\theta_i(\psi))\right).
 \end{aligned}
~~~

Every factor on the second line is nonnegative. It increases by $`t_i^2(1-\cos\theta_i(\chi))(1-\cos\theta_i(\psi))/4`$ when replaced by the product of the corresponding two first-line factors with $`t_i/2`$. Hence $`\mathbb E r_I^2\le C(t/2)^2`$. Cauchy–Schwarz on the event $`r_I>0`$ proves the first bound in (1). Telescope it, using $C(2^{-j}t)\to1$. Finally $C(1/2)$ is the collision probability of two independent fair binary words, at least $e^{-S}$ by Cauchy–Schwarz. This proves (2).

## A converse at one fixed sparse scale

Suppose $I$ consists of $d\ge\alpha v$ sites, $`0<\alpha\le1`$, with all $2^d$ binary sums distinct. For a uniform retention probability $t$,

~~~math
        0\lt t\le2^{-1-4/\alpha}
               \quad\Longrightarrow\quad P(t)\le4e^{-\alpha tv/12}.
                                                                         \tag{3}
~~~

This is related to the [translated dissociated set estimate (3)](../2026-12-22/a-doubling-test-on-a-prescribed-number-of-random-powers.md#counting-long-signed-relations). Here no translations of $I$ are needed. We bound the probability of signing the entire random mask for an arbitrary list.

For any fixed target $y$, at most $2^k$ different $k$-subsets of $I$ admit a signing to $y$. Indeed each such signing yields $2^{d-k}$ ordered pairs of binary words on $I$ whose difference reads $y$, by choosing the common bits off the subset freely. Distinct supports give disjoint sets of pairs. There are at most $2^d$ pairs in total since either word determines the other.

Condition on the retained mask $W$ outside $I$ and on the number $k$ of retained sites inside $I$. The outside signs give at most $`2^{|W|}`$ targets, and the inside set is uniform of size $k$. Thus the conditional probability of success is at most

~~~math
                   \min\left(1,\frac{2^{|W|+k}}{\binom dk}\right).
~~~

Outside an event of probability at most $3e^{-\alpha tv/12}$, the binomial Chernoff bounds give $td/2\le k\le2td$ and $`|W|+k\le3tv/2`$. There

~~~math
                  \binom dk\ge(d/k)^k
                       \ge(1/(2t))^{td/2}\ge2^{2tv}.
~~~

This proves (3).

Consequently for any family of lists with $v\to\infty$, these properties are equivalent, with constants uniform over the family.

* There is a fixed $c>0$ with $S\ge cv$ for all sufficiently large $v$.
* There are a fixed integer $j\ge1$ and a fixed $\eta>0$ with $P(2^{-j})\le e^{-\eta v}$ for all sufficiently large $v$.

Indeed choose $\alpha\in(0,1/2)$ with $-\alpha\ln\alpha-(1-\alpha)\ln(1-\alpha)\lt c$. The [binary Sauer bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum) gives a set $I$ as above. Take $j=\lceil1+4/\alpha\rceil$ and $\eta=\alpha 2^{-j}/24$ by (3). Conversely (2) gives $c=\eta/2$.

## Uniform parities with a bounded alphabet

Let $\epsilon$ be a uniform binary vector and put

~~~math
      P_m=\Pr\{\exists a\in\Gamma:\ a\equiv\epsilon\bmod2,
                   \ \|a\|_\infty\le m,\quad \|a\|_2\le2\sqrt{mv}\}
                  \qquad (m\ge1).
~~~

This gives a lower bound for the [parity probability](the-cost-of-random-coefficient-parities-at-one-prime.md#a-question-about-finite-cyclic-groups) at radius $2\sqrt{mv}$. In particular $`P_1=P(1/2)`$. Write $`C_m(t)`$ for the zero probability after adding $m$ independent copies of the randomly signed sum at constant retention probability $t$. Set $`A_m=C_m(1/2)`$, $`B_m=C_m(1/4)`$ and $`A_0=1`$.

**Theorem.** For every $m\ge1$,

~~~math
        \boxed{\displaystyle
           P_m\ge(1-e^{-cv})^2\left(\frac{A_m}{B_m}\right)^2,
                         \qquad c=1-\tfrac12\ln2.}                    \tag{4}
~~~

The factor $(1-e^{-cv})^2$ can be omitted if only the coordinate bound is imposed, in particular for $m\le4$ when it already implies the Euclidean bound. For $1\le k\le m/8$ and $j=\lfloor m/2-k\rfloor$ we have

~~~math
         B_m\le A_j\exp\big(v(m+1)e^{-3k}\big).                      \tag{5}
~~~

Thus the loss for one uniform parity test is controlled by the change of the ordinary collision probability between two numbers of copies whose ratio can be taken arbitrarily close to two.

Let $a\in\mathbb Z^v$ have independent coordinates, each a sum of $m$ independent fair binary differences. Its parity is uniform. Take an independent copy $b$ and write $E$ for the event that their parities coincide. The probability of $E$ is $2^{-v}$. Conditionally on $E$, the two input vectors are obtained by choosing a common uniform parity and sampling each independently given that parity. Consequently if $`q_\epsilon=\Pr(a\in\Gamma\mid a\equiv\epsilon\bmod2)`$ then

~~~math
        \mathbb E_\epsilon q_\epsilon=A_m,\qquad
        \mathbb E_\epsilon q_\epsilon^2
        =\Pr\{(a+b)/2,(a-b)/2\in\Gamma\mid E\}.
~~~

Compute the second expression by character orthogonality. For site $i$ use angles $`\theta=\theta_i(\chi)`$ and $`\phi=\theta_i(\psi)`$ and set $u=\cos(\theta/2)$, $w=\cos(\phi/2)$. The characteristic function of one coordinate before conditioning is $`\cos^{2m}(\theta/2)`$. Inserting the parity indicator $`(1+(-1)^{a_i+b_i})/2`$ and dividing by its mean gives the factor

~~~math
 \begin{aligned}
 &\cos^{2m}((\theta+\phi)/4)\cos^{2m}((\theta-\phi)/4)
  +\sin^{2m}((\theta+\phi)/4)\sin^{2m}((\theta-\phi)/4)
 \\ &\quad=\left(\frac{u+w}2\right)^{2m}
            +\left(\frac{u-w}2\right)^{2m}
 \le\left(\frac{u^2+w^2}2\right)^m
 \le\left(\frac{1+u^2}2\right)^m
       \left(\frac{1+w^2}2\right)^m .
 \end{aligned}
~~~

The last two factors are the characteristic functions at retention probability $1/4$. Thus $`\mathbb E_\epsilon q_\epsilon^2\le B_m^2`$.

For the norm restriction use the [tilted Fourier estimate (4)](many-dense-targets-at-one-binary-denominator.md#a-gaussian-comparison-for-any-bounded-linear-reading) on the underlying $mv$ differences, repeating each tilt $m$ times. Its inversion proof applies on $G$ with the characters averaged uniformly. It gives

~~~math
    \mathbb E\big(e^{\langle y,a\rangle}\mid a\in\Gamma\big)
                         \le \exp(m\|y\|_2^2/2).
~~~

Indeed the modulus of each tilted factor is $`\cos^2(\theta/2)+\sinh^2(y_i/2)`$. Expanding the product, each deleted factor costs at most two by forcing that difference to be zero. The resulting multiplier is at most $`\prod_i\cosh(y_i)^m`$. Average the estimate with $y$ a standard normal vector divided by $\sqrt{2m}$. The conditional expectation of $`\exp(\|a\|_2^2/(4m))`$ is at most $2^{v/2}$. Therefore the conditional probability of failing the norm restriction is at most $e^{-cv}$. Imposing it on $`q_\epsilon`$ preserves a mean of at least $`(1-e^{-cv})A_m`$ and cannot increase the second moment. Cauchy–Schwarz gives (4).

For (5), at $0\le z\le1$ we have

~~~math
                 \left(\frac{1+z}2\right)^m\le z^j+e^{-3k}.
~~~

Indeed set $z=e^{-y}$. For $y\le8k/m$ the logarithm on the left is at most $`-my/2+my^2/8\le-jy`$ by $\ln\cosh(y/2)\le y^2/8$. At the cutoff it is at most $-4k+8k^2/m\le-3k$, and the left side decreases thereafter. Use this bound at $`z=\cos^2(\theta_i(\chi)/2)`$ in the character formula for $`B_m`$. Expand the product. Each missing factor $z^j$ costs at most $2j+1$ relative to $`A_j`$, since we can force the corresponding coefficient of the $j$ copies to be zero, an event of probability $`4^{-j}\binom{2j}{j}\ge1/(2j+1)`$. This proves (5) by the binomial theorem.

For an explicit telescoping form start at any integer $`m_0\ge64`$ and iterate

~~~math
        k_i=\lceil\ln(4m_i)\rceil,\qquad m_{i+1}=2m_i+2k_i .
~~~

Then $`k_i\le m_{i+1}/8`$, and for every positive integer $l$,

~~~math
   \sum_{i=1}^l\ln(1/P_{m_i})
       \le 2\ln\frac{A_{m_0}}{A_{m_l}}
                    +O(v/m_0^2+l e^{-cv}) .                         \tag{6}
~~~

Indeed $`(m_{i+1}+1)e^{-3k_i}\ll m_i^{-2}`$ and the $`m_i`$ at least double. The first term is at most $`2\ln|G|`$ since every $`A_m`$ is a collision probability. The $l e^{-cv}$ error disappears for the version using only the coordinate bound.

## Exact collision identity with Gaussian weights

For any full lattice $\Gamma$ in Euclidean space let $`\Theta_\Gamma(u)=\sum_{a\in\Gamma}e^{-u\|a\|_2^2}`$ for $u>0$. Sample two independent points with weights proportional to these summands. Their probability of lying in the same class modulo $2\Gamma$ is exactly

~~~math
              \left(\frac{\Theta_\Gamma(2u)}{\Theta_\Gamma(u)}\right)^2 .
                                                                         \tag{7}
~~~

The half-sum and half-difference range bijectively over $\Gamma^2$, and the original sum of squared norms is twice the new sum. For the relation lattice above, $\Gamma\cap 2\mathbb Z^v=2\Gamma$ by odd order, so these classes are precisely the coordinate parities.

In particular let $`H_2^\Gamma(u)`$ be the negative logarithm of (7) and define $`\Delta(u)=H_2^{\mathbb Z^v}(u)-H_2^\Gamma(u)`$ for that relation lattice. If $`G_0`$ is the subgroup generated by the weights, then

~~~math
         \Delta(u)\ge0,\qquad
          \sum_{j\in\mathbb Z}\Delta(2^j u)=2\ln|G_0| .               \tag{8}
~~~

Indeed $`\Delta(u)=2\ln(Q(2u)/Q(u))`$ with $`Q(u)=\Theta_\Gamma(u)/\Theta_{\mathbb Z^v}(u)`$. By Fourier inversion $Q$ is the average over characters of $`G_0`$ of the product of the individual normalized Gaussian characteristic functions. At angle $\theta$ the Jacobi triple product writes such a function as

~~~math
       \prod_{l\ge1}\left(1-\frac{2b_l}{(1+b_l)^2}(1-\cos\theta)\right),
                  \qquad b_l=e^{-(2l-1)u}.
~~~

Every factor is nonnegative and increasing in $u$. At $u\to\infty$ the function tends to one. At $u\downarrow0$ it tends to zero unless the angle vanishes modulo $2\pi$, as is seen by keeping arbitrarily many fixed factors. Hence $Q$ increases from $`1/|G_0|`$ to one, and telescoping gives (8).

The identities isolate losses of parity information over a range of scales. They do not prove that a fixed proportion of the loss occurs at bounded coefficient size in the prime cycle.
