# A Bessel lower bound from the integer carries of a finite character

## A finite obstruction in every signature

Let $\beta$ be a nontorsion algebraic unit of degree $d$, with minimal polynomial $P$ and $0<H=\ln M(\beta)\le1$. Write $S$ for the forward shift and $`\|x\|`$ for distance to the nearest integer on the reals. Choose any nonzero multiple $G$ of $P$ in $\mathbb Z[X]$, with

~~~math
                  g=\deg G,\qquad B=\|G\|_1 .
~~~

Use integers $1\le w\le N-g$. Take real numbers $u_0,\ldots,u_{N+w-2}$, with $P(S)u$ integral on all fitting rows. Thus these are lifts of the phases in turns of one character on the powers of $\beta$. Indeed choose the character on the first $d$ powers, an integral basis of $\mathbb Z[\beta]$, and propagate by the monic recurrence. Put

~~~math
 \begin{aligned}
     E&=\sum_{i=0}^{N+w-2}\|u_i\|^2,\qquad L=\max_i |u_i|,
     \\ U_i&=(G(S)u)_i\in\mathbb Z\quad(0\le i\le N+w-g-2),
     \qquad \widehat U(X)=\sum_i U_i X^{-i}.
 \end{aligned}
~~~

**Theorem.** Suppose that

~~~math
       \mathop{\mathrm{supp}} U\subseteq [w-1,N-g-1],\qquad
              \mathop{\mathrm{ord}}_P\widehat U<\mathop{\mathrm{ord}}_P G.     \tag{1}
~~~

The orders are multiplicities in $\mathbb Q[X,X^{-1}]$. In particular $P\nmid\widehat U$ suffices. Along any sequence with $H\to0$,

~~~math
 \boxed{\displaystyle
   w\gg N,\qquad d\ln(NB)+g\ln(N(1+L))=o(NH)
             \quad\Longrightarrow\quad HE\longrightarrow\infty .}    \tag{2}
~~~

For **centered lifts** $|u_i|\le1/2$, the size condition $d\ln(NB)+g=o(NH)$ alone suffices in (2), still with $w\gg N$. In fact $d\ln(NB)=o(NH)$ and $g=O(NH)$ suffice in this case.

The hypothesis concerns the integer carries on a finite interval. Neither the two ends of the real sequence nor the carries in the middle need be small. In particular there is no requirement that the character extend to an orbit of finite total energy. This distinction allows roots on the unit circle.

We prove the theorem using a lower bound for the [Bessel correction (5)](the-bessel-contribution-to-the-drop-at-the-factorial-crossing.md#removing-all-opposite-pairs). In words, short sums of translates of $u$ have large entropy already at the resolution of a small box of phases. Even when the integer carries outside the middle are nonzero, the bound below still applies with the entropy of a specific additive reading.

## A finite inequality for balanced signed returns

For $t>0$ define

~~~math
      R_N(t^2/4)=
       \sum_{\substack{v\in\mathbb Z^N,\ \sum v_i=0
                                      \\ \sum v_i\beta^i=0}}
             \prod_{i\lt N}\frac{I_{|v_i|}(t)}{I_0(t)} .
~~~

This uses the same Bessel functions as in the linked note. At any prime reduction the corresponding correction can only increase. Let $F(X)=\sum_{j<w} F_j X^j$ where each digit is the difference of two independent Bernoulli digits of mean $p$, independently at all sites. Write $\mathsf H$ for Shannon entropy in nats. In the quotient $\mathcal A=\mathbb Q[X,X^{-1}]/(G)$ set

~~~math
      \mathcal C(F)=
        \sum_{i=0}^{N-g-1}\left(\sum_{j\lt w}F_j U_{i+j}\right)X^{-i}
                              \pmod G .
~~~

**Claim.** For $0<t\le1$ and $0\le p\le1$ we have

~~~math
 \boxed{\begin{aligned}
    \ln R_N(t^2/4)\ \ge\ &
       \mathsf H(\mathcal C(F))-NH+
            Nt(1-4\pi^2 p E)-N\ln I_0(t)
       \\ &-O\big(d\ln(NB)+g\ln(N(1+L))\big).
 \end{aligned}}                                                       \tag{3}
~~~

For centered lifts the boundary term $g\ln(N(1+L))$ in the error of (3) can be replaced by $g\psi(pE)$, where

~~~math
      \psi(v)=
      \begin{cases}
       0 & v=0,
       \\ v\ln(e/v)&0\lt v\le1,
       \\ \ln(ev)&v>1.
      \end{cases}
~~~

Under (1) the first term on the right may be replaced by $\mathsf H(F(\beta))$. In fact (1) allows the full convolution, since $U_{i+j}$ can be nonzero only for $0\le i\le N-g-1$ when $0\le j<w$. Thus $\mathcal C(F)=F\widehat U\bmod G$. Equality of two readings implies that their difference polynomial is divisible by $P$ by the multiplicity inequality.

## What the two boundaries can hide

Use the compact additive character group of $\mathbb Z[\beta]$, writing $y_i$ for the phase in turns at $\beta^i$. Let $\mu$ be its Haar probability. Set

~~~math
          \epsilon=(20NB)^{-1},\qquad
          \mathcal D=\{y:\max_{i\lt N}\|y_i\|\le\epsilon\}.
~~~

We need the following lower bound,

~~~math
                 \ln\mu(\mathcal D)\ge -NH-O(d\ln(NB)).               \tag{4}
~~~

Here is a direct proof. Take $Q=\lceil 4/\epsilon\rceil$ and the product over $i<N$ of

~~~math
          \left|Q^{-1}\sum_{j=0}^{Q-1}e^{2\pi\mathrm i j y_i}
                    \right|^{2k},\qquad k=10N^2 B .
~~~

Its integral is the collision probability of the reading of a sum of $k$ independent digit words of alphabet $0,\ldots,Q-1$. There are at most $e^{NH}(6NkQ)^d$ possible readings. Indeed at a conjugate $z$ their modulus is at most $NkQ\max(1,|z|)^N$. Cover the real coordinates and the two axes per complex pair by boxes of diameter less than one in each embedding. No two distinct readings share a box by integrality of their nonzero difference norm. Cauchy–Schwarz gives the reciprocal lower bound for the integral. Outside $\mathcal D$ one geometric sum divided by $Q$ has modulus at most $1/(2Q\epsilon)\le1/8$. Since $H\le1$ and $d\le N$, $8^{-2k}$ is less than half the reciprocal bound, which proves (4).

For a realized $F$ take the character with phases

~~~math
                     x_i(F)=\sum_{j\lt w}F_j u_{i+j}\pmod1
                                  \qquad (0\le i\lt N).
~~~

It is the sum of translates of the original character, using signed multiplicities. Let $Y=x(F)+Y_0$ where $Y_0$ is independent and uniform on $\mathcal D$. We show that

~~~math
          \mathsf H(\mathcal C(F)\mid Y)
                         \le 2g\ln(3+4wL).                            \tag{5}
~~~

Given $Y$, fix any possible polynomial $F'$ and compare it with another possible $F$. For $D=F-F'$ choose integers $V_i$ so that

~~~math
        \left|\sum_{j\lt w}D_j u_{i+j}-V_i\right|\le2\epsilon
                       \qquad(0\le i\lt N).
~~~

Their absolute values are at most $2wL+1$. Apply $G(S)$ on the fitting rows. Both sides are integral and the error is at most $2B\epsilon<1$, so

~~~math
             \sum_{j\lt w}D_j U_{i+j}=(G(S)V)_i
                                  \qquad (0\le i\lt N-g).
~~~

Extend $V$ by zero outside $[0,N)$. The full Laurent polynomial of $G(S)V$ is $G(X)\sum_i V_i X^{-i}$, zero in $\mathcal A$. Hence $\mathcal C(D)$ is determined by the omitted output coordinates, at $-g,\ldots,-1$ and $N-g,\ldots,N-1$. Those depend only on the first and last $g$ entries of $V$. This gives at most $(3+4wL)^{2g}$ possible readings at the given $Y$, proving (5). In particular the complexity of the boundary values enters before multiplication by the possibly large coefficients of $G$.

### The entropy of the rounded boundary values

For centered $u$ write $\widetilde Y_i$ for the representative of the observed phase in $[-1/2,1/2)$. Before reduction modulo one put

~~~math
           T_i=\sum_{j\lt w}F_j u_{i+j},\qquad
           J_i=\mathop{\mathrm{round}}(T_i-\widetilde Y_i).
~~~

The rounding error is at most $\epsilon$ by the support of the added noise. For two possible inputs at the same $Y$, the preceding integers $V_i$ are exactly the differences of their $J_i$. Thus $Y$ and the first and last $g$ values of $J_i$ determine $\mathcal C(F)$. Independence and the zero means of the signed digits give

~~~math
    \mathbb E T_i^2=2p(1-p)\sum_{j\lt w}u_{i+j}^2\le 2pE .
~~~

Whenever $J_i\ne0$ we have $|T_i|\ge |J_i|-1/2-\epsilon\ge |J_i|/3$. Hence $\mathbb E J_i^2\le18pE$. Comparing its law with weights proportional to $e^{-a k^2}$ on the integers gives

~~~math
     \mathsf H(J_i)\le18a pE+\ln\sum_{k\in\mathbb Z}e^{-a k^2}
                         \ll\psi(pE)
~~~

with a suitable choice of $a$. For $0<pE\le1$ take $a=\ln(e/(pE))$ and sum a geometric majorant on the two tails. For $pE>1$ use $a=1/(pE)$ and bound the sum by $1+\sqrt{\pi/a}$. For $pE=0$ the integer vanishes almost surely. By subadditivity this proves

~~~math
            \mathsf H(\mathcal C(F)\mid Y)\ll g\psi(pE).              \tag{5a}
~~~

## From phase entropy to the Bessel correction

Write $\nu$ for the law of $Y$. By the relative entropy chain rule,

~~~math
 \begin{aligned}
       D_{\rm KL}(\nu\Vert\mu)
          &=-\ln\mu(\mathcal D)-\mathsf I(F;Y)
          \\ &\le NH-\mathsf H(\mathcal C(F))
                    +O\big(d\ln(NB)+g\ln(N(1+L))\big).
 \end{aligned}                                                       \tag{6}
~~~

Indeed every conditional translate given $F$ has divergence $-\ln\mu(\mathcal D)$, and the mutual information dominates that for the reading in (5). Using (5a) gives the sharper error stated after (3).

At each position the mean cosine before adding $Y_0$ is

~~~math
       \mathbb E\cos(2\pi x_i(F))
           =\prod_{j\lt w}\big(1-4p(1-p)\sin^2(\pi u_{i+j})\big)
                \ge 1-4\pi^2 p E .
~~~

Introduce an independent uniform common angle $b$ in turns. Fourier expansion gives the exact identity

~~~math
  I_0(t)^N R_N(t^2/4)=
      \int\exp\left(t\sum_{i\lt N}\cos(2\pi(y_i+b))\right)\,d\mu(y)\,db .
~~~

For the variational lower bound use $\nu$ and the uniform law on $`\|b\|\le\epsilon`$. Their joint divergence is bounded by (6) plus $\ln(1/(2\epsilon))$. The two perturbations from $Y_0$ and $b$ cost at most $4\pi\epsilon$ per cosine. Jensen's inequality with this change of probability proves (3).

## At the critical activity

Under (1), use $p=\lambda H$ with any fixed $\lambda>0$. The [sparse Bernoulli entropy theorem (1)](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#statement) gives

~~~math
                  \mathsf H(F(\beta))\ge (1-o(1))wH
~~~

uniformly in $w$, by conditioning on the second Bernoulli word. If $HE$ stays bounded on a subsequence in (2), choose $\lambda$ small enough that $4\pi^2\lambda HE\le w/(4N)$ there. For centered lifts the boundary error is $O(g)$ by (5a), since $pE=\lambda HE=O(1)$. Even when $g=O(NH)$, we may choose $\lambda$ still smaller, fixed along the subsequence, so the full boundary error from (5a) is at most $wH/8$ since $\psi(v)\to0$ as $v\downarrow0$. Taking $t=H$ and using $\ln I_0(t)\le t^2/4$ gives

~~~math
                   \ln R_N(H^2/4)\ge wH/2
~~~

eventually. The same holds for $t/H\to1$ at the argument $t^2/4$. In particular the balanced returns alone, after removing the Bessel contribution from identical multiplicities, would pay a fixed positive fraction of $NH$.

### Extracting relations with coefficients in $`\{0,1,-1\}`$

Let $A_l$ count vectors $`v\in\{0,1,-1\}^N`$ with exactly $l$ nonzero entries, $\sum v_i=0$ and $\sum v_i\beta^i=0$. Under the same hypothetical bound on $HE$,

~~~math
       \ln\sum_l A_l(H/2)^l\ge wH/2 .
~~~

Indeed use the same change of probability with the product of $1+H\cos(2\pi(y_i+b))$ in place of the exponential. Its integral is exactly the displayed sum. For $H\le1/2$, the log integrand has lost at most $NH^2$ by $\ln(1+x)\ge x-x^2$ on $[-1/2,1/2]$. This loss is $o(wH)$.

Consequently for some even $l\asymp NH$ one would have

~~~math
               A_l\ge (2/H)^l\exp(wH/3).
~~~

In fact $A_l(H/2)^l\le\binom Nl H^l\le(eNH/l)^l$ for $l>0$. With $c>0$ sufficiently small depending only on a lower bound for $w/N$, each term for $l<cNH$ is at most $\exp(wH/4)$, including the empty word. Each term for $l>3NH$ is at most one. Since $\ln(N+1)=o(wH)$, some remaining term gives the assertion. The two sign classes yield disjoint sets of equal size and equal sum.

### The contradiction at the original activity

On the other hand deleting the balance condition in the Fourier expansion gives

~~~math
     \ln R_N(H^2/4)\le
      \ln\int\exp\left(H\sum_{i\lt N}\cos(2\pi y_i)\right)\,d\mu(y)
                   \le N\mathcal P_\beta(H)=o(NH)
~~~

by supermultiplicativity and the [full limiting pressure theorem (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement). This contradiction proves (2).

## Two real recurrences meeting at one cut

Here is a version requiring only $P$, with no choice of auxiliary polynomial in its statement. Take two distinct bilateral real sequences $a_i,b_i$ satisfying the recurrence $P(S)$ exactly. Assume $a_i-b_i\in\mathbb Z$ for every $i$. For $n\ge1$ put

~~~math
       L_n=\max\left(\max_{-n\le i<0}|a_i|,
                           \max_{0\le i\lt n}|b_i|\right).
~~~

Then as $H\to0$,

~~~math
 \boxed{\displaystyle
        d\ln(n(1+L_n))=o(nH),\quad n\to\infty
       \quad\Longrightarrow\quad
                  H\sum_{i=-n}^{n-1}\|a_i\|^2\longrightarrow\infty .} \tag{7}
~~~

To choose a short multiple $G$, consider words of length $2d$ on an alphabet of $Q=10^4 d^2$ consecutive integers starting at zero. The embedding box argument of (4) gives at most $e^{2dH}(12d Q)^d<Q^{2d}$ different readings. A difference gives $P\mid G$, $g<2d$, $B\le2dQ$.

Splice the two sequences at zero, taking $a$ on the left and $b$ on the right. On the bilateral line $P(S)$ applied to this splice gives an integer sequence supported in $[-d,-1]$. It is nonzero because an exact solution agreeing with $a$ on the left must agree everywhere with $a$ by the recurrence, and then $b=a$ by backward propagation. Its Laurent polynomial cannot be divisible by $P$ since its support has width at most $d$. Applying $(G/P)(S)$ now gives carries of $P$-multiplicity exactly $`\mathop{\mathrm{ord}}_P G-1`$, supported in $[-g,-1]$.

Take $N=n$, $w=\lfloor n/3\rfloor$ and start the observed sequence at $-\lfloor(N+w-1)/2\rfloor$, using $N+w-1$ consecutive sites. Since $g=o(n)$, all carries above occur among the fitting rows and obey (1) in the shifted coordinates. The energy is bounded by the sum in (7), and the complexity assumption in (2) holds. This proves (7).

### A real Salem number and arbitrary neutral modes

Let $\beta>1$ be a Salem number. For any nonzero $x$ in the trace dual of $\mathbb Z[\beta]$ write $x_z$ for its embedding at the root $z$. Choose any conjugate-symmetric coefficients $c_z$ on the roots of modulus one and set

~~~math
        a_i=x_\beta\beta^i+\sum_{|z|=1} c_z z^i,\qquad
        b_i=-x_{1/\beta}\beta^{-i}
                         +\sum_{|z|=1}(c_z-x_z)z^i .
~~~

Their difference is the integer $`\mathop{\mathrm{Tr}}(x\beta^i)`$, also for negative $i$ since $\beta$ is a unit. They are distinct by independence of the modes. Thus (7) applies simultaneously to every such choice subject to its size condition. For example a sufficient condition is

~~~math
      d\ln\left(n\left(1+\sum_z|x_z|+\sum_{|z|=1}|c_z|\right)\right)
                             =o(nH).
~~~

This is a restriction even when arbitrary unit-circle modes are added to the expanding coordinate.

### A consequence without neutral roots

If no root is neutral, use the same trace construction with $a_i=\sum_{|z|>1}x_z z^i$ and $b_i=-\sum_{|z|<1}x_z z^i$. Both half-sequences then decay exponentially at their respective infinite ends. In particular

~~~math
          H\inf_{0\ne x\in\mathbb Z[\beta]^\vee}
                 \sum_{i\in\mathbb Z}
                     \left\|\sum_{|z|>1}x_z z^i\right\|^2
                              \longrightarrow\infty
                  \qquad (H\to0).                                    \tag{8}
~~~

Indeed for any sequence of choices of $x$ we may take $n$ arbitrarily large at each unit to satisfy the size condition in (7). Its finite sum is bounded by the bilateral one.

These results exclude energy of order $1/H$ in the stated regimes. They do not construct a character at that energy for every small-measure unit, and they leave the uniform positive gap open.

## A boundary estimate using one Hasse derivative

Under (1) write

~~~math
           a=\mathop{\mathrm{ord}}_P\widehat U,\qquad
           J_a=d\left(\ln(NB(1+L))+\ln\binom{N+a}{a}\right).
~~~

For the same observation $Y$ as in (5), the entropy lost about the value at $\beta$ satisfies

~~~math
           \boxed{\displaystyle
           \mathsf H(F(\beta)\mid Y)\le 2gH+O(J_a).}                 \tag{9}
~~~

This gives a further sufficient condition, valid for arbitrary lifts. Along any sequence with $H\to0$ satisfying (1),

~~~math
       \boxed{\displaystyle
              w-2g\gg N,\qquad J_a=o(NH)
                   \quad\Longrightarrow\quad HE\longrightarrow\infty .}  \tag{10}
~~~

For example, if $P\nmid\widehat U$, or more generally if $a$ stays bounded, it suffices that $w\gg N$, $g=o(N)$ and $d\ln(NB(1+L))=o(NH)$. This allows $g$ much larger than $NH$. The estimate (5a) remains useful when $a$ is large.

### Recovering the value from two short polynomials

For a fixed observation choose one possible input $F'$ and set $D=F-F'$ for any other possible input. Use the integers $V_i$ and their zero extension from (5), and write $\widehat V(X)=\sum_i V_i X^{-i}$. The support assumption in (1) puts every term of $D\widehat U$ on a fitting row. The full identity before reduction modulo $G$ is therefore

~~~math
                 D\widehat U=G\widehat V-B_- -B_+ ,
~~~

where $B_-,B_+$ are the omitted parts of $G\widehat V$ with exponents in $[1-N,g-N]$ and $[1,g]$, respectively. Each coefficient has modulus at most $B(2wL+1)$.

For a Laurent polynomial $J$, let $J^{[a]}(\beta)$ denote the coefficient of $T^a$ in $J(\beta+T)$. This is defined because $\beta\ne0$, with $(X^e)^{[a]}(\beta)=\binom ea\beta^{e-a}$ for every integer $e$. The polynomial $P$ is separable, so $\widehat U$ vanishes to order exactly $a$ at $\beta$ and $G$ vanishes to higher order. Taking this coefficient in the identity gives

~~~math
       D(\beta)\widehat U^{[a]}(\beta)
                     =-B_-^{[a]}(\beta)-B_+^{[a]}(\beta),
              \qquad \widehat U^{[a]}(\beta)\ne0 .
~~~

For $|e|\le N$ one has $|\binom ea|\le\binom{N+a}{a}$, using $|\binom{-k}a|=\binom{k+a-1}a$ for $k\ge1$. Thus each differentiated block, after removing a fixed power of $\beta$, is a reading of an integer polynomial of degree less than $g$ with coefficient bound

~~~math
                       C_a=B(2wL+1)\binom{N+a}{a}.
~~~

By the embedding box argument of (4), there are at most $e^{gH}(6gC_a)^d$ such readings per block. Removing a fixed power does not change the count. The two readings determine $D(\beta)$, hence $F(\beta)$ at this observation. Taking logarithms proves (9).

### The resulting Bessel estimate

Apply the relative entropy argument of (6) using the information about $F(\beta)$ itself. The other errors in that argument are $O(d\ln(NB))$, absorbed by $O(J_a)$. For $0<t\le1$ this gives

~~~math
 \ln R_N(t^2/4)
      \ge \mathsf H(F(\beta))-(N+2g)H
             +Nt(1-4\pi^2pE)-N\ln I_0(t)-O(J_a).                   \tag{11}
~~~

Suppose $HE$ stays bounded along a subsequence in (10). Choose a fixed $\lambda>0$ so small that $4\pi^2\lambda HE\le(w-2g)/(4N)$ throughout that subsequence. With $p=\lambda H$ the same sparse Bernoulli entropy estimate as above gives $\mathsf H(F(\beta))\ge(1-o(1))wH$. Taking $t=H$ in (11) gives

~~~math
                  \ln R_N(H^2/4)\ge (w-2g)H/2
~~~

eventually, because $N\ln I_0(H)\le NH^2/4=o(NH)$. The upper bound $o(NH)$ from the limiting pressure contradicts this, proving (10).
