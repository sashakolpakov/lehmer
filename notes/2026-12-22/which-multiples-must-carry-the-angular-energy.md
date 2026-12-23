# Which multiples must carry the angular energy?

## Deletion at every cutoff down to the first angular scale

Let $P$ be the minimal polynomial of a nontorsion algebraic unit of degree $d$, with no quotient of distinct roots a root of unity. Write

~~~math
   H=\ln M(P),\qquad Z=H^{-1/3},\qquad
   s_j=\sum_{P(z)=0}\left(\frac{z}{\max(1,|z|)^2}\right)^j,
   \qquad S_I(K)=\sum_{\substack{1\le j\le K\\j\in I}}\frac{|s_j|^2}j .
~~~

Use $S(K)$ for the full sum. Fix $`0<\eta<1`$. There are positive constants $`C_\eta,c_\eta`$ such that for all sufficiently small $H>0$ the following holds. Take **any** integer $K$ with $`C_\eta d/Z\le K\le d`$, and put $y=KZ/d$. Choose sets of positive integers $I$ and $\mathcal D$ with

~~~math
 \sum_{k\in I} k\le d^{1-\eta},\qquad
 \sum_{b\in\mathcal D}\frac{1+\ln b}{b}\le c_\eta,\qquad
 |\mathcal D|\le c_\eta Z^4\ln y.
~~~

Delete $I$ and every multiple of each $b\in\mathcal D$. For the surviving set $`J_*`$,

~~~math
 \boxed{\displaystyle
   S_{J_*}(K)\gg_\eta S(K)\gg dZ\ln y.}                              \tag{1}
~~~

The deletions can depend on the coefficients. For example, $I$ may consist of all frequencies up to $d^{1/2-\eta/2}$, or as many as $\lfloor d^{1-\eta-a}\rfloor$ selected frequencies up to $d^a$ for $`0<a<1-\eta`$. There is no restriction on the sum of the multiples removed in the second deletion.

More precisely, put

~~~math
  T(I)=\{l\notin I:\ k\mid l,\ l/k\ge d^{\eta/16}
                              \text{ for some } k\in I\}.
~~~

Fix $\epsilon>0$. For all sufficiently small $H$ depending on $\eta,\epsilon$ we have

~~~math
  \boxed{\displaystyle
     S_I(K)\ll_\eta S_{T(I)}(K)+\epsilon S(K)
                                  +O_{\eta,\epsilon}(d^2/K).}         \tag{2}
~~~

Here the constant multiplying the first two terms is independent of $\epsilon$. Thus appreciable energy on a set of indices with small sum requires energy on **large multiples of those very indices**, provided the last two errors are small enough. The quotient can even be [required to be squarefree with all prime factors large](#restricting-the-quotients). The proof first works with Abel weights. The return to partial sums uses only positivity and a bound for the energy on a translated interval.

For [ordinary subset sums at a prime](../2026-12-21/a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#transfer-to-the-original-prime-and-to-fixed-powers), any sequence with log support per bit $g\to0$ and order at least the bit length provides such polynomials with $`0<H\le g`$, by taking the product within a class of torsion quotients in the lift. At $`K=\lceil C_\eta d/Z\rceil`$ the surviving sum divided by $d$ must therefore be at least a constant times $g^{-1/3}$. A uniform upper bound $o(dZ)$ after even one allowed choice of deletions at that cutoff would suffice for positive exponential growth. This upper bound is open.

## Partial sums and Abel weights

We record two bounds. First,

~~~math
             S(K)\gg dZ\ln y\qquad(C\le y\le Z)                      \tag{3}
~~~

for an absolute $C$. In the [short cutoff proof of (6)](../2026-12-21/an-abel-sum-and-a-cutoff-below-the-degree.md#a-shorter-range-without-the-discriminant-hypothesis), keep $m=\lfloor c dH^{-4/3}\ln(1/H)\rfloor$ with the same small constant. Take $k=\lceil d\sqrt y\rceil$ in the [finite test (2)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test). Its hypotheses hold for $C$ large. This gives

~~~math
     dZ\ln Z\ll E_P(m)\ll
       \frac{\ln Z}{\ln y}\left(S(K)+d+\frac{dZ}{\sqrt y}\right).
~~~

Absorb the last two costs to obtain (3).

Second, for integers $U\ge2$, $V\ge U$,

~~~math
     S(V)\ll (1+\ln(V/U))(S(U)+d^2/U).                              \tag{4}
~~~

Indeed the sequence $`a_j=|s_j|^2`$ extended evenly with $`a_0=d^2`$ is the Fourier sequence of a positive measure. Take the convolution of the sum of the folded Poisson probabilities with its reflection. Thus for any integer $h$,

~~~math
 \sum_{|r|\le U}(1-|r|/(U+1))a_{r+h}
       \le\sum_{|r|\le U}(1-|r|/(U+1))a_r\le d^2+2US(U)
~~~

by the nonnegative Fejér kernel. This bounds the sum of $`a_j`$ on any block of length $U$ up to an absolute factor. Summing the blocks with the reciprocal weights gives (4).

Fix $B\ge2$ and write $\lambda=B/K$. Let $\nu$ be the sum of the Poisson probabilities at the folded roots contracted by $e^{-\lambda}$. Put

~~~math
          z_l=e^{-\lambda l}s_l/\sqrt l,\qquad A=\|z\|_2^2 .
~~~

The same blocks with $U=K$ give

~~~math
          A\ll S(K)+d^2/K,\qquad
          \|z_{>K}\|_2^2\ll e^{-2B}(S(K)+d^2/K).                     \tag{5}
~~~

## Testing a selected family of cyclotomic orders

Use the matrix $`U_{ql}=c_q(l)/\sqrt{\phi(q)l}`$ of [the square root estimate](removing-frequencies-up-to-the-square-root-of-the-degree.md#a-left-inverse-for-a-matrix-of-ramanujan-sums), with $`c_q`$ the Ramanujan sum. In this section $U$ denotes the matrix. Take $N=d^6$, $D=\ln d$. For any row set $\mathcal Q\subseteq[1,d]$ with $`\sum_{q\in\mathcal Q}\phi(q)\le d`$ and any fixed $\delta>0$ we have

~~~math
       \|(U z_{\le N})_{\mathcal Q}\|_2^2
                  \le \delta D A+O_{\delta,B}(D d^2/K).             \tag{6}
~~~

We give the proof to keep the error uniform as $K$ decreases. The matrix uses just the specified columns when applied to a truncated vector.

Write $\mathcal B$ for pairing with the kernel $`-\ln|1-e^{2\pi i x}|`$, and $`\nu_p`$ for the pushforward by multiplication by $p$ on the circle. Put $H'=H+d\lambda$. We have

~~~math
 \begin{aligned}
        \mathcal B(\nu_p,\nu_r)&\le (p+r)d H' &&(p\ne r),
        \\ \mathcal B(\nu_p,\nu_p)&\le A+2pd H',
        \\ \mathcal B(\nu,C_q)&\le \phi(q)H'.
 \end{aligned}                                                       \tag{7}
~~~

Here $`C_q`$ is the sum of point masses at primitive roots of order $q$. For the first and third inequalities use the [folded resultant estimate](../2026-12-18/using-powers-and-rotations-together-at-the-capped-density.md#one-inequality-for-the-two-indices) before contraction. The additional cost is bounded by $a/2$ per pair when its product of radii is multiplied by $e^{-a}$, by $`|1-e^{-a}z|^2\ge e^{-a}|1-z|^2`$ for $`|z|\le1`$. For the second inequality sum the pairings of $\nu$ with its $p$ rotations by multiples of $1/p$. The identity rotation gives $A$. The product of all differences for the other rotations is a nonzero algebraic integer invariant under Galois, by the assumption on conjugate quotients. The same folded bound for these rotations gives the stated estimate.

Take $`C=\sum_{q\in\mathcal Q}u_q C_q`$ with $`u_q\ge0`$ and $`\sum\phi(q)u_q^2=1`$. Its mass is at most $\sqrt d$. Extend the coefficients by zero. For any fixed prime $p$ put $`C'_p=\sum_q u_{pq} C_q`$. The weighted coefficient norm is at most $1/\sqrt{p-1}$, and its mass is at most $\sqrt d$. The full pullback of $`C+C'_p`$ by $p$ contains $C$, with the remaining measure a nonnegative combination of the $`C_q`$ of mass at most $2p\sqrt d$. For each order prime to $p$ the required atoms already come from that order in $C$, and for a multiple of $p$ use the order divided by $p$ in $`C'_p`$. Thus

~~~math
   \sqrt d H'\ge \mathcal B(\nu,C)\ge
       \mathcal B(\nu_p,C)+\mathcal B(\nu_p,C'_p)-2p\sqrt d H'.
~~~

For a fixed large $R$ average this over $m$ primes in $[R,4R]$, taking $R$ so that $m$ is arbitrarily large. By (7) the energy of the average of the $`\nu_p`$ is at most $A/m+8RdH'$. Pairing against $C$ costs at most an absolute constant times $\sqrt D$ times the square root of this energy, plus $O(d^{-1})$. Indeed apply the [upper operator bound (6)](../2026-12-19/iteration-of-the-angular-prime-averages.md#a-cyclotomic-measurement-and-its-operator-bound) through $N$. The omitted Fourier tails are negligible by exponential decay since $\lambda\ge1/d$. For $`C'_p`$ use the same argument at each $p$ with the smaller coefficient norm. Hence

~~~math
  |\mathcal B(\nu,C)|^2
    \ll (1/m+1/R)D A+R D d H'+R^2 d(H')^2+d^{-2}.
~~~

Take $R$ large in terms of $\delta$. Here $H'\ll B d/K$ and $d/K\ll Z\ll D$ by the [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights). Thus the last three costs are $`O_{\delta,B}(D d^2/K)`$. Splitting signed coefficients into the two signs and taking the supremum proves (6), since $\mathcal B(\nu,C)$ pairs $`(\sqrt{\phi(q)}u_q)_q`$ with $Uz$.

## Recovering selected coefficients

Write $\rho=\eta/16$. Split $I$ at the powers $d^{a}$ with $a$ a nonnegative integer multiple of $\rho$. Each block $`I_a`$ has $`d^a\le k<d^{a+\rho}`$. Only $a\le1-\eta$ occur. Use $Q=\lfloor d^{a+3\rho}\rfloor$ and the matrix $`B_0`$ constructed in [the left inverse proof](removing-frequencies-up-to-the-square-root-of-the-degree.md#a-left-inverse-for-a-matrix-of-ramanujan-sums), with $\theta=\rho$ and only columns $`k\in I_a`$. It has norm $`O_\eta(1/\sqrt D)`$ and entries

~~~math
 (B_0)_{qk}=\sqrt{\phi(q)/k}\sum_{r\ge1,\ q\mid kr}
            \frac{\mu_{\rm ar}(r)}r\, w(\ln(kr)/\ln Q),
~~~

where $`\mu_{\rm ar}`$ denotes Möbius, $w=1$ on $[0,1-\rho]$ and $w$ vanishes above one. Its set $\mathcal Q$ of nonzero rows satisfies

~~~math
       \sum_{q\in\mathcal Q}\phi(q)
          \le \sum_{k\in I_a}\sum_{r\le d^{3\rho}}\sum_{q\mid kr}\phi(q)
          \ll d^{1-\eta+6\rho}\le d .
~~~

Thus (6) controls $`B_0^{\mathsf T}Uz_{\le N}`$. The product matrix has norm $`O_\eta(1)`$ by the upper operator bound. Its $(k,l)$ entry is

~~~math
        \sqrt{k/l}\sum_{kr\mid l}\mu_{\rm ar}(r)\,
                                          w(\ln(kr)/\ln Q).
~~~

This is the identity entry for $l\le Q^{1-\rho}$. Any other nonzero entry has $k\mid l$ and $l/k\ge d^\rho$, since $Q^{1-\rho}\ge d^{a+2\rho}$ for large $d$. Consequently

~~~math
  \|z_{I_a}\|_2^2\ll_\eta
    \delta A+O_{\delta,B}(d^2/K)
       +\|z_{T(I)}\|_2^2+\sum_{a'>a}\|z_{I_{a'}}\|_2^2 .
~~~

Descend through the bounded number of blocks. It follows that

~~~math
   \|z_I\|_2^2\ll_\eta
       \delta A+O_{\delta,B}(d^2/K)+\|z_{T(I)}\|_2^2 .
~~~

Now $`S_I(K)\le e^2\|z_I\|_2^2`$ since $`\max(I\cup\{0\})\le d^{1-\eta}\le K/B`$ for all sufficiently large $d$ by $Z\ll\ln d$. Use (5) and take $\delta=\epsilon$, $B=\max(2,\ln(1/\epsilon))$ for $`0<\epsilon<1`$. This proves (2), with $B$ increasing at most logarithmically in $1/\epsilon$.

### Restricting the quotients

We can impose three extra conditions on $m=l/k$ in $T(I)$ in (2). For some fixed $\tau>0$ depending on $\eta,\epsilon$ we may require

~~~math
        m\text{ squarefree},\qquad (m,k)=1,\qquad
                         p\mid m\ \Longrightarrow\ p>d^\tau
                         \quad(p\text{ prime}).                     \tag{8}
~~~

In particular on the right of (2) at most $1/\tau$ new primes are needed, and every exponent at primes through $d^\tau$ stays unchanged. These restrictions apply to the same choice of $k$ witnessing membership in $T(I)$.

To prove this, keep the blocks and bound the norm of the entries of $`B_0^{\mathsf T}U`$ with $k\mid l$ failing (8). Write $`J_0=\ln Q`$, $`s=(1-it)/J_0`$, $`T=1+|t|`$. By [Fourier inversion for the smooth cutoff](removing-frequencies-up-to-the-square-root-of-the-degree.md#smooth-cutoff-and-euler-factors), each entry with $l=km$ is the integral against $`\widehat f(t)\,dt/(2\pi)`$ of

~~~math
         k^{-s}m^{-1/2}\prod_{p\mid m}(1-p^{-s}),
         \qquad |\widehat f(t)|\ll_\eta \exp(-c_\eta |t|^{2/3}).
~~~

This follows by summing over the divisors $r\mid m$ in the product formula above. In absolute value use $`m^{-1/2}\prod_{p\mid m}\epsilon_p`$, with $`\epsilon_p=\min(2,T\ln p/J_0)`$.

As in the [Schur estimate for the inverse](removing-frequencies-up-to-the-square-root-of-the-degree.md#bounding-the-inverse), use weights

~~~math
         b_n=\prod_{p>2R}(R/\sqrt p)^{v_p(n)},\qquad R=2\sqrt T .
~~~

The weighted row and column sums, without restriction (8), are bounded by $`\exp(O_\eta(\sqrt T\ln(2T)))`$. Indeed the row ratios are $`b_{km}/b_k`$ and the column ratios are their reciprocals. Small primes through $2R$ cost $\exp(O(\sqrt R))$. For larger primes the row factor is at most $`1+\epsilon_p R/(p-R)`$ and $`\sum_{p\le d^6}\epsilon_p/p\ll_\eta\ln(2T)`$ by the same dyadic estimate. The column factor at $p\mid l$ is at most $`1+\epsilon_p/(R-1)`$ and $`\sum_{p\mid l}\epsilon_p\le6T\ln d/J_0\ll_\eta T`$.

For fixed $T$ the weighted row sum over failing entries has an extra factor $`O_\eta(T^{3/2}\tau)+o(1)`$, uniformly in $k$. To see this, require one of the following events in the product bound and add their costs.

* At least one prime $p\le d^\tau$ occurs in $m$. For $p>2R$ the sum of the nonconstant local factors is at most $`2RT\sum_{p\le d^\tau}(\ln p)/(pJ_0)\ll_\eta RT\tau`$. At the finitely many smaller primes it tends to zero.
* Some $p>d^\tau$ divides $m$ twice. This costs $`O(\sum_{p>d^\tau}R^2/p^2)=o(1)`$.
* A prime $p>d^\tau$ divides both $k$ and $m$. This costs $O(Rd^{-\tau}\ln d)=o(1)$.

Keep the unrestricted column estimate. The Schur test and integration give an operator norm of at most $`O_\eta(\sqrt\tau)+o(1)`$, by dominated convergence using the unrestricted bound and the decay of $\widehat f$. The extra squared error in each block is $`O_\eta(\tau) A+o(A)`$. Choose $\tau$ sufficiently small in terms of $\epsilon,\eta$. In the descent keep the full costs on higher blocks of $I$ and impose (8) only on entries going outside $I$. This proves the asserted refinement.

## Removing whole progressions as well

First take $\epsilon$ sufficiently small in (2) and then take $`C_\eta`$ sufficiently large. By (3) the errors together are less than $S(K)/2$ since $d^2/K=dZ/y$. As $T(I)$ is disjoint from $I$, this gives $`S_{I^c}(K)\gg_\eta S(K)`$.

For any integer $b\ge2$ use the second inequality of (7) with $p=b$ at contraction parameter $\lambda=1/(bK)$. The proof sums over all nonidentity rotations, so primality is unnecessary. Its left side is $`b\sum_{b\mid j}e^{-2j/(bK)}|s_j|^2/j`$. Using (5) at cutoff $bK$ with parameter one, then (4), gives

~~~math
  S_{b\mathbb N}(K)
      \ll \frac{S(bK)+d^2/(bK)}b+dH+\frac{d^2}{bK}
      \ll \frac{1+\ln b}{b}S(K)+dH .
~~~

The proof of (5) works for any cutoff at least two. Sum over $\mathcal D$ and use $H=Z^{-3}$ and (3). Choosing $`c_\eta`$ small enough leaves a positive fraction after both deletions. This proves (1).
