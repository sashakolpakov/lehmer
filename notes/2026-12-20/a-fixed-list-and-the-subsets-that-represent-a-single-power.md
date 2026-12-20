# A fixed list and the subsets that represent a single power

The experiment below uses one length and uniform sampling. It has no fitted weights. Failure of uniform exponential growth would force a typical list to represent a positive fraction of all the powers almost exactly as often as it represents zero. On almost every remaining power the count would be negligible on the same scale. The same division of the positions predicts counts for sums and differences.

## Integer counts on a single list

Let $p$ be an odd $n$-bit prime, $x$ of multiplicative order at least $n$ and

~~~math
            g_i=(x^i,1)\in\mathbb F_p\times\mathbb Z,\qquad 0\le i\lt n.
~~~

Write $D_h$ for the probability that two uniformly sampled disjoint $h$-sets of positions have equal sums of their powers. Use the first [disjoint crossing](the-length-variance-at-a-prescribed-mean-on-the-prime-cycle.md#the-finite-test)

~~~math
            q=\min\{1\le h\le n/2:(2h)^{2h}D_h\ge (2h)!\}.
~~~

Assume it exists. Fix $1<\lambda\le2$ and put $k=2\lfloor\lambda q\rfloor$. Choose a triple $(w,\sigma,\tau)$ uniformly among all ordered lists of $k$ positions with **repetitions allowed**, equipped with two signings in $`\{-1,1\}^k`$ satisfying

~~~math
          \sum_s\sigma_s g_{w_s}=\sum_s\tau_s g_{w_s}=0 .
~~~

Write $v_s=\sigma_s g_{w_s}$. Count subsets of the slots, including the empty subset, by

~~~math
   A(u)=\#\{J\subseteq[1,k]:\sum_{s\in J}v_s=u\},\qquad
                B=A(0),\qquad A_i=A(g_i).
~~~

The last coordinate requires equally many positive and negative slots for $B$ and one more positive slot for $A_i$. In particular $B\ge1$.

**Theorem.** If the number of ordinary binary sums of the $n$ powers has no uniform positive exponential lower bound, there are inputs with $q\to\infty$, $q/n\to0$ on which the following holds. For each fixed $0<\epsilon<1/2$, with probability tending to one,

~~~math
 \boxed{\begin{aligned}
   \lambda-1-\epsilon
    &\le\frac1n\#\{i: |A_i-B|\le\epsilon B\}
            \le\lambda/2+\epsilon ,
   \\ &\frac1n\#\{i:\min(A_i,|A_i-B|)>\epsilon B\}\le\epsilon .
 \end{aligned}}                                                      \tag{1}
~~~

For example take $\lambda=3/2$ and $\epsilon=1/100$. It would suffice to prove that the probability of violating (1) is bounded below by a positive constant for all sufficiently large eligible inputs with $q$ large and $q/n$ small. It would even suffice to bound the expected fraction in the first line by $0.49$ on those inputs, by applying the theorem at a smaller tolerance. These bounds remain open.

There is a simultaneous prediction using only the single-power counts. Let $b_i={\bf1}_{2A_i>B}$. For fixed $m\ge1$ and fixed nonzero integers $r_1,\ldots,r_m$, take independent uniform positions $i_1,\ldots,i_m$, independent of the triple. Then

~~~math
 \boxed{\displaystyle
    \mathbb E\left|\frac{A(\sum_{a=1}^m r_a g_{i_a})}{B}
                     -\prod_{a=1}^m b_{i_a}\right|\longrightarrow0.}   \tag{2}
~~~

Thus any fixed finite box of integer coefficients can be tested simultaneously, dropping indices with coefficient zero. At $\lambda=2$ all the ratios in (2) converge to one in mean square.

## Extracting a single coefficient

Write $T_w(u)$ for the number of signings of $w$ reaching $u$, and $T_w=T_w(0)$. Keeping the signs of $\sigma$ on $J$ and reversing them elsewhere gives total $2\sum_{s\in J}v_s$. Doubling is injective, so

~~~math
              B=T_w,\qquad A(u)=T_w(2u),\qquad
              \Pr(w)=T_w^2/\sum_{w'}T_{w'}^2 .
~~~

In particular the counts are independent of which successful signing was used. For two signings change the two totals to their half-sum and half-difference. Each slot now contributes one signed vector to one of the two coordinates, with four choices. Both new totals have integral last coordinate because the original lengths agree.

Use independent uniform pairs $(\xi_j,\phi_j)$ modulo $p$ and $2\pi$ respectively, for $j=1,2$. Write

~~~math
  y_{ji}=2\pi\xi_j x^i/p+\phi_j,\quad c_{ji}=\cos y_{ji},\quad
     C_j=\sum_i c_{ji},\quad F=C_1+C_2,\quad
     Z_k=\mathbb E_{\rm Haar}(F/(2n))^k.
~~~

By orthogonality $\sum_w T_w^2=(4n)^k Z_k$. Give the two pairs joint density $(F/(2n))^k/Z_k$ against Haar measure. When $F<0$ add $\pi$ to both angles. Write $\nu$ for the resulting law on $F>0$, with twice the original density there. This leaves unchanged all the insertions used below.

Use [long reductions](recovering-the-end-gaps-at-a-moving-integer-crossing.md#varying-the-width) of units of degree $d$ and log Mahler measure $H\to0$ forced by failure of growth. The width $n$ may be taken arbitrarily large after fixing each unit. In particular all binary equalities lift, $M=nH\to\infty$, $d\ln(6n)=o(M)$, $d/H=o(n^{2/3})$, $2q\sim M$ and $k/M\to\lambda$.

We have

~~~math
 \begin{aligned}
   \ln Z_k &= k\ln(k/(2M))-k+o(M),
     \\ F/n &\longrightarrow\lambda\quad\text{in }\nu\text{-probability},
     \qquad \frac{d\nu}{d{\rm Haar}}\le\exp(HF+o(M)).
 \end{aligned}                                                       \tag{3}
~~~

Indeed the [critical exponential estimate (4)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-bound-for-the-exponential-moment-and-a-matching-count) gives $\mathbb E_{\rm Haar} e^{HF}\le e^{o(M)}$. On $F>0$ take the tangent to $k\ln(F/(2n))$ at $F=k/H$, then use symmetry. For the lower bound require each $C_j/n\ge u$ with $0<u<\lambda/2$. Each event costs at most $uM+o(M)$ in negative log probability at the leading scale, by the [real-part tail (2)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-statement-independent-of-minimization). One can first impose a slightly higher real part at angle zero, restrict the angle to a fixed small interval, then decrease the higher threshold to $u$. This gives a lower limit of at least $\lambda\ln u-2u$ for $(\ln Z_k)/M$. Let $u$ increase to $\lambda/2$, including when $\lambda=2$. The tangent loses a fixed positive multiple of $M$ away from any fixed neighborhood of $F/n=\lambda$. This proves the concentration and the normalized density bound. No assumption on smoothness of consecutive coefficients enters this step.

## Two sets of aligned phases

Integrating out either partner in (3) bounds the other marginal density by $\exp(HC_j+o(M))$. Apply the [alignment proof (5)–(6)](equal-mean-returns-and-two-local-visit-counts.md#a-common-set-of-nearly-aligned-positions) to each marginal. That proof only uses the density upper bound and lifting, since the denominator for sampling with odds $H(1+c_{ji})$ cancels the whole varying term $HC_j$. On a further subsequence there are random sets $E_j$, each chosen using its own pair from a deterministic list of size $\exp(o(M))$, with

~~~math
       |E_j|-C_j=o_{\Pr}(n),\qquad
           \sum_{i\in E_j}(1-c_{ji})=o_{\Pr}(n).
                                                                        \tag{4}
~~~

Put $`I_{ji}={\bf1}_{i\in E_j}`$ and $J_i=I_{1i}+I_{2i}$. There is a common deterministic set $D\subseteq[1,\lfloor n^{2/3}\rfloor]$ of offsets with

~~~math
     b=H|D|\to\infty,\qquad
     \sup_{h\in D}\mathbb E_\nu\sum_{j=1}^2
               |E_j\triangle(E_j+h)|=o(n).
~~~

Indeed in the [offset construction (7)](equal-mean-returns-and-two-local-visit-counts.md#from-aligned-sites-to-counts) use the sum of the two expected discrepancies under the same distribution of projection coefficients. Its average is still $o(n)$, and the selection and addition of offsets work unchanged. Take translates modulo $n$.

For a uniform independent position $i$ write

~~~math
            G_i=\frac1{|D|}\sum_{s\in i+D}(c_{1s}+c_{2s}).
~~~

Then $\mathbb E_{\nu,i}|G_i-J_i|=o(1)$. Indeed on $E_j$ the corresponding average is close to one by (4) and the discrepancy estimate. Off $E_j$ use the [square expansion](equal-mean-returns-and-two-local-visit-counts.md#keeping-the-mean-bounded) for that marginal. Its diagonal costs at most $1/|D|$. For distinct offsets $h,h'$ the two multipliers $x^h\pm x^{h'}$ are nonzero because $2|h-h'|<n$. On $E_j$ the shifted phases are aligned on average. A large sum off it for either multiplier would violate the critical estimate, as explained next. Wraparound affects $o(n)$ terms uniformly.

We need cancellation even with coefficients chosen by the other copy. For any fixed nonzero integer $r$ and complex $|a_i|\le1$ chosen using the partner and a proposed member of the list for $E_j$,

~~~math
         \frac1n\sum_{i\notin E_j} a_i e^{\mathrm i r y_{ji}}
                              \longrightarrow0\quad\text{in }L^1(\nu).
                                                                        \tag{5}
~~~

To see this, restrict (4) to errors bounded by a sufficiently slowly decreasing multiple of $n$. Fix the partner, the angle $\phi_j$ and a proposed set $E$. On $E$ the real part of the sum with coefficient one is $|E|-o(n)$, since $1-\cos(ry)\le r^2(1-\cos y)$. If the outside sum has modulus at least $\delta n$, rotate its coefficients by one of four quarter turns so the combined real part is at least $|E|+\delta n/2$. The critical estimate with multiplier $r\bmod p$ bounds the Haar probability in $\xi_j$ by $4\exp(-H|E|-\delta M/2+o(M))$. On the event in question the density in (3) is at most $\exp(H|E|+HC_{3-j}+o(M))$. Integrate the partner using the critical estimate again and sum over the list. This proves (5) by boundedness. The same argument for the two shifted characters above uses their alignment on $E$ directly, with angle $0$ or $2\phi_j$ and the corresponding nonzero multiplier. The errors tend to zero uniformly for any one pair of distinct offsets.

In particular, inside averages over $i$ with any fixed weight $f(J_i)$, we can make the replacements

~~~math
    e^{\mathrm i r(y_{1i}+y_{2i})}\ \leadsto\ I_{1i}I_{2i},
                   \qquad e^{2\mathrm i r y_{1i}}\ \leadsto\ I_{1i} .     \tag{6}
~~~

The errors **after averaging** tend to zero in $L^1(\nu)$. On each inside set use (4) and Cauchy–Schwarz. Off the first set use (5) with the other exponential and weight $f(I_{2i})$, then off the second use it with the first indicator and weight $f(I_{1i})$. This also proves the second replacement with the corresponding weight. Products of such averages obey the same replacements because all factors are bounded.

## Marking visits without changing the length

Define the statistic on lists

~~~math
          X_i=\frac{\#\{s:w_s\in i+D\}}{b}.
~~~

Take the positions and coefficients from (2), write $u=\sum_a r_a g_{i_a}$, and denote averaging over the positions by $\mathbb E_{\boldsymbol i}$. For $\ell=0,1,2$ and a polynomial $f$ of $m$ variables set

~~~math
  \mathcal L_\ell(f)=
    \frac{\mathbb E_{\boldsymbol i}\sum_w
       T_w^{2-\ell}T_w(2u)^\ell f(X_{i_1},\ldots,X_{i_m})}
         {\sum_w T_w^2},
            \qquad 0^0=1.
~~~

The first two functionals integrate $f$ and $f A(u)/B$ under the experiment. The third integrates $f(A(u)/B)^2$ **plus** the contributions from lists with $T_w=0$, so gives an upper bound for nonnegative $f$.

With $K_{0i}=1$, $K_{1i}=I_{1i}I_{2i}$, $K_{2i}=I_{1i}$, we claim

~~~math
        \mathcal L_\ell(f)=
          \mathbb E_{\nu,\boldsymbol i}
             f(J_{i_1},\ldots,J_{i_m})\prod_{a=1}^m K_{\ell i_a}
                    +o(1).                                           \tag{7}
~~~

In the half-sum and half-difference coordinates the three target pairs are $(0,0),(u,u),(2u,0)$. The inserted characters can be taken to be

~~~math
    L_0=1,\quad
    L_1=\exp\left(\mathrm i\sum_a r_a(y_{1i_a}+y_{2i_a})\right),\quad
    L_2=\exp\left(2\mathrm i\sum_a r_a y_{1i_a}\right).
~~~

For a monomial $\prod_a X_{i_a}^{t_a}$ put $t=\sum_a t_a$. In expanding the visit counts, the terms in which all $t$ marked slots are distinct contribute exactly

~~~math
     \frac{(k)_t}{b^t}\mathbb E_{\nu,\boldsymbol i}
                 L_\ell \left(\frac{|D|}{F}\right)^t
                               \prod_a G_{i_a}^{t_a},                \tag{8}
~~~

where $(k)_t=k(k-1)\cdots(k-t+1)$. Indeed each marked slot replaces $F$ by the corresponding restricted sum. The simultaneous angle shift preserves the integrand. Terms where some slots coincide use a partition into $s<t$ blocks. For each block the restricted sum runs over the intersection of the indicated translates and has magnitude at most $2|D|$. Their total is $O_t(b^{-1})$ on $F\ge\gamma n$ for any fixed $\gamma>0$, since $k/(nH)$ stays bounded.

For all these terms the part $0<F<\gamma n$ is negligible. After cancellation with the density, the absolute bound for $s$ blocks is at most a constant depending on $t$ times

~~~math
        b^{s-t}\left(\frac{k}{nH}\right)^s
                    (\gamma/2)^{k-s}/Z_k .
~~~

Choose $\gamma$ small enough using (3). On the remaining region the scalar $`(k)_t/(HF)^t`$ in (8) is bounded and converges to one in probability. Replace each $G_{i_a}$ by $J_{i_a}$ in mean, then average the independent positions first. The monomial times the character factors into a product of averages to which (6) applies. This proves (7) by linearity, without any disjointness condition on the translates.

## Recovering a division of the positions from the counts

Round $X_i$ to a nearest element $U_i$ of $`\{0,1,2\}`$ and write $P_i={\bf1}_{U_i=2}$. By (7) with $\ell=0$ and $f(z)=z^2(z-1)^2(z-2)^2$, we have $\mathbb E|X_i-U_i|^2=o(1)$ for a uniform position, since $f$ dominates a positive constant times squared distance to the three points. On **every** list,

~~~math
              \frac1n\sum_i X_i=\frac{k}{nH}\to\lambda .
~~~

Hence $n^{-1}\sum_i U_i\to\lambda$ in probability. The fraction of twos is at least this rounded mean minus one and at most half this mean.

Now put $p_2(z)=z^2(z-1)^2/4$ and $f(z_1,\ldots,z_m)=\prod_a p_2(z_a)$. On the three-point set $p_2$ picks out two. With $R=A(u)/B$, (7) gives

~~~math
 \begin{aligned}
   0\le \mathbb E f(X)(R-1)^2
       &\le\mathcal L_2(f)-2\mathcal L_1(f)+\mathcal L_0(f)=o(1),
     \\ \mathbb E (1-f(X))^2 R
       &=\mathcal L_1((1-f)^2)=o(1).
 \end{aligned}                                                       \tag{9}
~~~

Indeed if $f(J)=1$ then both indicators equal one at every sampled position. If $f(J)=0$ then the product of the $K_{1i_a}$ vanishes. Here $X,J$ inside a function denote the sampled vectors. Since $f(X)-\prod_a P_{i_a}\to0$ in probability, (9) yields $R-\prod_a P_{i_a}\to0$ in probability. Also $\mathbb E R^2\le\mathcal L_2(1)\le1+o(1)$, so convergence holds in mean absolute value.

For a single power this proves that the proportion of positions with $|A_i/B-P_i|>\eta$ tends to zero in probability for every fixed $\eta>0$, by Markov's inequality. The bounds on the fraction of twos now give (1). Also $b_i$ and $P_i$ disagree with probability tending to zero at a uniform position, proving (2). At $\lambda=2$ the fraction of twos tends to one. Then $\mathbb E R\to1$ and the second moment bound gives the asserted mean square convergence.

The extra offsets and the value of $H$ appear only in the proof. Both (1) and (2) can be read directly from the integer counts on a single list.
