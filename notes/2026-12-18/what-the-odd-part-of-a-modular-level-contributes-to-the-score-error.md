# What the odd part of a modular level contributes to the score error

Let $q=e^{2\pi iz}$, $E(z)=\sum_{n\ge1,\ n\text{ odd}}\sigma_1(n)q^n$ and $A(z)=\sum_{j\ge0}a_j E(2^jz)$, with $2^{-j}a_j\to b$. Write $d_N(A)$ for the distance to holomorphic weight-two forms of trivial character on $\Gamma_0(N)$ in the norm $`\|A\|_*=\sup_{x\in\mathbb R,\,y>0}y^2|A(x+iy)|`$. Put $\psi(Q)=Q\prod_{p\mid Q}(1+1/p)$, including $\psi(1)=1$. For $N=2^kQ$ with $k\ge1$ and $Q$ odd, let $\eta_k=\sup_{j\ge k-1}|2^{-j}a_j-b|$.

**Theorem.** At every even level one has

~~~math
 N d_N(A)\ \ge
 \ \frac{\psi(Q)}{16(3\psi(Q)-2Q)}\bigl(|b|-3\eta_k\bigr)_+.
 \tag{1}
~~~

Here $u_+=\max(u,0)$. The factor is at least $1/48$. It tends to the sharp dyadic constant $1/16$ whenever $\psi(Q)/Q\to1$, for example when $Q$ is a power of a prime tending to infinity. The bound allows arbitrarily fast growth of $Q$ compared with $2^k$. Its error in the *scaled* distance is $O(\eta_k)$ independently of $Q$.

For $L=\sum_{j\ge0}2^j E(2^jz)=(E_2(2z)-E_2(z))/24$ the bounds specialize to

~~~math
 \frac{\psi(Q)}{16(3\psi(Q)-2Q)}
 \ \le\ N d_N(L)\ \le\ \frac1{16}.                                  \tag{2}
~~~

In particular $N d_N(L)\to1/16$ along every sequence with $\psi(Q)/Q\to1$, even when $k$ stays fixed. For each fixed $Q$, $N d_N(L)$ is *exactly constant* as $k$ varies. These results extend the exact best-error calculation at dyadic levels. [Dyadic norm and approximants](../2026-12-16/a-quasimodular-limit-for-the-actual-dyadic-scores.md#the-exact-best-approximant-and-the-change-of-exponent)

## Exact reduction to level twice the odd part

Set $s=2^{k-1}$ and $B(z)=s^{-1}\sum_{j\ge0}a_{k-1+j}E(2^jz)$. Then

~~~math
 d_N(A)=s^{-1}d_{2Q}(B).                                                \tag{3}
~~~

Indeed the terms through $j=k-2$ form a modular form at level $N$, with the empty sum allowed. Subtract them and average the translates $z+t/s$ for $0\le t<s$. This contracts the norm and fixes the remaining series $s B(sz)$. On a modular form $f$ of level $N$ the average is $(U_2^{k-1}f)(sz)$, where $U_2$ selects the even-indexed coefficients including the constant. For even $m$, $U_2$ sends weight-two forms on $\Gamma_0(2m)$ to forms on $\Gamma_0(m)$, including holomorphy at the cusps. Here every level reduction has even target, so $U_2^{k-1}f$ has level $2Q$. Conversely every level-$`2Q`$ form $g$ gives a level-$`N`$ form $g(sz)$. Since $`\|g(s\cdot)\|_*=s^{-2}\|g\|_*`$, these two directions prove (3). With $a_j=2^j$ one has $B=L$, proving the constancy in $k$. [Level lowering and norm under dilation](../2026-12-16/a-quasimodular-limit-for-the-actual-dyadic-scores.md#the-exact-best-approximant-and-the-change-of-exponent)

## Summing the residues at level $2Q$

Use $m=2Q$. Represent the cusps by $u/d$ with $d\mid m$. Their number at each denominator is $n_d=\varphi(\gcd(d,m/d))$, and their common width is $w_d=m/\gcd(m,d^2)$. Denominator $m$ represents infinity. For each representative put

~~~math
 C(u/d;G)=-d^2\lim_{y\downarrow0}y^2G(u/d+iy).
~~~

For a modular form this is its constant term after applying a matrix in $\mathrm{SL}_2(\mathbb Z)$ taking infinity to $u/d$. A form $f$ at finite distance from $B$ has zero constant at infinity. The differential $`f(z)\,dz`$ has residue $w_d C(u/d;f)/(2\pi i)$ at each cusp and is holomorphic elsewhere. Summing residues gives $\sum_{d<m}\sum_u w_d C(u/d;f)=0$, with the sum over representatives. Consequently

~~~math
 d_m(B)\ \ge
 \ \frac{\left|\sum_{d\lt m}\sum_u w_d C(u/d;B)\right|}
      {\sum_{d\lt m}n_dw_d d^2}.
 \tag{4}
~~~

Indeed the error of each radial coefficient is at most $`d^2\|B-f\|_*`$. As $w_dd^2=m w_{m/d}$ and $n_{m/d}=n_d$, the denominator is $m(\psi(m)-m)$ by the cusp-width sum. [Cusp representatives and widths, Saha](https://webspace.maths.qmul.ac.uk/abhishek.saha/research/nottingham-2022-talk.pdf#page=3) · [Weight-two forms and differentials, Stein](https://wstein.org/books/modform/modform/weight_two.html)

For $E_2(tz)$, the constant $C(u/d;E_2(t\cdot))$ equals $\gcd(t,d)^2/t^2$. In fact the transformed reduced cusp of $tu/d$ gives this leading term, and the weight-two anomaly has only a simple pole. Thus for $E=(-E_2(z)+3E_2(2z)-2E_2(4z))/24$ and each of its dyadic dilations this constant depends only on $v_2(d)$. The same holds for $B$ by termwise passage to the cusp limit for any fixed $d$, using $`\|E(2^j\cdot)\|_*=4^{-j}/64`$. Denote the common constants for odd $d$ by $C_0$ and for even $d\mid2Q$ by $C_1$. For $L$ they are $-1/32$ and zero, respectively. The coefficients of $B-bL$ at the dilated odd-divisor series are bounded in magnitude by $2^j\eta_k$, so $`\|B-bL\|_*\le\eta_k/32`$. Evaluating at denominators one and two therefore gives

~~~math
 |C_0+b/32|\le\eta_k/32,\qquad |C_1|\le4\eta_k/32.
~~~

Here the common norm is attained at the zero cusp. [Radial coefficients and theta normalization](../2026-12-16/a-quasimodular-limit-for-the-actual-dyadic-scores.md#a-cusp-bound-that-would-exclude-the-first-drop)

For odd denominators the sum of the widths with multiplicities is $2\psi(Q)$, since adjoining the factor two doubles $w_d$ and leaves $n_d$ unchanged. For even denominators the sum is $\psi(Q)$, of which one is the width at infinity. Thus the numerator in (4) is $|2\psi(Q) C_0+(\psi(Q)-1)C_1|$. It is at least $\psi(Q)(|b|-3\eta_k)_+/16$. As $\psi(2Q)=3\psi(Q)$ and $N d_N(A)=2Q d_{2Q}(B)$, this proves (1).

For (2), the remaining upper bound follows by using $L(z)-(N/2)L(Nz/2)$ as the approximant. This is a holomorphic weight-two form on $\Gamma_0(N)$. In its expression as a linear combination $\sum_{t\mid N}c_t E_2(tz)$ the anomalous factor $\sum c_t/t$ vanishes. The remainder has norm $`2\|L\|_*/N=1/(16N)`$ since the positive terms of $L$ approach their individual norms simultaneously on the positive imaginary axis. [Weight-two Eisenstein combinations, Diamond and Im](https://wstein.org/msri06/stein/Diamond-Im-Modular_forms_and_modular_curves.pdf#page=9)

## The first drop and a positive gap

For every nontorsion algebraic unit take its monic minimal polynomial $P$. Let $G_m$ minimize $`2^{\deg P}\|P^{[m]}\|_1`$, where the powered polynomial retains the multiplicities of the powered roots and the norm sums the absolute coefficients. Put $g_j=\ln G_{64\cdot2^j}$, $h=\inf_P\ln M(P)$, $F=\sum g_jE(2^jz)$, and $R_c=F-64cL$ for a real trial value $c$. Then $g_j/2^j\to64h$. Moreover along any sequence of levels where $d_N(R_c)\to0$ one necessarily has $v_2(N)\to\infty$. This uses the arithmetic obstruction to an eventually affine sequence of log scores and holds for all $c$. [Score limit](../2026-12-16/a-quasimodular-limit-for-the-actual-dyadic-scores.md) · [Bounded powers of two in the level](which-dyadic-score-series-can-be-approximated-at-levels-with-bounded-power-of-two.md)

Hence over all integer levels one obtains

~~~math
 \liminf_{N\to\infty}N d_N(R_c)\ \ge\ \frac43 |h-c|.
~~~

Indeed any subsequence with bounded scaled distance has $v_2(N)\to\infty$, so (1) applies with $b=64(h-c)$ and $\eta_k\to0$. Restrict instead to levels whose odd parts satisfy $\psi(Q)/Q\to1$. Then the lower bound is $4|h-c|$, sharp on dyadic levels. Thus an independently proved bound $N d_N(R_c)\le K<4c$ along any unbounded sequence of such levels with $c>0$ would give $h\ge c-K/4>0$. At the degree-ten benchmark $c=\ln\tau$, where $\tau$ is its Mahler measure, $N d_N(R_c)\to0$ on such a sequence would exclude a first drop. The estimate above gives the required direction of approximation and tolerance. A matching upper estimate for the actual scores on the open branch is unknown.
