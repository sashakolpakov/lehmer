# A small difference set for a new reading of the powers

## A sparse moment or a power saving

Take nontorsion algebraic units $\alpha$ with log Mahler measure $H\to0$ and put $L=\ln(1/H)$. Use all contracting conjugates and the [normalized projection](counting-possible-replacements-of-one-sparse-digit-at-once.md#a-deterministic-bound-for-a-group-of-sites) $`v_i`$. Suppose

~~~math
    \ln\#\{i\ge0:|v_i|>\exp(-L^{0.98})\}
                     \le (\theta+o(1))L,\qquad 0\le\theta\le1.       \tag{1}
~~~

One can always take $\theta=1$ by the square sum. For $`0<b\le1`$ let $r$ and $n$ be integers with $\ln(nH/r)/L\to b$. For an arbitrary random $r$-subset $A$ of $[0,n)$ put

~~~math
        Z=\sum_{i\in A}\alpha^i,\quad
        \mathcal D=\ln\binom nr-\mathsf H(A),\qquad
        \sigma=\min\{b,1-\theta/(1+b)\}.
~~~

Write $`F_I(t)`$ for the Haar average of $`\exp(t\sum_{i\in I}\Re\chi(\alpha^i))`$ on the character group of the additive group of $\mathbb Z[\alpha]$.

**Theorem.** There are numbers $`0\le\beta_H\le\theta+o(1)`$, depending only on the units, such that

~~~math
       \mathsf H(A\mid Z)\le \sigma^{-1}\mathcal D+
                                 \beta_H rL+o(rL).                    \tag{2}
~~~

If $`\beta_H\ge c>0`$ on a subsequence, then on that subsequence, for every fixed $`0<\lambda<1`$ and $`0<\delta<c\min(1/2,1-\lambda)`$, eventually

~~~math
       \boxed{\displaystyle \ln F_I(\lambda H)\le |I|H^{1+\delta}}
                           \quad\text{for every finite }I\subset\mathbb Z .
                                                                         \tag{3}
~~~

In particular a fixed positive excess of $\sigma\mathsf H(A\mid Z)-\mathcal D$ on the $rL$ scale forces (3) for some fixed power. If $`\beta_H=o(1)`$, the class sizes $`c_y`$ of the $r$-subsets by sum satisfy

~~~math
              \ln\left(\binom nr^{-1}\sum_y c_y^{1+\sigma}\right)
                            =o(rL).                                  \tag{4}
~~~

Indeed the log on the left is $\sigma\mathsf H(A\mid Z)-\mathcal D$ for the law giving each subset weight proportional to $`c_y^\sigma`$. When $\theta\le1-b^2$ one has $\sigma=b$. The [single endpoint estimate](charging-one-endpoint-in-sparse-entropy-recovery.md#an-estimate-from-the-large-coefficients) applied directly with all differences gives the sufficient threshold $2\theta\le1-b^2$ in the absence of many near-one visits. Here the near-one test is on a different reading. We do not assume matching exponents at two thresholds.

## One scale and a common set of differences

Use the real vectors and contraction from [the projection identities (3)](counting-possible-replacements-of-one-sparse-digit-at-once.md#a-deterministic-bound-for-a-group-of-sites), writing $R$ for the contraction. Thus $`u_i=R^iu_0`$ with $`u_0`$ a unit vector, $`v_i=\langle u_i,u_0\rangle`$, and

~~~math
             \sum_{i\ge0}u_i u_i^*=(1-e^{-2H})^{-1}\mathrm{Id}.
~~~

The vectors $`u_i`$ are additive readings. On a larger Hilbert space use the isometry $T$ sending $`(x_0,x_1,\ldots)`$ to $`(Rx_0,(\mathrm{Id}-R^*R)^{1/2}x_0,x_1,\ldots)`$. Identify the original space with its first coordinate. The compression of $T^j$ is $R^j$ for $j\ge0$, and $`\langle T^i u_0,T^j u_0\rangle=v_{|i-j|}`$.

Set $`E(t)=\{i\ge0:|v_i|>e^{-t}\}`$ and $Q=\exp(\sqrt{\ln L})$. Choose $t$ with $`L^{0.95}\le t/Q<t\le L^{0.98}`$ such that, for $`M=|E(t)|`$,

~~~math
                    |E(t/Q)|\ge M\exp(-o(L)).
~~~

Indeed there are a growing number of disjoint successive steps of ratio $Q$ in this interval and the total log increase is $O(L)$. Put $`a_0=e^{-t/Q}`$ and $a=e^{-t/20}$.

For any unit vector $z$ in the original space, the list

~~~math
           J_z=\{i\ge0:|\langle u_i,z\rangle|>a a_0/2\}
                      \quad\text{satisfies}\quad
                       |J_z|\le M\exp(o(L)).                          \tag{5}
~~~

In fact, sign $`T^i u_0`$ on this set to make the inner products positive. The squared norm of their sum is at least $`(aa_0/2)^2 |J_z|^2`$. Pairs whose absolute difference lies outside $E(t)$ contribute at most $`e^{-t}|J_z|^2`$, and the other pairs number at most $`2M|J_z|`$. This proves (5).

Take a same-sign subset $X$ of $E(t/Q)$ of size at least $`|E(t/Q)|/2`$. The same argument with $`u_0`$ shows that at least $`(a_0^2/2)|X|^2`$ ordered pairs have absolute difference in $E(t)$. By Cauchy–Schwarz the additive energy of $X$ is at least $`a_0^4|X|^4/(8M)`$. Hence there is $S\subseteq X$ with

~~~math
      |S|\ge M\exp(-o(L)),\qquad
      |S-S|\le |S|\exp(o(L)),\qquad |2S-2S|\le |S|\exp(o(L)).         \tag{6}
~~~

Here we use [Reiher and Schoen, Theorem 1.2](https://arxiv.org/pdf/2308.10245#page=2) as in [the additive energy argument](a-uniform-rate-below-the-transition-by-additive-energy.md#the-fourth-moment-and-the-size-of-the-grid), and the [elementary iterated difference estimate](a-uniform-rate-below-the-transition-by-additive-energy.md#finding-a-piece-of-logarithmic-dimension).

## Smoothing on both sides

Put

~~~math
     w=\frac1{|S|}\sum_{s\in S}u_s,\qquad
     \mu=\|w\|\ge a_0,\qquad
     f_i=\langle R^i w,w\rangle/\mu^2\quad(i\ge0).
~~~

The lower bound follows by pairing with $`u_0`$. This gives an additive functional since $R^i w$ is the average of the $`u_{i+s}`$. It has $`f_0=1`$, $`|f_i|\le1`$ and by the triangle inequality and the projection identity,

~~~math
                   \sum_{i\ge0}f_i^2\le
                   \mu^{-2}(1-e^{-2H})^{-1}\ll H^{-1}\exp(o(L)).
~~~

Let $`E'=\{i\ge0:|f_i|>a\}`$. For each $i\in E'$ at least $`(aa_0/2)|S|`$ indices of $i+S$ belong to $`J_{w/\mu}`$ because the absolute mean of the corresponding inner products is greater than $a\mu$. Choose a maximal disjoint family of these translates of $S$. By (5) and (6) it has at most $\exp(o(L))$ members. Every other translate meets a chosen one, so $E'$ lies in that many translates of $S-S$. Consequently

~~~math
        \boxed{\displaystyle |E'-E'|\le M\exp(o(L)).}               \tag{7}
~~~

Use all positive differences in (7) as $G$ in the [single endpoint proof](charging-one-endpoint-in-sparse-entropy-recovery.md#two-kinds-of-marked-positions), and put

~~~math
            B=\{i\ge0:f_i\ge1-a^{1/4}\},\qquad
            \beta_H=\ln |B|/L .
~~~

The positive differences include $`E'\setminus\{0\}`$ because $0\in E'$. The proof uses the square sum in the weak-coefficient estimates only, where multiplying it by $\exp(o(L))$ lowers the price per mark and raises its description length by $o(L)$. More explicitly in (3) and (6) of that proof replace $H$ in $aH$ by $\mu^2(1-e^{-2H})$. The sampling errors in (5) and (7) there remain $\exp(-\omega(L))$ since $\ln(1/a)\gg\sqrt L$. In the last scan at most one later strong term can occur at any site by (7) and the deletion of one endpoint for each gap in $G$. The cost of the passing tests is at most $`r\ln(2+|B|)+O(r)`$, retained here even when $`\ln|B|`$ has positive rate. This gives (2).

## From the smoothed reading back to the original roots

Suppose $`\beta_H\ge c>0`$. For $s>0$ let

~~~math
       X(s)=\{j\in\mathbb Z:\|T^{|j|}w-w\|\le s\mu\}.
~~~

The normalized squared distance is $`2(1-f_{|j|})`$, and $X(s)+X(s)\subseteq X(2s)$ by isometry, also for opposite signs. For $e^{-t/240}\le s\le e^{-t/300}$ we have $`|X(s)|\ge|B|`$ and $`|X(s)|\le\exp(O(L))`$ by the square sum. Choose a doubling step in this range with $`\ln(|X(2s)|/|X(s)|)\ll L/t`$ by averaging. The [progression argument using Sanders's theorem](a-large-progression-of-angular-shifts-from-additive-energy.md#many-simultaneous-approximate-periods) gives a proper box

~~~math
   \mathcal B=\left\{\sum_{i=1}^g p_i m_i:0\le p_i\lt T_i\right\}
         \subseteq X(8s),\qquad
   g\ll(L/t)^6\ll L^{0.30},\qquad
   \ln|\mathcal B|\ge cL-O((L/t)^7)=cL-o(L).
~~~

The generators are positive integers, the lengths $`T_i`$ are integers at least two, and $`\ln|\mathcal B|\le L+o(L)`$ by the square sum.

Write $`\widetilde w=|S|^{-1}\sum_{s'\in S}T^{s'}u_0`$. This vector projects to $w$ and has norm at most one. Take $J=\lfloor e^{t/1000}\rfloor$, and sample $`p=\sum_i p_i m_i`$ by independent uniform choices $`0\le p_i\le J(T_i-1)`$. Every $p$ is a sum of $J$ elements of $\mathcal B$. Thus $`\|T^p w-w\|\le 8Js\mu=o(\mu^2)`$ since $\mu\ge e^{-t/Q}$. We obtain

~~~math
       \langle T^p\widetilde w,w\rangle
             =\langle T^p\widetilde w,T^p w\rangle+o(\mu^2)
             =\mu^2+o(\mu^2),
       \qquad \|\mathbb E_p T^p\widetilde w\|^2\ge\mu^2/4 .
~~~

By the [Blaschke identity](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#from-the-projection-to-additive-energy), with $F$ the squared distance of the normalized Blaschke product from one, the measure

~~~math
       d\nu_*=\frac{2}{1+e^H}\frac{F\,dx}{\int F}
                         +\left(1-\frac2{1+e^H}\right)dx
~~~

has Fourier coefficients $`v_{|j|}`$ on the circle in turns. Expanding the squared norm using the isometry gives

~~~math
      \frac{\mu^2}4\le
       \int\left|\mathbb E_p e^{2\pi\mathrm i p x}\right|^2
        \left|\frac1{|S|}\sum_{l\in S}e^{2\pi\mathrm i l x}\right|^2\,d\nu_*(x).
~~~

Outside the simultaneous set $`\|m_i x\|_{\mathbb T}\le e^{-t/3000}/T_i`$ for every $i$, one factor in the product for the first mean is $O(e^{-t/1500})$ by geometric summation. The Haar part costs $O(H)=o(\mu^2)$. Since $\int F=2(1-e^{-H})$, this set carries $F$-integral $\gg H\mu^2$.

Distinguish an index maximizing $`m_iT_i`$, as index zero in the cited construction. Apply the [transfer to the roots](a-large-progression-of-angular-shifts-from-additive-energy.md#transferring-the-estimates-to-the-roots) with scale $t/10000$. Its discarded mass and far-product error are $O(H e^{-2t/10000})=o(H\mu^2)$. Thus a conjugation-invariant set of contracting roots of mass $h\gg H\mu^2$ satisfies the simultaneous angular and cell estimates there with $`\epsilon_i=e^{-t/10000}/T_i`$.

Finally the [several-shift pressure estimate](a-power-saving-from-several-angular-shifts.md#a-box-of-shifts) applies with any fixed smaller exponent than $c$ for the box size. Here $\ln(H/h)=O(t/Q+1)=o(L/\ln L)$. We detail the only change, the number of generators. The deletion loss there is $O(gL/L^5)=o(1)$, and $g e^{-L^{3/5}}=o(1)$ in the operator estimates. The Taylor truncation at degree $\lceil100 L^{2/5}\rceil$ in (6) there still has negligible tail because $`T_i\epsilon_i\le e^{-L^{3/5}}`$ eventually. Its rank is at most $(2+100L^{2/5})^g$, so the log determinant increase per step is bounded by $\exp(O(L^{0.30}\ln L))$ in place of $\exp(O((\ln L)^7))$. This is still $\exp(o(L/\ln L))$ as required in (8), (10) and the final Hölder estimate. This proves (3).

## A second bound from the same box

Suppose also $\deg\alpha\le nH$ and write $`\beta=\beta_H`$ and $\Delta=\max(0,\theta-\beta)$. Then

~~~math
 \begin{aligned}
      \mathsf H(A\mid Z)
           &\le \max\{1/b,1+\beta/b\}\mathcal D+\Delta rL+o(rL)
                                             &&(0\lt b\le1),
      \\ \mathsf H(A\mid Z)
           &\le b^{-1}\mathcal D+2\Delta rL+o(rL)
                                             &&(0\lt b\le1/2).
 \end{aligned} \tag{8}
~~~

It suffices to work on subsequences where $\beta$ converges. For limit zero, the first line follows from the same proof below with the singleton box $`\{0\}`$, omitting offset selection and taking $U=0$. The second then follows from the first. For a positive limit use the box just constructed. Its size is at least $\exp(\beta L-o(L))$ by using $`|B|`$ in the progression argument. Trim lengths if necessary to get log size $\beta L+o(L)$, retaining the original angular and cell bounds and the distinguished generator, possibly at length one.

Use the [two measurements with random starts](sparse-entropy-from-matching-counts-of-large-and-near-one-coefficients.md#removing-large-sums-of-squared-weak-coefficients) with this box. We specify the changes to that proof. For the scalar measurement use $f$ and cutoff $a'=e^{-t/1000}$. For $p\in\mathcal B$ we have $`|f_{i+p}-f_i|\le8s\le a'`$ by contraction. The exceptional set of positive gaps with $`|f_i|>a'`$ lies in $E'$, so has log size at most $\theta L+o(L)$ after adjoining zero. The square sum bound is $H^{-1}\exp(o(L))$. In (6) of that proof take the comparison probability on the erased list to be $`a'\mu^2(1-e^{-2H})/|\mathcal B|`$. The range of starts has length $N$ with $n\le N\le n\exp(o(L))$, since $`m_i/\epsilon_i\le \deg(\alpha)/h`$ by the cell masses and $g\ll L^{0.30}$. These are all the scalar inputs to (5)–(7) and (11)–(13) there. In (12) and (13) use noise variance $\exp(\theta L+o(L))$ at least the box size plus the exceptional count. In (13) one has $\lceil L\rceil (a')^{1/8}=o(1)$ and the Bernstein error in (11) is still $\exp(-\omega(L))$.

Retain the notation of that proof. The erased count $u$ leaves count and conditional offset deficits $`\mathcal D_K,\mathcal D_p`$ with sum at most $\mathcal D-bL\mathbb E u+o(rL)$. The moving covariance estimate (8) there holds with $`bL\mathbb E U\le\mathcal D_K+o(rL)`$, by the same rank bounds used for (3) here. With no vector price in (14) there we have

~~~math
       (1+b-\theta)L\mathbb E M_0\le\mathcal D_K+\mathcal D_p+o(rL).
~~~

The start list has expected size at most $r\exp(\theta L+o(L))$. In the code (15) there the listed starts and repeats cost $\theta L+o(L)$ each, while the free offset entropy is $\beta L+o(L)$ per remaining occurrence. Thus

~~~math
   \mathsf H(A\mid Z)
      \le L\mathbb E u+\Delta rL+
             (1+b-\theta)L\mathbb E M_0+\beta L\mathbb E U+o(rL).
~~~

This proves the first line of (8) and gives the second whenever $\beta\le1-b$.

For $b\le1/2$ and $\beta>1-b$ use the vector scores as well. In the [small-ball argument](separating-the-entropy-costs-of-starts-and-offsets.md#a-vector-reading-with-small-balls), the Taylor projection has rank $\exp(o(L))$ as before by $g\ll L^{0.30}$. The scalar sequence $`l_i=\langle U_i,U_0/2\rangle`$ from the selected roots is in the original projection space with $`\|l\|_2\ll h^{-1/2}`$. Therefore

~~~math
           |l_i|\ge1/2\quad\Longrightarrow\quad
          |\langle u_i,l/\|l\|_2\rangle|\gg\sqrt{h/H}\gg\mu .
~~~

By (5) this happens at most $\exp(\theta L+o(L))$ times. Consequently the projected offset vectors $`V_p`$ satisfy

~~~math
      \sup_y\#\{p\in\mathcal B:\|V_p-y\|\le z\}
             \ll 1+z\exp(\theta L+o(L))\qquad(e^{-L}\le z\le1).
~~~

Indeed, in the cited proof subtract the smallest member $`p_0`$ and use $\lfloor1/(8z)\rfloor$ sums of the differences for $z\le1/8$. At each resulting index shifted by $`p_0`$, the vector $`U_i`$ is within $1/2$ of $`U_{p_0}=U_0+o(1)`$, so $`l_i\ge1/2`$. The larger radii follow from the box size.

In the [graded charges (10) and (14)](sparse-entropy-from-matching-counts-of-large-and-near-one-coefficients.md#the-two-costs-on-the-remaining-table) use $`z'_j=(z_j-\Delta L)_+`$ and likewise truncate $`q_j`$ after subtracting $\Delta L$. The conditional exponential moment of the new offset price under a fresh uniform offset is $\exp(o(L))$ or less. Indeed for radii $e^{-x}$ through $x=\ln(nH/r)/2$, the probability bound is $\exp(o(L)+\Delta L-x)$ by the preceding display and $\beta>b/2$. The positive-part operation preserves the error bound comparing the two prices. Thus with $`Z_*=\mathbb E\sum_j z'_j`$ we have

~~~math
     Z_*\le\mathcal D_p+o(rL),\qquad
     (1+b-\theta)L\mathbb E M_0+Z_*
                           \le\mathcal D_K+\mathcal D_p+o(rL).
~~~

Apply the [second code (16)](sparse-entropy-from-matching-counts-of-large-and-near-one-coefficients.md#combining-the-two-measurements). Listed starts and repeats cost at most $\theta L+o(L)$, and an unlisted first occurrence costs at most $`L+2z'_j+2\Delta L+o(L)`$. After subtracting $\beta L$ per remaining occurrence we obtain

~~~math
 \mathsf H(A\mid Z)\le L\mathbb E u+2\Delta rL+
            (1-\beta)L\mathbb E M_0+2Z_*+\beta L\mathbb E U+o(rL).
~~~

Take $`q=(1-\beta)_+/(1+b-\theta)\le1`$ and use $q$ times the joint charge together with $(2-q)$ times the offset charge. The last three costs are bounded by $`(q+\beta/b)\mathcal D_K+2\mathcal D_p+o(rL)`$, which is at most $`(\mathcal D_K+\mathcal D_p)/b+o(rL)`$ since $\beta\le1+o(1)$. This proves (8).

In particular for $b\le1/2$, the conclusion of (4) with $\sigma$ replaced by $b$ holds when $`\beta_H=\theta+o(1)`$, even if the near-one visits of the original projection column are sparse. Intermediate values of $`\beta_H`$ still leave a loss.
