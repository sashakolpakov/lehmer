# Tilting two binary paths to recover the square root coefficient

There is a regime in which the [resampling lower bound](resampling-one-leg-of-an-ordinary-return-to-count-matches.md#matching-two-copies-of-one-leg) can be sharpened from $e^{-mH}/(1+mH)$ to
$`\sqrt{2/(\pi mH)}\,e^{-mH/2}`$, including the leading constant. We allow correlations between powers. The result applies even when the block crosses the same residue class many times in the [construction with independent copies](a-square-root-test-for-matches-at-every-large-block-length.md#choosing-a-prescribed-scale-and-many-copies).

The estimate is for the smaller of two masses, at the original prime. It uses a tilt of three binary words. Going backwards from the first cut state costs only $mH/4$ in the change of path law, and the same is true going forwards to the second state. This makes it possible to check both paths on a scale where the match itself can have exponentially small probability.

## A condition on the expanding roots

Use the [ordinary match counts](resampling-one-leg-of-an-ordinary-return-to-count-matches.md#statements) at an $n$-bit odd prime and an eligible multiplier $y$, with $\ell=n+1$. Suppose a nontorsion algebraic unit $\beta$ of degree $d$ reduces to $y$. Put $H=\ln M(\beta)$ and let $h$ be minus the log return probability divided by $\ell$. We assume

~~~math
  H\longrightarrow0,\qquad \ell H+d\ln(4\ell)<\ln p,\qquad
                h\le H+\varepsilon,\quad \varepsilon\ge H^2 .
~~~

Thus every return and comparison of two states at the same phase lifts. We use the expanding conjugates $\lambda$ of $\beta$, counting both members of a complex conjugate pair. Define

~~~math
 \begin{split}
     L&=mH,\qquad
     \mathcal A_m^2=\sum_{j=1}^{m-1}(m-j)
               \left|\frac1j\sum_{|\lambda|>1}
                            (\lambda^j-\lambda^{-j})\right|^2 .
 \end{split}
~~~

**Theorem.** Suppose $L\to\infty$ and for some fixed $\delta>0$

~~~math
        m\varepsilon\,e^{(1/4+\delta)L}=o(1),\qquad
                              \mathcal A_m\le L^{-4}.                 \tag{1}
~~~

Then with $D=D_y(1)$,

~~~math
 \boxed{\begin{aligned}
        mD^2 &= (4/\pi)L+o(1),
        \\ J_y(m)&\ge (1-o(1))\sqrt{\frac{2}{\pi L}}\,e^{-L/2},
        \\ \liminf\sqrt{mD^2}\ e^{(\pi/8)mD^2}\,J_y(m)
                       &\ge \frac{2\sqrt2}{\pi}.
 \end{aligned}}                                                       \tag{2}
~~~

In particular at the primes with $\varepsilon=H^2$ we can take $L$ up to $(4-\eta)\ln(1/H)$ for fixed $0<\eta<4$, subject to the angular condition. This includes the scale $mH=\ln m+O(1)$ of the [square root test](a-square-root-test-for-matches-at-every-large-block-length.md#a-single-coefficient-in-the-exponential-bound). A sequence in this range with a smaller limiting normalized match fraction than (2) must have $\mathcal A_m>L^{-4}$ eventually. The factor $1/\sqrt L$ in (2) matters. The theorem does not remove it and does not give the lower bound needed for uniform growth.

**Consequence for the second term.** Under the same hypotheses, writing $T=\ln m$,

~~~math
  \liminf T\left(\frac{\sqrt\pi}{2}\sqrt{\frac{m}{T}}
                     (J_y(m)+D)-1\right)\ \ge\ 1-\tfrac12\ln 2 .
~~~

Indeed the expression before the limit inferior is bounded below by

~~~math
    T\left(\sqrt{(L+o(1))/T}-1\right)
             +(1-o(1))\sqrt{T/(2L)}\,e^{(T-L)/2}.
~~~

If $L-T\to+\infty$ the first term diverges. If $L-T\to-\infty$ that term is at least $L-T+o(1)$ and the exponential dominates. For $L-T\to x$ finite the bound tends to $x/2+e^{-x/2}/\sqrt2$, minimized at $x=-\ln 2$. Thus in this range the [upper construction](a-square-root-test-for-matches-at-every-large-block-length.md#the-choice-of-the-additive-constant) attains the lower bound through its second term.

## The return law and its linear coordinates

Concatenate independent returning pairs with a uniform phase as in [ordinary continuations](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words). Write $\mu_s$ for the state law after position $s$, and use phases modulo $\ell$. Use the [coordinates and identities (1)–(2)](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time), with expanding coordinate $Z$, reverse coordinate $W$, contraction $A$, column $b$, $c=A^{-1}b$ and $\gamma=e^{-H}$. Thus for a forward step of digit $\xi$ from $x$ to $z$,

~~~math
   Z(z)=A^{-1}Z(x)+c\xi,\qquad
   W(x)=A^{-1}W(z)+c\xi,\qquad AA^*=I-bb^*,\quad
                              b^*b=1-\gamma^2.
~~~

The unit is reciprocal for small $H$. In either direction write $Y$ for the active coordinate, $u$ for the conditional digit bias and $r_0$ for the conditional probability of zero. We use the [entropy remainder](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words)

~~~math
      \mathbb E\big((u+b^*Y)^2+(r_0-1/2)^2+u^4\big)\ll\varepsilon .
                                                                         \tag{3}
~~~

Indeed in that proof the error is bounded by a constant times $h-H+O(H^2)$, using the [nonnegative remainders](the-transition-law-on-a-finite-graph-of-carries.md#a-nonnegative-entropy-remainder). Only the upper bound on $h$ is needed. At the last forward step the return condition and the source state determine the signed digit, since $-1,0,1$ are distinct modulo $p$. That phase alone contributes $1/(4\ell)$ to the mean square of $r_0-1/2$. Hence $m/\ell\ll m\varepsilon=o(1)$ and in particular $m\le n$ eventually.

Introduce $`\kappa_j=b^*A^jb`$ for integer $j$, so $\kappa_0=2H+O(H^2)$. Then

~~~math
      \sum_{j=1}^{m-1}(m-j)(\kappa_j^2+\kappa_{-j}^2)\ll L^{-8}.       \tag{4}
~~~

In fact, for the real Blaschke product $B$ with zeros $\lambda^{-1}$, $B(0)=\gamma$, the [two power series](the-first-translation-drop-measures-the-largest-root.md#two-bounds-on-the-growth-of-a-single-direction) and the [determinant identity](transport-of-the-perron-law-through-an-inverse-decay-time.md#the-approximation-at-one-edge) give

~~~math
  1+\sum_{j\ge1}\kappa_{-j}z^j=\gamma/B(z),\qquad
  1-\gamma^{-2}\sum_{j\ge1}\kappa_j z^j=B(z)/\gamma.
~~~

The coefficients of $\ln(\gamma/B(z))$ are the inner sums with their $1/j$ in $\mathcal A_m$. Substitute the nilpotent lower shift of size $m$. The logarithm then has Frobenius norm $\mathcal A_m$. Exponentiating with either sign and subtracting the identity costs at most $e^{\mathcal A_m}-1$ in this norm. This proves (4).

The diagonal matrix $\kappa_0 I$ has Frobenius norm $O(\sqrt{LH})$, smaller than any fixed negative power of $L$ by (1). Consequently any matrix formed by keeping a selection of entries in $`(\kappa_{i-j})_{0\le i,j<m}`$ has Frobenius norm $O(L^{-4})$. We retain the diagonal in trace computations.

## Two lists at the endpoint

Choose the phase $s$ uniformly and the state $X$ with law $\mu_s$. For $0\le i<m$, put

~~~math
       a_i=-b^* A^{i+1}Z(X),\qquad
       v_i=-b^* A^{-i}W(X),\qquad r=(v-a)/2 .
~~~

Except on a set of probability $O(L^{-2})$ we have

~~~math
   \left|\|a\|^2-L\right|+\left|\|v\|^2-L\right|+|a^*v|\ll L^{-1},
         \qquad \|a\|_\infty+\|v\|_\infty\ll L^{-2}.                 \tag{5}
~~~

Here are details of the concentration argument. The two row matrices defining $a,v$ act on disjoint coordinate spaces. Their Gram matrices of rows have trace $2L+O(L^{-8}+LH)$ and Frobenius norm $O(L^{-4})$. For the first the entry at $i\le j$ is

~~~math
       \kappa_{j-i}-\sum_{t=0}^i\kappa_t\kappa_{t+j-i}.
~~~

For the second it is $\kappa_{i-j}+\sum_{t=1}^i\kappa_{-t}\kappa_{-t-j+i}$, by telescoping $`A^{-1}(A^*)^{-1}=I+cc^*`$ and $c=A^{-1}b$. The estimates follow by (4) since each correction is a triangular matrix times its transpose.

Replace $(Z,W)$ by the [joint martingale series](the-overlap-with-a-random-ordinary-subset-sum.md#one-common-sequence-of-innovations) $\mathcal X$ made from the forward innovations $\eta_t=\xi_t-u_t$. For clarity, with $F=(Z,W)-\mathcal X$ and $`\omega=u+b^*Z`$, the recursions and the scalar filter bounds there give

~~~math
 \begin{aligned}
   F^+_{t+1}&=A^*F^+_t+c\omega_t,\qquad
   F^-_{t+1}=A F^-_t-b(\omega_t-b^*F^+_t),
   \\ \|b^*F^+_t\|_2+\|b^*F^-_t\|_2+\|\omega_t\|_2&\ll\sqrt\varepsilon .
 \end{aligned}
~~~

The scalar bounds use just (3) and the two bounded Blaschke filters there. Multiplying the first recurrence by $A$ gives $`A F^+_{t+1}=F^+_t+b(\omega_t-b^*F^+_t)`$. Iterating this and the inverted second recurrence, the errors in our two lists are lists of $`b^*F^\pm`$ at earlier times plus triangular matrices of $\kappa_j$ or $\kappa_{-j}$ acting on the error list $`\omega-b^*F^+`$. The largest positive index is $m-1$, the largest negative magnitude $m-1$. Thus the expected squared norm of the combined error is $O(m\varepsilon)$.

Each of the three replaced lists $a,v,a+v$ is a linear combination $S\eta$ of the same bounded martingale differences. The matrix $`SS^*`$ is $\gamma^{-2}$ times the corresponding row Gram matrix by the joint telescoping identity. The conditional innovation variance differs from $1/2$ in first norm by $O(\sqrt\varepsilon)$ by (3). Hence

~~~math
   \mathbb E\left|\|S\eta\|^2-\tfrac12\mathop{\mathrm{tr}}(SS^*)\right|
     \ll\sqrt\varepsilon\,\mathop{\mathrm{tr}}(SS^*)+\|SS^*\|_{\rm F}.
~~~

Indeed in the quadratic form with matrix $`S^*S`$ subtract the predictable diagonal term. The remaining diagonal terms are orthogonal martingale differences. Group off-diagonal terms by their later time and use boundedness of the later innovation and orthogonality of the earlier innovations. Their second norm is $`O(\|S^*S\|_{\rm F})`$. This proof applies first to finite truncations and then by mean square convergence of the linear forms. The sum of fourth moments of the entries of $S\eta$ is at most a constant times $`\sum_i (SS^*)_{ii}^2`$, by the bounded martingale exponential estimate. In fact this last sum is $O(LH+L^{-16})$ since the trace of the absolute diagonal corrections is $O(L^{-8})$. These bounds, (1) and Markov's inequality prove (5).

## Approximate path laws in either direction

Write the bits as signs $`U_i,V_i\in\{-1,1\}`$ with digit $\xi_i=(U_i-V_i)/2$. Index $i=0$ is the last digit, so the path starts at a state $I$ at phase $s-m$ and ends at $X$ satisfying

~~~math
                      X=y^m I+\sum_{i\lt m}y^i\xi_i .
~~~

Use the common space of phase, one endpoint and the two sign lists. Either endpoint determines the other. On that space let $Q$ be the actual stationary path law of the return process. Define $P_F$ by starting at $I$ with its true phase law and using at each forward step independent signs with parameters $t,-t$, where $t$ is $`-b^* Z`$ at the step's source clipped to $[-1/4,1/4]$. Parameter $t$ means probabilities $e^{tU}/(2\cosh t)$. Use the lifted recursion even off the return support. Similarly define $P_R$ starting at $X$ with its true law using $`-b^*W`$ in reverse. The phase is uniform in all three laws. Let $F_1,R_1$ be the log conditional sign densities to uniform under these two path laws. Use their respective endpoint lifts on their supports.

By (3), the mean conditional divergence of the true sign pair to the indicated pair is $O(\varepsilon)$ in each orientation. In fact the distribution given the signed digit agrees, and the deviations of the digit bias and zero probability have mean square $O(\varepsilon)$ by clipping and Taylor expansion. The reference probabilities are bounded below. Thus by the chain rule

~~~math
                   D(Q\Vert P_F)+D(Q\Vert P_R)\ll m\varepsilon.
~~~

Under either approximate law, except with probability $O(L^2 m\varepsilon)$, the history has positive $Q$ mass and

~~~math
          \ln\frac{\mu_s(X)}{\mu_{s-m}(I)}
                    =F_1-R_1+O(1/L).                                \tag{6}
~~~

Indeed the sum of the squared distances of the square root densities to $\sqrt Q$ is $O(m\varepsilon)$. Under either law, both other square roots divided by its own are $1+O(1/L)$ off the stated exceptional set, proving (6). Positive $Q$ mass ensures that both lifts used in (6) are consistent with the digits.

## The tilt and the first path

Draw $s,X$ from the original phase and state law, without restriction. Conditional on them draw **independent** sign lists $U,U',V$ with respective parameter lists $r,-r,-v$. Denote this law by $`P_*`$ and set

~~~math
      \xi'=(U'-V)/2,\qquad
      X'=X+\sum_{i\lt m}y^i(U'_i-U_i)/2 .
~~~

The first path with signs $U,V$ goes backwards to $I$ and the second with $U',V$ goes forwards from $I$ to $X'$. We show that under $`P_*`$ except with probability $o(L^{-1/2})$,

~~~math
          \ln\frac{\mu_s(X')}{\mu_s(X)}=
                            2r^*(U-U')-2L+O(1/L).                   \tag{7}
~~~

We detail the estimates to keep track of two diagonal contributions. For the elementary sign estimates we condition on $s,X$ satisfying (5). The comparisons with (6) below are made in the joint law including $s,X$. The log sign density of $`P_*`$ relative to uniform is

~~~math
             R_* =r^*(U-U')-v^*V-L+O(1/L),                          \tag{8}
~~~

using $`\|r\|^2=L/2+O(1/L)`$. For any fixed finite list of the matrices $K$ from (4), their transposes or fixed linear combinations, and sign vectors $B,C$ among $U,U',V$, we use

~~~math
 \begin{aligned}
    \|KB\|&\le C_0 L^{-2},
    \\ B^* K C &= {\bf1}_{B=C}\mathop{\mathrm{tr}}K+O(1/L) .
 \end{aligned}                                                        \tag{9}
~~~

Here the indicator denotes the same named list. These hold simultaneously except with conditional probability $O(L^{-2})$. Indeed each mean vector has norm $O(\sqrt L)$, and the squared norm on the first line has expectation $O(L^{-7})$. On centering both lists, the bilinear form has variance $`O(\|K\|_{\rm F}^2)`$ by independence across coordinates, also for a repeated list. The mixed linear terms have variance $`O(L\|K\|_{\rm F}^2)`$. Mean corrections cost $`O(L\|K\|_{\rm F})`$ by the mean vector bounds and by summing the diagonal against squared means. These estimates imply (9). We will also use that each scalar product of $a,v,r$ with a sign list is within $\eta L$ of its conditional mean outside probability $O_\eta(1/L)$, for any fixed $\eta>0$. All these exceptional probabilities are $o(L^{-1/2})$.

Write $`K=(\kappa_{i-j})_{0\le i,j<m}`$, $K_-$ for its lower triangle including the diagonal and $K_+$ for the strict upper triangle. If we transport the endpoint coordinates backwards along the first path, the lists of forward and reverse parameters before clipping are exactly

~~~math
                 a+K_-\xi,\qquad v-K_+^*\xi .                        \tag{10}
~~~

For example the forward source at $i$ has expanding coordinate
$`A^{i+1}Z(X)-\sum_{j\le i} A^{i-j}b\,\xi_j`$. The reverse source has coordinate $`A^{-i}W(X)+\sum_{j<i}A^{j-i}b\,\xi_j`$. By (5) and (9) clipping is inactive, and the two sums of squared parameters are $L+O(1/L)$. In the log conditional sign density the normalization is twice the sum of $\ln\cosh$ of the parameters, also $L+O(1/L)$. The diagonal of the forward list adds
$`\mathop{\mathrm{tr}}K=m\kappa_0=2L+O(LH)`$ to the linear term by (9), since $2\xi=U-V$. Therefore

~~~math
          F_1=a^*(U-V)+L+O(1/L),\qquad
          R_1=v^*(U-V)-L+O(1/L).                                   \tag{11}
~~~

For now the forward expression is computed at the backwards transported lift.

On forgetting $U'$, the log likelihood of $`P_*`$ against $P_R$ is

~~~math
       (r-v)^*U+L/4+O(1/L).
~~~

The scalar product has conditional mean $`(r-v)^*r+O(1/L)=O(1/L)`$ by (5) and $\tanh t=t+O(t^3)$. Thus outside probability $o(L^{-1/2})$ this likelihood ratio is at most $\exp((1/4+\delta/2)L)$. By (1) this transfers (6) from $P_R$ to the first path with failure probability $o(L^{-1/2})$. In particular the forward expression in (11) now uses the actual lift of $I$. We have proved

~~~math
        \ln\frac{\mu_s(X)}{\mu_{s-m}(I)}
                            =-2r^*(U-V)+2L+O(1/L).                 \tag{12}
~~~

## The second path

Define $a^I,v^I$ by the same formulas as $a,v$ using the coordinates reached from the true lift of $I$ with $m$ **zero** digits. These are determined by $I$ and the phase. Write $r^I=(v^I-a^I)/2$. Transporting the first path gives

~~~math
         a^I=a+K\xi,\qquad v^I=v-K^*\xi .
~~~

The parameters along the second path starting from $I$, computed on the lifted recursion in both directions, are

~~~math
         a^I-K_+\xi',\qquad v^I+K_-^*\xi' .
~~~

These follow also from (10) by subtracting the dependence on all digits and restoring the dependence on $\xi'$. The log densities now satisfy

~~~math
        F_2=a^*(U'-V)+O(1/L),\qquad R_2=v^*(U'-V)+O(1/L).            \tag{13}
~~~

Indeed $`(U'-V)^*K\xi`$ and $`(U'-V)^*K^*\xi`$ each contribute $L+O(1/L)$ by (9), since only $V$ repeats. The reverse expression adds another $2L+O(1/L)$ from $`K_-^*\xi'`$, offsetting the minus sign on $`K^*\xi`$ and the normalization.

To justify (6) for the second path, start with $P_F$ on $I,U',V$ and independently conditional on $s,I$ draw $U$ with parameter $-r^I$. The extra log density relative to uniform is

~~~math
       -(r^I)^*U-\sum_i\ln\cosh(r^I_i)
                              =-r^*U+3L/4+O(1/L),
~~~

since $`U^*(K+K^*)\xi/2=L+O(1/L)`$. In coordinates $s,I,U,U',V$, (8) and (12) give the log density of $`P_*`$ relative to the true initial state law and uniform signs as

~~~math
       R_*+\ln\frac{\mu_s(X)}{\mu_{s-m}(I)}
                    =-r^*(U+U')-a^*V+L+O(1/L).
~~~

Here $X\mapsto I$ is a bijection for fixed signs. Subtracting $F_2$ and the extra log density gives the log likelihood against the extended forward law,

~~~math
                     -(r+a)^*U'+L/4+O(1/L).
~~~

The linear term has conditional mean $`(r+a)^*r+O(1/L)=O(1/L)`$ under $`P_*`$ given $s,X$. As before the likelihood is bounded by $\exp((1/4+\delta/2)L)$ off a set of probability $o(L^{-1/2})$. This comparison is needed only on the set already known to have positive initial mass. It transfers (6) to the second path by (1), so the reverse calculation in (13) really uses the endpoint lift of $X'$. Subtracting (12) from (6) for this path proves (7).

## Counting the smaller mass

For the moment use the unconditioned cut law $\mu_s$ with uniform phases, and denote its match fraction by $\widetilde J$. The change of sign law from uniform $U,U'$ to the tilt $r,-r$ gives exactly

~~~math
 \widetilde J
    =\mathbb E_{P_*}\left[
          e^{-S+2\sum_i\ln\cosh r_i}
                 \min\left(1,\frac{\mu_s(X')}{\mu_s(X)}\right)\right],
                   \qquad S=r^*(U-U') .
~~~

The extra list $V$ can use any conditional law here, since $X'$ is determined by $s,X,U,U'$. Restrict to the good event of (5) and (7). There the integrand is

~~~math
               (1+O(1/L))e^{-L/2}\exp(-|S-L|).
~~~

Conditionally on $s,X$ satisfying (5), $S$ is a sum of independent terms with mean $2\sum_i r_i\tanh r_i=L+O(1/L)$ and variance $2\sum_i r_i^2/\cosh^2r_i=L+O(1/L)$. The sum of absolute centered third moments is $`O(\|r\|_\infty\|r\|^2)=O(1/L)`$. The Berry–Esseen inequality gives an error $O(L^{-5/2})$ in distribution function, hence also in the expectation of $\exp(-|S-L|)$ by bounded variation. For the corresponding normal distribution the expectation is $(1+o(1))\sqrt{2/(\pi L)}$ by integrating against the density. The removed events cost $o(L^{-1/2})$ inside this expectation. This proves the second line of (2) for $\widetilde J$.

To pass to the actual omitted-site counts, let $q_s(x)$ be the reverse probability of a zero at $x$ and $q_s$ its phase mean. Then $m_s=\mu_s q_s(\cdot)/q_s$ and the weights are proportional to $q_s$. By (3) the mass where $q_s(x)<1/2-1/L$ is $O(L^2\varepsilon)$ on average. In a match the two endpoints in this bad set can together cost at most twice its mass. The average of $q_s$ is $1/2+O(\sqrt\varepsilon)$. Consequently

~~~math
       J_y(m)\ \ge\ (1-O(1/L+\sqrt\varepsilon))
                           \big(\widetilde J-O(L^2\varepsilon)\big).
~~~

The error is negligible since $L\varepsilon/H=m\varepsilon$ and $LH\le m\varepsilon$ in (1).

Finally the [one-step argument (5)–(7)](a-square-root-test-for-matches-at-every-large-block-length.md#a-unit-step-at-one-phase) gives

~~~math
              D=2\sqrt{H/\pi}+O(H^{2/3}+\sqrt\varepsilon).
~~~

To spell out the change of accuracy, the linear approximation to the translated square root at the zero edge has squared error $O(\varepsilon)$ by (3), as does the replacement of the linear observable by its innovation series. The mean absolute error for the translation loss is therefore $O(\sqrt\varepsilon+H)$, including the omitted-site density and phase weight changes by Cauchy–Schwarz. For the innovation sum divided by $\sqrt H$ the conditional variance error of one innovation is $O(\sqrt\varepsilon)$ in first norm. Smoothing the absolute value at width $H^{1/6}$ costs $O(H^{1/6}+\sqrt\varepsilon/H^{1/6}+\sqrt H/H^{1/3})$ in normalized units by the same quadratic and cubic replacements. Since $\varepsilon\le H$ eventually, this proves the displayed estimate. Now $L(H^{1/6}+\sqrt{\varepsilon/H})=o(1)$ by (1), giving the other two assertions of (2).

## Many complete rounds of the same powers

Let $\beta^k=\alpha$ with $X^k-\alpha$ irreducible over $\mathbb Q(\alpha)$. Thus $H=\ln M(\alpha)$ and the expanding roots occur in full $k$-tuples. In the angular sum only $j=kt$ contribute. The coefficient there is

~~~math
   \frac1t\sum_{\substack{\lambda\text{ conjugate of }\alpha\\|\lambda|>1}}
                              (\lambda^t-\lambda^{-t}).
~~~

Pairing the inverse terms with the complex conjugates shows its absolute value is at most $2H e^{tH}$. Hence

~~~math
                       \mathcal A_m\le 2L e^{L/k}/\sqrt k .
~~~

In particular $k\ge 16L^{10}$ suffices in (1). This permits $m/k\to\infty$ even on the logarithmic scale of (2). For these examples the earlier one-coordinate-per-residue calculation no longer applies. The lower bound here uses no independence between the powers in a repeated residue class.
