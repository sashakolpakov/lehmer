# The signed cubic defect and the whole translation profile

For the ordinary return counts constructed below, the two shifts by one and two predict the first correction to the Gaussian law at **every** integer shift. The sign and size of the defect are controlled by the expanding conjugates. In particular every limit of the normalized defect is nonpositive, including for units with no torsion quotients among the roots. This strengthens the [cubic tolerance](a-cubic-tolerance-at-two-shifts-and-the-whole-unit-translation-profile.md#a-test-on-counts) to a vanishing relative error at the scale of that tolerance.

## The test on the counts

Use the [ordinary counts](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question) at an odd prime with eligible multiplier. Set

~~~math
     C_j=\frac1Z\sum_{s,x}\sqrt{F_s(x)F_s(x+j)},\qquad e=1-C_1,
     \qquad D=C_2-C_1^4 ,
~~~

where $D$ in this note denotes the signed defect. Define

~~~math
     d_j=C_j-C_1^{j^2}
               -\frac{D}{12}j^2(j^2-1)C_1^{j^2-4}\qquad (j\ge2).
~~~

**Theorem.** If uniform exponential ordinary subset growth fails, for every sufficiently small $h>0$ and every prescribed integer $M\ge2$ there are arbitrarily large primes and eligible multipliers with

~~~math
  \boxed{\begin{gathered}
     e=h+o(h^2),\qquad -1-o(1)\le D/e^3\le o(1),
     \\ \max_{2\le j\le M}\frac{|d_j|}{\min(e^3 j^4,e)}
                         +\frac1{\sqrt e}\sum_{j=2}^M |d_j|=o(1).
  \end{gathered}}                                                    \tag{1}
~~~

The errors tend to zero with $h$ uniformly in the prescribed length. For example $C_3-C_1^9=6D+o(e^3)$, and the same cubic coefficient can be recovered by measuring the departure from the Gaussian at shifts of order $1/\sqrt e$. In particular if $M\sqrt h\to\infty$ then

~~~math
      \frac1{\sqrt e}\sum_{j=1}^M |C_j-C_1^{j^2}|
                   =\frac{\sqrt\pi}{32}\frac{|D|}{e^3}+o(1)
~~~

by Riemann summation with mesh $\sqrt e$, since $`\int_0^\infty x^4 e^{-x^2}\,dx=3\sqrt\pi/8`$. Proving a fixed positive separation in (1) at arbitrarily small $h$ would suffice for uniform growth.

Here is the more precise result on the order. Take a reciprocal unit $\beta$ of positive log Mahler measure $H\to0$. Condition independent signed digits of probabilities $1/4,1/2,1/4$ on a zero reading in $\mathbb Z[\beta]$ at length $\ell$. Assume its negative log probability per digit is at most $H+H^4$. Take $\phi$ the square root of the joint law $\nu$ of the uniform phase and partial state immediately after the corresponding digit, conditioned on that digit being zero. On the order define $C_j=\langle\phi,T^j\phi\rangle$, with $Tf(x)=f(x+1)$ leaving the phase fixed.

For the [Blaschke product](the-cubic-correction-to-the-transition-bias.md#the-stationary-process-and-the-estimates) with zeros the reciprocals of the expanding conjugates write

~~~math
      B(z)=\gamma\left(1+\sum_{j\ge1} c_j z^j\right),\qquad
      \gamma=e^{-H},\quad A_0=\sum_{j\ge1}c_j^2=e^{2H}-1,\qquad
      S_4=\sum_{j\ge1}c_j^4 .
~~~

We prove the profile in (1) on the order through infinity, with

~~~math
       \boxed{\displaystyle
             e=H+\tfrac12 H^2+o(H^2),\qquad
             D=-\tfrac14 S_4+o(H^3).}                                \tag{2}
~~~

The [coefficient bound](the-cubic-correction-to-the-transition-bias.md#preliminary-identities) gives $S_4\le A_0^3/(2+A_0)=4H^3+O(H^4)$. For one real expanding conjugate equality holds by the geometric series for the degree-one Blaschke product. Thus any sequence of Salem units approaching one would give $D/e^3\to-1$.

For the passage to (1) use the [power selection](a-square-root-test-for-matches-at-every-large-block-length.md#choosing-a-prescribed-scale-and-many-copies) starting with an arbitrarily small log measure and no torsion quotients. Take a power to give $H=h-h^2/2+O(h^3)$. No root extension is needed. The [choice of an admitting prime](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length) after fixing the unit and $M$ gives the stated return cost bound at $\ell=1+\lceil\log_2 p\rceil$ by the embedding box count. The norm test there identifies all comparisons through $M$ when $\ell>M$, with exactly the phase weights above.

## The part of the bias visible in the translation

Use the [two embedding coordinates](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time) $Z,W$, with contraction $A$ and columns $b,c$. A subscript on $c_j$ distinguishes a scalar Blaschke coefficient from the column $c$. On an incoming zero edge from $x$ to $z=\beta x$, let $u$ be the forward signed bias at departure and $v$ the reverse one at arrival. Set

~~~math
   \kappa=1-e^{-2H},\quad Y=Y(z)=-\gamma^2 c^*Z(z)+b^*W(z)
                         =-b^*Z(x)+b^*A W(x),\quad a=u-v.
~~~

The forward and reverse errors are $`\omega_+=u+b^*Z(x)`$ and $`\omega_-=v+b^*W(z)`$, so $a=Y+\omega_+-\omega_-$. The [unit calculation](a-cubic-tolerance-at-two-shifts-and-the-whole-unit-translation-profile.md#from-an-omitted-digit-to-a-linear-difference-equation) gives $Y(z+1)=Y(z)-2\kappa$.

On any subsequence with $S_4/H^3\to s$ we will show, for fixed real $t$,

~~~math
 \begin{aligned}
   (u,v)/\sqrt H&\ \Longrightarrow\ (U,V)
                         \quad\text{under }\nu,
   \\ H^{-3/2}\mathbb E_\nu[(\omega_+-\omega_-)e^{tY/\sqrt H}]
        &\longrightarrow \left(-\tfrac23+\tfrac{s}{12}\right)t^3 e^{t^2},
 \end{aligned}                                                       \tag{3}
~~~

where $U,V$ are independent standard normals. The second assertion requires the projection onto past innovations in the cubic bias. Treating the forward and reverse errors as arbitrary errors of size $H^{3/2}$ would lose the coefficient.

Concatenate returning words with a uniform clock. The [stationary construction](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words) gives the prescribed entropy cost in each orientation. Use the [cubic correction theorem (2)](the-cubic-correction-to-the-transition-bias.md#the-stationary-process-and-the-estimates) with excess $H^4$. Its two-sided time shift is unitary also with the clock included, and the innovations remain centered conditional on the enlarged past. In particular the biases have eighth moments $O(H^4)$, and the forward nonzero probability $r$ satisfies

~~~math
            2r-1=u^2-H+O_{L^2}(H^2) .
~~~

The analogous formula holds in reverse. Each endpoint law under the conditioning has density at most two relative to its stationary law, differing from one by $O(H)$ in second norm, since the density is the conditional zero probability divided by its mean.

At forward departure let $\eta_{-l}$ be the past signed digit innovations, with variance $\tau=1/2+O(H)$. The [joint innovation representation](the-overlap-with-a-random-ordinary-subset-sum.md#one-common-sequence-of-innovations) uses

~~~math
 \begin{gathered}
   K=\begin{pmatrix}A^*&0\\bb^*&A\end{pmatrix},
   \qquad d_0=(c,-b),\qquad I-KK^*=\gamma^2 d_0d_0^*,
   \\ (\mathcal Z,\mathcal W)=\sum_{l\ge1}K^{l-1}d_0\eta_{-l}.
 \end{gathered}
~~~

The replacement of $`b^*Z(x),b^*A W(x)`$ by the corresponding rows on this sum costs $O(H^{3/2})$ in second norm. Indeed in the linked proof the initial row errors are bounded by an absolute constant times $`\|\omega_+\|_2=O(H^{3/2})`$. For the second row one can also use the recursion $F^-_{j+1}=A F^-_j-b\delta_j$ there with $`\|\delta_j\|_2=O(H^{3/2})`$, and stationarity. Both originals divided by $\sqrt H$ have uniformly bounded exponential moments of every fixed order by the [subgaussian return estimate](the-exact-match-profile-through-logarithmically-many-decay-times.md#estimates-for-the-stable-recursions).

The coefficient rows of $`-b^*\mathcal Z`$ and $`b^* A\mathcal W`$ are orthogonal and each has squared norm $2H+O(H^2)$ by telescoping the identity for $K$. Their maximum entries are $O(H)$. The same orthogonality holds between the second row and every row $`-b^*(A^*)^j\mathcal Z`$, whose coefficients are $C_j'=(c_{j+l})_{l\ge1}$ by the [Blaschke identity](transport-of-the-perron-law-through-an-inverse-decay-time.md#the-approximation-at-one-edge). Indeed $`c_{j+l}=-\gamma^{-2}b^*A^{j+l}b=-b^*(A^*)^{j+l-1}c`$. Write

~~~math
         Y_* = -b^*\mathcal Z+b^*A\mathcal W
                           =\sqrt H\sum_l q_l\eta_{-l}.
~~~

Thus $`\|q\|^2\to4`$, $\max|q_l|=O(\sqrt H)$ and
$\langle C_j',q\rangle=H^{-1/2}\langle C_j',C_0'\rangle$. Each fixed linear combination of the normalized rows is asymptotically normal with the corresponding variance by the [innovation replacement (15)](the-exact-match-profile-through-logarithmically-many-decay-times.md#two-gaussian-replacements). Changing density and using the bias errors gives the first line of (3). Also $Y/\sqrt H$ tends to $U-V$ jointly with the two biases. The sign of the second row in $Y$ is the negative of the reverse predictor.

### Pairing with the cubic

In the unconditioned stationary law the [distinct-time cubic](the-cubic-correction-to-the-transition-bias.md#projecting-the-distinct-time-cubic) and [repeated-index estimates](the-cubic-correction-to-the-transition-bias.md#the-repeated-times) give

~~~math
   \omega_+=-\frac1{3\gamma}\sum_{i,j,l\ \mathrm{distinct}}
               F_{ijl}\eta_{-i}\eta_{-j}\eta_{-l}+O_{L^2}(H^2),
   \qquad F=\sum_{j\ge0} b_j(C_j')^{\otimes3},
   \quad B(z)=\sum b_j z^j .
~~~

Here the sum uses ordered triples of positive indices. The tensor has Euclidean norm $O(H^{3/2})$ and the corresponding distinct-time sum has fourth norm $O(H^{3/2})$ by [estimate (8)](the-cubic-correction-to-the-transition-bias.md#bounds-for-sums-over-distinct-times). Pair it with $`e^{tY_*/\sqrt H}`$. At cost $o(H^{3/2})$ this computes the pairing of $-3\gamma\omega_+$ with $e^{tY/\sqrt H}$ under $\nu$. Indeed the density change tends to one in second norm and is bounded. Here the departure formula for $Y$ is used also before conditioning. Both normalized linear variables have uniform exponential moments of every fixed order by the return bound and the bounded innovation exponential estimate, and their difference tends to zero in probability. Their exponentials therefore differ by $o(1)$ in second norm.

For clarity, the pairing with the distinct-time sum equals

~~~math
   e^{t^2}t^3\tau^3\langle F,q^{\otimes3}\rangle+o(H^{3/2}).          \tag{4}
~~~

To verify this, in second norm replace $`e^{tY_*/\sqrt H}`$ by

~~~math
          e^{t^2}\prod_l(1+t q_l\eta_{-l}).
~~~

For small enough $H$ all factors are positive. The logarithm of the product differs from $`tY_*/\sqrt H-t^2`$ by $o(1)$ in probability. The cubic remainder costs $O_t(\max|q_l|)$, and $\sum q_l^2\eta_{-l}^2\to2$ in second norm by martingale orthogonality of the centered squares and the $O(H)$ second norm of the conditional variance deviations. The product is bounded by $`e^{tY_*/\sqrt H}`$, giving the second norm assertion. These claims pass from finite truncations by square summability.

In the product expansion, the degree $r$ term has second norm at most $`(2|t|\|q\|)^r/\sqrt{r!}`$ by successive conditioning on the latest time. Therefore we may truncate at any large fixed degree. For each fixed degree, pair its terms with the cubic by grouping by latest time. Unequal latest times give zero, and at equal latest time replacing the conditional variance by $\tau$ costs $O_r(H)$ times the product of the two coefficient norms. This follows by Cauchy–Schwarz over latest times and the fourth norm bound of the same estimate (8), whose induction applies at each fixed degree. Continue on the shorter lists. Only equal degrees have a main term, with matching ordered times after sorting. At degree three this gives (4), since the six orderings are already included in the cubic. Restoring the repeated entries of $q^{\otimes3}$ costs $o(H^{3/2})$ because their squared norm is at most $`3\|q\|^4\max q_l^2`$.

Blaschke orthogonality gives $\langle C_j',C_0'\rangle=-c_j$ for $j\ge1$. Consequently

~~~math
         \langle F,q^{\otimes3}\rangle
                  =\gamma H^{-3/2}(A_0^3-S_4).
~~~

After multiplying by $-1/(3\gamma)$ the limit in (3) for the forward error alone is $-(8-s)t^3e^{t^2}/24$. In reverse, the same computation uses the same Blaschke product by reciprocity, with $Y$ negated since the two endpoint predictors are interchanged. Subtracting gives (3).

## Translation and the residual on the frequency circle

Write $\partial=(T-T^{-1})/2$, $\Delta=T+T^{-1}-2I$, $R_0=(\partial-Y)\phi$. Taylor expansion of the [exact shift ratios](a-second-difference-bound-at-the-minimum-match-count.md#the-change-of-density-and-the-second-difference) to one more order gives

~~~math
 \begin{aligned}
    R_0&=\phi\left(\omega_+-\omega_-+\tfrac13(u^3-v^3)
                             -Ha+a^3/6\right)+O_{\ell^2}(H^2),
    \\ \Delta\phi&=(a^2-4H)\phi+O_{\ell^2}(H^2).
 \end{aligned}                                                       \tag{5}
~~~

Indeed outside the good set of that proof, both the original and translated masses are $O(H^4)$ by the eighth moments and the $O(H^2)$ second norm errors in the nonzero probabilities. On the good set substitute $(1+u^2-H)/2$ for $r$ and its reverse counterpart at that same cost. The forward log factor $\ln((r\pm u)/(1-r))$ becomes $\pm2u-2H\pm(2u^3/3+2Hu)$ up to $O(u^4+H^2)$, and the reverse uses the other sign. Halve the sum and exponentiate. This gives (5) including the boundary, where the linear $Y$ cancels against the bias errors in the first line.

For $k\sqrt H\to t$ we have in counting second norm

~~~math
                T^k\phi=\phi\exp(kY-\kappa k^2)+o(1).                \tag{6}
~~~

For $k\ge0$ restrict the starting point to $|Y|\le R\sqrt H$. The one-step approximation $T\phi=(1+Y)\phi+O_{\ell^2}(H)$ follows from (5) and the moment bounds. Iterate it using factors $1+Y-2j\kappa$ at step $0\le j<k$. Partial products stay bounded in terms of $R,t$ and the residuals cost $O_{R,t}(kH)=o(1)$ in second norm on this set. The log product differs from $kY-\kappa k^2$ by $o(1)$ there. Both tails outside the set vanish as $R$ increases by the increment of $Y$ and the exponential moment bounds. Reflection gives negative shifts.

Use the [circle density and residual](a-cubic-tolerance-at-two-shifts-and-the-whole-unit-translation-profile.md#a-differential-equation-on-the-frequency-circle) $Q=\sum|\widehat\phi|^2$ over phases and cosets of $\mathbb Z$ in the order, $`R_Q=\kappa Q'+\sin\theta\,Q`$. All integrals on the circle use normalized Lebesgue measure. Parseval gives

~~~math
     \int R_Q\sin(k\theta)
            =\left\langle R_0,\frac{T^k-T^{-k}}2\phi\right\rangle .
~~~

By (3), (5), (6) it follows that

~~~math
       H^{-3/2}\int R_Q\sin(k\theta)
                \longrightarrow
                   \left(2t+(4/3+s/12)t^3\right)e^{-t^2}.             \tag{7}
~~~

To check the constants, after tilting the joint normal by $e^{t(U-V)}$ and normalizing, $U,V$ have means $t,-t$ and unchanged independent variances one. Thus the normalized expectation of $(U^3-V^3)/3-(U-V)+(U-V)^3/6$ is $2t+2t^3$. The factor from normalization and (6) is $e^{-t^2}$. Adding the two cubic bias errors gives (7). The moments needed in this substitution follow by the eighth moment bounds and exponential moments of the normalized $Y$.

## Testing the third moment of the residual

Set $x=\theta/\sqrt H$ on $[-\pi,\pi]$ and let $`p(x)\,dx`$ be normal probability of variance two. Under $Q$ the variable $x$ tends to this normal by (6), Parseval and rounding $t/\sqrt H$ to an integer. Indeed $\int(1-\cos\theta)Q=e=O(H)$, so rounding costs $o(1)$ in the characteristic function. We need uniform integrability of $|x|^6$.

By (5), $\Delta\phi=(Y^2-4H)\phi+o_{\ell^2}(H^{3/2})$. In fact on $|a|+|Y|\le H^{1/8}$ the replacement of $a^2$ by $Y^2$ costs $`O(H^{1/8}\|a-Y\|_{L^2(\nu)})`$ and outside that set its squared cost is $O(H^{4-4/8})$ by the eighth moments. Differencing once and using $TY-Y=-2\kappa$ gives

~~~math
      (T-I)\Delta\phi=(Y^3-12HY)\phi+o_{\ell^2}(H^{3/2}).
~~~

Indeed $T\phi-\phi=Y\phi+O_{\ell^2}(H)$ and the multiplier $Y^2-4H$ is $O(H^{3/4})$ on $|Y|\le H^{3/8}$. The tails against $\phi$ and $T\phi$ are smaller than any power by the subgaussian bounds. The increment of $Y^2$ is $-4\kappa Y+4\kappa^2$, giving the other linear term. Consequently

~~~math
   H^{-3}\int |2\sin(\theta/2)|^6Q
           \longrightarrow \int (x^3-12x)^2 p(x)\,dx=120 .
~~~

The limiting sixth moment of $2\sin(\theta/2)/\sqrt H$ is therefore the sixth moment of its weak limit. Uniform integrability follows, and transfers to $x$ by comparison of absolute values on $[-\pi,\pi]$.

The signed measures $H^{-3/2} R_Q$ in variable $x$ have bounded variation and uniformly small absolute tails even when multiplied by $1+|x|^3$. This follows by Cauchy–Schwarz from $\int R_Q^2/Q\ll H^3$ in the [circle calculation](a-cubic-tolerance-at-two-shifts-and-the-whole-unit-translation-profile.md#a-differential-equation-on-the-frequency-circle). Thus (7) identifies their weak limit, also against continuous tests of at most cubic growth,

~~~math
          \left[x-\left(\tfrac16+\tfrac{s}{96}\right)
                                 (x^3-6x)\right]p(x)\,dx.             \tag{8}
~~~

Indeed the measures are odd, rounding again costs $o(1)$, and the sine transform of $(x^3-6x)p(x)$ is $-8t^3e^{-t^2}$. Every subsequential limit has the indicated Fourier transform.

Let $B_2=8e-2(1-C_2)$. Testing (8) by $\sin\theta/\sqrt H$ gives

~~~math
      2e-B_2/4-\kappa(1-e)=2H^2+o(H^2).
~~~

The left side is $\int R_Q\sin\theta$ by integration by parts. Since $e=H+O(H^2)$ and $B_2=12H^2+O(H^3)$ by the cubic tolerance, this proves the first assertion of (2).

Let $P$ be the [wrapped Gaussian](a-cubic-tolerance-at-two-shifts-and-the-whole-unit-translation-profile.md#absolute-summability-of-the-errors) with coefficients $C_1^{j^2}$ and write $`R_P=\kappa P'+\sin\theta\,P`$. The variance before wrapping is $\sigma^2=-2\ln C_1=2H+2H^2+o(H^2)$. On the line the residual divided by the Gaussian density is $\sin\theta-\kappa\theta/\sigma^2$. Hence $H^{-3/2}R_P$ in the scaled variable has limit $`(2x-x^3/6)p(x)\,dx`$ with the same tail bounds by Gaussian moments. It follows that

~~~math
      H^{-3/2}(R_Q-R_P)\ \longrightarrow -\frac{s}{96}(x^3-6x)p(x)\,dx.                 \tag{9}
~~~

In particular, with $q=1-\cos\theta$, testing by $q\sin\theta/H^{3/2}$ gives

~~~math
      H^{-3}\int q\sin\theta\,(R_Q-R_P)\longrightarrow -s/4.
~~~

The test converges locally uniformly to $x^3/2$ and is bounded by $C|x|^3$. On the other hand integration by parts gives the integral before scaling as

~~~math
      (2+2\kappa)\int q^2(Q-P)-\int q^3(Q-P)
                      =(1+\kappa)D+o(H^3),
~~~

since the masses and first coefficients match, $\int q^2(Q-P)=D/2$ and the scaled sixth moments match in the limit. This proves (2).

## A single coefficient at all shifts

Write $a_j'=C_j-C_1^{j^2}$ and $r=R_Q-R_P$. For each fixed $L>0$, uniformly over $2\le j\le L/\sqrt H$, equation (9) gives

~~~math
     \int r(\sin(j\theta)-j\sin\theta)
                 =\frac{S_4}{12}(j^3-j)e^{-Hj^2}
                        +o_L(H^3 j^3).                              \tag{10}
~~~

Indeed divide the test by $H^{3/2}(j^3-j)$, giving an absolute bound $C|x|^3$. On a subsequence with $j\sqrt H\to t>0$ it tends locally uniformly to $(\sin(tx)-tx)/t^3$. At $t=0$ the limit is $-x^3/6$, including bounded $j$. The sine transform just computed gives (10). Subsequence extraction also removes the need for a specified limit $s$.

Integration by parts now gives

~~~math
      a_{j-1}'-a_{j+1}'+jD-2\kappa j a_j'
            =\frac{S_4}{6}(j^3-j)e^{-Hj^2}+o_L(H^3 j^3).
~~~

The proposed correction $p_j=D j^2(j^2-1)C_1^{j^2-4}/12$ satisfies the same equation to the stated accuracy. To see this set $b=-\ln C_1=H+O(H^2)$ and $F(j)=j^4-j^2$. Expanding $e^{-b(1\pm2j)}$ to first order gives

~~~math
 \begin{aligned}
   &F(j-1)e^{-b(1-2j)}-F(j+1)e^{-b(1+2j)}
                                  -2\kappa jF(j)
   \\ &\qquad=-8j^3-4j+(4b-2\kappa)jF(j)+O_L(Hj^3+H^2 j^6)
                               =-8j^3-4j+o_L(j^3).
 \end{aligned}
~~~

Multiply by $D C_1^{j^2-4}/12$ and add $jD$, using $j(1-C_1^{j^2-4})=O(H j^3)$ and (2). This proves the assertion. Since $a_1'=p_1=0$ and $a_2'=p_2=D$, the maximum error through index $j+1$ is at most $1+2\kappa j$ times its previous value plus $o_L(H^3j^3)$. The product of these factors is bounded in terms of $L$. Thus

~~~math
          |d_j|=o_L(H^3 j^4)\qquad(2\le j\le L/\sqrt H).
~~~

Finally the [absolute summability proof](a-cubic-tolerance-at-two-shifts-and-the-whole-unit-translation-profile.md#absolute-summability-of-the-errors) gives, for $U_0=Q-P$,

~~~math
      \|U_0\|_1\ll H,\quad \|U_0'\|_2^2\ll H^{1/2},
               \qquad \|r\|_1\ll H^{3/2},\quad \|U_0\|_\infty\ll\sqrt H .
~~~

We also have $`\|U_0'\|_1\ll\sqrt H`$. Indeed on $[0,\pi]$ multiply $`\kappa U_0'+\sin\theta\,U_0=r`$ by the sign of $U_0$ and integrate, obtaining $`\int |\sin\theta\,U_0|\ll H^{3/2}`$ there by the endpoint bound. Use evenness on the other half and the equation again. Consequently

~~~math
    \sup_{j>L/\sqrt H}|a_j'|\ll H/L,\qquad
    \sum_{j>L/\sqrt H}|a_j'|\ll\sqrt{H/L}
~~~

by integration by parts and by Cauchy–Schwarz with Parseval on the derivative, respectively. The proposed correction has tails $O(H e^{-cL^2})$ in supremum and $O(\sqrt H e^{-cL^2})$ in sum. Letting $L$ tend to infinity proves (1). The argument identifies a necessary signed correction even though the cubic bias errors are not negligible. It does not exclude the required profile for arbitrarily small positive log measures.
