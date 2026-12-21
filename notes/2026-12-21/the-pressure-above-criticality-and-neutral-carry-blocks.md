# The pressure above criticality and neutral carry blocks

## A bound down to smaller tilts

Use the [collision estimate with total log measure](a-uniform-collision-error-at-small-total-log-measure.md#statement). Thus $P$ is the minimal polynomial of a nontorsion algebraic unit, $Q=P^j$ for any $j\ge1$, $h=\ln M(Q)$ and $D=\deg Q$. For Haar characters of $\mathbb Z[X]/(Q)$ write $y_i$ for the turn at $X^i$, $`\|y_i\|`$ for its distance to the nearest integer, and

~~~math
 \mathcal P(t)=\lim_n\frac1n\ln
     \mathbb E\exp\left(t\sum_{i=0}^{n-1}\cos(2\pi y_i)\right),
       \qquad d_Q(t)=\mathcal P(t)-t+h \qquad(t\ge0).
~~~

Put $J=\ln(1/h)$ and $`L=\ln(1/\max\{h,\mathcal P(h)/h\})`$. Uniformly as $h\to0$ we have $L\to\infty$ by [the repeated-root argument](a-uniform-collision-error-at-small-total-log-measure.md#the-critical-pressure-with-repeated-roots), and $L\le J$.

There are absolute constants $c,C>0$ such that for sufficiently small $h$,

~~~math
        \boxed{\displaystyle
           0\le d_Q(t)\le \frac{C h}{L}\exp(-cLt/h)
                       \qquad(t\ge C hJ/L).}                         \tag{1}
~~~

Thus for every fixed $A>0$, $d_Q(t)\le h^A$ once $t\ge C_A hJ/L$. This reaches every fixed power at a tilt $o(h\ln(1/h))$ without a hypothesis on the angular distribution. At a Salem number with $j=1$, $L=J$ for small $h$ by the [quadratic critical pressure](the-critical-pressure-from-the-return-at-one-quarter-of-the-crossing.md#a-real-conjugate-carrying-all-the-expansion). In that case (1) is uniform in the entire unbounded range $t/h\ge C$. The [real return bound](a-cubic-error-for-returns-at-an-expanding-real-conjugate.md#a-bound-to-every-fixed-order) gives better individual exponents for fixed ratios.

With at least one neutral root, for each **fixed** $Q$ we also have

~~~math
  \boxed{\displaystyle d_Q(t)\le C_{Q,A}\exp(-At)
                    \quad\text{for every }A>0,\ t\ge0.}              \tag{2}
~~~

We give an effective block bound, including neutral Jordan blocks. It concerns the full entropy of the carries. Unlike (1), it has no smallness requirement on $h$. Both bounds permit a positive defect at every finite $t$.

## Charging the entropy of frequent predictions directly

For any law of a character and width $n$ put
$`U_n=\mathbb E\sum_{i<n}\|y_i\|^2`$ and let $C_n$ be all the integer carries $Q(S)y$ on fitting rows of the centered lifts in $[0,n)$, where $S$ is forward shift. We claim, for powers of two $n$,

~~~math
       \mathsf H(C_n)\le O_Q(\ln^2(2n))+
          C\frac{hU_n}{L}\left(J+\ln\frac{en}{U_n}\right).            \tag{3}
~~~

Energy times the logarithm is taken as zero at zero energy. The coefficient of $J$ in [the preceding estimate (13)](a-uniform-collision-error-at-small-total-log-measure.md#from-the-interior-bound-to-the-collision-rate) improves by a factor $L$.

Use the interior experiment of that proof through [the prediction estimate (12)](a-uniform-collision-error-at-small-total-log-measure.md#predicting-a-rare-carry). Recall the notation on an interior interval of an enlarged window of length $w$ and expected energy $U$. Given the first observations $A'$ and all earlier lifted carries, the residual $R_i$ of the next integer carry has conditional probability $p_i$ of being nonzero, and $e_i$ is the conditional probability that the chosen lift misses its indicated interval. The second observations $Z$ allow estimation of $R_i$ with conditional error probability at most $e_i+h^8$. The sums of $\mathbb E R_i^2$ and $\mathbb E e_i$ are respectively $O(hU)$ and $O(h^8 U)$. The total conditional information from $Z$ is $O(mhU)$, where $m\ll J/L$.

Consider histories with $p_i>h$. Write $H_2$ for binary entropy. Estimating just the indicator of $R_i\ne0$ from $Z$ leaves entropy at most

~~~math
                (e_i+h^8)\ln\frac e{e_i+h^8}
                       \le (1+8J)(e_i+h^8).
~~~

Indeed the conditional entropy is bounded by that of the binary estimation error, and $H_2(v)\le v\ln(e/v)$ with increasing right side up to one. If $e_i+h^8>1$ use the trivial $\ln 2$ bound. The total probability of these histories summed over sites is at most $\sum_i\mathbb E p_i/h=O(U)$ by (11) there. Thus the sum of the residual binary entropies here is $O((1+J)h^8U)$. Adding the conditional informations shows

~~~math
         \sum_i\mathbb E[\mathbf 1_{p_i>h}H_2(p_i)]\ll m h U .
~~~

For $p_i\le h$ keep the argument of (12) there. The histories with $e_i>h$ cost $O(h^7 U)$ and the remaining sum of $H_2(p_i)$ costs $O((hU/L)\ln(ewL/(hU)))$. The nonzero values, the first observations and the conversion to centered carries cost $O_Q(\ln(2w))+O(mhU)$ by the same proof. This proves the interior version of (3). Sum over [the bounded-overlap intervals](a-uniform-collision-error-at-small-total-log-measure.md#from-the-interior-bound-to-the-collision-rate) exactly as in that argument.

Give the character the law tilted by the exponential defining $\mathcal P(t)$. Its relative entropy to Haar is at least $nh-\mathsf H(C_n)-O_Q(1)$ by the cell volume bound. Using $`1-\cos(2\pi y)\ge8\|y\|^2`$ and (3) then gives

~~~math
           d_Q(t)\le\sup_{0\le u\le1/4}
                 \left( C_1\frac{hu}{L}(J+\ln(e/u))-8tu\right).
~~~

Once $t\ge C hJ/L$, the term $C_1 h u J/L$ is at most $4tu$. Maximizing the remaining two terms proves (1), with nonnegativity from the small box bound.

## A neutral root and the energy needed in a long interval

Fix $Q$ with a unit-circle root and put $`\tau=1/\|Q\|_1`$, where the norm sums absolute coefficients. A nonzero carry requires a site with $`\|y_i\|\ge\tau`$. Call such a site large. The [simple Salem recursion](neutral-returns-and-the-terminal-slope.md#a-bound-from-the-recurrence) extends to every multiplicity as follows. For fixed sufficiently large $K=K_Q$ define

~~~math
            R_0=2D+1,\qquad R_{l+1}=\lceil e^{K R_l}\rceil.
~~~

At each large site we have

~~~math
          \sum_{|i-a|\le R_l}\|y_i\|^2\ge 2^l\tau^2
                       \qquad(\|y_a\|\ge\tau).                       \tag{4}
~~~

We include a proof because estimating a neutral mode by the size of its value at a single distant time can fail for a nontrivial Jordan block.

Take $a=0$ and let $v_i$ be centered lifts. Suppose there is no large site on $L<|i|\le R$, where $L\ge 2D+1$ and $R\ge10L$. Suppose also the energy on $[-R,R]$ is at most $E$, with $E\ge1$. We show

~~~math
                           R\le E e^{C_Q L}.                           \tag{5}
~~~

Let $A$ be the real companion matrix taking a state $V_i=(v_i,\ldots,v_{i+D-1})^{\mathsf T}$ to $V_{i+1}$ for the exact recurrence. Since $Q$ is monic with unit constant, $A$ and its inverse are integral. In general $V_{i+1}=A V_i+e_D c_i$ with $c_i$ the integer carry and $e_D$ the last basis vector. The carries vanish on rows wholly in either of the two outer intervals by the definition of a large site.

Take $i_-=-L-D$ and $i_+=L+1$. The state $V_{i_-}$ has a homogeneous backward orbit for at least $\lfloor R/2\rfloor$ steps, and $V_{i_+}$ a homogeneous forward orbit of the same length. Each has total squared state norm at most $D E$ over those steps. On projecting onto a neutral generalized eigenspace and removing the unit scalar rotations, each coordinate is a polynomial of degree at most $D-1$ in the step index. For such a polynomial $p$,

~~~math
     |p(0)|^2\ll_D \frac1M\sum_{s=0}^{M-1}|p(s)|^2\qquad(M\ge D).
~~~

Indeed the Gram matrix of $1,s/M,\ldots,(s/M)^{D-1}$ in discrete mean converges to a positive definite integral Gram matrix, and the remaining finitely many matrices are positive definite. Thus both states have norm $O_Q(\sqrt{E/R})$ on the entire neutral space.

Put $m=i_+-i_-$ and $w=V_{i_+}-A^m V_{i_-}$. This is integral by the state updates, with norm $\le e^{C_Q L}$. Its projection onto the neutral generalized eigenspaces has norm $O_Q((1+L)^D\sqrt{E/R})$. If $w\ne0$, its projection at **each** root of $P$ is nonzero. Indeed the spectral projectors onto the generalized eigenspaces are polynomials in $A$ with coefficients in the splitting field, obtained by the Chinese remainder theorem on the powers of the distinct linear factors. They permute transitively under Galois action because $P$ is irreducible, and sum to the identity. Fix a neutral projector. Any nonzero entry of its product with $w$ has magnitude at least $e^{-C'_Q L}$ by clearing fixed denominators, taking the algebraic norm and bounding all other conjugates. This proves (5) if $w\ne0$.

If $w=0$, propagate $V_{i_-}$ by the real homogeneous recurrence through the middle to $V_{i_+}$. The resulting state at zero is congruent to $V_0$ modulo $\mathbb Z^D$. Its contracting and neutral components propagated from the left and its expanding component propagated from the right have total norm $O_Q((1+L)^D\sqrt{E/R})$. For the contracting component at the left use the fact that the backward orbit stays bounded over $\lfloor R/2\rfloor$ steps, hence its initial size on this component is $O_Q(\sqrt E e^{-c_Q R})$. Apply the reversed argument on the expanding component at the right. Since $`\|y_0\|\ge\tau`$, this proves (5) also in this case.

For the induction in (4), suppose the estimate fails at $R_{l+1}$. Take $L=3R_l$, $R=R_{l+1}-R_l$ and $E=1+2^{l+1}\tau^2$. For large enough $K_Q$, (5) would be violated if there were no large site on this outer region. Its radius-$`R_l`$ interval and the one at zero are disjoint and fit inside the original interval. The preceding lower bound on each contradicts failure. The case $l=0$ is immediate.

## What the neutral constraint gives in entropy

For any law of the orbit divide the carry rows into blocks of size $B=R_l+D+1$. A nonzero block has a large site within it or the next $D$ sites. Selecting the largest residue class of such block indices modulo four gives disjoint radius-$`R_l`$ intervals, apart from at most a constant number near the ends. By (4) the expected number of nonzero blocks is at most $C_Q 2^{-l}U_n+O(1)$. Each nonzero block has at most $`(2\|Q\|_1+1)^B`$ possible carry strings. Consequently for fixed $l$ and $u=U_n/n$,

~~~math
          \frac{\mathsf H(C_n)}n
             \le C_Q 2^{-l} u\left(B+l+\ln(e/u)\right)+o_n(1).       \tag{6}
~~~

Here the remainder is uniform in $u$ at fixed $Q,l$. One may append deterministic zero indicators up to $n$ blocks before applying concavity to the binary costs, and use the bound $v\ln(e/v)$ at their mean. Equivalently the cost of the indicators is at most $(s/n)\ln(en/s)$ per site when $s$ is their expected count.

Use the same tilted source as for (1) and subtract $8tu$ on the right of (6). For $t\ge C'_Q 2^{-l}(B+l+1)$ this proves $d_Q(t)\le C_Q 2^{-l}\exp(-c_Q 2^l t)$. Taking $l$ large at fixed $Q$ gives (2). The estimate also holds for the limiting defect with collision weight $|\cos(\pi y)|^{2t}$ in place of $\exp(-t(1-\cos(2\pi y)))$ at positive integer $t$, since $|\cos(\pi y)|^{2t}\le\exp(-t(1-\cos(2\pi y))/2)$ and one can apply (2) at $t/2$.

The limitation is quantitative. To get $d_Q(t)=0$ beyond a finite threshold from an entropy estimate, one would need an upper bound linear in $u$ with a bounded coefficient as $u\downarrow0$. In (6) increasing $l$ suppresses the logarithm but the cost of the strings inside each block increases. The exclusion of a single bounded-energy defect in an arbitrarily long interval does not remove that cost.
