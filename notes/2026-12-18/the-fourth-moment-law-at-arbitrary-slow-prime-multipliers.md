# The fourth moment law at arbitrary slow prime multipliers

Let $p$ be prime, $Q=\ln p$, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$. Let $B_r$ be independent fair bits. Use signs $X_r=2B_r-1$ and write
~~~math
  Y_j=\sum_{r=0}^{j-1}B_r x^r,\qquad
  s_j=\mathsf H(Y_j),\quad i_j=s_j-s_{j-1},\quad b_j=s_j/j,
  \qquad s_0=0.
~~~
All entropies are in nats. Given $Y_{k+1}$ form the conditional table of $(B_0,B_k)$. Keep it if every row and column has probability at least $1/16$. Set
~~~math
 \begin{aligned}
  D_k&=\mathbb E\left[\mathbf1_{\{\mathrm{kept}\}}
          \mathop{\mathrm{Cov}}(X_0,X_k\mid Y_{k+1})^2\right],
  \\ B_T(z)&=2Q-\sum_{1\le k\lt T} kD_k z^k,\qquad 0\le z\le1 .
 \end{aligned}
~~~
Here $T$ can be a positive integer or infinity. The argument $z$ distinguishes $B_T(z)$ from the bits. All results hold also if every table is kept. [Four integer counts for each coefficient](an-exact-tauberian-test-at-one-original-prime-and-one-multiplier.md)

## A sharp bound at a hard cutoff

**Theorem.** For $L\to\infty$, uniformly over all primes and nonzero multipliers, with $T=\lceil LQ\rceil$,
~~~math
          \frac{L}{Q}B_T(1)\ge4-o(1).                                  \tag{1}
~~~
Equivalently the first moment through $k=T-1$ is at most $(2-(4-o(1))/L)Q$.

Call $x$ eligible if its order is at least $n$. Let **uniform growth** mean that there is a $\delta>0$ giving at least $e^{\delta n}$ distinct subset sums of the first $n$ powers at every sufficiently large prime and every eligible multiplier. Define
~~~math
    C(L)=\liminf_{p\to\infty}\ \min_{x\ \mathrm{eligible}}
                            \frac{L}{Q}B_{\lceil LQ\rceil}(1).
~~~
Then
~~~math
          \lim_{L\to\infty} C(L)=
           \begin{cases}
               +\infty & \text{under uniform growth},
               \\ 4 & \text{if uniform growth fails}.
           \end{cases}                                                \tag{2}
~~~
In particular a fixed positive improvement on $4$ along any unbounded sequence of $L$ would prove uniform growth. In the second case the upper estimate applies to every sufficiently large real $L$, with the prime tending to infinity at each fixed $L$.

## An Abel weight

Put
~~~math
     E(\lambda)=\liminf_{p\to\infty}\ \min_{x\ \mathrm{eligible}}
                 \frac{B_\infty(\exp(-\lambda/Q))}{Q}.
~~~
We prove
~~~math
  \liminf_{\lambda\downarrow0}\frac{E(\lambda)}{\sqrt\lambda}
                 \ge\frac{16}{3},\qquad
  \limsup_{\lambda\downarrow0}\frac{E(\lambda)}{\sqrt\lambda}
                 \le4\sqrt2\quad\text{if uniform growth fails}.          \tag{3}
~~~
Under uniform growth the ratio tends to infinity. Closing the difference between the two constants in (3) remains open. The [earlier Abel limit](the-sharp-saving-below-twice-the-log-prime-in-the-covariance-moment.md#the-abel-limit) uses a parameter varying with the prime at the scale of the known lower bound for Mahler measure. Here the parameter may tend to zero arbitrarily slowly.

## The averaged fourth moment law

Define the posterior means of the end signs and the deficit in a covariance tail by
~~~math
  U_j=\mathbb E(X_0\mid Y_j),\qquad V_j=\mathbb E(X_{j-1}\mid Y_j),
       \qquad L_j=2i_j-\sum_{k\ge j}D_k .
~~~
We recall three inputs. First $i_j$ is the information of either end bit about $Y_j$, since removing that bit gives a translated copy of a shorter word up to an invertible scaling. The $i_j$ decrease by data processing and $\sum_{j\ge1}i_j=Q$ by convergence to uniform at fixed $p$. The [fourth moment deficit estimates](the-fourth-moment-deficit-and-the-covariance-window-at-a-fixed-left-end.md#two-estimates-valid-at-every-prime) give
~~~math
      i_j^2\ll L_j\le 2i_j,\qquad
      B_\infty(1)=\sum_{j\ge1}L_j\asymp\sum_{j\ge1}i_j^2
                             \ge \frac{s_n^2}{n}.                       \tag{4}
~~~
Second, the [fourth order expansion (4)](the-sharp-saving-below-twice-the-log-prime-in-the-covariance-moment.md#the-fourth-order-term-over-a-whole-tail) gives, uniformly as $b_j\to0$,
~~~math
             L_j=\tfrac16\mathbb E(U_j^4+V_j^4)
                            +O\big(b_j^3\ln^2(1/b_j)\big).              \tag{5}
~~~
Third, the [subgaussian estimate (5)](the-cost-of-unbalanced-first-and-last-bit-tables.md#a-subgaussian-bound-for-the-first-sign) gives $\mathbb E(U_j^6+V_j^6)\ll b_j^3$.

**Averaged law.** Consider any sequence with $\epsilon\downarrow0$ satisfying
~~~math
                         \sum_{j\ge1}i_j^2=O(Q\epsilon).                 \tag{6}
~~~
For every fixed $0<\delta<A$ we have
~~~math
 \begin{aligned}
 \sum_{\delta Q/\epsilon\le j\le A Q/\epsilon}
   \big(|\mathbb E U_j^4-12i_j^2|+|\mathbb E V_j^4-12i_j^2|\big)
                  &=o(Q\epsilon),
 \\ \sum_{\delta Q/\epsilon\le j\le A Q/\epsilon}|L_j-4i_j^2|
                  &=o(Q\epsilon).
 \end{aligned}                                                         \tag{7}
~~~
The second line follows from the first by (5), since $b_j\le\epsilon/\delta$ there. We work directly at the prime. The key is to allow the linear space used for predicting the end bits to change with the width, and to bound the information cost of all changes together.

## A sequence of projections

Set $N=\lceil A Q/\epsilon\rceil$ and $w=4\ln(1/\epsilon)$. At width $j\le N$ use the lattice
~~~math
          \Lambda_j=\left\{v\in\mathbb Z^j:
                           \sum_{r\lt j}v_r x^r=0\bmod p\right\}.
~~~
Among primitive sublattices $M\subseteq\Lambda_j$ minimize
$`\ln\det M-w\mathop{\mathrm{rank}}M`$, taking largest rank at a tie. Here $\det$ means covolume in the span, with determinant one at rank zero. Existence follows by discreteness of squared covolumes at each rank. Write $M_j$ for the minimizer, $S_j$ for its real span and $\Pi_j$ for the orthogonal projection onto $S_j^\perp$. Put $k_j=j-\dim S_j$. At width zero take zero spaces. Primitivity means $M_j=\Lambda_j\cap S_j$.

We use the [slope comparison for sublattices and consecutive widths](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-sublattice-and-its-two-gaussian-estimates). Every rank-$`r`$ orthogonal quotient of $M_j$ by a primitive sublattice has determinant at most $e^{wr}$ by comparison with its kernel. Every positive rank-$`r`$ sublattice of $\Gamma_j=\Pi_j\Lambda_j$ has determinant greater than $e^{wr}$ by comparison with its saturated inverse image and the tie rule. The spaces are rational, so the projections of the integer lattices are lattices in their spans.

Both embeddings by padding with zero, at either end, send $S_{j-1}$ into $S_j$. Indeed they send $\Lambda_{j-1}$ into $\Lambda_j$. A nonzero projected image of $M_{j-1}$ off $S_j$ would be a rank-$`r`$ sublattice of $\Gamma_j$ obtained by contraction from a rank-$`r`$ orthogonal quotient of $M_{j-1}$, contradicting the two bounds. Here the kernel is primitive and the rank agrees with the dimension of the image by rationality. Iteration permits embedding on any contiguous set of sites.

### The entropy cost of a changing projection

Write $B^{(j)}$ for the vector of the first $j$ bits and put
~~~math
          Z_j=\Pi_j B^{(j)},\qquad E_j=\mathsf H(Z_j\mid Y_j).
~~~
Use $E_0=0$. For either end $t=0,j-1$, put
~~~math
          \widetilde i_{j,t}=\mathsf I(X_t;Y_j,Z_j)\ge i_j .
~~~
We claim for each of the two choices of end that
~~~math
           \sum_{j=1}^N(\widetilde i_{j,t}-i_j)\ll Ne^{-w}.              \tag{8}
~~~

Here is a conditional entropy estimate used twice. Suppose a random projection of independent fair bits onto an $r$-dimensional subspace lies, given some data, in one translate of a sublattice of $\Gamma_j$ of rank at most $r$. Its conditional entropy is $O(r e^{-w})$. In fact compare the conditional law on this translate to weights proportional to
~~~math
                     \exp(-\|z-\mu\|^2/(2e^w)),
~~~
where $\mu$ is the unconditional mean of the projection. The mean squared distance to $\mu$ is $r/4$. A translated Gaussian sum is at most the centered one by projection onto the span and Poisson summation. After scaling the lattice by $e^{-w}$ all its sublattices have determinant at least one. Thus [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19) bounds the logarithm of the normalizing sum by $-r\ln(1-\exp(-c e^w))$ for an absolute $c>0$. Nonnegativity of relative entropy and averaging give the claim. It also applies to the zero lattice.

Conditional on $Y_N$ the projected word lies in one translate of $\Gamma_N$, so $E_N\ll Ne^{-w}$. For the last sign let $\iota$ pad on the right and put
~~~math
             W_j=(\iota^{-1}S_j)\cap S_{j-1}^{\perp}
                     \subseteq\mathbb R^{j-1}.
~~~
Conditioning on the last bit gives
~~~math
   \widetilde i_{j,j-1}-i_j=E_j-E_{j-1}+R_j,\qquad
   R_j=E_{j-1}-\mathsf H(\Pi_j\iota B^{(j-1)}\mid Y_{j-1}).
~~~
Indeed after that bit is known its two contributions can be subtracted. By the embedding property, $\Pi_j\iota B^{(j-1)}$ is a function of $Z_{j-1}$. Its kernel on $S_{j-1}^\perp$ is $W_j$. Thus $R_j$ is the conditional entropy of the projection of $B^{(j-1)}$ onto $W_j$ given $Y_{j-1}$ and $\Pi_j\iota B^{(j-1)}$. To see the coset condition, subtract any two words with those same data. Their difference belongs to $\Lambda_{j-1}$ and its projection off $S_{j-1}$ lies in $W_j$. The two projections onto $W_j$ therefore differ by an element of $\Gamma_{j-1}\cap W_j$. The preceding estimate gives
~~~math
       R_j\ll e^{-w}\dim W_j,\qquad
       \dim W_j\le\dim S_j-\dim S_{j-1}.
~~~
The dimensions sum to at most $N$, proving (8) by telescoping. For the first sign pad on the left and divide the shorter modular sum by $x$ after subtracting the first bit. The proof is unchanged.

### An entropy upper bound by a lattice determinant

Put
~~~math
                     P_j=\ln\det M_j+w k_j,\qquad P_0=0 .
~~~
Then for large $w$,
~~~math
                  s_j\le P_j,\qquad P_j-P_{j-1}\le w .                 \tag{9}
~~~
The increment bound follows by using the padded $M_{j-1}$ as a candidate. It is primitive in $\Lambda_j$ by restriction to the shorter word.

To prove the first bound write $\overline M_j=S_j\cap\mathbb Z^j$. This may be larger than $M_j$. The projected lattice $\Delta=\Pi_j\mathbb Z^j$ has determinant $1/\det\overline M_j$, by extending a basis of $\overline M_j$ to an integral basis and projecting. Choose $k_j$ independent columns of $\Pi_j$ generating a sublattice $\Delta_0$ of $\Delta$, and add independent uniform noise $Z$ in their centered half-open parallelepiped. Every point is covered by at most $[\Delta:\Delta_0]$ translates of that parallelepiped by points of $\Delta$. Consequently, with $h$ denoting differential entropy in the projected space,
~~~math
        \mathsf H(Z_j)+\ln\det\Delta_0
              \le h(Z_j+Z)+\ln[\Delta:\Delta_0].
~~~
Indeed given $Z_j+Z$ there are at most that many possible values of $Z_j$. The covariance of $Z_j$ on this space is $I/4$, and that of $Z$ is at most $I/12$ since the sum of the outer products of all projected coordinate columns is the identity there. The Gaussian maximum entropy bound gives $h(Z_j+Z)\ll k_j$. Thus $\mathsf H(Z_j)\le\ln\det\overline M_j+O(k_j)$, also valid for the trivial projection. At fixed $Z_j$ the possible residues differ by images of $\overline M_j$ under modular evaluation, whose kernel there is $M_j$. Adding $\ln[\overline M_j:M_j]$ bounds the remaining entropy. This yields $s_j\le\ln\det M_j+O(k_j)$, proving (9).

### Predicting each end sign

For $t=0$ or $j-1$ define
~~~math
  \rho_{j,t}=(\Pi_j)_{tt},\qquad
  W_{j,t}=\sum_{r\lt j}(\Pi_j)_{tr} X_r,\qquad
  \widetilde U_{j,t}=\mathbb E(X_t\mid Y_j,Z_j).
~~~
The linear predictor $W_{j,t}$ is measurable from $Z_j$, and its second moment and its correlation with $X_t$ are both $\rho_{j,t}$. Thus
~~~math
       \mathbb E(\widetilde U_{j,t}-W_{j,t})^2
          =\mathbb E\widetilde U_{j,t}^2-\rho_{j,t}
          \le 2\widetilde i_{j,t}-\rho_{j,t}.                            \tag{10}
~~~
The last bound follows from Pinsker against the fair bit. We show for each end that
~~~math
           \sum_{j=1}^N(2\widetilde i_{j,t}-\rho_{j,t})
                           \ll wQ\epsilon=o(Q).                        \tag{11}
~~~

By (6), (8) and $0\le i_j\le\widetilde i_{j,t}\le\ln2$,
$\sum_{j\le N}\widetilde i_{j,t}^2=O(Q\epsilon)$.
Indeed $Ne^{-w}=O(Q\epsilon^3)$. At most $O(Q\epsilon)$ widths have $\widetilde i_{j,t}>1/4$. While $S_j=0$, the whole word is revealed by $Z_j$, so those initial widths also number at most $O(Q\epsilon)$. Once $S_{j-1}$ is nonzero, its two embeddings span at least $\dim S_{j-1}+1$ dimensions, by considering the highest nonzero coordinate. Thus $k_j$ cannot increase after $S_j$ first becomes nonzero. Its maximum is at most the number of initial zero spaces, and at most $O(Q\epsilon)$ widths have $k_j\ne k_{j-1}$.

Now take a width with $k_j=k_{j-1}$ and $\widetilde i_{j,t}\le1/4$. Since the end sign is not determined by $(Y_j,Z_j)$, two words agreeing on both data differ at $t$. Their difference belongs to $M_j$ and has coordinate $\pm1$ there. Hence that coordinate maps $M_j$ onto $\mathbb Z$. Its kernel contains the copy of $M_{j-1}$ padded at this end and has the same rank by equality of codimensions. Primitivity gives equality of these lattices. The norm of the coordinate functional restricted to $S_j$ is $\sqrt{1-\rho_{j,t}}$. The perpendicular distance of a lattice vector with coordinate one from the span of the kernel is the reciprocal of this norm. Taking covolumes gives
~~~math
        P_j-P_{j-1}=-\tfrac12\ln(1-\rho_{j,t})
                    \le \tfrac12\rho_{j,t}+O(\widetilde i_{j,t}^2),
~~~
using $\rho_{j,t}\le2\widetilde i_{j,t}\le1/2$. On all exceptional widths use $P_j-P_{j-1}\le w$. Summing yields
~~~math
     \sum_{j\le N}\widetilde i_{j,t}
        \le s_N+O(Ne^{-w})\le P_N+O(Ne^{-w})
        \le \tfrac12\sum_{j\le N}\rho_{j,t}+O(wQ\epsilon),
~~~
proving (11).

Write $U_{j,t}=\mathbb E(X_t\mid Y_j)$, so the two choices give $U_j,V_j$. Conditional Pinsker gives
$\mathbb E(\widetilde U_{j,t}-U_{j,t})^2\le2(\widetilde i_{j,t}-i_j)$.
Equations (8), (10) and (11) prove for each end
~~~math
       \sum_{j\le N}
          \left(\mathbb E(U_{j,t}-W_{j,t})^2+
                                |2i_j-\rho_{j,t}|\right)=o(Q).          \tag{12}
~~~

### Fourth moments on the indicated range

Choose one integer $h$ in $[\delta Q/(4\epsilon),\delta Q/(2\epsilon)]$ with both augmented end informations $O_\delta(\epsilon)$. This is possible by averaging since $\sum_{j\le N}\widetilde i_{j,t}\le Q+O(Ne^{-w})$ for each end. For $j\ge\delta Q/\epsilon$ every coordinate lies at an end of some contiguous $h$-word. Restricting a vector of $S_j^\perp$ to this shorter interval gives a vector of $S_h^\perp$ by the embedding property. In the supremum defining a diagonal of a projection,
~~~math
           (\Pi_j)_{rr}=\sup_{0\ne v\in S_j^\perp}\frac{|v_r|^2}{\|v\|^2},
~~~
restriction can only increase the quotient when $v_r\ne0$. The diagonal is zero if the space is zero. Thus every diagonal is $O_\delta(\epsilon)$ by (10) at $h$.

In the range of (7), $\max_r|(\Pi_j)_{tr}|^2\le \rho_{j,t}\max_r(\Pi_j)_{rr}=O_\delta(\epsilon^2)$. Independence of the signs now gives
~~~math
         \mathbb E W_{j,t}^4
              =3\rho_{j,t}^2-2\sum_{r\lt j}(\Pi_j)_{tr}^4
              =3\rho_{j,t}^2+O_\delta(\epsilon^3).
~~~
The sixth moments of both $W_{j,t}$ and $U_{j,t}$ are $O_\delta(\epsilon^3)$, by the fair-sign exponential bound and the posterior subgaussian estimate, respectively. By Cauchy–Schwarz the total absolute error in replacing $\mathbb E U_{j,t}^4$ by $\mathbb E W_{j,t}^4$ is at most
~~~math
      O_\delta(\epsilon^{3/2})
      \left(N\sum_{j\le N}\mathbb E(U_{j,t}-W_{j,t})^2\right)^{1/2}
                           =o(Q\epsilon).
~~~
Also $|\rho_{j,t}^2-4i_j^2|\ll_\delta\epsilon|\rho_{j,t}-2i_j|$ on this range. Apply (12) and sum the fourth moment formula to finish (7).

## The hard cutoff lower bound

Put $\epsilon=1/L$ and $T=\lceil Q/\epsilon\rceil$. It suffices to consider sequences with $B_T(1)=O(Q\epsilon)$. These have (6) by (4). Also
~~~math
           B_T(1)\ge 2(Q-s_T),
~~~
since $D_k\le2(i_k-i_{k+1})$ by Pinsker and the information chain rule, so $\sum_{k<T}kD_k\le2(s_T-Ti_T)$. In particular $s_T=(1-O(\epsilon))Q$. The entropy in the first $\lceil\delta Q/\epsilon\rceil-1$ positions is $`O(\sqrt\delta\,Q)`$ by (6) and Cauchy–Schwarz. Thus on the integer interval $J=[\delta Q/\epsilon,Q/\epsilon]$ we have
~~~math
         \sum_{j\in J}i_j\ge(1-O(\sqrt\delta)-o(1))Q ,
~~~
where the rounding loses at most one increment. Here $Q\to\infty$ since $i_1=\ln2$ and (6) holds. Using (7) followed by Cauchy–Schwarz gives
~~~math
     B_T(1)\ge B_\infty(1)\ge\sum_{j\in J}L_j
          \ge 4\frac{(\sum_{j\in J}i_j)^2}{Q/\epsilon}-o(Q\epsilon).
~~~
Letting $\delta\downarrow0$ proves (1).

## The Abel lower bound

Use $\epsilon=\sqrt\lambda$ and consider sequences with $B_\infty(\exp(-\epsilon^2/Q))=O(Q\epsilon)$. Again (6) holds. Put $a=\epsilon^2/Q$ and $v_j=j e^{-aj}-(j-1)e^{-a(j-1)}$. Summation by parts gives
~~~math
     B_\infty(e^{-a})
               =\sum_{j\ge1}\left[2(1-v_j)i_j+v_j L_j\right].            \tag{13}
~~~
Indeed $\sum_{j\le k}v_j=k e^{-ak}$ and $|v_j|\le1$, so absolute convergence follows from $\sum kD_k\le2Q$. Each summand is nonnegative by $0\le L_j\le2i_j$.

For $j\le 2Q/\epsilon$, the derivative of $t e^{-at}$ gives
~~~math
                 v_j=1-2aj+O(a+a^2j^2).
~~~
Over $\delta Q/\epsilon\le j\le2Q/\epsilon$ the sum in (13) therefore equals
~~~math
           \sum_j\left(4i_j^2+\frac{4\epsilon^2 j}{Q}i_j\right)
                 +o(Q\epsilon),                                      \tag{14}
~~~
with the same range on the right, by (7) and $\sum L_j=O(Q\epsilon)$. At $j>2Q/\epsilon$, $v_j\le1-4\epsilon+O(\epsilon^2+a)$ since the derivative decreases while positive and stays nonpositive thereafter. Thus the summand is at least $(8-o(1))\epsilon i_j$, also when $v_j<0$.

Complete the square in (14),
~~~math
    4i^2+4\epsilon^2 j i/Q
      \ge8\epsilon i-4\left(\epsilon-\frac{\epsilon^2 j}{2Q}\right)_+^2
                   \qquad (i\ge0).
~~~
The sum of the subtracted terms over all positive integers $j$ is at most their integral from zero to infinity, equal to $(8/3)Q\epsilon$. The omitted early increments have sum $`O(\sqrt\delta\,Q)`$ as before. Since $\sum i_j=Q$, sending $\delta$ to zero gives the lower bound in (3). The minimizing profile of this quadratic estimate is linear down to zero. An improvement to the constant would require further control of the increments.

## Choosing the log measure under failure of uniform growth

If uniform growth holds, the [entropy and support comparison](an-exact-tauberian-test-at-one-original-prime-and-one-multiplier.md#from-entropy-to-the-number-of-distinct-sums) gives $s_n\gg n$ uniformly at eligible multipliers. Hence (4) gives $B_\infty(1)\gg Q$ there. This proves the divergence conclusions of (2) and (3).

Suppose uniform growth fails. Then nontorsion algebraic units exist with arbitrarily small positive log Mahler measure by the [inverse estimate (4)](counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md#transferring-the-largest-probability). Indeed the negative log of the largest atom is at most the log support size. We may arrange that every positive power generates the same field. To see this, when $\theta$ is such a unit and a positive power generates a proper subfield $F$ of $K=\mathbb Q(\theta)$, replace $\theta$ by the relative norm $\beta=N_{K/F}\theta$. This is a unit, and if $F=\mathbb Q(\theta^q)$ then $\beta^q=(\theta^q)^{[K:F]}$ shows it is nontorsion. The product formula for the norm at each embedding gives
~~~math
      [F:\mathbb Q(\beta)]\ln M(\beta)
          =\sum_{\sigma:F\hookrightarrow\mathbb C}\ln^+|\sigma\beta|
          \le\sum_{\tau:K\hookrightarrow\mathbb C}\ln^+|\tau\theta|
          =\ln M(\theta).
~~~
The degree strictly decreases, so this terminates. At the final unit $\gamma$ we have $\ln M(\gamma^m)=m\ln M(\gamma)$ for every positive integer $m$, by summing over the same embeddings. Hence for any small target $`H_*>0`$ and any tolerance $\eta>0$ one can choose a unit $\alpha$ with
~~~math
                 H_*\le H=\ln M(\alpha)\lt H_*+\eta .
~~~
Start with $\ln M(\gamma)<\eta$ and round $`H_*/\ln M(\gamma)`$ up to an integer.

## Reductions attaining the upper bounds

For each chosen unit take arbitrarily large eligible reducing primes by the [fixed-field prime argument](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-uniform-sum-over-the-degrees). Its polynomial is fixed before choosing the prime. We give the estimates along any sequence with $H\to0$ and the primes taken sufficiently large for the corresponding units. Write $d=\deg\alpha$ and
~~~math
      t_*=Q/H,\qquad e=d\ln(2+4t_*),\qquad
      t_0=\lfloor(Q-2e)/H\rfloor .
~~~
In particular we may require $e+1\le QH^4$ since $H,d$ are fixed for the prime selection.

For $j\le t_0$ the partitions agree at the unit and its reduction. Indeed the log norm of any nonzero difference at the unit is at most $d\ln j+(j-1)H<Q$, precluding a zero reduction. By the [native entropy and embedding bounds (6)](the-sharp-saving-below-twice-the-log-prime-in-the-covariance-moment.md#locating-the-mass-from-a-small-deficit),
~~~math
         H-O(H e^{-c/H})\le i_j\le b_j\le H+e/j\qquad(j\le t_0).
~~~
Consequently
~~~math
            Q-s_{t_0}\ll e+H+Q e^{-c/H}\ll QH^4.                       \tag{15}
~~~
The [matching reduction argument (10)](the-sharp-saving-below-twice-the-log-prime-in-the-covariance-moment.md#matching-reductions) gives
~~~math
                        B_\infty(1)=(4+o(1))QH .                       \tag{16}
~~~
For clarity, for $`\delta t_*\le j\le(1-\delta)t_*`$ with fixed $0<\delta<1/2$, we have $b_j/H\to1$ uniformly, so the [single-width fourth moment law (5)](the-sharp-saving-below-twice-the-log-prime-in-the-covariance-moment.md#why-the-coefficient-is-four) gives $L_j=(4+o(1))H^2$. At $`j<\delta t_*`$ sum $L_j\ll\min(1,(H+e/j)^2)$ by (1) of the [fourth moment deficit estimate](the-fourth-moment-deficit-and-the-covariance-window-at-a-fixed-left-end.md#two-estimates-valid-at-every-prime), giving $O(e+\delta QH)$. At $`(1-\delta)t_*<j\le t_0`$ the cost is $O(\delta QH+H^2)$, and beyond $t_0$ it is at most $2(Q-s_{t_0})$. Letting $\delta$ decrease proves (16).

For any integer $R>t_0$, summing the tails $D_k\le2(i_k-i_{k+1})$ gives
~~~math
    \sum_{k\ge R}kD_k
       \le 2(R i_R+Q-s_R)
       \le 2\left(1+\frac{R}{R-t_0}\right)(Q-s_{t_0}).                 \tag{17}
~~~
We used $i_R\le(s_R-s_{t_0})/(R-t_0)$. This bound allows cutoffs close to $`t_*`$.

For (2), at each large real $L$ choose the target $`H_*=(1+1/L)/L`$ and tolerance $L^{-3}$. Then $LH=1+1/L+O(L^{-2})$. With $T=\lceil LQ\rceil$ we have $T/(T-t_0)=O(L)$, so (15) and (17) make the omitted moment $O(LQH^4)=o(QH)$. By (16),
~~~math
                    \frac{L}{Q} B_T(1)=4+o(1).
~~~
There are arbitrarily large such primes at each fixed $L$, giving the second case of (2).

For (3), take $\epsilon=\sqrt\lambda$, target $`H_*=\epsilon/\sqrt2`$ and tolerance $\epsilon^2$. The weights $kD_k/Q$ have total $2+o(1)$ by (16) and concentrate at $`k/t_*=1`$. Indeed, for each fixed $0<\delta<1$, put $`j_-=\lfloor(1-\delta)t_*\rfloor`$ and $`j_+=\lceil(1+\delta)t_*\rceil`$. Since $i_{j_-}\sim b_{j_-}\sim H$, the unweighted covariance tail from $j_-$ is $(2+o(1))H$ by (1) of the fourth moment deficit estimate. The tail from $j_+$ is $o(H)$ by (17) divided by $j_+$. Applying this in an arbitrarily narrow fixed interval inside the given one and multiplying by the smaller index proves the concentration.

Above $`2t_*`$ the tail in (17) is $o(Q\epsilon)$. Below $`2t_*`$, $`(1-e^{-\epsilon^2 k/Q})/\epsilon=(\epsilon/H)(k/t_*)+O(\epsilon)`$ uniformly. Therefore
~~~math
 \begin{aligned}
 \frac{B_\infty(\exp(-\epsilon^2/Q))}{Q\epsilon}
    &=\frac{B_\infty(1)}{Q\epsilon}
           +\frac1Q\sum_{k\ge1}kD_k\frac{1-e^{-\epsilon^2 k/Q}}{\epsilon}
    \\ &=4H/\epsilon+2\epsilon/H+o(1)=4\sqrt2+o(1).
 \end{aligned}
~~~
Again the units can be chosen at every small $\lambda$, followed by arbitrarily large primes. This proves the upper bound in (3). The exact constant in (2) still permits failure of uniform growth, and no strict improvement on $4$ is proved here.

## Sharp Abel constant after a binary prefix test

The difference between the constants in (3) disappears on a smaller family that still decides uniform growth. At each prime take $r=\lfloor\sqrt n\rfloor$. Retain only eligible multipliers with at most $2^{r/4}$ distinct sums of the first $r$ powers. This test uses only binary sums. There are no exceptional primes in the lower bound below.

Fix $K>0$ and $\lambda\ge0$, let $T=\lceil KLQ\rceil$, and define
~~~math
     C_{K,\lambda}(L)=\liminf_{p\to\infty}
        \ \min_{x\ \mathrm{retained}}\frac LQ B_T(\exp(-\lambda/(L^2Q)))
~~~
with the empty minimum equal to infinity. Then
~~~math
 \lim_{L\to\infty} C_{K,\lambda}(L)=
    \begin{cases}
         +\infty & \text{under uniform growth},
         \\ \displaystyle\min_{u\ge1/K}(4u+2\lambda/u)
                            & \text{if uniform growth fails}.
    \end{cases}                                                        \tag{18}
~~~
In the second case the answer is $4/K+2\lambda K$ for $\lambda\le 2/K^2$ and $4\sqrt{2\lambda}$ otherwise. In particular a finite cutoff with $K=2$ and $\lambda=1$ already gives the exact Abel coefficient $4\sqrt2$ on this family.

Indeed there is a nonzero signed relation of width $r$. Remove monomials, adjust the sign and take a monic irreducible factor vanishing at $x$ modulo $p$. Its root $\alpha$ is a unit of degree $d\le r$ and $H\le(\ln r)/2$ by Jensen and Parseval. Every binary equality of width $r$ lifts to $\alpha$ since $d\ln r+(r-1)H=o(Q)$. It cannot be a root of unity. Such an order $a$ would be at least $n$, with $\varphi(a)\gg n/\ln\ln n$ by the [totient estimate used for small interval sums](the-fourth-moment-deficit-and-the-covariance-window-at-a-fixed-left-end.md#recovering-a-unit-from-a-small-interval-sum). Hence
~~~math
          (1-e^{-2H})/2\le\psi(\sqrt{1-e^{-2H}})\le b_r
                       \le(\ln2)/4 .
~~~
The middle inequality is the native entropy bound at that same link. Thus $H<(\ln2)/2$. Since $d\ln n=o(Q)$ the norm argument now transfers the whole word through $n$.

Consider any sequence $L,p\to\infty$ with the scaled expression bounded. Equation (4) forces $s_n/n=O(1/\sqrt L)$, so $H\to0$ by the same native lower bound. Also $H\gg(\ln n)^{-3}$ by Dobrowolski and finiteness. Therefore $`t_*=Q/H`$ satisfies
~~~math
                   d\ln(2+4t_*)+1=o(QH^4).
~~~
The proofs of (15) through (17) apply directly, including concentration of $kD_k/Q$ at $`k/t_*=1`$. By (16), $L H$ is bounded. Pass to a subsequence on which it tends to $u$. If $Ku<1$, the cutoff omits the concentration interval, contradicting boundedness. Thus $u\ge1/K$. The full deficit contributes $4u$ in the limit, and on the concentrating mass
~~~math
         L(1-e^{-\lambda k/(L^2Q)})\longrightarrow\lambda/u
                       \quad\text{when }k/t_*\to1 .
~~~
The omitted terms only increase the deficit, so the lower limit is at least $4u+2\lambda/u$. This proves the lower bound.

For the reverse direction under failure, fix first any $u>1/K$. At each large $L$ choose $H$ between $u/L$ and $u/L+L^{-2}$ by the norm and powering argument above. For this fixed unit at arbitrarily large reducing primes the prefix test holds by the embedding bound $rH+d\ln(2+4r)$ on log support. Now $`T/t_*\to Ku>1`$. Equation (17) bounds the omitted mass by $o(Q/L)$. Inside the cutoff the scaled exponential loss is bounded, so concentration gives equality with $4u+2\lambda/u$. Take the infimum over $u>1/K$, which gives the same answer as the closed minimum. Under uniform growth divergence follows already from (4).

The same formula holds with a rational argument and normalization if desired. At integer $L$ take $K,\lambda$ positive rational, replace $Q$ throughout the finite expression by $Q'=\sum_{a=1}^p 1/a$, and use $z=1-\lambda/(L^2 Q')$. At fixed $L$ one has $Q'/Q\to1$. For the cutoff, squeeze between $K-\eta$ and $K+\eta$ with fixed $0<\eta<K$. For the exponential use the same squeeze on $\lambda$ since $-L^2 Q\ln z\to\lambda$. The additive error due to $2Q'$ instead of $2Q$ vanishes after normalization at each fixed $L$. Continuity of the minimum as $\eta\downarrow0$ proves the claim.
