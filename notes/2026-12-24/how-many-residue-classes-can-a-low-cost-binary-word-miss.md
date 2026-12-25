# How many residue classes can a low-cost binary word miss?

## The bound for arbitrary positions

Let $\alpha$ be a nontorsion algebraic unit with $H=\ln M(\alpha)$ sufficiently small. Require that the positive exponents in its minimal polynomial have gcd one and that every nontorsion unit of at most its degree has log measure greater than $H/2$. Fix $R\ge1$. Take an integer $1\le q\le\exp(H^{-1/4})$, and put

~~~math
    B=qH,\qquad L=\ln(2+B),\qquad
    w=\frac1{\sqrt{(1+B)L}}.
~~~

For a nonempty finite set $A$ of integer positions take independent fair bits $`X_i`$. Write $`Y_A=\sum_{i\in A}X_i\alpha^i`$. Let $`z_q(A)`$ be the total variation distance from uniform of a random position in $A$ modulo $q$. For the fraction $a$ of residue classes **absent** from $A$, put

~~~math
 \begin{aligned}
      L_a&=1+\frac{\ln(2+B)}{\ln(1/a)},
      \\ W_B(a)&=\min\left(a,\sqrt{\frac{a}{(1+B)L_a}}\right)
                         \qquad(0\lt a<1),\qquad W_B(0)=0 .
 \end{aligned}
~~~

**Theorem.** For an absolute $c>0$ and a constant $`C_R`$,

~~~math
   \boxed{\displaystyle
   \frac{\ln|\mathrm{supp}\,Y_A|}{H|A|}
       \ \ge\ \frac{-\ln\max_y\Pr(Y_A=y)}{H|A|}
       \ \ge\ 1-C_R H^R+
           c\left(w z_q(A)+\sup_{0\le t\le \min(a,1/2)} W_B(t)\right).} \tag{1}
~~~

In particular if $`0<a\le1/2`$ and $a\le(1+B)^{-\epsilon}$ for fixed $\epsilon>0$, the gain for missing classes is at least a constant depending on $\epsilon$ times $\min(a,\sqrt{a/(1+B)})$. The bound in terms of $`z_q`$ removes the auxiliary factor $\ln(2q/H)$ in the [prime row estimate](a-binary-count-at-growing-periods-by-averaging-over-prime-rows.md#the-bound-for-a-single-binary-word). Both improvements also hold for the [lattice cost](covering-periodic-masks-by-translates-of-their-relations.md#a-bound-beyond-the-inverse-of-the-log-measure) divided by $`H|A|`$, without the $`C_R H^R`$ error.

The proof uses an auxiliary prime only to control a single Fourier coefficient, with a constant independent of the size of the prime. We use the actual Gaussian determinant increments on the original periodic mask to control the number of labels on which truncation could be expensive. A separate averaging step adjusts the fraction left uncovered when it is small.

## One Fourier coefficient with no period loss

Use the monotone, translation invariant [submodular function](a-binary-count-at-growing-periods-by-averaging-over-prime-rows.md#a-submodular-lower-bound-for-negative-log-peak)

~~~math
        f(A)=-\ln\int\exp\left(-\frac14\sum_{i\in A}
                     (1-\cos(2\pi x_i))\right)d\chi ,
          \qquad e(x_i)=\chi(\alpha^i),\quad e(x)=\exp(2\pi\mathrm ix)
~~~

for Haar probability on the character group of $\mathbb Z[\alpha]$. It is a lower bound on the negative log peak by Fourier inversion. Write $`H_*=(1-C_R H^R)H`$ with $`C_R`$ sufficiently large. We will use the following for $f$, and also for $`f=C_\alpha`$ the lattice cost at price $\ln\sqrt2$ with $`H_*=H`$,

~~~math
      f(A)-H_*|A|\ge cH
                  \left|\sum_{i\in A} e(vi/q)\right|
                       \quad (v\not\equiv0\bmod q).                  \tag{2}
~~~

For the lattice cost the [periodic Fourier bound (8)](covering-periodic-masks-by-translates-of-their-relations.md#progressions-and-fourier-coefficients) proves this on periodic masks. On finite sets apply the [multiplicity level inequality (14)](covering-periodic-masks-by-translates-of-their-relations.md#arbitrary-sets-of-positions) and the triangle inequality. This proof only uses the [arithmetic inputs for the lattice estimate](a-binary-count-at-growing-periods-by-averaging-over-prime-rows.md#what-the-lattice-estimate-requires) and its bound on the period.

For the integral, use the [auxiliary prime and splitting](a-binary-count-at-growing-periods-by-averaging-over-prime-rows.md#choosing-the-auxiliary-prime). In its notation choose $`p\asymp_R\ln(2q/H)`$ with $p\nmid q\varphi(q)$, $y=\alpha^p$, $h$ the gcd of $q$ and the exponent gcd of $y$, $Q=q/h$, $\gamma=y^h$. The rows $`A_{rs}`$ consist of the integers $j$ for which $r+ps+phj\in A$, with $`0\le r<p`$ and $`0\le s<h`$. The log measure of $\gamma$ is $pH$, and the period $Q$ at $\gamma$ meets all the requirements just given. The [row inequality (4)](a-binary-count-at-growing-periods-by-averaging-over-prime-rows.md#combining-the-rows-in-fourier-inversion) gives

~~~math
            f(A)\ge\frac{1-O_R(H^R)}{p}
                             \sum_{r,s} C_\gamma(A_{rs}).
~~~

If $Q\nmid v$, the character on each row has nonzero frequency $pv\bmod Q$. Apply the lattice version of (2) there, multiply by the row phases inside the absolute values and sum. The factor $p$ in the log measure cancels exactly. If $Q\mid v$, the character factors through reduction modulo $h$. Its sum is at most $`2|A|z_h(A)`$ in magnitude. The direct estimate for $`z_h(A)`$ at the end of the row argument gives (2) in this case too. The implied constant in the positive gain is absolute once $H$ is sufficiently small in terms of $R$.

## An integer counting the large increments

For $J\subseteq\mathbb Z/q$ take its representatives in $[0,q)$ and write $J[N]=J+q[0,N)$, with integer intervals. Put

~~~math
      E(J)=\lim_{N\to\infty}f(J[N])/N-H_*|J|,\qquad
      \rho=|J|/q,\quad a=1-\rho .
~~~

Subadditivity gives the limit. Changing representatives affects $f$ by $O(1)$ since a single site has bounded cost. Thus $E$ is cyclically invariant and submodular. By (2),

~~~math
       \max_{v\ne0}|\widehat J(v)|\ll E(J)/B,\qquad
           \widehat J(v)=q^{-1}\sum_{i\in J}e(vi/q) .                \tag{3}
~~~

For $q=1$ omit this condition. In both settings the finite excess $`f(A)-H_*|A|`$ and $E$ are nonnegative, by the lattice bound or the Gaussian argument below.

We will use a nonnegative integer $k(J)$ with these properties, with absolute constants,

~~~math
 \begin{aligned}
      k(J)&\ll E(J),
      \\ k(J)=0&\quad\Longrightarrow\quad E(J)\gg B\rho a,
      \\ \mathbb E_t k(U\cup(J+t))
           &\le a\,k(U)+(1-|U|/q)k(J)+k(U)k(J)/q
 \end{aligned} \tag{4}
~~~

for any fixed $U$ and a uniform translate $t$. The three assertions allow the two settings to use the same covering argument.

First consider the integral. Express the powers as real column vectors in the power basis of $\mathbb Q(\alpha)$. On a finite list in increasing order let $`r_i`$ denote the [Gaussian determinant increment](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) at position $i$. At a rank increase put $`r_i=\infty`$. Otherwise this is half the log determinant ratio of the sums of column outer products after and before adding $i$, on their common span. Equivalently, for the columns $`v_j`$,

~~~math
        (e^{2r_i}-1)^{-1}=\min_{\lambda(v_i)=1}
                       \sum_{j\lt i}|\lambda(v_j)|^2
~~~

over real linear functionals, summing over earlier sites in the list. This shows translation invariance, since multiplication by $\alpha$ is invertible. Adding predecessors can only decrease an increment. In particular $`r_i\ge H`$ by filling the interval and using the [bound for consecutive powers](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber).

For $i\in J$ take the limit $`r_i(J)`$ for the occurrence at $i+qj$ as the number $j$ of earlier periods tends to infinity. Existence follows by monotonicity. Put $b=\ln M(\alpha^q)$, $`e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]`$, and let $r(J)$ be the dimension over $\mathbb Q(\alpha^q)$ of the span of the label powers. Then

~~~math
           \sum_{i\in J}r_i(J)\ge b\,r(J)
                              \ge H|J|(1+a/2).                        \tag{5}
~~~

Indeed, choose $r(J)$ independent labels and take coordinates in their span using for each the power basis of $\mathbb Q(\alpha^q)$. After $\deg(\alpha^q)$ periods their columns already span the full space in these coordinates. The Gram matrix formed by summing outer products over all sites dominates that for just the selected labels. The latter is block diagonal, with each block the matrix for consecutive powers of $\alpha^q$. Its half log determinant grows at least by $b$ per period per block after spanning. Divide by $N$ and take limits. After rank stabilization the full determinant increments average to the left hand side by Cesàro convergence. The last inequality uses $`be_q=qH`$ and the [label rank estimate (2)](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#the-rank-of-a-set-of-rows).

Since $`(1-\cos(2\pi x))/4\ge2\|x\|_{\mathbb R/\mathbb Z}^2`$, the Gaussian bound gives $`f(J[N])\ge\sum_i\Phi_2(r_i)`$, with the finite increments. For all $r\ge H$,

~~~math
             \Phi_2(r)\ge H_*+c\min(r-H,1).
~~~

In fact $`\Phi_2(H)=H-O(\sqrt H\exp(-1/(4H)))`$ by the [truncation formula](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs). On $(0,2]$ the derivative is positive by strict covariance in the Gaussian integral comparison, and tends to one at zero by differentiation of that formula. Therefore

~~~math
                    E(J)\gg\sum_{i\in J}\min(r_i(J)-H,1).
~~~

Let $k(J)$ count the labels with $`r_i(J)-H>1`$. This proves the first two properties in (4) by (5). In a union, a label counted by $k$ has to be present and counted or absent in **each** constituent mask, and present in at least one. The expected number of such sites is at most

~~~math
        k(U)(a+k(J)/q)+(q-|U|)\,k(J)/q ,
~~~

which proves the third property.

For the lattice cost use the [formal relation space](covering-periodic-masks-by-translates-of-their-relations.md#the-formal-rank-of-an-optimizing-lattice) over $\mathbb Q(T)$ of the greatest-rank optimizer on $J[N]$. The spaces increase with $N$ by nesting and stabilize in the $`|J|`$ columns. Take $k(J)$ to be the codimension there of the stable space $`V_J`$. Equations (3) and (5) of that proof give the first two properties. In all $q$ columns the space of a union contains $`V_U+\tau^t V_J`$ for the cyclic shift multiplying by $T$ at the wrap, by nesting and allowing an extra period. By the [shift dimension inequality (12)](covering-periodic-masks-by-translates-of-their-relations.md#random-translates-of-the-mask-and-the-relations) its expected ambient codimension is at most $`(q-|U|+k(U))(a+k(J)/q)`$. Subtract the expected number of omitted labels to obtain (4).

## Leaving a prescribed fraction of the gaps

We prove the bound

~~~math
                 E(J)/B\gg W_B(a)\qquad(1/8\le \rho<1).              \tag{6}
~~~

Write $`y=W_B(a)`$ and $\delta=E(J)/B$. Suppose for a sequence of masks that $\delta=o(y)$. Choose $m\ge1$ with $`a^{m+1}<y\le a^m`$ and put $l=\lceil y/a^{m+1}\rceil$. Then

~~~math
        m\ll L_a,\qquad l a^{m+1}\asymp y,\qquad
                       l a^m\le2,\qquad la\le 2 .
~~~

The bound on $m$ follows by taking logs in the formula for $y$, using $a\le7/8$. Form $U$ by taking the union of $m$ independent uniform translates of $J$. Independently form $V$ by taking the **intersection** of $l$ other independent translates. Set $Z=U\cup V$ and $`Y=1-|Z|/q`$. The extra intersection lets us choose the expected number of gaps between two successive powers of $a$. In fact

~~~math
      z=1-(1-a)^l\asymp la,\qquad
      \mathbb E Y=a^m z\asymp y,\qquad Y\le a\le7/8 .                \tag{7}
~~~

We will obtain $E(Z)=o(By)$ and $k(Z)=0$ with probability tending to one, while $Y\gg y$ with probability bounded below.

**Cost.** For any fixed sets $S,X$ and a uniform translate $T$ of $J$, submodularity gives

~~~math
      \mathbb E\big[E(X\cup T\cup S)-E(X\cup T)\big]
                      \le a\big[E(X\cup S)-E(X)\big].
~~~

Add the elements of $S$ in order. Those in $T$ cost zero, and every other marginal is at most the corresponding marginal before adjoining $T$. This works also for negative marginals. Iteration gives $\mathbb E E(U)\le E(J)/\rho$, by summing the geometric bound on successive increments starting with the empty set. By submodularity and nonnegativity $E(V)\le lE(J)$. Condition on $V$ and iterate the same estimate starting with $S=V$. We obtain

~~~math
            \mathbb E E(Z)\le (1/\rho+a^m l)E(J)=o(By).              \tag{8}
~~~

**Large increments or formal codimension.** Applying (4) to the successive translates gives

~~~math
 \begin{aligned}
        \mathbb E k(U)&\le q\big((a+k(J)/q)^m-a^m\big)
                      \\ &\le m k(J)a^{m-1}\exp(m k(J)/(qa))
                       \ll m B\delta a^{m-1}.
 \end{aligned}
~~~

For the first line add the omitted labels to $k$ in (4), and subtract $qa^m$ at the end. For the last, $m k(J)/(qa)\ll m H\delta/a=o(1)$ since $m\ll 1+\ln(2+B)$ and $q\le\exp(H^{-1/4})$. By (4), $k(V)\ll lB\delta$ deterministically. The law of $V$ is translation invariant so we may add another independent uniform translation to it. Applying (4) conditionally on $U,V$ gives

~~~math
 \begin{aligned}
   \mathbb E k(Z)
     &\le \big(z+O(lB\delta/q)\big)\mathbb E k(U)
                                     + O(a^m l B\delta)
     \\ &\ll (m+1)B\delta\, y/a=o(1) .
 \end{aligned} \tag{9}
~~~

Here $lB\delta/q\ll la$ and $`L_a B y^2/a\le1`$. Integrality is important for passing from (9) to zero.

**Gaps.** Write $D=(\mathbb Z/q)\setminus J$ and $`r_t=|D\cap(D+t)|/q`$. The uniform mean of $`r_t`$ is $a^2$, and its variance is $`\sum_{v\ne0}|\widehat J(v)|^4\ll a\delta^2`$ by (3) and Parseval. Taylor expansion on $[0,a]$ gives for every positive integer $j$

~~~math
                  \mathbb E_t r_t^j\le a^{2j}+O(j^2 a^{j-1}\delta^2).
~~~

Fix two labels at difference $t$. For both to be missed by $V$ they must be missed either by the same copy of $J$ or by two different copies. Thus

~~~math
 \begin{aligned}
   \mathbb E Y^2
      &\le l\mathbb E_t r_t^{m+1}+l^2 a^2\mathbb E_t r_t^m
      \\ &\ll y^2+(m+1)^2 y\,\delta^2/a\ll y^2 .
 \end{aligned} \tag{10}
~~~

The last step uses $(m+1)^2y/a\ll1$, since $y/a\le a^{m-1}\le(7/8)^{m-1}$. By (7), (10) and Cauchy–Schwarz there is probability bounded below that $Y\ge\mathbb E Y/2$. On some such outcome (8) and (9) give $E(Z)=o(By)$ and $k(Z)=0$. But (4) gives $E(Z)\gg BY(1-Y)\gg By$. This proves (6).

## Returning to the actual list

For $`\rho<1/8`$ and $\rho>0$ take $\lceil1/(4\rho)\rceil$ independent translates of $J$. Some union has density at least $1-\exp(-1/4)$, and every union has density at most $3/8$. Its excess is at most the sum of the individual excesses. Thus (6) gives $E(J)\gg B\rho w$ in this case.

For every nonempty $J$ we conclude

~~~math
       E(J)\gg H|J|
          \left(wa+\sup_{0\le t\le\min(a,1/2)} W_B(t)\right).        \tag{11}
~~~

Indeed $`W_B(t)\ll w`$ for $t\le1/2$, since $t\ln(1/t)\le1$. For $`0<a\le7/8`$ we have $`W_B(a)\gg wa`$ and $`W_B(t)\ll W_B(a)`$ for $`0<t\le a`$. For the second comparison use $t\ln(1/t)\ll a\ln(1/a)$ on this range, by monotonicity up to $1/\mathrm e$ and boundedness away from zero on $[1/\mathrm e,7/8]$.

Now let $`J_j`$ be the residues represented at least $j$ times in $A$. By the [multiplicity level argument](covering-periodic-masks-by-translates-of-their-relations.md#arbitrary-sets-of-positions),

~~~math
                f(A)-H_*|A|\ge\sum_{j\ge1} E(J_j).
~~~

The proof there uses only monotonicity, translation invariance and submodularity of $f$. Each nonempty level omits at least the fraction absent from $A$ and $`\sum_j |J_j|=|A|`$. The triangle inequality applied to the sum of the level indicators gives $`|A|z_q(A)\le\sum_j |J_j|(1-|J_j|/q)`$. Hence (11) proves (1).

## Underrepresented classes in the prime cycle

In fact (11) controls the lower tail of the occupancy counts. Put $`m_b=|\{i\in A:i\equiv b\bmod q\}|`$ and

~~~math
      D_b=(1-qm_b/|A|)_+,\qquad
      \epsilon=\frac{f(A)}{H|A|}-\frac{H_*}H,\qquad
      v=\frac1q\sum_b D_b^2 .
~~~

For every $`0<\tau<1`$ let $`a_\tau`$ be the fraction of residues where $`D_b\ge\tau`$. Then

~~~math
 \boxed{\begin{aligned}
      \tau\sup_{0\le t\le\min(a_\tau,1/2)} W_B(t)&\ll\epsilon,
      \\ v &\ll \epsilon+(1+B)L\epsilon^2 .
 \end{aligned}}                                                       \tag{12}
~~~

For the first line take only levels $`j>(1-\tau)|A|/q`$. They miss all the indicated residues and have total size at least $`\tau|A|`$. For the second put $`a_j'=1-|J_j|/q`$, $`\lambda_j=|J_j|/|A|`$ for nonempty levels. The occupancy probabilities are a mixture of the uniform laws on these levels with weights $`\lambda_j`$. Thus

~~~math
              D_b\le\sum_j\lambda_j 1_{\{b\notin J_j\}},\qquad
              \sqrt v\le \sum_j\lambda_j\sqrt{a_j'} .
~~~

For $`a_j'\le 1/2`$ the estimate (11) charges at least a constant times $`\lambda_j\min(a_j',w\sqrt{a_j'})`$ to $\epsilon$. For $`a_j'>1/2`$ the first term of (11) suffices for the same inequality. Use Cauchy–Schwarz on the levels where $`a_j'\le w^2`$ and sum directly on the others. This gives $\sqrt v\ll\sqrt\epsilon+\epsilon/w$, as required. In (1) and (12) one may increase the integral $f$ to the negative log peak.

Suppose uniform growth fails. At the [retained minimizing pairs](a-binary-count-at-growing-periods-by-averaging-over-prime-rows.md#local-equidistribution-at-the-retained-indices) with width $n$, multiplier $x$ and fitted unit $\alpha$, all binary partitions agree on the first $n$ positions. Fix $\kappa>0$, $K>0$ and take all $A\subseteq[0,n)$ with $`|A|\ge\kappa n`$ satisfying

~~~math
      -\ln\max_y\Pr\left(\sum_{i\in A} X_i x^i=y\right)
                     \le H|A|+K nH^{1+33/100}.
~~~

Take $R=1$. For every fixed $`0<\tau<1`$ and $\eta>0$, uniformly on $q\le H^{-1-66/100+\eta}$,

~~~math
    \boxed{\displaystyle
         \frac1q\#\left\{b:m_b\le(1-\tau)\frac{|A|}q\right\}
             \ll_{\kappa,K,\tau,\eta} H^{33/100}+q H^{1+66/100}.}     \tag{13}
~~~

Indeed $`\epsilon\ll_{\kappa,K} H^{33/100}`$. First $`a_\tau\le v/\tau^2`$ is at most a fixed positive power of $H$ for small enough $H$, by (12). Therefore if $`a_\tau>0`$ then $`L_{a_\tau}\ll_\eta 1`$. Use the first line of (12) with $`t=a_\tau`$ to obtain (13).

The [local discrepancy conclusion (6)](a-binary-count-at-growing-periods-by-averaging-over-prime-rows.md#local-equidistribution-at-the-retained-indices), including intervals and fixed Boolean combinations of cyclic translates, now holds uniformly through every cutoff

~~~math
                         q_0=o\left(\frac{H^{-1-66/100}}{\ln(1/H)}\right).
~~~

Indeed the proof there applies verbatim with (1) for $f$, since $H^{33/100}/w=o(1)$ in this range. That discrepancy conclusion needs no lower bound on the sizes of the input sets. These bounds are necessary conditions for slow growth. The full interval itself meets the residue requirements, and a positive absolute lower bound on the full rate remains open.
