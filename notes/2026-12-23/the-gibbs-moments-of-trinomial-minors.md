# The Gibbs moments of trinomial minors

A probability distribution on minors in the evaluation basis of the trinomial quotient recovers the full angular density in the shift determinant, up to squared logarithmic energy $O(D)$ at resolution $1/n$. Here $D$ is the degree. In the small-rate regime this error is a power-saving fraction of the shift excess. The same comparison gives concentration for the sum of log inverse evaluations in a sampled minor and a quadratic lower bound, with an entropy correction, for the signed sum from consecutive rows.

## The sampling law

Use the [ordinary minimizer and fitted polynomial](the-loss-after-removing-the-largest-singular-directions.md#the-matrix-and-the-compression-bound) at large width $n$ and small rate $s$. Write $S=ns$, $G$ for the fitted polynomial, $D=\deg G$, $H=\ln M(G)$ and $X=S-nH$. Let $E$ be the log covolume of the first $n$ coefficient shifts of $G$ minus $nH$. Thus

~~~math
       E\asymp X,\qquad D\ll s^\rho X,\qquad 0\lt H\lt s
                                                                    \tag{1}
~~~

for an absolute $\rho>0$. Use the maximizing trinomial $B=1+T^m+T^N$ there, its roots $`\beta_j`$ and their arguments $`\theta_j`$ in turns. Let $U$ be multiplication by $T$ in the power basis modulo $B$, and let $`Y_r`$ be the last $r$ rows of $G(U)^{-1}$.

For a subset $J$ of the $N$ roots put

~~~math
   A(J)=-\sum_{j\in J}\ln|G(\beta_j)|,\qquad
   L(J)=\sum_{j\lt k,\ j,k\in J}\ln|\beta_j-\beta_k|.
~~~

Define for $1\le r\le D$ and $a\ge0$

~~~math
   Z_r(a)=n^{-r}\sum_{|J|=r}\exp(2L(J)+2aA(J)),\qquad
   T_r(a)=\tfrac12\ln Z_r(a).
~~~

Our Gibbs law $\mathbb P$ on $D$-subsets is proportional to $\exp(2L+2A)$. Denote its inclusion probabilities and angular marginal by

~~~math
        p_j=\mathbb P(j\in J),\qquad
        \sigma=\sum_j p_j\delta_{\theta_j}.
~~~

On the circle put $`K(x)=-\ln|1-e^{2\pi i x}|`$ and $`\mathcal E(u)=\sum_{l>0}|\widehat u(l)|^2/l`$. Fold each root $\alpha$ of $G$ to $`\alpha/\max(1,|\alpha|)^2`$ and sum their Poisson probability measures, including boundary atoms, to obtain $\mu$. At width $n$ use the [capped density](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals). It gives

~~~math
 \begin{gathered}
   0\le\nu\le n+D,\quad \int\nu=D,\qquad
   K*(\mu-\nu)=h-\Delta,\quad h\ge0,\quad \Delta=\int h,
   \\ W=\tfrac12\mathcal E(\nu),\qquad E\le W+n\Delta\le E+D/2,
                \qquad n\Delta\ll W/\ln(n/D).
 \end{gathered}                                                       \tag{2}
~~~

For boundary atoms take a weak limit after contracting the folded points. The [limiting argument](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-threshold-for-each-root) gives the potential identity and nonnegativity. The bounded densities give convergence of energies, since the tail beyond $k$ is $O((n+D)D/k)$ uniformly at fixed $n,D$. Thus both estimates pass to the limit. In particular $W\asymp X$.

Let $P$ denote Poisson convolution at radius $`e^{-C_0/n}`$ for a sufficiently large fixed absolute $`C_0`$, so $P^2$ uses radius $`e^{-2C_0/n}`$. Put $`h_j=(P^2 h)(\theta_j)`$.

**Theorem.** For any law $\mathbb Q$ on $D$-subsets, write $`q_j=\mathbb Q(j\in J)`$ and $`\tau=\sum q_j\delta_{\theta_j}`$. Then

~~~math
  \boxed{\displaystyle
   \mathcal E(P(\tau-\nu))+2\sum_j(1-q_j)h_j
          \le D_{\rm KL}(\mathbb Q\Vert\mathbb P)+O(D).}             \tag{3}
~~~

In particular $\mathcal E(P(\sigma-\nu))\ll D$ and the expected omitted $`h_j`$ mass is $O(D)$. The power saving in (1) applies to the **entire** sum of squared moment errors $`\sum_{l\ge1}e^{-2C_0l/n}|\widehat\sigma(l)-\widehat\nu(l)|^2/l`$.

Uniformly in $r$ and $a\ge0$,

~~~math
      T_r(a)\le a^2 W+a n\Delta+O((1+a)D),\qquad
      T_D(1)=E+O(D).                                                  \tag{4}
~~~

For $M=2W+n\Delta$ this implies

~~~math
 \begin{aligned}
      \mathbb E_{\mathbb P} A &= M+O(\sqrt{DX}),
      \\ \mathbb P(|A-M|\ge u)&\le 2\exp(-c\min(u^2/X,u))
                      \qquad (u\ge C\sqrt{DX})
 \end{aligned}                                                       \tag{5}
~~~

with absolute $c,C>0$.

## Two matrix formulas

We use the [sampling estimates and determinant identity](the-loss-after-removing-the-largest-singular-directions.md#sampling-at-the-roots-of-the-trinomial) for $B$. In particular

~~~math
  N=n-O(D),\quad |\ln|\beta_j||\le C_1/n,\quad
  |B'(\beta_j)|\asymp n,\quad |\beta_j-\beta_k|\gg 1/n\quad(j\ne k).
~~~

The derivative upper bound follows directly from $B$. Every arc of length $1/n$ contains $O(1)$ arguments. The evaluation matrix $`V=(\beta_j^l)_{j,\ 0\le l<N}`$ has all singular values comparable to $\sqrt n$. We choose $`C_0`$ large compared with $`C_1+1`$.

First,

~~~math
       \tfrac12\ln\det(Y_rY_r^{\mathsf T})=T_r(1)+O(r).              \tag{6}
~~~

Indeed $`G(U)^{-1}=V^{-1}\mathrm{diag}(G(\beta_j)^{-1})V`$. The last $r$ entries in column $j$ of $V^{-1}$ are the powers $`\beta_j^l`$ for $`0\le l<r`$ in reverse order divided by $`B'(\beta_j)`$, by interpolation and $`r\le D<N-m`$. Up to reversal, $`Y_r`$ is therefore the matrix with entries $`\beta_j^l/(\sqrt n G(\beta_j))`$ times an invertible matrix with singular values bounded above and below by absolute positive constants. Cauchy–Binet gives (6), and the [uncompressed determinant](the-loss-after-removing-the-largest-singular-directions.md#the-uncompressed-determinant) gives the equality in (4).

Second, for **any** $`0\le q_j\le1`$ with $`\sum q_j=r\le D`$, set $`\tau=\sum q_j\delta_{\theta_j}`$. We claim

~~~math
 \tfrac12\ln\left(n^{-r}\sum_{|J|=r}
    \exp\left(2L(J)+2\sum_{j\in J}(K*P^2\tau)(\theta_j)\right)\right)
                \le \tfrac12\mathcal E(P\tau)+O(r).                   \tag{7}
~~~

Write $`b=e^{-C_0/n}`$. On $`|z|<b^{-2}`$ take the analytic function

~~~math
         F(z)=\exp\left(\sum_{l\ge1}
                    \frac{b^{2l}z^l\widehat\tau(l)}{l}\right),
        \qquad \widehat\tau(l)=\int e^{-2\pi ilx}\,d\tau(x).
~~~

At radius one its log modulus is $`K*P^2\tau`$. At radius $R$ with $`|\ln R|\le(C_1+3)/n`$, its radial derivative with respect to $\ln R$ is half the Poisson smoothing of $\tau$ at radius $Rb^2$ minus $r/2$. This is $O(n)$ by the angular sample bound, summing $O(n/(1+k^2))$ in strips of width $1/n$. Thus $`\ln|F(\beta_j)|=(K*P^2\tau)(\theta_j)+O(1)`$.

For a polynomial $p$ of degree below $r$, apply the disk mean-value inequality to $`|pF|^2`$ on disjoint disks of radius $`c_1/n`$ centered at the $`\beta_j`$. The disks lie in the indicated annulus for small enough $`c_1`$. The circular means of $`|pF|^2`$ increase with radius by the squared Taylor coefficients. With $`R=e^{(C_1+3)/n}`$ we obtain

~~~math
 \frac1n\sum_j |p(\beta_j)|^2 e^{2(K*P^2\tau)(\theta_j)}
       \ll \int_0^1 |p(Re^{2\pi ix})F(Re^{2\pi ix})|^2\,dx .
~~~

Take Gram determinants on $1,T,\ldots,T^{r-1}$. The left side gives the expression inside the logarithm of (7) by Cauchy–Binet. The right side costs $e^{O(r)}R^{r(r-1)}=e^{O(r)}$ times the Toeplitz determinant with symbol $e^g$, where $`g(x)=2\ln|F(Re^{2\pi ix})|`$. Its mean is zero. The finite strong Szegő upper bound gives

~~~math
       \ln\det\mathrm{Toep}_r(e^g)\le
          \sum_{l>0}l|\widehat g(l)|^2
        = \sum_{l>0}(Rb^2)^{2l}|\widehat\tau(l)|^2/l
        \le \mathcal E(P\tau)
~~~

since $Rb\le1$. For clarity, [Simon's Theorem 1.1](https://arxiv.org/pdf/math/0402110#page=3) gives the limiting log determinant for this smooth real $g$. The determinants increase to that limit since the ratio at each step is the minimum squared weighted norm of a monic polynomial, at least one by Jensen. This proves (7).

## A comparison for arbitrary laws

Write $`v_j=(K*P^2\nu)(\theta_j)`$. We need both

~~~math
 \begin{aligned}
   -\ln|G(\beta_j)| &= v_j+h_j-H-\Delta+e_j,
                          &\sum_j |e_j|&\ll D,
        \\ \sum_j h_j &=n\Delta+O(D).
 \end{aligned}                                                       \tag{8}
~~~

The first formula follows from the [summable change of radii (6)](the-loss-after-removing-the-largest-singular-directions.md#moving-the-samples-to-one-circle) and (2). Changing its smoothing radius from $e^{-1/n}$ to $b^2$ costs $O(D)$ in total absolute value. Indeed the derivative of the log distance for each folded point with respect to log radius is half of one minus its Poisson kernel at the contracted radius. The kernel sums to $O(n)$ over the samples since its radial gap is at least $c/n$ and each $1/n$ arc contains $O(1)$ points. Integrate over a log radius interval of length $O(1/n)$.

For the second formula, uniformly in $y$,

~~~math
      \sum_j \ln|e^{2\pi i\theta_j}-b^2 e^{2\pi iy}|
             =\ln|B(b^2 e^{2\pi iy})|+O(1)=O(1).
~~~

For the first equality change the radius of each sample from one to $`|\beta_j|`$. Throughout these changes the ratio of the inner radius to the sample radius has gap comparable to $1/n$, so the absolute derivative in the $`k`$th strip is $O(1+n/(1+k^2))$. This again costs $O(1)$ in total. The second equality uses $`b^{2m}+b^{2N}<1/2`$. Integrating against $\mu-\nu$ gives $`\sum_j h_j=N\Delta+O(D)`$ by (2). Also $(n-N)\Delta=O(D)$.

For real measures put $`[u,v]=\sum_{l>0}b^{2l}\Re(\widehat u(l)\overline{\widehat v(l)})/l`$, so $[u,u]=\mathcal E(Pu)$. Take any law $\mathbb Q$ on $r$-subsets with entropy $\mathscr H(\mathbb Q)$ and marginal $\tau$ as above. Jensen applied to (7) gives

~~~math
  \mathbb E_{\mathbb Q} L+\tfrac12(\mathscr H(\mathbb Q)-r\ln n)
        \le -\tfrac12[\tau,\tau]+O(r),
~~~

since the expected external field is $[\tau,\tau]$. By (8), for $a\ge0$,

~~~math
 \begin{aligned}
   &\mathbb E_{\mathbb Q}(L+aA)+\tfrac12(\mathscr H(\mathbb Q)-r\ln n)
   \\ &\quad\le a^2W+a n\Delta
          -\tfrac12[\tau-a\nu,\tau-a\nu]
          -a\sum_j(1-q_j)h_j+O((1+a)D).
 \end{aligned}                                                       \tag{9}
~~~

Indeed the first two quadratic terms are $-[\tau,\tau]/2+a[\tau,\nu]$ and $[\nu,\nu]\le2W$. The left side is $`T_r(a)`$ minus half the relative entropy to the law proportional to $\exp(2L+2aA)$. Taking that law proves (4). Taking $r=D,a=1$ in (9) and using (2), (4) proves (3).

For $`|t|\le2`$ the exact exponential tilt gives

~~~math
     \ln\mathbb E_{\mathbb P} e^{t(A-M)}
           =2(T_D(1+t/2)-T_D(1))-tM
           \le t^2W/2+O(D).
~~~

Jensen at $t=\pm\sqrt{D/X}$ proves the mean bound. Exponential Markov at $t=\pm\min(1,u/W)$ gives the tail in (5).

## One actual subset of trinomial roots

Let $`\sigma_J=\sum_{j\in J}\delta_{\theta_j}`$. For every integer $1\le k\le n$,

~~~math
    \mathbb E_{\mathbb P}\sum_{l=1}^k
          \frac{|\widehat\sigma_J(l)-\widehat\nu(l)|^2}{l}
           \ll D(1+\ln^+(k/D)).                                     \tag{5a}
~~~

For each fixed cutoff $k$ there is a single $D$-subset $J$ with all three bounds

~~~math
 \begin{aligned}
    \sum_{l=1}^k\frac{|\widehat\sigma_J(l)-\widehat\nu(l)|^2}{l}
             &\ll D(1+\ln^+(k/D)),
    \\ \sum_{j\notin J}h_j&\ll D,\qquad |A(J)-M|\ll\sqrt{DX}.
 \end{aligned}                                                       \tag{5b}
~~~

In particular take $k=\min(n,\lfloor D\exp(s^{-\rho/2})\rfloor)$. Then the first bound is $O(s^{\rho/2}X)$ by (1). The same $J$ therefore has this power-saving error through **every** smaller cutoff.

To prove the claim let $C$ be the $N$ by $D$ matrix with entries $`\beta_j^l/(\sqrt n G(\beta_j))`$ for $`0\le l<D`$, and orthonormalize its columns by invertible right multiplication to get $Q$. Write $`\mathcal K=QQ^*`$ for the orthogonal projection. By Cauchy–Binet the squared absolute maximal minors of $Q$ give exactly $\mathbb P$. For scalar variables $`t_j`$ we have

~~~math
   \mathbb E_{\mathbb P}\prod_{j\in J}(1+t_j)
    =\det(I+Q^*\mathrm{diag}(t_j)Q)
    =\det(I+\mathrm{diag}(t_j)\mathcal K).
~~~

The linear and quadratic coefficients give
$`p_j=\mathcal K_{jj}`$ and
$`\mathbb P(i,j\in J)=p_i p_j-|\mathcal K_{ij}|^2`$ for distinct indices. For a diagonal matrix $`F=\mathrm{diag}(f_j)`$ it follows that

~~~math
  \mathop{\mathrm{Var}}\left(\sum_{j\in J} f_j\right)
     =\sum_j p_j|f_j|^2-\sum_{i,j}f_i\bar f_j|\mathcal K_{ij}|^2
     =\|(I-\mathcal K)F\mathcal K\|_{\mathrm{HS}}^2 ,
~~~

with variance defined by the expected squared modulus around the mean.

For $`f_j=\beta_j^l`$ and $l\le n$, the diagonal operator has norm $O(1)$. On the first $`(D-l)_+`$ columns of $C$ it maps back into the range of $\mathcal K$ by shifting the power. Thus the projected operator on the right has rank at most $\min(l,D)$, giving variance $O(\min(l,D))$. Replacing $`f_j`$ by $`e^{2\pi il\theta_j}`$ changes the diagonal matrix by $O(l/n)$ in operator norm and hence changes the projected operator by $`O(\sqrt D\,l/n)`$ in Hilbert–Schmidt norm. Since $D(l/n)^2\le\min(l,D)$, the same variance estimate holds for the phases and their complex conjugates.

The squared error in (5a) splits in expectation into this variance and the squared bias from $\sigma-\nu$. After division by $l$ and summation the variances cost $O(D(1+\ln^+(k/D)))$. The bias costs $O(D)$ by (3), since $`e^{-2C_0l/n}\ge e^{-2C_0}`$ for $l\le n$. This proves (5a). For (5b), the expected omitted mass is $O(D)$ by (3) and the expected absolute deviation is $O(\sqrt{DX})$ by integrating (5). Divide each of the three nonnegative quantities by its stated scale and choose a subset with their sum no larger than its expectation.

## Consecutive rows and the entropy correction

Define the entropy deficit

~~~math
     \delta=\tfrac12\left(D\ln n-\ln D!-\mathscr H(\mathbb P)\right),
       \qquad 0\le\delta\le\tfrac12 D\ln(n/D)+O(D).
~~~

The lower bound uses $\binom ND\le n^D/D!$. For $\lambda=r/D$ we have

~~~math
  \boxed{\displaystyle
   \tfrac12\ln\det(Y_rY_r^{\mathsf T})
    \ge \lambda E+\lambda(1-\lambda)(W-\delta)-O(\sqrt{DX}).}         \tag{10}
~~~

There is also the unconditional lower bound $\lambda E-O(D)$. These bounds concern the specified rows. They do not hold by this argument for an arbitrary orthogonal compression.

The deficit can be measured from the individual inclusions alone up to $O(D)$,

~~~math
                2\delta=\sum_j p_j\ln(np_j/D)+O(D).                  \tag{11}
~~~

Use the matrix $Q$ above. Its $`j`$th row has squared norm $`p_j`$. Thus Hadamard gives $`\mathbb P(J)\le\prod_{j\in J}p_j`$ and $`\mathscr H(\mathbb P)\ge-\sum p_j\ln p_j`$. Subadditivity over the inclusion indicators gives the reverse bound up to $D$ since $-(1-p)\ln(1-p)\le p$. Stirling's estimate gives (11).

For the unconditional linear lower bound, $`Z_{j+1}(1)/Z_j(1)`$ is the least squared norm of a degree-$`j`$ monic polynomial in the sampling norm with masses $`1/(n|G(\beta_k)|^2)`$, using $`Z_0(1)=1`$. Multiplication by $T$ increases the squared norm by at most $`e^{2C_1/n}`$. Thus the increments of $`T_j(1)`$ increase by at most $`C_1/n`$ per step. Subtracting $`C_1j(j-1)/(2n)`$ gives a concave sequence, proving $`T_r(1)\ge\lambda T_D(1)-O(D)`$.

### A balanced selection of ranks

To prove (10), given a $D$-subset $J$, sort its points by angle, with a fixed order at ties. Take $u$ uniform in $[0,1)$ independent of $J$, and keep rank $k$, $1\le k\le D$, if

~~~math
       I_k=\lfloor k\lambda+u\rfloor-
                          \lfloor(k-1)\lambda+u\rfloor=1 .
~~~

Call the resulting $r$-subset $J'$. Each inclusion has probability $\lambda$. Also $\mathscr H(J')\ge\lambda\mathscr H(J)$ when $J$ is random. Indeed condition on $u$, expand the entropy of the selected sorted entries in order and condition each entry further on all preceding entries of $J$. The chain rule gives the bound upon averaging, since $u$ is independent.

We claim uniformly for every fixed $J$ that

~~~math
     \mathbb E_u L(J')\ge
        \lambda^2 L(J)+\tfrac12\lambda(1-\lambda)D\ln D-O(D).        \tag{12}
~~~

Put $\epsilon=1/n$ and let $`K_\epsilon(x)`$ equal $K(x)$ at circle distance at least $\epsilon$ from zero, and the tangent line in the distance variable at $\epsilon$ otherwise. At zero its value is $\ln n+O(1)$. For any subset of at most $D$ nodes we can replace each $`\ln|\beta_j-\beta_k|`$ for distinct indices by $`-K_\epsilon(\theta_j-\theta_k)`$ at total absolute cost $O(D)$. At distances below $1/n$ this uses the radial bounds and separation. Otherwise use

~~~math
    |\beta_j-\beta_k|^2=(|\beta_j|-|\beta_k|)^2+
                4|\beta_j\beta_k|\sin^2(\pi(\theta_j-\theta_k)),
~~~

giving $O(1/n+1/l^2)$ per pair in strip $l\ge1$, with bounded counts per strip for each fixed index.

Write $`x_k`$ for the sorted angles of $J$ and $`\xi=\sum_k(I_k-\lambda)\delta_{x_k}`$. This measure has mass zero. By the tangent extension and $K'(1/2)=0$,

~~~math
 K_\epsilon(x)=K(1/2)+
    \int_\epsilon^{1/2}(t-\|x\|)_+ K''(t)\,dt,
           \qquad K''(t)=\pi^2/\sin^2(\pi t)=t^{-2}+O(1),
~~~

where $`\|x\|`$ is circle distance to zero. The triangular kernel is the autocorrelation of an arc of length $t$. An arc containing $m$ entries of $J$ contains either $\lfloor m\lambda\rfloor$ or $\lceil m\lambda\rceil$ selected entries, even at a wrap since $D\lambda$ is integral. Its count variance is at most $\min(1/4,m\lambda(1-\lambda))$. Indeed the two adjacent integers give the least variance of an integer variable with this mean, and the binomial count is another such variable. Integrating in the arc location $x$ gives

~~~math
   \int_0^1\mathbb E_u|\xi([x,x+t))|^2\,dx
               \le\min(1/4,Dt\lambda(1-\lambda)).
~~~

Use the second bound up to $1/D$ and the first beyond it. The expected double integral of $`K_\epsilon(x-y)`$ against $\xi$ is at most $D\lambda(1-\lambda)\ln(n/D)+O(D)$. Its diagonal terms in the sum over indices contribute $D\lambda(1-\lambda)(\ln n+O(1))$. Since $`\mathbb E I_k I_l=\lambda^2+\mathbb E (I_k-\lambda)(I_l-\lambda)`$, removing the diagonal and changing sign proves (12).

Finally take $J$ of law $\mathbb P$. From (4), (5) and the definition of $\delta$,

~~~math
     \mathbb E L(J)= T_D(1)-\mathbb E A(J)+\delta+\tfrac12\ln D!
         =-W+\delta+\tfrac12D\ln D+O(\sqrt{DX}).
~~~

Use the law of $J'$ as a trial in $`T_r(1)`$. Its entropy is at least $\lambda\mathscr H(J)$ and its expected $A$ is exactly $\lambda\mathbb E A(J)$. By (12),

~~~math
     T_r(1)\ge\lambda T_D(1)+\lambda(1-\lambda)
                 (D\ln D/2-\mathbb E L(J))-O(D).
~~~

This and (6) give (10).

### Where the correction can be large

With $x=X/S$, (1) gives

~~~math
    D\ln(n/D)/X
      = (D/X)\ln(1/(sx))+(D/X)\ln(X/D)
      \ll s^\rho(\ln(1/s)+\ln(1/x)).
~~~

In particular for $x\ge\exp(-s^{-\rho/2})$, (10) becomes

~~~math
       \tfrac12\ln\det(Y_rY_r^{\mathsf T})
           \ge \lambda E+\lambda(1-\lambda)W-O(s^{\rho/2}X).
~~~

For smaller $x$ the exact entropy correction remains in (10). Even in this range (3) and (5) hold without any entropy correction for the Gibbs law. These estimates describe which angular densities the minors must reproduce. They do not show that the [sum of losses on a rate band](two-sided-control-of-the-abel-sum-by-integer-indices.md#a-test-using-one-specified-triple-at-each-width) tends to zero.

## An entropy bound from the coefficient minors

Let $`Z_G(N)`$ be the volume of the zonotope generated in the power basis by the first $N$ powers modulo $G$, and $`f_G(N-D)`$ the log covolume of the first $N-D$ coefficient shifts of $G$. Then

~~~math
   \boxed{\displaystyle
       \delta\le\ln Z_G(N)-f_G(N-D)+O(D).}                          \tag{13}
~~~

The same estimate holds with the entropy in the definition of $\delta$ replaced by $`-\ln\max_J\mathbb P(J)`$. Thus (10) allows the volume difference in (13) in place of the entropy correction. This is at most $\frac12\ln\binom ND$ by Cauchy–Schwarz.

Indeed let $`M_0`$ have entries $`\beta_j^l/(\sqrt n G(\beta_j))`$ for $`0\le l<D`$ and write $Y$ for $`Y_D`$ with its rows reversed. As in (6),

~~~math
     Y=M_0 W_0,\qquad
     W_0=\sqrt n\,\mathrm{diag}(1/B'(\beta_j))V .
~~~

Here $`\|W_0\|\ll1`$ and every entry of $`W_0^{-1}`$ is $O(n^{-1/2})$. In fact its columns are the coefficients of $`B(T)/(T-\beta_j)`$ divided by $\sqrt n$, and each coefficient is a sum of at most two powers of $`\beta_j`$ by the trinomial formula. Thus every order-$`D`$ minor of $`W_0^{-1}`$ is at most $(C D/n)^{D/2}$ in modulus by Hadamard.

For a matrix $`A_0`$ of $D$ rows let $`m(A_0)`$ be its list of maximal minors. Cauchy–Binet applied to $`M_0=YW_0^{-1}`$ and the norm bound on $`W_0`$ give

~~~math
  \max_J\mathbb P(J)
       =\frac{\|m(M_0)\|_\infty^2}{\|m(M_0)\|_2^2}
       \le (C' D/n)^D\frac{\|m(Y)\|_1^2}{\|m(Y)\|_2^2}.
~~~

The rows of $Y$ annihilate the first $N-D$ columns of $G(U)$, exactly the fitting shifts of $G$. Thus they are a basis of the same row space as the power remainder matrix. The ratio of minor norms is invariant under this basis change. By the [zonotope and complementary Gram identities](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) it is $`Z_G(N)\exp(-f_G(N-D))`$. Taking logarithms and using $\ln D!=D\ln D+O(D)$ proves (13).
