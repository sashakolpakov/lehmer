# The same signed word balanced at every small modulus

A signed word is balanced modulo $q$ if its contributions from the $q$ residue classes of positions are all equal. We impose these equations for many moduli on **one word**. In particular, using every modulus through $M$, the cost in log count is at most twice the two-block loss up to a lower order error. The first result uses ordinary signed digits and $M^2\ln T=o(T)$. A second result reaches $M=o(T)$ by allowing larger digits on a vanishing fraction of the sites. Here $T$ is the logarithm of the reciprocal binary rate. It uses a power saving in the support estimate for this alphabet.

## The finite assertions

Use the [near-minima in the original field](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth. For $n=2^j$ and multiplier $y$, let $V_w(I)$ be the log number of readings of a common binary word of length $w$ at $y^i$ for $i\in I$, starting at exponent zero. Put

~~~math
 S_I=V_n(I),\qquad B(I)=2V_n(I)-V_{2n}(I),\qquad
 Q_y=B(\{1\}),\qquad \rho_y=S_{\{1\}}/n,\quad T_y=\ln(1/\rho_y).
~~~

Take any nonempty $I\subseteq[1,m]$, $s=|I|$, with $\ln(2m)=o(T_y)$. For a finite nonempty set $\mathcal D$ of moduli at least two, count distinct total readings

~~~math
           \left(\sum_{k=0}^{n-1}b_k y^{ik}\right)_{i\in I}
~~~

such that for each $q\in\mathcal D$ and $i\in I$, the value

~~~math
           \sum_{k\equiv r\bmod q} b_k y^{ik}
~~~

is independent of $r$ modulo $q$. Write $K(\mathcal D)$ for the natural log of the count using $`b_k\in\{-1,0,1\}`$.

**Theorem 1.** Put $`\mathcal L=\{l>1:l\mid q\text{ for some }q\in\mathcal D\}`$ and $u=1+\sum_{l\in\mathcal L}\varphi(l)$. If $u\ln T_y=o(T_y)$, then

~~~math
 \boxed{\displaystyle K(\mathcal D)
        = S_I-2\sum_{l\in\mathcal L}w_l+o(sQ_y)
        \ \ge\ S_I-2B(I)-o(sQ_y).}                                   \tag{1}
~~~

The weights are nonnegative and common to all choices of moduli at the same $I$. They have a finite reading up to the displayed error, given below. In particular take **all** the moduli $2,\ldots,M$ with $M^2\ln T_y=o(T_y)$. In (1) there is a set of binary readings of this same log size up to $o(sQ_y)$ such that every difference is represented by a balanced signed word.

For the larger alphabet put

~~~math
        W=2\lceil Q_y\rho_y^{-9/8}\rceil,\qquad b=\lceil C T_y\rceil
~~~

for a sufficiently large absolute constant $C$. Write $K^+(\mathcal D)$ for the same statistic when $|b_k|\le b$ is allowed on the last $W$ sites, with integer digits. Keep $|b_k|\le1$ elsewhere. We have $W=o(n)$.

**Theorem 2.** Let $L$ be the least common multiple of the tested moduli. If $\ln L=o(T_y)$ then the same weights as in (1) satisfy

~~~math
 \boxed{\begin{aligned}
       K^+(\mathcal D)&=S_I-2\sum_{l\in\mathcal L}w_l+o(sQ_y),
       \\ \sum_{l\mid L,\ l>1}w_l&=B(I)-B(LI)+o(sQ_y),\qquad
                  LI=\{Li:i\in I\}.
 \end{aligned}}                                                        \tag{2}
~~~

In particular one can require equal contributions on **every residue class of a single modulus** $L$ at precisely twice the change of two-block loss under dilation by $L$, up to $o(sQ_y)$. The second line of (2) also applies to the moduli in Theorem 1. For every $M=o(T_y)$,

~~~math
           K^+(\{2,\ldots,M\})\ge S_I-2B(I)-o(sQ_y).                 \tag{3}
~~~

Indeed balance modulo the least common multiple suffices, and its logarithm is $O(M)$ by the [elementary prime estimate](abel-and-cesaro-averages-of-all-strides-at-the-full-bit-length.md#the-two-averages-of-divisors). Also $B(LI)\ge0$ by concatenation. These estimates work simultaneously over all the indicated lists, with errors measured on the scale of $sQ_y$.

## The exact constraints at the roots of unity

Use the notation of [the cyclic projection theorem](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#the-polynomials-for-the-projections). At the exact minimum write $S=n\rho$, $Q$ for the two-block loss and $T=\ln(1/\rho)$. With $\beta$ the unit lifting $y$, $d$ its degree, $H=\ln M(\beta)$ and $P_i$ the minimal polynomial of $\beta^i$, we have

~~~math
 Q_y\sim Q,\qquad T_y=T+o(1),\qquad H\sim\rho,\qquad
 Q\ll n\rho/j,\qquad d\ll Q\rho^{1/3}/T,\qquad
 \rho\gg(\ln j/j)^3 .                                                \tag{4}
~~~

In particular $j\gg\rho^{-1/3}$, which gives $W=o(n)$. Put $A=\prod_{i\in I}P_i$, of degree $a=sd$ and log measure $h=H\sum_{i\in I} i$. For a rotation $\xi$ use the monic polynomial $A_\xi$ with roots $\xi z$ for $A(z)=0$. Write

~~~math
           D=\prod_{\mathop{\mathrm{ord}}\xi\in\mathcal L}A_\xi,
                           \qquad F=AD .
~~~

These are integral and all rotated root sets are disjoint by [degree preservation and the rotation test](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#counts-for-unions-of-rotations). The test works whenever the largest order is $\exp(o(T))$, since raising to the least common multiple of two orders and then taking the stride stays below $\rho^{-1}$.

Balance is exactly divisibility of the word polynomial by $D$. In fact in each residue array one suppresses every nonconstant Fourier mode. The simultaneous constraints suppress their union, and equality of two totals of balanced words is then equality modulo $F$. This uses the [lifting proof for the modes](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#the-polynomials-for-the-projections) one modulus at a time. Equivalently, compare each residue sum with the first, lift, and use Fourier inversion over the complex numbers. Even for differences of the enlarged words the bound on the log of any nonzero norm is $d\ln(4bn)+nmH=o(n)$.

For nonnegative digit bounds $c_k$ let $S_c(G)$ be the log count of remainders modulo $G$ with digits from zero through $c_k$. For the signed bounds $|b_k|\le c_k$, the required log count is between

~~~math
              S_c(F)-S_c(D)
     \quad\text{and}\quad S_{3c}(F)-S_c(D).                           \tag{5}
~~~

Indeed take a largest fiber over a remainder modulo $D$ among the distinct remainders modulo $F$ and subtract one fixed representative. The totals of the original representatives are distinct, and all differences work. In the other direction add one representative for each $D$ remainder to all the balanced signed words with distinct totals. The results are distinct modulo $F$ and the digits fit a translate of the box for $3c$.

## Many simultaneous constraints with ordinary digits

Let $v$ be the optimizing density for $A$ at width $n$ in [the circle variational formula (6)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#a-density-shared-by-all-the-prime-strides). The kernel is $-\ln|2\sin\pi t|$, its real pairing is denoted by $\langle\ ,\ \rangle$ and its energy norm by $`\|\cdot\|`$. Write $\tau_\xi$ for rotation by $\xi$. For $l>1$ put

~~~math
     b_l=-\tfrac12\sum_{\mathop{\mathrm{ord}}\xi=l}
                              \langle v,\tau_\xi v\rangle,
     \qquad w_l=b_l+a(h+\bar g)\varphi(l),
~~~

where $\bar g\ll sQ/(nT)$ is the mean in the potential bound for $A$. By [the rotated resultant estimate (10)](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#a-cut-identity-for-the-modes), $w_l\ge0$ for all orders used below.

Apply [Proposition 3](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#counts-for-unions-of-rotations) to $F,D,A$ in (5), with $c_k=1$. Subtracting the two squared norms for $F,D$ cancels **every** interaction between two nonidentity rotations. The only remaining terms after subtracting $S_I$ are

~~~math
         \sum_{l\in\mathcal L}\sum_{\mathop{\mathrm{ord}}\xi=l}
                          \langle v,\tau_\xi v\rangle
          = -2\sum_{l\in\mathcal L}b_l.
~~~

The total error is $O(usQ\ln T/T)=o(sQ)$. The change from $b_l$ to $w_l$ costs $o(sQ)$ by (4).

Let $L$ be the least common multiple of the tested moduli. We have $\ln L\le\sum_{p^k\in\mathcal L}\ln p\ll u$, since $\ln p\le\varphi(p^k)$ for prime powers. Therefore $\ln L=o(T)$, and the same disjointness and sign bounds apply for every divisor of $L$. The sum of the corrections $a(h+\bar g)\varphi(l)$ over these divisors is $o(sQ)$. By averaging the rotations,

~~~math
 \sum_{l\mid L,\ l>1} b_l
        =\tfrac12(\|v\|^2-\|\sigma_L v\|^2)
        \le E_A(n)+O(a)\le B(I)+o(sQ).
~~~

Here $\sigma_L$ is pushforward by multiplication by $L$ in turns. The identity follows by retaining the Fourier frequencies divisible by $L$. The last bound uses [the joint formula (6)](a-uniform-divisor-law-for-growing-lists-of-powers.md#the-joint-support-at-a-moving-width) with its nonnegative radial term. This proves (1).

For a finite reading, one can use the linear inequalities from (1) for all subsets of the fixed collection of moduli with a common additive tolerance. The weights for the union can be recovered more directly. Take the exact cyclic projection of order $l$ in the [prime-field definition (3)](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#the-tests-use-only-prime-field-operations), keeping every mode of exact order $l$. Compare its binary log count with that of the same modes together with the constant mode. Subtract their difference from $S_I$ and divide by two. Proposition 3 gives $b_l+O(\varphi(l)sQ\ln T/T)$, since the change in the squared norm involves just the constant mode and its interactions with the chosen modes. These errors are summable over $\mathcal L$ to $o(sQ)$.

## A power saving from extra digits on a short suffix

For Theorem 2 the number of rotations can exceed every fixed power of $T$. Here is the support estimate used in that case. Let $G$ be the product of $u\ge1$ rotations of $A$ by a Galois invariant set of roots of unity of orders at most $M$, with $\ln(2mM)=o(T)$. Put $N=us$, $g=Nd=\deg G$, $h_G=uh$ and $X=NQ$. Write $E_G(t)$ for the excess log volume of $t$ shifts over $t h_G$. Take $c_k=1$ except on the final $W$ sites where $c_k=b$. For every choice of integer bounds $c\le c'\le3c$ coordinatewise,

~~~math
 \boxed{\displaystyle
    S_{c'}(G)=nh_G+E_G(n)+N U_0+O(X\rho^{1/10}),}                       \tag{6}
~~~

where $U_0$ is the [radial sum](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#counts-for-unions-of-rotations) for $P_1$. All fixed powers of $N,m,M,T$ are $\rho^{-o(1)}$.

As in the [common-width argument for rotations](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#the-extra-polynomial-and-the-projected-volume), $E_G(2n)\ll X$. This step does not require $u\ln T=o(T)$. It uses the bound $E_A(3n)\ll sQ$ and the common-width inequality, averaging over the embeddings of the cyclotomic field. The linear correction is at most $g h_G=o(X)$. For any polynomial $J$ of degree $e$ use $D_t(J)=(t-e)\ln M(J)+E_J(t-e)$ for the log determinant of all shifts fitting at width $t$. Write $Z_t(G)$ for the ordinary orthogonal projection of the unit cube off those shifts of $G$.

The [cell and radial volume bounds (5), (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) give

~~~math
 S_{3c}(G)\le D_n(G)+\ln\mathop{\mathrm{vol}}Z_n(G)+g\ln(3b+1),
 \qquad
 D_n(G)+\ln\mathop{\mathrm{vol}}Z_n(G)
      =nh_G+E_G(n)+NU_0+O(X\rho^{1/5}).
~~~

Indeed replacing $E_G(n-g)$ by $E_G(n)$ costs $O(gX/(n-g))$ by concavity. The volume error is $O(g(1+h_G+\ln(1+X/g)))$ and undoing the radial powers and the common denominator costs $O(g\ln(2mN))$. Use $g/X\ll\rho^{1/3}/T$ from (4).

### A suffix with an accurate determinant comparison

Use a fixed small threshold $\lambda=10^{-3}$ for the lattice cost $C_\lambda(t)$ of the remainder reading modulo $G$. This is the minimum of log determinant plus $\lambda$ times codimension over sublattices of the integral relation kernel at width $t$. Use the greatest rank at ties. For $W/4\le t\le W$, the fitting shifts of $G$ give

~~~math
              C_\lambda(t)\le t h_G+O(X)=o(W).
~~~

Indeed $W\asymp Q\rho^{-9/8}$. Every minimizer here is nonzero, and its codimension is $o(W)$ by the nonnegative log determinant of an integral lattice. Hence as in the [consecutive shifts argument](the-cyclotomic-excess-at-a-slow-binary-minimum.md#controlling-the-codimension-before-returning-to-the-gcd) there exists $W/2\le t\lt W$ with the minimizer consisting of all fitting multiples of a primitive polynomial $J$ divisible by $G$. The codimension decreases weakly by nesting both translates and must be equal on some adjacent widths. Saturation follows from torsion freeness. Both endpoints are used and Jensen gives $\ln M(J)=o(1)$, so $J$ is monic after sign normalization, with unit constant term.

Writing $J=GC_0$, $k=\deg J$, comparison with the trial at $G$ gives

~~~math
       (\lambda-h_G)k+(t-k)\ln M(C_0)+E_J(t-k)\ll X .
~~~

Thus $k\ll X$ and $E_J(t)\ll X$. Also $E_{C_0}(t)\ll X$ by [the quotient estimate (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient). Any nontorsion root of $C_0$ would have binary log count $O(X)$ at width $t$ by [the recurrence bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space). Concatenating at width $n$ bounds its count logarithmically by $O(nX/t)=o(S)$ since $X/t\ll N\rho^{9/8}$. This contradicts native minimality. Hence $C_0$ is cyclotomic, possibly one.

We claim

~~~math
                       C_\lambda(t)\ge D_t(G)-O(X\rho^{1/5}).         \tag{7}
~~~

We give the parameters for the [cyclotomic determinant comparison (8)–(10)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#a-density-shared-by-all-the-prime-strides). Use primes $p'$ in $[R,4R]$, $R=\lceil\rho^{-1/4}\rceil$, numbering $r\asymp R/\ln R$. Their powered root polynomials $G_{p'}$ are disjoint since $p'>m,M$ and the exponents $ip'$ distinguish the primes. Each is the same union of rotations of the product of the $P_{ip'}$, by $4RmM^2\le\rho^{-1}$. Interleaving gives $E_{P_{ip'}}(2n)\ll Q$ since $ip'H=o(1)$ and $\ln(ip')=O(T)$, by [the bound for one powered polynomial](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-same-bits-at-every-stride). The same common-width argument gives $E_{G_{p'}}(2n)\ll X$.

For precision, let $Y=E_{C_0}(t)$, $k_0=\deg C_0$, $l=t-k$, $b_0=\lfloor l/r\rfloor$ and $v_0=l-b_0$. The test density $\nu$ for $G$ at $v_0$ has potential error $O(X/t)$ and mass $g$. Its $r$ prime pushforwards have individual squared energy $O(X)$ and their sum has squared energy $O(rX)$ by the cited test, since

~~~math
                    rR(h_G+X/t)=o(1),\qquad g\ll X .
~~~

If $k_0>0$ then $Y\gg k_0\ln(t/k_0)$ by the disjoint block bound, and $\ln(b_0/k_0)\gg\ln(t/k_0)\gg T$ since $k_0\ll X$. The width comparison gives $E_{C_0}(b_0)\asymp Y$ and $E_{C_0}(2p't)\ll Y$. Thus the [test against the cyclotomic quotient (9)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#testing-an-arbitrary-cyclotomic-part) gives

~~~math
    \langle\nu,\mu_{C_0}\rangle
          \ge -O\left(\sqrt{XY/r}+R k_0(h_G+X/t)+gY/t\right),
~~~

where $\mu$ denotes the folded root measure. Adding the optimizer of $C_0$ at $b_0$ as in (10) there costs the additional potential error $O(k_0 X/t)$ and the determinant approximation $O(k)$. The terms proportional to $k_0$ and $Y$ are $o(Y)$, while $\sqrt{XY/r}\le\epsilon Y+X/(4\epsilon r)$ for fixed small $\epsilon$. Replacing $E_G(v_0)$ by $E_G(t-g)$ costs $O(X(k_0+b_0)/t)$ by concavity. The linear cost is $k_0 h_G$. This yields

~~~math
                D_t(J)\ge D_t(G)+c_1Y-O(g+X/r),
~~~

with $c_1>0$, including trivially the case $C_0=1$. This proves (7).

### Repeating bits on the suffix only

In the last $t$ positions use independent sums of $b$ signs at each site, one sign having any prescribed mean in $[-1/32,1/32]$ and the others fair. Their remainder has Shannon entropy at least

~~~math
                        D_t(G)-O(X\rho^{1/5}).                        \tag{8}
~~~

Indeed the $b-1$ fair layers have absolute characteristic function $\Phi^{b-1}$ in bit coordinates, with $\Phi$ the absolute characteristic function of one binary layer. The final independent sign layer cannot decrease entropy. The affine change from bits to signs is injective on remainders. Apply [the Gaussian power estimate (10)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#keeping-the-codimension-term-in-the-gaussian-estimate) to get a lower bound $(1-O(e^{-c b})) C_{\ln\sqrt2}(t)$. The latter cost dominates $C_\lambda(t)$ by monotonicity. Its upper bound from the fitting shifts is $O(t h_G+X)=O(X\rho^{-1/8-o(1)})$. Taking $C$ sufficiently large in $b$ and using (7) proves (8).

Now apply [the prefix rounding and entropy argument (11)–(13)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#keeping-the-whole-projected-input-volume) directly with projection off $G$. We include the adaptations. The triangular columns there can be built from shifts of the projection of the first basis vector onto the span of the fitting multiples of $J$ at width $t$, normalized at the first coordinate. They are killed by projection off $G$ since $G\mid J$. Their squared norm below the diagonal is at most $2\lambda/(1-2\lambda)$ by activity at the first coordinate of the optimizing lattice. Thus the same rounding bound holds with the auxiliary rows taken in the $g$-dimensional projection off $G$ at width $t$. The suffix columns at width $n$ are $R_0$ times this projection, with $\ln|\det R_0|=D_t(G)-D_n(G)$ by the unit constant term. The triangular rounding uses no integrality of the projected columns.

As there, take a uniform input in the projection of $[-1/32,1/32]^n$ and select a lift to this cube. Round the prefix to signs and use the preceding $b$-sign law on the suffix with the specified means. The squared error in the output projection after applying $R_0^{-1}$ has expectation $O(bg)$ by the prefix bound and the independent suffix variances at most $b$. Consequently the conditional differential entropy of the projected input given the output is at most $D_t(G)-D_n(G)+O(g\ln(2b))$ by the Gaussian bound, using the known translation by the output. The conditional discrete entropy of the output given the projected input is at least (8). Adding mutual information proves

~~~math
 S_c(G)\ge D_n(G)+\ln\mathop{\mathrm{vol}}Z_n(G)
                       -O(X\rho^{1/5}+g\ln(2b)).
~~~

Indeed the signs convert to digits by adding a fixed vector and dividing by two, using one sign on the prefix and $b$ on the suffix. All these digits are allowed since $t\le W$. This proves (6).

## The change in angular energy at large periods

For any nonempty union of nonidentity rotation orders dividing $L$ as in Theorem 2, we have

~~~math
      E_F(n)-E_D(n)=E_A(n)-2\sum_{l\in\mathcal L}b_l+o(sQ).            \tag{9}
~~~

The set of orders need not be closed under taking divisors. Here $F=AD$ and $u\le L$. Approximating both energies separately to a relative error of order $1/T$ would not suffice.

For a polynomial $J$ and width $t$ write $\nu_{J,t}$ for the optimizing density and $L_J(t)$ for the variational value. Put $\delta_{J,t}=\int g_{J,t}$ in the potential representation

~~~math
            V*(\mu_J-\nu_{J,t})=g_{J,t}-\delta_{J,t},
         \qquad g_{J,t}\ge0,\qquad V(x)=-\ln|2\sin\pi x|.
~~~

By the [component estimate (2)](../2026-12-18/removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#resultants-after-imposing-the-density-bound) we have $t\delta_{J,t}\ll(E_J(t)+\deg J)/\ln(t/\deg J)$ at the widths below. The variational value lies between $E_J(t)$ and $E_J(t)+\deg J/2$. Importantly, the maximizing property holds against **signed** bounded densities with the prescribed mass and upper cap. Indeed the [completion of squares](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) only uses the upper bound when testing the nonnegative part of the potential. This also follows by contracting all roots and passing to the limit for each fixed signed test.

### Two widths for the unrotated density

Put $t_0=\lfloor n/L^2\rfloor$, $v_t=\nu_{A,t}$ at $t=t_0,n$, so $v_n=v$. Write $A_L=\prod_{i\in I}P_{Li}$. For both choices of $t$,

~~~math
 \tfrac12\|\sigma_L v_t\|^2=E_{A_L}(n)+o(sQ),\qquad
 \langle\mu_{A_L},\sigma_L v_t\rangle=2E_{A_L}(n)+o(sQ).              \tag{10}
~~~

Indeed $\sigma_L v_t$ has mass $a$, cap at most $t+a$, and its difference of potentials from $\mu_{A_L}$ is a nonnegative function minus $L\delta_{A,t}$ in the same order as above. This follows by summing over the inverse images. Consequently

~~~math
 \begin{aligned}
 E_{A_L}(\lfloor t/L\rfloor)
     &\le \tfrac12\|\sigma_L v_t\|^2+(t/L+a)L\delta_{A,t},
 \\ E_{A_L}(n)+a/2
     &\ge \langle\mu_{A_L},\sigma_L v_t\rangle
                           -\tfrac12\|\sigma_L v_t\|^2
      \ge \tfrac12\|\sigma_L v_t\|^2-aL\delta_{A,t}.
 \end{aligned}
~~~

The first inequality uses completion of the square against the optimizer at the shorter width. The errors are $o(sQ)$ since $\delta_{A,t}\ll sQ/(tT)$ and $aL=o(t_0)$. By the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), both widths give the same excess to $o(sQ)$ since $E_{A_L}(n)\ll sQ$ and $\ln L=o(T)$. This proves (10). The same width comparison gives $E_A(t_0)=E_A(n)+o(sQ)$.

The key step is to pass from the full set of $L$ rotations to any subset. First, uniformly in the subset defining $D$,

~~~math
 \langle\mu_D,v\rangle
      =\sum_{\xi:\, A_\xi\mid D}\langle\tau_\xi v,v\rangle+o(sQ).
                                                                         \tag{11}
~~~

For each rotation the difference of pairings is bounded below by $-a\delta_{A,n}$, by the potential inequality. Over all $L$ rotations including the identity the sum of these differences is

~~~math
         \langle\mu_{A_L},\sigma_L v\rangle-\|\sigma_L v\|^2=o(sQ)
~~~

by (10). This uses the Fourier identity for averaging rotations, which also holds by the kernel product formula when one input has atoms. Since $La\delta_{A,n}=o(sQ)$, (11) follows.

Second, the same uniformity holds in

~~~math
                \langle\mu_D,v_{t_0}\rangle
                       =\langle\mu_D,v\rangle+o(sQ).                   \tag{12}
~~~

Here use [monotonicity of the obstacle (8)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#passing-to-a-factor-at-a-larger-width) at the two widths for $A$ itself. We have $g_{A,n}\le g_{A,t_0}$, so

~~~math
       V*(v_{t_0}-v)\le\delta_{A,t_0}-\delta_{A,n}.
~~~

For roots on the circle one may pass to the limit from contracted roots. The difference of potentials on the left converges uniformly along weakly convergent subsequences of the bounded densities, by approximating the kernel in $L^1$ by continuous functions. The means converge by the variational identity and uniqueness of the optimizer, or just use the uniform bound $O(sQ/(t_0 T))$ for the right side. Pairing with each rotated root measure gives an upper bound $O(asQ/(t_0T))$. The sum over all rotations is $o(sQ)$ by the second part of (10) at the two widths. As the sum of the upper bounds is $o(sQ)$, this proves (12).

### Adding or subtracting the unrotated density

For a lower bound test the $F$ objective at width $n+t_0$ with $\nu_{D,n}+v_{t_0}$. The caps and masses add, giving

~~~math
 L_F(n+t_0)\ge L_D(n)+L_A(t_0)+\langle\mu_D,v_{t_0}\rangle
                                     -(u-1)a\delta_{A,t_0}.
~~~

The cost of increasing the width is at most $t_0\delta_{F,n}\ll t_0usQ/(nT)=o(sQ)$ by the width inequality (7) in the cited completion of squares. The last term is also $o(sQ)$.

Conversely the signed trial $\nu_{F,n}-v$ is admissible for $D$ at width $n+a$ since its upper cap is at most $n+ua$. Expanding the objective gives

~~~math
 L_F(n)\le L_D(n+a)+\langle\mu_D,v\rangle
             +\tfrac12\|v\|^2+\langle\mu_A-v,\nu_{F,n}\rangle .
~~~

The last term is at most $(n+ua)\delta_{A,n}=o(sQ)$, and $L_D(n+a)-L_D(n)\le a\delta_{D,n}=o(sQ)$. Now (11)–(12) give (9) since $ua=o(sQ)$.

Apply (6) to $F,D$ in (5). Both errors are $o(sQ)$ since $u\le L=\exp(o(T))$. Equation (9) and the single unrotated count yield the first line of (2), using again that the corrections from $b_l$ to $w_l$ sum to $o(sQ)$. The second follows from

~~~math
        \sum_{l\mid L,\ l>1} b_l
                  =\tfrac12(\|v\|^2-\|\sigma_L v\|^2)
                  =E_A(n)-E_{A_L}(n)+o(sQ)
~~~

by (10) and [the joint support law (6)](a-uniform-divisor-law-for-growing-lists-of-powers.md#the-joint-support-at-a-moving-width), which gives $B(I)=E_A(n)+sU_0+o(sQ)$ and the analogous identity at $LI$.

The first line of (2) also gives a finite way to read the mass of any subset of orders. Apply (5) suppressing precisely those modes in the array modulo $L$ by the rational projection, and count distinct total readings. Equivalently one can subtract $S_c(D)$ from $S_c(F)$ using the two projected counts with digits from zero through $c_k$ and the specified modes. The precision is $o(sQ_y)$ for the whole subset at once.

For any growing list of pairwise coprime moduli in this last range, the [common dilation law (13)](one-distribution-of-divisors-and-ratios-for-every-sparse-list.md#a-divisor-sum-along-every-family-of-dilations) shows that all but a vanishing fraction have $`K^+(\{q\})=S_I+o(sQ_y)`$. This is a necessary condition for failure of uniform growth. The estimates do not show that a positive fraction must violate it.
